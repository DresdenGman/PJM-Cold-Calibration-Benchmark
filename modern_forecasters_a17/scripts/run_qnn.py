"""A17 M3: quantile MLP trained per cell on fit rows only (PLAN_A17.md).
Usage: run_qnn.py [--cells ...] [--parts cal eval] [--seeds 5] [--device cpu]
Features per hour of local day d: t2m_c, hdh_c (day-ahead GEFS), hour/day-of-week/month (cyclic), load at the
07:00 d-1 cutoff and mean load over the 24 h before it. Pinball loss over the 15 benchmark levels."""
import os, sys, argparse, time, json
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import a17_common as A

def features(c):
    grid, vals = A.hourly_series(c); n = len(c.y)
    lag = np.full(n, np.nan); m24 = np.full(n, np.nan); cache = {}
    for i, d in enumerate(c.day):
        if d not in cache:
            cut = A.cutoff_ns(d); g, v = A.context(grid, vals, cut, 168)      # D3: last 7 days up to the cutoff
            f = v[np.isfinite(v)] if g is not None else np.array([])
            cache[d] = (np.nan, np.nan) if len(f) == 0 else (f[-1], f[-24:].mean())
        lag[i], m24[i] = cache[d]
    loc = c.loc; h = loc.dt.hour.values; dw = loc.dt.dayofweek.values; mo = loc.dt.month.values
    cyc = lambda x, p: [np.sin(2 * np.pi * x / p), np.cos(2 * np.pi * x / p)]
    X = np.column_stack([c.t2m, c.df["hdh_c"].values, *cyc(h, 24), *cyc(dw, 7), *cyc(mo, 12), lag, m24])
    return X

class Net(torch.nn.Module):
    def __init__(self, k, q):
        super().__init__(); self.f = torch.nn.Sequential(torch.nn.Linear(k, 64), torch.nn.ReLU(), torch.nn.Linear(64, 64), torch.nn.ReLU(), torch.nn.Linear(64, q))
    def forward(self, x): return self.f(x)

def pinball(p, y, tau):
    e = y[:, None] - p; return torch.mean(torch.maximum(tau * e, (tau - 1) * e))

def fit_predict(X, y, tr, va, pred, seed, device):
    torch.manual_seed(seed); np.random.seed(seed)
    mu, sd = X[tr].mean(0), X[tr].std(0) + 1e-9; ym, ys = y[tr].mean(), y[tr].std()
    T = lambda a: torch.tensor(a, dtype=torch.float32, device=device)
    Xt, yt, Xv, yv = T((X[tr] - mu) / sd), T((y[tr] - ym) / ys), T((X[va] - mu) / sd), T((y[va] - ym) / ys)
    tau = T(A.QL); net = Net(X.shape[1], len(A.QL)).to(device); opt = torch.optim.Adam(net.parameters(), lr=1e-3)
    best, bad, state = np.inf, 0, None
    for ep in range(200):
        net.train(); perm = torch.randperm(len(Xt), device=device)
        for b in range(0, len(Xt), 512):
            i = perm[b:b + 512]; opt.zero_grad(); l = pinball(net(Xt[i]), yt[i], tau); l.backward(); opt.step()
        net.eval()
        with torch.no_grad(): v = float(pinball(net(Xv), yv, tau))
        if v < best - 1e-5: best, bad, state = v, 0, {k: t.clone() for k, t in net.state_dict().items()}
        else:
            bad += 1
            if bad >= 10: break
    net.load_state_dict(state)
    with torch.no_grad(): out = net(T((X[pred] - mu) / sd)).cpu().numpy()
    return out * ys + ym, ep + 1

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--cells", nargs="*"); ap.add_argument("--parts", nargs="+", default=["cal", "eval"])
    ap.add_argument("--seeds", type=int, default=5); ap.add_argument("--device", default="cpu"); ap.add_argument("--tag", default="")
    a = ap.parse_args(); t0 = time.time()
    for c in A.cells(a.cells):
        X = features(c); ok = np.isfinite(X).all(1)
        fit = np.where((c.part == "fit") & ok & np.isfinite(c.y))[0]          # time-ordered rows
        nv = max(1, len(fit) // 10); tr, va = fit[:-nv], fit[-nv:]
        pred = np.where(np.isin(c.part, a.parts) & ok)[0]
        outs, eps = [], []
        for s in range(a.seeds):
            o, ep = fit_predict(X, c.y, tr, va, pred, s, a.device); outs.append(o); eps.append(ep)
        P = np.full((len(c.y), len(A.QL)), np.nan); P[pred] = np.sort(np.mean(outs, 0), axis=1)
        A.save("qnn" + a.tag, c, P, dict(parts=a.parts, seeds=a.seeds, epochs=eps, n_train=len(tr)))
        print(c.key, "train", len(tr), "pred", len(pred), "epochs", eps, f"{time.time() - t0:.0f}s", flush=True)
    print("leak check: latest context hour relative to cutoff (h):", A.check_leak())

if __name__ == "__main__":
    main()
