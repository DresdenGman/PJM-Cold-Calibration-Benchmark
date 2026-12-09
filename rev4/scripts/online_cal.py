"""Post hoc (reviewer-prompted) online calibrators on the released ColdSnap-38 data, under the benchmark's information
rule: an hour on local day d uses labels observed up to 07:00 America/New_York on d-1 (state frozen within the day).
Each released label updates the state with the miss of the interval issued for that hour (delayed feedback). For all
methods a negative cutoff is floored at minus half the base 5-95% width; ACI's level is bounded below, so intervals stay finite.
  ACI_<eta>  adaptive conformal inference (Gibbs & Candes 2021), projected to [0.001, 0.5], on the joint CQR score of the
             5%/95% base quantiles over the 2,160 most recent released scores seeded with the calibration rows
             (as C3, but with a grid of step sizes eta).
  QT_<lr>    online quantile tracking, the P-term of conformal PID control (Angelopoulos, Candes & Tibshirani 2023):
             q <- q + lr*s*(err - 0.10), s = the cell's calibration scale, seeded with C1's cutoff; a negative cutoff is floored at minus half the base 5-95% width.
Usage: online_cal.py [--load-dir DIR] [--out DIR]"""
import os, sys, argparse
import numpy as np, pandas as pd
REL = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "benchmark")   # repo/benchmark
sys.path.insert(0, REL); sys.path.insert(0, os.path.join(REL, "baselines"))
import cs38 as B
from make_baselines import load_cells
ALPHA = 0.10; WIN = 2160
ETAS = [0.002, 0.005, 0.01, 0.02, 0.05]; LRS = [0.01, 0.05, 0.2, 0.5, 1.0]

def release_time(day):
    return pd.Timestamp(str(pd.Timestamp(day) - pd.Timedelta(days=1))[:10] + " 07:00")

def run_cell(c):
    S = B.cqr_scores(c.y, c.P, ALPHA)                        # joint score at the 5/95 base quantiles
    cal = np.where((c.part == "cal") & c.finite)[0]
    ev = np.where(c.eval)[0]; ev = ev[np.argsort(c.loc.values[ev])]
    lab = ev[c.finite[ev]]                                    # eval hours with a label, in time order
    days = sorted(set(c.day[ev]))
    sc0 = c.scale(cal); q1 = max(0.0, B.order_statistic_Q(S[cal], ALPHA))
    st = {"ACI_eta" + f"{e:g}".replace(".", "p"): dict(a=ALPHA, eta=e) for e in ETAS}; st.update({"QT_lr" + f"{l:g}".replace(".", "p"): dict(q=q1, lr=l) for l in LRS})
    buf = list(S[cal][-WIN:]); out = {k: (np.full(len(c.y), np.nan), np.full(len(c.y), np.nan)) for k in st}
    qiss = {k: np.full(len(c.y), np.nan) for k in st}                 # cutoff issued for each hour (frozen within its day)
    p = 0; locs = c.loc.values
    for d in days:
        rt = np.datetime64(release_time(d))
        while p < len(lab) and locs[lab[p]] <= rt:           # labels released before issuance for day d
            i = lab[p]; s = S[i]
            for k, v in st.items():
                err = float(s > qiss[k][i])                          # miss of the interval actually issued for hour i
                if k.startswith("ACI"): v["a"] = float(np.clip(v["a"] + v["eta"] * (ALPHA - err), 0.001, 0.5))
                else: v["q"] = v["q"] + v["lr"] * sc0 * (err - ALPHA)
            buf.append(s); p += 1
        ix = ev[c.day[ev] == d]
        for k, v in st.items():
            q = B.order_statistic_Q(np.array(buf[-WIN:]), v["a"]) if k.startswith("ACI") else v["q"]
            q = np.maximum(q, -(c.P[ix, B.I95] - c.P[ix, B.I05]) / 2)   # a negative cutoff may shrink, not invert, the interval
            qiss[k][ix] = q; out[k][0][ix] = c.P[ix, B.I05] - q; out[k][1][ix] = c.P[ix, B.I95] + q
    return out

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--load-dir"); ap.add_argument("--out", default="submissions"); a = ap.parse_args()
    cells = load_cells(a.load_dir); os.makedirs(a.out, exist_ok=True); parts = {}
    for c in cells.values():
        if not c.has_load: continue
        o = run_cell(c)
        for scope in c.scopes:
            ix = c.scope_idx(scope)
            if not len(ix): continue
            for k, (lo, hi) in o.items():
                parts.setdefault(k, []).append(pd.DataFrame(dict(system=c.system, era=c.era, scope=scope, ts_utc=c.df["ts_utc"].values[ix], lo90=lo[ix], hi90=hi[ix])))
        print(c.key, flush=True)
    for k, L in parts.items():
        pd.concat(L, ignore_index=True).to_csv(os.path.join(a.out, f"{k}.csv.gz"), index=False, float_format="%.3f")

if __name__ == "__main__":
    main()
