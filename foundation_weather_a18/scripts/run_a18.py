"""A18 M4/M5: zero-shot foundation-model forecasts with the day-ahead weather forecast as covariates (PLAN_A18.md).
Usage: run_a18.py MODEL [--parts cal eval] [--cells pjm_2018 ...] [--device cpu|mps] [--batch 32]
MODEL: chronos2 (amazon/chronos-2) or timesfmx (google/timesfm-2.5-200m-pytorch, forecast_with_covariates).
One forecast per local day d from load up to 07:00 America/New_York on d-1 (A17's schedule and leakage check);
covariates t2m_c and hdh_c on the context hours and on every hour from the cutoff to the end of d."""
import os, sys, argparse, time, json
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), "a17"))
import a17_common as A
from run_fm import to_levels, fill
A.FC = os.path.join(HERE, "forecasts")                     # A18 forecasts are stored apart from A17's
CTX = 2048; COV = ["t2m_c", "hdh_c"]

def cov_series(c, grid):
    """Covariates on the load grid extended to the last target hour, linearly interpolated over missing hours."""
    end = int(c.utc_ns.max()); g = np.arange(grid[0], end + A.NS_H, A.NS_H)
    out = {}
    for k in COV:
        s = pd.Series(c.df[k].values.astype(float), index=c.utc_ns).sort_index(); s = s[~s.index.duplicated()]
        out[k] = s.reindex(g).interpolate(limit_direction="both").values
    return g, out

class Chronos2:
    name = "chronos2"
    def __init__(self, device):
        import torch; from chronos import BaseChronosPipeline
        self.torch = torch; self.repo = "amazon/chronos-2"
        self.pipe = BaseChronosPipeline.from_pretrained(self.repo, device_map=device, torch_dtype=torch.float32)
        self.native = np.array(self.pipe.quantiles, dtype=float)
    def predict(self, jobs, H):
        inp = [dict(target=np.asarray(y, np.float32), past_covariates={k: v[0].astype(np.float32) for k, v in cv.items()},
                    future_covariates={k: v[1][:H].astype(np.float32) for k, v in cv.items()}) for y, cv in jobs]
        q = self.pipe.predict(inp, prediction_length=H)          # list of (n_variates, n_quantiles, H)
        return np.stack([np.asarray(t.cpu() if hasattr(t, "cpu") else t)[0].T for t in q])   # (n, H, n_quantiles)

class TimesFMX:
    name = "timesfmx"
    def __init__(self, device):
        import timesfm
        self.repo = "google/timesfm-2.5-200m-pytorch"
        self.m = timesfm.TimesFM_2p5_200M_torch.from_pretrained(self.repo)
        self.m.compile(timesfm.ForecastConfig(max_context=CTX, max_horizon=64, normalize_inputs=True, use_continuous_quantile_head=True,
                                              fix_quantile_crossing=True, return_backcast=True))
        self.native = np.arange(1, 10) / 10.0
    def predict(self, jobs, H):
        dyn = {k: [np.concatenate([cv[k][0], cv[k][1][:H]]) for _, cv in jobs] for k in COV}
        _, q = self.m.forecast_with_covariates(inputs=[np.asarray(y, float) for y, _ in jobs], dynamic_numerical_covariates=dyn,
                                               xreg_mode="xreg + timesfm")
        q = np.stack([np.asarray(x) for x in q])
        return q[:, :H, 1:10]                                  # drop the mean channel; deciles 0.1..0.9

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("model"); ap.add_argument("--parts", nargs="+", default=["cal", "eval"])
    ap.add_argument("--cells", nargs="*"); ap.add_argument("--device", default="cpu"); ap.add_argument("--batch", type=int, default=32)
    ap.add_argument("--tag", default=""); a = ap.parse_args()
    M = (Chronos2 if a.model == "chronos2" else TimesFMX)(a.device); name = M.name + a.tag
    t0 = time.time(); nfc = 0
    for c in A.cells(a.cells):
        grid, vals = A.hourly_series(c); cg, cov = cov_series(c, grid); P = np.full((len(c.y), len(A.QL)), np.nan)
        jobs = []
        for d, ix in A.issuance_days(c, a.parts):
            cut = A.cutoff_ns(d); g, v = A.context(grid, vals, cut, CTX)
            if g is None or np.isfinite(v).sum() < 168: continue
            H = int((c.utc_ns[ix].max() - cut) // A.NS_H)
            i0 = int((g[0] - cg[0]) // A.NS_H); i1 = int((g[-1] - cg[0]) // A.NS_H) + 1     # context hours on the covariate grid
            cv = {k: (cov[k][i0:i1], cov[k][i1:i1 + H]) for k in COV}
            assert all(len(x[1]) == H for x in cv.values())
            jobs.append((ix, ((c.utc_ns[ix] - cut) // A.NS_H - 1).astype(int), fill(v), cv, H))
        for b in range(0, len(jobs), a.batch):
            J = jobs[b:b + a.batch]; Hm = max(j[4] for j in J)
            Jp = [(j[2], {k: (x[0], np.concatenate([x[1], np.repeat(x[1][-1:], Hm - len(x[1]))])) for k, x in j[3].items()}) for j in J]
            q = to_levels(M.predict(Jp, Hm), M.native)
            for (ix, steps, *_), qq in zip(J, q): P[ix] = qq[steps]
            nfc += len(J)
        A.save(name, c, P, dict(model=M.repo, parts=a.parts, ctx=CTX, covariates=COV))
        print(c.key, len(jobs), "forecasts", f"{time.time() - t0:.0f}s", flush=True)
    print("leak check: latest context hour relative to cutoff (h):", A.check_leak())
    print(json.dumps(dict(model=M.repo, native=list(map(float, M.native)), forecasts=nfc, seconds=round(time.time() - t0), device=a.device)))

if __name__ == "__main__":
    main()
