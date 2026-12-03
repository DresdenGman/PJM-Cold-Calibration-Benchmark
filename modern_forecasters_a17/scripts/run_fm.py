"""A17 M1/M2: zero-shot foundation-model forecasts (PLAN_A17.md).
Usage: run_fm.py MODEL [--parts cal eval] [--cells pjm_2018 ...] [--device cpu|mps|cuda] [--batch 64]
MODEL: chronos (amazon/chronos-bolt-base) or timesfm (latest TimesFM 2.x).
One forecast per local day d from load up to 07:00 America/New_York on d-1, horizon to the end of day d."""
import os, sys, argparse, time, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import a17_common as A
CTX = 2048

class Chronos:
    name = "chronos"
    def __init__(self, device):
        import torch; from chronos import BaseChronosPipeline
        self.torch = torch; self.repo = "amazon/chronos-bolt-base"
        self.pipe = BaseChronosPipeline.from_pretrained(self.repo, device_map=device, torch_dtype=torch.float32)
        self.native = np.array(self.pipe.quantiles if hasattr(self.pipe, "quantiles") else [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
    def predict(self, ctxs, H):
        t = [self.torch.tensor(c, dtype=self.torch.float32) for c in ctxs]
        q, _ = self.pipe.predict_quantiles(t, prediction_length=H, quantile_levels=list(self.native))
        return q.cpu().numpy()                                  # (n, H, len(native))

class TimesFM:
    name = "timesfm"
    def __init__(self, device):
        import timesfm, torch
        self.torch = torch
        if hasattr(timesfm, "TimesFM_2p5_200M_torch"):
            self.repo = "google/timesfm-2.5-200m-pytorch"
            self.m = timesfm.TimesFM_2p5_200M_torch.from_pretrained(self.repo)
            self.m.compile(timesfm.ForecastConfig(max_context=CTX, max_horizon=64, normalize_inputs=True, use_continuous_quantile_head=True,
                                                  fix_quantile_crossing=True))
            self.v = "2.5"
        else:
            self.repo = "google/timesfm-2.0-500m-pytorch"
            self.m = timesfm.TimesFm(hparams=timesfm.TimesFmHparams(backend="gpu" if device == "cuda" else "cpu", per_core_batch_size=64,
                                                                     horizon_len=64, num_layers=50, context_len=CTX, use_positional_embedding=False),
                                     checkpoint=timesfm.TimesFmCheckpoint(huggingface_repo_id=self.repo))
            self.v = "2.0"
        self.native = np.arange(1, 10) / 10.0
    def predict(self, ctxs, H):
        if self.v == "2.5":
            _, q = self.m.forecast(horizon=H, inputs=[np.asarray(c, float) for c in ctxs])
        else:
            _, q = self.m.forecast([np.asarray(c, float) for c in ctxs], freq=[0] * len(ctxs))
        q = np.asarray(q)[:, :H, 1:10]                          # drop the mean channel; deciles 0.1..0.9
        return q

def to_levels(qn, native):
    """Map native quantiles to the 15 benchmark levels: linear interpolation inside the native range, the nearest
    native quantile outside it (DEVIATIONS.md D1)."""
    out = np.empty(qn.shape[:-1] + (len(A.QL),))
    for k, t in enumerate(A.QL):
        if t <= native[0]: out[..., k] = qn[..., 0]
        elif t >= native[-1]: out[..., k] = qn[..., -1]
        else:
            j = np.searchsorted(native, t); w = (t - native[j - 1]) / (native[j] - native[j - 1])
            out[..., k] = (1 - w) * qn[..., j - 1] + w * qn[..., j]
    return out

def fill(v):
    s = pd.Series(v)
    return s.interpolate(limit_direction="both").values if np.isnan(v).any() else v

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("model"); ap.add_argument("--parts", nargs="+", default=["cal", "eval"])
    ap.add_argument("--cells", nargs="*"); ap.add_argument("--device", default="cpu"); ap.add_argument("--batch", type=int, default=64)
    ap.add_argument("--tag", default=""); a = ap.parse_args()
    M = (Chronos if a.model == "chronos" else TimesFM)(a.device); name = M.name + a.tag
    t0 = time.time(); nfc = 0
    for c in A.cells(a.cells):
        grid, vals = A.hourly_series(c); P = np.full((len(c.y), len(A.QL)), np.nan)
        jobs = []
        for d, ix in A.issuance_days(c, a.parts):
            cut = A.cutoff_ns(d); g, v = A.context(grid, vals, cut, CTX)
            if g is None or np.isfinite(v).sum() < 168: continue
            H = int((c.utc_ns[ix].max() - cut) // A.NS_H)       # steps from cut+1h to the last target hour
            jobs.append((ix, ((c.utc_ns[ix] - cut) // A.NS_H - 1).astype(int), fill(v), H))
        for b in range(0, len(jobs), a.batch):
            J = jobs[b:b + a.batch]; Hm = max(j[3] for j in J)
            q = to_levels(M.predict([j[2] for j in J], Hm), M.native)
            for (ix, steps, _, _), qq in zip(J, q): P[ix] = qq[steps]
            nfc += len(J)
        A.save(name, c, P, dict(model=M.repo, parts=a.parts, ctx=CTX))
        print(c.key, len(jobs), "forecasts", f"{time.time() - t0:.0f}s", flush=True)
    print("leak check: latest context hour relative to cutoff (h):", A.check_leak())
    print(json.dumps(dict(model=M.repo, forecasts=nfc, seconds=round(time.time() - t0), device=a.device)))

if __name__ == "__main__":
    main()
