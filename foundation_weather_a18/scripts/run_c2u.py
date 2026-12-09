"""Post hoc (not in PLAN_A18): univariate Chronos-2, same schedule, context, cells and leakage check as run_a18.py but
without covariates, to separate the covariate effect from the model-generation change (Chronos-Bolt -> Chronos-2).
Usage: run_c2u.py [--device mps] [--cells ...]"""
import os, sys, argparse, time, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), "a17")); sys.path.insert(0, HERE)
import a17_common as A
from run_fm import to_levels, fill
A.FC = os.path.join(HERE, "forecasts")
CTX = 2048
def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--cells", nargs="*"); ap.add_argument("--device", default="mps"); ap.add_argument("--batch", type=int, default=32)
    a = ap.parse_args()
    import torch; from chronos import BaseChronosPipeline
    pipe = BaseChronosPipeline.from_pretrained("amazon/chronos-2", device_map=a.device, torch_dtype=torch.float32)
    native = np.array(pipe.quantiles, dtype=float); t0 = time.time(); nfc = 0
    for c in A.cells(a.cells):
        grid, vals = A.hourly_series(c); P = np.full((len(c.y), len(A.QL)), np.nan); jobs = []
        for d, ix in A.issuance_days(c, ["cal", "eval"]):
            cut = A.cutoff_ns(d); g, v = A.context(grid, vals, cut, CTX)
            if g is None or np.isfinite(v).sum() < 168: continue
            H = int((c.utc_ns[ix].max() - cut) // A.NS_H)
            jobs.append((ix, ((c.utc_ns[ix] - cut) // A.NS_H - 1).astype(int), fill(v), H))
        for b in range(0, len(jobs), a.batch):
            J = jobs[b:b + a.batch]; Hm = max(j[3] for j in J)
            q = pipe.predict([dict(target=np.asarray(j[2], np.float32)) for j in J], prediction_length=Hm)
            q = np.stack([np.asarray(t.cpu() if hasattr(t, "cpu") else t)[0].T for t in q])
            q = to_levels(q, native)
            for (ix, steps, *_), qq in zip(J, q): P[ix] = qq[steps]
            nfc += len(J)
        A.save("chronos2u", c, P, dict(model="amazon/chronos-2", ctx=CTX, covariates=[], post_hoc=True))
        print(c.key, len(jobs), "forecasts", f"{time.time() - t0:.0f}s", flush=True)
    print("leak check: latest context hour relative to cutoff (h):", A.check_leak())
    print(json.dumps(dict(model="amazon/chronos-2", covariates=[], forecasts=nfc, seconds=round(time.time() - t0), device=a.device)))
if __name__ == "__main__":
    main()
