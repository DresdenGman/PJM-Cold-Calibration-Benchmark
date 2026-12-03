"""A17: turn stored forecasts into benchmark submissions under C0 and C1 (PLAN_A17.md), then they are scored by
benchmark/release/evaluate.py unchanged. Usage: make_subs.py MODEL [--cells ...]"""
import os, sys, argparse
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import a17_common as A
B = A.B

def with_model(c, P):
    """Copy of cell c whose base quantiles are the model's; scored hours stay those of the benchmark."""
    import copy
    m = copy.copy(c); m.P_raw = P; m.P = np.sort(P, axis=1)
    m.finite = np.isfinite(P).all(axis=1) & np.isfinite(c.y)
    return m

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("model"); ap.add_argument("--cells", nargs="*"); a = ap.parse_args()
    parts = {"C0": [], "C1": []}; miss = 0
    for c in A.cells(a.cells):
        if not c.has_load: continue
        m = with_model(c, A.load(a.model, c.key))
        for scope in c.scopes:
            ix = c.scope_idx(scope)                       # benchmark-scored hours
            if not len(ix): continue
            bad = ~np.isfinite(m.P[ix]).all(1); miss += int(bad.sum())
            for name, (lo, hi) in (("C0", B.bounds_C0(m, ix)), ("C1", B.bounds_C1(m, c.cutoff(scope), ix))):
                parts[name].append(pd.DataFrame(dict(system=c.system, era=c.era, scope=scope, ts_utc=c.df["ts_utc"].values[ix], lo90=lo, hi90=hi)))
    assert miss == 0, f"{miss} scored hours without a forecast"
    os.makedirs(os.path.join(A.HERE, "submissions"), exist_ok=True)
    for name, L in parts.items():
        f = os.path.join(A.HERE, "submissions", f"{a.model}_{name}.csv.gz"); pd.concat(L).to_csv(f, index=False, float_format="%.3f"); print("wrote", f)

if __name__ == "__main__":
    main()
