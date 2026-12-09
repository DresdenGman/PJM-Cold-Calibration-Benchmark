"""Post hoc: univariate Chronos-2 (run_c2u.py) under C1, scored by evaluate.py unchanged, and compared on the same events
with Chronos-2 given the weather forecast (A18), Chronos-Bolt (A17) and L1 (outbreak-cluster bootstrap of paired differences)."""
import os, sys, subprocess
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.dirname(HERE); REL = os.path.join(W, "benchmark", "release")
sys.path.insert(0, os.path.join(W, "a17"))
import a17_common as A, make_subs as MS
A.FC = os.path.join(HERE, "forecasts"); MS.A.HERE = HERE
sys.argv = ["make_subs.py", "chronos2u"]; MS.main()
for cal in ["C0", "C1"]:
    subprocess.run([sys.executable, "evaluate.py", os.path.join(HERE, "submissions", f"chronos2u_{cal}.csv.gz"), "--load-dir",
                    os.path.join(W, "benchmark", "private"), "--out", os.path.join(HERE, "results")], cwd=REL, check=True, stdout=subprocess.DEVNULL)
CL = pd.read_csv(os.path.join(W, "final_data", "rev2", "events_strata.csv"))[["system", "era", "cluster"]]
def cells(path): R = pd.read_csv(path); R["gap"] = 100 * (R.winter_cov - R.event_cov); return R.merge(CL)
U = cells(os.path.join(HERE, "results", "cells_chronos2u_C1.csv")); X = cells(os.path.join(HERE, "results", "cells_chronos2_C1.csv"))
Bt = cells(os.path.join(W, "a17", "results", "cells_chronos_C1.csv")); L = cells(os.path.join(W, "final_data", "benchmark", "cells_C1.csv"))
rng = np.random.default_rng(2026)
def diff(a, b, B=10000):
    m = a[["system", "era", "cluster", "gap"]].merge(b[["system", "era", "gap"]], on=["system", "era"], suffixes=("_a", "_b"))
    m["d"] = m.gap_a - m.gap_b; keys = m.cluster.unique(); g = {k: m.d[m.cluster == k].values for k in keys}
    bs = [np.concatenate([g[k] for k in rng.choice(keys, len(keys))]).mean() for _ in range(B)]
    return m.d.mean(), *np.percentile(bs, [2.5, 97.5])
g = U[U.large_gap]
rows = dict(event_cov=U.event_cov.mean(), winter_cov=U.winter_cov.mean(), gap_pp=U.gap.mean(), event_cov_large_gap=g.event_cov.mean(),
            width_ratio=U.width_ratio.mean(), repaired=int(U.repaired.sum()), repaired_large_gap=int(g.repaired.sum()), is_event=U.is_event.mean())
for nm, b in [("vs_chronos2_weather", X), ("vs_chronos_bolt", Bt), ("vs_L1", L)]:
    d, lo, hi = diff(U, b); rows.update({f"d_{nm}": d, f"d_{nm}_lo": lo, f"d_{nm}_hi": hi})
S = pd.Series(rows); S.to_csv(os.path.join(HERE, "results", "c2u_summary.csv")); print(S.round(3).to_string())
