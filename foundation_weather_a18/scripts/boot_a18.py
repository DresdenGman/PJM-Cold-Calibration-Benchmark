"""A18 (descriptive, post hoc): outbreak-cluster bootstrap of the C1 gap for each A18 model and its paired difference
from L1 (benchmark cells_C1), plus interval and pinball scores. Usage: boot_a18.py MODEL [...]"""
import os, sys, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.dirname(HERE)
ST = pd.read_csv(f"{W}/final_data/rev2/events_strata.csv")[["system", "era", "cluster", "period"]]
L1 = pd.read_csv(f"{W}/benchmark/work_results/cells_C1.csv") if os.path.exists(f"{W}/benchmark/work_results/cells_C1.csv") else pd.read_csv(f"{W}/final_data/benchmark/cells_C1.csv")
rng = np.random.default_rng(20261204); out = []
for m in sys.argv[1:]:
    R = pd.read_csv(f"{HERE}/results/cells_{m}_C1.csv").merge(ST, on=["system", "era"]).merge(
        L1[["system", "era", "event_cov", "winter_cov", "is_event", "is_winter"]], on=["system", "era"], suffixes=("", "_l1"))
    R["gap"] = 100 * (R.winter_cov - R.event_cov); R["gap_l1"] = 100 * (R.winter_cov_l1 - R.event_cov_l1); R["d"] = R.gap - R.gap_l1
    cl = R.cluster.unique()
    def b(col):
        est = R[col].mean(); bs = []
        for _ in range(4000):
            s = rng.choice(cl, len(cl)); bs.append(pd.concat([R[R.cluster == c] for c in s])[col].mean())
        return est, *np.percentile(bs, [2.5, 97.5])
    for col in ["gap", "d", "event_cov", "winter_cov"]:
        e, lo, hi = b(col); out.append(dict(model=m, metric=col, est=e, lo=lo, hi=hi))
    out.append(dict(model=m, metric="is_event", est=R.is_event.mean())); out.append(dict(model=m, metric="is_event_l1", est=R.is_event_l1.mean()))
    out.append(dict(model=m, metric="is_winter", est=R.is_winter.mean())); out.append(dict(model=m, metric="is_winter_l1", est=R.is_winter_l1.mean()))
    out.append(dict(model=m, metric="n_event_below_winter", est=int((R.event_cov < R.winter_cov).sum())))
    for p, g in R.groupby("period"): out.append(dict(model=m, metric=f"gap_{p}", est=g.gap.mean(), n=len(g)))
S = pd.DataFrame(out); S.to_csv(f"{HERE}/results/a18_boot.csv", index=False); print(S.round(3).to_string())
