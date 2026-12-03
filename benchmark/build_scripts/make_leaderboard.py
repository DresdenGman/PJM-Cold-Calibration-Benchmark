"""Leaderboard: evaluator-scored reference submissions (benchmark/work_res) plus the paper's other calibrators,
scored by the research code with the same definitions (proper scores only for evaluator-scored entries) ((b) from rev_events.csv; C9 and Past events: (a),(c),(d) only, an upper bound). Writes final_data/benchmark/leaderboard.csv."""
import os, sys, glob
import numpy as np, pandas as pd
W = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); D = os.path.join(W, "final_data")
sys.path.insert(0, os.path.join(W, "paper12")); import ae_data
c1 = pd.read_csv(f"{D}/benchmark/cells_C1.csv").set_index(["system", "era"]); big = c1.index[c1.large_gap]
rows = []
for f in sorted(glob.glob(f"{D}/benchmark/cells_*.csv")):
    m = os.path.basename(f)[6:-4]; R = pd.read_csv(f); g = R[R.set_index(["system", "era"]).index.isin(big)]
    rows.append(dict(method=m, source="evaluator", cells=len(R), event_cov=R.event_cov.mean(), event_cov_large_gap=g.event_cov.mean(),
                     n_large_gap=len(g), winter_cov=R.winter_cov.mean(), width_ratio=R.width_ratio.mean(), placebo_cov=R.placebo_cov.mean(),
                     in_band=int(R.a.sum()), upper_exc=R.upper_exc.mean(), repaired=int(R.repaired.sum()), repaired_large_gap=int(g.repaired.sum()), repaired_is_bound=False,
                     is_event=R.is_event.mean(), is_winter=R.is_winter.mean(), pin95_event=R.pin95_event.mean(), pin95_winter=R.pin95_winter.mean()))
T = ae_data.tradeoff(D); done = {r["method"] for r in rows}
V = pd.read_csv(f"{D}/rev_events.csv").set_index(["system", "era"])
def rep_flags(g, m):
    """Repair flags per event; (b) at equal headroom from rev_events.csv where available, else (a),(c),(d) only (upper bound)."""
    g = g.set_index(["system", "era"])
    acd = (g.event_cov >= 0.85) & (g.event_cov <= 0.95) & (g.width_ratio <= 1.35) & (g.placebo_cov <= 0.95)
    col = f"b_eq_{m}"
    if col in V: return acd & V.loc[g.index, col].astype(bool).values, False
    return acd, True
for m, g in T.groupby("method", sort=False):
    if m in done or m == "C1": continue
    k = g.set_index(["system", "era"]).index; gb = g[k.isin(big)]; rf, bound = rep_flags(g, m)
    fin = np.isfinite(g.width_ratio)
    rows.append(dict(method=m, source="research code", cells=len(g), event_cov=g.event_cov.mean(), event_cov_large_gap=gb.event_cov.mean(),
                     n_large_gap=len(gb), winter_cov=g.winter_cov.mean(), width_ratio=(g.width_ratio[fin].mean() if fin.all() else np.inf),
                     placebo_cov=g.placebo_cov.mean(), in_band=int(((g.event_cov >= 0.85) & (g.event_cov <= 0.95)).sum()),
                     upper_exc=np.nan, repaired=int(rf.sum()), repaired_large_gap=int(rf[rf.index.isin(big)].sum()), repaired_is_bound=bound))
L = pd.DataFrame(rows).sort_values("event_cov", ascending=False)   # v18: ranked over all events; large-gap coverage is a diagnostic
L.to_csv(f"{D}/benchmark/leaderboard.csv", index=False); print(L.round(3).to_string(index=False))
