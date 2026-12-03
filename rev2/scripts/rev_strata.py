"""Revision v18 (post hoc, exploratory): (1) an event stratum fixed at issuance instead of the outcome-defined
large-gap set, (2) the gap by period, (3) leave-one-outbreak-out and outbreak-weighted gaps.
Usage: python rev_strata.py WORKDIR"""
import sys, os
import numpy as np, pandas as pd
W = sys.argv[1]; D = f"{W}/final_data"; OUT = f"{D}/rev2"
G = pd.read_csv(f"{D}/rev_clusters.csv")                                  # L1/C1 per event: c1_ev, c1_per, gap (pp), cluster
X = pd.read_csv(f"{OUT}/extrap_events.csv")                                 # min forecast-temperature rank in the event
G = G.merge(X, on=["system", "era"]); assert len(G) == 38
# ex ante: share of event hours whose day-ahead forecast temperature is below the 1st percentile of training hours;
# top third of events by that share = "severe forecast" (known at issuance, independent of any coverage outcome)
G["severe"] = G.share_below_p01 >= G.share_below_p01.quantile(2 / 3)
G["large_gap"] = G.gap >= 10
res = {}
def gapstats(g): return dict(n=len(g), clusters=g.cluster.nunique(), ev=g.c1_ev.mean(), per=g.c1_per.mean(), gap=g.gap.mean())
for lab, g in [("all", G), ("severe forecast", G[G.severe]), ("not severe", G[~G.severe])]: res[lab] = gapstats(g)
# overlap between the ex-ante stratum and the outcome-defined large-gap set
res["overlap"] = dict(n=int((G.severe & G.large_gap).sum()), clusters=np.nan, ev=np.nan, per=np.nan, gap=np.nan)
# methods on the ex-ante stratum: evaluator-scored submissions
M = {}
for m in ["C0", "C1", "C10", "C11", "Triggered"]:
    c = pd.read_csv(f"{W}/benchmark/work_res/cells_{m}.csv").merge(G[["system", "era", "severe"]])
    M[m] = dict(n_severe=int(c.severe.sum()), event_cov_severe=c[c.severe].event_cov.mean(), event_cov_all=c.event_cov.mean(),
                is_event_severe=c[c.severe].is_event.mean())
for m in ["chronos_C1", "timesfm_C1", "qnn_C1"]:
    c = pd.read_csv(f"{OUT}/a17_scores/cells_{m}.csv").merge(G[["system", "era", "severe"]])
    M[m] = dict(n_severe=int(c.severe.sum()), event_cov_severe=c[c.severe].event_cov.mean(), event_cov_all=c.event_cov.mean(),
                is_event_severe=c[c.severe].is_event.mean())
# period
G["period"] = pd.cut(G.era, [2013, 2019, 2024, 2026], labels=["2014-2019", "2020-2024", "2025-2026"])
P = G.groupby("period", observed=True).apply(lambda g: pd.Series(gapstats(g))).reset_index()
# leave one outbreak out; outbreak-weighted mean
lo = pd.DataFrame([dict(dropped=G[G.cluster == k].cluster_name.iloc[0], n_dropped=int((G.cluster == k).sum()),
                        gap=G[G.cluster != k].gap.mean()) for k in sorted(G.cluster.unique())])
cw = G.groupby("cluster").gap.mean()
out = dict(gap_all=G.gap.mean(), loo_min=lo.gap.min(), loo_max=lo.gap.max(), loo_min_dropped=lo.loc[lo.gap.idxmin(), "dropped"],
           loo_max_dropped=lo.loc[lo.gap.idxmax(), "dropped"], cluster_weighted=cw.mean(), n_clusters_pos=int((cw > 0).sum()), n_clusters=len(cw),
           median_event_gap=G.gap.median(), share_events_pos=float((G.gap > 0).mean()))
pd.DataFrame(res).T.to_csv(f"{OUT}/strata_gap.csv"); pd.DataFrame(M).T.to_csv(f"{OUT}/strata_methods.csv")
P.to_csv(f"{OUT}/period_gap.csv", index=False); lo.to_csv(f"{OUT}/loo_outbreak.csv", index=False); pd.Series(out).to_csv(f"{OUT}/robust_gap.csv")
G.to_csv(f"{OUT}/events_strata.csv", index=False)
pd.set_option("display.width", 200)
print(pd.DataFrame(res).T.round(3)); print(pd.DataFrame(M).T.round(3)); print(P.round(3)); print(lo.round(1).to_string(index=False)); print(pd.Series(out))
