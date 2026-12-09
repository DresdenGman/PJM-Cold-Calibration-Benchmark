"""Post hoc (reviewer-prompted): the pooled C1 gap without the two largest outbreaks (Uri, Feb 2021; Elliott, Dec 2022),
with the main analysis's cluster-robust CR1 t interval (G-1 df) and exact sign-flip test over outbreaks (a9/rev_inference.py)."""
import itertools
import numpy as np, pandas as pd
from scipy import stats
HERE = __import__("os").path.dirname(__import__("os").path.abspath(__file__))
E = pd.read_csv(f"{HERE}/../../rev2/results/events_strata.csv")
def infer(d):
    v = d.gap.values; cl = d.cluster.values; keys = np.unique(cl); G = len(keys); n = len(v); est = v.mean()
    S = np.array([(v[cl == k] - est).sum() for k in keys]); se = np.sqrt((G / (G - 1)) * np.sum(S ** 2)) / n
    tq = stats.t.ppf(0.975, G - 1); sums = np.array([v[cl == k].sum() for k in keys]); obs = sums.sum()
    sims = np.array([np.dot(s, sums) for s in itertools.product([-1, 1], repeat=G)])
    return dict(n=n, G=G, gap=est, cr1_lo=est - tq * se, cr1_hi=est + tq * se, p_signflip_2s=float(np.mean(np.abs(sims) >= abs(obs) - 1e-9 * abs(obs))))
rows = [dict(case="all", **infer(E))]
D = E[~E.cluster_name.isin(["Feb 2021", "Dec 2022"])]
rows.append(dict(case="without Uri (Feb 2021) and Elliott (Dec 2022)", **infer(D), ev=D.c1_ev.mean(), win=D.c1_per.mean()))
O = pd.DataFrame(rows); O.to_csv(f"{HERE}/../results/robust_clusters.csv", index=False); print(O.round(3).to_string())
