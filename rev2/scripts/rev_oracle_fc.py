"""Revision v18 (post hoc): (1) ERA5 oracle arm for all 38 events; (2) forward-chaining (expanding-window)
calibration, each earlier winter predicted from strictly earlier training hours (DESIGN=FC); (3) GEFS day-ahead
temperature error in each event window. L1, C0 and C1, from the a9 research-code results.
Inference: bootstrap over the 15 cold outbreaks (clusters from events_strata.csv).
Usage: python rev_oracle_fc.py WORKDIR"""
import os, sys
import numpy as np, pandas as pd
W = sys.argv[1]; A9 = f"{W}/a9"; sys.path.insert(0, A9); import a9_common as A
OUT = f"{W}/final_data/rev2"
CL = pd.read_csv(f"{OUT}/events_strata.csv")[["system", "era", "cluster"]]
def cell(tag, s, e, w, ev):
    p = f"{A9}/results/{tag}_{s}_{e}_L1_{w}.csv"
    if not os.path.exists(p): return None
    r = pd.read_csv(p); g = lambda c, sc: r[(r.calibrator == c) & (r.scope == sc)].iloc[0]
    return {f"{c}_{k}": g(c, sc).cov90 for c in ["C0", "C1"] for k, sc in [("ev", ev), ("per", "eval_winter")]} | \
           {f"{c}_upx": g(c, ev).exceedance_freq for c in ["C0", "C1"]}
rows = []
for s in ["pjm", "miso", "ercot", "spp", "nyiso", "isone"]:
    for e, nm in A.events(s).items():
        d = dict(system=s, era=int(e))
        for arm, tag, w in [("gefs", "a9", "gefs"), ("era5", "a9", "era5"), ("fc", "a13FC", "gefs")]:
            x = cell(tag, s, e, w, nm["name"])
            if x: d |= {f"{arm}_{k}": v for k, v in x.items()}
        g5 = [pd.read_pickle(f"{A9}/frames/{s}_{e}_{w}.pkl") for w in ["gefs", "era5"]]
        loc = g5[0].ts_local.dt.tz_localize(None); win = ((loc >= pd.Timestamp(nm["start"])) & (loc < pd.Timestamp(nm["end"])) & (g5[0].split == "eval")).values
        m = g5[0][["ts_utc", "t2m_c"]][win].merge(g5[1][["ts_utc", "t2m_c"]], on="ts_utc", suffixes=("_g", "_e"))
        d |= dict(t_err_mean=float((m.t2m_c_g - m.t2m_c_e).mean()), t_err_mae=float((m.t2m_c_g - m.t2m_c_e).abs().mean()),
                  t_era5_mean=float(m.t2m_c_e.mean()))
        # forward-chaining: which earlier winters were kept
        rows.append(d)
D = pd.DataFrame(rows).merge(CL, on=["system", "era"], how="left")
for arm in ["gefs", "era5", "fc"]:
    if f"{arm}_C1_ev" in D: D[f"{arm}_gap"] = 100 * (D[f"{arm}_C1_per"] - D[f"{arm}_C1_ev"])
D.to_csv(f"{OUT}/oracle_fc_events.csv", index=False)
rng = np.random.default_rng(20261203)
def boot(col, sub=None, B=4000):
    X = D if sub is None else D[sub]; X = X.dropna(subset=[col]); cl = X.cluster.unique()
    by = X.groupby("cluster")[col].agg(["sum", "count"]).loc[cl].values
    dr = rng.integers(0, len(cl), (B, len(cl))); est = by[:, 0].sum() / by[:, 1].sum()
    v = by[dr, 0].sum(1) / by[dr, 1].sum(1); return est, *np.percentile(v, [2.5, 97.5]), len(X)
S = []
for arm in ["gefs", "era5", "fc"]:
    if f"{arm}_gap" not in D: continue
    for col in ["C1_ev", "C1_per", "gap", "C0_ev", "C0_per", "C1_upx"]:
        e, lo, hi, n = boot(f"{arm}_{col}"); S.append(dict(arm=arm, metric=col, est=e, lo=lo, hi=hi, n=n))
for a, b in [("era5", "gefs"), ("fc", "gefs")]:
    if f"{a}_gap" in D:
        for col in ["C1_ev", "C1_per", "gap"]:
            D[f"d_{a}_{col}"] = D[f"{a}_{col}"] - D[f"gefs_{col}"]; e, lo, hi, n = boot(f"d_{a}_{col}")
            S.append(dict(arm=f"{a}-gefs", metric=col, est=e, lo=lo, hi=hi, n=n))
for col in ["t_err_mean", "t_err_mae"]:
    e, lo, hi, n = boot(col); S.append(dict(arm="gefs_temp", metric=col, est=e, lo=lo, hi=hi, n=n))
if "era5_gap" in D:
    from scipy.stats import spearmanr
    r = spearmanr(D.t_err_mean, D.gefs_gap, nan_policy="omit"); S.append(dict(arm="gefs_temp", metric="rho_err_gap", est=r.correlation, lo=np.nan, hi=r.pvalue, n=len(D)))
    S.append(dict(arm="gefs_temp", metric="n_warm_bias", est=int((D.t_err_mean > 0).sum()), lo=np.nan, hi=np.nan, n=len(D)))
S = pd.DataFrame(S); S.to_csv(f"{OUT}/oracle_fc_summary.csv", index=False)
pd.set_option("display.width", 200); print(S.round(3).to_string(index=False))
