"""Revision v18 (post hoc, exploratory): is the event gap an extrapolation failure?
For every scored winter hour of the 38 cells (winter scope = no evaluation-winter load, fully ex ante), bin by
 (i) the day-ahead forecast temperature's rank among all pre-evaluation hours of the cell (fit + cal rows = L1's training
     history, earlier winters included), known at issuance, and
 (ii) whether realised load exceeded the highest load of all earlier winters in the cell (Dec-Feb; ex post),
and report C1 coverage and upward exceedance for L1, the A17 forecasters and C10.
Inference: bootstrap over evaluation winters (all systems in one winter resampled together).
Usage: python rev_extrap.py WORKDIR"""
import os, sys, json
import numpy as np, pandas as pd
W = sys.argv[1]; REL = f"{W}/benchmark/release"; sys.path.insert(0, REL); import cs38 as B
OUT = f"{W}/final_data/rev2"; os.makedirs(OUT, exist_ok=True)
SUBS = {"L1": f"{W}/benchmark/work_subs/C1.csv.gz", "L1+C10": f"{W}/benchmark/work_subs/C10.csv.gz",
        "Chronos-Bolt": f"{W}/a17/submissions/chronos_C1.csv.gz", "TimesFM 2.5": f"{W}/a17/submissions/timesfm_C1.csv.gz",
        "QNN": f"{W}/a17/submissions/qnn_C1.csv.gz"}
for _m, _l in [("chronos2", "Chronos-2+W"), ("timesfmx", "TimesFM 2.5+W")]:     # A18 (added after A18 was run)
    if os.path.exists(f"{W}/a18/submissions/{_m}_C1.csv.gz"): SUBS[_l] = f"{W}/a18/submissions/{_m}_C1.csv.gz"
TBINS = [(-np.inf, 0.0, "below training minimum"), (0.0, 0.001, "0-0.1%"), (0.001, 0.01, "0.1-1%"), (0.01, 0.05, "1-5%"),
         (0.05, 0.25, "5-25%"), (0.25, 1.01, "above 25%")]
rows, ev = [], []
cells = B.meta(REL)["cells"]
subs = {m: pd.read_csv(p).query("scope in ['winter', 'event']").set_index(["system", "era", "scope", "ts_utc"]) for m, p in SUBS.items()}
for info in cells:
    c = B.Cell(info, REL, load_override=f"{W}/benchmark/private/pjm_2014_load.csv" if info["system"] == "pjm" and int(info["era"]) == 2014 else None)
    fit = np.isin(c.part, ["fit", "cal"]) & np.isfinite(c.t2m)   # all pre-evaluation hours: L1's final model is fitted on the whole history, earlier winters included
    tfit = np.sort(c.t2m[fit]); ymax = np.nanmax(c.y[np.isin(c.part, ["fit", "cal"]) & c.loc.dt.month.isin([12, 1, 2]).values])   # highest load of all earlier winters (Dec-Feb)
    iw = c.scope_idx("winter"); ie = set(c.scope_idx("event").tolist())
    rank = np.searchsorted(tfit, c.t2m[iw], side="right") / len(tfit)
    rank[c.t2m[iw] < tfit[0]] = -1.0                      # strictly below every training hour
    above = c.y[iw] > ymax
    ts = c.df["ts_utc"].values[iw]
    for m, S in subs.items():
        b = S.loc[(c.system, c.era, "winter")].loc[ts]
        lo, hi = b["lo90"].values, b["hi90"].values
        cov = (c.y[iw] >= lo) & (c.y[iw] <= hi); upx = c.y[iw] > hi
        rows.append(pd.DataFrame(dict(model=m, system=c.system, era=c.era, rank=rank, above=above, cov=cov, upx=upx,
                                      in_event=[i in ie for i in iw])))
    ev.append(dict(system=c.system, era=c.era, share_above_train_max=float(np.mean(c.y[list(ie)] > ymax)) if ie else np.nan,
                   min_rank=float(rank[[i in ie for i in iw]].min()) if ie else np.nan,
                   share_below_p01=float(np.mean(rank[[i in ie for i in iw]] < 0.01)) if ie else np.nan,
                   mean_rank=float(np.mean(np.clip(rank[[i in ie for i in iw]], 0, None))) if ie else np.nan))
H = pd.concat(rows, ignore_index=True)
H["tbin"] = pd.cut(H["rank"], [-2, -0.5, 0.001, 0.01, 0.05, 0.25, 1.01], right=False,
                    labels=[t[2] for t in TBINS]).astype(str)
rng = np.random.default_rng(20261203); eras = sorted(H.era.unique())
def boot(g, col, B_=2000):
    by = g.groupby("era")[col].agg(["sum", "count"]).reindex(eras).fillna(0).values
    est = by[:, 0].sum() / by[:, 1].sum()
    draws = rng.integers(0, len(eras), size=(B_, len(eras)))
    s = by[draws, 0].sum(1); n = by[draws, 1].sum(1); ok = n > 0
    lo, hi = np.percentile(s[ok] / n[ok], [2.5, 97.5])
    return est, lo, hi
out = []
for (m, tb, ab), g in H.groupby(["model", "tbin", "above"]):
    e, lo, hi = boot(g, "cov"); u = g.upx.mean()
    out.append(dict(model=m, temp_bin=tb, load_above_train_max=ab, hours=len(g), cells=g.groupby(["system", "era"]).ngroups,
                    winters=g.era.nunique(), cov=e, cov_lo=lo, cov_hi=hi, upper_exc=u))
for (m, tb), g in H.groupby(["model", "tbin"]):
    e, lo, hi = boot(g, "cov")
    out.append(dict(model=m, temp_bin=tb, load_above_train_max="all", hours=len(g), cells=g.groupby(["system", "era"]).ngroups,
                    winters=g.era.nunique(), cov=e, cov_lo=lo, cov_hi=hi, upper_exc=g.upx.mean(), share_above=g.above.mean()))
for (m, ab), g in H.groupby(["model", "above"]):
    e, lo, hi = boot(g, "cov")
    out.append(dict(model=m, temp_bin="all", load_above_train_max=ab, hours=len(g), cells=g.groupby(["system", "era"]).ngroups,
                    winters=g.era.nunique(), cov=e, cov_lo=lo, cov_hi=hi, upper_exc=g.upx.mean()))
# event hours vs non-event hours within the same temperature bin (does the event add anything beyond cold?)
for (m, tb, ie_), g in H.groupby(["model", "tbin", "in_event"]):
    out.append(dict(model=m, temp_bin=tb, load_above_train_max=f"event={ie_}", hours=len(g), cov=g["cov"].mean(), upper_exc=g.upx.mean()))
R = pd.DataFrame(out); R.to_csv(f"{OUT}/extrap_bins.csv", index=False)
pd.DataFrame(ev).to_csv(f"{OUT}/extrap_events.csv", index=False)
pd.set_option("display.width", 200)
print(R[R.load_above_train_max == "all"].pivot(index="temp_bin", columns="model", values="cov").round(3))
print(R[(R.temp_bin == "all")].pivot(index="load_above_train_max", columns="model", values="cov").round(3))
print(R[R.load_above_train_max == "all"].query("model == 'L1'")[["temp_bin", "hours", "cells", "winters", "cov", "cov_lo", "cov_hi", "upper_exc", "share_above"]].round(3))
print(R[R.load_above_train_max.astype(str).str.startswith("event")].query("model == 'L1'")[["temp_bin", "load_above_train_max", "hours", "cov"]].round(3))
# how much of the event shortfall do out-of-range hours explain? per cell, winter-scope intervals
X = []
for (m, s_, e_), g in H.groupby(["model", "system", "era"]):
    ev_ = g[g.in_event]; nev = g[~g.in_event]
    X.append(dict(model=m, system=s_, era=e_, n_event=len(ev_), n_event_above=int(ev_.above.sum()),
                  event_cov=ev_["cov"].mean(), event_cov_in_range=ev_[~ev_.above]["cov"].mean(),
                  nonevent_cov=nev["cov"].mean()))
X = pd.DataFrame(X); X.to_csv(f"{OUT}/extrap_event_gap.csv", index=False)
S = X.groupby("model").agg(event_cov=("event_cov", "mean"), event_cov_in_range=("event_cov_in_range", "mean"), nonevent_cov=("nonevent_cov", "mean"),
                           events_with_above=("n_event_above", lambda v: int((v > 0).sum())), hours_above=("n_event_above", "sum"), hours=("n_event", "sum"))
S["gap_pp"] = 100 * (S.nonevent_cov - S.event_cov); S["gap_in_range_pp"] = 100 * (S.nonevent_cov - S.event_cov_in_range)
S.to_csv(f"{OUT}/extrap_event_gap_summary.csv"); print(S.round(3))
