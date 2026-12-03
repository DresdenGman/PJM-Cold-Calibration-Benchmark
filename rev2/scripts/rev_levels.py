"""Revision v18 (post hoc, exploratory): operational shortfall when the upward margin is set by the upper end of
the C1 80%, 90%, 95% or 98% interval (L1, GEFS; benchmark data, calibration as the paper's C1: calibration rows plus
evaluation hours before the event start; CQR on the matching quantile pair, nested outward).
Usage: python rev_levels.py WORKDIR"""
import sys, os
import numpy as np, pandas as pd
W = sys.argv[1]; REL = f"{W}/benchmark/release"; sys.path.insert(0, REL); import cs38 as B
OUT = f"{W}/final_data/rev2"
PAIRS = [(0.20, 3, 11), (0.10, 2, 12), (0.05, 1, 13), (0.02, 0, 14)]      # alpha, lower and upper quantile column
def bounds(c, cut, ix, alpha):
    cal = c.cal_idx(cut); out = None
    for a, il, ih in PAIRS:
        if a < alpha: break
        sc = np.maximum(c.P[cal, il] - c.y[cal], c.y[cal] - c.P[cal, ih])
        q = max(0.0, B.order_statistic_Q(sc, a))
        lo, hi = c.P[ix, il] - q, c.P[ix, ih] + q
        out = (lo, hi) if out is None else (np.minimum(out[0], lo), np.maximum(out[1], hi))
    return out
rows = []
for info in B.meta(REL)["cells"]:
    c = B.Cell(info, REL, load_override=f"{W}/benchmark/private/pjm_2014_load.csv" if info["system"] == "pjm" and int(info["era"]) == 2014 else None)
    ie = c.scope_idx("event"); iw = c.scope_idx("winter"); y = c.y[ie]; q50 = c.P[ie, B.I50]; peak = y.max()
    for a, _, _ in PAIRS:
        lo, hi = bounds(c, c.cutoff("event"), ie, a); wlo, whi = bounds(c, None, iw, a)
        sh = np.maximum(y - hi, 0)
        rows.append(dict(system=c.system, era=c.era, level=1 - a, n=len(ie), cov=float(np.mean((y >= lo) & (y <= hi))),
                         winter_cov=float(np.mean((c.y[iw] >= wlo) & (c.y[iw] <= whi))), exc_hours=int((sh > 0).sum()),
                         max_short_pct=100 * sh.max() / peak, short_gwh=sh.sum() / 1000, headroom_mw=float(np.mean(hi - q50)),
                         needed_mw=float(np.max(y - q50)), winter_headroom_mw=float(np.mean(whi - c.P[iw, B.I50]))))
R = pd.DataFrame(rows); R.to_csv(f"{OUT}/levels_ops.csv", index=False)
base = R[R.level == 0.9].set_index(["system", "era"]).winter_headroom_mw
R["winter_headroom_rel90"] = R.winter_headroom_mw.values / base.loc[list(zip(R.system, R.era))].values
S = R.groupby("level").agg(event_cov=("cov", "mean"), winter_cov=("winter_cov", "mean"), events_exceeded=("exc_hours", lambda v: int((v > 0).sum())),
                           median_max_short_pct=("max_short_pct", "median"), max_max_short_pct=("max_short_pct", "max"),
                           short_gwh=("short_gwh", "sum"), need_over_held=("needed_mw", "sum"),
                           winter_headroom_rel90=("winter_headroom_rel90", "median"))
S["need_over_held"] = (R.assign(r=R.needed_mw / R.headroom_mw).groupby("level").r.median())
S.to_csv(f"{OUT}/levels_summary.csv"); print(S.round(3))
