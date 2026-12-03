"""ColdSnap-38 evaluator.  Usage: python evaluate.py SUBMISSION.csv[.gz] [--name NAME] [--out DIR] [--load-dir DIR]
A submission has columns system, era, scope, ts_utc, lo90, hi90: one row per scored hour of every scope
('event', 'winter' and each placebo id in meta.json). Writes per-cell metrics and a one-line leaderboard summary. Interval (Winkler) and
0.95-pinball scores are in units of each cell's calibration scale (median absolute error of the median forecast)."""
import os, sys, argparse
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cs38 as B

BAND = (0.85, 0.95); WIDTH_MAX = 1.35; PLACEBO_MAX = 0.95; GAP = 0.10

def interval_score(lo, hi, y, alpha=0.10):
    """Winkler/interval score of a central (1-alpha) interval (Gneiting and Raftery 2007): lower is better."""
    return (hi - lo) + (2.0 / alpha) * np.maximum(lo - y, 0.0) + (2.0 / alpha) * np.maximum(y - hi, 0.0)

def pinball(q, y, tau):
    u = y - q
    return u * (tau - (u < 0))

def score_cell(c, sub):
    """sub: DataFrame for this cell indexed by (scope, ts_utc) with lo90, hi90."""
    y = c.y; q50 = c.P[:, B.I50]; hi0 = c.P[:, B.I95]
    def get(scope):
        ix = c.scope_idx(scope); keys = pd.MultiIndex.from_arrays([[scope] * len(ix), c.df["ts_utc"].values[ix]])
        try: b = sub.loc[keys]
        except KeyError: raise SystemExit(f"{c.key}: submission lacks rows for scope {scope}")
        lo, hi = b["lo90"].values.astype(float), b["hi90"].values.astype(float)
        if np.isnan(lo).any() or np.isnan(hi).any() or (lo > hi).any(): raise SystemExit(f"{c.key} {scope}: NaN or lo90 > hi90")
        return ix, lo, hi
    ie, lo, hi = get("event"); iw, wlo, whi = get("winter")
    cov = float(np.mean((y[ie] >= lo) & (y[ie] <= hi)))
    wcov = float(np.mean((y[iw] >= wlo) & (y[iw] <= whi)))
    r1 = B.bounds_C1(c, None, iw); wr = float(np.mean(whi - wlo) / np.mean(r1[1] - r1[0]))
    pin, pn = 0, 0
    for p in [k for k in c.scopes if k not in ("event", "winter")]:
        ip, pl, ph = get(p) if len(c.scope_idx(p)) else (np.array([], int), np.array([]), np.array([]))
        pin += int(((y[ip] >= pl) & (y[ip] <= ph)).sum()); pn += len(ip)
    pcov = pin / pn if pn else np.nan
    H = float(np.mean(hi - q50[ie])); base = np.mean(hi0[ie] - q50[ie]); ex = float(np.mean(y[ie] > hi))
    ex_c0x = float(np.mean(y[ie] > q50[ie] + (H / base) * (hi0[ie] - q50[ie])))
    c1e = B.bounds_C1(c, c.cutoff("event"), ie); c1cov = float(np.mean((y[ie] >= c1e[0]) & (y[ie] <= c1e[1])))
    c1w = float(np.mean((y[iw] >= r1[0]) & (y[iw] <= r1[1])))
    sh = np.maximum(y[ie] - hi, 0.0)
    s0 = c.scale(c.cal_idx(None))       # calibration scale of the cell: scores are in units of it
    is_e = float(np.mean(interval_score(lo, hi, y[ie]))) / s0; is_w = float(np.mean(interval_score(wlo, whi, y[iw]))) / s0
    pin_e = float(np.mean(pinball(hi, y[ie], 0.95))) / s0; pin_w = float(np.mean(pinball(whi, y[iw], 0.95))) / s0
    a_ = BAND[0] <= cov <= BAND[1]; b_ = bool(np.isfinite(H) and ex < ex_c0x - 1e-9); c_ = wr <= WIDTH_MAX; d_ = bool(pcov <= PLACEBO_MAX)
    return dict(system=c.system, era=c.era, n_event=len(ie), event_cov=cov, winter_cov=wcov, width_ratio=wr, placebo_cov=pcov,
                upper_exc=ex, upper_exc_equal_headroom_C0x=ex_c0x, headroom_mw=H, max_shortfall_mw=float(sh.max()),
                max_shortfall_pct_peak=100 * float(sh.max()) / float(y[ie].max()),
                large_gap=bool(c1w - c1cov >= GAP), a=a_, b=b_, c=c_, d=d_, repaired=bool(a_ and b_ and c_ and d_),
                is_event=is_e, is_winter=is_w, pin95_event=pin_e, pin95_winter=pin_w)

def summarise(R, name):
    g = R[R.large_gap]
    return dict(method=name, cells=len(R), event_cov=R.event_cov.mean(), event_cov_large_gap=g.event_cov.mean(), n_large_gap=len(g),
                winter_cov=R.winter_cov.mean(), width_ratio=R.width_ratio.mean(), placebo_cov=R.placebo_cov.mean(),
                upper_exc=R.upper_exc.mean(), in_band=int(R.a.sum()), repaired=int(R.repaired.sum()),
                repaired_large_gap=int(g.repaired.sum()),
                is_event=R.is_event.mean(), is_event_large_gap=g.is_event.mean(), is_winter=R.is_winter.mean(),
                pin95_event=R.pin95_event.mean(), pin95_winter=R.pin95_winter.mean())

def main(argv=None):
    ap = argparse.ArgumentParser(); ap.add_argument("submission"); ap.add_argument("--name"); ap.add_argument("--out", default="results")
    ap.add_argument("--load-dir", help="folder with {system}_{era}_load.csv for cells whose load is withheld")
    a = ap.parse_args(argv); name = a.name or os.path.basename(a.submission).split(".")[0]
    S = pd.read_csv(a.submission, dtype={"scope": str}); S["era"] = S["era"].astype(int)
    rows, skipped, missing = [], [], []
    for info in B.meta()["cells"]:
        k = f"{info['system']}_{info['era']}"
        lf = os.path.join(a.load_dir, f"{k}_load.csv") if a.load_dir else None
        c = B.Cell(info, load_override=lf if lf and os.path.exists(lf) else None)
        if not c.has_load: skipped.append(k); continue
        sub = S[(S.system == c.system) & (S.era == c.era)].set_index(["scope", "ts_utc"]).sort_index()
        if not len(sub): missing.append(k); continue
        rows.append(score_cell(c, sub))
    R = pd.DataFrame(rows); os.makedirs(a.out, exist_ok=True)
    R.to_csv(os.path.join(a.out, f"cells_{name}.csv"), index=False)
    s = summarise(R, name); s["skipped_no_load"] = ";".join(skipped); s["not_submitted"] = ";".join(missing)
    pd.DataFrame([s]).to_csv(os.path.join(a.out, f"summary_{name}.csv"), index=False)
    print(pd.Series(s).to_string()); return R, s

if __name__ == "__main__":
    main()
