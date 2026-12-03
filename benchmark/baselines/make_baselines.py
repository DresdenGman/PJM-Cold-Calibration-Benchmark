"""Reference submissions for ColdSnap-38, written from the released data only.
  C0         raw 5%/95% quantiles of the base forecast
  C1         split-conformal CQR on the calibration rows (the reference calibrator)
  Triggered  cold hours: conformal cutoff pooled from the same system's earlier events; C1 elsewhere
  C10        cold hours: asymmetric conformal cutoffs pooled across systems' cold calibration rows; C1 elsewhere
  C11        cold hours: C1 shifted by the other systems' mean standardised error over the last 24 h available
             at issuance (10:00 America/New_York on d-1, load to issuance minus 3 h)
Usage: python baselines/make_baselines.py [--load-dir DIR] [--out submissions]"""
import os, sys, argparse
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import cs38 as B
NS_H = 3600 * 10**9

def load_cells(load_dir):
    cells = {}
    for info in B.meta()["cells"]:
        k = f"{info['system']}_{info['era']}"; lf = os.path.join(load_dir, f"{k}_load.csv") if load_dir else None
        cells[(info["system"], info["era"])] = B.Cell(info, load_override=lf if lf and os.path.exists(lf) else None)
    return cells

# ---------------- Triggered (same system, earlier events)
def triggered(cells, c, cut, ix):
    l1, h1 = B.bounds_C1(c, cut, ix)
    past = [cells[(s, e)] for (s, e) in cells if s == c.system and e < c.era and cells[(s, e)].has_load]
    if not past: return None
    sc = np.concatenate([B.cqr_scores(p.y[p.scope_idx("event")], p.P[p.scope_idx("event")], 0.10) / p.scale(np.where((p.part == "cal") & p.finite)[0]) for p in past])
    q = max(0.0, B.order_statistic_Q(sc, 0.10) * c.scale(c.cal_idx(cut)))
    t = c.cold[ix]
    return np.where(t, c.P[ix, B.I05] - q, l1), np.where(t, c.P[ix, B.I95] + q, h1)

# ---------------- C10 (pooled cold asymmetric)
def c10(cells, c, cut, ix):
    l1, h1 = B.bounds_C1(c, cut, ix)
    cut_ns = None if cut is None else pd.Timestamp(cut).tz_localize("America/New_York").tz_convert("UTC").value
    U, L = [], []
    for s2 in sorted({s for (s, _) in cells}):
        eras = [e for (s, e) in cells if s == s2 and e <= c.era and cells[(s, e)].has_load]
        if not eras: continue
        p = cells[(s2, max(eras))]
        evr = np.where(p.eval & p.finite)[0]
        if p.era == c.era: evr = evr[p.utc_ns[evr] < cut_ns] if cut_ns is not None else evr[:0]
        base = np.where((p.part == "cal") & p.finite)[0]
        rows = np.concatenate([base, evr]); rows = rows[p.cold[rows]]
        sc = p.scale(np.concatenate([base, evr]))
        U.append((p.y[rows] - p.P[rows, B.I95]) / sc); L.append((p.P[rows, B.I05] - p.y[rows]) / sc)
    st = c.scale(c.cal_idx(cut))
    qu = B.order_statistic_Q(np.concatenate(U), 0.05); ql = B.order_statistic_Q(np.concatenate(L), 0.05)
    t = c.cold[ix]
    return np.where(t, c.P[ix, B.I05] - ql * st, l1), np.where(t, c.P[ix, B.I95] + qu * st, h1)

# ---------------- C11 (upstream standardised-error shift)
def c11_prepare(cells):
    for c in cells.values():
        sc = c.scale(np.where((c.part == "cal") & c.finite)[0])
        c.r = (c.y - c.P[:, B.I50]) / sc
        c.ok_sig = c.eval & c.finite & c.cold & np.isfinite(c.r)
def issuance_cutoff_ns(day):
    t = pd.Timestamp(str(pd.Timestamp(day) - pd.Timedelta(days=1))[:10] + " 10:00").tz_localize("America/New_York") - pd.Timedelta(hours=3)
    return int(t.tz_convert("UTC").value)
def _sig(p, cut):
    m = p.ok_sig & (p.utc_ns <= cut) & (p.utc_ns > cut - 24 * NS_H)
    return float(p.r[m].mean()) if m.sum() >= 6 else None
def c11(cells, c, cut, ix, _cache={}):
    l1, h1 = B.bounds_C1(c, cut, ix)
    if c.key not in _cache:
        others = [cells[(s, e)] for (s, e) in cells if e == c.era and s != c.system and cells[(s, e)].has_load]
        up = {}
        for d in np.unique(c.day):
            cn = issuance_cutoff_ns(d); v = [x for x in (_sig(p, cn) for p in others) if x is not None]
            up[d] = float(np.mean(v)) if v else 0.0
        _cache[c.key] = np.array([up[d] for d in c.day])
    sh = np.where(c.cold[ix], _cache[c.key][ix] * c.scale(c.cal_idx(cut)), 0.0)
    return l1 + sh, h1 + sh

METHODS = {"C0": lambda cells, c, cut, ix: B.bounds_C0(c, ix), "C1": lambda cells, c, cut, ix: B.bounds_C1(c, cut, ix),
           "Triggered": triggered, "C10": c10, "C11": c11}

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--load-dir"); ap.add_argument("--out", default="submissions"); ap.add_argument("--only", nargs="*")
    a = ap.parse_args(); cells = load_cells(a.load_dir); c11_prepare(cells); os.makedirs(a.out, exist_ok=True)
    for name, f in METHODS.items():
        if a.only and name not in a.only: continue
        parts = []
        for c in cells.values():
            if not c.has_load: continue
            out = {}
            for scope in c.scopes:
                ix = c.scope_idx(scope)
                if not len(ix): continue
                b = f(cells, c, c.cutoff(scope), ix)
                if b is None: out = None; break
                out[scope] = (ix, b)
            if out is None: continue                         # method not defined for this cell (e.g. no earlier event)
            for scope, (ix, (lo, hi)) in out.items():
                parts.append(pd.DataFrame(dict(system=c.system, era=c.era, scope=scope, ts_utc=c.df["ts_utc"].values[ix], lo90=lo, hi90=hi)))
        S = pd.concat(parts, ignore_index=True); S.to_csv(os.path.join(a.out, f"{name}.csv.gz"), index=False, float_format="%.3f")
        print(name, len(S), "rows,", S.groupby(["system", "era"]).ngroups, "cells", flush=True)

if __name__ == "__main__":
    main()
