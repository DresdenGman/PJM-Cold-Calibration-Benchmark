"""A17 shared code (PLAN_A17.md): issuance schedule, context extraction with leakage check, forecast storage.
Data come from the ColdSnap-38 release (benchmark/release) plus the private PJM 2014 load (benchmark/private)."""
import os, sys, json, time
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.dirname(HERE)
REL = os.environ.get("CS38_ROOT", os.path.join(W, "benchmark", "release")); PRIV = os.environ.get("CS38_PRIVATE", os.path.join(W, "benchmark", "private"))
sys.path.insert(0, REL)
import cs38 as B
QL = np.array(B.QLEVELS); NS_H = 3600 * 10**9
FC = os.path.join(HERE, "forecasts")
LEAK = {"max_context_minus_cutoff_h": -1e9}

def cells(only=None):
    out = []
    for info in B.meta()["cells"]:
        k = f"{info['system']}_{info['era']}"
        if only and k not in only: continue
        lf = os.path.join(PRIV, f"{k}_load.csv")
        out.append(B.Cell(info, load_override=lf if os.path.exists(lf) else None))
    return out

def cutoff_ns(day):
    """Load cutoff for target local day d: 10:00 America/New_York on d-1 minus 3 h (07:00), in UTC ns."""
    t = pd.Timestamp(str(pd.Timestamp(day) - pd.Timedelta(days=1))[:10] + " 07:00").tz_localize("America/New_York")
    return int(t.tz_convert("UTC").value)

def issuance_days(c, parts):
    """Local days with at least one row in the requested parts; returns [(day, row indices of that day)]."""
    m = np.isin(c.part, parts); out = {}
    for i in np.where(m)[0]: out.setdefault(c.day[i], []).append(i)
    return [(d, np.array(ix)) for d, ix in sorted(out.items())]

def hourly_series(c):
    """Load on a complete hourly UTC grid (NaN where missing), as (grid_ns, values)."""
    s = pd.Series(c.y, index=c.utc_ns).sort_index(); s = s[~s.index.duplicated()]
    grid = np.arange(s.index.min(), s.index.max() + NS_H, NS_H)
    return grid, s.reindex(grid).values

def context(grid, vals, cut, length):
    """Last `length` hourly values with timestamp <= cut. Records the leakage check."""
    j = np.searchsorted(grid, cut, side="right")          # grid[j-1] <= cut
    if j == 0: return None, None
    LEAK["max_context_minus_cutoff_h"] = max(LEAK["max_context_minus_cutoff_h"], (grid[j - 1] - cut) / NS_H)
    a = max(0, j - length); return grid[a:j], vals[a:j]

def save(model, c, P, meta=None):
    os.makedirs(FC, exist_ok=True)
    np.savez_compressed(os.path.join(FC, f"{model}_{c.key}.npz"), utc_ns=c.utc_ns, P=P.astype(np.float32), parts=c.part,
                        meta=json.dumps(meta or {}))

def load(model, key):
    z = np.load(os.path.join(FC, f"{model}_{key}.npz"), allow_pickle=False); return z["P"].astype(float)

def check_leak():
    assert LEAK["max_context_minus_cutoff_h"] <= 0, LEAK
    return LEAK["max_context_minus_cutoff_h"]
