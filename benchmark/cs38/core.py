import os, json, math
import numpy as np, pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
QLEVELS = [0.01, 0.025, 0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 0.95, 0.975, 0.99]
QCOLS = [f"q{t:g}" for t in QLEVELS]
I05, I10, I50, I90, I95 = 2, 3, 7, 11, 12
SIGMA_FLOOR = 1.0

def meta(root=ROOT):
    return json.load(open(os.path.join(root, "meta.json")))

def order_statistic_Q(scores, beta):
    """Split-conformal quantile: k = ceil((n+1)(1-beta)); S_(k), +inf if k > n or n = 0 (no interpolation)."""
    s = np.sort(np.asarray(scores, dtype=float)); s = s[np.isfinite(s)]; n = len(s)
    if n == 0: return np.inf
    k = int(np.ceil((n + 1) * (1.0 - beta)))
    if k > n: return np.inf
    return float(s[max(k, 1) - 1])

class Cell:
    """One (system, winter) cell. Arrays are aligned to the rows of data/{system}_{era}.csv.gz."""
    def __init__(self, info, root=ROOT, load_override=None):
        self.info = info; self.system, self.era = info["system"], int(info["era"]); self.key = f"{self.system}_{self.era}"
        d = pd.read_csv(os.path.join(root, "data", f"{self.key}.csv.gz"))
        if load_override is not None:
            lo = pd.read_csv(load_override).set_index("ts_utc")["load_mw"]
            d["load_mw"] = d["load_mw"].where(d["load_mw"].notna(), d["ts_utc"].map(lo))
        self.df = d
        self.ts_utc = pd.to_datetime(d["ts_utc"], utc=True)
        self.utc_ns = self.ts_utc.values.astype("datetime64[ns]").astype(np.int64)
        self.loc = pd.to_datetime(d["ts_local"].str[:16])            # naive America/New_York wall clock
        self.day = self.loc.dt.date.values
        self.part = d["part"].values
        self.y = d["load_mw"].values.astype(float)
        self.t2m = d["t2m_c"].values.astype(float)
        self.P_raw = d[QCOLS].values.astype(float)
        self.P = np.sort(self.P_raw, axis=1)                          # quantiles are rearranged (sorted) before use
        self.finite = np.isfinite(self.P_raw).all(axis=1) & np.isfinite(self.y)
        self.eval = self.part == "eval"
        self.cold = self.t2m < info["cold_threshold_c"]
        self.has_load = bool(np.isfinite(self.y[self.eval]).any())
        ev = info["event"]
        self.scopes = {"event": (pd.Timestamp(ev["start_local"]), pd.Timestamp(ev["end_local"])), "winter": (None, None)}
        for w in info["placebo_windows"]:
            self.scopes[w["id"]] = (pd.Timestamp(w["start_local"]), pd.Timestamp(w["end_local"]))

    def scope_idx(self, scope):
        a, b = self.scopes[scope]
        m = self.eval & self.finite
        if a is not None: m &= (self.loc >= a).values & (self.loc < b).values
        return np.where(m)[0]

    def cutoff(self, scope):
        """Calibration cutoff of a scope (local wall clock); None = winter scope (no evaluation-winter load)."""
        return self.scopes[scope][0]

    def cal_idx(self, cut):
        """Calibration rows: the calibration block plus evaluation-winter rows strictly before `cut`."""
        m = (self.part == "cal") & self.finite
        if cut is not None: m |= self.eval & self.finite & (self.loc < cut).values
        return np.where(m)[0]

    def scale(self, idx):
        return max(float(np.median(np.abs(self.y[idx] - self.P[idx, I50]))), SIGMA_FLOOR)

def cqr_scores(y, P, a):
    lo, hi = (P[:, I05], P[:, I95]) if a == 0.10 else (P[:, I10], P[:, I90])
    return np.maximum(lo - y, y - hi)

def bounds_C0(c, ix):
    return c.P[ix, I05].copy(), c.P[ix, I95].copy()

def bounds_C1(c, cut, ix):
    """Reference calibrator C1: split-conformal CQR on the calibration rows, 90% nested outside 80%."""
    cal = c.cal_idx(cut); out = None
    for a, (il, ih) in ((0.20, (I10, I90)), (0.10, (I05, I95))):
        q = max(0.0, order_statistic_Q(cqr_scores(c.y[cal], c.P[cal], a), a))
        lo, hi = c.P[ix, il] - q, c.P[ix, ih] + q
        out = (lo, hi) if out is None else (np.minimum(out[0], lo), np.maximum(out[1], hi))
    return out
