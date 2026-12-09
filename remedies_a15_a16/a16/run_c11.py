"""A16 (PLAN_A16.md): C11; pass 1 copied from a15/run_c10.py. cross-system pooled, cold-triggered, asymmetric conformal calibration.
Same evaluation path and definitions as a9/rev_trigger.py. Output: a16/c11_results.csv"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); A9 = os.path.join(os.path.dirname(HERE), "a9")
sys.path.insert(0, A9); os.chdir(A9)
import numpy as np, pandas as pd
import a9_common as A, a9_job
SYSTEMS = ["pjm", "miso", "ercot", "spp", "nyiso", "isone"]
def pred(s, e): return os.path.join(A.HERE, "preds", f"{s}_{e}_L1_gefs.npz")
# ---------- pass 1: build every cell's job and the arrays the pool needs
jobs, info = {}, {}
for s in SYSTEMS:
    C, CAL, JF, F7, JobA9 = a9_job.setup(s)
    import prep_data as PD
    ev = A.events(s)
    for e in sorted(ev, key=int):
        if not os.path.exists(pred(s, e)): print("MISSING", s, e); continue
        df = pd.read_pickle(os.path.join(A.HERE, "frames", f"{s}_{e}_gefs.pkl")); df["dT24"] = df["t2m_c"] - df["t2m_c"].shift(24)
        j = JobA9(e, "HDA", "L1", df, np.load(pred(s, e))["P_raw"], C.QUANTILES, lambda m: None)
        thr = PD.cold_threshold(df.loc[df["split"] == "train", "t2m_c"])
        lo0, hi0 = CAL._cols(j.P, 0.10, j.grid)
        jobs[(s, e)] = j
        info[(s, e)] = dict(df=df, thr=thr, cold=(df["t2m_c"].values < thr), lo0=lo0, hi0=hi0,
                            utc=df["ts_utc"].values, tz=df["ts_local"].dt.tz, ev=ev[e])
print("cells", len(jobs), flush=True)

NS_H = 3600 * 10**9
for k, j in jobs.items():
    I = info[k]; g = j.grid; i50 = C.qidx(g, 0.5)
    sc = CAL.era_scale_abs(j.bundle(j.part_idx("cal")), g)
    I["r"] = (j.y - j.P[:, i50]) / sc
    I["utc_ns"] = I["df"]["ts_utc"].values.astype("datetime64[ns]").astype(np.int64)
    I["ok_sig"] = j.eval_mask & j.finite & I["cold"] & np.isfinite(I["r"])
    loc = I["df"]["ts_local"]
    I["day"] = loc.dt.date.values
CHECK = {"max_used_minus_cut_h": -1e9}
def cutoff_ns(day):
    """c(d): 10:00 America/New_York on d-1, minus 3 hours, in UTC ns."""
    t = pd.Timestamp(str(pd.Timestamp(day) - pd.Timedelta(days=1))[:10] + " 10:00").tz_localize("America/New_York") - pd.Timedelta(hours=3)
    return int(t.tz_convert("UTC").value)
def sig(k, c):
    I = info[k]; m = I["ok_sig"] & (I["utc_ns"] <= c) & (I["utc_ns"] > c - 24 * NS_H)
    if m.sum() < 6: return None
    CHECK["max_used_minus_cut_h"] = max(CHECK["max_used_minus_cut_h"], (I["utc_ns"][m].max() - c) / NS_H)
    return float(I["r"][m].mean())
def signals(s, e):
    """Per local day of the target cell: (upstream, own) signals, None if unavailable."""
    out = {}
    for d in np.unique(info[(s, e)]["day"]):
        c = cutoff_ns(d)
        ups = [v for v in (sig((s2, e), c) for s2 in SYSTEMS if s2 != s and (s2, e) in jobs) if v is not None]
        out[d] = (float(np.mean(ups)) if ups else None, sig((s, e), c))
    return out
rows_out = []
for s in SYSTEMS:
    C, CAL, JF, F7, JobA9 = a9_job.setup(s)
    plac = pd.read_csv(os.path.join(A.HERE, "work", s, "placebo_windows.csv"))
    for e in sorted([x for (a, x) in jobs if a == s], key=int):
        jt = jobs[(s, e)]; I = info[(s, e)]; g = jt.grid; i50 = C.qidx(g, 0.5); y = jt.y
        S = signals(s, e)
        up = np.array([S[d][0] if S[d][0] is not None else 0.0 for d in I["day"]])
        own = np.array([S[d][1] if S[d][1] is not None else 0.0 for d in I["day"]])
        has_up = np.array([S[d][0] is not None for d in I["day"]]); has_own = np.array([S[d][1] is not None for d in I["day"]])
        both = np.where(has_up & has_own, (up + own) / 2, np.where(has_up, up, np.where(has_own, own, 0.0)))
        SH = {"C11": up, "C11_own": own, "C11_both": both}
        es = pd.Timestamp(I["ev"]["start"])
        idx = jt.valid_idx(jt.eval_mask & (jt.loc >= es) & (jt.loc < pd.Timestamp(I["ev"]["end"])))
        win_idx = jt.valid_idx(jt.eval_mask)
        pw = [(jt.valid_idx(jt.eval_mask & (jt.loc >= pd.Timestamp(w.start_local)) & (jt.loc < pd.Timestamp(w.end_local))), pd.Timestamp(w.start_local))
              for w in plac[plac.era == int(e)].itertuples()]
        def c1(cut, ix): return jt.all_bounds("C1", jt.bundle(jt.cal_idx(cut)), ix)[0.10]
        def bounds(v, cut, ix):
            l1, h1 = c1(cut, ix)
            if v == "C1": return l1, h1
            st = CAL.era_scale_abs(jt.bundle(jt.cal_idx(cut)), g)
            d = np.where(I["cold"][ix], SH[v][ix] * st, 0.0); return l1 + d, h1 + d
        lo0, hi0 = I["lo0"], I["hi0"]; q50 = jt.P[:, i50]; base_h = np.mean(hi0[idx] - q50[idx])
        def ex_c0x(H): return float(np.mean(y[idx] > q50[idx] + (H / base_h) * (hi0[idx] - q50[idx])))
        w1 = c1(None, win_idx); w1w = np.mean(w1[1] - w1[0])
        for v in ["C1", "C11", "C11_own", "C11_both"]:
            lo, hi = bounds(v, es, idx); cov = float(np.mean((y[idx] >= lo) & (y[idx] <= hi)))
            wb = bounds(v, None, win_idx); wcov = float(np.mean((y[win_idx] >= wb[0]) & (y[win_idx] <= wb[1]))); wr = float(np.mean(wb[1] - wb[0]) / w1w)
            pl = [bounds(v, ws, ix) for ix, ws in pw if len(ix)]
            pidx = np.concatenate([ix for ix, ws in pw if len(ix)]) if pl else np.array([], int)
            pcov = float(np.mean((y[pidx] >= np.concatenate([p[0] for p in pl])) & (y[pidx] <= np.concatenate([p[1] for p in pl])))) if pl else np.nan
            H = float(np.mean(hi - q50[idx])); ex = float(np.mean(y[idx] > hi))
            r = dict(system=s, era=int(e), variant=v, event_cov=cov, winter_cov=wcov, width_ratio=wr, placebo_cov=pcov, upper_exc=ex,
                     n_event=len(idx), cold_share_event=float(I["cold"][idx].mean()),
                     up_avail_event=float((has_up[idx] & I["cold"][idx]).mean()), own_avail_event=float((has_own[idx] & I["cold"][idx]).mean()),
                     mean_shift_event=float(np.mean(np.where(I["cold"][idx], (SH[v][idx] if v != "C1" else 0.0), 0.0))),
                     a=bool(0.85 <= cov <= 0.95), b=bool(np.isfinite(H) and ex < ex_c0x(H) - 1e-9), c=bool(wr <= 1.35), d=bool(pcov <= 0.95))
            r["repaired"] = r["a"] and r["b"] and r["c"] and r["d"]; rows_out.append(r)
        print(s, e, {r["variant"]: (round(r["event_cov"], 3), round(r["mean_shift_event"], 2), r["repaired"]) for r in rows_out if r["system"] == s and r["era"] == int(e)}, flush=True)
assert CHECK["max_used_minus_cut_h"] <= 0, CHECK
print("leak check: latest row used is", CHECK["max_used_minus_cut_h"], "h relative to cutoff (must be <= 0)")
pd.DataFrame(rows_out).to_csv(os.path.join(HERE, "c11_results.csv"), index=False); print("done")
