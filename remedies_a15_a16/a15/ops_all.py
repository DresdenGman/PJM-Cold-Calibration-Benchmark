"""A15 (PLAN_A15.md): C10 cross-system pooled, cold-triggered, asymmetric conformal calibration.
Same evaluation path and definitions as a9/rev_trigger.py. Output: a15/c10_results.csv"""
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
def cut_utc(s, e, cut):
    return None if cut is None else pd.Timestamp(cut).tz_localize(info[(s, e)]["tz"]).tz_convert("UTC").tz_localize(None).to_datetime64()
def scale_at(j, cut): return CAL.era_scale_abs(j.bundle(j.cal_idx(None if cut is None else cut)), j.grid)
def pool_scores(s, e, cut, systems):
    """Normalised upper/lower scores of cold rows from the latest cell (s', e' <= e) of each system."""
    cu = cut_utc(s, e, cut); U, L = [], []
    for s2 in systems:
        eras = [x for (a, x) in jobs if a == s2 and int(x) <= int(e)]
        if not eras: continue
        e2 = max(eras, key=int); j = jobs[(s2, e2)]; I = info[(s2, e2)]
        rows = j.part_idx("cal")
        evr = np.where(j.eval_mask & j.finite)[0]
        if e2 == e:
            evr = evr[I["utc"][evr] < cu] if cu is not None else evr[:0]
        rows = np.concatenate([rows, evr]); rows = rows[I["cold"][rows]]
        # the scale of a pooled cell uses its own calibration rows plus the same pre-cut rows it contributes
        sc = CAL.era_scale_abs(j.bundle(np.concatenate([j.part_idx("cal"), evr])), j.grid)
        y = j.y[rows]; U.append((y - I["hi0"][rows]) / sc); L.append((I["lo0"][rows] - y) / sc)
    return (np.concatenate(U) if U else np.array([])), (np.concatenate(L) if L else np.array([]))
rows_out = []
for s in SYSTEMS:
    C, CAL, JF, F7, JobA9 = a9_job.setup(s)
    for e in sorted([x for (a, x) in jobs if a == s], key=int):
        jt = jobs[(s, e)]; I = info[(s, e)]; g = jt.grid; i50 = C.qidx(g, 0.5); y = jt.y
        es = pd.Timestamp(I["ev"]["start"])
        idx = jt.valid_idx(jt.eval_mask & (jt.loc >= es) & (jt.loc < pd.Timestamp(I["ev"]["end"])))
        q50 = jt.P[:, i50]
        l1, h1 = jt.all_bounds("C1", jt.bundle(jt.cal_idx(es)), idx)[0.10]
        st = CAL.era_scale_abs(jt.bundle(jt.cal_idx(es)), g)
        U, L = pool_scores(s, e, es, SYSTEMS); qu = C.order_statistic_Q(U, 0.05)
        t = I["cold"][idx]; h10 = np.where(t, I["hi0"][idx] + qu * st, h1)
        yy = y[idx]; peak = yy.max()
        r = dict(system=s, era=int(e), n=len(idx), peak_mw=peak)
        for nm, h in [("C1", h1), ("C10", h10)]:
            sf = np.maximum(yy - h, 0)
            r[f"{nm}_exc_hours"] = int((sf > 0).sum()); r[f"{nm}_max_short_mw"] = float(sf.max()); r[f"{nm}_short_gwh"] = float(sf.sum() / 1000)
            r[f"{nm}_headroom_mw"] = float(np.mean(h - q50[idx]))
        r["needed_headroom_mw"] = float(np.max(yy - q50[idx]))   # oracle: headroom that would have covered every event hour
        r["max_short_pct_peak"] = 100 * r["C1_max_short_mw"] / peak
        rows_out.append(r); print(s, e, round(r["C1_max_short_mw"]), round(r["C10_max_short_mw"]), flush=True)
pd.DataFrame(rows_out).to_csv(os.path.join(HERE, "ops_all.csv"), index=False); print("done")
