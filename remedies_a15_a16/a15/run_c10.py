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
    plac = pd.read_csv(os.path.join(A.HERE, "work", s, "placebo_windows.csv"))
    for e in sorted([x for (a, x) in jobs if a == s], key=int):
        jt = jobs[(s, e)]; I = info[(s, e)]; g = jt.grid; i50 = C.qidx(g, 0.5); y = jt.y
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
            U, L = pool_scores(s, e, cut, [s] if v == "C10_own" else SYSTEMS)
            if v == "C10_sym":
                q = C.expansion_only(C.order_statistic_Q(np.maximum(U, L), 0.10)); ql = qu = q
            else:
                qu = C.order_statistic_Q(U, 0.05); ql = C.order_statistic_Q(L, 0.05)
            lp, hp = I["lo0"][ix] - ql * st, I["hi0"][ix] + qu * st
            t = I["cold"][ix]; return np.where(t, lp, l1), np.where(t, hp, h1)
        lo0, hi0 = I["lo0"], I["hi0"]; q50 = jt.P[:, i50]; base_h = np.mean(hi0[idx] - q50[idx])
        def ex_c0x(H): return float(np.mean(y[idx] > q50[idx] + (H / base_h) * (hi0[idx] - q50[idx])))
        w1 = c1(None, win_idx); w1w = np.mean(w1[1] - w1[0])
        for v in ["C1", "C10", "C10_own", "C10_sym"]:
            lo, hi = bounds(v, es, idx); cov = float(np.mean((y[idx] >= lo) & (y[idx] <= hi)))
            wb = bounds(v, None, win_idx); wcov = float(np.mean((y[win_idx] >= wb[0]) & (y[win_idx] <= wb[1]))); wr = float(np.mean(wb[1] - wb[0]) / w1w)
            pl = [bounds(v, ws, ix) for ix, ws in pw if len(ix)]
            pidx = np.concatenate([ix for ix, ws in pw if len(ix)]) if pl else np.array([], int)
            pcov = float(np.mean((y[pidx] >= np.concatenate([p[0] for p in pl])) & (y[pidx] <= np.concatenate([p[1] for p in pl])))) if pl else np.nan
            H = float(np.mean(hi - q50[idx])); ex = float(np.mean(y[idx] > hi))
            r = dict(system=s, era=int(e), variant=v, event_cov=cov, winter_cov=wcov, width_ratio=wr, placebo_cov=pcov,
                     upper_exc=ex, n_event=len(idx), trig_share_event=float(I["cold"][idx].mean()),
                     a=bool(0.85 <= cov <= 0.95), b=bool(np.isfinite(H) and ex < ex_c0x(H) - 1e-9), c=bool(wr <= 1.35), d=bool(pcov <= 0.95))
            r["repaired"] = r["a"] and r["b"] and r["c"] and r["d"]; rows_out.append(r)
        print(s, e, {r["variant"]: (round(r["event_cov"], 3), round(r["width_ratio"], 2), r["repaired"]) for r in rows_out if r["system"] == s and r["era"] == int(e)}, flush=True)
pd.DataFrame(rows_out).to_csv(os.path.join(HERE, "c10_results.csv"), index=False); print("done")
