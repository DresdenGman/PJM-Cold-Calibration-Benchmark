"""A17: score submissions with the unchanged benchmark evaluator and test H1-H3 (PLAN_A17.md).
Usage: analyze_a17.py MODEL [MODEL ...]"""
import os, sys, subprocess, json
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.dirname(HERE); REL = os.path.join(W, "benchmark", "release")
RELEASE = {"chronos": "2024-11-25", "timesfm": "2025-09-02"}          # public release dates (RUNLOG.md); None = fill at run time
out = []
for m in sys.argv[1:]:
    for cal in ["C0", "C1"]:
        name = f"{m}_{cal}"
        subprocess.run([sys.executable, "evaluate.py", os.path.join(HERE, "submissions", f"{name}.csv.gz"), "--load-dir", os.path.join(W, "benchmark", "private"),
                        "--out", os.path.join(HERE, "results")], cwd=REL, check=True, stdout=subprocess.DEVNULL)
        R = pd.read_csv(os.path.join(HERE, "results", f"cells_{name}.csv")); g = R[R.large_gap]
        rec = dict(model=m, calibrator=cal, cells=len(R), event_cov=R.event_cov.mean(), winter_cov=R.winter_cov.mean(),
                   gap_pp=100 * (R.winter_cov - R.event_cov).mean(), event_cov_large_gap=g.event_cov.mean(), n_large_gap=len(g),
                   repaired=int(R.repaired.sum()), repaired_large_gap=int(g.repaired.sum()), width_ratio=R.width_ratio.mean(),
                   placebo_cov=R.placebo_cov.mean(), upper_exc=R.upper_exc.mean(), in_band=int(R.a.sum()))
        rel = RELEASE.get(m.split("_")[0])
        if rel:
            start = pd.to_datetime((R.era - 1).astype(str) + "-12-01"); P = R[start > pd.Timestamp(rel)]
            rec.update(post_n=len(P), post_event_cov=P.event_cov.mean(), post_winter_cov=P.winter_cov.mean(),
                       post_gap_pp=100 * (P.winter_cov - P.event_cov).mean(), pre_gap_pp=100 * (R[start <= pd.Timestamp(rel)].winter_cov - R[start <= pd.Timestamp(rel)].event_cov).mean())
        if cal == "C1":
            rec["H1_gap_ge_10pp"] = bool(rec["gap_pp"] >= 10); rec["H2_rep_large_le_3"] = bool(rec["repaired_large_gap"] <= 3)
            if rel: rec["H3_post_gap_ge_10pp"] = bool(rec["post_gap_pp"] >= 10); rec["H3_descriptive"] = bool(rec["post_n"] < 8)
        out.append(rec)
S = pd.DataFrame(out); S.to_csv(os.path.join(HERE, "results", "a17_summary.csv"), index=False)
pd.set_option("display.width", 250); print(S.round(3).T.to_string())
