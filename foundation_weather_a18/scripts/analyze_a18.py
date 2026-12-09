"""A18: build C0/C1 submissions with a17/make_subs.py (unchanged logic, A18 forecast and submission folders), score them
with benchmark/release/evaluate.py unchanged, and test H1-H4 (PLAN_A18.md).
Usage: analyze_a18.py MODEL=RELEASE_DATE [...]   e.g. chronos2=2025-10-20 timesfmx=2025-09-02"""
import os, sys, subprocess
import pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.dirname(HERE); REL = os.path.join(W, "benchmark", "release")
sys.path.insert(0, os.path.join(W, "a17"))
import a17_common as A, make_subs as MS
A.FC = os.path.join(HERE, "forecasts"); MS.A.HERE = HERE           # read A18 forecasts, write a18/submissions
BASE = {"chronos2": "chronos", "timesfmx": "timesfm"}               # H3: the A17 univariate counterpart
A17 = pd.read_csv(os.path.join(W, "a17", "results", "a17_summary.csv")).set_index(["model", "calibrator"])
out = []
for arg in sys.argv[1:]:
    m, rel = arg.split("=")
    sys.argv = ["make_subs.py", m]; MS.main()
    for cal in ["C0", "C1"]:
        name = f"{m}_{cal}"
        subprocess.run([sys.executable, "evaluate.py", os.path.join(HERE, "submissions", f"{name}.csv.gz"), "--load-dir",
                        os.path.join(W, "benchmark", "private"), "--out", os.path.join(HERE, "results")], cwd=REL, check=True, stdout=subprocess.DEVNULL)
        R = pd.read_csv(os.path.join(HERE, "results", f"cells_{name}.csv")); g = R[R.large_gap]
        rec = dict(model=m, calibrator=cal, cells=len(R), event_cov=R.event_cov.mean(), winter_cov=R.winter_cov.mean(),
                   gap_pp=100 * (R.winter_cov - R.event_cov).mean(), event_cov_large_gap=g.event_cov.mean(), n_large_gap=len(g),
                   repaired=int(R.repaired.sum()), repaired_large_gap=int(g.repaired.sum()), width_ratio=R.width_ratio.mean(),
                   placebo_cov=R.placebo_cov.mean(), upper_exc=R.upper_exc.mean(), in_band=int(R.a.sum()), release=rel)
        start = pd.to_datetime((R.era - 1).astype(str) + "-12-01"); P = R[start > pd.Timestamp(rel)]
        rec.update(post_n=len(P), post_event_cov=P.event_cov.mean(), post_winter_cov=P.winter_cov.mean(),
                   post_gap_pp=100 * (P.winter_cov - P.event_cov).mean())
        b = A17.loc[(BASE[m], cal)]
        rec.update(base=BASE[m], base_event_cov=b.event_cov, base_winter_cov=b.winter_cov, base_gap_pp=b.gap_pp, base_event_cov_large_gap=b.event_cov_large_gap)
        if cal == "C1":
            rec["H1_gap_ge_10pp"] = bool(rec["gap_pp"] >= 10); rec["H2_rep_large_le_3"] = bool(rec["repaired_large_gap"] <= 3)
            rec["H3_large_gap_cov_above_base"] = bool(rec["event_cov_large_gap"] > b.event_cov_large_gap)
            rec["H4_post_gap_ge_10pp"] = bool(rec["post_gap_pp"] >= 10); rec["H4_descriptive"] = bool(rec["post_n"] < 8)
        out.append(rec)
S = pd.DataFrame(out); S.to_csv(os.path.join(HERE, "results", "a18_summary.csv"), index=False)
pd.set_option("display.width", 250); print(S.round(3).T.to_string())
