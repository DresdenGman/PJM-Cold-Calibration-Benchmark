"""Summarise evaluator output for the online calibrators as the leaderboard does (means over cells)."""
import pandas as pd, glob, os
rows = []
for f in sorted(glob.glob("results/cells_*.csv")):
    R = pd.read_csv(f); g = R[R.large_gap]
    rows.append(dict(m=os.path.basename(f)[6:-4], ev=R.event_cov.mean(), win=R.winter_cov.mean(), gap=100 * (R.winter_cov - R.event_cov).mean(),
                     big=g.event_cov.mean(), wr=R.width_ratio.mean(), rep=int(R.repaired.sum()), bigrep=int(g.repaired.sum()),
                     is_ev=R.is_event.mean(), is_win=R.is_winter.mean(), upx=R.upper_exc.mean(), placebo=R.placebo_cov.mean()))
D = pd.DataFrame(rows); D.to_csv("results/online_summary.csv", index=False); print(D.round(3).to_string())
