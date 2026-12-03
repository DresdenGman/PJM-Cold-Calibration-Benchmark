"""Rebuild the withheld load of cell pjm_2014 (PJM hourly metered load, 2010-01 to 2014-02) from your own
PJM Data Miner 2 download (feed hrl_load_metered, RTO total). PJM's terms do not allow us to redistribute it.
Usage: python tools/rebuild_pjm2014.py DOWNLOAD.csv [--out loads]
The CSV needs datetime_beginning_utc and mw; rows with the same hour are summed (pass an RTO-level extract).
Writes loads/pjm_2014_load.csv; then pass --load-dir loads to evaluate.py and make_baselines.py."""
import os, sys, argparse, hashlib
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import cs38 as B
SHA = "c0d277bb7ed25730ba016a71e788b318d98316d0cd1b899c4dea0bb1d3812c5b"   # the series used in the paper
ap = argparse.ArgumentParser(); ap.add_argument("csv"); ap.add_argument("--out", default="loads"); a = ap.parse_args()
d = pd.read_csv(a.csv); d["ts"] = pd.to_datetime(d["datetime_beginning_utc"], utc=True).dt.strftime("%Y-%m-%dT%H:%MZ")
s = d.groupby("ts")["mw"].sum()
cell = pd.read_csv(os.path.join(B.ROOT, "data", "pjm_2014.csv.gz"), usecols=["ts_utc"])
out = pd.DataFrame(dict(ts_utc=cell.ts_utc, load_mw=cell.ts_utc.map(s)))
miss = int(out.load_mw.isna().sum()); os.makedirs(a.out, exist_ok=True)
out.to_csv(os.path.join(a.out, "pjm_2014_load.csv"), index=False)
h = hashlib.sha256(";".join(f"{t}={v:.1f}" for t, v in zip(out.ts_utc, out.load_mw)).encode()).hexdigest()
pk = out.load_mw[out.ts_utc == "2014-01-07T23:00Z"]
print(f"missing hours: {miss}; vortex peak 2014-01-07 18:00 EPT: {float(pk.iloc[0]) if len(pk) else float('nan'):.1f} MW (paper: 140510.2)")
print("checksum matches the paper's series" if h == SHA else "checksum differs from the paper's series: pjm_2014 scores may differ slightly")
