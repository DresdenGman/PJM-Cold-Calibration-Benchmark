"""Build the public benchmark release (ColdSnap-38) from the paper's frozen frames and forecasts.
Writes release/data/{system}_{era}.csv.gz and release/meta.json. Run with PYTHONPATH=../pylib from benchmark/."""
import os, sys, json, glob
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.dirname(HERE); A9 = os.path.join(W, "a9")
sys.path.insert(0, A9); os.chdir(A9)
import a9_common as A
sys.path.insert(0, os.path.join(A.REPO, "code"))
import prep_data as PD
Q = [0.01, 0.025, 0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 0.95, 0.975, 0.99]
QC = [f"q{t:g}" for t in Q]
SYSTEMS = ["pjm", "miso", "ercot", "spp", "nyiso", "isone"]
EIA_START = pd.Timestamp("2015-07-01", tz="UTC")     # EIA-930 begins; earlier load (PJM metered) is not redistributed
OUT = os.path.join(HERE, "release"); os.makedirs(os.path.join(OUT, "data"), exist_ok=True)
# operator day-ahead demand forecast from EIA-930 (public domain), same cleaning as a9/run_a14.py
use = ["Balancing Authority", "UTC Time at End of Hour", "Demand Forecast (MW)"]
raw = pd.concat([pd.read_csv(f, usecols=use, low_memory=False) for f in sorted(glob.glob(os.path.join(A9, "raw_eia", "EIA930_BALANCE_*.csv")))], ignore_index=True)
meta = dict(name="ColdSnap-38", version="1.0", quantile_levels=Q, nominal=0.90,
            timezone_local="America/New_York", cells=[])
for s in SYSTEMS:
    ba, glitch = A.BA[s] if s in A.BA else A.A11_SYS[s][:2]
    d = raw[raw["Balancing Authority"] == ba].copy()
    d["df"] = pd.to_numeric(d["Demand Forecast (MW)"].astype(str).str.replace(",", ""), errors="coerce")
    d["ts_utc"] = pd.to_datetime(d["UTC Time at End of Hour"], utc=True) - pd.Timedelta(hours=1)
    d = d.sort_values("ts_utc").drop_duplicates("ts_utc"); d.loc[(d.df.abs() > glitch) | (d.df <= 0), "df"] = np.nan
    DF = d.set_index("ts_utc")["df"]
    ev = A.events(s); plac = pd.read_csv(os.path.join(A9, "work", s, "placebo_windows.csv"))
    for e in sorted(ev, key=int):
        pp = os.path.join(A9, "preds", f"{s}_{e}_L1_gefs.npz")
        if not os.path.exists(pp): continue
        df = pd.read_pickle(os.path.join(A9, "frames", f"{s}_{e}_gefs.pkl")); P = np.load(pp)["P_raw"]
        thr = PD.cold_threshold(df.loc[df["split"] == "train", "t2m_c"])
        o = pd.DataFrame(dict(ts_utc=df.ts_utc.dt.strftime("%Y-%m-%dT%H:%MZ"), ts_local=df.ts_local.dt.strftime("%Y-%m-%d %H:%M%z"),
                              part=df.part.values, load_mw=df.load.values.astype(float), t2m_c=df.t2m_c.values, hdh_c=df.hdh_c.values))
        ts = pd.to_datetime(df.ts_utc, utc=True)
        withheld = (ts < EIA_START).values
        o.loc[withheld, "load_mw"] = np.nan
        for k, c in enumerate(QC):
            o[c] = np.where(df.part.values == "fit", np.nan, P[:, k])      # in-sample fits are not released
        o["operator_forecast_mw"] = DF.reindex(ts).values
        o.round(4).to_csv(os.path.join(OUT, "data", f"{s}_{e}.csv.gz"), index=False, float_format="%.4f")
        pl = [dict(id=w.placebo_id, start_local=w.start_local, end_local=w.end_local) for w in plac[plac.era == int(e)].itertuples()]
        meta["cells"].append(dict(system=s, era=int(e), event=dict(name=ev[e].get("name", ""), start_local=ev[e]["start"], end_local=ev[e]["end"]),
                                  cold_threshold_c=thr, placebo_windows=pl, rows=len(o), load_withheld_rows=int(withheld.sum()),
                                  load_withheld_reason=("PJM metered load before EIA-930 (2015-07); rebuild with tools/rebuild_pjm2014.py" if withheld.any() else None)))
        print(s, e, len(o), "withheld", int(withheld.sum()), flush=True)
json.dump(meta, open(os.path.join(OUT, "meta.json"), "w"), indent=1)
print("cells", len(meta["cells"]))
