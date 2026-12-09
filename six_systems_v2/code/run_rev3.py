"""v18 revision runs on the Mac: (1) ERA5 oracle arm (L1, era5 weather) for the 25 events outside PJM and MISO;
(2) forward-chaining calibration (DESIGN=FC, L1, GEFS) for all 38 cells. Usage: run_rev3.py [WORKERS] [THREADS]"""
import os, sys, subprocess, time
from concurrent.futures import ThreadPoolExecutor
import a9_common as A
workers = int(sys.argv[1]) if len(sys.argv) > 1 else 3; threads = sys.argv[2] if len(sys.argv) > 2 else "3"
PY = sys.executable; HERE = A.HERE
def log(m):
    with open(os.path.join(HERE, "sched_rev3.log"), "a") as f: f.write(time.strftime("%H:%M:%S ") + m + "\n")
jobs = [("", s, e, "era5") for s in ["ercot", "spp", "nyiso", "isone"] for e in A.events(s)]
jobs += [("FC", s, e, "gefs") for s in ["pjm", "miso", "ercot", "spp", "nyiso", "isone"] for e in A.events(s)]
def run(j):
    d, s, e, w = j
    out = os.path.join(HERE, "results", f"{'a13' + d if d else 'a9'}_{s}_{e}_L1_{w}.csv")
    if os.path.exists(out): return
    env = dict(os.environ, OMP_NUM_THREADS=threads, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", DESIGN=d)
    t = time.time(); r = subprocess.run([PY, "-W", "ignore", "run_cell_a9.py", s, e, "L1", w], cwd=HERE, env=env, capture_output=True, text=True)
    log(f"{d or 'A9'} {s} {e} {w} rc={r.returncode} {round(time.time()-t)}s {r.stderr.strip()[-300:]}")
log(f"start {len(jobs)} jobs")
with ThreadPoolExecutor(workers) as ex: list(ex.map(run, jobs))
log("ALL DONE")
