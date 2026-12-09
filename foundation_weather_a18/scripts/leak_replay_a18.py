"""Replays A18's issuance schedule and context construction (run_a18.py, no model) for the given cells, so that A17's
automated leakage assertion runs on cells whose forecasting process was stopped before its final check.
Usage: leak_replay_a18.py CELL [...]"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), "a17"))
import a17_common as A
CTX = 2048; n = 0
for c in A.cells(sys.argv[1:]):
    grid, vals = A.hourly_series(c); k = 0
    for d, ix in A.issuance_days(c, ["cal", "eval"]):
        g, v = A.context(grid, vals, A.cutoff_ns(d), CTX)
        if g is None or np.isfinite(v).sum() < 168: continue
        k += 1
    n += k; print(c.key, k, "contexts")
print("contexts", n, "; leak check: latest context hour relative to cutoff (h):", A.check_leak())
