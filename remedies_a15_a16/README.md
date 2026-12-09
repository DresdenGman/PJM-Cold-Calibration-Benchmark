# Plans A15 and A16: two remedies specified before they were computed

* `a15/`: C10, a cross-system pooled, cold-triggered, asymmetric conformal calibrator. `PLAN_A15.md` (with its SHA-256
  fingerprint) fixes the calibrator and five criteria; `run_c10.py` computes it (`c10_results.csv`) and `ops_all.py`
  the operational shortfall analysis for C1 and C10 over all events (`ops_all.csv`).
* `a16/`: C11, which shifts the interval in each cold hour by the errors of the other systems already in the outbreak.
  `PLAN_A16.md`, its fingerprint and timestamp, `run_c11.py` and `c11_results.csv`.

The scripts expect the A9 code (`redesign_a9/`) as a sibling folder named `a9` and the fitted predictions of the
six-system study; the result files here are the ones the manuscript uses (copied to `paper_b_generators/final_data/`
as `a15_c10.csv`, `a15_ops_all.csv` and `a16_c11.csv`).
