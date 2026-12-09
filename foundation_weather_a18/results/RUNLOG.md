# A18 run log

Plan fingerprinted 2026-12-04T01:24:54Z (PLAN_A18.sha256: 348a8f61a0f31fa90d65c9dd6e6ee7589bc4f9bdde32945fc393d5b8a942095a)
before any A18 package was installed or model downloaded. A first install attempt was abandoned for lack of disk space
(no model was downloaded); the run resumed after space was freed.

Environment (laptop, Apple M4, 16 GB): Python 3.13, torch 2.15.0, chronos-forecasting 2.3.2,
transformers 5.25.1, timesfm 3.0.2 (+ xreg extra), numpy 2.5.5, pandas 3.1.2.

Checkpoints (Hugging Face):
- M4 amazon/chronos-2, commit 29ec3766d36d6f73f0696f85560a422f50e8498c; repository created 2025-10-30 (release date for
  the post-release subset: evaluation winters beginning after 2025-10-30, i.e. era 2026, 6 events: descriptive).
- M5 google/timesfm-2.5-200m-pytorch, commit 1d952420fba87f3c6dee4f240de0f1a0fbc790e3 (same as A17); created 2025-09-02
  (post-release subset: era 2026).

Smoke tests (PLAN step 2; calibration rows only, no evaluation-winter forecast):
- M4 on pjm_2018 and ercot_2021, device mps: 633 daily forecasts in 38 s; leakage assertion passed; native quantiles 21
  levels 0.01, 0.05, 0.10, ..., 0.95, 0.99. Covariates are used: calibration-period median MAE 3,105 MW (pjm_2018) and
  1,552 MW (ercot_2021), against 5,671 / 2,880 for A17's univariate Chronos-Bolt and 3,081 / 1,780 for L1; shares of load
  below q0.1/q0.5/q0.9 = 0.16/0.57/0.88 and 0.16/0.53/0.87.
- M5: forecast_with_covariates needs the timesfm[xreg] extra (installed; see DEVIATIONS.md if anything else changed).
  The extra pins jax[cuda], which on the Mac resolved to an unusable jax 0.2.22; plain CPU jax 0.12.1 was installed
  instead (environment only; the model, covariates and mode are as planned). M5 smoke test on pjm_2018 calibration rows,
  CPU: 181 forecasts in 107 s; leakage assertion passed; native deciles 0.1-0.9 (D1 of A17 applies); median MAE 3,533 MW
  against 4,426 for A17's univariate TimesFM 2.5 and 3,081 for L1; shares below q0.1/q0.5/q0.9 = 0.12/0.51/0.86.

Full runs (parts cal + eval, all 38 cells) started 2026-12-04: M4 on mps, M5 on cpu, in parallel.
- M4 full run finished: 24,880 daily forecasts in 3,412 s on mps; leakage assertion passed.
- M5 full run: the first CPU process completed pjm_2014-pjm_2024 (5 cells) and was stopped while on pjm_2025 (it used under
  one core); the remaining 33 cells were split over four parallel CPU processes (log_timesfmx_part1-4.txt), each with its
  own leakage assertion. A second (GPU) machine was considered but not used.
- M5 full run finished: all 38 cells, leakage assertion passed in processes 1-4 and, by replay afterwards, for part 0 (DEVIATIONS E4) (part 0: 5 cells; parts 1-4: 5,508,
  5,779, 5,959 and 5,055 daily forecasts in about one hour each).

Results (analyze_a18.py; H1-H4 under C1): Chronos-2 gap 11.6 pp, TimesFM 24.7 pp (H1 holds for both); large-gap events
repaired 3 and 0 (H2 holds); large-gap cov90 0.69 vs 0.54 (Chronos-Bolt) and 0.57 vs 0.51 (TimesFM univariate) (H3
holds); post-release (era 2026, 6 events, descriptive) gap 0.4 pp (H4 fails) and 14.9 pp (holds).
