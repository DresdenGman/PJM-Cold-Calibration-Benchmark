# A17 run log

2026-12-02 smoke tests (DEVIATIONS.md D2; calibration rows only, cells pjm_2018 and ercot_2021):
- Mac (Apple M4, 16 GB), torch 2.11.0, chronos-forecasting 2.3.2, transformers 5.25.1, device mps.
- QNN (1 seed): leakage assertion passed (latest load used = cutoff); calibration-period MAE close to L1.
- Chronos-Bolt base: 633 daily forecasts in about 23 s; leakage assertion passed; native quantiles 0.1-0.9 (D1).
- Pipeline check: L1 quantiles fed through make_subs.py + evaluate.py reproduce benchmark C1 cell metrics
  (max difference 5e-7, repair flags identical) on pjm_2014, pjm_2018, ercot_2021.
- TimesFM not tested: Mac disk has about 2.5 GB free; to be installed and run on the Windows machine.

2026-12-02 full run on the Mac (Chronos-Bolt on mps, QNN on cpu, 5 seeds), parts cal + eval, all 38 cells.
- Chronos-Bolt checkpoint amazon/chronos-bolt-base, commit 5d9f166d69f47aef3401367a7b842e78fe97b121; Hugging Face
  repository created 2024-11-25 (public release date used for H3). Post-release subset: evaluation winters that
  begin after 2024-11-25, i.e. eras 2025 and 2026.
- Chronos: 24,880 daily forecasts in 615 s; leakage assertion passed (latest context hour = cutoff).
- QNN: first run left 191 scored hours without forecast (DEVIATIONS.md D3); rerun in full in 154 s, 5 seeds,
  leakage assertion passed. Scored with benchmark/release/evaluate.py unchanged; summary in results/a17_summary.csv.

2026-12-02 TimesFM on the Mac (Windows unreachable), CPU. timesfm 3.0.2 package, checkpoint
google/timesfm-2.5-200m-pytorch (latest 2.x as the plan requires; a TimesFM 3.0 checkpoint exists but is outside
the plan and is not used), commit 1d952420fba87f3c6dee4f240de0f1a0fbc790e3; repository created 2025-09-02 (release date for H3:
post-release subset = era 2026 only). Smoke test on pjm_2018 calibration rows: deciles calibrated as expected
(shares below q0.1/q0.5/q0.9 = 0.12/0.49/0.86), leakage assertion passed.
- TimesFM 2.5: 24,880 daily forecasts in 6,621 s on the Mac CPU; leakage assertion passed. Post-release subset
  (era 2026) has 6 events, so H3 for TimesFM is descriptive (plan: n < 8).
- After scoring, the Mac model weights and the forecasting virtual environment were deleted (disk space);
  forecasts, submissions and results are kept.
