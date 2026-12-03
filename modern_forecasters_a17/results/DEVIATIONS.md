# Deviations from PLAN_A17.md (logged before any evaluation-winter result was computed)

D1 (2026-12-02, before any run). Chronos-Bolt and TimesFM produce native quantiles only at 0.1, 0.2, ..., 0.9.
The plan's "interpolation of each model's native quantile grid" cannot reach the benchmark levels 0.01-0.05 and
0.95-0.99. Levels outside [0.1, 0.9] are set to the nearest native quantile, so the raw (C0) 90% interval of
M1/M2 is their 80% interval. C1 is unaffected in definition: its conformal cutoff is computed on these columns and
widens the interval to the calibration coverage.

D2 (2026-12-02, before any run). Smoke tests before the full run use calibration-period rows only (parts = cal) on
two cells, to check code, speed and the leakage assertion; no evaluation-winter forecast is made or inspected in
those tests.

D3 (2026-12-02, after the first full QNN run, before any submission was scored or any evaluation result was
inspected). On 6 days (miso_2026, ercot_2021, ercot_2026, spp_2021, spp_2026) the load at the exact 07:00 d-1
cutoff was missing or fewer than 12 of the 24 preceding hours had load (in 2021: hours flagged as load shed), so
QNN had no forecast for 191 scored hours. QNN's two load features are redefined as: the most recent finite load at
or before the cutoff, and the mean of the 24 most recent finite loads at or before the cutoff, both within 7 days
before the cutoff. QNN is rerun in full (training and prediction) with this definition. Chronos was unaffected
(missing context values are interpolated inside the context window, which ends at the cutoff).
