# Deviations from PLAN_A18.md

No deviation in design, data, models, covariates, calibrators or hypotheses. Environment notes only:

E1 (2026-12-04, before any evaluation-winter forecast). The timesfm[xreg] extra requires jax[cuda]; on the Mac this
resolved to an unusable jax 0.2.22. Plain CPU jax was installed instead. The in-context regression of
forecast_with_covariates runs on the CPU in either case; the model and its covariate mode are unchanged.

E2 (2026-12-04). Covariate padding, a departure the plan did not specify: forecasts for a batch are made to the longest
horizon in the batch (41 or 42 steps across daylight-saving changes); for a day with the shorter horizon the last
covariate value of that day is repeated for the one extra step, so no covariate beyond the target day enters any
forecast. Steps beyond each day's own horizon are discarded.

E3 (2026-12-04). Plan step 2 asked for smoke tests on pjm_2018 and ercot_2021; M5's was run on pjm_2018 only.

E4 (2026-12-04, after evaluation). The first M5 process (pjm_2014, 2018, 2019, 2022, 2024; 2,579 forecasts) was stopped
before its end-of-process leakage assertion. The assertion was run afterwards by replaying the same issuance schedule and
context construction without the model (leak_replay_a18.py, log_leak_replay_part0.txt): 2,579 contexts, latest context hour
0 h relative to the cutoff (passes).

Descriptive additions not in the plan (reported as post hoc): an outbreak-cluster bootstrap of each model's C1 gap and
of its paired difference from L1 (boot_a18.py), the gap by period, and interval/pinball scores from the evaluator.

Post hoc addition (2026-12-04, after all A18 results): univariate Chronos-2 (run_c2u.py, analyze_c2u.py; same schedule,
context, cells, C1 and leakage check, which passed; log_chronos2u.txt), to separate the covariate effect from the change of
model generation. Gap 29.0 pp; difference from Chronos-Bolt -0.5 pp (-4.7 to 3.4) and from Chronos-2 with the weather
forecast +17.4 pp (8.6 to 25.8), paired outbreak bootstrap.
