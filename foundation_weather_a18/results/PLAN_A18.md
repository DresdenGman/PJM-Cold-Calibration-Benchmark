# Plan A18: pretrained foundation models given the day-ahead weather forecast on ColdSnap-38

Written 2026-12-03, after A17's results were known (univariate Chronos-Bolt and TimesFM 2.5: C1 gaps 29.4 and
32.8 pp, no large-gap event repaired) and after the v18 revision analyses. Finalised from PLAN_A18_DRAFT.md and
fingerprinted (SHA-256 in PLAN_A18.sha256, UTC time in PLAN_A18.time) before any A18 model was downloaded,
installed, fitted or run. Nothing below will be changed after fingerprinting; any deviation forced by software is
logged in DEVIATIONS.md with its reason before any evaluation-winter result is computed or inspected.

## Question
A17's foundation models saw only the load history, so they could not anticipate a cold outbreak. Does the
event-coverage gap close when a pretrained foundation model is also given the archived day-ahead weather
forecast that L1 uses?

## Data and information rule (identical to A17 and the benchmark release)
For target local day d (America/New_York), forecasts for the 24 hours of d are made once, from load at or before
07:00 on d-1 (UTC-exact). Covariates: the benchmark's t2m_c and hdh_c (footprint means of the archived GEFS
control issued on the day before each hour), for every context hour and for every forecast hour from the cutoff
to the end of d. These are day-ahead products allowed by the benchmark's information rule; no observed weather
and no load after the cutoff is used. Missing covariate hours on the hourly grid are filled by linear
interpolation in time (as A17 fills missing load in the context). Same 38 cells, the same calibration and
evaluation days as A17, PJM 2014 from the private load file. The leakage assertion of A17 (latest load in the
context is at or before the cutoff) is applied unchanged.

## Models
M4 Chronos-2 (Hugging Face amazon/chronos-2; checkpoint commit and release date recorded in RUNLOG.md at run
   time), zero-shot, target load, t2m_c and hdh_c given as past and known-future covariates, context 2,048 h.
M5 TimesFM 2.5 (google/timesfm-2.5-200m-pytorch, the same checkpoint as A17) with the package's covariate
   interface (forecast_with_covariates; t2m_c and hdh_c as dynamic numerical covariates; the package's default
   mode "xreg + timesfm" and default ridge), context 2,048 h.
Horizons as in A17 (from the hour after the cutoff to hour 24 of d; only the 24 target hours are kept).
Quantiles at the 15 benchmark levels by linear interpolation of each model's native grid; outside the native
range the nearest native quantile (A17 D1). No fine-tuning (listed as untested in the paper's Limitations).

## Calibrators and scoring
C0 and C1 only, built by a17/make_subs.py and scored by benchmark/release/evaluate.py, both unchanged, as in A17.

## Contamination
Metrics are also reported on the events whose evaluation winter begins after each model's public release date
(from the Hugging Face repository at run time, recorded in RUNLOG.md).

## Hypotheses (fixed now; reported whatever the outcome)
H1 For each model under C1, mean event cov90 over the 38 events is at least 10 pp below its mean winter cov90.
H2 For each model under C1, at most 3 of the 23 large-gap events are repaired under conditions (a)-(d).
H3 (direction of the covariate effect; reported either way) Under C1, mean event cov90 over the 23 large-gap
   events is higher for M4 than for A17's Chronos-Bolt, and higher for M5 than for A17's TimesFM 2.5.
H4 For each model, H1 also holds on the post-release subset (reported with its n; descriptive if n < 8).
If H1 or H2 fails for a model, it is reported as narrowing the gap, with the same prominence as the main result,
and added to the leaderboard. The A18 results are reported in the paper whatever the outcome.

## Procedure
1. Install the packages and download the two checkpoints; record versions and commits in RUNLOG.md.
2. Smoke test on calibration-period rows only (parts = cal) of two cells (pjm_2018, ercot_2021), as A17 D2:
   confirm the covariate interfaces, native quantile grids, speed and the leakage assertion. No evaluation-winter
   forecast is made or inspected before step 3.
3. Full run, parts cal + eval, all 38 cells; then make_subs.py and evaluate.py; then H1-H4.

## Compute
Windows machine (RTX 4060) preferred; it is unreachable on 2026-12-03, so the Mac (Apple M4; MPS for Chronos-2,
CPU for TimesFM as in A17) is used. Model weights may be deleted after scoring to free disk space.

## Outputs
a18/forecasts/{model}_{system}_{era}.npz, a18/submissions/{model}_{C0|C1}.csv.gz, evaluator results,
a18/results/a18_summary.csv, RUNLOG.md, DEVIATIONS.md.
