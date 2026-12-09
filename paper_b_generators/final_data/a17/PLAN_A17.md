# Plan A17: modern deep-learning and time-series foundation-model baselines on ColdSnap-38

Written 2026-12-02 before any A17 model was downloaded, fitted or run. SHA-256 fingerprint in PLAN_A17.sha256.
Nothing below will be changed after the first run; any deviation forced by software is logged in DEVIATIONS.md
with the reason, before results are inspected.

## Question
Does the event-coverage failure of ColdSnap-38 persist when the base forecast is a modern neural or pretrained
foundation model instead of the gradient-boosting forecaster L1 and the operators' forecasts?

## Data and information rule (identical to the benchmark release, benchmark/release/README.md)
For target local day d (America/New_York), issuance is 10:00 on d-1; load is available up to 07:00 on d-1.
Every A17 forecast for the 24 hours of day d is made once, from load at or before 07:00 on d-1 (UTC-exact),
and, where a model uses it, the day-ahead GEFS footprint temperature t2m_c of the target hours. Forecasts are
produced for every calibration-period and evaluation-winter day of the 38 cells. The PJM 2014 cell uses the
private load file, as in the paper.

## Models
M1 Chronos-Bolt (amazon/chronos-bolt-base), zero-shot, univariate load, context 2,048 h.
M2 TimesFM (google/timesfm, the latest 2.x checkpoint on Hugging Face at run time), zero-shot, univariate load,
   context 2,048 h, quantile head.
M3 QNN: a quantile multilayer perceptron trained per cell on the fit rows only (pinball loss over the 15
   benchmark quantile levels; inputs: t2m_c, hdh_c, hour of day, day of week, month, load at the 07:00 d-1
   cutoff, mean load of the 24 h before the cutoff; 2 hidden layers of 64, Adam, early stopping on the last
   10% of fit rows by time; 5 seeds averaged).
Exact model checkpoints (commit hashes), package versions and the GPU are recorded in RUNLOG.md at run time.
Foundation-model horizons: forecasts start at the hour after the cutoff and run to hour 24 of day d
(41 or 42 steps; only the 24 target hours are kept). Quantiles are taken at the 15 benchmark levels
(by interpolation of each model's native quantile grid where needed, recorded in RUNLOG.md).

## Calibrators
For each model: C0 (raw 5%/95%) and C1 (the benchmark reference calibrator on that model's calibration-period
forecasts). Nothing else. Scored with benchmark/release/evaluate.py, unchanged.

## Contamination
Pretrained models may have seen some of these load series. For M1 and M2 we additionally report every metric on
the events whose evaluation winter begins after the model's public release date (taken from the model card at
run time and recorded in RUNLOG.md). M3 is trained only on fit rows and needs no such subset.

## Hypotheses (fixed now; reported whatever the outcome)
H1 For each model under C1, mean event cov90 over the 38 events is at least 10 points below its mean winter
   cov90 (the gap persists).
H2 For each model under C1, at most 3 of the 23 large-gap events (as defined by the benchmark, from L1/C1) are
   repaired under conditions (a)-(d).
H3 For M1 and M2, H1 also holds on the post-release subset (reported with its n; descriptive if n < 8).
If H1 and H2 hold for all three models: the failure is reported as robust to modern forecasters. If any fails:
reported as a model that narrows the gap, with the same prominence, and added to the leaderboard.

## Outputs
a17/forecasts/{model}_{system}_{era}.parquet (quantiles per hour), a17/submissions/{model}_{C0|C1}.csv.gz,
evaluator results, RUNLOG.md, and a leakage check asserting that no load after the 07:00 d-1 cutoff entered any
forecast for day d.
