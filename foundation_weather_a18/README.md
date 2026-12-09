# A18: foundation models given the day-ahead weather forecast (pre-specified)

Plan `results/PLAN_A18.md`, fingerprinted (SHA-256 and UTC time in `results/`) before any A18 model was downloaded or run.
Chronos-2 and TimesFM 2.5 (covariate interface) forecast each target day zero-shot from load up to the benchmark's
07:00 d-1 cutoff, with the benchmark's day-ahead forecast temperature and heating degree hours as covariates; C0 and C1
submissions are scored by `benchmark/evaluate.py` unchanged. Run log and environment notes: `results/RUNLOG.md`,
`results/DEVIATIONS.md`.

* `scripts/run_a18.py` — forecasts (needs `modern_forecasters_a17/scripts/a17_common.py` and `run_fm.py`).
* `scripts/analyze_a18.py` — submissions, scoring, hypotheses H1-H4 (`results/a18_summary.csv`).
* `scripts/boot_a18.py` — post hoc outbreak bootstrap of the gap and its difference from L1 (`results/a18_boot.csv`).
* `scripts/run_c2u.py`, `scripts/analyze_c2u.py` — post hoc univariate Chronos-2 (no covariates) and its paired comparison (`results/c2u_summary.csv`; DEVIATIONS); like `run_a18.py` it expects the A17 scripts and result folders alongside.
* `scripts/leak_replay_a18.py` — reruns the leakage assertion for the first TimesFM process, stopped before its final check (`results/log_leak_replay_part0.txt`; DEVIATIONS E4).
* `submissions/` — the scored C0/C1 submissions.
