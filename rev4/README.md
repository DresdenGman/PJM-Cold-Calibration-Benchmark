# rev4: post hoc analyses prompted by review

* `scripts/online_cal.py`: online calibrators on the released benchmark files under its information rule (labels up to
  07:00 Eastern on d-1, state frozen within the day): ACI with step sizes 0.002-0.05 and online quantile tracking
  (the proportional term of conformal PID control) with five learning rates; each released label updates the state with the miss of the interval issued for that hour. Run with `--load-dir` pointing to the folder of
  rebuilt load files, as for the benchmark's baselines; then score each submission with `benchmark/release/evaluate.py` and summarise with
  `scripts/summarize_online.py` (`results/online_summary.csv`).
* `scripts/robust_clusters.py`: the pooled C1 gap without the Uri (Feb 2021) and Elliott (Dec 2022) outbreaks, with the
  main analysis's CR1 interval and exact sign-flip test (`results/robust_clusters.csv`).
* Univariate Chronos-2 is in `foundation_weather_a18/` (`run_c2u.py`, `analyze_c2u.py`).
* `scripts/null_windows_ops.py` (added in 2.1.0, post hoc): base rate of the operational statistics. For each event, the
  share of same-length windows of the same winter in which load exceeds the upper end of the C1 interval at least once,
  and the headroom needed to cover every hour (`results/null_ops.csv`; PJM 2014 is skipped because its load is not
  redistributed).
