# Plan A15: cross-system pooled, cold-triggered, asymmetric conformal calibration (C10)

Written 2026-11-28 before any C10 result was computed. Its SHA-256 fingerprint is recorded in PLAN_A15.sha256
and in the session log at the time of writing. Everything below is fixed before the first run.

## Motivation (from results already known)
- C1 covers 0.64 of event hours vs 0.84 of winter hours (38 events). Misses are mostly above the interval.
- The post hoc triggered event-stratum calibrator reached mean event cov 0.83, width ratio 1.08, placebo 0.89,
  but was poorly targeted (23 of 32 events outside [0.85, 0.95]) and repaired 1 of 19 large-gap events.
  Its cutoff came from a handful of earlier events of one system, so it was noisy.
- Temperature-stratified calibrators failed because the coldest stratum of one system holds too few scores.
Hypothesis: pooling cold-regime calibration scores across the six systems, after normalising each system's
scores by its calibration median absolute error, gives a stable cold-regime cutoff; using separate upper and
lower cutoffs lets the interval shift upward, where the misses are.

## Method C10 (primary)
For target system s, evaluation winter e, event start t0 (L1 forecaster, GEFS weather, A9 design, alpha = 0.10):
1. Base interval: the raw L1 5% and 95% quantile columns (lo0, hi0), as in C1.
2. Cold trigger: an hour is cold if its day-ahead forecast footprint temperature t2m_c is below the cell's cold
   threshold (2nd percentile of training temperature, prep_data.cold_threshold), exactly as in the triggered calibrator.
3. Pool: for every system s' (including s), the cell (s', e') with the largest e' <= e. Rows used: its calibration
   rows (part == "cal"); if e' == e, plus its evaluation rows strictly before t0; if e' < e, plus all its
   evaluation rows. Only cold rows (by that cell's own threshold) enter. Every row used precedes issuance of the
   target hours' winter or t0, so the pool is chronologically valid.
4. Scores, normalised by that cell's era_scale_abs (median absolute error of the calibration set):
   upper u = (y - hi0)/scale, lower l = (lo0 - y)/scale.
5. Cutoffs: q_u = order_statistic_Q(u_pool, 0.05), q_l = order_statistic_Q(l_pool, 0.05). No expansion-only
   floor, so the interval may shift. Cold hours of the target: [lo0 - q_l*scale_t, hi0 + q_u*scale_t], with
   scale_t the target cell's era_scale_abs at the same cut. Other hours: C1 unchanged.
For winter and placebo scopes, t0 is the scope start, as in rev_trigger.py.

## Variants (secondary, to attribute the effect)
- C10-own: as C10 but pooling the target system only.
- C10-sym: as C10 but one symmetric CQR score max(l, u) with order_statistic_Q(., 0.10), expansion-only.

## Evaluation (same code path and definitions as rev_trigger.py / the paper)
Per event: event cov90, winter cov90, winter width ratio vs C1, placebo cov90, repair conditions (a)-(d) with (b)
at equal headroom against C0x. All 38 events (L1, GEFS). Comparators: C1 and the triggered calibrator.

## Success criteria (all must hold to call C10 an effective remedy)
S1 mean event cov90 over the 38 events >= 0.80.
S2 winter width ratio: median <= 1.15 and max <= 1.35.
S3 mean placebo cov90 <= 0.95 and mean winter cov90 within [0.85, 0.95].
S4 among the 23 events with a C1 gap of at least 10 pp, C10 repairs (all four conditions) more events than both
   the out-of-event selected calibrator (3) and the triggered calibrator (1 of its 19), i.e. at least 4.
S5 fewer events outside [0.85, 0.95] than the triggered calibrator on the same events.
If S1-S5 hold: report as a positive, prospectively specified result. If not: report as a negative result in the
supplement, with the same prominence as here. No threshold, pool rule or trigger will be changed after results.
