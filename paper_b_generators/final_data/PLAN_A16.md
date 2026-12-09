# Plan A16: shifting the interval by the realised errors of other systems already in the cold (C11)

Written 2026-12-02 before any C11 result was computed. SHA-256 fingerprint in PLAN_A16.sha256. Nothing below
will be changed after the first run.

## Motivation (from results already known)
- Most of the recoverable event shortfall is a displaced median forecast (oracle recentring raises mean coverage
  in the 23 large-gap events from 0.49 to 0.75), but the displacement is not known at issuance from the target
  system's own past week (C9) or from pooled cold-hour scores (C10).
- Cold outbreaks reach several systems, often on different days. When a target system's day-ahead forecast is
  issued, other systems may already be in the same outbreak, and their realised forecast errors are known.
Hypothesis: the normalised error of the median forecast in other systems' recent cold hours, known at issuance,
predicts the displacement in the target system's cold hours.

## Information set (identical for every system; all frames are on America/New_York time)
For target local day d, issuance is 10:00 on day d-1 and load is available up to issuance minus 3 hours
(the frozen features.py rule, avail = issuance position - 3). Call this cutoff c(d), in UTC.

## Method C11 (primary)
For target system s, evaluation winter e (L1 forecaster, GEFS weather, A9 design, alpha = 0.10):
1. Cold hours: forecast footprint temperature below the cell's cold threshold (2nd percentile of training
   temperature), as for the triggered calibrator and C10.
2. Upstream signal for day d: for every other system s' with an evaluation cell for the same winter e, take its
   evaluation rows with ts_utc in (c(d) - 24 h, c(d)] that are cold by its own threshold and have finite load.
   If at least 6 such hours exist, its signal is the mean of (y - q50)/scale_s' over them, where q50 is its L1
   median and scale_s' its era_scale_abs over its calibration rows. U(d) is the mean of the available signals,
   and 0 if none is available.
3. Interval: in cold hours of the target, the C1 interval shifted by U(d) * scale_t (target's era_scale_abs at
   the same cut as C1); elsewhere C1 unchanged.

## Variants (secondary)
- C11-own: as C11, but the signal comes only from the target system's own cold hours in (c(d) - 24 h, c(d)].
- C11-both: mean of the C11 and C11-own signals that are available (0 if neither).

## Evaluation (same code path and definitions as rev_trigger.py and a15/run_c10.py)
All 38 events: event cov90, winter cov90, winter width ratio vs C1, placebo cov90, upward exceedance, repair
conditions (a)-(d) with (b) at equal headroom against C0x. Also reported: share of event hours where U(d) != 0.

## Success criteria for C11 (all must hold to call it an effective remedy)
S1 mean event cov90 over the 38 events >= 0.80.
S2 winter width ratio: median <= 1.15 and maximum <= 1.35 (the interval width is unchanged by construction;
   this guards against implementation errors).
S3 mean placebo cov90 <= 0.95 and mean winter cov90 within [0.85, 0.95].
S4 at least 4 of the 23 large-gap events repaired (all four conditions).
S5 fewer events outside [0.85, 0.95] than the triggered calibrator on the 32 events where both are defined.
Secondary hypothesis H-up: C11 has higher mean event cov90 than C11-own over the 23 large-gap events.
If S1-S5 hold: reported as a positive, prospectively specified result. If not: reported as a negative result with
the same prominence. No threshold, window, minimum-hour rule or trigger will be changed after results.
