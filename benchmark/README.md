# ColdSnap-38: a chronological benchmark for calibrating day-ahead load intervals in extreme cold

ColdSnap-38 asks one question: **can a day-ahead 90% load interval keep its coverage during an extreme-cold
event, without becoming too wide for the rest of the winter?** It contains 38 extreme-cold events in six U.S.
power systems (PJM, MISO, ERCOT, SPP, NYISO, ISO-NE), winters 2014-2026, each with the full evaluation
winter, a calibration block, matched placebo windows and a fixed base forecast.

On this benchmark, every calibrator we tried, including two pre-registered cold-specific remedies (C10,
C11), restores nominal coverage in at most a handful of events. See `leaderboard.csv`.

## Contents

| Path | What it is |
|---|---|
| `data/{system}_{era}.csv.gz` | one row per hour: `ts_utc`, `ts_local` (America/New_York), `part` (`fit`, `cal`, `eval`), `load_mw`, `t2m_c` (footprint-mean 2 m temperature from the archived GEFS control run issued on day *d*−1), `hdh_c`, 15 base-forecast quantiles `q0.01`…`q0.99`, `operator_forecast_mw` (EIA-930 day-ahead demand forecast) |
| `meta.json` | per cell: event window, cold threshold, placebo windows, withheld rows |
| `cs38/` | data access, scopes, reference calibrator C1 |
| `evaluate.py` | the scorer |
| `baselines/make_baselines.py` | reference submissions C0, C1, Triggered, C10, C11 from the released data only |
| `tools/rebuild_pjm2014.py` | rebuilds the one withheld load series (see Licensing) |

`era` is the January year of the evaluation winter (1 December to end of February). Quantiles are blank on
`fit` rows (in-sample). The base forecast is the paper's gradient-boosted quantile model (L1) driven by
archived GEFS forecasts; you may replace it with your own model. A model trained on `fit` rows only keeps its
`cal`-row predictions out of sample, but it never sees a winter hour. L1 itself is fitted on `fit` and `cal`
rows, and its `cal`-row quantiles are leave-one-winter-out cross-fitted (each earlier winter predicted by a
model refitted without it); do the same if your model should learn from earlier winters.

## Task

For every cell, submit `lo90` and `hi90` for every scored hour of three scopes:

* `event`: the event window;
* `winter`: the whole evaluation winter;
* each placebo id in `meta.json` (cold-free windows of equal length).

Scored hours are `eval` rows with a load value and all 15 quantiles. Submission columns:
`system, era, scope, ts_utc, lo90, hi90`.

**Information rule.** For a scope that starts at local time *t0* (`event`, placebo), you may use load from
`fit` and `cal` rows and from `eval` rows strictly before *t0*. For `winter`, no `eval` load. Within a scope,
an hour on local day *d* may also use load observed up to 07:00 America/New_York on *d*−1 (issuance 10:00
on *d*−1, load available to issuance minus 3 h), from any system. Weather forecasts (`t2m_c`) and base
quantiles are issued day-ahead and may be used for the hour itself. Submissions must come with code; the
scorer cannot check the rule.

## Scoring

`python evaluate.py submission.csv.gz` reports, per cell and on average:

* `event_cov`: share of event hours inside the interval (nominal 0.90);
* `event_cov_large_gap`: the same over the 23 events where C1 loses at least 10 points of coverage relative
  to its own winter coverage;
* `winter_cov`, `placebo_cov`, `width_ratio` (mean winter width relative to C1);
* `upper_exc`: share of event hours above `hi90`;
* `is_event`, `is_winter`: interval (Winkler) score of the 90% interval, `(hi-lo) + 20*(lo-y)+ + 20*(y-hi)+`,
  averaged over the scope's hours and divided by the cell's calibration scale (median absolute error of the
  median forecast on the calibration rows), so that cells can be averaged; lower is better;
* `pin95_event`, `pin95_winter`: pinball loss of `hi90` at level 0.95, in the same units.

An event counts as **repaired** when (a) event coverage is in [0.85, 0.95], (b) upper exceedance is below that
of the base interval stretched around its median to the same mean headroom, (c) winter width ratio ≤ 1.35 and
(d) placebo coverage ≤ 0.95. The headline numbers are `event_cov`, `is_event` and `is_winter`, and the repaired
count. `event_cov_large_gap` is a diagnostic only: the 23 events are selected by the outcome of C1, so any
method whose errors differ from C1's gains on that set by selection alone. The leaderboard is ranked by
`event_cov`.

## Reproducing the paper

```bash
python baselines/make_baselines.py --load-dir loads
for m in C0 C1 Triggered C10 C11; do python evaluate.py submissions/$m.csv.gz --load-dir loads; done
```

With the rebuilt PJM 2014 load these reproduce the paper's per-event values exactly (coverage identical in all
38 cells; repaired flags identical). Without it, `pjm_2014` is skipped (37 cells) and Triggered loses
`pjm_2018`, whose only earlier event is 2014.

## Licensing

Load and operator forecasts are from EIA-930 (U.S. government, public domain); weather forecasts are NOAA GEFS
(public domain). PJM metered load before July 2015 (cell `pjm_2014`) is not redistributed; rebuild it with
`tools/rebuild_pjm2014.py`, which checks the result against the paper's series. Code: MIT. Data compilation:
CC BY 4.0.

## Provenance

`build_scripts/` holds the scripts that built this release and the leaderboard from the research workspace (`export.py`, `make_leaderboard.py`). They need the research code and private files and are included for transparency only; users of the benchmark need neither.
