# Calibrated for the Winter, Not for the Cold Snap

**Code, plans, derived data and results for: "Calibrated for the Winter, Not for the Cold Snap: Chronological Evidence from 38 Extreme-Cold Events in Six U.S. Power Systems" (version 2.0.0).**

The study asks whether conformal 90% prediction intervals for day-ahead electricity load that are
calibrated on earlier winters remain calibrated in the next extreme-cold event, using only
information available at issuance (archived day-ahead GEFS weather, chronological training and
leave-one-winter-out cross-fitted calibration). It covers 38 weather-defined events in PJM, MISO,
ERCOT, SPP, NYISO and ISO-NE (2014-2026) and two base forecasts: a gradient-boosting quantile
forecaster (L1) and the operators' own EIA-930 day-ahead demand forecasts.

## Main results (version 2.0.0)

- Across 38 events, C1 (conformalized quantile regression) intervals cover 0.64 of event hours
  against 0.84 of winter hours: a gap of 20.3 percentage points (CR1 95% interval 10.0-30.5 over
  15 cold-outbreak clusters). The 13 events of the pre-specified primary design alone are
  inconclusive (12.9 pp, -5.0 to 30.8); the pooled analysis was not pre-specified.
- Intervals around the operators' day-ahead forecasts (36 events) show a gap of 18.2 pp
  (12.8-23.6), although those forecasts are more accurate than L1.
- About 92% of event misses lie above the interval. The out-of-event-selected recalibration
  repairs 3 of 23 large-gap events; calibrating on earlier cold events restores coverage only by
  widening intervals about 1.9-fold.

All numbers in the manuscript are produced by `six_systems_v2/code/make_numbers.py` and
`make_tables.py` from the files in `six_systems_v2/final_data/`.
`make_numbers.py` writes the full macro set (427 macros) to `WORKDIR/paper12/v12/numbers.tex`;
`six_systems_v2/paper_outputs/numbers.tex` holds the 256 macros the manuscript uses, and each
matches the regenerated value.

**Versions 1.0-1.2 are superseded.** Their headline claims (for example, that no calibrator repairs
any event, and that the direction of the leave-one-event-out bias depends on the system) came from
an earlier design and from a normaliser error and a mis-coded frontier condition that were later
corrected. They are kept below and in the earlier releases for the record only.

## Known issues

These limit how some results should be read. No committed result file has been changed because
of them.

1. **L2 (linear-leaf LightGBM) gives near-constant quantiles.** `fit_predict_L2` in
   `code/learners.py` (LightGBM with `linear_tree=True` and the `quantile` objective, parameters
   in `L2_PARAMS`) predicts almost the same value for every hour. Re-running the cheap v1 cell
   `code/job_fit.py --era 2022 --horizon HDA --learner L2` with lightgbm 4.7.0 reproduces the
   committed `code/results/frag_2022_HDA_L2.csv` byte for byte; in that run the median prediction ranges
   only from about 84,876 to 84,905 MW over all feature-valid hours of the era, while load ranges
   from about 58,500 to 149,600 MW. Consistent with this, the v1 L2 rows are identical for the
   day-ahead and one-hour horizons (`code/RESULTS_RUN1.md`, J1 table), and in version 2.0.0 the
   L2 90% interval width is about 53,640 MW for scopes C0, C0x, C1, C3, C4 and C6 of
   `six_systems_v2/results/a9_mac/a9_pjm_2022_L2_gefs.csv` (C2a, C2b and C7 widen it, up to
   about 63,183 MW), C1 event coverage equals C0 event coverage for all 13 L2 events, and the
   ERA5 and GEFS L2 summaries are almost identical
   (`six_systems_v2/final_data/a9_L23_summary.csv`). The cause has not been diagnosed. Results
   attributed to L2 (in v1, for example the J1 "same-direction replication by L2 or L3", and the
   L2 column of the v2 learner comparison (`six_systems_v2/paper_outputs/stab_learners_rows.tex`,
   middle column)) should not be read as an independent replication by a
   second forecaster.
2. **Short event windows give wide ranges.** The 2014 event has 72 valid hours and Elliott 96
   (`code/RESULTS_RUN1.md`, Populations). The 24-hour block-bootstrap ranges reported there for
   day-ahead L1 are correspondingly wide: uncalibrated cov90 0.125 with range 0.000-0.333 for
   2014 and 0.458 with range 0.104-0.792 for Elliott; C1 0.222 (0.000-0.528) and 0.562
   (0.146-0.938). Single-event coverages in v1 should be read with these ranges in mind.
3. **v1 day-ahead calibration uses labels after issuance.** In v1, features for the day-ahead
   arm are masked to the 10:00 issuance on the previous day (`code/features.py`,
   `_issuance_positions` and `build_masked_features`), but the event calibration set adds all
   evaluation hours strictly before the event start (`Job.cal_idx` in `code/job_fit.py`, called
   with the event start as cut-off in `Job.run`). Events start at 00:00, so for the first event
   day the calibration set includes the loads of 08:00-23:00 on the previous day, which the
   feature mask treats as not yet available at issuance. In addition, the v1 "day-ahead" arm
   uses observed ERA5 temperatures at the target hour, i.e. perfect-foresight weather; the
   frozen protocol states this (`preregistration/FREEZE_PROTOCOL.md`, §4), and amendments A3
   and A8 test forecast weather.
4. **What is verifiably pre-specified.** The v1 freeze protocol (`preregistration/`) and the v1
   results first appear in the same commit (74d631c, release v1.0.0), and the protocol has no
   external timestamp. An earlier 2014 forecasting run, whose reproduction the protocol lists
   as part of its evidence base, had already shown the event-window coverage drop before the
   freeze. The original prediction file of that run does not survive; the regeneration in
   `data/regen/README.md`, which stands in for it, gives vortex-window 90% coverage 68.1%
   against 86.3% for the full year. The A2-A4 plans were also first published together
   with their results (v1.1.0, abf8011), and the A12-A14 plans together with their results
   (v2.0.0, d8c4c20). Only the plans of A5 (pull request #3), A6-A8 (#5, with the A6
   populations in #6), A9 (#9) and A10-A11 (#10) were merged on GitHub before the pull requests
   that contain their results. That shows these plans were published before their results
   were published; it does not show that no result had been computed before the plan was
   written. The gaps between plan and result merges are short, and none of the plans has an
   external timestamp.

## Layout of version 2.0.0 (`six_systems_v2/`)

| Folder | Content |
|---|---|
| `code/` | Analysis scripts: data frames, model fitting per era (`run_cell_a9.py`, `a9_job.py`), operator-forecast runs (`run_a12.py`, `run_a14.py`), summaries and inference (`analyze_*.py`, `rev_*.py`), break rule (`spp_break_rule.py`), and the generators of the manuscript's numbers, tables and figures (`make_numbers.py`, `make_tables.py`, `make_figs.py`). Core forecasters and calibrators are in `code/` at the repository root. |
| `plans/` | Plans A12, A13 (and addendum) and A14 with their SHA-256 fingerprints. Plans A9-A11 are in `redesign_a9/`, `rapid_onset_a10/` and `more_grids_a11/`, published as pull requests before their analyses. |
| `results/` | Per-era result matrices (`a9_windows/`, fitted on Windows; `a9_mac/`, fitted on macOS), revision analyses (`analysis/`), operator-forecast results (`a12/`, `a14/`). |
| `final_data/` | The result files read by the manuscript generators. |
| `populations/` | Event, cold-spell and placebo windows for the four further systems (written before any model was fitted). |
| `weather/` | Extracted footprint-mean GEFS control forecasts (00 UTC, day-ahead) and ERA5 footprint series. |
| `paper_outputs/` | `numbers.tex`, generated table rows and figures. |

## Data not redistributed

Raw EIA-930 files can be downloaded from the U.S. Energy Information Administration (see
`DATA_SOURCES.md`). The 2010-2014 PJM metered load table used for the 2014 era is not
redistributed; `build_frames_a9.py` documents how it enters.

## Pre-specification

Which analyses were planned, when, and which are exploratory is documented in the manuscript
(Section 4.6) and its Supplementary Section S18. GitHub pull-request merge times are the external
timestamps for plans A5-A11; later plans have local fingerprints only.

---

# Earlier versions (1.0-1.2, superseded)

# PJM and MISO Cold-Spell Calibration Benchmark

**When Cold-Spell Calibration Fails to Transfer: A PJM and MISO Benchmark of Probabilistic Load Forecasting in Extreme Cold**

This repository contains the code, frozen protocol, derived data and full results for a benchmark
of probabilistic load forecasting under extreme cold. It asks a narrow question: can calibration
learned from cold weather observed *before* an extreme-cold event be transferred to that event,
under evaluation rules that respect what was knowable at the time?

The primary benchmark covers four PJM extreme-cold events — the January 2014 polar vortex,
February 2015 (an official-forecast error anchor only), the December 2017 – January 2018 cold snap
and Winter Storm Elliott (December 2022). Three forecasters (quantile gradient boosting,
linear-leaf LightGBM, a statistical location–scale model) are combined with five conformal-style
calibrators plus uncalibrated and proportionally expanded baselines, at a day-ahead horizon
(primary) and a one-hour oracle horizon, and judged twice: under strictly chronological evaluation
and under retrospective leave-one-event-out (LOEO) transfer. Version 1.1.0 adds a pre-specified
replication on MISO, a forecast-temperature sensitivity arm and the prior-winter calibration
sensitivity.

The design, event definitions, data splits, calibrator formulas and judgements were frozen in
writing before the primary results were computed (`preregistration/`). These files have no external
timestamp, so we describe the protocol as pre-specified rather than registered.

![Headline figure of version 1.2 (superseded)](figures/fig_headline.png)

*Figure and findings in this section belong to versions 1.0-1.2 and are superseded by
version 2.0.0 (see "Main results" above).*

## Headline findings of versions 1.0-1.2 (superseded)

- **Collapse.** Uncalibrated 90% intervals cover far fewer hours inside the events than over the
  full evaluation periods. Day-ahead quantile boosting: PJM 0.125 / 0.439 / 0.458 against
  0.657 / 0.583 / 0.550; MISO 0.140 / 0.222 / 0.281 against 0.499 / 0.546 / 0.544. Event coverage is
  below full-period coverage in all six events. In PJM the strictest form of the criterion
  (≥10 pp in all three events) narrowly missed on Elliott (+9.2 pp); in MISO it holds in all three.
- **Repair fails.** No calibrator selected without the target event passes the repair test
  (coverage within ±5 pp of nominal plus frontier, width and placebo conditions): 0 of 6
  learner × horizon cells in PJM and 0 of 6 in MISO.
- **Retrospective and chronological evaluation disagree.** In PJM, LOEO evaluation overstates the
  temperature-stratified Mondrian calibrators' mean event coverage by +11.6 and +21.2 pp
  (day-ahead, quantile boosting). In MISO the gaps are as large per event but change sign
  (means −4.0 and −5.3 pp), so the *direction* of the PJM bias does not replicate; the instability
  of LOEO numbers does.
- **Forecast temperature.** Replacing ERA5 temperature by archived GFS day-ahead forecasts for
  Elliott leaves uncalibrated event coverage unchanged in both systems (PJM 0.458, MISO 0.281).
- **The operator's own record.** PJM's day-ahead forecasts underestimated the peak of all four
  PJM events: −2,545 MW (−1.8%) in January 2014, −1,909 MW (−1.3%) in February 2015,
  −5,361 MW (−3.9%) in the 2017–18 snap and −8,878 MW (−6.6%) during Elliott. The EIA-930
  forecast for MISO missed by −3.8%, +4.6% (2019, a day with load management) and −2.8%.

## Repository layout

| Path | Contents |
|---|---|
| `preregistration/` | The frozen protocol (FREEZE_PROTOCOL v2 + Amendment A1) and the formula specification (METHODS_FORMULAS v2.1) that the code implements. |
| `code/` | The full experiment pipeline: data builders, preparation, learners, calibrators, fit jobs, LOEO transfer, reporting; the Run-1 report (`RESULTS_RUN1.md`); and the tidy result tables in `code/results/` (`results_matrix.csv`, `pinball_by_tau.csv`, per-cell fragments). |
| `data/events/` | Derived hourly PJM load series (from EIA-930) and ERA5 footprint-mean weather series (from the Open-Meteo archive) for the 2018/2022 eras. |
| `data/regen/` | Regenerated 2014 QR-GBT quantile forecasts for the full test year 2014, with their metric set. |
| `data/era2014/` | Placeholder and instructions for the assembled 2014 modelling table, which is not redistributed (see `DATA_SOURCES.md`). |
| `replication_miso/` | Amendment A4: pre-specified MISO replication — plan with SHA-256, code, derived data, results and verdict. |
| `sensitivity_forecast_temperature/` | Amendment A3 (post hoc): GFS forecast temperature for the 2022 era of PJM and MISO. |
| `code/job_mw.py`, `code/results/frag_mw_*` | Amendment A2: prior-winter calibration history sensitivity. |
| `ensemble_spread_c5/` | Amendment A5: pre-specified test of an ensemble-spread calibrator (C5) on archived GEFS; plan published before any data were downloaded, code, extracted GEFS temperatures and results (all criteria fail). |
| `extended_events_a6/` | Amendment A6: seven further cold events (PJM 2019; PJM and MISO 2024–2026), windows by weather rule. |
| `remedies_a7/` | Amendment A7: temperature-weighted conformal (C6) and conditional GPD tails (C7). |
| `forecast_weather_a8/` | Amendment A8: the benchmark refitted on archived day-ahead GEFS forecasts; extracted forecast data. |
| `figures/` | Every manuscript and supplement figure, with the scripts and plotted data that draw them (see `figures/README.md`). |
| `DATA_SOURCES.md` | Provenance of every dataset and how to rebuild each one from the public sources. |

## Reproducing the results

Requirements: Python 3.11+ with `numpy`, `pandas`, `scikit-learn`,
`lightgbm` and `scipy` (see `requirements.txt`). The reference run used
scikit-learn 1.5.0, pandas 2.1.4 and numpy 1.26.2; the seed is fixed
(42) throughout.

```bash
pip install -r requirements.txt

# 1. Data (2018/2022 derived series are already in data/events/;
#    to rebuild them from the raw sources, see DATA_SOURCES.md)
python code/build_data_events.py    # event windows (needs data/events/_raw_eia930/)
python code/build_data_spans.py all # training spans + evaluation windows

# 2. Build the 2014 modelling table per DATA_SOURCES.md and place it in
#    data/era2014/ (required for the 2014 era and for step 3)

# 3. Optional: regenerate the 2014 QR-GBT forecasts (data/regen/)
python code/regen_qr_gbt.py

# 4. Prepare era frames, fit all cells, run LOEO transfer, write the report
python code/prep_data.py
bash   code/run_seq.sh              # or code/run_all.sh for the parallel driver
#    (run_seq.sh calls code/job_fit.py per cell, then code/phase2_loeo.py
#     and code/report.py, regenerating code/results/*.csv and the report)
```

## Data

All inputs come from public sources: PJM metered load and PJM published
day-ahead load forecasts, the U.S. EIA Form 930 hourly balancing-authority
files, and ERA5 reanalysis served by the Open-Meteo archive. The derived
series computed from them are included under the repository license;
the assembled 2014 modelling table is documented but not redistributed.
Full details, including known measurement-basis differences (EIA-930
demand vs PJM metered load), are in `DATA_SOURCES.md`.

## Citation

If you use this benchmark, please cite the software using `CITATION.cff`
in this repository. Archived releases are deposited on Zenodo under the concept DOI
10.5281/zenodo.24010849, which is also the DOI given in `CITATION.cff` for version 2.0.0. A
concept DOI refers to all versions and resolves to the latest one; the version-specific DOI of
release 2.0.0 is not recorded in this repository.

## License

MIT — see `LICENSE`. Input data remain under their original terms
(EIA-930: U.S. government public data; ERA5: Copernicus / CC BY 4.0;
PJM data: PJM's published data terms).

## Contact

Dresden Goehner, Independent Researcher, Jurupa Valley, CA, USA —
dr.dresden0416@gmail.com
