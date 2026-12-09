# rev2: revision analyses (post hoc)

Analyses added in the manuscript revision after an AI-generated review. None was planned in advance;
all but `rev_oracle_fc.py` use the benchmark's released data (`benchmark/`) and its scorer (`benchmark/evaluate.py`).

* `scripts/rev_extrap.py` — coverage by the rank of the day-ahead forecast temperature among all hours of
  the cell's training history (earlier winters included), and for hours with load above the highest load
  of all earlier winters. It also scores the A18 submissions (`foundation_weather_a18/`) when they are present.
* `scripts/rev_strata.py` — gap by period, leave-one-outbreak-out, outbreak weighting, ex-ante strata.
* `scripts/rev_levels.py` — operational shortfall at the 80/90/95/98% C1 levels.
* `scripts/rev_oracle_fc.py` — the ERA5 oracle arm on all 38 events and the forward-chaining calibration variant,
  each against the main GEFS arm (outbreak-cluster bootstrap), and the GEFS-minus-ERA5 temperature error per event.
  Unlike the scripts above, its inputs are cell results of the study pipeline: `six_systems_v2/code/run_rev3.py`
  runs `run_cell_a9.py` for the 25 new ERA5 cells and for the 38 forward-chaining cells (`DESIGN=FC`: each earlier
  winter is predicted only from training hours before it; a winter with under ~one year of earlier data is dropped).
  The per-cell outputs are in `results/rev3_cells/`.
* `results/` — their outputs; `results/a17_scores/` re-scores the A17 submissions with the interval score
  and upper pinball loss.

Scripts take the working directory as their argument and expect the layout of the research workspace
(`benchmark/release`, `benchmark/work_subs`, `a17/submissions`); adjust the paths at the top of each script.
The 2014 PJM load is read from a private file and is not redistributed (see `benchmark/tools`).
