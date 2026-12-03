# rev2: revision analyses (post hoc)

Analyses added in the manuscript revision after an AI-generated review. None was planned in advance;
all use the benchmark's released data (`benchmark/`) and its scorer (`benchmark/evaluate.py`).

* `scripts/rev_extrap.py` — coverage by the rank of the day-ahead forecast temperature among all hours of
  the cell's training history (earlier winters included), and for hours with load above the highest load
  of all earlier winters.
* `scripts/rev_strata.py` — gap by period, leave-one-outbreak-out, outbreak weighting, ex-ante strata.
* `scripts/rev_levels.py` — operational shortfall at the 80/90/95/98% C1 levels.
* `results/` — their outputs; `results/a17_scores/` re-scores the A17 submissions with the interval score
  and upper pinball loss.

Scripts take the working directory as their argument and expect the layout of the research workspace
(`benchmark/release`, `benchmark/work_subs`, `a17/submissions`); adjust the paths at the top of each script.
The 2014 PJM load is read from a private file and is not redistributed (see `benchmark/tools`).
