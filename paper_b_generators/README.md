# Generators of the manuscript's numbers, tables and figures

`make_numbers.py` writes every number quoted in the manuscript as a LaTeX macro (`numbers.tex`, the version used for
the submitted manuscript); `make_tables.py`, `make_figs.py`, `make_figs_ae.py` and `make_graphical_abstract.py` write
the tables and figures. They supersede `six_systems_v2/code/make_numbers.py`, which covers only the analyses up to
version 2.0.0.

Inputs are the result files in `final_data/` (copies of the results in the analysis folders of this repository:
`six_systems_v2/`, `remedies_a15_a16/`, `modern_forecasters_a17/`, `foundation_weather_a18/`, `rev2/`, `rev4/`) and
the leaderboard in `benchmark/`. The hourly PJM 2014 series used for one supplementary figure is metered load that is
not redistributed, so that figure cannot be rebuilt from this folder.

The scripts were run as `VDIR=<manuscript folder> python make_numbers.py WORKDIR`, with `WORKDIR` containing
`final_data/`, `benchmark/release/` (this repository's `benchmark/`) and the A9 code as `a9/`.
