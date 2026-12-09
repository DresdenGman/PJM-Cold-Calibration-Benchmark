"""Graphical abstract for paper B (Applied Energy): 1328 x 531 aspect, written at 3x.
Values are read from VDIR/numbers.tex so they always match the paper. Usage: VDIR=v17 python3 make_graphical_abstract.py"""
import os, re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); V = os.environ.get("VDIR", "v17")
N = dict(re.findall(r"\\newcommand\{\\(\w+)\}\{([^}]*)\}", open(f"{HERE}/{V}/numbers.tex").read()))
f = lambda k: float(N[k])
import csv
_q = {r["calibrator"]: r for r in csv.DictReader(open(f"{HERE}/../final_data/a17/a17_summary.csv")) if r["model"] == "qnn"}["C1"]
ROWS = [("Gradient boosting", f("allMeanPer"), f("allMeanEv")),
        (f"Operators (n = {N['opAllN']})", f("opAllPer"), f("opAllEv")),
        ("Chronos-Bolt", f("fmChWin"), f("fmChEv")),
        ("TimesFM 2.5", f("fmTfWin"), f("fmTfEv")),
        ("Quantile neural net", float(_q["winter_cov"]), float(_q["event_cov"]))]
if "xfCcEv" in N: ROWS.append(("Chronos-2 + weather", f("xfCcWin"), f("xfCcEv")))
WIN, EVT, INK, INK2, GRID = "#257de0", "#f47230", "#1f1f1f", "#5f5f5f", "#e6e6e6"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11})

# Drawn at its print size: 13 cm wide (Elsevier: readable at 13 cm), so 6.5 pt is the smallest text on the page.
fig = plt.figure(figsize=(13 / 2.54, 5.6 / 2.54), dpi=600)
fig.text(0.02, 0.955, "Calibrated for the winter, not for the cold snap", fontsize=10, weight="bold", color=INK, va="top")
fig.text(0.02, 0.865, f"Conformal 90% load intervals calibrated on earlier winters, issued day-ahead with forecast weather;\n"
         f"{N['nAllEvents']} extreme-cold events in 6 U.S. power systems, 2014\u20132026", fontsize=6.5, color=INK2, va="top")
# ---- dumbbell, winter vs event coverage
A = fig.add_axes([0.235, 0.15, 0.40, 0.52])
ys = list(range(len(ROWS)))[::-1]
for y, (lab, w, e) in zip(ys, ROWS):
    A.plot([e, w], [y, y], color="#c8c8c8", lw=1.2, zorder=1, solid_capstyle="round")
    A.scatter([w], [y], s=16, color=WIN, zorder=3, edgecolors="white", linewidths=0.8)
    A.scatter([e], [y], s=16, color=EVT, zorder=3, edgecolors="white", linewidths=0.8)
    A.text(e - 0.017, y, f"{e:.2f}", ha="right", va="center", fontsize=6.5, color=INK)
    A.text(w + 0.017, y, f"{w:.2f}", ha="left", va="center", fontsize=6.5, color=INK, zorder=4, bbox=dict(boxstyle="square,pad=0.05", fc="white", ec="none"))
A.axvline(0.90, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=0)
A.text(0.90, len(ROWS) - 0.75, "nominal", ha="center", va="bottom", fontsize=6.5, color=INK2)
A.set_yticks(ys); A.set_yticklabels([r[0] for r in ROWS], fontsize=7, color=INK)
A.set_xlim(0.36, 1.0); A.set_ylim(-0.5, len(ROWS) - 0.2)
A.set_xticks([0.4, 0.6, 0.8, 0.9, 1.0]); A.tick_params(axis="x", colors=INK2, labelsize=6.5, length=0, pad=2)
A.tick_params(axis="y", length=0, pad=2)
A.grid(axis="x", color=GRID, lw=0.5); A.set_axisbelow(True)
for sp in A.spines.values(): sp.set_visible(False)
A.set_xlabel("Share of hours inside the 90% interval", fontsize=6.5, color=INK2, labelpad=2)
A.scatter([], [], color=WIN, label="Whole winter", s=16); A.scatter([], [], color=EVT, label="Cold event", s=16)
A.legend(loc="lower left", bbox_to_anchor=(-0.02, 0.99), ncol=2, frameon=False, fontsize=7, handletextpad=0.2, columnspacing=1.0, borderaxespad=0)
# ---- right: what fails and what is released
fig.text(0.675, 0.66, "Recalibration does not fix it", fontsize=7, weight="bold", color=INK, va="top")
fig.text(0.675, 0.585, f"{N['bmNlead']} calibrators, incl. two\nremedies fixed in advance:\nnone repairs more than\n{N['bmBestRepBig']} of {N['bmBigN']} large-gap events", fontsize=6.5, color=INK2, va="top", linespacing=1.35)
fig.text(0.675, 0.33, "Open benchmark ColdSnap-38", fontsize=6.8, weight="bold", color=INK, va="top")
fig.text(0.675, 0.255, f"{N['bmRows']} million hourly rows,\narchived weather and operator\nforecasts, information rule, scorer", fontsize=6.5, color=INK2, va="top", linespacing=1.35)

out = f"{HERE}/{V}/figs/graphical_abstract"
fig.savefig(out + ".png", dpi=600, facecolor="white"); fig.savefig(out + ".pdf", facecolor="white")
print("written", out + ".png")
