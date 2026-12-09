"""Applied Energy version: trade-off figure (fig6_tradeoff.pdf). Usage: make_figs_ae.py WORKDIR"""
import sys, os
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
W = sys.argv[1]; D = f"{W}/final_data"; V = os.environ.get("VDIR", "v16"); O = f"{W}/paper12/{V}/figs"
sys.path.insert(0, f"{W}/paper12"); import ae_data as X
EV, WI, INK, MUTED, GOOD = "#D55E00", "#0072B2", "#1f1f1f", "#8a8a8a", "#009E73"
plt.rcParams.update({"font.family": "serif", "font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "pdf.fonttype": 42})
T = X.tradeoff(D)
if V != "v16":
    CE = pd.read_csv(f"{D}/a16_c11.csv"); CE = CE[CE.variant == "C11"]
    T = pd.concat([T, pd.DataFrame(dict(system=CE.system, era=CE.era, method="C11", event_cov=CE.event_cov, winter_cov=CE.winter_cov, width_ratio=CE.width_ratio, placebo_cov=CE.placebo_cov, event_inf=0, winter_inf=0))], ignore_index=True)
c1 = T[T.method == "C1"].set_index(["system", "era"]); big = c1.index[(c1.winter_cov - c1.event_cov) >= 0.10]
S = X.summary(T, big).set_index("method")
fam = {"C0": "none", "C0x": "season", "C1": "season", "C2a": "season", "C2b": "season", "C3": "season", "C4": "season", "C6": "season", "C7": "season",
       "C9": "event", "Past events": "event", "Triggered": "event", "C10": "event", "C11": "event"}
col = {"none": MUTED, "season": WI, "event": EV}
fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.9), gridspec_kw=dict(width_ratios=[1, 1.15], wspace=0.28))
def panel(ax, xlim, ylim, offs, show):
    ax.axhline(0.90, ls="--", color=MUTED, lw=0.8); ax.axhline(S.loc["C1", "winter_cov"], ls=":", color=WI, lw=0.8)
    for m, r in S.iterrows():
        x = r.width_med; c = col[fam[m]]
        if not (xlim[0] <= x <= xlim[1]): continue
        ax.plot([x, x], [r.event_cov_big, r.event_cov], color=c, lw=0.8, alpha=0.5, zorder=1)
        ax.scatter([x], [r.event_cov], s=34, facecolor="white" if r.n_inf_winter > 0 else c, edgecolor=c, lw=1.3, zorder=3)
        ax.scatter([x], [r.event_cov_big], s=13, marker="v", color=c, zorder=3, alpha=0.8)
        if m in offs:
            dx, dy = offs[m]
            ax.annotate(m + (f" (n={int(r.n)})" if r.n < len(c1) else ""), (x, r.event_cov), xytext=(dx, dy), textcoords="offset points",
                        fontsize=8, color=c, ha="right" if dx < 0 else "left", va="center")
    ax.set_xlim(*xlim); ax.set_ylim(*ylim); ax.grid(color="#ececec", lw=0.6); ax.set_axisbelow(True)
ax = axs[0]
panel(ax, (0.65, 2.0), (0.3, 1.0), {"C0": (6, 0), "Past events": (-6, 0)}, True)
ax.add_patch(plt.Rectangle((0.98, 0.47), 0.20, 0.40, fill=False, ls="-", lw=0.6, ec=MUTED)); ax.text(1.0, 0.875, "(b)", fontsize=7, color=MUTED, va="bottom")
ax.text(1.99, 0.905, "nominal 0.90", fontsize=8, color=MUTED, ha="right", va="bottom")
ax.text(1.80, S.loc["C1", "winter_cov"] - 0.006, "C1, winter", fontsize=8, color=WI, ha="right", va="top")
ax.set_title("(a) All methods", loc="left", fontsize=9)
ax.set_xlabel("Winter width relative to C1 (median)"); ax.set_ylabel("Event coverage of the 90% interval (mean)")
ax = axs[1]
panel(ax, (0.98, 1.18), (0.47, 0.87), {"C1": (6, 0), "C4": (6, 0), "C7": (-6, 0), "C2b": (6, -3), "C6": (6, -2), "C2a": (6, 0), "C3": (6, 0),
                                        "C0x": (6, 0), "C9": (-6, 0), "C10": (6, 0), "Triggered": (-6, 0), "C11": (8, 4)}, True)
ax.set_title("(b) Detail", loc="left", fontsize=9); ax.set_xlabel("Winter width relative to C1 (median)")
from matplotlib.lines import Line2D
h = [Line2D([], [], marker="o", ls="", color=col["season"], label="Calibrated on the season"),
     Line2D([], [], marker="o", ls="", color=col["event"], label="Uses earlier events or recent errors"),
     Line2D([], [], marker="o", ls="", color=MUTED, label="Uncalibrated"),
     Line2D([], [], marker="o", ls="", mfc="white", mec=INK, label="Infinite in some winter hours"),
     Line2D([], [], marker="v", ls="", color=INK, label=f"Mean over the {len(big)} large-gap events (19 if an earlier event is needed)")]
fig.legend(handles=h, frameon=False, fontsize=8, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.1))
fig.savefig(f"{O}/fig6_tradeoff.pdf", bbox_inches="tight"); fig.savefig(f"{W}/a15/fig6_tradeoff_preview_{V}.png", dpi=160, bbox_inches="tight"); plt.close(fig)
print("fig6 written")
