"""All v12 tables from the result files (written to v12/tab_*.tex). Usage: make_tables.py WORKDIR"""
import re, sys, os, json, glob
import numpy as np, pandas as pd
W = sys.argv[1]; D = f"{W}/final_data"; T = f"{W}/paper12/{os.environ.get("VDIR", "v12")}"; R = f"{W}/repo"
sys.path.insert(0, f"{W}/a9"); import a9_common as A
NAME = {2014: "2014 vortex", 2018: "2017--18 snap", 2019: "2019 vortex", 2020: "2019--20", 2021: "2021 Uri", 2022: "2022 Elliott", 2023: "2023 cold", 2024: "2024 cold", 2025: "2025 cold", 2026: "2026 cold"}
SYS = {"pjm": "PJM", "miso": "MISO", "ercot": "ERCOT", "spp": "SPP", "nyiso": "NYISO", "isone": "ISO-NE"}
def nm(s, e):
    if s in ("ercot", "spp", "nyiso", "isone"):          # A11 windows are rule-selected: name them by date
        a = pd.Timestamp(A.events(s)[str(e)]["start"]); lab = f"{a.strftime('%b')} {a.year}"
        if s in ("ercot", "spp") and int(e) == 2021: lab += " (Uri)"
        if a.year == 2022 and a.month == 12: lab += " (Elliott)"
        return lab
    return NAME[int(e)]
def win(s, e):
    ev = A.events(s)[str(e)]; a = pd.Timestamp(ev["start"]); b = pd.Timestamp(ev["end"]) - pd.Timedelta(days=1)
    if a.year != b.year: return f"{a.strftime('%b')} {a.day}, {a.year}--{b.strftime('%b')} {b.day}, {b.year}"
    if a.month != b.month: return f"{a.strftime('%b')} {a.day}--{b.strftime('%b')} {b.day}, {b.year}"
    return f"{a.strftime('%b')} {a.day}--{b.day}, {b.year}"
f3 = lambda x: f"{x:.3f}"
# ---- Table: design factorial (A13), C1 event / period cov90 per event
F = pd.read_csv(f"{D}/a13_events.csv"); rows = []
c = lambda r, k: "--" if pd.isna(getattr(r, f"{k}_ev")) else f"{getattr(r, k + '_ev'):.2f} / {getattr(r, k + '_per'):.2f}"
for r in F.itertuples():
    rows.append(f"{SYS[r.system]} & {nm(r.system, r.era)} & " + " & ".join(c(r, k) for k in ["SA", "LA", "SW", "LW"]) + " \\\\")
open(f"{T}/tab_design_rows.tex", "w").write("\n".join(rows) + "\n")
# ---- Table: calibrators x 13 events (A9, GEFS, L1)
E = pd.read_csv(f"{D}/a9_events_L1_gefs.csv"); cals = ["C0", "C0x", "C1", "C2a", "C2b", "C3", "C4", "C6", "C7"]
rows = []
for r in E.itertuples():
    cells = []
    for c in cals:
        v = getattr(r, f"ev_{c}"); i = getattr(r, f"inf_{c}")
        cells.append(f"{v:.2f}" + (f"$^{{{i}}}$" if i else ""))
    rows.append(f"{SYS[r.system]} & {nm(r.system, r.era)} & " + " & ".join(cells) + " \\\\")
open(f"{T}/tab_cal_rows.tex", "w").write("\n".join(rows) + "\n")
# ---- Table: events (13 + 24)
rows = []
for r in E.itertuples():
    src = "report" if (r.system, str(r.era)) in [("pjm", "2014"), ("pjm", "2018"), ("pjm", "2022"), ("miso", "2018"), ("miso", "2019"), ("miso", "2022")] else "rule"
    rows.append(f"{SYS[r.system]} & {nm(r.system, r.era)} & {win(r.system, r.era)} & {src} \\\\")
A11 = pd.read_csv(f"{D}/a11_events.csv")
for r in A11.itertuples():
    rows.append(f"{SYS[r.system]} & {nm(r.system, r.era)} & {win(r.system, r.era)} & rule \\\\")
open(f"{T}/tab_events_rows.tex", "w").write("\n".join(rows) + "\n"); open(f"{T}/stab_events_rows.tex", "w").write("\n".join(rows) + "\n")   # Table S1
# ---- Table: A11 per event
rows = [f"{SYS[r.system]} & {nm(r.system, r.era)} & {int(r.n)} & {r.c0_ev:.2f} & {r.c1_ev:.2f} & {r.c1_per:.2f} & ${r.gap_c1:+.1f}$ & {r.chat} {r.chat_cov:.2f} \\\\" for r in A11.itertuples()]
open(f"{T}/tab_a11_rows.tex", "w").write("\n".join(rows) + "\n")
# ---- Table: operator (A12)
O = pd.read_csv(f"{D}/a12_summary.csv")
rows = [f"{SYS[r.system]} & {nm(r.system, r.era)} & {r.c1_ev:.2f} & {r.c1_per:.2f} & ${r.gap:+.1f}$ & {r.model_c1_ev:.2f} & {r.chat} {r.chat_cov:.2f} \\\\" for r in O.itertuples()]
open(f"{T}/tab_op_rows.tex", "w").write("\n".join(rows) + "\n")
# ---- Table: shortfall (A9, GEFS, L1): C0, C1, best finite calibrator
OPS = pd.read_csv(f"{D}/ops_a9_gefs.csv"); rows = []; srows = []
for (s, e), g in OPS.groupby(["system", "era"], sort=False):
    g = g.set_index("calibrator")
    fin = g[(g.inf_hours == 0) & (~g.index.isin(["C0", "C1"]))]
    b = fin.sort_values("shortfall_mwh").index[0]
    rows.append(f"{SYS[s]} & {nm(s, e)} & {int(g.loc['C1','exceed_hours'])}/{int(g.loc['C1','hours'])} & {g.loc['C1','max_shortfall_mw']/1000:.1f} & {g.loc['C1','max_shortfall_pct_peak']:.1f} & {g.loc['C1','shortfall_mwh']/1000:.0f} \\\\")
    srows.append(f"{SYS[s]} & {nm(s, e)} & {b} & {g.loc[b,'max_shortfall_mw']/1000:.1f} & {g.loc[b,'shortfall_mwh']/1000:.0f} & {g.loc[b,'extra_headroom_mw']/1000:.1f} \\\\")
order = {("pjm", 2014): 0}
open(f"{T}/tab_ops_rows.tex", "w").write("\n".join(rows) + "\n"); open(f"{T}/stab_ops_rows.tex", "w").write("\n".join(srows) + "\n")
print("tables written")
# ================= supplement tables =================
yn = lambda b: "yes" if b else "no"
_NEG = re.compile(r"(^|& )([-+])(\d)")
def w(name, rows): open(f"{T}/{name}", "w").write("\n".join(_NEG.sub(lambda m: m.group(1) + ("$-$" if m.group(2) == "-" else "$+$") + m.group(3), r) for r in rows) + "\n")
E5 = pd.read_csv(f"{D}/a9_events_L1_era5.csv")
w("stab_era5_rows.tex", [f"{SYS[r.system]} & {nm(r.system, r.era)} & {r.c0_ev:.2f} & {r.c0_per:.2f} & {r.c1_ev:.2f} & {r.c1_per:.2f} & ${r.gap_c1:+.1f}$ & {r.chat} {r.chat_cov:.2f} \\\\" for r in E5.itertuples()])
w("stab_repair_rows.tex", [f"{SYS[r.system]} & {nm(r.system, r.era)} & {r.chat} & {r.chat_cov:.2f} & {r.chat_wr:.2f} & {r.chat_plac:.2f} & {yn(r.a)} & {yn(r.b)} & {yn(r.c)} & {yn(r.d)} & {r.any_pass if isinstance(r.any_pass, str) else '--'} \\\\" for r in E.itertuples()])
NW = pd.read_csv(f"{D}/a9_null_L1_gefs.csv"); L = pd.read_csv(f"{D}/rev_loeo.csv")   # v13: corrected normaliser
m = NW.merge(L, on=["system", "era"])
g = lambda r, c: f"${getattr(r, 'gap_' + c):+.1f}$" + ("" if getattr(r, "finite_" + c) else "$^{\\infty}$")
w("stab_null_rows.tex", [f"{SYS[r.system]} & {nm(r.system, r.era)} & {int(r.n_windows)} & {r.pct_C0:.2f} & " + " & ".join(g(r, c) for c in ["C1", "C2a", "C2b", "C4"]) + " \\\\" for r in m.itertuples()])
MC = pd.read_csv(f"{D}/mechanism_L1_gefs.csv")
w("stab_mech_rows.tex", [f"{SYS[r.system]} & {nm(r.system, r.era)} & {r.mean_err/1000:+.1f} & {r.mean_half/1000:.1f} & ${r.bias_ratio:+.2f}$ & {r.share_above:.2f} & {r.pred_c0_ev:.2f} & {r.c0_ev:.2f} & {r.share_below_p01:.2f} \\\\" for r in MC.itertuples()])
L23 = pd.read_csv(f"{D}/a9_L23_summary.csv"); G = L23[L23.weather == "gefs"]
rows = []
for r in E.itertuples():
    x2 = G[(G.learner == "L2") & (G.system == r.system) & (G.era == r.era)].iloc[0]; x3 = G[(G.learner == "L3") & (G.system == r.system) & (G.era == r.era)].iloc[0]
    rows.append(f"{SYS[r.system]} & {nm(r.system, r.era)} & {r.c1_ev:.2f} / {r.c1_per:.2f} & {x2.c1_ev:.2f} / {x2.c1_per:.2f} & {x3.c1_ev:.2f} / {x3.c1_per:.2f} \\\\")
w("stab_learners_rows.tex", rows)
H1 = pd.read_csv(f"{D}/a10_H1.csv"); H2 = pd.read_csv(f"{D}/a10_H2.csv")
rows = []
for (s, e), gg in H1.groupby(["system", "era"], sort=False):
    a_, b_ = gg[gg.cal == "C8a"].iloc[0], gg[gg.cal == "C8b"].iloc[0]
    rows.append(f"{SYS[s]} & {nm(s, e)} & {a_.ev:.2f} & {a_.wr:.2f} & {a_.plac:.2f} & {b_.ev:.2f} & {b_.wr:.2f} & {b_.plac:.2f} \\\\")
w("stab_h1_rows.tex", rows)
w("stab_h2_rows.tex", [f"{SYS[r.system]} & {nm(r.system, r.era)} & ${r.bias_L1:+.2f}$ & ${r.bias_L1h:+.2f}$ & {r.c1ev_L1:.2f} & {r.c1ev_L1h:.2f} & {r.c1per_L1:.2f} & {r.c1per_L1h:.2f} \\\\" for r in H2.itertuples()])
w("stab_op_rows.tex", [f"{SYS[r.system]} & {nm(r.system, r.era)} & " + " & ".join(f"{getattr(r, 'ev_' + c):.2f}" for c in ["C1", "C2a", "C2b", "C3", "C4", "C6", "C7"]) + " \\\\" for r in O.itertuples()])
RP = pd.read_csv(f"{D}/rev_repair.csv"); DC = pd.read_csv(f"{D}/rev_decomp.csv")
yn2 = lambda b: "yes" if b else "no"
w("stab_repair38_rows.tex", [f"{SYS[r.system]} & {nm(r.system, r.era)} & ${r.gap_c1:+.1f}$ & {r.chat} & {r.chat_cov:.2f} & {yn2(r.a)} & {yn2(r.b_eq)} & {yn2(r.c)} & {yn2(r.d)} & {r.ok_chat:.2f} & {r.any_pass_eq if isinstance(r.any_pass_eq, str) else '--'} \\\\" for r in RP.itertuples()])
w("stab_decomp_rows.tex", [f"{SYS[r.system]} & {nm(r.system, r.era)} & {r.c1_ev:.2f} & {r.c1_recentred:.2f} & {r.c1_rescaled_only:.2f} & {r.c1_recentred_rescaled:.2f} & {r.c1_per:.2f} & {r.disp_ratio:.2f} & {r.pct_C1:.2f} \\\\" for r in DC.itertuples()])
CLU = pd.read_csv(f"{D}/rev_clusters.csv")
cl = CLU.groupby(["cluster", "cluster_name"]).agg(n=("gap", "size"), gap=("gap", "mean"), systems=("system", lambda x: ", ".join(SYS[v] for v in sorted(set(x), key=list(SYS).index)))).reset_index()
w("stab_clusters_rows.tex", [f"{int(r.cluster)+1} & {r.cluster_name} & {r.systems} & {int(r.n)} & ${r.gap:+.1f}$ \\\\" for r in cl.itertuples()])
TG = pd.read_csv(f"{D}/rev_trigger.csv"); rows = []
for (sy, er), g in TG.groupby(["system", "era"], sort=False):
    g = g.set_index("variant"); f = lambda v, c, fmt="{:.2f}": (fmt.format(g.loc[v, c]) if (v in g.index and bool(g.loc[v, "available"])) else "--")
    rows.append(f"{SYS[sy]} & {nm(sy, er)} & {f('C1','event_cov')} & {f('loeo_all','event_cov')} & {f('loeo_all','width_ratio')} & {f('past_only','event_cov')} & {f('past_only','width_ratio')} & {f('triggered','event_cov')} & {f('triggered','width_ratio')} & {f('triggered','placebo_cov')} & " + ("yes" if ("triggered" in g.index and bool(g.loc["triggered", "available"]) and bool(g.loc["triggered", "repaired"])) else ("--" if not ("triggered" in g.index and bool(g.loc["triggered", "available"])) else "no")) + " \\\\")
w("stab_trigger_rows.tex", rows)
CT = pd.read_csv(f"{D}/a15_c10.csv"); rows = []
for (sy, er), g in CT.groupby(["system", "era"], sort=False):
    g = g.set_index("variant")
    rows.append(f"{SYS[sy]} & {nm(sy, er)} & {g.loc['C1','event_cov']:.2f} & {g.loc['C10','event_cov']:.2f} & {g.loc['C10','width_ratio']:.2f} & {g.loc['C10','placebo_cov']:.2f} & {100*g.loc['C10','upper_exc']:.0f} & " + ("yes" if bool(g.loc['C10','repaired']) else "no") + f" & {g.loc['C10_own','event_cov']:.2f} & {g.loc['C10_sym','event_cov']:.2f} \\\\")
w("stab_cten_rows.tex", rows)
OP = pd.read_csv(f"{D}/a15_ops_all.csv"); OP["need"] = OP.needed_headroom_mw / OP.C1_headroom_mw
rows = []
for sy, g in OP.groupby("system", sort=False):
    rows.append(f"{SYS[sy]} & {len(g)} & {int((g.C1_exc_hours > 0).sum())} & {100 * g.C1_exc_hours.sum() / g.n.sum():.0f} & {g.max_short_pct_peak.median():.0f} & {g.max_short_pct_peak.max():.0f} & {g.C1_short_gwh.sum():,.0f} & {g.need.median():.1f} & {g.C10_short_gwh.sum():,.0f} \\\\")
rows.append("\\midrule")
rows.append(f"All & {len(OP)} & {int((OP.C1_exc_hours > 0).sum())} & {100 * OP.C1_exc_hours.sum() / OP.n.sum():.0f} & {OP.max_short_pct_peak.median():.0f} & {OP.max_short_pct_peak.max():.0f} & {OP.C1_short_gwh.sum():,.0f} & {OP.need.median():.1f} & {OP.C10_short_gwh.sum():,.0f} \\\\")
w("tab_opsall_rows.tex", rows)
rows = [f"{SYS[r.system]} & {nm(r.system, r.era)} & {r.n} & {r.C1_exc_hours} & {r.C1_max_short_mw/1000:.1f} & {r.max_short_pct_peak:.0f} & {r.C1_short_gwh:.0f} & {r.C1_headroom_mw/1000:.1f} & {r.needed_headroom_mw/1000:.1f} & {r.C10_max_short_mw/1000:.1f} & {r.C10_short_gwh:.0f} \\\\" for r in OP.itertuples()]
w("stab_opsall_rows.tex", rows)
CE = pd.read_csv(f"{D}/a16_c11.csv"); _v = lambda v: CE[CE.variant == v].set_index(["system", "era"])
c1e, c11e, own, both = _v("C1"), _v("C11"), _v("C11_own"), _v("C11_both")
rows = [f"{SYS[s]} & {nm(s, e)} & {c1e.loc[(s, e)].event_cov:.2f} & {r.event_cov:.2f} & {100 * r.up_avail_event / max(r.cold_share_event, 1e-9):.0f} & {r.width_ratio:.2f} & {r.placebo_cov:.2f} & {100 * r.upper_exc:.0f} & {'yes' if r.repaired else 'no'} & {own.loc[(s, e)].event_cov:.2f} & {both.loc[(s, e)].event_cov:.2f} \\\\"
        for (s, e), r in c11e.iterrows()]
w("stab_celeven_rows.tex", rows)
LB = pd.read_csv(f"{D}/benchmark/leaderboard.csv")
LAB = {"Past events": "Past events$^{\\dagger}$", "Triggered": "Triggered$^{\\dagger}$"}
def _f(x, fmt): return "--" if pd.isna(x) else ("$\\infty$" if np.isinf(x) else fmt.format(x))
_SCF = f"{D}/rev2/scores_summary.csv"; _v18 = os.environ.get("VDIR", "v12") >= "v18" and os.path.exists(_SCF)
if _v18:   # v18: proper scores for evaluator-scored entries; ranked by event coverage over all events (no outcome-defined ranking)
    if "is_event" not in LB: LB = LB.merge(pd.read_csv(_SCF)[["method", "is_event", "is_winter"]], on="method", how="left")
    LB = LB.sort_values("event_cov", ascending=False)
_is = lambda r: (f" & {r.is_event:.1f} & {r.is_winter:.1f}" if pd.notna(r.is_event) else " & -- & --") if _v18 else ""
rows = [f"{LAB.get(r.method, r.method)} & {'E' if r.source == 'evaluator' else 'R'} & {r.cells} & {r.event_cov:.2f} & {r.event_cov_large_gap:.2f} & {r.winter_cov:.2f} & {_f(r.width_ratio, '{:.2f}')} & {r.placebo_cov:.2f}{_is(r)} & {r.in_band} & {('$\\le$' if r.repaired_is_bound else '') + _f(r.repaired, '{:.0f}')} & {('$\\le$' if r.repaired_is_bound and r.repaired_large_gap > 0 else '') + _f(r.repaired_large_gap, '{:.0f}')} \\\\"
        for r in LB.itertuples()]
w("tab_leader_rows.tex", rows)
# ---- A17: modern base forecasters (unchanged benchmark scorer), main table and per-event supplement table
FM = pd.read_csv(f"{D}/a17/a17_summary.csv"); rows = []
_lab = {"l1": "L1 (gradient boosting)", "chronos": "Chronos-Bolt", "timesfm": "TimesFM 2.5", "qnn": "QNN"}
for _m in ["l1", "chronos", "timesfm", "qnn"]:
    for _c in ["C0", "C1"]:
        if _m == "l1":
            r = pd.read_csv(f"{D}/benchmark/summary_{_c}.csv").iloc[0]; gap = 100 * (r.winter_cov - r.event_cov)
        else:
            r = FM[(FM.model == _m) & (FM.calibrator == _c)].iloc[0]; gap = r.gap_pp
        rows.append(f"{_lab[_m] if _c == 'C0' else ''} & {_c} & {r.event_cov:.2f} & {r.event_cov_large_gap:.2f} & {r.winter_cov:.2f} & {gap:.1f} & {r.width_ratio:.2f} & {r.placebo_cov:.2f} & {100 * r.upper_exc:.0f} & {int(r.repaired)} & {int(r.repaired_large_gap)} \\\\")
    if _m != "qnn": rows.append("\\addlinespace")
if os.path.exists(f"{D}/a18/a18_summary.csv"):
    X8 = pd.read_csv(f"{D}/a18/a18_summary.csv")
    if os.path.exists(f"{D}/a18/cells_chronos2u_C1.csv"):           # post hoc: univariate Chronos-2, C1 only
        _u = pd.read_csv(f"{D}/a18/cells_chronos2u_C1.csv"); _g = _u[_u.large_gap]
        rows.append("\\addlinespace")
        rows.append(f"Chronos-2 (no weather)$^{{\\dagger}}$ & C1 & {_u.event_cov.mean():.2f} & {_g.event_cov.mean():.2f} & {_u.winter_cov.mean():.2f} & {100 * (_u.winter_cov - _u.event_cov).mean():.1f} & {_u.width_ratio.mean():.2f} & {_u.placebo_cov.mean():.2f} & {100 * _u.upper_exc.mean():.0f} & {int(_u.repaired.sum())} & {int(_g.repaired.sum())} \\\\")
    for _m, _l in [("chronos2", "Chronos-2 + weather"), ("timesfmx", "TimesFM 2.5 + weather")]:
        if _m not in set(X8.model): continue
        rows.append("\\addlinespace")
        for _c in ["C0", "C1"]:
            r = X8[(X8.model == _m) & (X8.calibrator == _c)].iloc[0]
            rows.append(f"{_l if _c == 'C0' else ''} & {_c} & {r.event_cov:.2f} & {r.event_cov_large_gap:.2f} & {r.winter_cov:.2f} & {r.gap_pp:.1f} & {r.width_ratio:.2f} & {r.placebo_cov:.2f} & {100 * r.upper_exc:.0f} & {int(r.repaired)} & {int(r.repaired_large_gap)} \\\\")
    _x = {m: pd.read_csv(f"{D}/a18/cells_{m}_C1.csv").set_index(["system", "era"]) for m in ["chronos2", "timesfmx"] if os.path.exists(f"{D}/a18/cells_{m}_C1.csv")}
    _l1 = pd.read_csv(f"{D}/benchmark/cells_C1.csv").set_index(["system", "era"]); _xm = ["l1"] + list(_x); _x["l1"] = _l1
    w("stab_a18_rows.tex", [f"{SYS[s]} & {nm(s, e)}{'$^{*}$' if bool(_l1.loc[(s, e)].large_gap) else ''} & " + " & ".join(f"{_x[m].loc[(s, e)].event_cov:.2f}" for m in _xm)
                             + " & " + " & ".join(f"{_x[m].loc[(s, e)].winter_cov:.2f}" for m in _xm) + " \\\\" for (s, e) in _l1.index])
w("tab_fm_rows.tex", rows)
_cc = {m: pd.read_csv(f"{D}/a17/cells_{m}_C1.csv").set_index(["system", "era"]) for m in ["chronos", "timesfm", "qnn"]}
_cc["l1"] = pd.read_csv(f"{D}/benchmark/cells_C1.csv").set_index(["system", "era"])
_ms = ["l1", "chronos", "timesfm", "qnn"]
rows = [f"{SYS[s]} & {nm(s, e)}{'$^{*}$' if bool(_cc['l1'].loc[(s, e)].large_gap) else ''} & " + " & ".join(f"{_cc[m].loc[(s, e)].event_cov:.2f}" for m in _ms) + " & " + " & ".join(f"{_cc[m].loc[(s, e)].winter_cov:.2f}" for m in _ms) + " \\\\"
        for (s, e) in _cc["l1"].index]
w("stab_fm_rows.tex", rows)
# ---- v18: coverage by day-ahead forecast temperature (rank in training hours), winter scope, C1
if os.path.exists(f"{D}/rev2/extrap_bins.csv"):
    XB = pd.read_csv(f"{D}/rev2/extrap_bins.csv"); rows = []
    _EXM = ["Chronos-Bolt", "TimesFM 2.5", "QNN"] + [m for m in ["Chronos-2+W", "TimesFM 2.5+W"] if m in set(XB.model)]
    _bins = [("above 25%", "above 25\\%"), ("5-25%", "5--25\\%"), ("1-5%", "1--5\\%"), ("0.1-1%", "0.1--1\\%"), ("0-0.1%", "0--0.1\\%"), ("below training minimum", "below all")]
    _g = lambda m, tb, ab="all": XB[(XB.model == m) & (XB.temp_bin == tb) & (XB.load_above_train_max.astype(str) == ab)].iloc[0]
    for tb, lab in _bins:
        a1 = _g("L1", tb); ev_ = _g("L1", tb, "event=True") if ((XB.model == "L1") & (XB.temp_bin == tb) & (XB.load_above_train_max == "event=True")).any() else None
        nev = _g("L1", tb, "event=False")
        rows.append(f"{lab} & {int(a1.hours):,} & {int(a1.cells)} & {a1['cov']:.2f} ({a1.cov_lo:.2f}--{a1.cov_hi:.2f}) & {nev['cov']:.2f} & " + (f"{ev_['cov']:.2f} ({int(ev_.hours)})" if ev_ is not None else "--") +
                    " & " + " & ".join(f"{_g(m, tb)['cov']:.2f}" for m in _EXM) + " \\\\")
    ab = _g("L1", "all", "True")
    rows.append("\\midrule")
    rows.append(f"load above earlier & {int(ab.hours):,} & {int(ab.cells)} & {ab['cov']:.2f} ({ab.cov_lo:.2f}--{ab.cov_hi:.2f}) & -- & -- & " + " & ".join(f"{_g(m, 'all', 'True')['cov']:.2f}" for m in _EXM) + " \\\\")
    w("tab_extrap_rows.tex", rows)
    SC = pd.read_csv(f"{D}/rev2/scores_summary.csv")
    _nm = {"C0": "L1, C0", "C1": "L1, C1", "C10": "L1, C10", "C11": "L1, C11", "Triggered": "L1, Triggered", "chronos_C0": "Chronos-Bolt, C0", "chronos_C1": "Chronos-Bolt, C1",
           "timesfm_C0": "TimesFM 2.5, C0", "timesfm_C1": "TimesFM 2.5, C1", "qnn_C0": "QNN, C0", "qnn_C1": "QNN, C1"}
    w("stab_scores_rows.tex", [f"{_nm[r.method]} & {r.cells} & {r.event_cov:.2f} & {r.winter_cov:.2f} & {r.is_event:.1f} & {r.is_event_large_gap:.1f} & {r.is_winter:.1f} & {r.is_ratio:.2f} & {r.pin95_event:.2f} & {r.pin95_winter:.2f} \\\\" for r in SC.itertuples()])
    PG = pd.read_csv(f"{D}/rev2/period_gap.csv"); LO = pd.read_csv(f"{D}/rev2/loo_outbreak.csv")
    w("stab_period_rows.tex", [f"{r.period.replace('-', '--')} & {int(r.n)} & {int(r.clusters)} & {r.ev:.2f} & {r.per:.2f} & {r.gap:.1f} \\\\" for r in PG.itertuples()])
    w("stab_loo_rows.tex", [f"{r.dropped} & {r.n_dropped} & {r.gap:.1f} \\\\" for r in LO.itertuples()])
    LV = pd.read_csv(f"{D}/rev2/levels_summary.csv")
    w("stab_levels_rows.tex", [f"{100 * r.level:.0f}\\% & {r.event_cov:.2f} & {r.winter_cov:.2f} & {r.events_exceeded} & {r.median_max_short_pct:.1f} & {r.max_max_short_pct:.1f} & {r.short_gwh:,.0f} & {r.need_over_held:.2f} & {r.winter_headroom_rel90:.2f} \\\\" for r in LV.itertuples()])
    OF = pd.read_csv(f"{D}/rev2/oracle_fc_summary.csv").set_index(["arm", "metric"])
    _v = lambda a, m: OF.loc[(a, m)]
    _r = []
    for _a, _lab in [("gefs", "GEFS forecast, cross-fitted (main)"), ("era5", "ERA5 reanalysis (oracle)"), ("fc", "GEFS forecast, forward-chaining")]:
        g = _v(_a, "gap")
        _r.append(f"{_lab} & {_v(_a, 'C0_ev').est:.2f} & {_v(_a, 'C0_per').est:.2f} & {_v(_a, 'C1_ev').est:.2f} & {_v(_a, 'C1_per').est:.2f} & {100 * _v(_a, 'C1_upx').est:.0f} & {g.est:.1f} ({g.lo:.1f}--{g.hi:.1f}) \\\\")
    _r.append("\\midrule")
    for _a, _lab in [("era5-gefs", "ERA5 minus GEFS"), ("fc-gefs", "Forward-chaining minus main")]:
        g = _v(_a, "gap"); e = _v(_a, "C1_ev"); p_ = _v(_a, "C1_per")
        _r.append(f"{_lab} & & & {100 * e.est:+.1f} & {100 * p_.est:+.1f} & & {g.est:+.1f} ({g.lo:+.1f} to {g.hi:+.1f}) \\\\")
    import re as _re2
    w("stab_oracle_rows.tex", [_re2.sub(r"(?<![0-9-])-(?=[0-9])", "$-$", x) for x in _r])
print("supplement tables written")
# ---- v15: base forecasts side by side (L1 vs operator), per system; operator per event; upper tail and recentring
SH = pd.read_csv(f"{D}/rev_shift.csv"); OPA = pd.concat([pd.read_csv(f"{D}/a12_summary.csv"), pd.read_csv(f"{D}/a14_summary.csv")], ignore_index=True)
OPA["brk"] = (OPA.system == "spp") & (OPA.era == 2026); MA = pd.read_csv(f"{D}/rev_mae.csv")
rows = []
for s in ["pjm", "miso", "ercot", "spp", "nyiso", "isone"]:
    l = SH[SH.system == s]; o = OPA[(OPA.system == s) & ~OPA.brk]; m = MA[MA.system == s]
    rows.append(f"{SYS[s]} & {len(l)} & {l.event_cov_C1.mean():.2f} & {l.winter_cov_C1.mean():.2f} & {100*(l.winter_cov_C1-l.event_cov_C1).mean():.1f} & "
                f"{len(o)} & {o.c1_ev.mean():.2f} & {o.c1_per.mean():.2f} & {o.gap.mean():.1f} & {(m.winter_mae_l1/m.winter_mae_op).median():.2f} & {(m.event_mae_l1/m.event_mae_op).median():.2f} \\\\")
w("tab_base_rows.tex", rows)
MA2 = MA.set_index(["system", "era"]); rows = []
for r in OPA.sort_values(["system", "era"], key=lambda c: c.map({s: i for i, s in enumerate(SYS)}) if c.name == "system" else c).itertuples():
    k = (r.system, int(r.era)); mr = MA2.loc[k] if k in MA2.index else None
    ma = "--" if mr is None else f"{mr.event_mae_op/1000:.2f} & {mr.event_mae_l1/1000:.2f}"
    if mr is None: ma = "-- & --"
    rows.append(f"{SYS[r.system]} & {nm(r.system, r.era)}{'$^\\dagger$' if r.brk else ''} & {r.c1_ev:.2f} & {r.c1_per:.2f} & {r.gap:.1f} & {r.chat} & {r.chat_cov:.2f} & {'yes' if r.repaired else 'no'} & {ma} \\\\")
w("stab_op36_rows.tex", rows)
rows = [f"{SYS[r.system]} & {nm(r.system, r.era)} & {r.event_cov_C1:.2f} & {100*r.event_upx_C1:.0f} & {100*r.winter_upx_C1:.1f} & {r.event_cov_C9:.2f} & {100*r.event_upx_C9:.0f} & {r.winter_cov_C9:.2f} & {r.placebo_cov_C9:.2f} \\\\" for r in SH.itertuples()]
w("stab_shift_rows.tex", rows)
