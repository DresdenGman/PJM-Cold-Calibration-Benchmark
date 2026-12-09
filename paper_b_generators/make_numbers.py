"""Every number quoted in the v12 text, computed from the result files and written as LaTeX
macros (numbers.tex). Usage: make_numbers.py WORKDIR"""
import sys, os, json, glob, re
import numpy as np, pandas as pd
W = sys.argv[1]; D = f"{W}/final_data"; OUT = f"{W}/paper12/{os.environ.get("VDIR", "v12")}/numbers.tex"
M = {}
def put(k, v, fmt="{:.3f}"):
    assert re.fullmatch(r"[A-Za-z]+", k), k
    M[k] = fmt.format(v) if not isinstance(v, str) else v
pct = lambda x: "{:.1f}".format(100 * x)
E = pd.read_csv(f"{D}/a9_events_L1_gefs.csv"); E5 = pd.read_csv(f"{D}/a9_events_L1_era5.csv")
X = pd.read_csv(f"{D}/old_vs_new.csv")
for k in ["old_c0_ev", "old_c0_per", "old_c1_ev", "old_c1_per", "new_c0_ev", "new_c0_per", "new_c1_ev", "new_c1_per"]:
    put("mean" + "".join(w.capitalize() for w in k.replace("c0", "czero").replace("c1", "cone").split("_")), X[k].mean())
put("meanOldGapCone", 100 * (X.old_c1_per - X.old_c1_ev).mean(), "{:.1f}"); put("meanNewGapCone", 100 * (X.new_c1_per - X.new_c1_ev).mean(), "{:.1f}")
put("nOldGapTen", int(((X.old_c1_per - X.old_c1_ev) >= 0.10).sum()), "{:d}"); put("nNewGapTen", int(((X.new_c1_per - X.new_c1_ev) >= 0.10).sum()), "{:d}")
P = pd.read_csv(f"{D}/pooled.csv").set_index("quantity")
for q, k in [("model C1 gap (pp)", "poolGap"), ("model C1 event cov", "poolEv"), ("operator C1 gap (pp)", "poolOpGap"), ("operator C1 event cov", "poolOpEv")]:
    f = "{:.1f}" if "gap" in q else "{:.2f}"
    put(k, P.loc[q, "estimate"], f); put(k + "Lo", P.loc[q, "ci_lo"], f); put(k + "Hi", P.loc[q, "ci_hi"], f)
# G criteria
put("nRepairedNine", int(E.repaired.sum()), "{:d}"); put("nAnyPassNine", int((E.any_pass.fillna("") != "").sum()), "{:d}")
put("ERAmeanConeEv", E5.c1_ev.mean()); put("ERAmeanConePer", E5.c1_per.mean())
L = pd.read_csv(f"{D}/a9_loeo_L1_gefs.csv")
for c in ["C2a", "C2b"]:
    f = L[L[f"finite_{c}"]]; put(f"loeoAbs{c.replace('C2', 'Two')}", f[f"gap_{c}"].abs().mean(), "{:.1f}"); put(f"loeoMean{c.replace('C2', 'Two')}", f[f"gap_{c}"].mean(), "{:.1f}")
NW = pd.read_csv(f"{D}/a9_null_L1_gefs.csv"); put("nNullTen", int((NW.pct_C0 < 0.10).sum()), "{:d}")
B = pd.read_csv(f"{D}/a9_bias_L1_gefs.csv").set_index(["system", "era"])
put("biasPJMfourteen", B.loc[("pjm", 2014), "bias_ratio"], "{:.2f}"); put("abovePJMfourteen", 100 * B.loc[("pjm", 2014), "share_above"], "{:.0f}")
put("biasPJMElliott", B.loc[("pjm", 2022), "bias_ratio"], "{:.2f}"); put("biasMISOElliott", B.loc[("miso", 2022), "bias_ratio"], "{:.2f}")
MC = pd.read_csv(f"{D}/mechanism_L1_gefs.csv")
from scipy.stats import spearmanr
r = spearmanr(MC.pred_c0_ev, MC.c0_ev); put("shiftRho", r.correlation, "{:.2f}"); put("shiftP", r.pvalue, "{:.2f}"); put("shiftMAE", np.abs(MC.pred_c0_ev - MC.c0_ev).mean(), "{:.2f}")
r2 = spearmanr(MC.share_below_p01, MC.c1_ev); put("supportRho", r2.correlation, "{:.2f}"); put("supportP", r2.pvalue, "{:.2f}")
L23 = pd.read_csv(f"{D}/a9_L23_summary.csv"); g = L23[L23.weather == "gefs"]
for Lr, k in [("L2", "Ltwo"), ("L3", "Lthree")]:
    x = g[g.learner == Lr]; put(f"{k}Ev", x.c1_ev.mean()); put(f"{k}Per", x.c1_per.mean()); put(f"n{k}GapTen", int(((x.c1_per - x.c1_ev) >= 0.10).sum()), "{:d}")
H2 = pd.read_csv(f"{D}/a10_H2.csv").set_index(["system", "era"])
put("holMISOgain", H2.loc[("miso", 2022), "d_c1ev"], "{:.1f}"); put("holPJMgain", H2.loc[("pjm", 2022), "d_c1ev"], "{:.1f}")
put("holMISObiasBefore", abs(H2.loc[("miso", 2022), "bias_L1"]), "{:.2f}"); put("holMISObiasAfter", abs(H2.loc[("miso", 2022), "bias_L1h"]), "{:.2f}")
put("holMaxPer", H2.d_c1per.abs().max(), "{:.1f}")
O = pd.read_csv(f"{D}/a12_summary.csv"); put("nOpGapTen", int((O.gap >= 10).sum()), "{:d}"); put("nOp", len(O), "{:d}"); put("nOpRepaired", int(O.repaired.sum()), "{:d}")
r3 = spearmanr(O.c1_ev, O.model_c1_ev); put("opRho", r3.correlation, "{:.2f}")
put("nOpRepGapTen", int(((O.gap >= 10) & O.repaired).sum()), "{:d}"); put("opRepMaxGap", O[O.repaired].gap.max(), "{:.1f}")
put("opPJMElliottCfour", O[(O.system == "pjm") & (O.era == 2022)].ev_C4.iloc[0])
A11 = pd.read_csv(f"{D}/a11_events.csv"); put("nAeleven", len(A11), "{:d}"); put("nAelevenGapTen", int((A11.gap_c1 >= 10).sum()), "{:d}")
put("nAelevenRepaired", int(A11.repaired.sum()), "{:d}"); put("nAelevenNoPass", int((A11.any_pass.fillna("") == "").sum()), "{:d}")
for s in ["ercot", "spp", "nyiso", "isone"]:
    x = A11[A11.system == s]; put(f"{s}Ev", x.c1_ev.mean()); put(f"{s}Per", x.c1_per.mean()); put(f"n{s}", len(x), "{:d}")
CB = pd.read_csv(f"{D}/a11_censored.csv"); er = CB[(CB.system == "ercot") & (CB.calibrator == "C1")].iloc[0]
put("uriERCOTlo", er.cov_lower, "{:.2f}"); put("uriERCOThi", er.cov_upper, "{:.2f}"); put("uriERCOTpre", int(er.unflagged_hours), "{:d}")
sp = CB[(CB.system == "spp") & (CB.calibrator == "C1")].iloc[0]
put("uriSPPlo", sp.cov_lower, "{:.2f}"); put("uriSPPhi", sp.cov_upper, "{:.2f}"); put("uriSPPun", int(sp.unflagged_hours), "{:d}")
put("uriSPPfl", int(sp.flagged_hours), "{:d}"); put("uriSPPmiss", int(sp.certain_miss), "{:d}"); put("uriSPPunCov", sp.cov_unflagged, "{:.2f}")
OPS = pd.read_csv(f"{D}/ops_a9_gefs.csv")
def sh(s, e, c, col): return OPS[(OPS.system == s) & (OPS.era == e) & (OPS.calibrator == c)][col].iloc[0]
put("shortPJMfourteenGW", sh("pjm", 2014, "C1", "max_shortfall_mw") / 1000, "{:.1f}"); put("shortPJMfourteenPct", sh("pjm", 2014, "C1", "max_shortfall_pct_peak"), "{:.0f}")
put("shortPJMElliottGW", sh("pjm", 2022, "C1", "max_shortfall_mw") / 1000, "{:.1f}"); put("shortPJMElliottPct", sh("pjm", 2022, "C1", "max_shortfall_pct_peak"), "{:.1f}")
put("shortMISOeighteenGW", sh("miso", 2018, "C1", "max_shortfall_mw") / 1000, "{:.1f}")

# ---- added for v12: counts, ranges, A13 factorial, ERA5 arm, legacy constants
put("nConeBelow", int((E.c1_ev < E.c1_per).sum()), "{:d}"); put("nCzeroBelow", int((E.c0_ev < E.c0_per).sum()), "{:d}")
put("coneEvMin", E.c1_ev.min(), "{:.2f}"); put("coneEvMax", E.c1_ev.max(), "{:.2f}")
put("conePerMin", E.c1_per.min(), "{:.2f}"); put("conePerMax", E.c1_per.max(), "{:.2f}")
put("nOverTen", int(((E.c1_per - E.c1_ev) <= -0.10).sum()), "{:d}")
put("nAelevenBelow", int((A11.c1_ev < A11.c1_per).sum()), "{:d}")
put("nAllEvents", len(E) + len(A11), "{:d}"); put("nAllNoPass", int((E.any_pass.fillna("") == "").sum()) + int((A11.any_pass.fillna("") == "").sum()), "{:d}")
put("nNineNoPass", int((E.any_pass.fillna("") == "").sum()), "{:d}")
put("aelevenEvMin", A11.c1_ev.min(), "{:.2f}"); put("aelevenEvMax", A11.c1_ev.max(), "{:.2f}")
put("meanAelevenGap", A11.gap_c1.mean(), "{:.1f}")
L5 = pd.read_csv(f"{D}/a9_loeo_L1_era5.csv")
for c in ["C2a", "C2b"]:
    f = L5[L5[f"finite_{c}"]]; put(f"eraLoeoAbs{c.replace('C2', 'Two')}", f[f"gap_{c}"].abs().mean(), "{:.1f}")
put("loeoMeanCone", L["gap_C1"].mean(), "{:.1f}"); put("nLoeoNeg", int((L[L.finite_C2b].gap_C2b < 0).sum()), "{:d}"); put("nLoeoFin", int(L.finite_C2b.sum()), "{:d}")
S13 = pd.read_csv(f"{D}/a13_summary.csv")
NM = {"SA": "SA", "LA": "LA", "SW": "SW", "LW": "LW"}
for _, r in S13.iterrows():
    k = r.design + {"ev": "Ev", "per": "Per", "gap": "Gap", "n_gap10": "NGapTen"}[r.quantity]
    if r.quantity == "n_gap10": put(k, int(r.estimate), "{:d}"); put(r.design + "N", int(r.n), "{:d}"); continue
    f = "{:.1f}" if r.quantity == "gap" else "{:.2f}"
    put(k, r.estimate, f); put(k + "Lo", r.ci_lo, f); put(k + "Hi", r.ci_hi, f)
for k, q in [("LWGap", "model C1 gap (pp)"), ("LWEv", "model C1 event cov")]:   # same quantity as the pooled A9 estimate
    f = "{:.1f}" if "Gap" in k else "{:.2f}"; put(k, P.loc[q, "estimate"], f); put(k + "Lo", P.loc[q, "ci_lo"], f); put(k + "Hi", P.loc[q, "ci_hi"], f)
r4 = spearmanr(MC.n_cal_colder_than_ev_median, MC.c1_ev); put("nColderRho", r4.correlation, "{:.2f}")
r5 = spearmanr(MC.excess_min, MC.c1_ev); put("excessRho", r5.correlation, "{:.2f}")
sm = A11.groupby("system").c1_per.mean(); put("aelevenSysPerMin", sm.min(), "{:.2f}"); put("aelevenSysPerMax", sm.max(), "{:.2f}")

# ---- v13 revision analyses (exploratory)
RI = pd.read_csv(f"{D}/rev_inference.csv").set_index(["set", "quantity"])
for st, k in [("all38", "all"), ("primary13", "prim"), ("A11", "ael")]:
    r = RI.loc[(st, "gap")]
    put(k + "GapEst", r.estimate, "{:.1f}"); put(k + "GapLo", r.cr1_lo, "{:.1f}"); put(k + "GapHi", r.cr1_hi, "{:.1f}")
    put(k + "PwildGap", r.p_wild, "{:.3f}"); put(k + "PflipGap", r.p_signflip_2s, "{:.3f}"); put(k + "G", int(r.G), "{:d}")
    q = RI.loc[(st, "rank_dev")]; put(k + "MeanPct", q.mean_pct, "{:.2f}"); put(k + "NBelowTen", int(q.n_below10), "{:d}")
    put(k + "PflipRank", q.p_signflip_2s, "{:.3f}")
put("nAllClusters", int(RI.loc[("all38", "gap")].G), "{:d}")
put("primPbootLo", RI.loc[("primary13", "gap")].pboot_lo, "{:.1f}"); put("primPbootHi", RI.loc[("primary13", "gap")].pboot_hi, "{:.1f}")
RP = pd.read_csv(f"{D}/rev_repair.csv"); big = RP.gap_c1 >= 10
put("nRepEq", int(RP.repaired_eq.sum()), "{:d}"); put("nRepEqPrim", int(RP[RP.set == "primary"].repaired_eq.sum()), "{:d}")
put("nRepEqAel", int(RP[RP.set == "A11"].repaired_eq.sum()), "{:d}")
put("nGapTenAll", int(big.sum()), "{:d}"); put("nRepEqGapTen", int(RP[big].repaired_eq.sum()), "{:d}")
put("nNoPassEq", int((RP.any_pass_eq.fillna("") == "").sum()), "{:d}"); put("nNoPassEqGapTen", int((RP[big].any_pass_eq.fillna("") == "").sum()), "{:d}")
put("nAmet", int(RP.a.sum()), "{:d}"); put("nAexp", RP.ok_chat.sum(), "{:.1f}")
put("nAmetGapTen", int(RP[big].a.sum()), "{:d}"); put("nAexpGapTen", RP[big].ok_chat.sum(), "{:.1f}")
put("okConeMean", RP.ok_C1.mean(), "{:.2f}"); put("okConeMin", RP.ok_C1.min(), "{:.2f}"); put("okConeMax", RP.ok_C1.max(), "{:.2f}")
put("nRepVtwelve", int(RP.repaired_v12.sum()), "{:d}")
DC = pd.read_csv(f"{D}/rev_decomp.csv"); dg = DC[DC.gap_c1 >= 10]
put("decEv", dg.c1_ev.mean(), "{:.2f}"); put("decRec", dg.c1_recentred.mean(), "{:.2f}"); put("decScale", dg.c1_rescaled_only.mean(), "{:.2f}")
put("decBoth", dg.c1_recentred_rescaled.mean(), "{:.2f}"); put("decPer", dg.c1_per.mean(), "{:.2f}")
put("decRecShare", 100 * (dg.c1_recentred - dg.c1_ev).sum() / (dg.c1_per - dg.c1_ev).sum(), "{:.0f}")
put("decDisp", dg.disp_ratio.median(), "{:.2f}")
put("decAllEv", DC.c1_ev.mean(), "{:.2f}"); put("allMeanEv", DC.c1_ev.mean(), "{:.2f}"); put("allMeanPer", DC.c1_per.mean(), "{:.2f}"); put("nAllBelow", int((DC.c1_ev < DC.c1_per).sum()), "{:d}"); put("decAllRec", DC.c1_recentred.mean(), "{:.2f}"); put("decAllBoth", DC.c1_recentred_rescaled.mean(), "{:.2f}")
rs = spearmanr(DC.share_below_train_min, DC.c1_ev); put("fsupRho", rs.correlation, "{:.2f}"); put("fsupP", rs.pvalue, "{:.2f}")
put("nFsup", int((DC.share_below_train_min > 0).sum()), "{:d}")
u = DC[(DC.system == "ercot") & (DC.era == 2021)].iloc[0]; put("uriRec", u.c1_recentred, "{:.2f}")
el = DC[(DC.system == "pjm") & (DC.era == 2022)].iloc[0]; put("pjmElliottRec", el.c1_recentred, "{:.2f}"); put("pjmElliottDisp", el.disp_ratio, "{:.2f}")
LV = pd.read_csv(f"{D}/rev_loeo.csv")
for c, k in [("C1", "Cone"), ("C2a", "Twoa"), ("C2b", "Twob"), ("C4", "Cfour")]:
    f = LV[LV[f"finite_{c}"]]; put("rloeoMean" + k, f[f"gap_{c}"].mean(), "{:.1f}"); put("rloeoAbs" + k, f[f"gap_{c}"].abs().mean(), "{:.1f}")
    put("rloeoPos" + k, int((f[f"gap_{c}"] > 0).sum()), "{:d}"); put("rloeoN" + k, len(f), "{:d}")
put("nConeNearNominal", int(((E.c1_per >= 0.85) & (E.c1_per <= 0.95)).sum()), "{:d}")
V = pd.read_csv(f"{D}/rev_events.csv"); hw = E.merge(V[["system", "era", "n"]], on=["system", "era"])
put("hwGap", 100 * np.average(hw.c1_per - hw.c1_ev, weights=hw.n), "{:.1f}")
H2 = pd.read_csv(f"{D}/a10_H2.csv"); put("nHolWorse", int((H2.d_c1ev <= -5).sum()), "{:d}"); put("holWorstDrop", -H2.d_c1ev.min(), "{:.1f}")

# ---- v13b: sensitivity, factorial CR1 intervals, Shapley split of the oracle decomposition
for st, k in [("all38_noERCOT", "noErcot"), ("all38_noUri", "noUri"), ("all38_byWinter", "byWinter")]:
    r = RI.loc[(st, "gap")]; put(k + "Gap", r.estimate, "{:.1f}"); put(k + "Lo", r.cr1_lo, "{:.1f}"); put(k + "Hi", r.cr1_hi, "{:.1f}")
    put(k + "P", r.p_signflip_2s, "{:.3f}"); put(k + "G", int(r.G), "{:d}")
for k in ["SA", "LA", "SW", "LW"]:   # Table 3 intervals: CR1 over the seven primary outbreaks (replaces the percentile bootstrap)
    r = RI.loc[(f"factorial_{k}", "gap")]; put(k + "GapLo", r.cr1_lo, "{:.1f}"); put(k + "GapHi", r.cr1_hi, "{:.1f}"); put(k + "GapP", r.p_signflip_2s, "{:.2f}")
put("SAGapExact", RI.loc[("factorial_SA", "gap")].estimate, "{:.2f}"); put("SWGapExact", RI.loc[("factorial_SW", "gap")].estimate, "{:.2f}")
put("allPrank", RI.loc[("all38", "rank_dev")].p_signflip_2s, "{:.1e}")
loc = 0.5 * ((dg.c1_recentred - dg.c1_ev) + (dg.c1_recentred_rescaled - dg.c1_rescaled_only))
dis = 0.5 * ((dg.c1_rescaled_only - dg.c1_ev) + (dg.c1_recentred_rescaled - dg.c1_recentred))
put("shapLoc", 100 * loc.sum() / (loc + dis).sum(), "{:.0f}"); put("shapDisp", 100 * dis.sum() / (loc + dis).sum(), "{:.0f}")
put("nLocDom", int((loc > dis).sum()), "{:d}"); put("nRecLower", int((dg.c1_recentred < dg.c1_ev).sum()), "{:d}")
put("dispFirstShare", 100 * (dg.c1_rescaled_only - dg.c1_ev).sum() / (dg.c1_per - dg.c1_ev).sum(), "{:.0f}")
pp_ = RP[big].ok_chat.values; dd = np.array([1.0])
for q_ in pp_: dd = np.convolve(dd, [1 - q_, q_])
put("pAmetGapTen", dd[:int(RP[big].a.sum()) + 1].sum(), "{:.2f}")

# ---- v13b: event-stratum calibration (post hoc): LOEO-all, past-only, forecast-triggered past-only
TG = pd.read_csv(f"{D}/rev_trigger.csv").merge(RP[["system", "era", "gap_c1"]], on=["system", "era"])
TG = TG[TG.available == True]
tr = TG[TG.variant == "triggered"]; keys = tr.set_index(["system", "era"]).index
sub = lambda v: TG[(TG.variant == v) & TG.set_index(["system", "era"]).index.isin(keys)]
c1s, pos, lall = sub("C1"), sub("past_only"), TG[TG.variant == "loeo_all"]
put("nTrig", len(tr), "{:d}"); put("nTrigBig", int((tr.gap_c1 >= 10).sum()), "{:d}")
for nm_, d in [("Cone", c1s), ("Past", pos), ("Trig", tr)]:
    put(f"trg{nm_}Ev", d.event_cov.mean(), "{:.2f}"); put(f"trg{nm_}Win", d.winter_cov.mean(), "{:.2f}"); put(f"trg{nm_}Wr", d.width_ratio.median(), "{:.2f}")
    put(f"trg{nm_}Pl", d.placebo_cov.mean(), "{:.2f}"); b = d[d.gap_c1 >= 10]; put(f"trg{nm_}BigEv", b.event_cov.mean(), "{:.2f}")
    put(f"trg{nm_}BigEightFive", int((b.event_cov >= 0.85).sum()), "{:d}"); put(f"trg{nm_}Rep", int(d.repaired.sum()), "{:d}"); put(f"trg{nm_}BigRep", int(b.repaired.sum()), "{:d}")
put("trgPastWrMin", pos.width_ratio.min(), "{:.2f}"); put("trgPastWrMax", pos.width_ratio.max(), "{:.2f}")
for _nm, _d in [("trgCone", c1s), ("trgPast", pos)]:
    put(_nm + "Over", int((_d.event_cov > 0.95).sum()), "{:d}"); put(_nm + "Under", int((_d.event_cov < 0.85).sum()), "{:d}"); put(_nm + "Out", int(((_d.event_cov < 0.85) | (_d.event_cov > 0.95)).sum()), "{:d}")
put("trgTrigWrMax", tr.width_ratio.max(), "{:.2f}"); put("trgOver", int((tr.event_cov > 0.95).sum()), "{:d}"); put("trgUnder", int((tr.event_cov < 0.85).sum()), "{:d}"); put("trgOutBand", int(((tr.event_cov < 0.85) | (tr.event_cov > 0.95)).sum()), "{:d}")
put("trgShareWin", 100 * tr.trig_share_winter.median(), "{:.0f}"); put("trgShareEv", 100 * tr.trig_share_event.median(), "{:.0f}")
put("trgBigUnder", int(((tr.gap_c1 >= 10) & (tr.event_cov < 0.85)).sum()), "{:d}")
put("loeoAllEv", lall.event_cov.mean(), "{:.2f}"); put("loeoAllWr", lall.width_ratio.median(), "{:.2f}"); put("loeoAllWin", lall.winter_cov.mean(), "{:.2f}")
put("loeoAllWrMin", lall.width_ratio.min(), "{:.2f}"); put("loeoAllWrMax", lall.width_ratio.max(), "{:.2f}"); put("nLoeoAll", len(lall), "{:d}")
put("nLoeoAllFailC", int((lall.width_ratio > 1.35).sum()), "{:d}")

# ---- v14 final-check fixes
r = RI.loc[("operator12", "gap")]; put("opGapEst", r.estimate, "{:.1f}"); put("opGapLo", r.cr1_lo, "{:.1f}"); put("opGapHi", r.cr1_hi, "{:.1f}"); put("opGapP", r.p_signflip_2s, "{:.2f}")
r = RI.loc[("operator12", "event_cov_pp")]; put("opEvEst", r.estimate / 100, "{:.2f}"); put("opEvLo", r.cr1_lo / 100, "{:.2f}"); put("opEvHi", r.cr1_hi / 100, "{:.2f}")
dgx = dg[dg.system != "ercot"]
locx = 0.5 * ((dgx.c1_recentred - dgx.c1_ev) + (dgx.c1_recentred_rescaled - dgx.c1_rescaled_only)); disx = 0.5 * ((dgx.c1_rescaled_only - dgx.c1_ev) + (dgx.c1_recentred_rescaled - dgx.c1_recentred))
put("shapLocNoErcot", 100 * locx.sum() / (locx + disx).sum(), "{:.0f}"); put("nDispDom", int((dis >= loc).sum()), "{:d}")
hw38 = DC.drop(columns=["n"]).merge(V[["system", "era", "n"]], on=["system", "era"])
put("hwGapAll", 100 * np.average(hw38.c1_per - hw38.c1_ev, weights=hw38["n"]), "{:.1f}")
c1all = TG[TG.variant == "C1"].set_index(["system", "era"]).event_cov; la = lall.set_index(["system", "era"])
put("loeoAllGain", 100 * (la.event_cov - c1all.reindex(la.index)).mean(), "{:.1f}")
prim = la[la.index.get_level_values(0).isin(["pjm", "miso"])]; put("loeoPrimWr", prim.width_ratio.median(), "{:.2f}")
ps = pos.set_index(["system", "era"]); put("pastGain", 100 * (ps.event_cov - c1all.reindex(ps.index)).mean(), "{:.1f}")

# ---- v15 (package A): operator forecasts in six systems (A14), operational-GEFS subset, recentring, upper tail,
#      chronological selection, point accuracy
A14 = pd.read_csv(f"{D}/a14_summary.csv"); A14x = A14[~((A14.system == "spp") & (A14.era == 2026))]
put("nOpNew", len(A14x), "{:d}"); put("nOpNewGapTen", int((A14x.gap >= 10).sum()), "{:d}"); put("nOpNewRep", int(A14x.repaired.sum()), "{:d}")
_o36 = pd.concat([pd.read_csv(f"{D}/a12_summary.csv"), A14x]); put("opAllRho", spearmanr(_o36.c1_ev, _o36.model_c1_ev).correlation, "{:.2f}"); put("opWithSppNGapTen", int((A14.gap >= 10).sum()), "{:d}"); put("opWithSppNRep", int(A14.repaired.sum()), "{:d}"); put("nOpNewAll", len(A14), "{:d}")
put("opNewRho", spearmanr(A14x.c1_ev, A14x.model_c1_ev).correlation, "{:.2f}")
AP = pd.read_csv(f"{D}/a14_pooled.csv").set_index("set")
for st, k in [("operator_all", "opAll"), ("operator_noERCOT", "opNoErcot"), ("operator_with_spp2026", "opWithSpp")]:
    r = AP.loc[st]; put(k + "N", int(r.n), "{:d}"); put(k + "G", int(r.G), "{:d}"); put(k + "Gap", r.est, "{:.1f}"); put(k + "Lo", r.lo, "{:.1f}"); put(k + "Hi", r.hi, "{:.1f}")
    put(k + "P", r.p_flip, "{:.3f}"); put(k + "Ev", r.mean_ev, "{:.2f}"); put(k + "Per", r.mean_per, "{:.2f}"); put(k + "GapTen", int(r.n_gap10), "{:d}"); put(k + "RepBig", int(r.n_rep_gap10), "{:d}")
r = RI.loc[("all38_opGEFS", "gap")]; put("ogN", int(r.n), "{:d}"); put("ogG", int(r.G), "{:d}"); put("ogGap", r.estimate, "{:.1f}"); put("ogLo", r.cr1_lo, "{:.1f}"); put("ogHi", r.cr1_hi, "{:.1f}"); put("ogP", r.p_signflip_2s, "{:.3f}")
r = RI.loc[("all38_opGEFS_noERCOT", "gap")]; put("ogxGap", r.estimate, "{:.1f}"); put("ogxLo", r.cr1_lo, "{:.1f}"); put("ogxHi", r.cr1_hi, "{:.1f}")
SH = pd.read_csv(f"{D}/rev_shift.csv"); sb = SH[SH.gap_c1 >= 10]
put("upxEv", 100 * SH.event_upx_C1.mean(), "{:.0f}"); put("upxWin", 100 * SH.winter_upx_C1.mean(), "{:.1f}"); put("upxEvBig", 100 * sb.event_upx_C1.mean(), "{:.0f}")
put("cnEv", SH.event_cov_C9.mean(), "{:.2f}"); put("cnEvBig", sb.event_cov_C9.mean(), "{:.2f}"); put("cnUpxEv", 100 * SH.event_upx_C9.mean(), "{:.0f}"); put("cnUpxWin", 100 * SH.winter_upx_C9.mean(), "{:.1f}")
put("cnWin", SH.winter_cov_C9.mean(), "{:.2f}"); put("cnPl", SH.placebo_cov_C9.mean(), "{:.2f}"); put("cnBetter", int((SH.event_cov_C9 > SH.event_cov_C1).sum()), "{:d}"); put("cnWorse", int((SH.event_cov_C9 < SH.event_cov_C1).sum()), "{:d}")
put("coneWinPl", SH.placebo_cov_C1.mean(), "{:.2f}")
PS = pd.read_csv(f"{D}/rev_pastsel.csv").dropna(subset=["chat_past"]); pb = PS[PS.gap_c1 >= 10]
put("psN", len(PS), "{:d}"); put("psRep", int((PS.repaired.astype(str) == "True").sum()), "{:d}"); put("psBigN", len(pb), "{:d}"); put("psBigRep", int((pb.repaired.astype(str) == "True").sum()), "{:d}")
r = RI.loc[("all38_ruleOnly", "gap")]; put("allMeanPctPct", 100 * RI.loc[("all38", "rank_dev")].mean_pct, "{:.0f}"); put("ruleN", int(r.n), "{:d}"); put("ruleG", int(r.G), "{:d}"); put("ruleGap", r.estimate, "{:.1f}"); put("ruleLo", r.cr1_lo, "{:.1f}"); put("ruleHi", r.cr1_hi, "{:.1f}")
_m = SH.merge(OPA36 := pd.concat([pd.read_csv(f"{D}/a12_summary.csv"), pd.read_csv(f"{D}/a14_summary.csv")]).query("not (system == 'spp' and era == 2026)")[["system", "era"]], on=["system", "era"])
put("matchedLoneGap", 100 * (_m.winter_cov_C1 - _m.event_cov_C1).mean(), "{:.1f}")
put("winInBand", int(((SH.winter_cov_C1 >= 0.85) & (SH.winter_cov_C1 <= 0.95)).sum()), "{:d}"); put("lowxEv", 100 * (1 - SH.event_cov_C1 - SH.event_upx_C1).mean(), "{:.1f}"); put("lowxWin", 100 * (1 - SH.winter_cov_C1 - SH.winter_upx_C1).mean(), "{:.1f}")
put("upShareMiss", 100 * SH.event_upx_C1.sum() / (1 - SH.event_cov_C1).sum(), "{:.0f}")
MA = pd.read_csv(f"{D}/rev_mae.csv")
put("maeN", len(MA), "{:d}"); put("maeRatioEv", (MA.event_mae_l1 / MA.event_mae_op).median(), "{:.2f}"); put("maeRatioWin", (MA.winter_mae_l1 / MA.winter_mae_op).median(), "{:.2f}")
put("maeLoneWorse", int((MA.winter_mae_l1 > MA.winter_mae_op).sum()), "{:d}")
# legacy constants from the original design (frozen-protocol results, v11 Table 4): PJM mean LOEO gaps
put("oldLoeoTwoa", "+11.6"); put("oldLoeoTwob", "+21.2")
put("nOpBelow", int((O.c1_ev < O.c1_per).sum()), "{:d}")
# ---- A15 (PLAN_A15.md, fixed before results): C10 cross-system pooled, cold-triggered, asymmetric conformal
CT = pd.read_csv(f"{D}/a15_c10.csv").merge(RP[["system", "era", "gap_c1"]], on=["system", "era"])
c10 = CT[CT.variant == "C10"]; ct1 = CT[CT.variant == "C1"]; cb = c10[c10.gap_c1 >= 10]
assert len(c10) == len(E) or len(c10) == 38, len(c10)
put("nCTen", len(c10), "{:d}"); put("cTenEv", c10.event_cov.mean(), "{:.2f}"); put("cTenWin", c10.winter_cov.mean(), "{:.2f}")
put("cTenWr", c10.width_ratio.median(), "{:.2f}"); put("cTenWrMax", c10.width_ratio.max(), "{:.2f}"); put("cTenPl", c10.placebo_cov.mean(), "{:.2f}")
put("cTenBigRep", int(cb.repaired.sum()), "{:d}"); put("cTenBigN", len(cb), "{:d}"); put("cTenRep", int(c10.repaired.sum()), "{:d}")
put("cTenUnder", int((c10.event_cov < 0.85).sum()), "{:d}"); put("cTenOver", int((c10.event_cov > 0.95).sum()), "{:d}")
put("cTenUpx", 100 * c10.upper_exc.mean(), "{:.0f}"); put("cTenConeUpx", 100 * ct1.upper_exc.mean(), "{:.0f}")
put("cTenOwnEv", CT[CT.variant == "C10_own"].event_cov.mean(), "{:.2f}"); put("cTenSymEv", CT[CT.variant == "C10_sym"].event_cov.mean(), "{:.2f}")
_k = c10.set_index(["system", "era"]).loc[keys]
put("cTenTrigOut", int(((_k.event_cov < 0.85) | (_k.event_cov > 0.95)).sum()), "{:d}"); put("cTenTrigEv", _k.event_cov.mean(), "{:.2f}")
put("cTenBetter", int((c10.set_index(["system", "era"]).event_cov > ct1.set_index(["system", "era"]).event_cov + 1e-9).sum()), "{:d}")
put("cTenWorse", int((c10.set_index(["system", "era"]).event_cov < ct1.set_index(["system", "era"]).event_cov - 1e-9).sum()), "{:d}")
# ---- Applied Energy version: operational shortfall over all events (a15_ops_all.csv) and calibrator trade-off
OP = pd.read_csv(f"{D}/a15_ops_all.csv")
OP["need_ratio"] = OP.needed_headroom_mw / OP.C1_headroom_mw
OP["c10_head_ratio"] = OP.C10_headroom_mw / OP.C1_headroom_mw
put("opsN", len(OP), "{:d}"); put("opsNexc", int((OP.C1_exc_hours > 0).sum()), "{:d}")
put("opsMedPct", OP.max_short_pct_peak.median(), "{:.0f}"); put("opsMaxPct", OP.max_short_pct_peak.max(), "{:.0f}")
put("opsNtenPct", int((OP.max_short_pct_peak >= 10).sum()), "{:d}"); put("opsNfivePct", int((OP.max_short_pct_peak >= 5).sum()), "{:d}")
put("opsTotGWh", OP.C1_short_gwh.sum(), "{:,.0f}"); put("opsExcHoursPct", 100 * OP.C1_exc_hours.sum() / OP.n.sum(), "{:.0f}")
put("opsNeedMed", OP.need_ratio.median(), "{:.1f}"); put("opsNeedMax", OP.need_ratio.max(), "{:.1f}")
put("opsNeedNtwo", int((OP.need_ratio >= 2).sum()), "{:d}")
put("opsTenGWh", OP.C10_short_gwh.sum(), "{:,.0f}"); put("opsTenGWhPct", 100 * (1 - OP.C10_short_gwh.sum() / OP.C1_short_gwh.sum()), "{:.0f}")
put("opsTenNzero", int(((OP.C10_max_short_mw == 0) & (OP.C1_max_short_mw > 0)).sum()), "{:d}")
put("opsTenHead", OP.c10_head_ratio.median(), "{:.2f}")
put("opsTenMaxRed", 100 * np.median(1 - OP.C10_max_short_mw[OP.C1_max_short_mw > 0] / OP.C1_max_short_mw[OP.C1_max_short_mw > 0]), "{:.0f}")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import ae_data as _X
_T = _X.tradeoff(D); _c1 = _T[_T.method == "C1"].set_index(["system", "era"]); _big = _c1.index[(_c1.winter_cov - _c1.event_cov) >= 0.10]
_S = _X.summary(_T, _big).set_index("method"); _seas = _S.loc[["C0x", "C2a", "C2b", "C3", "C4", "C6", "C7"]]
put("tofSeasMax", _seas.event_cov.max(), "{:.2f}"); put("tofSeasBigMax", _seas.event_cov_big.max(), "{:.2f}")
put("tofConeBig", _S.loc["C1", "event_cov_big"], "{:.2f}"); put("tofTenBig", _S.loc["C10", "event_cov_big"], "{:.2f}")
put("tofTrigBig", _S.loc["Triggered", "event_cov_big"], "{:.2f}"); put("tofPastBig", _S.loc["Past events", "event_cov_big"], "{:.2f}")
put("tofNinf", int(_S.loc[["C2a", "C2b", "C6"], "n_inf_winter"].max()), "{:d}")
# ---- A16 (PLAN_A16.md, fixed before results): C11 upstream-error shift
CE = pd.read_csv(f"{D}/a16_c11.csv").merge(RP[["system", "era", "gap_c1"]], on=["system", "era"])
c11 = CE[CE.variant == "C11"]; ce1 = CE[CE.variant == "C1"]; eb = c11[c11.gap_c1 >= 10]
assert len(c11) == 38 and len(eb) == 23
put("nCEl", len(c11), "{:d}"); put("cElEv", c11.event_cov.mean(), "{:.2f}"); put("cElBigEv", eb.event_cov.mean(), "{:.2f}")
put("cElConeBig", ce1[ce1.gap_c1 >= 10].event_cov.mean(), "{:.2f}"); put("cElWin", c11.winter_cov.mean(), "{:.3f}")
put("cElWr", c11.width_ratio.median(), "{:.2f}"); put("cElWrMax", c11.width_ratio.max(), "{:.2f}"); put("cElPl", c11.placebo_cov.mean(), "{:.2f}")
put("cElBigRep", int(eb.repaired.sum()), "{:d}"); put("cElBigN", len(eb), "{:d}"); put("cElRep", int(c11.repaired.sum()), "{:d}")
put("cElUpx", 100 * c11.upper_exc.mean(), "{:.0f}"); put("cElConeUpx", 100 * ce1.upper_exc.mean(), "{:.0f}")
put("cElOwnBig", CE[(CE.variant == "C11_own") & (CE.gap_c1 >= 10)].event_cov.mean(), "{:.2f}")
put("cElBothEv", CE[CE.variant == "C11_both"].event_cov.mean(), "{:.2f}")
_k = c11.set_index(["system", "era"]).loc[keys]
put("cElTrigOut", int(((_k.event_cov < 0.85) | (_k.event_cov > 0.95)).sum()), "{:d}")
put("cElBetter", int((c11.set_index(["system", "era"]).event_cov > ce1.set_index(["system", "era"]).event_cov + 1e-9).sum()), "{:d}")
put("cElWorse", int((c11.set_index(["system", "era"]).event_cov < ce1.set_index(["system", "era"]).event_cov - 1e-9).sum()), "{:d}")
put("cElAvail", 100 * (c11.up_avail_event * c11.n_event).sum() / (c11.cold_share_event * c11.n_event).sum(), "{:.0f}")
# ---- ColdSnap-38 benchmark: evaluator-scored reference submissions and leaderboard
LB = pd.read_csv(f"{D}/benchmark/leaderboard.csv").set_index("method"); _ev = LB[LB.source == "evaluator"]
put("bmBigN", int(LB.loc["C1", "n_large_gap"]), "{:d}"); put("bmNsub", len(_ev), "{:d}"); put("bmNlead", len(LB), "{:d}")
put("bmBestRepBig", int(LB.repaired_large_gap.max()), "{:d}"); put("bmBestRep", int(LB.repaired.max()), "{:d}")
put("bmTrigBigN", int(LB.loc["Triggered", "n_large_gap"]), "{:d}")
_seasL = LB[(LB.source == "research code") & ~LB.index.isin(["Past events"])]
put("bmSeasBigMax", _seasL.event_cov_large_gap.max(), "{:.2f}")
_meta = __import__("json").load(open(f"{W}/benchmark/release/meta.json"))
put("bmRows", sum(c["rows"] for c in _meta["cells"]) / 1e6, "{:.1f}")
# ---- A17 (PLAN_A17.md, fixed before any run): modern base forecasters scored by the unchanged benchmark scorer
FM = pd.read_csv(f"{D}/a17/a17_summary.csv").set_index(["model", "calibrator"])
_L1c = pd.read_csv(f"{D}/benchmark/cells_C1.csv").set_index(["system", "era"])
for _m, _p in [("chronos", "Ch"), ("timesfm", "Tf"), ("qnn", "Qn")]:
    _r = FM.loc[(_m, "C1")]; _r0 = FM.loc[(_m, "C0")]
    assert int(_r.cells) == 38 and int(_r.n_large_gap) == 23
    put(f"fm{_p}Ev", _r.event_cov, "{:.2f}"); put(f"fm{_p}Win", _r.winter_cov, "{:.2f}"); put(f"fm{_p}Gap", _r.gap_pp, "{:.1f}")
    put(f"fm{_p}Big", _r.event_cov_large_gap, "{:.2f}"); put(f"fm{_p}Wr", _r.width_ratio, "{:.2f}")
    put(f"fm{_p}Rep", int(_r.repaired), "{:d}"); put(f"fm{_p}BigRep", int(_r.repaired_large_gap), "{:d}")
    put(f"fm{_p}ZeroEv", _r0.event_cov, "{:.2f}"); put(f"fm{_p}ZeroWin", _r0.winter_cov, "{:.2f}")
    _c = pd.read_csv(f"{D}/a17/cells_{_m}_C1.csv").set_index(["system", "era"])
    put(f"fm{_p}Below", int((_c.event_cov < _L1c.loc[_c.index].event_cov - 1e-9).sum()), "{:d}")
    if _m != "qnn":
        put(f"fm{_p}PostN", int(_r.post_n), "{:d}"); put(f"fm{_p}PostGap", _r.post_gap_pp, "{:.1f}")
_g = FM.xs("C1", level="calibrator").gap_pp
put("fmGapMin", _g.min(), "{:.0f}"); put("fmGapMax", _g.max(), "{:.0f}")
assert all(FM.xs("C1", level="calibrator").repaired_large_gap == 0)
# ---- A18 (PLAN_A18.md, fixed before any run): foundation models given the day-ahead weather forecast
if os.path.exists(f"{D}/a18/a18_summary.csv"):
    X8 = pd.read_csv(f"{D}/a18/a18_summary.csv").set_index(["model", "calibrator"])
    XB = pd.read_csv(f"{D}/a18/a18_boot.csv")
    for _m, _p in [("chronos2", "Cc"), ("timesfmx", "Tx")]:
        if (_m, "C1") not in X8.index: continue
        _r = X8.loc[(_m, "C1")]; _r0 = X8.loc[(_m, "C0")]
        assert int(_r.cells) == 38 and int(_r.n_large_gap) == 23
        put(f"xf{_p}Ev", _r.event_cov, "{:.2f}"); put(f"xf{_p}Win", _r.winter_cov, "{:.2f}"); put(f"xf{_p}Gap", _r.gap_pp, "{:.1f}")
        put(f"xf{_p}Big", _r.event_cov_large_gap, "{:.2f}"); put(f"xf{_p}Wr", _r.width_ratio, "{:.2f}"); put(f"xf{_p}Upx", 100 * _r.upper_exc, "{:.0f}")
        put(f"xf{_p}Rep", int(_r.repaired), "{:d}"); put(f"xf{_p}BigRep", int(_r.repaired_large_gap), "{:d}"); put(f"xf{_p}Band", int(_r.in_band), "{:d}")
        put(f"xf{_p}ZeroEv", _r0.event_cov, "{:.2f}"); put(f"xf{_p}ZeroWin", _r0.winter_cov, "{:.2f}")
        put(f"xf{_p}PostN", int(_r.post_n), "{:d}"); put(f"xf{_p}PostGap", _r.post_gap_pp, "{:.1f}")
        put(f"xf{_p}BaseBig", _r.base_event_cov_large_gap, "{:.2f}")
        _b = XB[XB.model == _m].set_index("metric")
        put(f"xf{_p}GapLo", _b.loc["gap", "lo"], "{:.1f}"); put(f"xf{_p}GapHi", _b.loc["gap", "hi"], "{:.1f}")
        put(f"xf{_p}DAbs", abs(_b.loc["d", "est"]), "{:.1f}"); put(f"xf{_p}D", _b.loc["d", "est"], "{:.1f}"); put(f"xf{_p}DLo", _b.loc["d", "lo"], "{:.1f}"); put(f"xf{_p}DHi", _b.loc["d", "hi"], "{:.1f}")
        put(f"xf{_p}IsEv", _b.loc["is_event", "est"], "{:.1f}"); put(f"xf{_p}IsWin", _b.loc["is_winter", "est"], "{:.1f}")
        put(f"xf{_p}NBelow", int(_b.loc["n_event_below_winter", "est"]), "{:d}")
        for _per, _n in [("2014-2019", "A"), ("2020-2024", "B"), ("2025-2026", "C")]:
            put(f"xf{_p}Per{_n}", _b.loc[f"gap_{_per}", "est"], "{:.1f}")
# ---- v18 revision analyses (final_data/rev2; post hoc, exploratory)
if os.path.isdir(f"{D}/rev2"):
    XB = pd.read_csv(f"{D}/rev2/extrap_bins.csv"); _xb = lambda m, tb, ab="all": XB[(XB.model == m) & (XB.temp_bin == tb) & (XB.load_above_train_max.astype(str) == ab)].iloc[0]
    put("exTopCov", _xb("L1", "above 25%")["cov"], "{:.2f}"); put("exPoneCov", _xb("L1", "0.1-1%")["cov"], "{:.2f}"); put("exPpointCov", _xb("L1", "0-0.1%")["cov"], "{:.2f}")
    put("exMinCov", _xb("L1", "below training minimum")["cov"], "{:.2f}"); put("exMinLo", _xb("L1", "below training minimum").cov_lo, "{:.2f}"); put("exMinHi", _xb("L1", "below training minimum").cov_hi, "{:.2f}")
    put("exMinCovCh", _xb("Chronos-Bolt", "below training minimum")["cov"], "{:.2f}"); put("exMinCovTf", _xb("TimesFM 2.5", "below training minimum")["cov"], "{:.2f}"); put("exMinCovQn", _xb("QNN", "below training minimum")["cov"], "{:.2f}")
    put("exPoneEv", _xb("L1", "0.1-1%", "event=True")["cov"], "{:.2f}"); put("exPoneNon", _xb("L1", "0.1-1%", "event=False")["cov"], "{:.2f}")
    put("exPpointEv", _xb("L1", "0-0.1%", "event=True")["cov"], "{:.2f}"); put("exPpointNon", _xb("L1", "0-0.1%", "event=False")["cov"], "{:.2f}")
    put("exPpointCovCh", _xb("Chronos-Bolt", "0-0.1%")["cov"], "{:.2f}"); put("exPpointCovTf", _xb("TimesFM 2.5", "0-0.1%")["cov"], "{:.2f}"); put("exPpointCovQn", _xb("QNN", "0-0.1%")["cov"], "{:.2f}")
    put("exMinHours", int(_xb("L1", "below training minimum").hours), "{:d}"); put("exMinCells", int(_xb("L1", "below training minimum").cells), "{:d}")
    put("exMinEv", _xb("L1", "below training minimum", "event=True")["cov"], "{:.2f}"); put("exMinNon", _xb("L1", "below training minimum", "event=False")["cov"], "{:.2f}")
    _ab = _xb("L1", "all", "True"); put("exAboveHours", int(_ab.hours), "{:,d}"); put("exAboveCells", int(_ab.cells), "{:d}")
    put("exAboveShare", 100 * _ab.hours / (_ab.hours + _xb("L1", "all", "False").hours), "{:.1f}")
    put("exAboveCov", _ab["cov"], "{:.2f}"); put("exAboveCovCh", _xb("Chronos-Bolt", "all", "True")["cov"], "{:.2f}"); put("exAboveCovTf", _xb("TimesFM 2.5", "all", "True")["cov"], "{:.2f}")
    put("exAboveCovQn", _xb("QNN", "all", "True")["cov"], "{:.2f}")
    for _m, _p in [("Chronos-2+W", "Cc"), ("TimesFM 2.5+W", "Tx")]:          # A18 forecasters (post hoc extrapolation check)
        if _m not in set(XB.model): continue
        put(f"exPpointCov{_p}", _xb(_m, "0-0.1%")["cov"], "{:.2f}"); put(f"exMinCov{_p}", _xb(_m, "below training minimum")["cov"], "{:.2f}")
        put(f"exAboveCov{_p}", _xb(_m, "all", "True")["cov"], "{:.2f}"); put(f"exPoneCov{_p}", _xb(_m, "0.1-1%")["cov"], "{:.2f}")
        put(f"exTopCov{_p}", _xb(_m, "above 25%")["cov"], "{:.2f}")
        put(f"exPpointEv{_p}", _xb(_m, "0-0.1%", "event=True")["cov"], "{:.2f}"); put(f"exPpointNon{_p}", _xb(_m, "0-0.1%", "event=False")["cov"], "{:.2f}")
    XG = pd.read_csv(f"{D}/rev2/extrap_event_gap_summary.csv").set_index("model")
    put("exGapAll", XG.loc["L1", "gap_pp"], "{:.1f}"); put("exGapIn", XG.loc["L1", "gap_in_range_pp"], "{:.1f}"); put("exEvAbove", int(XG.loc["L1", "events_with_above"]), "{:d}")
    SC = pd.read_csv(f"{D}/rev2/scores_summary.csv").set_index("method")
    for _k, _n in [("C1", "Cone"), ("C10", "Ten"), ("C11", "El"), ("C0", "Zero"), ("Triggered", "Trig"), ("chronos_C1", "Ch"), ("timesfm_C1", "Tf"), ("qnn_C1", "Qn")]:
        put(f"isEv{_n}", SC.loc[_k, "is_event"], "{:.1f}"); put(f"isWin{_n}", SC.loc[_k, "is_winter"], "{:.1f}"); put(f"isRat{_n}", SC.loc[_k, "is_ratio"], "{:.1f}")
        put(f"pinEv{_n}", SC.loc[_k, "pin95_event"], "{:.2f}"); put(f"pinWin{_n}", SC.loc[_k, "pin95_winter"], "{:.2f}")
    put("isEvTenRed", 100 * (1 - SC.loc["C10", "is_event"] / SC.loc["C1", "is_event"]), "{:.0f}")
    _c1 = pd.read_csv(f"{D}/benchmark/cells_C1.csv"); _tr = pd.read_csv(f"{D}/benchmark/cells_Triggered.csv").dropna(subset=["is_event"])
    _c1t = _c1.merge(_tr[["system", "era"]], on=["system", "era"]); put("isEvConeT", _c1t.is_event.mean(), "{:.1f}"); put("isEvConeTN", len(_c1t), "{:d}")
    ST = pd.read_csv(f"{D}/rev2/strata_gap.csv", index_col=0); EVS = pd.read_csv(f"{D}/rev2/events_strata.csv")
    put("sevN", int(ST.loc["severe forecast", "n"]), "{:d}"); put("sevGap", ST.loc["severe forecast", "gap"], "{:.1f}"); put("nsevGap", ST.loc["not severe", "gap"], "{:.1f}")
    put("sevOverlap", int(ST.loc["overlap", "n"]), "{:d}"); put("medSharePone", 100 * EVS.share_below_p01.median(), "{:.0f}")
    put("sevRho", EVS[["share_below_p01", "gap"]].corr("spearman").iloc[0, 1], "{:.2f}")
    PG = pd.read_csv(f"{D}/rev2/period_gap.csv").set_index("period")
    for _p, _n in [("2014-2019", "A"), ("2020-2024", "B"), ("2025-2026", "C")]:
        put(f"per{_n}Ev", PG.loc[_p, "ev"], "{:.2f}"); put(f"per{_n}Win", PG.loc[_p, "per"], "{:.2f}")
        put(f"per{_n}Gap", PG.loc[_p, "gap"], "{:.1f}"); put(f"per{_n}N", int(PG.loc[_p, "n"]), "{:d}"); put(f"per{_n}G", int(PG.loc[_p, "clusters"]), "{:d}")
    RG = pd.read_csv(f"{D}/rev2/robust_gap.csv", index_col=0).iloc[:, 0]
    put("looMin", float(RG["loo_min"]), "{:.1f}"); put("looMax", float(RG["loo_max"]), "{:.1f}"); put("cwGap", float(RG["cluster_weighted"]), "{:.1f}")
    put("nClPos", int(float(RG["n_clusters_pos"])), "{:d}"); put("medEvGap", float(RG["median_event_gap"]), "{:.1f}"); put("nEvPos", int(round(float(RG["share_events_pos"]) * 38)), "{:d}")
    LV = pd.read_csv(f"{D}/rev2/levels_summary.csv").set_index("level")
    for _l, _n in [(0.95, "Five"), (0.98, "Eight")]:
        put(f"lv{_n}Ev", LV.loc[_l, "event_cov"], "{:.2f}"); put(f"lv{_n}Win", LV.loc[_l, "winter_cov"], "{:.2f}"); put(f"lv{_n}Exc", int(LV.loc[_l, "events_exceeded"]), "{:d}")
        put(f"lv{_n}Med", LV.loc[_l, "median_max_short_pct"], "{:.0f}"); put(f"lv{_n}Max", LV.loc[_l, "max_max_short_pct"], "{:.0f}")
        put(f"lv{_n}Need", LV.loc[_l, "need_over_held"], "{:.1f}"); put(f"lv{_n}WinH", LV.loc[_l, "winter_headroom_rel90"], "{:.2f}")
    OF = pd.read_csv(f"{D}/rev2/oracle_fc_summary.csv").set_index(["arm", "metric"])
    for _a, _n in [("era5", "era"), ("fc", "fc"), ("era5-gefs", "eraD"), ("fc-gefs", "fcD")]:
        put(f"{_n}Gap", OF.loc[(_a, "gap"), "est"], "{:.1f}"); put(f"{_n}GapLo", OF.loc[(_a, "gap"), "lo"], "{:.1f}"); put(f"{_n}GapHi", OF.loc[(_a, "gap"), "hi"], "{:.1f}")
    for _a, _n in [("era5", "era"), ("fc", "fc")]:
        put(f"{_n}Ev", OF.loc[(_a, "C1_ev"), "est"], "{:.2f}"); put(f"{_n}Per", OF.loc[(_a, "C1_per"), "est"], "{:.2f}")
    put("fcDPer", 100 * OF.loc[("fc-gefs", "C1_per"), "est"], "{:.1f}"); put("fcDEv", 100 * OF.loc[("fc-gefs", "C1_ev"), "est"], "{:.1f}")
    put("tErrMean", OF.loc[("gefs_temp", "t_err_mean"), "est"], "{:.1f}"); put("tErrLo", OF.loc[("gefs_temp", "t_err_mean"), "lo"], "{:.1f}")
    put("tErrHi", OF.loc[("gefs_temp", "t_err_mean"), "hi"], "{:.1f}"); put("tErrMae", OF.loc[("gefs_temp", "t_err_mae"), "est"], "{:.1f}")
    put("tErrRho", OF.loc[("gefs_temp", "rho_err_gap"), "est"], "{:.2f}"); put("tErrRhoP", OF.loc[("gefs_temp", "rho_err_gap"), "hi"], "{:.2f}")
    put("tErrWarm", int(OF.loc[("gefs_temp", "n_warm_bias"), "est"]), "{:d}")
    put("fcKept", 200, "{:d}"); put("fcWinters", 238, "{:d}")
# ---- rev4 (post hoc, reviewer-prompted): online calibrators, robustness without Uri and Elliott, univariate Chronos-2
if os.path.exists(f"{D}/rev4/online_summary.csv"):
    ON = pd.read_csv(f"{D}/rev4/online_summary.csv").set_index("m")
    for _m, _p in [("ACI_eta0p002", "Aa"), ("ACI_eta0p005", "Ab"), ("ACI_eta0p01", "Ac"), ("ACI_eta0p02", "Ad"), ("ACI_eta0p05", "Ae"),
                   ("QT_lr0p01", "Qa"), ("QT_lr0p05", "Qb"), ("QT_lr0p2", "Qc"), ("QT_lr0p5", "Qd"), ("QT_lr1", "Qe")]:
        r = ON.loc[_m]
        put(f"on{_p}Ev", r.ev, "{:.2f}"); put(f"on{_p}Win", r.win, "{:.2f}"); put(f"on{_p}Gap", r.gap, "{:.1f}"); put(f"on{_p}Big", r.big, "{:.2f}")
        put(f"on{_p}Wr", r.wr, "{:.2f}"); put(f"on{_p}Rep", int(r.rep), "{:d}"); put(f"on{_p}BigRep", int(r.bigrep), "{:d}"); put(f"on{_p}IsEv", r.is_ev, "{:.1f}")
        put(f"on{_p}IsWin", r.is_win, "{:.1f}")
    _A = ON[ON.index.str.startswith("ACI")]
    put("onAciMaxEv", _A.ev.max(), "{:.2f}"); put("onAciMaxBig", _A.big.max(), "{:.2f}"); put("onAciMaxBigRep", int(_A.bigrep.max()), "{:d}")
    put("onMaxBigRep", int(ON.bigrep.max()), "{:d}"); put("onMinIsEv", ON.is_ev.min(), "{:.1f}")
if os.path.exists(f"{D}/a18/c2u_summary.csv"):
    CU = pd.read_csv(f"{D}/a18/c2u_summary.csv", index_col=0).iloc[:, 0]
    put("cuEv", CU.event_cov, "{:.2f}"); put("cuWin", CU.winter_cov, "{:.2f}"); put("cuGap", CU.gap_pp, "{:.1f}"); put("cuBig", CU.event_cov_large_gap, "{:.2f}")
    put("cuWr", CU.width_ratio, "{:.2f}"); put("cuIsEv", CU.is_event, "{:.1f}"); put("cuBigRep", int(CU.repaired_large_gap), "{:d}")
    put("cuDx", CU.d_vs_chronos2_weather, "{:.1f}"); put("cuDxLo", CU.d_vs_chronos2_weather_lo, "{:.1f}"); put("cuDxHi", CU.d_vs_chronos2_weather_hi, "{:.1f}")
    put("cuDb", CU.d_vs_chronos_bolt, "{:.1f}"); put("cuDbLo", CU.d_vs_chronos_bolt_lo, "{:.1f}"); put("cuDbHi", CU.d_vs_chronos_bolt_hi, "{:.1f}")
_LBf = f"{W}/benchmark/release/leaderboard.csv"
if os.path.exists(_LBf):
    _c10 = pd.read_csv(_LBf).set_index("method").loc["C10"]
    put("cTenGap", 100 * (_c10.winter_cov - _c10.event_cov), "{:.1f}"); put("cTenWrMean", _c10.width_ratio, "{:.2f}")
if os.path.exists(f"{D}/rev4/robust_clusters.csv"):
    RB = pd.read_csv(f"{D}/rev4/robust_clusters.csv").iloc[1]
    put("noUEGap", RB.gap, "{:.1f}"); put("noUELo", RB.cr1_lo, "{:.1f}"); put("noUEHi", RB.cr1_hi, "{:.1f}"); put("noUEN", int(RB.n), "{:d}"); put("noUEG", int(RB.G), "{:d}")
    put("noUEEv", RB.ev, "{:.2f}"); put("noUEWin", RB.win, "{:.2f}")
# CR1 / exact sign-flip for the foundation-model gaps and paired differences (same infer as the headline; final review 2026-12-06)
import itertools as _it
from scipy import stats as _st
def _infer(v, cl):
    keys = np.unique(cl); G = len(keys); n = len(v); est = v.mean(); u = v - est
    S = np.array([u[cl == k].sum() for k in keys]); se = np.sqrt(G / (G - 1) * np.sum(S ** 2)) / n; tq = _st.t.ppf(.975, G - 1)
    sums = np.array([v[cl == k].sum() for k in keys]); obs = sums.sum()
    sims = np.array([np.dot(s, sums) for s in _it.product([-1, 1], repeat=G)])
    return est, est - tq * se, est + tq * se, np.mean(np.abs(sims) >= abs(obs) - 1e-9 * max(1, abs(obs)))
_CL = pd.read_csv(f"{D}/rev_clusters.csv").set_index(["system", "era"])
def _g(f):
    x = pd.read_csv(f); return (100 * (x.winter_cov - x.event_cov)).set_axis(pd.MultiIndex.from_frame(x[["system", "era"]])).reindex(_CL.index)
if os.path.exists(f"{D}/a18/cells_chronos2_C1.csv"):
    _c2, _c2u, _tx = _g(f"{D}/a18/cells_chronos2_C1.csv"), _g(f"{D}/a18/cells_chronos2u_C1.csv"), _g(f"{D}/a18/cells_timesfmx_C1.csv")
    _cb, _tf, _qn = _g(f"{D}/a17/cells_chronos_C1.csv"), _g(f"{D}/a17/cells_timesfm_C1.csv"), _g(f"{D}/a17/cells_qnn_C1.csv")
    for k, v in [("crCtwo", _c2), ("crCtwoD", _c2 - _CL.gap), ("crCov", _c2u - _c2), ("crCuCb", _c2u - _cb), ("crTxD", _tx - _CL.gap),
                 ("crCbD", _cb - _CL.gap), ("crTfD", _tf - _CL.gap), ("crQnD", _qn - _CL.gap)]:
        assert v.notna().all(), k
        e, lo, hi, p_ = _infer(v.values.astype(float), _CL.cluster.values)
        put(k, e, "{:.1f}"); put(k + "Lo", lo, "{:.1f}"); put(k + "Hi", hi, "{:.1f}"); put(k + "P", p_, "{:.3f}")
if os.path.exists(f"{D}/rev4/null_ops.csv"):
    _NO = pd.read_csv(f"{D}/rev4/null_ops.csv"); _NO = _NO[_NO.skip != True]
    put("nullExcPct", 100 * _NO.null_any_exc_cutoff.mean(), "{:.0f}"); put("nullNeedMed", _NO.null_need_med.median(), "{:.1f}")
import re as _re
_used = set()
for _f in ["paper.tex", "supplement.tex"]:
    _p = os.path.join(os.path.dirname(OUT), _f)
    if os.path.exists(_p): _used |= set(_re.findall(r"\\([A-Za-z]+)", open(_p).read()))
if _used and not os.environ.get("NOPRUNE"): M = {k: v for k, v in M.items() if k in _used}
with open(OUT, "w") as f:
    f.write("% generated by make_numbers.py from the result files; do not edit by hand\n")
    for k, v in M.items(): f.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
print(len(M), "macros"); print("\n".join(f"{k} = {v}" for k, v in M.items()))
