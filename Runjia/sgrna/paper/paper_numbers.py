"""Audit of every number in the paper (point form): each is recomputed from a stored result file, as `verify_numbers` does for the report.

    ./run_ext.sh sgrna.paper.paper_numbers

The checks are in four modules by topic (A: data, features, the flank signal and the hypotheses tested; B: transfer, design rules across
kingdoms, the label's ceiling, interpretability; C: the comparison with crisprHAL 2, cost, adaptive overfitting; D: the second review round of 23 Nov: one protocol,
the reach of the flank signal, controls, the full transfer table, more metrics against crisprHAL 2, the cost with its spread). Each states, next to
the number, which cohort and protocol it belongs to, because a value often recurs for a different quantity (for example +0.164 is random-row
cross-validation on the curated cohort and +0.157 the gene-grouped figure). This module adds the few checks that were missing after the
text was corrected. `verify_numbers` calls `run` so `./run_audit.sh` covers the paper too.

Not recomputable here, and cited instead: the replicate correlations of 0.71 to 0.77 and the field's "about 0.7" (Haeussler et al., 2016;
Konstantakos et al., 2022), and the 236 kb size of the C. rodentium screen (Ham et al., 2023).

Run:
    ./run_ext.sh sgrna.paper.paper_numbers      # the checks of A, B, C and D and this module's own, alone: one line per check, then the totals; exit 1 on a mismatch

Flags: none. `verify_numbers` calls `run(chk)` of this module, so `./run_audit.sh` covers the paper.

Reads:   its own checks read results/ blend_with_hal.csv, clean_vs_hal.csv, cohort_groups.csv, complexity.json, crisprhal_wide_window_folds.csv,
         crisprhal_wide_window_summary.csv, headtohead.csv, label_orientation.csv, sealed_holdout_gene.csv; the files of `paper_numbers_A`, `paper_numbers_B`,
         `paper_numbers_C` and `paper_numbers_D` are read by those modules
Writes:  nothing

Provides: `run(chk)` calls `paper_numbers_A.run`, `paper_numbers_B.run`, `paper_numbers_C.run` and `paper_numbers_D.run`, then makes the checks of this module
  (the genes of the published matrix's panel, the label's orientation, the sealed-gene drop under whole-gene pool folds, crisprHAL 2 at four input widths, the
  lead over its best configuration, the equal-weight blend, the size of the tree model); labels start "paper: ".
"""
from __future__ import annotations

import json

import pandas as pd

from ..common import OUT
from . import paper_numbers_A, paper_numbers_B, paper_numbers_C, paper_numbers_D

P = "paper: "


def run(chk):
    R = OUT
    paper_numbers_A.run(chk)
    paper_numbers_B.run(chk)
    paper_numbers_C.run(chk)
    paper_numbers_D.run(chk)
    # the published matrix's guides lie in a 1,222-gene panel
    cg = pd.read_csv(R / "cohort_groups.csv")
    chk(P + "genes in the published matrix's panel (cohort_groups.csv, gene grouping)",
        float(cg[(cg.cohort == "published") & (cg.grouping == "gene")].n_groups.iloc[0]), 1222, 0)
    # which way the label points: more cutting scores higher, shown by the guides with more than one genomic copy
    lo = pd.read_csv(OUT / "label_orientation.csv").iloc[0]
    chk(P + "guides with more than one genomic copy (label_orientation.csv)", float(lo.n_multi_copy), 118, 0)
    chk(P + "   their median label", float(lo.median_label_multi_copy), 2.11, 2)
    chk(P + "   median label of single-copy guides", float(lo.median_label_single_copy), 0.27, 2)
    # sealed-gene drop with whole genes held out inside the pool as well (first eight sealings; sealed.py (part gene))
    sg = pd.read_csv(OUT / "sealed_holdout_gene.csv")
    pv = sg.pivot(index="seal_seed", columns="arm", values=["gap_gene", "gap_random"])
    rnd = pv["gap_random"]["frozen"] - pv["gap_random"]["base_only"]
    gen = pv["gap_gene"]["frozen"] - pv["gap_gene"]["base_only"]
    chk(P + "sealings with the whole-gene pool control (of the 15)", float(len(rnd)), 8, 0)
    chk(P + "sealed-gene drop, random-row pool folds, those sealings", float(rnd.mean()), 0.0088, 4)
    chk(P + "sealed-gene drop, whole-gene pool folds, those sealings", float(gen.mean()), 0.0081, 4)
    chk(P + "   the part that random-row pool folds account for", float((rnd - gen).mean()), 0.0007, 4)
    # crisprHAL 2 retrained at four input widths on all five folds at its own published batch of 1,024, reached by four
    # accumulated micro-batches of 256 (EXTENSION_LOG.md sections 119 and 121), against FACER on the same folds
    # (headtohead.csv). The batch-256 first run is kept in crisprhal_wide_window_summary.csv and the report cites it only
    # for the claim that its paired spreads are about twice as wide.
    wb = pd.read_csv(OUT / "crisprhal_wide_window_summary_batch1024.csv").set_index("arm")
    wf = pd.read_csv(OUT / "crisprhal_wide_window_folds_batch1024.csv")
    ws = pd.read_csv(OUT / "crisprhal_wide_window_summary.csv").set_index("arm")       # the batch-256 run, for the spreads
    raw = pd.read_csv(OUT / "crisprhal_wide_window_batch1024.csv")
    hh = pd.read_csv(OUT / "headtohead.csv")
    hh = hh[hh.seed == 41].pivot_table(index="fold", columns="arm", values="spearman")
    pv = wf.pivot_table(index="fold", columns="arm", values="spearman")
    nf = wf.groupby("arm").fold.nunique()
    chk(P + "width: folds with the 23 nt / 378 nt / 1,023 nt / 2,023 nt arm",
        float(nf["core_23"] * 1000 + nf["native_378"] * 100 + nf["mid_1023"] * 10 + nf["wide_2023"]), 5555, 0)
    chk(P + "width: arms transcribed from the console at four decimals", float(raw.note.str.contains("console").sum()), 18, 0)
    chk(P + "width:   arms read from the run's own csv at full precision", float(raw.note.str.contains("full precision").sum()), 2, 0)
    chk(P + "width: every arm is at the published batch of 1,024", float(raw.batch.eq(1024).all()), 1, 0)

    chk(P + "width: crisprHAL 2 at 23 nt", float(wb.loc["core_23", "crisprhal_mean"]), 0.5687, 4)
    chk(P + "width:   FACER, 20-mer representation, same folds", float(wb.loc["core_23", "facer_mean"]), 0.5440, 4)
    chk(P + "width:   23 nt arm minus 378 nt arm", float(wb.loc["core_23", "vs_378_mean"]), -0.131, 3)
    d0 = (pv.core_23 - hh.curated_all)
    chk(P + "width:   crisprHAL 2 lead at 23 nt", -float(wb.loc["core_23", "lead_mean"]), 0.025, 3)
    chk(P + "width:   folds (of 5) in which crisprHAL 2 is ahead at 23 nt", float(5 - wb.loc["core_23", "folds_facer_ahead"]), 5, 0)
    chk(P + "width:   smallest of those leads", float(d0.min()), 0.0199, 4)
    chk(P + "width:   largest", float(d0.max()), 0.0283, 4)

    chk(P + "width: crisprHAL 2 at 378 nt", float(wb.loc["native_378", "crisprhal_mean"]), 0.6993, 4)
    chk(P + "width:   FACER matched to 378 nt, same folds", float(wb.loc["native_378", "facer_mean"]), 0.6724, 4)
    dm = (pv.native_378 - hh.curated_matched)
    chk(P + "width:   crisprHAL 2 lead at 378 nt", -float(wb.loc["native_378", "lead_mean"]), 0.027, 3)
    chk(P + "width:   its across-fold sd", float(wb.loc["native_378", "lead_sd"]), 0.005, 3)
    chk(P + "width:   folds (of 5) in which crisprHAL 2 is ahead at 378 nt", float(5 - wb.loc["native_378", "folds_facer_ahead"]), 5, 0)
    chk(P + "width:   smallest of those leads", float(dm.min()), 0.0199, 4)
    chk(P + "width:   largest", float(dm.max()), 0.0307, 4)

    d1 = (pv.mid_1023 - pv.native_378)
    chk(P + "width: 1,023 nt arm minus 378 nt arm", float(wb.loc["mid_1023", "vs_378_mean"]), -0.016, 3)
    chk(P + "width:   across-fold sd of that difference", float(wb.loc["mid_1023", "vs_378_sd"]), 0.006, 3)
    chk(P + "width:   folds below the 378 nt arm", float(wb.loc["mid_1023", "folds_below_378"]), 5, 0)
    chk(P + "width:   smallest fall", float(d1.max()), -0.0065, 4)
    chk(P + "width:   largest fall", float(d1.min()), -0.0202, 4)
    chk(P + "width: crisprHAL 2 at 1,023 nt", float(wb.loc["mid_1023", "crisprhal_mean"]), 0.6836, 4)

    d2 = (pv.wide_2023 - pv.native_378)
    chk(P + "width: 2,023 nt arm minus 378 nt arm", float(wb.loc["wide_2023", "vs_378_mean"]), -0.044, 3)
    chk(P + "width:   across-fold sd of that difference", float(wb.loc["wide_2023", "vs_378_sd"]), 0.011, 3)
    chk(P + "width:   folds below the 378 nt arm", float(wb.loc["wide_2023", "folds_below_378"]), 5, 0)
    chk(P + "width:   flattest fold for the widest arm is 3", float(d2.idxmax()), 3, 0)
    chk(P + "width:   its fall", float(d2.max()), -0.0331, 4)
    chk(P + "width:   steepest fold is 1", float(d2.idxmin()), 1, 0)
    chk(P + "width:   its fall", float(d2.min()), -0.0555, 4)
    chk(P + "width: crisprHAL 2 at 2,023 nt", float(wb.loc["wide_2023", "crisprhal_mean"]), 0.6552, 4)
    chk(P + "width:   FACER with full flank, same folds", float(wb.loc["wide_2023", "facer_mean"]), 0.7078, 4)
    d3 = (hh.curated_flank - pv.wide_2023)
    chk(P + "width:   FACER lead at 2,023 nt", float(wb.loc["wide_2023", "lead_mean"]), 0.053, 3)
    chk(P + "width:   folds in which FACER is ahead at 2,023 nt", float(wb.loc["wide_2023", "folds_facer_ahead"]), 5, 0)
    chk(P + "width:   smallest lead", float(d3.min()), 0.0420, 4)
    chk(P + "width:   largest lead", float(d3.max()), 0.0624, 4)

    # "the same conclusion with every paired spread about twice as wide" at batch 256, and the accumulation check.
    for _arm in ("core_23", "mid_1023", "wide_2023"):
        chk(P + f"width: batch-256 paired sd at {_arm} is the wider of the two",
            float(ws.loc[_arm, "vs_378_sd"] > wb.loc[_arm, "vs_378_sd"]), 1, 0)
        chk(P + f"width:   and the batch-256 arm is still below its own 378 nt in 5 of 5",
            float(ws.loc[_arm, "folds_below_378"]), 5, 0)
    _first = pd.read_csv(OUT / "crisprhal_wide_window.csv")
    for _arm, _want in (("core_23", 0.0004), ("native_378", 0.0031)):
        _true = _first[(_first.arm == _arm) & (_first.batch == 1024) & (_first.fold == 1)].spearman.iloc[0]
        _acc = raw[(raw.arm == _arm) & (raw.fold == 1)].spearman.iloc[0]
        chk(P + f"width: accumulated minus a true batch of 1,024 at {_arm}, fold 1", abs(_acc - _true), _want, 4)
    # the lead over the best configuration found for crisprHAL 2, on the 1,204 genes held out of the settings search
    cv = pd.read_csv(OUT / "clean_vs_hal.csv")
    r = cv[cv.vs.str.contains("tuned configuration") & (cv.arm == "tuned XGBoost (d099x)")].iloc[0]
    chk(P + "1,204 held-out genes: tuned FACER minus crisprHAL 2's best configuration found", float(r["diff"]), 0.0240, 4)
    chk(P + "   lower", float(r.lo), 0.0162, 4)
    chk(P + "   upper", float(r.hi), 0.0318, 4)
    # averaging with crisprHAL 2 on its SpCas9 split
    bw = pd.read_csv(OUT / "blend_with_hal.csv")
    b = bw[(bw.split == "wt") & (bw.weight_on_crisprhal == 0.5)].iloc[0]
    chk(P + "equal-weight blend minus the better single model, SpCas9 split", float(b.vs_best_single), 0.0085, 4)
    chk(P + "   lower", float(b.lo), 0.0040, 4)
    chk(P + "   upper", float(b.hi), 0.0127, 4)
    # size of the fitted model: leaf values against leaf values plus each split's column and threshold
    cx = json.loads((R / "complexity.json").read_text())
    chk(P + "tree model size counting each split's column and threshold", float(cx["parameters_incl_structure"]), 18244, 0)
    chk(P + "crisprHAL 2 parameters over that count", cx["crisprhal2"]["WT-SpCas9"] / cx["parameters_incl_structure"], 43, 0)

    # ---------------------------------------------------------------------------------------- the figures' own numbers
    # Figures 6, 7 and 8 draw Tables 3, 2 and 11, and every cell of those is pinned already (Table 2 in report R1, Table 3
    # in paper_numbers_D, Table 11 in paper_marks). What is new is what the figures *derive* and print as text: the ratio
    # on fig6b, the fold counts beside each bar, and the ceiling fig8a now carries. Those are checked here.
    from . import figures as _fg
    _ab = pd.read_csv(OUT / "ablation_paper_folds_summary.csv").set_index("family")
    chk(P + "fig6b: the flank columns' share of family D's gain, %",
        float(_ab.loc["d_mechanics, flank columns only", "gain_same_selection"]
              / _ab.loc["d_mechanics", "gain_same_selection"]) * 100, 99, 0)
    chk(P + "fig6a: families drawn", float(sum(1 for f in _fg.FAMILY if f in _ab.index)), 11, 0)
    chk(P + "fig6a: of them in Table 3", float(len(_fg.TABLE3)), 7, 0)
    chk(P + "fig6a: the only family not ahead on every fold is H, folds positive",
        float(_ab.loc["h_offtarget", "folds_positive_same_selection"]), 7, 0)
    chk(P + "fig6a: and every other family is ahead on all 15",
        float(min(_ab.loc[f, "folds_positive_same_selection"] for f in _fg.FAMILY if f != "h_offtarget")), 15, 0)
    _hs = pd.read_csv(OUT / "handnamed_split.csv").set_index("arm")
    chk(P + "fig7a: the widest arm drawn, columns", float(_hs.n_columns.max()), 427, 0)
    chk(P + "fig7a: 17 more columns than the 364, and rho falls by",
        float(_hs.loc["base_364", "spearman"] - _hs.loc["+noncomputable_17", "spearman"]), 0.0007, 4)
    _rs = pd.read_csv(OUT / "representation_scarce.csv")
    chk(P + "fig7b: the narrow arm's columns", float(_rs[_rs.arm == "portable"].n_columns.iloc[0]), 412, 0)
    chk(P + "fig7b: the wide arm's columns", float(_rs[_rs.arm == "published_full"].n_columns.iloc[0]), 6232, 0)
    _pv = _rs.pivot_table(index=["n_train", "seed", "fold"], columns="arm", values="rho")
    for _n, _pos in ((4000, 21), (8000, 15), (11104, 8)):
        _g = _pv.xs(_n, level="n_train").dropna()
        chk(P + f"fig7b: at {_n:,} training rows, folds where the 412 are ahead",
            float((_g["portable"] - _g["published_full"] > 0).sum()), _pos, 0)
    _sc = _fg._fold_scores()
    chk(P + "fig8a: the ceiling line, from the screen's own replicate agreement", _fg._ceiling()[4], 0.9460, 4)
    chk(P + "fig8b: BoostMEC is behind crisprHAL 2 on every one of the folds",
        float((_sc["BoostMEC"] - _sc["crisprHAL 2"] > 0).sum()), 0, 0)
    chk(P + "fig8b: and the frozen baseline ahead on every one",
        float((_sc["FACER default"] - _sc["crisprHAL 2"] > 0).sum()), 15, 0)
    _lx = pd.read_csv(OUT / "lgb_vs_xgb.csv").set_index("model")
    chk(P + "fig8b: the three tuned arms' leads over crisprHAL 2 span",
        float(_lx.loc[["cat167x", "lgb045x", "FACER tuned"], "lead_mean_vs_crisprhal"].max()
              - _lx.loc[["cat167x", "lgb045x", "FACER tuned"], "lead_mean_vs_crisprhal"].min()), 0.0007, 4)

    # fig9_memory, redrawn on 18 December from the unpinned rows (section 134): no thread cap, which is the instrument
    # Table 12's training column is measured on, so the five tree models' seconds are the table's to 7% on CPU-seconds and
    # crisprHAL 2's are not (1.23x; `report_checks_R6` pins both). What the figure is for is the third quantity,
    # memory-seconds, which the table has no column for and which does not rank the models the same way a peak does.
    _tr = pd.read_csv(OUT / "cost_trace_summary_models.csv").query("threads == 0").set_index("config")
    chk(P + "fig9: models drawn", float(len(_tr)), 8, 0)
    chk(P + "fig9a: crisprHAL 2, seconds of wall clock", float(_tr.loc["crisprHAL 2", "wall_s"]), 1777, 0)
    chk(P + "fig9a:   and the frozen baseline's", float(_tr.loc["FACER default", "wall_s"]), 14.5, 1)
    chk(P + "fig9b: crisprHAL 2, GB-seconds", float(_tr.loc["crisprHAL 2", "gb_seconds"]), 7359, 0)
    chk(P + "fig9b:   the frozen baseline's", float(_tr.loc["FACER default", "gb_seconds"]), 48.6, 1)
    chk(P + "fig9b:   so the ratio in memory-seconds is",
        float(_tr.loc["crisprHAL 2", "gb_seconds"] / _tr.loc["FACER default", "gb_seconds"]), 151, 0)
    chk(P + "fig9b:   against this ratio in wall clock",
        float(_tr.loc["crisprHAL 2", "wall_s"] / _tr.loc["FACER default", "wall_s"]), 122, 0)
    # BoostMEC holds the least memory of the eight and is not the quickest, which is the figure's point in one row
    chk(P + "fig9b: BoostMEC holds the least memory of the eight (1 = yes)",
        float(_tr["gb_seconds"].idxmin() == "BoostMEC"), 1, 0)
    chk(P + "fig9b:   but it is not the quickest (1 = it is not)",
        float(_tr["wall_s"].idxmin() != "BoostMEC"), 1, 0)
    chk(P + "fig9b:   BoostMEC's peak, GB", float(_tr.loc["BoostMEC", "peak_gb"]), 0.54, 2)
    chk(P + "fig9b:   crisprHAL 2's peak is only this many times larger",
        float(_tr.loc["crisprHAL 2", "peak_gb"] / _tr.loc["BoostMEC", "peak_gb"]), 8.5, 1)


if __name__ == "__main__":
    from .standalone import run_alone
    run_alone(run, "paper")
