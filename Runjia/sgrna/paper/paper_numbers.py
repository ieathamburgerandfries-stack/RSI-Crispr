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
    # crisprHAL 2 retrained at four input widths on all five folds (crisprhal_wide_window_folds.csv: Colab T4 for 14 arms, local CPU for the
    # 23 nt arms of folds 2-5 and the 378 nt arms of folds 2 and 3), against FACER on the same folds (headtohead.csv)
    ws = pd.read_csv(OUT / "crisprhal_wide_window_summary.csv").set_index("arm")
    wf = pd.read_csv(OUT / "crisprhal_wide_window_folds.csv")
    nf = wf.groupby("arm").fold.nunique()
    chk(P + "width: folds with the 23 nt / 378 nt / 1,023 nt / 2,023 nt arm",
        float(nf["core_23"] * 1000 + nf["native_378"] * 100 + nf["mid_1023"] * 10 + nf["wide_2023"]), 5555, 0)
    chk(P + "width: arms trained on the CPU (the 23 nt arms of folds 2-5 and the 378 nt arms of folds 2-3)",
        float(wf.note.str.startswith("local").sum()), 6, 0)
    hh = pd.read_csv(OUT / "headtohead.csv")
    hh = hh[hh.seed == 41].pivot_table(index="fold", columns="arm", values="spearman")
    pv = wf.pivot_table(index="fold", columns="arm", values="spearman")
    chk(P + "width: crisprHAL 2 at 23 nt, mean over five folds", float(ws.loc["core_23", "crisprhal_mean"]), 0.5556, 4)
    chk(P + "width:   FACER, 20-mer representation, same folds", float(ws.loc["core_23", "facer_mean"]), 0.5440, 4)
    chk(P + "width:   crisprHAL 2 lead at 23 nt", -float(ws.loc["core_23", "lead_mean"]), 0.012, 3)
    chk(P + "width:   folds (of 5) in which crisprHAL 2 is ahead at 23 nt", float(5 - ws.loc["core_23", "folds_facer_ahead"]), 5, 0)
    chk(P + "width: crisprHAL 2 at 378 nt, mean over five folds", float(ws.loc["native_378", "crisprhal_mean"]), 0.6810, 4)
    chk(P + "width:   FACER matched to 378 nt, same folds", float(ws.loc["native_378", "facer_mean"]), 0.6724, 4)
    chk(P + "width:   crisprHAL 2 lead at 378 nt", -float(ws.loc["native_378", "lead_mean"]), 0.009, 3)
    chk(P + "width:   its across-fold sd", float(ws.loc["native_378", "lead_sd"]), 0.014, 3)
    chk(P + "width:   folds (of 5) in which crisprHAL 2 is ahead at 378 nt", float(5 - ws.loc["native_378", "folds_facer_ahead"]), 4, 0)
    chk(P + "width:   crisprHAL 2 lead at 378 nt on fold 3", float(pv.loc[3, "native_378"] - hh.loc[3, "curated_matched"]), -0.013, 3)
    chk(P + "width:   lowest of its five 378 nt scores is fold 3's", float(pv.native_378.idxmin()), 3, 0)
    chk(P + "width:   fold 3's 378 nt score", float(pv.loc[3, "native_378"]), 0.6602, 4)
    chk(P + "width: crisprHAL 2 at 378 nt, mean over five folds, published batch (headtohead.csv, five-fold ρ 0.6971 in the report)",
        float(ws.loc["native_378", "crisprhal_mean"]) - 0.6971, -0.016, 3)
    chk(P + "width: 23 nt arm minus 378 nt arm, mean over five folds", float(ws.loc["core_23", "vs_378_mean"]), -0.125, 3)
    d1 = (pv.mid_1023 - pv.native_378)
    chk(P + "width: 1,023 nt arm minus 378 nt arm, mean over five folds", float(ws.loc["mid_1023", "vs_378_mean"]), -0.020, 3)
    chk(P + "width:   across-fold sd of that difference", float(ws.loc["mid_1023", "vs_378_sd"]), 0.013, 3)
    chk(P + "width:   folds below the 378 nt arm", float(ws.loc["mid_1023", "folds_below_378"]), 5, 0)
    chk(P + "width:   smallest fall", float(d1.max()), -0.005, 3)
    chk(P + "width:   largest fall", float(d1.min()), -0.040, 3)
    chk(P + "width: crisprHAL 2 at 1,023 nt, mean over five folds", float(ws.loc["mid_1023", "crisprhal_mean"]), 0.6615, 3)
    d2 = (pv.wide_2023 - pv.native_378)
    chk(P + "width: 2,023 nt arm minus 378 nt arm, mean over five folds", float(ws.loc["wide_2023", "vs_378_mean"]), -0.039, 3)
    chk(P + "width:   across-fold sd of that difference", float(ws.loc["wide_2023", "vs_378_sd"]), 0.024, 3)
    chk(P + "width:   folds below the 378 nt arm", float(ws.loc["wide_2023", "folds_below_378"]), 5, 0)
    chk(P + "width:   smallest fall (fold 3)", float(d2.max()), -0.003, 3)
    chk(P + "width:   largest fall", float(d2.min()), -0.058, 3)
    chk(P + "width: crisprHAL 2 at 2,023 nt, mean over five folds", float(ws.loc["wide_2023", "crisprhal_mean"]), 0.6421, 4)
    chk(P + "width:   FACER with full flank, same folds", float(ws.loc["wide_2023", "facer_mean"]), 0.7078, 4)
    d3 = (hh.curated_flank - pv.wide_2023)
    chk(P + "width:   FACER lead at 2,023 nt, mean over five folds", float(ws.loc["wide_2023", "lead_mean"]), 0.066, 3)
    chk(P + "width:   folds in which FACER is ahead at 2,023 nt", float(ws.loc["wide_2023", "folds_facer_ahead"]), 5, 0)
    chk(P + "width:   smallest lead", float(d3.min()), 0.055, 3)

    # The same experiment at the published batch of 1,024, reached by four accumulated micro-batches of 256
    # (section 121). A separate summary file: the two batches are separate experiments and are never averaged.
    wb = pd.read_csv(OUT / "crisprhal_wide_window_summary_batch1024.csv").set_index("arm")
    chk(P + "width 1024: every arm has all five folds", float(wb.n_folds.min()), 5, 0)
    chk(P + "width 1024: crisprHAL 2 at 23 nt", float(wb.loc["core_23", "crisprhal_mean"]), 0.5687, 4)
    chk(P + "width 1024: crisprHAL 2 at 378 nt", float(wb.loc["native_378", "crisprhal_mean"]), 0.6993, 4)
    chk(P + "width 1024: crisprHAL 2 at 1,023 nt", float(wb.loc["mid_1023", "crisprhal_mean"]), 0.6836, 4)
    chk(P + "width 1024: crisprHAL 2 at 2,023 nt", float(wb.loc["wide_2023", "crisprhal_mean"]), 0.6552, 4)
    chk(P + "width 1024: 1,023 nt arm minus 378 nt arm", float(wb.loc["mid_1023", "vs_378_mean"]), -0.016, 3)
    chk(P + "width 1024:   folds below the 378 nt arm", float(wb.loc["mid_1023", "folds_below_378"]), 5, 0)
    chk(P + "width 1024: 2,023 nt arm minus 378 nt arm", float(wb.loc["wide_2023", "vs_378_mean"]), -0.044, 3)
    chk(P + "width 1024:   folds below the 378 nt arm", float(wb.loc["wide_2023", "folds_below_378"]), 5, 0)
    # The spreads roughly halve: the report says so, so pin the ratio rather than the claim.
    for _arm in ("core_23", "mid_1023", "wide_2023"):
        chk(P + f"width 1024:   paired sd at {_arm} is below the batch-256 sd",
            float(wb.loc[_arm, "vs_378_sd"] < ws.loc[_arm, "vs_378_sd"]), 1, 0)
    # The comparison with FACER moves in crisprHAL 2's favour. lead_mean is FACER minus crisprHAL 2.
    chk(P + "width 1024: crisprHAL 2 lead at 378 nt", float(-wb.loc["native_378", "lead_mean"]), 0.027, 3)
    chk(P + "width 1024:   folds in which FACER is ahead at 378 nt", float(wb.loc["native_378", "folds_facer_ahead"]), 0, 0)
    chk(P + "width 1024:   the same at batch 256, for the fold FACER took", float(ws.loc["native_378", "folds_facer_ahead"]), 1, 0)
    chk(P + "width 1024: crisprHAL 2 lead at 23 nt", float(-wb.loc["core_23", "lead_mean"]), 0.025, 3)
    chk(P + "width 1024: FACER lead at 2,023 nt", float(wb.loc["wide_2023", "lead_mean"]), 0.053, 3)
    chk(P + "width 1024:   folds in which FACER is ahead at 2,023 nt", float(wb.loc["wide_2023", "folds_facer_ahead"]), 5, 0)
    chk(P + "width:   largest lead", float(d3.max()), 0.079, 3)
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


if __name__ == "__main__":
    from .standalone import run_alone
    run_alone(run, "paper")
