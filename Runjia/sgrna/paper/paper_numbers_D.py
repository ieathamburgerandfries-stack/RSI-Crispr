"""Audit of the numbers added to the paper (point form) in the second pass of 23 Nov 2026: one protocol, the reach of the flank signal, controls, the transfer matrix,
FACER against crisprHAL 2 on more metrics, and the data counts behind the Methods. Every check recomputes its number from a stored file by a different route
from the one that wrote the text (the text is generated from the same files by a build script outside the repository, so a stale figure in the Doc cannot survive a
changed file).

    ./run_ext.sh sgrna.paper.paper_numbers_D

Run:
    ./run_ext.sh sgrna.paper.paper_numbers_D      # this module alone, through `standalone.run_alone`; `verify_numbers` calls `run(chk)` through `paper_numbers`

Flags: none.
Provides:
    run(chk)   one `chk(label, computed, claimed, decimals)` call per number of the second pass, labelled [D<n>] by the section of the paper it belongs to (D11 is the transfer comparison with crisprHAL 2, D15 the repeated timings, D17 and D19 BoostMEC, D29 crisprHAL 2's matched search, D30 the eSpCas9 retune, D31 the matched baseline search)

Reads:   `results/` files by name inside each check (`transfer_vs_crisprhal_kingdom.csv`, `boostmec_*.csv`, `cost_repeats_*.csv`, `eukaryote_transfer.csv`, the nuclease and kingdom comparisons, the cohort counts, `tune_esp_confirm.csv` and `vs_crisprhal_espcas9_retuned.csv` for [D30], `tune_base_confirm.csv` with `tune_confirm.csv` for [D31], ...).
Writes:  nothing.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from scipy.stats import t as student_t

from .. import config
from ..common import OUT

P = "paper D: "


def run(chk):
    R = OUT
    # ---------------------------------------------------------------------------------------------------- Methods: the data
    raw = pd.read_csv(config.EXTERNAL / "crisprHAL" / "rawData" / "E_coli_WTSpCas9_counts.tsv", sep="\t")
    chk(P + "[D1] raw guides in crisprHAL 2's counts file", float(len(raw)), 121340, 0)
    ctl = (raw.dCas1_NS + raw.dCas2_NS) / 2
    chk(P + "[D1] ... with a mean unselected count of at least 73 (the cutoff; 33,567 are curated, the rest do not locate)", float((ctl >= 73).sum()), 33871, 0)
    from .hooks import genome
    chk(P + "[D1] NC_000913.2: genome length, bp", float(genome.genome_length()), 4639675, 0)
    gt = pd.read_csv(config.GENE_TABLE, sep="\t")
    chk(P + "[D1] genes in the reference gene table", float(len(gt)), 4499, 0)
    cg = pd.read_csv(R / "cohort_groups.csv").set_index(["cohort", "grouping"])
    chk(P + "[D1] curated guides in no gene (33,567 minus those in genes)", 33567 - float(cg.loc[("curated", "gene"), "n"]), 3364, 0)
    ck = pd.read_csv(OUT / "curation_check.csv").set_index("stratum")
    chk(P + "[D2] curation check: single-site guides among the raw 121,340", float(ck.single_site_guides.iloc[0]), 60811, 0)
    chk(P + "[D2]   ... of them kept (unselected count at least 73)", float(ck.kept_guides.iloc[0]), 33449, 0)
    chk(P + "[D2]   guides with 30 to 72 unselected counts (discarded)", float(ck.loc["30-72", "n"]), 18733, 0)
    chk(P + "[D2]   their flank-GC correlation with the cutting score", float(ck.loc["30-72", "spearman_flank_gc"]), 0.159, 3)
    chk(P + "[D2]   their lowest-decile deficit, SD", float(abs(ck.loc["30-72", "lowest_decile_deficit_sd"])), 0.94, 2)
    kept = ck.loc[["73-108", "109-168", "169+"]]
    chk(P + "[D2]   kept guides: smallest flank-GC correlation", float(kept.spearman_flank_gc.min()), 0.175, 3)
    chk(P + "[D2]   kept guides: largest flank-GC correlation", float(kept.spearman_flank_gc.max()), 0.188, 3)
    chk(P + "[D2]   kept guides: smallest deficit, SD", float(abs(kept.lowest_decile_deficit_sd).min()), 0.97, 2)
    chk(P + "[D2]   kept guides: largest deficit, SD", float(abs(kept.lowest_decile_deficit_sd).max()), 1.02, 2)
    chk(P + "[D2]   chance of being kept by decile of flank GC: lowest", float(ck.inclusion_by_decile_min.iloc[0]), 0.53, 2)
    chk(P + "[D2]   ... highest", float(ck.inclusion_by_decile_max.iloc[0]), 0.57, 2)
    # the released matrix: an alphabetical block of genes
    ids = pd.read_csv(config.BASE_MATRIX, usecols=[0]).iloc[:, 0].astype(str)
    ids = ids[ids != "sgRNAID"]
    genes = ids.str.split("_").str[0].str.replace(r"b\d{4}$", "", regex=True)
    order = list(dict.fromkeys(genes))
    chk(P + "[D3] released matrix: guide rows", float(len(ids)), 13880, 0)
    chk(P + "[D3]   distinct gene identifiers in its row names", float(len(order)), 1225, 0)
    chk(P + "[D3]   genes are contiguous and in alphabetical order (1 = yes)", float(order == sorted(order, key=str.lower) and (genes != genes.shift()).sum() == len(order)), 1, 0)
    chk(P + "[D3]   first gene is aaeA and last is leuC (1 = yes)", float(order[0] == "aaeA" and order[-1] == "leuC"), 1, 0)

    # ---------------------------------------------------------------------------------------------------- the headline protocol and the reach of the flank
    fr = pd.read_csv(OUT / "flank_scale.csv")
    bb = fr[fr.arm == "base"].set_index(["seed", "fold"]).rho
    ff = fr[fr.arm == "family A shifted 0"].set_index(["seed", "fold"]).rho
    idx = bb.index.intersection(ff.index)
    gg = ff.loc[idx] - bb.loc[idx]
    chk(P + "[D4] folds with both the 20-mer and the aligned family A (3 seeds x 5)", float(len(idx)), 15, 0)
    chk(P + "[D4] rho of the 20-mer alone, mean over folds", float(bb.loc[idx].mean()), 0.547, 3)
    chk(P + "[D4] rho with family A, mean over folds", float(ff.loc[idx].mean()), 0.707, 3)
    chk(P + "[D4] gain from flank features, mean over folds", float(gg.mean()), 0.161, 3)
    chk(P + "[D4]   its sd over folds", float(gg.std(ddof=1)), 0.010, 3)
    chk(P + "[D4]   folds in which it is positive", float((gg > 0).sum()), 15, 0)
    fs = pd.read_csv(OUT / "flank_scale_summary.csv").set_index("arm")
    for W, claimed in ((200, 0.1062), (250, 0.1057), (5000, 0.0423)):
        chk(P + f"[D5] gain from two GC columns at W = {W} nt (three seeds, 15 folds)", float(fs.loc[f"gc W={W}", "gain"]), claimed, 4)
    for W, lo, hi in ((200, 0.1008, 0.1115), (250, 0.1005, 0.1109), (5000, 0.0365, 0.0481)):
        chk(P + f"[D5]   its interval at W = {W} nt, lower end", float(fs.loc[f"gc W={W}", "gain_lo"]), lo, 4)
        chk(P + f"[D5]   upper end", float(fs.loc[f"gc W={W}", "gain_hi"]), hi, 4)
    _gcw = fs[fs.index.str.startswith("gc W=")]
    chk(P + "[D5] windows of the single-window GC sweep", float(len(_gcw)), 14, 0)
    chk(P + "[D5]   seeds behind every one of them", float(_gcw.seeds.min()), 3, 0)
    chk(P + "[D5]   the best of the 14 is 200 nt (1 = yes)", float(_gcw.gain.idxmax() == "gc W=200"), 1, 0)
    chk(P + "[D5]   windows within 0.01 of it (150 to 500 nt)", float((_gcw.gain > _gcw.gain.max() - 0.01).sum()), 6, 0)
    chk(P + "[D5]   share of the whole 348-column family the two columns at 200 nt recover, %",
        100 * float(_gcw.loc["gc W=200", "gain"]) / float(fs.loc["family A shifted 0", "gain"]), 66, 0)
    chk(P + "[D5]   they are exactly 150, 200, 250, 300, 400 and 500 nt (1 = yes)",
        float(sorted(int(a.split("=")[1]) for a in _gcw.index[_gcw.gain > _gcw.gain.max() - 0.01]) == [150, 200, 250, 300, 400, 500]), 1, 0)
    for k, claimed in (("gc", 0.113), ("gcpur", 0.113), ("base4", 0.108)):
        chk(P + f"[D5] gain from the {k} composition of the four windows", float(fs.loc[f"{k} at 50/250/500/1000", "gain"]), claimed, 3)
    sh = fs[fs.index.str.startswith("family A shifted")]
    full = float(sh.loc["family A shifted 0", "gain"])
    for s_, claimed, _lo6, _hi6 in ((100, 68, 0.1034, 0.1146), (300, 57, 0.0855, 0.0975), (1000, 31, 0.0448, 0.0555), (3000, 6, 0.0049, 0.0132)):
        chk(P + f"[D6] gain retained when family A is read from {s_:,} bp away, % of the aligned gain (three seeds since 7 December)",
            100 * float(sh.loc[f"family A shifted {s_}", "gain"]) / full, claimed, 0)
        chk(P + f"[D6]   its interval at {s_:,} bp, lower end", float(sh.loc[f"family A shifted {s_}", "gain_lo"]), _lo6, 4)
        chk(P + f"[D6]   upper end", float(sh.loc[f"family A shifted {s_}", "gain_hi"]), _hi6, 4)
    for s_, claimed in ((10000, -0.0001), (100000, 0.0001), (1000000, -0.0005)):
        chk(P + f"[D6] gain in rho when family A is read from {s_:,} bp away (none left)", float(sh.loc[f"family A shifted {s_}", "gain"]), claimed, 4)
        chk(P + f"[D6]   its interval contains zero at {s_:,} bp (1 = yes)",
            float(float(sh.loc[f"family A shifted {s_}", "gain_lo"]) <= 0 <= float(sh.loc[f"family A shifted {s_}", "gain_hi"])), 1, 0)
    chk(P + "[D6] seeds behind every arm of the displacement ladder", float(sh.seeds.min()), 3, 0)
    rt = pd.read_csv(OUT / "flank_reach_retention.csv")                  # the retention ladder, one step per decade, flank cut from the genome at the offset (three seeds, 15 folds)
    rw, rn = rt[rt.method == "window"].set_index("offset_bp"), rt[rt.method == "nearest guide"].set_index("offset_bp")
    for off, claimed in ((1, 88), (10, 80), (100, 66), (1000, 31)):
        chk(P + f"[D6 reach, text] gain kept when the flank is cut from the genome {off:,} bp away, seeds 41 to 43, 15 folds, % of the aligned gain", 100 * float(rw.loc[off, "retention"]), claimed, 0)
    for off, claimed in ((10000, 0.0001), (100000, 0.0001), (1000000, -0.0012)):
        chk(P + f"[D6 reach, text] gain in rho when the flank is cut from the genome {off:,} bp away, seeds 41 to 43, 15 folds (none left)", float(rw.loc[off, "gain"]), claimed, 4)
    chk(P + "[D6 reach] the exact-offset and the nearest-guide arms agree within 3 points of retention at 100 bp and 1 kb (1 = yes)",
        float(all(abs(float(rw.loc[o, "retention"]) - float(rn.loc[o, "retention"])) < 0.03 for o in (100, 1000))), 1, 0)

    # ---------------------------------------------------------------------------------------------------- the step, the slope, the target GC, the gate
    de = pd.read_csv(OUT / "signal_decile.csv")
    chk(P + "[D7] genic guides in the deciles of flank GC", float(de.n.sum()), 30203, 0)
    chk(P + "[D7] mean score in the lowest decile of flank GC", float(de.mean_label.iloc[0]), -3.154, 3)
    chk(P + "[D7]   its gap to the rest, label units", float(abs(de.gap_vs_rest.iloc[0])), 3.16, 2)
    chk(P + "[D7] every |mean score| among deciles 3 to 10 is below 0.15 (1 = yes)", float(de.mean_label.iloc[2:].abs().max() < 0.15), 1, 0)
    sl = pd.read_csv(OUT / "signal_slope.csv").drop_duplicates("base").set_index("base")
    chk(P + "[D7] Spearman of score with flank GC, base A at position 20", float(sl.loc["A", "spearman"]), 0.219, 3)
    chk(P + "[D7]   base G", float(sl.loc["G", "spearman"]), 0.119, 3)
    chk(P + "[D7]   base A, lower end of the interval", float(sl.loc["A", "lo"]), 0.186, 3)
    chk(P + "[D7]   base G, upper end of the interval", float(sl.loc["G", "hi"]), 0.146, 3)
    cr = pd.read_csv(OUT / "signal_corr.csv")
    gcp = cr[(cr.statistic == "GC") & cr.window_nt.isin([50, 250, 500, 1000])].partial_given_target_gc
    chk(P + "[D7] partial correlation of flank GC with the score, smallest of the 8 windows", float(gcp.min()), 0.146, 3)
    chk(P + "[D7]   largest", float(gcp.max()), 0.203, 3)
    pu = cr[(cr.statistic == "purine") & cr.window_nt.isin([50, 250, 500, 1000])].partial_given_target_gc
    chk(P + "[D7] partial correlation of flank purine, smallest of the 8 windows", float(pu.min()), -0.018, 3)
    chk(P + "[D7]   largest", float(pu.max()), 0.000, 3)
    tg = pd.read_csv(OUT / "signal_target_gc.csv")
    chk(P + "[D7] flank gain among the GC-poorest fifth of targets", float(tg.gain.iloc[0]), 0.349, 3)
    chk(P + "[D7]   among the GC-richest fifth", float(tg.gain.iloc[-1]), 0.072, 3)
    chk(P + "[D7]   quintiles in which it is positive", float((tg.gain_lo > 0).sum()), 5, 0)
    gt_ = pd.read_csv(OUT / "gate_test.csv").pivot_table(index=["seed", "fold"], columns="model", values=["rho", "r2"])
    dr2 = gt_["r2"]["with interaction"] - gt_["r2"]["additive"]
    drho = gt_["rho"]["with interaction"] - gt_["rho"]["additive"]
    chk(P + "[D8] gate test: R2 of the interaction model minus the additive one", float(dr2.mean()), 0.0035, 4)
    chk(P + "[D8]   folds in which it is better", float((dr2 > 0).sum()), 15, 0)
    chk(P + "[D8]   rho difference", float(drho.mean()), 0.0007, 4)
    chk(P + "[D8]   folds in which it is better", float((drho > 0).sum()), 14, 0)

    # ---------------------------------------------------------------------------------------------------- controls
    m = pd.read_csv(OUT / "mappability_stratum.csv").set_index("stratum")
    r = lambda p: m[m.index.str.startswith(p)].iloc[0]
    for lab, p, gain, lo, hi, n_ in (("all guides", "all guides", 0.161, 0.149, 0.171, 33567), ("no repeat signal", "strict", 0.157, 0.145, 0.169, 26146),
                                      ("any repeat signal", "the rest", 0.175, 0.150, 0.199, 7421), ("over 10% repeated 25-mers", "more than 10%", 0.261, 0.190, 0.334, 852),
                                      ("a seed duplicate", "a seed duplicate", 0.142, 0.113, 0.173, 1938), ("published block genes", "genes of the published", 0.102, 0.089, 0.115, 10530),
                                      ("all other genes", "all other genes", 0.180, 0.164, 0.197, 19673)):
        x = r(p)
        chk(P + f"[D9] mappability: gain, {lab}: n", float(x.n), n_, 0)
        chk(P + f"[D9]   gain", float(x.gain_A), gain, 3)
        chk(P + f"[D9]   lower end", float(x.gain_A_lo), lo, 3)
        chk(P + f"[D9]   upper end", float(x.gain_A_hi), hi, 3)
    chk(P + "[D9] gain given the uniqueness columns, all guides", float(r("all guides").gain_A_given_U), 0.159, 3)
    dp = pd.read_csv(OUT / "mappability_depth.csv").set_index("stratum")
    for k, claimed in (("control depth, lowest third", 0.166), ("control depth, middle third", 0.161), ("control depth, highest third", 0.155)):
        chk(P + f"[D9] gain in the {k}", float(dp.loc[k, "gain_A"]), claimed, 3)
    chk(P + "[D9] gain given control depth, all guides", float(dp.loc["all guides", "gain_A_given_D"]), 0.160, 3)
    chk(P + "[D9]   rho of 20-mer plus depth minus 20-mer alone (0 = depth adds nothing)", float(dp.loc["all guides", "rho_base+D"] - dp.loc["all guides", "rho_base"]), 0.0, 3)
    cs = pd.read_csv(OUT / "sealed_crossscreen.csv")
    chk(P + "[D10] sealed genes scored with eSpCas9 labels: draws", float(len(cs)), 15, 0)
    chk(P + "[D10]   mean gain", float(cs.gain_esp.mean()), 0.103, 3)
    half = 1.96 * cs.gain_esp.std(ddof=1) / np.sqrt(len(cs))
    chk(P + "[D10]   lower end of mean +- 1.96 se", float(cs.gain_esp.mean() - half), 0.100, 3)
    chk(P + "[D10]   upper end", float(cs.gain_esp.mean() + half), 0.107, 3)
    chk(P + "[D10]   draws with a positive gain", float((cs.gain_esp > 0).sum()), 15, 0)
    chk(P + "[D10]   smallest gain", float(cs.gain_esp.min()), 0.092, 3)
    chk(P + "[D10]   largest gain", float(cs.gain_esp.max()), 0.116, 3)
    chk(P + "[D10]   gain on the WT labels of the same sealed genes", float(cs.gain_wt.mean()), 0.156, 3)
    chk(P + "[D10]   eSpCas9 rho with the 20-mer alone", float(cs.rho_base.mean()), 0.566, 3)
    chk(P + "[D10]   with family A", float(cs.rho_A.mean()), 0.669, 3)

    # ---------------------------------------------------------------------------------------------------- transfer
    tn = pd.read_csv(OUT / "transfer_vs_crisprhal_nuclease.csv")
    ab = tn[tn.subset.str.startswith("guides absent")].set_index("model")
    chk(P + "[D11] eSpCas9 guides absent from the SpCas9 screen", float(ab.n.iloc[0]), 25922, 0)
    chk(P + "[D11]   the frozen baseline, trained on the 26,830 SpCas9 training guides: rho", float(ab.loc["facer_frozen", "rho"]), 0.659, 3)
    chk(P + "[D11]   FACER tuned", float(ab.loc["facer_tuned", "rho"]), 0.678, 3)
    chk(P + "[D11]   crisprHAL 2 released WT weights", float(ab.loc["facer_frozen", "crisprhal"]), 0.633, 3)
    chk(P + "[D11]   lead of the frozen baseline", float(ab.loc["facer_frozen", "diff"]), 0.025, 3)
    chk(P + "[D11]   its lower end", float(ab.loc["facer_frozen", "lo"]), 0.021, 3)
    chk(P + "[D11]   its upper end", float(ab.loc["facer_frozen", "hi"]), 0.030, 3)
    chk(P + "[D11]   lead of the tuned model", float(ab.loc["facer_tuned", "diff"]), 0.044, 3)
    chk(P + "[D11]   flank features' share of the frozen baseline's rho", float(ab.loc["facer_frozen", "rho"] - ab.loc["facer_base_only", "rho"]), 0.110, 3)
    kg = pd.read_csv(OUT / "transfer_vs_crisprhal_kingdom.csv")
    chk(P + "[D11] E. coli to eukaryotes, FACER 20-mer features: median rho", float(kg.facer_base.median()), -0.041, 3)
    chk(P + "[D11]   datasets with a positive rho", float((kg.facer_base > 0).sum()), 2, 0)
    chk(P + "[D11]   largest rho", float(kg.facer_base.max()), 0.108, 3)
    chk(P + "[D11] E. coli to eukaryotes, crisprHAL 2 architecture on 23 nt: median rho", float(kg.crisprhal_core23.median()), -0.022, 3)
    chk(P + "[D11]   datasets with a positive rho", float((kg.crisprhal_core23 > 0).sum()), 4, 0)
    chk(P + "[D11]   largest rho", float(kg.crisprhal_core23.max()), 0.138, 3)
    t = pd.read_csv(OUT / "eukaryote_transfer.csv")
    t = t[t.model.str.startswith("pipeline")]
    own = t[t.within].set_index("scored_on").rho
    x = t[~t.within].copy()
    x["ret"] = x.rho / x.scored_on.map(own)
    sel = lambda a, b: x[(x.species_trained == a) & (x.species_scored == b) & (~x.same_library)]
    ee = x[(x.species_trained != "E. coli") & (~x.same_library)]
    chk(P + "[D12] eukaryote-to-eukaryote ordered pairs from different libraries", float(len(ee)), 106, 0)
    chk(P + "[D12]   of them with a positive rho", float((ee.rho > 0).sum()), 106, 0)
    chk(P + "[D12] human to human: median rho", float(sel("human", "human").rho.median()), 0.26, 2)
    chk(P + "[D12]   share of the target's own rho kept, %", 100 * float(sel("human", "human").ret.median()), 70, 0)
    chk(P + "[D12] human to mouse: median rho", float(sel("human", "mouse").rho.median()), 0.34, 2)
    chk(P + "[D12]   share kept, %", 100 * float(sel("human", "mouse").ret.median()), 73, 0)
    chk(P + "[D12] mouse to human: share kept, %", 100 * float(sel("mouse", "human").ret.median()), 70, 0)

    te = pd.read_csv(OUT / "transfer_to_ecoli.csv")
    tx = te[~te.within]
    chk(P + "[D12] eukaryotic models scored on E. coli: datasets", float(len(tx)), 11, 0)
    chk(P + "[D12]   with a negative rho", float((tx.rho < 0).sum()), 11, 0)
    chk(P + "[D12]   median rho", float(tx.rho.median()), -0.058, 3)
    chk(P + "[D12]   lowest", float(tx.rho.min()), -0.120, 3)
    chk(P + "[D12]   highest", float(tx.rho.max()), -0.012, 3)
    chk(P + "[D12] E. coli five-fold CV (random folds), 20-mer alone", float(te[te.within].rho.iloc[0]), 0.544, 3)

    td = pd.read_csv(OUT / "transfer_diagonal.csv")
    chk(P + "[D12] diagonal: eukaryotic tables", float(len(td)), 11, 0)
    chk(P + "[D12]   smallest table, guides", float(td.n.min()), 881, 0)
    chk(P + "[D12]   largest table, guides", float(td.n.max()), 4293, 0)
    chk(P + "[D12]   lowest median published-predictor rho", float(td.published_median.min()), 0.10, 2)
    chk(P + "[D12]   highest median published-predictor rho", float(td.published_median.max()), 0.42, 2)
    chk(P + "[D12]   lowest best published-predictor rho", float(td.published_best.min()), 0.17, 2)
    chk(P + "[D12]   highest best published-predictor rho", float(td.published_best.max()), 0.70, 2)
    chk(P + "[D12]   lowest 20-mer cross-validated rho on the table itself", float(td.own_cv_rho.min()), 0.18, 2)
    chk(P + "[D12]   highest", float(td.own_cv_rho.max()), 0.55, 2)
    chk(P + "[D12]   tables where the 20-mer pipeline beats the median published predictor", float((td.own_cv_rho > td.published_median).sum()), 11, 0)
    chk(P + "[D12]   ... and the best published predictor", float((td.own_cv_rho > td.published_best).sum()), 3, 0)
    chk(P + "[D12]   published predictors read per table", float(td.published_tools.min()), 6, 0)

    # ---------------------------------------------------------------------------------------------------- FACER against crisprHAL 2 on more metrics
    mp = pd.read_csv(OUT / "metrics_panel.csv")
    g = lambda sp, mo, me, col="value": float(mp[(mp.split == sp) & (mp.model == mo) & (mp.metric == me)][col].iloc[0])
    for (sp, me), claimed in {("SpCas9", "auroc_efficient"): 0.011, ("eSpCas9", "auroc_efficient"): 0.016, ("SpCas9", "auroc_dud"): 0.008, ("eSpCas9", "auroc_dud"): 0.011,
                              ("SpCas9", "precision_top10"): 0.019, ("eSpCas9", "precision_top10"): 0.003, ("SpCas9", "ndcg_top10"): 0.012, ("eSpCas9", "ndcg_top10"): 0.004}.items():
        chk(P + f"[D13] tuned FACER minus crisprHAL 2, {me}, {sp}", g(sp, "FACER tuned", me, "diff_vs_crisprhal"), claimed, 3)
    chk(P + "[D13] AUROC for duds, SpCas9, interval lower end (0.000: the interval touches zero)", g("SpCas9", "FACER tuned", "auroc_dud", "diff_lo"), 0.000, 3)
    chk(P + "[D13] top-decile precision SpCas9, interval", g("SpCas9", "FACER tuned", "precision_top10", "diff_lo"), -0.012, 3)
    chk(P + "[D13]   upper end", g("SpCas9", "FACER tuned", "precision_top10", "diff_hi"), 0.052, 3)
    chk(P + "[D13] calibration slope, tuned FACER SpCas9", g("SpCas9", "FACER tuned", "calibration_slope"), 1.01, 2)
    chk(P + "[D13]   crisprHAL 2", g("SpCas9", "crisprHAL 2", "calibration_slope"), 1.08, 2)
    chk(P + "[D13] calibration slope, tuned FACER eSpCas9", g("eSpCas9", "FACER tuned", "calibration_slope"), 1.05, 2)
    chk(P + "[D13]   crisprHAL 2", g("eSpCas9", "crisprHAL 2", "calibration_slope"), 1.05, 2)
    chk(P + "[D13] pick percentile of the 100 best, SpCas9: tuned minus crisprHAL 2", g("SpCas9", "FACER tuned", "pick100_pctile", "diff_vs_crisprhal"), 1.0, 1)
    chk(P + "[D13]   eSpCas9", g("eSpCas9", "FACER tuned", "pick100_pctile", "diff_vs_crisprhal"), -0.8, 1)
    for sp_, lo_, hi_ in (("SpCas9", -3.1, 5.2), ("eSpCas9", -3.2, 1.4)):
        chk(P + f"[D13]   pick percentile interval, {sp_}, lower end", g(sp_, "FACER tuned", "pick100_pctile", "diff_lo"), lo_, 1)
        chk(P + f"[D13]   upper end", g(sp_, "FACER tuned", "pick100_pctile", "diff_hi"), hi_, 1)
    chk(P + "[D13] tuned FACER rho on the SpCas9 split (this panel and vs_crisprhal_wt.csv agree)", g("SpCas9", "FACER tuned", "spearman"),
        float(pd.read_csv(OUT / "vs_crisprhal_wt.csv").query("arm.str.startswith('tuned')").rho.iloc[0]), 3)

    for me, a_, b_ in (("spearman", 0.717, 0.695), ("pearson", 0.738, 0.720), ("kendall", 0.529, 0.507), ("r2", 0.544, 0.515)):
        chk(P + f"[D13] SpCas9 split, {me}: tuned FACER", g("SpCas9", "FACER tuned", me), a_, 3)
        chk(P + f"[D13]   crisprHAL 2", g("SpCas9", "crisprHAL 2", me), b_, 3)
    chk(P + "[D13] AUROC for efficient guides, SpCas9 split: tuned FACER, crisprHAL 2 (0.825, 0.814)", g("SpCas9", "FACER tuned", "auroc_efficient") - g("SpCas9", "crisprHAL 2", "auroc_efficient"), 0.011, 3)

    # ---------------------------------------------------------------------------------------------------- the position-20 rule and the eukaryotic datasets
    c = pd.read_csv(OUT / "eukaryote_contrast_g_minus_t.csv")
    big = pd.read_csv(OUT / "eukaryote_orientation.csv")
    big = big[big.n >= 300].dataset
    cb = c[c.group.isin(big)]
    chk(P + "[D14] G at position 20 against the mean of A and C: smallest of the 11 eukaryotic datasets", float(cb.g_minus_ac_pos20.min()), 0.082, 3)
    chk(P + "[D14]   largest", float(cb.g_minus_ac_pos20.max()), 0.568, 3)
    chk(P + "[D14]   datasets with a positive value", float((cb.g_minus_ac_pos20 > 0).sum()), 11, 0)
    chk(P + "[D14]   E. coli", float(c[c.group == "E. coli"].g_minus_ac_pos20.iloc[0]), -0.333, 3)
    chk(P + "[D14]   E. coli, as printed in the appendix (two decimals)", float(c[c.group == "E. coli"].g_minus_ac_pos20.iloc[0]), -0.33, 2)

    # ---------------------------------------------------------------------------------------------------- the cost (cost_repeats.py, compare/boostmec.py, model_size.py, colab/cost_gpu.py)
    # One quiet laptop session and one Colab T4 session; every claimed value below is typed as the Doc prints it (three significant figures), and its number of decimals is read from it.
    def dec(txt):
        return len(txt.replace(",", "").split(".")[1]) if "." in txt else 0

    def claim(label, got, txt):
        chk(label, float(got), float(txt.replace(",", "").replace("−", "-").rstrip("%")), dec(txt))

    inf = pd.read_csv(OUT / "cost_repeats_inference.csv")
    gi = inf.groupby(["model", "batch"]).ms_per_guide
    cnt, med, sd, mean = gi.count(), gi.median(), gi.std(ddof=1), gi.mean()
    CPU = {("FACER default", 1): (300, "0.611"), ("FACER default", 100): (60, "0.0704"), ("FACER default", 10000): (15, "0.0794"),
           ("FACER tuned", 1): (300, "0.724"), ("FACER tuned", 100): (60, "0.0918"), ("FACER tuned", 10000): (15, "0.0961"),
           ("BoostMEC", 1): (300, "2.97"), ("BoostMEC", 100): (60, "3.14"), ("BoostMEC", 10000): (15, "3.21"),
           ("crisprHAL 2", 1): (300, "14.0"), ("crisprHAL 2", 100): (60, "1.34"), ("crisprHAL 2", 10000): (15, "1.22"),
           ("LightGBM (lgb045x)", 1): (300, "0.634"), ("LightGBM (lgb045x)", 100): (60, "0.1211"), ("LightGBM (lgb045x)", 10000): (15, "0.1297"),
           ("CatBoost (cat167x)", 1): (300, "0.815"), ("CatBoost (cat167x)", 100): (60, "0.0751"), ("CatBoost (cat167x)", 10000): (15, "0.0818")}
    for (m, b), (n_, txt) in CPU.items():
        claim(f"[D15] repeats, {m}, batch {b:,}", cnt[(m, b)], str(n_))
        claim(f"[D15] median ms per guide, {m}, batch {b:,} (quiet CPU, one thread)", med[(m, b)], txt)
    # The spread and the load belong to a session, not to the file. The five tree models are timed together in one
    # command, so the comparisons the table actually makes between them are not read across sessions: on 23 December the
    # cost column was found to move more between sessions than within one (LightGBM's interval shifted on a model proved
    # identical, section 168), which is why they were re-timed in a single chain rather than left in three. crisprHAL 2
    # keeps `hal`'s own session, and BoostMEC's release and its refit each keep theirs; a session's spread is its own.
    _bm = inf[inf.model == "BoostMEC"]
    _main = inf[inf.session == "2026-12-23 17:53"]                   # FACER default and tuned, both libraries, the pre-filter
    _hal, _rt = inf[inf.model == "crisprHAL 2"], inf[inf.model == "BoostMEC (retrained)"]
    _cvof = lambda d: (lambda g: 100 * g.std(ddof=1) / g.mean())(d.groupby(["model", "batch"]).ms_per_guide)
    claim("[D15] largest coefficient of variation over BoostMEC's three cells, %", _cvof(_bm).max(), "7.2")
    claim("[D15] load average while scoring them, lowest", min(_bm.load1_start.min(), _bm.load1_end.min()), "2.28")
    claim("[D15]   highest", max(_bm.load1_start.max(), _bm.load1_end.max()), "2.53")
    # The stall is not a one-off of 19 December: re-timing the five arms together reproduced it in the same place, one
    # repeat of CatBoost at a batch of one taking 13.38 ms against a 99th percentile of 0.9040. It is the reason this
    # column reports medians -- the outlier moves the median of those 300 repeats by 0.01% and their mean by 5.1%.
    _cvm = _cvof(_main)
    _cb1 = _main[(_main.model == "CatBoost (cat167x)") & (_main.batch == 1)].ms_per_guide
    claim("[D15] largest coefficient of variation over the fifteen configurations timed together, %", _cvm.max(), "84")
    claim("[D15]   it is one stalled repeat of 300, CatBoost at a batch of one, ms", _cb1.max(), "13.38")
    claim("[D15]   against a 99th percentile of", float(np.percentile(_cb1, 99)), "0.904")
    claim("[D15]   so the median moved by this much, %", 100 * abs(_cb1.median() / _cb1[_cb1 < _cb1.max()].median() - 1), "0.01")
    claim("[D15]   while the mean moved by, %", 100 * abs(_cb1.mean() / _cb1[_cb1 < _cb1.max()].mean() - 1), "5.1")
    claim("[D15]   largest coefficient of variation of the other fourteen, %",
          _cvm.drop(("CatBoost (cat167x)", 1)).max(), "5.0")
    claim("[D15] load average while scoring those fifteen, lowest", min(_main.load1_start.min(), _main.load1_end.min()), "1.50")
    claim("[D15]   highest", max(_main.load1_start.max(), _main.load1_end.max()), "2.42")
    claim("[D15] largest coefficient of variation, crisprHAL 2's own session, %", _cvof(_hal).max(), "5.0")
    claim("[D15] largest coefficient of variation, BoostMEC's refit, %", _cvof(_rt).max(), "2.0")
    claim("[D15]   load average while scoring it, lowest", min(_rt.load1_start.min(), _rt.load1_end.min()), "2.08")
    assert _bm.session.nunique() == 1, "BoostMEC is timed in one session of its own"
    assert _main.model.nunique() == 5, "the five tree models are timed in one command, not across sessions"
    # Five sessions, not three: BoostMEC was re-timed on its own protocol on 23 December (section 166), its refit measured
    # the same afternoon, and the three configurations that gained a minted artefact were re-timed off those files
    # (section 168). One command per group of models, and every one of them in December, is what this still asserts.
    assert inf.session.nunique() == 4 and inf.session.str.startswith("2026-12").all(), "every model of the table is timed in December, one command each"

    def ratio(num, den, b, seed=0, B=4000):
        rng = np.random.default_rng(seed)
        a_ = inf[(inf.model == num) & (inf.batch == b)].ms_per_guide.to_numpy()
        c_ = inf[(inf.model == den) & (inf.batch == b)].ms_per_guide.to_numpy()
        r = [np.median(rng.choice(a_, len(a_))) / np.median(rng.choice(c_, len(c_))) for _ in range(B)]
        return np.median(a_) / np.median(c_), np.percentile(r, 2.5), np.percentile(r, 97.5)
    for num, den, b, (r_, lo_, hi_) in (("crisprHAL 2", "FACER default", 1, ("22.9", "22.9", "23.1")), ("crisprHAL 2", "FACER default", 100, ("19.1", "19.0", "19.2")),
                                         ("crisprHAL 2", "FACER default", 10000, ("15.3", "15.3", "15.5")), ("BoostMEC", "FACER default", 100, ("44.6", "44.2", "44.9"))):
        e = ratio(num, den, b)
        claim(f"[D15] {num} / {den}, batch {b:,}: ratio of medians", e[0], r_)
        claim("[D15]   lower end of the bootstrap interval", e[1], lo_)
        claim("[D15]   upper end", e[2], hi_)
    # the array featurisers against the original ones, alternating in one session (cost_repeats.py featurisers)
    ft = pd.read_csv(OUT / "cost_repeats_featurisers.csv")
    assert ft.session.nunique() == 1, "the two featuriser paths were timed alternately in one session"
    for b, (o_, a_, r_, lo_, hi_) in {1: ("6.05", "0.617", "9.8", "9.8", "9.9"), 100: ("1.41", "0.0718", "19.6", "19.5", "19.7"),
                                      10000: ("1.40", "0.0811", "17.3", "16.9", "17.8")}.items():
        o = ft[(ft.batch == b) & ft.model.str.contains("original")].ms_per_guide.to_numpy()
        a = ft[(ft.batch == b) & ft.model.str.contains("array")].ms_per_guide.to_numpy()
        rng = np.random.default_rng(0)
        r = [np.median(rng.choice(o, len(o))) / np.median(rng.choice(a, len(a))) for _ in range(4000)]
        claim(f"[D15b] FACER default through the original featurisers, median ms per guide, batch {b:,}", np.median(o), o_)
        claim(f"[D15b] FACER default through the array featurisers, median ms per guide, batch {b:,}", np.median(a), a_)
        claim(f"[D15b] original / array, batch {b:,}: ratio of medians", np.median(o) / np.median(a), r_)
        claim("[D15b]   lower end of the bootstrap interval", np.percentile(r, 2.5), lo_)
        claim("[D15b]   upper end", np.percentile(r, 97.5), hi_)
    claim("[D15b] load average while the two paths were timed, lowest", min(ft.load1_start.min(), ft.load1_end.min()), "2.3")
    claim("[D15b]   highest", max(ft.load1_start.max(), ft.load1_end.max()), "2.6")
    # top-5% precision, tuned FACER minus crisprHAL 2 as released (topk_panel.csv): the two splits of Appendix A2's table
    tk = pd.read_csv(OUT / "topk_panel.csv").set_index(["split", "arm"])
    for sp, (d_, lo_, hi_) in {"wt": ("+0.048", "+0.003", "+0.074"), "espcas9": ("+0.019", "−0.017", "+0.049")}.items():
        r = tk.loc[(sp, "tuned XGBoost")]
        claim(f"[D16b] top-5% precision, tuned minus crisprHAL 2, {sp}", r.d_top5pct_precision, d_)
        claim("[D16b]   lower end", r.lo_top5pct_precision, lo_)
        claim("[D16b]   upper end", r.hi_top5pct_precision, hi_)
    for sp, (a_, h_) in {"wt": ("0.164", "0.116"), "espcas9": ("0.362", "0.343")}.items():
        claim(f"[D16b] top-5% precision of tuned FACER, {sp}", tk.loc[(sp, "tuned XGBoost")].top5pct_precision, a_)
        claim(f"[D16b] top-5% precision of crisprHAL 2, {sp}", tk.loc[(sp, "crisprHAL 2")].top5pct_precision, h_)
    # sensitivity-n over every subset size (interp_extra.py; the four rows quoted individually are audited in report_checks_R3.py)
    sn = pd.read_csv(OUT / "interp_sensitivity_n.csv")
    for a_, (lo_, hi_) in {"SHAP": ("+0.922", "+0.977"), "ridge surrogate": ("+0.127", "+0.316"), "SHAP, columns permuted": ("−0.023", "+0.047")}.items():
        v = sn[sn.attribution == a_].pearson
        claim(f"[D17] sensitivity-n, {a_}, lowest over all ten subset sizes", v.min(), lo_)
        claim(f"[D17]   highest", v.max(), hi_)
    # Appendix A7: the processed dataset (docnum_ds.py of the Doc build prints the same values)
    from scipy.stats import spearmanr as _spr

    from .. import config as _cfg
    _I = _cfg.INTERIM
    _meta = json.loads((_I / "expanded_meta.json").read_text())
    claim("[D19] base columns of the curated cohort", len(_meta["feature_names"]), "6,169")
    _tot = 0
    for _lab, _nm, _txt in (("A", "a_flank", "348"), ("B", "b_energy", "10"), ("C", "c_folding", "9"), ("D", "d_mechanics", "30"), ("K", "d_supercoiling", "26"),
                            ("E", "e_nucleoid", "20"), ("F", "f_methylation", "17"), ("G", "g_transcription", "19"), ("H", "h_offtarget", "13"),
                            ("I", "i_shape", "152"), ("J", "j_periodicity", "24")):
        _n = len(pd.read_csv(_I / "features" / f"{_nm}_curated.csv", nrows=1).columns) - 1
        claim(f"[D19] columns of block {_lab}", _n, _txt)
        _tot += _n if _lab != "A" else 0
    claim("[D19] columns of the ten blocks other than A", _tot, "320")
    # Which nearest-neighbour table family D actually uses. The module header and both reference lists said SantaLucia & Hicks (2004)
    # until 13 December 2026; the numbers are Biopython's DNA_NN3, which that library attributes to Allawi & SantaLucia (1997) and
    # which SantaLucia (1998) unified. The two sets differ at one dinucleotide only, which is how the wrong citation went unnoticed,
    # so the citation is pinned to the numbers here: swap the table and this fails rather than the reference going quietly wrong.
    from Bio.SeqUtils import MeltingTemp as _mt
    from ..features import d_mechanics as _dm
    _nn = {"AA/TT": "AA", "AT/TA": "AT", "TA/AT": "TA", "CA/GT": "CA", "GT/CA": "GT",
           "CT/GA": "CT", "GA/CT": "GA", "CG/GC": "CG", "GC/CG": "GC", "GG/CC": "GG"}
    _ours = {k: (_dm.NN_DH[v], _dm.NN_DS[v]) for k, v in _nn.items()}
    claim("[D19] nearest-neighbour dinucleotides equal to Biopython DNA_NN3 (Allawi & SantaLucia 1997)",
          sum(_mt.DNA_NN3[k] == _ours[k] for k in _nn), "10")
    claim("[D19]   of the ten, how many also equal DNA_NN4 (SantaLucia & Hicks 2004)",
          sum(_mt.DNA_NN4[k] == _ours[k] for k in _nn), "9")
    claim("[D19]   the one that differs, AA/TT: dH here", _ours["AA/TT"][0], "\u22127.9")
    claim("[D19]     dS here", _ours["AA/TT"][1], "\u221222.2")
    claim("[D19]     dH in DNA_NN4", _mt.DNA_NN4["AA/TT"][0], "\u22127.6")
    claim("[D19]     dS in DNA_NN4", _mt.DNA_NN4["AA/TT"][1], "\u221221.3")
    for _t, _dh, _ds in (("GC", "init_G/C", "init_G/C"), ("AT", "init_A/T", "init_A/T")):
        assert (_dm.INIT_DH[_t], _dm.INIT_DS[_t]) == _mt.DNA_NN3[_dh], f"initiation {_t} is not DNA_NN3's"
        assert (_dm.INIT_DH[_t], _dm.INIT_DS[_t]) != _mt.DNA_NN4[_dh], f"initiation {_t} matches DNA_NN4"
    _hdr = [c for c in pd.read_csv(_I / "features" / "a_flank_curated.csv", nrows=1).columns if c != "sgRNAID"]
    for _pre, _txt in (("seq", "104"), ("qct", "156"), ("win", "64"), ("comp", "24")):
        claim(f"[D19] family A columns, eng.flank.{_pre}", sum(c.startswith(f"eng.flank.{_pre}.") for c in _hdr), _txt)
    claim("[D19] model columns, base + family A", len(_meta["feature_names"]) + len(_hdr), "6,517")
    _cols = ["eng.flank.win.up250.trimer.Hbondenergy.mean", "eng.flank.comp.up250.gc", "eng.flank.win.dn250.trimer.Hbondenergy.mean", "eng.flank.comp.dn250.gc",
             "eng.flank.win.up1000.trimer.Hbondenergy.mean", "eng.flank.comp.up1000.gc"]
    _a = pd.read_csv(_I / "features" / "a_flank_curated.csv", usecols=_cols)
    claim("[D19] Spearman, trimer hydrogen-bond mean against GC fraction, 250 nt upstream", _spr(_a[_cols[0]], _a[_cols[1]]).statistic, "0.999")
    claim("[D19]   250 nt downstream", _spr(_a[_cols[2]], _a[_cols[3]]).statistic, "0.999")
    claim("[D19]   1,000 nt upstream", _spr(_a[_cols[4]], _a[_cols[5]]).statistic, "0.9998")
    _ab = pd.read_csv(_I / "features" / "a_flank_curated.csv").drop(columns="sgRNAID")
    claim("[D19] family A: missing values in the whole block", float(_ab.isna().sum().sum()), "0")
    _ix = pd.read_csv(_I / "curated_guide_index.csv", low_memory=False, usecols=["located", "upstream", "downstream"])
    claim("[D19] guides whose upstream or downstream flank is shorter than 1,000 nt", float((_ix.upstream.astype(str).str.len().lt(1000) | _ix.downstream.astype(str).str.len().lt(1000)).sum()), "0")
    _eq = pd.read_csv(OUT / "featuriser_equivalence.csv").set_index("item").value
    _mb, _ma = _eq["base ms per guide (whole cohort, one call)"], _eq["family A ms per guide (whole cohort, one call)"]
    claim("[D19] base ms per guide, whole cohort in one call", _mb, "0.019")
    claim("[D19] family A ms per guide, whole cohort in one call", _ma, "0.068")
    claim("[D19] seconds for the whole cohort, base plus family A", (_mb + _ma) * 33567 / 1000, "2.9")
    claim("[D19] flank_locus ms per guide over 100 kb", pd.read_csv(OUT / "flank_locus_bench.csv").set_index("width_nt").loc[100000, "flank_locus_ms_per_guide"], "0.004")
    import os as _os
    for _f, _div, _txt in (("curated_guide_index.csv", 1e6, "70"), ("expanded_X.npy", 1e6, "828"), ("features/a_flank_curated.csv", 1e6, "85"), ("qct_lookup_tables.json", 1e3, "27")):
        claim(f"[D19] size of {_f}", _os.path.getsize(_I / _f) / _div, _txt)
    # the design tool (sgrna/design): the check against the stored matrices and the pick-by-score benchmark
    _dc = pd.read_csv(OUT / "design_check.csv").set_index("item").value
    for _k, _txt in (("guides checked", "600"), ("guides on the minus strand", "294"), ("protospacer read from the genome equals the index", "600"), ("PAM equals the index", "600"),
                     ("upstream flank equals the index", "600"), ("downstream flank equals the index", "600"), ("columns compared", "6,517"),
                     ("missing-value pattern equal", "1"), ("maximum absolute difference in a column", "0"), ("maximum absolute difference in the prediction", "0"),
                     ("guides listed at distance 0 by their own cut site", "600"),
                     ("Spearman rho of the prediction against the measured score (these guides were in training)", "0.892")):
        claim(f"[D20] design check: {_k}", _dc[_k], _txt)
    # the restricted featuriser: each shipped model builds only its own columns, and must get the same numbers
    for _w, _n, _dead in (("facer", "450", "0"),):           # the unsearched model's row left this file on 21 December, with the artefact (section 149)
        claim(f"[D20] restricted featuriser, {_w}: columns kept of 6,517", _dc[f"{_w}: columns kept of 6,517"], _n)
        claim(f"[D20]   {_w}: of those, columns no tree splits on", _dc[f"{_w}: of those, columns no tree splits on"], _dead)
        for _k in ("largest difference, restricted build from a context table", "largest difference, restricted build from genome coordinates",
                   "largest difference between the three routes to a score",
                   "largest change in a score from random values in the unsplit columns"):
            claim(f"[D20]   {_w}: {_k}", _dc[f"{_w}: {_k}"], "0")
    _ed = pd.read_csv(OUT / "e2e_facer_design.csv").set_index(["model", "width_nt"])
    claim("[D20] restricted featuriser: routes agree at every width", float(_ed.identical.all()), "1")
    # the restricted cost is the stable quantity; the full path's 1 Mb cost swings with how much of the machine the full
    # 6,517-column block is asking for at once, so the ratio is audited as a floor rather than pinned to a value.
    for _w, _t, _floors in (("facer", ("0.0351", "0.0221", "0.0247"), (1.2, 1.7, 1.8)),):
        for _width, _txt, _fl in zip((1_000, 100_000, 1_000_000), _t, _floors):
            claim(f"[D20] {_w}: design-path ms per guide at {_width:,} nt, own columns only", _ed.loc[(_w, _width), "restricted_ms_per_guide"], _txt)
            claim(f"[D20]   speed-up over the full block at {_width:,} nt is above {_fl}", float(_ed.loc[(_w, _width), "speedup"] > _fl), "1")
    claim("[D20] the published model's 100 kb speed-up stays under two: 4,000 trees of depth 5 split on every column the selector kept",
          float(_ed.loc[("facer", 100_000), "speedup"] < 2.0), "1")
    for _w, _txt in (("facer", "0.0411"),):                                     # the full-block cost the documents quote next to the restricted one
        claim(f"[D20] {_w}: the full 6,517-column block at 100,000 nt, ms per guide", _ed.loc[(_w, 100_000), "full_ms_per_guide"], _txt)
    _hal10k = float(pd.read_csv(OUT / "e2e_crisprhal.csv").set_index("batch").loc[10_000, "ms_per_guide"])
    # the documents round this to two significant figures (about 55x), because the restricted cost moves by a percent or two
    # between runs; the pin below ties the figure to the stored file and the band is what the prose actually claims. The
    # untuned model's own ratio was pinned here at 252x until 20 December, when the documents stopped quoting it (section 147).
    for _w, _txt, _lo, _hi in (("facer", "55", 50.0, 60.0),):
        _ratio = _hal10k / float(_ed.loc[(_w, 100_000), "restricted_ms_per_guide"])
        claim(f"[D20] {_w} over crisprHAL 2 at 100 kb, own columns only", _ratio, _txt)
        claim(f"[D20]   and that ratio is between {_lo:.0f} and {_hi:.0f}", float(_lo < _ratio < _hi), "1")
    _pt = pd.read_csv(OUT / "e2e_facer_design_parts.csv").set_index(["model", "part"]).share_of_total
    for _w, _mod, _base in (("facer", "0.4434", "0.3741"),):
        claim(f"[D20] {_w}: share of the full design path spent predicting", _pt[(_w, "model prediction")], _mod)
        claim(f"[D20] {_w}: share spent on the base featuriser", _pt[(_w, "base featuriser, 6,169 columns")], _base)
    # these shares move two to three points between runs, so the documents state them as bands and the bands are audited too
    claim("[D20] facer: the prediction is over two fifths of the design path", float(_pt[("facer", "model prediction")] > 0.40), "1")
    claim("[D20] facer: the base featuriser is over a third of it", float(0.30 < _pt[("facer", "base featuriser, 6,169 columns")] < 0.45), "1")
    claim("[D20] 1 Mb of genome, NGG sites the design path scores", float(_ed.loc[("facer", 1_000_000), "n_guides"]), "113,201")
    _db = pd.read_csv(OUT / "design_benchmark.csv").set_index(["window_bp", "model"])
    for _w, _t in ((250, ("3,044", "5.07", "0.771", "0.760", "0.782", "0.487", "0.209", "0.764")), (500, ("4,150", "6.35", "0.778", "0.768", "0.788", "0.436", "0.176", "0.771")),
                   (1000, ("3,396", "9.33", "0.784", "0.773", "0.795", "0.355", "0.130", "0.780"))):
        _r = _db.loc[(_w, "tuned")]
        claim(f"[D20] benchmark {_w} bp: windows with at least four curated guides", _r.windows, _t[0])
        claim(f"[D20]   guides per window", _r.guides_per_window, _t[1])
        claim(f"[D20]   percentile of the tuned model's pick", _r.pick_percentile, _t[2])
        claim(f"[D20]     lower end", _r.pick_percentile_lo, _t[3])
        claim(f"[D20]     upper end", _r.pick_percentile_hi, _t[4])
        claim(f"[D20]   share of windows where the pick is the best guide", _r.pick_is_best, _t[5])
        claim(f"[D20]   the same by chance", _r.chance_is_best, _t[6])
        claim(f"[D20]   percentile of the frozen baseline's pick", _db.loc[(_w, "frozen")].pick_percentile, _t[7])
    # the family A table for any genome (sgrna/design/family_a_table.py): rebuilt from coordinates, whole genomes, a second genome, linear mode
    _ft = pd.read_csv(OUT / "family_a_table_check.csv").set_index("item").value
    for _k, _txt in (("A: curated guides given as coordinates", "33,567"), ("A: protospacer equals the stored one", "33,567"), ("A: PAM equals the stored one", "33,567"),
                     ("A: genome copy count equals the stored one", "33,567"), ("A: columns compared", "348"), ("A: missing-value pattern equal", "1"),
                     ("A: cells that differ after the float32 cast", "3"),
                     ("B: E. coli NGG sites", "541,810"), ("B: on the plus strand", "270,137"), ("B: on the minus strand", "271,673"), ("B: nucleotides per site", "8.6"),
                     ("B: sites whose 20-mer has more than one NGG site", "17,221"), ("B: curated guides found among the sites", "33,567"), ("B: columns in the table", "355"),
                     ("B: seconds for the whole genome, written as .csv.gz", "59"), ("B: milliseconds per guide, featurising and writing", "0.11"),
                     ("B: size of the .csv.gz, MB", "246"), ("B: size as plain CSV, GB", "1.25"),
                     ("C: C. rodentium length, bp", "5,346,659"), ("C: NGG sites", "707,896"), ("C: seconds for the whole genome, written as .csv.gz", "78"),
                     ("C: sites sampled (first 40, last 40 and 320 random, repeats removed)", "400"), ("C: protospacer equals the one read from the sequence", "400"),
                     ("C: PAM equals the one read from the sequence", "400"), ("C: genome copy count equals the design tool's", "400"), ("C: columns compared", "348"),
                     ("C: missing-value pattern equal", "1"), ("C: cells that differ after the float32 cast", "0"), ("C: maximum relative difference in a column", "0"),
                     ("D: E. coli sites when circular", "541,810"), ("D: sites when linear (those wrapping the origin are dropped)", "541,809"),
                     ("D: linear sites within the margin of an end", "223"), ("D: guides near the ends compared with circular", "14,286"),
                     ("D: flanks with 50 to 249 nt of DNA", "33"), ("D: of these, the 1,000 nt window equals the 250 nt window (GC)", "33"),
                     ("E: human chr21: length, bp", "46,709,983"), ("E: human chr21: bases that are N (assembly gaps)", "6,621,364"), ("E: human chr21: NGG sites (linear)", "4,106,000"),
                     ("E: human chr21: sites sampled (first 40, last 40, up to 120 within a kb of a gap and 200 random, repeats removed)", "399"),
                     ("E: human chr21: of these, with an N within reach of a flank", "200"), ("E: human chr21: protospacer equals the one read from the sequence", "399"),
                     ("E: human chr21: PAM equals the one read from the sequence", "399"), ("E: human chr21: genome copy count equals the design tool's", "399"),
                     ("E: human chr21: columns compared", "348"), ("E: human chr21: missing-value pattern equal", "1"),
                     ("E: human chr21: cells that differ after the float32 cast", "0"), ("E: human chr21: maximum absolute difference in a column", "0"),
                     ("G: cat chromosome E3: length, bp", "41,437,797"), ("G: cat chromosome E3: bases that are N (assembly gaps)", "100"), ("G: cat chromosome E3: NGG sites (linear)", "5,969,487"),
                     ("G: cat chromosome E3: sites sampled (first 40, last 40, up to 120 within a kb of a gap and 200 random, repeats removed)", "400"),
                     ("G: cat chromosome E3: of these, with an N within reach of a flank", "120"), ("G: cat chromosome E3: protospacer equals the one read from the sequence", "400"),
                     ("G: cat chromosome E3: PAM equals the one read from the sequence", "400"), ("G: cat chromosome E3: genome copy count equals the design tool's", "400"),
                     ("G: cat chromosome E3: columns compared", "348"), ("G: cat chromosome E3: missing-value pattern equal", "1"),
                     ("G: cat chromosome E3: cells that differ after the float32 cast", "0"), ("G: cat chromosome E3: maximum absolute difference in a column", "0"),
                     ("F: planted tracts and gaps", "410"), ("F: bases that are not A, C, G or T", "6,040"), ("F: lower-case bases in the FASTA", "1,546,675"),
                     ("F: sites within 200 nt of a planted tract", "15,576"), ("F: sites sampled", "400"), ("F: protospacer equals the one read from the sequence", "400"),
                     ("F: PAM equals the one read from the sequence", "400"), ("F: genome copy count equals the design tool's", "400"), ("F: columns compared", "348"),
                     ("F: missing-value pattern equal", "1"), ("F: cells that differ after the float32 cast", "21")):
        claim(f"[D21] family A table: {_k}", _ft[_k], _txt)
    claim("[D21] family A table: A: maximum absolute difference in a column, in units of 1e-7 (one float32 step)", _ft["A: maximum absolute difference in a column"] * 1e7, "1.2")
    claim("[D21] family A table: share of E. coli sites whose 20-mer has more than one NGG site, %", 100 * _ft["B: sites whose 20-mer has more than one NGG site"] / _ft["B: E. coli NGG sites"], "3.2")
    claim("[D21] family A table: D: maximum absolute difference for guides with a full margin, in units of 1e-11", _ft["D: maximum absolute difference for guides with a full margin"] * 1e11, "2.6")
    claim("[D21] family A table: F: maximum absolute difference in a column, in units of 1e-9 (rounding noise of the reference on constant windows)", _ft["F: maximum absolute difference in a column"] * 1e9, "0.9")
    claim("[D21] family A table: cells compared in A (33,567 guides x 348 columns)", _ft["A: curated guides given as coordinates"] * _ft["A: columns compared"], "11,681,316")
    # family A in every organism it was built for (sgrna/compare/family_a_by_organism.py, from the stored results)
    _fo = pd.read_csv(OUT / "family_a_by_organism.csv")
    for _i, (_g, _n, _b, _a, _d, _lo, _hi, _p, _m) in enumerate((
            ("33,567", "15", "0.546", "0.707", "0.161", "0.156", "0.167", "15", "0.142"),
            ("59,489", "15", "0.685", "0.789", "0.104", "0.100", "0.108", "15", "0.093"),
            ("25,210", "15", "0.705", "0.763", "0.059", "0.046", "0.071", "15", "0.025"),
            ("16,490", "15", "0.306", "0.329", "0.023", "0.019", "0.027", "15", "0.011"),
            ("16,490", "15", "0.299", "0.317", "0.018", "0.011", "0.025", "14", "-0.005"),
            ("25,210", "3", "0.626", "0.698", "0.072", "0.066", "0.078", "3", "0.069"),
            ("33,567", "3", "0.479", "0.628", "0.149", "0.145", "0.153", "3", "0.147"))):
        _r = _fo.iloc[_i]
        _lab = f"[D22] family A by organism, row {_i + 1} ({_r.screen}, {_r.protocol})"
        claim(f"{_lab}: guides", _r.guides, _g)
        claim(f"{_lab}: folds or seeds", _r.n, _n)
        claim(f"{_lab}: rho of the base columns", _r.base_rho, _b)
        claim(f"{_lab}: rho with family A", _r.with_family_A_rho, _a)
        claim(f"{_lab}: gain", _r.gain, _d)
        claim(f"{_lab}:   lower end of the 95% interval over those folds or seeds", _r.gain_lo, _lo)
        claim(f"{_lab}:   upper end", _r.gain_hi, _hi)
        claim(f"{_lab}: folds or seeds where the gain is positive", _r.n_positive, _p)
        claim(f"{_lab}: smallest gain over the folds or seeds", _r.gain_min, _m)
    # what the forest plot of these rows states on its face (fig10_screens): one row per screen, every one positive
    _fs = _fo[~_fo.duplicated(["organism", "screen", "protocol"])]
    claim("[D22] screens drawn, one row per screen and protocol", len(_fs), "7")
    claim("[D22]   of them positive", float((_fs.gain > 0).sum()), "7")
    claim("[D22]   folds or seeds behind those rows", _fs.n.sum(), "81")
    claim("[D22]   of them with a positive gain", _fs.n_positive.sum(), "80")
    # the T4 (colab/cost_gpu.py)
    gp = pd.read_csv(OUT / "cost_gpu.csv")
    gs = gp[gp.unit == "ms/guide"]
    gm = lambda model, device, pl, b: gs[(gs.model == model) & (gs.device == device) & (gs.placement == pl) & (gs.batch == b)].value
    claim("[D18] T4 session: repeats at 1, 100 and 10,000 guides (200, 60, 30)", len(gm("crisprHAL 2", "T4", "raw contexts on host", 100)), "60")
    claim("[D18] crisprHAL 2 on the T4 from raw contexts, one guide, median ms", gm("crisprHAL 2", "T4", "raw contexts on host", 1).median(), "74.5")
    claim("[D18]   10,000 guides, ms per guide", gm("crisprHAL 2", "T4", "raw contexts on host", 10000).median(), "0.311")
    claim("[D18] encoded batch on the card, 10,000 guides, ms per guide", gm("crisprHAL 2", "T4", "encoded batch on the card", 10000).median(), "0.0837")
    ra = np.random.default_rng(0)
    a_ = gm("crisprHAL 2", "T4", "encoded batch on the card", 10000).to_numpy(); c_ = inf[(inf.model == "FACER default") & (inf.batch == 10000)].ms_per_guide.to_numpy()
    rr_ = [np.median(ra.choice(a_, len(a_))) / np.median(ra.choice(c_, len(c_))) for _ in range(4000)]
    claim("[D18]   ... times FACER default's whole path on one CPU thread (ratio of medians)", np.median(a_) / np.median(c_), "1.05")
    claim("[D18]     lower end", np.percentile(rr_, 2.5), "1.04")
    claim("[D18]     upper end", np.percentile(rr_, 97.5), "1.07")
    claim("[D18] best batch size on the card at 10,000 guides", gp[(gp.what == "best batch size") & (gp.placement == "encoded batch on the card") & (gp.batch == 10000)].value.iloc[0], "2048")
    for lab, vals in (("FACER default shape", ("0.00636", "0.00519", "0.000617")), ("FACER tuned shape", ("0.0690", "0.0194", "0.00803"))):
        for (dev, pl), txt in zip((("Colab CPU", "one CPU thread"), ("T4", "matrix on host"), ("T4", "matrix on the card")), vals):
            claim(f"[D18] {lab}, forward pass at 10,000 guides, {pl}", gm(lab, dev, pl, 10000).median(), txt)
    gf = gp[gp.unit == "s"]
    gfv = lambda model, device: gf[(gf.model == model) & (gf.device == device)].value
    claim("[D18] fits on the T4 of the default shape, s", gfv("FACER default shape", "T4").median(), "3.20")
    claim("[D18]   on Colab's CPU", gfv("FACER default shape", "Colab CPU, all threads").median(), "23.8")
    claim("[D18] tuned shape on the T4, s", gfv("FACER tuned shape", "T4").median(), "29.0")
    claim("[D18]   on Colab's CPU", gfv("FACER tuned shape", "Colab CPU, all threads").median(), "479")
    claim("[D18] crisprHAL 2 fit on the T4: fits", len(gfv("crisprHAL 2", "T4")), "3")
    claim("[D18]   median seconds", gfv("crisprHAL 2", "T4").median(), "326")
    claim("[D18]   shortest, minutes", gfv("crisprHAL 2", "T4").min() / 60, "5.4")
    claim("[D18]   longest, minutes", gfv("crisprHAL 2", "T4").max() / 60, "5.6")
    for ln in (OUT / "inference_onecore.csv").read_text().splitlines()[1:]:         # device names hold commas, so parse from the right
        q = ln.split(",")
        if q[0].startswith("crisprHAL 2 WT-SpCas9 (shipped)") and "input on card" in ln and q[-4] == "10000":
            claim("[D18] an earlier Colab session: crisprHAL 2 on the card at 10,000 guides, ms per guide", float(q[-3]) / 10000, "0.0762")
    # fits on the laptop
    fit = pd.read_csv(OUT / "cost_repeats_fit.csv")
    # Four commands, one session each, as in the scoring table: FACER's two models, BoostMEC's two, crisprHAL 2, and the two libraries of 13 December.
    assert fit.session.nunique() == 5, "the fit table collects one session per command, not one session in all"
    # FACER's two rows were re-timed on 18 December beside the pre-filter arms, so the pair is one session and one machine
    # state (section 125). The re-timing reproduced the stored 12.8 / 24.5 at 12.9 / 25.3, which is why the saving is read
    # from these rows and not across sessions.
    FIT = {"FACER default": (10, "12.9", "78.0"), "FACER tuned": (5, "25.3", "132"), "BoostMEC, final fit": (5, "13.1", "45.7"), "BoostMEC, with its tree count": (5, "29.3", "178"), "crisprHAL 2": (5, "1,050", "9,838"),
           "FACER default, var2000 selector": (10, "5.7", "24.7"), "FACER tuned, var2000 selector": (5, "17.5", "77.7")}
    for m, (n_, w_, c_) in FIT.items():
        q = fit[fit.model == m]
        claim(f"[D15] fits timed, {m}", len(q), str(n_))
        claim("[D15]   median wall-clock seconds per fit", q.wall_seconds.median(), w_)
        claim("[D15]   median process CPU seconds", q.cpu_seconds.median(), c_)
    # the pre-filter's saving, read within the 18 December session so the arm and its control share a machine state
    for _lab, _w, _c in (("FACER default", "2.27", "3.16"), ("FACER tuned", "1.44", "1.70")):
        _b, _a = fit[fit.model == _lab], fit[fit.model == _lab + ", var2000 selector"]
        claim(f"[D15] var2000 pre-filter, {_lab}: wall-clock times faster", _b.wall_seconds.median() / _a.wall_seconds.median(), _w)
        claim(f"[D15]   and CPU-seconds times fewer", _b.cpu_seconds.median() / _a.cpu_seconds.median(), _c)
        claim(f"[D15]   same fold and session as its control", float(_b.session.nunique() == _a.session.nunique() == 1), "1")
    hq = fit[fit.model == "crisprHAL 2"]
    claim("[D15] crisprHAL 2 fit on the laptop: median minutes", hq.wall_seconds.median() / 60, "17.5")
    claim("[D15]   shortest, minutes", hq.wall_seconds.min() / 60, "17.4")
    claim("[D15]   CPU minutes", hq.cpu_seconds.median() / 60, "164")
    claim("[D15]   cores busy on average", (hq.cpu_seconds / hq.wall_seconds).median(), "9.4")
    wm = lambda m: fit[fit.model == m].wall_seconds.median()
    claim("[D15] crisprHAL 2 on the laptop over FACER, fit time", wm("crisprHAL 2") / wm("FACER tuned"), "41.5")
    claim("[D15] computing the training features, FACER default (26,853 guides, one thread, s)", 26853 * med[("FACER default", 10000)] / 1000, "2.13")
    claim("[D15]   BoostMEC", 26853 * med[("BoostMEC", 10000)] / 1000, "86.1")
    rr = pd.read_csv(OUT / "crisprhal_rerun.csv")
    hf = rr[(rr.arm == "our_folds") & rr.model.str.startswith("crisprHAL2")].fit_seconds
    claim("[D15] earlier fits of crisprHAL 2 on this CPU (five folds, other sessions): median minutes", hf.median() / 60, "17.0")
    sz = pd.read_csv(OUT / "model_size.csv").set_index("model")
    SIZE = {"FACER default": (400, "6,338", "0.68", "0.15"), "FACER tuned": (4000, "113,540", "10.2", "2.71"), "BoostMEC (released)": (1582, "136,142", "11.5", "4.14")}
    for m, (t_, lv_, mb_, gz_) in SIZE.items():
        claim(f"[D15] stored model, {m}: trees", sz.loc[m, "trees"], str(t_))
        claim("[D15]   leaves", sz.loc[m, "leaves"], lv_)
        claim("[D15]   megabytes", sz.loc[m, "bytes_file"] / 1e6, mb_)
        claim("[D15]   megabytes compressed (gzip, level 9)", sz.loc[m, "bytes_gzip"] / 1e6, gz_)
    claim("[D15] crisprHAL 2: parameters", sz.loc["crisprHAL 2", "parameters"], "790,533")
    claim("[D15]   megabytes (the released .keras file)", sz.loc["crisprHAL 2", "bytes_file"] / 1e6, "9.6")
    # BoostMEC as shipped (compare/boostmec.py, parts check to cohort): the authors' image, unmodified
    sh = pd.read_csv(OUT / "boostmec_shipped_timings.csv")
    for b, (n_, s_, ms_) in {10: (5, "3.74", None), 100: (5, "4.17", "41.7"), 10000: (3, "53.5", "5.35")}.items():
        q = sh[(sh.batch == b) & sh.seconds.notna()]
        claim(f"[D19] shipped pipeline, {b:,} guides: runs", len(q), str(n_))
        claim("[D19]   median seconds, whole script", q.seconds.median(), s_)
        if ms_:
            claim("[D19]   ms per guide", q.ms_per_guide.median(), ms_)
    q = sh[(sh.batch == 10000) & sh.seconds.notna()]
    claim("[D19]   10,000 guides, fastest run", q.seconds.min(), "52.7")
    claim("[D19]   slowest run", q.seconds.max(), "54.5")
    claim("[D19] ... times FACER default's whole path at 10,000 guides", q.ms_per_guide.median() / med[("FACER default", 10000)], "67.4")
    claim("[D19] ... times the Python version of BoostMEC's features", q.ms_per_guide.median() / med[("BoostMEC", 10000)], "1.67")
    assert sh[sh.batch == 1].note.astype(str).str.startswith("fails").all(), "a one-guide input must have failed as shipped"
    st = pd.read_csv(OUT / "boostmec_shipped_stages.csv")
    q = st[st.batch == 10000].reset_index(drop=True)
    rna = q[q.stage.str.startswith("RNAfold")].seconds.tolist(); whole = float(q[q.stage == "whole pipeline"].seconds.iloc[0])
    claim("[D19] stages at 10,000 guides: RNAfold on the guide with its scaffold, s", rna[1], "31.6")
    claim("[D19]   ... % of the whole script", 100 * rna[1] / whole, "60")
    claim("[D19]   whole script in the staged run, s", whole, "52.5")
    claim("[D19]   R feature script, s", q[q.stage == "Rscript featurize-dataset.R"].seconds.iloc[0], "16.8")
    claim("[D19]   R prediction script, s", q[q.stage == "Rscript predict.R"].seconds.iloc[0], "2.18")
    claim("[D19]   RNAfold on the guide, s", rna[0], "0.523")
    rn = pd.read_csv(OUT / "boostmec_shipped_rnafold.csv").set_index("workload")
    claim("[D19] RNAfold on the 101-nt guide with scaffold, natively, ms per fold", 1000 * rn.loc["guide plus scaffold (101 nt)", "native_seconds"] / rn.loc["guide plus scaffold (101 nt)", "sequences"], "2.9")
    claim("[D19]   in the container, relative to native", rn.loc["guide plus scaffold (101 nt)", "ratio"], "1.1")
    ck = pd.read_csv(OUT / "boostmec_shipped_check.csv").set_index("item").value
    claim("[D19] shipped pipeline against the Python features, 100 guides: Spearman between predictions", ck["prediction: Spearman between the shipped pipeline and the Python version"], "0.9990")
    claim("[D19]   mean absolute difference of predictions", ck["prediction: mean absolute difference"], "0.34")
    claim("[D19]   largest", ck["prediction: largest absolute difference"], "3.19")
    for k, txt in (("tm1", "1.95"), ("tm2", "0.91"), ("tm3", "1.46"), ("tm4", "1.10")):
        claim(f"[D19]   {k}, mean absolute difference in degrees", ck[f"feature {k}: mean absolute difference"], txt)
    for item in ("feature grna_energy: mean absolute difference", "feature grna_scaffold_energy: mean absolute difference", "feature gc_count: mean absolute difference", "feature num_poly_t: mean absolute difference",
                 "feature max_poly_t_len: mean absolute difference", "k-mer counts (84 columns): largest absolute difference", "categorical columns (56): cells that differ from the sequence"):
        claim(f"[D19]   {item.split(':')[0]} identical", ck[item], "0")
    orc = pd.read_csv(OUT / "boostmec_oracle.csv")
    claim("[D19] the paper's worked example S2: reproduced prediction", orc.reproduced_prediction.iloc[0], "49.19")
    claim("[D19]   S3", orc.reproduced_prediction.iloc[1], "28.41")
    claim("[D19]   published S2 and S3 (49.53, 28.42): differences", orc.difference.iloc[0], "-0.34")
    # ---------------------------------------------------------------------------------------------------- the reference genome (Appendix A4)
    rg = pd.read_csv(OUT / "reference_genome_versions.csv").set_index("accession_version")
    from .. import config as _cfg
    seq_len = sum(len(l.strip()) for l in open(_cfg.GENOME_FASTA) if not l.startswith(">"))
    claim("[D20] reference genome used (NC_000913.2): length of the fasta file, bp", seq_len, "4,639,675")
    claim("[D20]   NCBI's length for NC_000913.2", rg.loc["NC_000913.2", "length_bp"], "4,639,675")
    claim("[D20]   NCBI's length for the replacing version NC_000913.3", rg.loc["NC_000913.3", "length_bp"], "4,641,652")
    assert rg.loc["NC_000913.2", "status"] == "replaced" and rg.loc["NC_000913.2", "replaced_by"] == "NC_000913.3", "NCBI no longer lists NC_000913.2 as replaced by NC_000913.3"
    # ---------------------------------------------------------------------------------------------------- coverage additions (numbers that were printed in the Doc without a check)
    from .. import config as _c
    dd = _c.EXTERNAL / "crisprHAL" / "data"
    claim("[D21] C. rodentium TevSpCas9 files: rows (training 20,195 and testing 5,049)", len(pd.read_csv(dd / "TevSpCas9_training_data.csv", header=None)) + len(pd.read_csv(dd / "TevSpCas9_testing_data.csv", header=None)), "25,244")
    from .hooks import transfer as _tr
    _x, _y, _ = _tr.build("TevSpCas9", genome_fasta=_c.EXTERNAL / "C_rodentium" / "NC_013716.1.fasta")
    claim("[D21]   unique guides located in the genome", len(_y), "25,210")
    import re as _re
    mt = (_c.EXTERNAL / "BoostMEC" / "repo" / "model" / "model.txt").read_text()
    par = {k: float(v) for k, v in _re.findall(r"\[(\w+): ([-\d.e+]+)\]", mt.split("parameters:")[-1])}
    claim("[D21] BoostMEC released model: learning rate", par["learning_rate"], "0.0099")
    claim("[D21]   leaves per tree (limit)", par["num_leaves"], "701")
    claim("[D21]   maximum depth", par["max_depth"], "12")
    claim("[D21]   rows per leaf", par["min_data_in_leaf"], "203")
    claim("[D21]   share of columns per tree, %", 100 * par["feature_fraction"], "48")
    claim("[D21]   L2 penalty", par["lambda_l2"], "1.48")
    claim("[D21]   histogram bins", par["max_bin"], "343")
    claim("[D21]   features of the model file", int(_re.search(r"max_feature_idx=(\d+)", mt).group(1)) + 1, "149")
    img = (OUT / "boostmec_shipped_image.txt").read_text()
    claim("[D21] BoostMEC Docker image size, GB", float(_re.search(r"amd64 (\d+)", img).group(1)) / 1e9, "1.2")
    for want in ("x86_64", "Ubuntu", "18.04", "R version 4.1.0", "RNAfold 2.4.14", "Python 3.7.1"):
        assert want in img, f"{want} missing from the stored image description"
    orc2 = pd.read_csv(OUT / "boostmec_oracle.csv")
    claim("[D21] the paper's worked examples, published predictions", orc2.paper_prediction.iloc[0], "49.53")
    claim("[D21]   second", orc2.paper_prediction.iloc[1], "28.42")
    # ---------------------------------------------------------------------------------------------------- the head-to-head on whole-gene folds, and the window sweep
    _ggall = pd.read_csv(OUT / "gene_grouped_vs_crisprhal.csv")          # one table since 14 December, keyed by `seeds` (1 or 3)
    gg = _ggall[_ggall.seeds == 1].set_index(["model", "against"])
    pub = gg.loc[("FACER default", "crisprHAL 2")]
    claim("[D22] whole-gene folds, crisprHAL 2 at its published batch (1,024): mean rho over the five folds", pub.crisprhal_mean, "0.693")
    claim("[D22]   FACER default model on the same folds", pub["mean"], "0.707")
    claim("[D22]   lead of the default model", pub.lead_mean, "0.014")
    claim("[D22]     sd of the lead over the folds", pub.lead_sd, "0.006")
    claim("[D22]     folds in which FACER default is ahead", pub.folds_ahead, "5")
    tu = gg.loc[("FACER tuned", "crisprHAL 2")]
    claim("[D22]   FACER tuned model", tu["mean"], "0.723")
    claim("[D22]   lead of the tuned model", tu.lead_mean, "0.031")
    claim("[D22]     folds ahead", tu.folds_ahead, "5")
    b256 = gg.loc[("FACER default", "crisprHAL 2 (batch 256)")]
    claim("[D22] the earlier run at batch 256: crisprHAL 2 mean", b256.crisprhal_mean, "0.680")
    claim("[D22]   below its published batch by", pub.crisprhal_mean - b256.crisprhal_mean, "0.013")
    claim("[D22]   the default model's lead then", b256.lead_mean, "0.027")
    claim("[D22]   the tuned model's lead then", gg.loc[("FACER tuned", "crisprHAL 2 (batch 256)")].lead_mean, "0.044")
    rr2 = pd.read_csv(OUT / "crisprhal_rerun.csv")
    claim("[D22] crisprHAL 2 at its published configuration on our five random-row folds (seed 41)", rr2[(rr2.arm == "our_folds") & (rr2.seed == 41) & rr2.model.str.startswith("crisprHAL2")].spearman.mean(), "0.697")
    fsd_all = pd.read_csv(OUT / "flank_scale.csv")
    fsd = fsd_all[fsd_all.seed == 41]                                    # [D24] only: the asymmetric *search* is a seed-41 design, and its cells are quoted as such
    wg = lambda W: fsd[fsd.arm == f"gc W={W}"].set_index("fold").rho
    bs0 = fsd[fsd.arm == "base"].set_index("fold").rho
    b15 = fsd_all[fsd_all.arm == "base"].set_index(["seed", "fold"]).rho
    w15 = lambda W: (fsd_all[fsd_all.arm == f"gc W={W}"].set_index(["seed", "fold"]).rho - b15).dropna()
    claim("[D23] window sweep (three seeds, 15 folds), two GC columns: gain at 100 nt", w15(100).mean(), "0.0958")
    claim("[D23]   at 200 nt, the highest of the 14", w15(200).mean(), "0.1062")
    claim("[D23]   at 250 nt", w15(250).mean(), "0.1057")
    claim("[D23]   at 500 nt", w15(500).mean(), "0.0975")
    claim("[D23]   folds in which 200 nt beats both 100 and 500 nt", ((w15(200) > w15(100)) & (w15(200) > w15(500))).sum(), "15")
    claim("[D23]   200 nt over 250 nt", (w15(200) - w15(250)).mean(), "0.0005")
    claim("[D23]     folds ahead (of 15)", ((w15(200) - w15(250)) > 0).sum(), "10")
    claim("[D23]     its interval, lower end", (w15(200) - w15(250)).mean() - student_t.ppf(0.975, 14) * (w15(200) - w15(250)).std(ddof=1) / 15 ** 0.5, "\u22120.0004")
    claim("[D23]     upper end", (w15(200) - w15(250)).mean() + student_t.ppf(0.975, 14) * (w15(200) - w15(250)).std(ddof=1) / 15 ** 0.5, "0.0013")
    claim("[D23]   200 nt over 100 nt", (w15(200) - w15(100)).mean(), "0.0103")
    claim("[D23]   200 nt over 500 nt", (w15(200) - w15(500)).mean(), "0.0086")
    claim("[D23]   windows of the sweep (10, 25, 50, 75, 100, 150, 200, 250, 300, 400, 500, 1,000, 2,000, 5,000)",
          fsd_all[fsd_all.part == "window"].arm.str.extract(r"gc W=(\d+)").dropna()[0].nunique(), "14")
    # tuning the two windows separately (flank_scale.py, part asymmetric): the five symmetric windows it adds to the nine above, one-sided scans, a 3 x 3 refinement, a replication on two new fold assignments
    wtn = pd.read_csv(OUT / "flank_window_tune.csv").drop_duplicates(["arm", "seed", "fold"])
    wsm = pd.read_csv(OUT / "flank_window_tune_summary.csv").set_index("arm")
    sym = {W: float((wg(W) - bs0).mean()) for W in (10, 25, 50, 100, 250, 500, 1000, 2000, 5000)}
    sym.update({W: float(wsm.loc[f"gc up={W} down={W}", "gain_41"]) for W in (75, 150, 200, 300, 400)})
    best_w = max(sym, key=sym.get)
    claim("[D24] symmetric windows tried, same window on both sides (seed 41, five folds)", len(sym), "14")
    claim("[D24]   the highest is 200 nt (1 = yes)", float(best_w == 200), "1")
    claim("[D24]   gain at 200 nt", sym[200], "0.106")
    claim("[D24]   windows within 0.01 of the highest are exactly 150, 200, 250, 300, 400 and 500 nt (1 = yes)", float(sorted(W for W in sym if sym[best_w] - sym[W] < 0.01) == [150, 200, 250, 300, 400, 500]), "1")
    cells41 = wsm[wsm.n_folds_41 == 5]
    claim("[D24] combinations of an upstream and a downstream window tried (seed 41; 50 to 1,000 nt)", len(cells41), "33")
    top = cells41.gain_41.idxmax()
    claim("[D24]   the best is 200 nt upstream and 250 nt downstream (1 = yes)", float(top == "gc up=200 down=250"), "1")
    claim("[D24]   its lead over 250/250 on the folds it was chosen on", wsm.loc[top, "minus_250_250_41"], "0.0021")
    claim("[D24]     folds ahead of 250/250 (of 5)", wsm.loc[top, "folds_ahead_41"], "5")
    claim("[D24]   its lead over 250/250 on two new fold assignments (seeds 42, 43)", wsm.loc[top, "minus_250_250_rep"], "0.0001")
    claim("[D24]     folds ahead of 250/250 (of 10)", wsm.loc[top, "folds_ahead_rep"], "5")
    claim("[D24]     folds on the new assignments", wsm.loc[top, "n_folds_rep"], "10")
    near = cells41[(cells41.up.between(150, 300)) & (cells41.down.between(150, 300))]
    claim("[D24] combinations with both windows from 150 to 300 nt", len(near), "13")
    claim("[D24]   the largest shortfall of any of them from the best", cells41.gain_41.max() - near.gain_41.min(), "0.004")
    for side, u_, d_ in (("upstream", 1, 0), ("downstream", 0, 1)):
        for W, txt in ((100, {"upstream": "\u22120.0031", "downstream": "\u22120.0028"}), (50, {"upstream": "\u22120.0107", "downstream": "\u22120.0121"}), (750, {"upstream": "\u22120.0097", "downstream": "\u22120.0056"}), (1000, {"upstream": "\u22120.0114", "downstream": "\u22120.0085"})):
            arm = f"gc up={W} down=250" if u_ else f"gc up=250 down={W}"
            claim(f"[D24] change from 250/250 when only the {side} window is {W} nt", wsm.loc[arm, "minus_250_250_41"], txt[side])
    gaps = [abs(wsm.loc[f"gc up={W} down=250", "minus_250_250_41"] - wsm.loc[f"gc up=250 down={W}", "minus_250_250_41"]) for W in (50, 75, 100, 150, 200, 300, 400, 500, 750, 1000)]
    claim("[D24] largest difference between the upstream and the downstream change at any window", max(gaps), "0.004")
    claim("[D24] gain of 250/250 on the two new fold assignments (mean over 10 folds)", wsm.loc["gc up=250 down=250", "gain_rep"], "0.106")
    claim("[D24] gain of 200/250 on the two new fold assignments", wsm.loc[top, "gain_rep"], "0.106")
    # the family ablation on the paper's own folds (curated_ablation.py --paper-folds), against the same ablation on random rows (the team's shared harness, ablation_curated.csv)
    apf = pd.read_csv(OUT / "ablation_paper_folds_summary.csv").set_index("family")
    arf = pd.read_csv(OUT / "ablation_curated.csv").set_index("family")
    claim("[D25] family ablation, paper folds: folds per family (3 seeds x 5)", apf.n_folds.min(), "15")
    claim("[D25]   20-mer with the same 300-column selection, mean rho over folds", apf.base_selected_rho.iloc[0], "0.5461")
    claim("[D25]   20-mer with no selection (the baseline of the one protocol)", apf.base_no_selection_rho.iloc[0], "0.5466")
    for fam, txt in (("a_flank", "0.1612"), ("b_energy", "0.0181"), ("c_folding", "0.0143"), ("f_methylation", "0.0077"), ("j_periodicity", "0.0081"),
                     ("h_offtarget", "\u22120.0003"), ("d_mechanics", "0.0972"), ("d_mechanics, guide columns only", "0.0103"), ("d_mechanics, flank columns only", "0.0963"),
                     ("e_nucleoid", "0.0651"), ("g_transcription", "0.0455")):
        claim(f"[D25]   gain over the selected 20-mer: {fam}", apf.loc[fam, "gain_same_selection"], txt)
    # the 95% paired interval of each gain over the 15 folds (added 7 December; the column is written by `summary_paper_folds`)
    for fam, lo, hi in (("a_flank", "0.1556", "0.1669"), ("d_supercoiling", "0.1311", "0.1416"), ("i_shape", "0.1115", "0.1232"),
                        ("d_mechanics", "0.0920", "0.1023"), ("e_nucleoid", "0.0605", "0.0698"), ("g_transcription", "0.0420", "0.0490"),
                        ("b_energy", "0.0153", "0.0209"), ("c_folding", "0.0127", "0.0158"), ("j_periodicity", "0.0060", "0.0102"),
                        ("f_methylation", "0.0062", "0.0092"), ("h_offtarget", "\u22120.0011", "0.0005"),
                        ("d_mechanics, guide columns only", "0.0081", "0.0125"), ("d_mechanics, flank columns only", "0.0908", "0.1018")):
        claim(f"[D25]     interval over the 15 folds, lower end: {fam}", apf.loc[fam, "gain_same_selection_lo"], lo)
        claim(f"[D25]     upper end: {fam}", apf.loc[fam, "gain_same_selection_hi"], hi)
    claim("[D25]     off-target is the only family whose interval contains zero (1 = yes)",
          float(((apf.gain_same_selection_lo <= 0) & (apf.gain_same_selection_hi >= 0)).sum() == 1
                and bool(apf.loc["h_offtarget", "gain_same_selection_lo"] <= 0 <= apf.loc["h_offtarget", "gain_same_selection_hi"])), "1")
    claim("[D25]   energy, folding, methylation and periodicity: folds with a positive gain (the smallest of the four, of 15)", apf.loc[["b_energy", "c_folding", "f_methylation", "j_periodicity"], "folds_positive_same_selection"].min(), "15")
    claim("[D25]   off-target: folds with a positive gain", apf.loc["h_offtarget", "folds_positive_same_selection"], "7")
    # [D26a] The same ablation from a baseline that already holds family A (`--paper-folds-on-a`, section 145). Figure 6's bars
    # answer "what does this family add?"; these answer "what is it worth once genomic context is in?", which is a different
    # ranking, not a smaller version of the same one.
    ona = pd.read_csv(OUT / "ablation_on_a_paper_folds_summary.csv").set_index("family")
    onr = pd.read_csv(OUT / "ablation_on_a_paper_folds.csv")
    _ref = onr[onr.arm == "20-mer + family A, 300 selected"].set_index(["seed", "fold"]).rho
    _al = pd.read_csv(OUT / "flank_scale.csv")
    _al = _al[_al.arm == "family A shifted 0"].set_index(["seed", "fold"]).rho
    _ix = _ref.index.intersection(_al.index)
    claim("[D26a] folds the reference arm was refitted on", len(_ix), "15")
    claim("[D26a] the refitted 20-mer + family A, mean rho", _ref.loc[_ix].mean(), "0.7074")
    claim("[D26a]   largest difference from flank_scale's aligned arm on any one fold", float((_ref.loc[_ix] - _al.loc[_ix]).abs().max()), "0.00000")
    for fam, txt in (("d_supercoiling", "0.0238"), ("g_transcription", "0.0154"), ("e_nucleoid", "0.0125"), ("c_folding", "0.0116"),
                     ("b_energy", "0.0092"), ("d_mechanics, flank columns only", "0.0011"), ("d_mechanics", "0.0007"),
                     ("h_offtarget", "0.0003"), ("f_methylation", "0.0002"), ("d_mechanics, guide columns only", "0.0002"),
                     ("i_shape", "0.0001"), ("j_periodicity", "−0.0003")):
        claim(f"[D26a]   gain once family A is in: {fam}", ona.loc[fam, "gain_on_a"], txt)
    claim("[D26a]   families whose gain once family A is in holds in all 15 folds", int((ona.folds_positive == 15).sum()), "5")
    for fam, txt in (("i_shape", "0.999"), ("d_mechanics", "0.993"), ("f_methylation", "0.971"), ("d_supercoiling", "0.826"),
                     ("g_transcription", "0.662"), ("b_energy", "0.495"), ("c_folding", "0.188")):
        claim(f"[D26a]   share of its own gain that family A already carries: {fam}", ona.loc[fam, "shared_with_a"], txt)
    _FAM10 = ["b_energy", "c_folding", "f_methylation", "j_periodicity", "h_offtarget", "d_mechanics", "i_shape",
              "e_nucleoid", "g_transcription", "d_supercoiling"]
    _o = ona.loc[_FAM10]
    claim("[D26a] rank correlation of the ten families, alone against once family A is in", float(spearmanr(_o.gain_alone, _o.gain_on_a).statistic), "0.44")
    _mv = (_o.gain_alone.rank(ascending=False) - _o.gain_on_a.rank(ascending=False)).abs()
    claim("[D26a]   largest move in rank, places", _mv.max(), "7")
    claim("[D26a]   and it is DNA shape (1 = yes)", float(_mv.idxmax() == "i_shape"), "1")
    claim("[D26a]   of the three largest on the plain baseline, how many are still in the three largest", 
          len({"d_supercoiling", "i_shape", "d_mechanics"} & set(_o.gain_on_a.sort_values(ascending=False).index[:3])), "1")
    claim("[D25]   share of the thermodynamics gain owed to the 8 flank columns, %", 100 * apf.loc["d_mechanics, flank columns only", "gain_same_selection"] / apf.loc["d_mechanics", "gain_same_selection"], "99")
    claim("[D25]   largest gain of the guide-derived families (energy, folding, methylation, periodicity, off-target) is below 0.02 (1 = yes)", float(apf.loc[["b_energy", "c_folding", "f_methylation", "j_periodicity", "h_offtarget"], "gain_same_selection"].max() < 0.02), "1")
    for fam, txt in (("a_flank", "0.164"), ("b_energy", "0.0187"), ("c_folding", "0.0144"), ("f_methylation", "0.0078"), ("j_periodicity", "0.0108"), ("e_nucleoid", "0.0720"), ("g_transcription", "0.0581")):
        claim(f"[D25] the same family on random rows (5 seeds x 5 folds): {fam}", arf.loc[fam, "d_spearman"], txt)
    for fam, txt in (("a_flank", "98"), ("b_energy", "97"), ("c_folding", "99"), ("f_methylation", "99"), ("d_mechanics", "98"), ("i_shape", "98"), ("d_supercoiling", "98"), ("e_nucleoid", "90"), ("g_transcription", "78"), ("j_periodicity", "75")):
        claim(f"[D25] share of the random-row gain kept on the paper's folds, %: {fam}", 100 * apf.loc[fam, "gain_same_selection"] / arf.loc[fam, "d_spearman"], txt)
    # search effort given to each model (tuning.csv, crisprhal_matched_folds.csv, crisprhal_tuning.csv, cost_gpu.csv): equal compute, not equal draws
    tu = pd.read_csv(OUT / "tuning.csv")
    mf = pd.read_csv(OUT / "crisprhal_matched_folds.csv")
    lt = pd.read_csv(OUT / "crisprhal_tuning.csv")
    cgp = pd.read_csv(OUT / "cost_gpu.csv")
    t4fit = float(cgp[(cgp.model == "crisprHAL 2") & (cgp.what == "fit")].value.median())
    srch = mf[mf.stage == "search"]
    wins = sum(bool(g.loc[g.spearman.idxmax(), "is_published_config"]) for _, g in srch.groupby("fold"))
    claim("[D26] FACER's original version: draws searched over five folds", tu.trials.sum(), "627")
    claim("[D26]   hours of search and column selection on the laptop", (tu.search_seconds.sum() + tu.select_seconds.sum()) / 3600, "2.4")
    claim("[D26] crisprHAL 2's matched search: draws over five folds", len(srch), "28")
    claim("[D26]   fits including the five final refits", len(mf), "33")
    claim("[D26]   GPU-hours at the measured 326 s per fit on a T4", len(mf) * t4fit / 3600, "3.0")
    claim("[D26]   folds in which its published configuration won the search", wins, "4")
    claim("[D26] crisprHAL 2's earlier search: draws on the laptop CPU", len(lt), "10")
    claim("[D26]   CPU-hours", lt.fit_seconds.sum() / 3600, "7.3")
    claim("[D26] GPU-hours of 627 crisprHAL 2 fits (equal draws)", 627 * t4fit / 3600, "57")
    # the 104-column model read with SHAP (compact_model.py): where the attribution sits
    cm = pd.read_csv(OUT / "compact_model_shap_columns.csv")
    cm["guide"] = cm.column.str.startswith("p")
    cm["gc"] = cm.column.str.endswith(".gc")
    tot_ = cm.mean_abs_shap.sum()
    claim("[D26] 104-column model: share of the attribution in the 80 guide indicators, %", 100 * cm[cm.guide].mean_abs_shap.sum() / tot_, "83")
    claim("[D26]   in the 24 flank columns, %", 100 * cm[~cm.guide].mean_abs_shap.sum() / tot_, "17")
    claim("[D26]   share of the flank attribution carried by the GC columns, %", 100 * cm[(~cm.guide) & cm.gc].mean_abs_shap.sum() / cm[~cm.guide].mean_abs_shap.sum(), "79")
    gpos = cm[cm.guide].assign(pos=lambda x: x.column.str.extract(r"p(\d+)\.")[0].astype(int))
    pp = gpos.groupby("pos").mean_abs_shap.sum()
    claim("[D26]   share of the guide attribution at positions 15 to 20, %", 100 * pp.loc[15:20].sum() / pp.sum(), "61")
    claim("[D26]   at position 20 alone, %", 100 * pp.loc[20] / pp.sum(), "20")
    sm = pd.read_csv(OUT / "compact_model_shap_vs_model_free.csv").set_index(["position", "base"])
    claim("[D26]   SHAP-implied effect of G at position 20, SD of the label", sm.loc[(20, "G"), "shap_effect_sd"], "\u22120.33")
    claim("[D26]   of G at position 18", sm.loc[(18, "G"), "shap_effect_sd"], "\u22120.28")
    claim("[D26]   of T at position 20", sm.loc[(20, "T"), "shap_effect_sd"], "0.36")
    claim("[D26]   Spearman of the 80 SHAP-implied effects with the model-free ones", float(spearmanr(sm.shap_effect_sd, sm.effect_sd).statistic), "0.85")
    dsh = pd.read_csv(OUT / "compact_model_flank_shap_by_decile.csv")
    claim("[D26]   flank GC, lowest decile: contribution, SD of the label", dsh.flank_shap_in_sd.iloc[0], "\u22120.78")
    claim("[D26]     as a multiple of the largest guide-base effect (G at position 20)", abs(dsh.flank_shap_in_sd.iloc[0]) / abs(sm.loc[(20, "G"), "shap_effect_sd"]), "2.4")
    claim("[D26]   flank GC, deciles 2 to 10: lowest contribution", dsh.flank_shap_in_sd.iloc[1:].min(), "\u22120.04")
    claim("[D26]     highest", dsh.flank_shap_in_sd.iloc[1:].max(), "0.17")
    cmstab = pd.read_csv(OUT / "compact_model_stability.csv").set_index(["method", "level"])
    claim("[D26]   agreement of SHAP between five tree families, per column", cmstab.loc[("shap", "column"), "agreement"], "0.87")
    cac = pd.read_csv(OUT / "compact_model_accuracy.csv").set_index("Unnamed: 0")
    claim("[D26]   share of the full model's rho kept by the 104 columns, %", 100 * cac.loc["compact (104)", "share_of_full"], "88")
    # same-session comparison on the Colab VM: the forward pass of crisprHAL 2 on the card against the trees' forward pass on the VM's CPU; and the cross-machine ratio from raw contexts
    cf = cgp[cgp.what.isin(["forward", "score"])]
    hal_fwd = float(cf[(cf.model == "crisprHAL 2") & (cf.what == "forward") & (cf.batch == 10000)].value.median())
    tree_fwd = float(cf[(cf.model == "FACER default shape") & (cf.device == "Colab CPU") & (cf.batch == 10000)].value.median())
    hal_raw = float(cf[(cf.model == "crisprHAL 2") & (cf.what == "score") & (cf.batch == 10000)].value.median())
    claim("[D26] Colab session, 10,000 guides: crisprHAL 2 forward pass on the card over FACER's trees forward pass on the VM's CPU", hal_fwd / tree_fwd, "13")
    claim("[D26]   crisprHAL 2 from raw contexts on the T4 over FACER's whole path on the laptop (different machines)", hal_raw / float(inf[(inf.model == "FACER default") & (inf.batch == 10000)].ms_per_guide.median()), "3.9")
    bm41 = pd.read_csv(OUT / "boostmec_released.csv")
    bm41 = bm41[bm41.seed == 41].rho
    claim("[D26] BoostMEC on the folds of seed 41: mean rho", bm41.mean(), "0.619")
    claim("[D26]   sd over the five folds", bm41.std(ddof=1), "0.013")
    # the other pairs of base classes and the four bases (flank_scale.py, parts partition and window). Three seeds since 7 December, so each arm is 15 folds
    # paired by (seed, fold) against the base arm of the same partition; the intervals are the paired t over those folds.
    fsd5 = pd.read_csv(OUT / "flank_scale.csv")
    b5 = fsd5[fsd5.arm == "base"].set_index(["seed", "fold"]).rho
    _pair = lambda arm: (fsd5[fsd5.arm == arm].set_index(["seed", "fold"]).rho - b5).dropna()
    _half = lambda v: float(student_t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v)))
    pa_arms = sorted(fsd5[fsd5.arm.str.match(r"(?:purine|amino) W=")].arm.unique())
    pa = {a: _pair(a) for a in pa_arms}
    pa_gain = {a: float(v.mean()) for a, v in pa.items()}
    claim("[D27] purine and amino fractions: windows tried for each (the 14 of Figure 1b)", len(pa_gain) / 2, "14")
    claim("[D27]   folds behind each of the 28 arms (three seeds x five folds)", min(len(v) for v in pa.values()), "15")
    claim("[D27]   lowest gain over the 20-mer of any of the 28 arms", min(pa_gain.values()), "\u22120.0006")
    claim("[D27]   highest gain of any of the 28 arms", max(pa_gain.values()), "0.0006")
    claim("[D27]   arms of the 28 whose 95% interval excludes zero (1 = none do)",
          float(all(v.mean() - _half(v) <= 0 <= v.mean() + _half(v) for v in pa.values())), "1")
    b4 = {int(a.split("W=")[1]): _pair(a) for a in fsd5[fsd5.arm.str.startswith("base4 W=")].arm.unique()}
    b4g = {W: float(v.mean()) for W, v in b4.items()}
    claim("[D27] the four bases separately (8 columns): highest gain over the nine windows", max(b4g.values()), "0.103")
    claim("[D27]   at the window (nt)", max(b4g, key=b4g.get), "250")
    _gc = {W: _pair(f"gc W={W}") for W in b4}
    _d = {W: (_gc[W] - b4[W]).dropna() for W in b4}
    claim("[D27]   windows where the GC pair beats the four bases with an interval clear of zero (of 9)",
          sum(1 for W, v in _d.items() if v.mean() - _half(v) > 0), "8")
    claim("[D27]     the smallest of those eight leads", min(v.mean() for W, v in _d.items() if v.mean() - _half(v) > 0), "0.0024")
    claim("[D27]     the largest", max(v.mean() for W, v in _d.items() if v.mean() - _half(v) > 0), "0.0041")
    claim("[D27]   the ninth window (1,000 nt): the lead", _d[1000].mean(), "0.0008")
    claim("[D27]     its interval, lower end", _d[1000].mean() - _half(_d[1000]), "\u22120.0008")
    claim("[D27]     upper end", _d[1000].mean() + _half(_d[1000]), "0.0025")
    cfd = cgp[(cgp.what == "forward") & (cgp.batch == 10000)]
    hf = cfd[cfd.model == "crisprHAL 2"].value
    tf = cfd[(cfd.model == "FACER default shape") & (cfd.device == "Colab CPU")].value
    claim("[D27] Colab session, forward pass at 10,000 guides: coefficient of variation of the repeats on the card, %", 100 * hf.std(ddof=1) / hf.mean(), "2.7")
    claim("[D27]   of the trees on the VM's CPU, %", 100 * tf.std(ddof=1) / tf.mean(), "30")
    claim("[D27] native importance, agreement between tree families per column, 104-column model", cmstab.loc[("native", "column"), "agreement"], "0.70")
    # BoostMEC retrained on the cohort as its authors trained it (compare/boostmec.py, parts released to compare), on the features of their own pipeline; released hyperparameters, same folds and seeds as the flank-scale arms
    bm = pd.read_csv(OUT / "boostmec_released.csv").set_index(["seed", "fold"])
    base_ = fr[fr.arm == "base"].set_index(["seed", "fold"]).rho
    al_ = fr[fr.arm == "family A shifted 0"].set_index(["seed", "fold"]).rho
    ix = bm.index.intersection(base_.index).intersection(al_.index)
    claim("[D16] BoostMEC, released hyperparameters: folds (3 seeds x 5)", len(ix), "15")
    claim("[D16]   rho, mean over folds", bm.loc[ix].rho.mean(), "0.620")
    claim("[D16]   sd over folds", bm.loc[ix].rho.std(ddof=1), "0.009")
    claim("[D16]   over the 20-mer alone", (bm.loc[ix].rho - base_.loc[ix]).mean(), "0.074")
    claim("[D16]   against FACER's default model with the flank features", (bm.loc[ix].rho - al_.loc[ix]).mean(), "-0.087")
    claim("[D16]   folds in which FACER is ahead", ((al_.loc[ix] - bm.loc[ix].rho) > 0).sum(), "15")
    claim("[D16]   mean trees chosen by its ten-fold rule", bm.trees.mean(), "919")
    claim("[D16]   mean leaves", bm.leaves.mean(), "88,309")
    ss = pd.read_csv(OUT / "boostmec_searched.csv")
    cvx = pd.read_csv(OUT / "boostmec_vs_facer_confirm.csv").set_index("arm")
    me = cvx.loc["BoostMEC, its search"]
    claim("[D17] BoostMEC after its own search: guides in the genes held out of the search", me.n_guides, "8,943")
    claim("[D17]   rho there (three seeds, mean)", me.rho, "0.623")
    claim("[D17]   FACER default model on the same genes", cvx.loc["FACER default", "rho"], "0.707")
    claim("[D17]   FACER tuned model on the same genes", cvx.loc["FACER tuned", "rho"], "0.722")
    for arm, (d_, lo_, hi_) in {"FACER default": ("-0.084", "-0.103", "-0.066"), "FACER tuned": ("-0.099", "-0.117", "-0.080")}.items():
        claim(f"[D17]   BoostMEC minus {arm}", cvx.loc[arm, "boostmec_minus_arm"], d_)
        claim("[D17]     interval, lower end", cvx.loc[arm, "diff_lo"], lo_)
        claim("[D17]     upper end", cvx.loc[arm, "diff_hi"], hi_)
    claim("[D17]   trees of the searched model", ss.trees.iloc[0], "704")
    claim("[D17]   minutes the search took (ten cores)", ss.search_seconds.max() / 60, "17")
    tr = pd.read_csv(OUT / "boostmec_search_trace.csv")
    claim("[D17]   evaluations in the search (10 initial + 100 Bayesian)", len(tr), "110")
    zc = pd.read_csv(OUT / "boostmec_shipped_cohort.csv")
    claim("[D19] the released BoostMEC model (human cells) on the E. coli cohort: rho", zc.rho_released_model_on_ecoli.iloc[0], "-0.066")
    claim("[D19]   the shipped pipeline on all cohort guides, seconds", zc.pipeline_seconds.iloc[0], "171")
    claim("[D19]   Python loader against its predictions: largest difference (0 to rounding)", zc.max_abs_diff_python_loader_vs_shipped.iloc[0], "0.0")
    # does the reference build matter? FACER remade on NC_000913.3 (sgrna/controls/genome_build.py, from the stored results; not in the report or the Doc)
    gb = pd.read_csv(OUT / "genome_build_contexts.csv").set_index("set")
    gpub, gcur = gb.loc["published matrix, located guides"], gb.loc["curated cohort, located guides"]
    ghal = gb.loc["crisprHAL 2 released contexts, all four files (random sample)"]
    claim("[D28] NC_000913.3 against NC_000913.2: published guides located", gpub.n, "13,879")
    claim("[D28]   whose +-1 kb context is unchanged on .3", gpub.same_in_3, "13,845")
    claim("[D28]   that differ", gpub.differ_in_3, "34")
    claim("[D28] curated guides located", gcur.n, "33,567")
    claim("[D28]   whose +-1 kb context is unchanged on .3", gcur.same_in_3, "33,498")
    claim("[D28]   that differ", gcur.differ_in_3, "69")
    claim("[D28]   share unchanged, %", 100 * gcur.same_in_3 / gcur.n, "99.8")
    claim("[D28]   guides of the two cohorts whose protospacer and PAM are absent from .3", gpub.absent_in_3 + gcur.absent_in_3, "0")
    claim("[D28] crisprHAL 2's released contexts, a random sample of", ghal.n, "2,500")
    claim("[D28]   occur in NC_000913.3", ghal.same_in_3, "2,500")
    claim("[D28]   occur in NC_000913.2", ghal.same_in_2, "2,498")
    gfa = pd.read_csv(OUT / "genome_build_family_a.csv").iloc[0]
    claim("[D28] family A rebuilt on .3 for the curated guides that differ: cells (69 guides x 348 columns)", gfa.cells_total, "24,012")
    claim("[D28]   cells that change", gfa.cells_changed, "1,013")
    claim("[D28]   columns touched (of 348)", gfa.columns_touched, "92")
    claim("[D28]   cells that change among the one-hot columns", gfa.cells_changed_seq, "2")
    claim("[D28] curated guides outside genes", gfa.guides_outside_genes, "3,364")
    claim("[D28]   whose 100 kb block would change with .3 coordinates", gfa.outside_genes_block_changes, "67")
    gsm = pd.read_csv(OUT / "genome_build_cv_summary.csv").iloc[0]
    claim("[D28] whole-gene cross-validation, 3 seeds x 5 folds: folds", gsm.n_folds, "15")
    claim("[D28]   mean rho of the 20-mer alone", gsm.rho_20mer, "0.5461")
    claim("[D28]   with family A on .2", gsm.rho_a_on_2, "0.7074")
    claim("[D28]   with family A rebuilt on .3", gsm.rho_a_on_3, "0.7071")
    claim("[D28]   gain on .2", gsm.gain_on_2, "0.1612")
    claim("[D28]   gain on .3", gsm.gain_on_3, "0.1609")
    claim("[D28]   paired difference (.3 minus .2)", gsm.diff_mean, "-0.0003")
    claim("[D28]     interval, lower end", gsm.diff_lo, "-0.0012")
    claim("[D28]     upper end", gsm.diff_hi, "0.0005")
    claim("[D28]     folds in which the .3 arm is ahead", gsm.folds_ahead, "6")
    chk(P + "[D28] the .2 arm equals the stored whole-gene run of family A (ablation_paper_folds_summary.csv)", float(gsm.rho_a_on_2),
        float(pd.read_csv(OUT / "ablation_paper_folds_summary.csv").set_index("family").loc["a_flank", "rho"]), 4)
    gsd = pd.read_csv(OUT / "genome_build_cv_seeds.csv")
    claim("[D28] rank correlation of the two arms' predictions on the 69 guides that differ: lowest of the three seeds", gsd.rank_corr_changed.min(), "0.971")
    claim("[D28]   highest", gsd.rank_corr_changed.max(), "0.986")
    # crisprHAL 2's matched search run again with patience 8 (colab/crisprhal_tune_matched.py, 1 and 2 Dec); `crisprhal_matched_search_v2_log.csv` is TRANSCRIBED from the Colab log
    # (the run's own csv was lost with the session for folds 1-4), so these checks compare the report with that transcription, not with a file the run wrote
    lg = pd.read_csv(OUT / "crisprhal_matched_search_v2_log.csv")
    lf = lg[lg.stage == "final"].sort_values("fold")
    ms = pd.read_csv(OUT / "matched_search_folds.csv").sort_values("fold")
    claim("[D29] crisprHAL 2's search with patience 8 (transcribed Colab log): draws over five folds", (lg.stage == "search").sum(), "56")
    claim("[D29]   fits including the five final refits", len(lg), "61")
    claim("[D29]   GPU hours (T4), draws and refits", lg.minutes.sum() / 60, "5.1")
    claim("[D29]   folds in which the published configuration (draw 0) was refitted", lf.is_published_config.sum(), "3")
    claim("[D29]   folds that stopped exactly eight draws after their best", sum((g.shape[0] - 1 - int(g.spearman.to_numpy().argmax())) == 8 for _, g in lg[lg.stage == "search"].groupby("fold")), "5")
    claim("[D29]   mean held-out rho of the refitted models over the five folds", lf.spearman.mean(), "0.6985")
    claim("[D29]   crisprHAL 2 at its published configuration on the same folds", ms.hal_default.mean(), "0.6971")
    claim("[D29]     gain of the search", lf.spearman.mean() - ms.hal_default.mean(), "0.0014")
    claim("[D29]   the 16 October search (patience 4), same folds", ms.hal_matched.mean(), "0.6987")
    claim("[D29]   tuned FACER minus the searched crisprHAL 2, mean over the folds", (ms.facer_tuned.to_numpy() - lf.spearman.to_numpy()).mean(), "0.0227")
    claim("[D29]     folds in which tuned FACER is ahead", (ms.facer_tuned.to_numpy() > lf.spearman.to_numpy()).sum(), "5")
    claim("[D29]   default FACER minus the searched crisprHAL 2", (ms.facer_untuned.to_numpy() - lf.spearman.to_numpy()).mean(), "0.0096")
    claim("[D29]     folds in which default FACER is ahead", (ms.facer_untuned.to_numpy() > lf.spearman.to_numpy()).sum(), "5")
    # FACER tuned inside crisprHAL 2's eSpCas9 TRAINING rows (sgrna/tuning/tune_espcas9.py), then scored once on their test file.
    # The CONFIRM rows are 100-kb blocks held out of the search; the retuned rows are their random-row test file, so the two are
    # different evaluations and the report quotes the difference between them as indicative, not as a paired decomposition.
    ec = pd.read_csv(OUT / "tune_esp_confirm.csv").set_index("arm")
    er = pd.read_csv(OUT / "vs_crisprhal_espcas9_retuned.csv").set_index("arm")
    win = next(a for a in ec.index if a.startswith("esp winner"))
    claim("[D30] eSpCas9 search, held-out CONFIRM blocks: the WT-tuned champion", ec.loc["champion", "rho"], "0.7689")
    claim("[D30]   the depth-6 anchor", ec.loc["depth6", "rho"], "0.7853")
    claim("[D30]     over the champion", ec.loc["depth6", "d_vs_champion"], "0.0163")
    claim("[D30]       lower end", ec.loc["depth6", "d_lo"], "0.0138")
    claim("[D30]       upper end", ec.loc["depth6", "d_hi"], "0.0191")
    claim("[D30]   the eSpCas9 winner", ec.loc[win, "rho"], "0.7923")
    claim("[D30]     over the champion", ec.loc[win, "d_vs_champion"], "0.0233")
    claim("[D30]       lower end", ec.loc[win, "d_lo"], "0.0215")
    claim("[D30]       upper end", ec.loc[win, "d_hi"], "0.0253")
    claim("[D30]   the top-3 average", ec.loc["average of top 3", "rho"], "0.7954")
    claim("[D30]     over the champion", ec.loc["average of top 3", "d_vs_champion"], "0.0265")
    claim("[D30]       lower end", ec.loc["average of top 3", "d_lo"], "0.0243")
    claim("[D30]       upper end", ec.loc["average of top 3", "d_hi"], "0.0290")
    rwin = next(a for a in er.index if a.startswith("tuned on eSpCas9 train"))
    claim("[D30] on their own (random-row) test file: the retuned winner", er.loc[rwin, "rho"], "0.8124")
    claim("[D30]   crisprHAL 2 as shipped on the same rows", er.loc[rwin, "crisprhal"], "0.7821")
    claim("[D30]     margin", er.loc[rwin, "diff"], "0.0303")
    claim("[D30]       lower end", er.loc[rwin, "lo"], "0.0256")
    claim("[D30]       upper end", er.loc[rwin, "hi"], "0.0349")
    claim("[D30]   the top-3 average", er.loc["average of top 3", "rho"], "0.8143")
    claim("[D30]     margin", er.loc["average of top 3", "diff"], "0.0322")
    claim("[D30]       lower end", er.loc["average of top 3", "lo"], "0.0274")
    claim("[D30]       upper end", er.loc["average of top 3", "hi"], "0.0366")
    claim("[D30]   guides in their test file", er.loc[rwin, "n_test"], "11898")
    claim("[D30]   training rows the retune was fitted on", er.loc[rwin, "n_train"], "47591")
    claim("[D30] what the locus-grouped and random-row evaluations differ by (indicative)", float(er.loc[rwin, "rho"]) - float(ec.loc[win, "rho"]), "0.0201")
    claim("[D30]   eSpCas9-specific tuning on their test file, against FACER as shipped there (0.7842)", float(er.loc[rwin, "rho"]) - 0.7842, "0.0282")
    # The matched baseline search (sgrna/tuning/tune_ecoli.py --cohort base): the 20-mer alone, searched on plan 1's DEV genes
    # and read on the same 1,204 sealed CONFIRM genes as the full cohort, so the two CONFIRM files are a matched pair and family
    # A's increment can be read with each arm at its own best settings instead of both at the champion's.
    bc = pd.read_csv(OUT / "tune_base_confirm.csv").set_index("arm")
    fc = pd.read_csv(OUT / "tune_confirm.csv").set_index("arm")
    bwin = next(a for a in bc.index if a.startswith("20-mer winner"))
    fwin = next(a for a in fc.index if a.startswith("tuned best"))
    claim("[D31] the 20-mer alone on the sealed genes: at the champion's settings", bc.loc["champion", "rho"], "0.5596")
    claim("[D31]   at the depth-6 anchor's", bc.loc["depth6", "rho"], "0.5575")
    claim("[D31]     over the champion", bc.loc["depth6", "d_vs_champion"], "-0.0021")
    claim("[D31]   at its own search's winner (b024)", bc.loc[bwin, "rho"], "0.5669")
    claim("[D31]     over the champion", bc.loc[bwin, "d_vs_champion"], "0.0073")
    claim("[D31]       lower end", bc.loc[bwin, "d_lo"], "0.0030")
    claim("[D31]       upper end", bc.loc[bwin, "d_hi"], "0.0118")
    claim("[D31]   at its top-3 average", bc.loc["average of top 3", "rho"], "0.5700")
    claim("[D31]     over the champion", bc.loc["average of top 3", "d_vs_champion"], "0.0105")
    claim("[D31]       lower end", bc.loc["average of top 3", "d_lo"], "0.0070")
    claim("[D31]       upper end", bc.loc["average of top 3", "d_hi"], "0.0139")
    claim("[D31] base + family A on the same genes: at the champion's settings", fc.loc["champion", "rho"], "0.7073")
    claim("[D31]   at its own search's winner (d099x)", fc.loc[fwin, "rho"], "0.7215")
    claim("[D31]     over the champion", fc.loc[fwin, "d_vs_champion"], "0.0143")
    claim("[D31]   so the searches are worth, flank arm against 20-mer arm", float(fc.loc[fwin, "d_vs_champion"]) - float(bc.loc[bwin, "d_vs_champion"]), "0.0070")
    claim("[D31] family A's increment, both arms at the champion's settings", float(fc.loc["champion", "rho"]) - float(bc.loc["champion", "rho"]), "0.1477")
    claim("[D31]   with each arm at its own search's best", float(fc.loc[fwin, "rho"]) - float(bc.loc[bwin, "rho"]), "0.1547")
    claim("[D31]   with each arm's aggregate (top-5 ensemble against top-3 average)", float(fc.loc["ensemble of top 5", "rho"]) - float(bc.loc["average of top 3", "rho"]), "0.1546")
    claim("[D31]   so the matched search widens the increment by", (float(fc.loc[fwin, "rho"]) - float(bc.loc[bwin, "rho"])) - (float(fc.loc["champion", "rho"]) - float(bc.loc["champion", "rho"])), "0.0070")
    # The whole-gene head-to-head on all three seeds (colab/crisprhal_gene_grouped_3seeds.py -> compare/gene_grouped3.py --run assemble).
    # Supersedes [D22]'s one-seed figures, which stay as this run's positive control: seed 41 must reproduce them within GPU noise.
    _g3all = pd.read_csv(OUT / "gene_grouped_vs_crisprhal.csv")
    g3 = _g3all[_g3all.seeds == 3].set_index(["model", "against"])
    h3 = pd.read_csv(OUT / "crisprhal_gene_grouped_3seeds.csv")
    h1 = pd.read_csv(OUT / "crisprhal_gene_grouped_fcolab_b1024.csv")
    d3 = g3.loc[("FACER default", "crisprHAL 2")]; t3 = g3.loc[("FACER tuned", "crisprHAL 2")]
    claim("[D32] whole-gene folds, three seeds: crisprHAL 2 at its published settings", d3.crisprhal_mean, "0.6933")
    claim("[D32]   sd over the 15 folds", d3.crisprhal_sd, "0.0114")
    claim("[D32]   folds", d3.n_folds, "15")
    claim("[D32]   FACER default on the same folds", d3["mean"], "0.7074")
    claim("[D32]     sd", d3["sd"], "0.0088")
    claim("[D32]     lead", d3.lead_mean, "0.0140")
    claim("[D32]       sd of the lead", d3.lead_sd, "0.0078")
    claim("[D32]       folds ahead", d3.folds_ahead, "15")
    claim("[D32]   FACER tuned on the same folds", t3["mean"], "0.7236")
    claim("[D32]     sd", t3["sd"], "0.0079")
    claim("[D32]     lead", t3.lead_mean, "0.0303")
    claim("[D32]       sd of the lead", t3.lead_sd, "0.0074")
    claim("[D32]       folds ahead", t3.folds_ahead, "15")
    claim("[D32] positive control: seed 41 of the three-seed run against the stored one-seed run",
          float(h3[h3.seed == 41].spearman.mean()) - float(h1[h1.model == "crisprHAL 2"].spearman.mean()), "0.0003")
    claim("[D32]   largest per-fold difference between them",
          float(max(abs(float(h3[(h3.seed == 41) & (h3.fold == f)].spearman.iloc[0]) -
                        float(h1[(h1.model == "crisprHAL 2") & (h1.fold == f)].spearman.iloc[0])) for f in range(5))), "0.0019")

    # ---------------------------------------------------------------------------------------------------- the selector, through the shipped model
    from .hooks import selector_gain_ci, selector_paired
    sm = pd.read_csv(R / "selector_model.csv")
    s1 = selector_paired(sm, 1, "model")
    s2 = selector_paired(sm, 2, "model")
    BASE_CELL, HYBRID = "xgb-lr0.05-sub0.8", "var2000-xgb"
    xgbc = [c for c in s1.index if c.startswith("xgb-")]
    claim("[D33] selector grid, model arm: cells scored", len(s1), "25")
    claim("[D33]   of them learning rate x row subsample", len(xgbc), "16")
    claim("[D33] stage 1 (5 folds, seed 41): the best learning rate / subsample cell", s1.loc[xgbc, "gain"].max(), "0.0011")
    claim("[D33]   the worst of them", s1.loc[xgbc, "gain"].min(), "-0.0017")
    claim("[D33]   the span of the 16 cells", s1.loc[xgbc, "gain"].max() - s1.loc[xgbc, "gain"].min(), "0.0028")
    claim("[D33]   columns the baseline selector gives any gain, of 6,517", s1.loc[BASE_CELL, "nonzero"], "887")
    claim("[D33]   a random 450 of those columns", s1.loc["random", "gain"], "-0.0917")
    claim("[D33]   the column variance alone (label-free)", s1.loc["variance", "gain"], "-0.0049")
    claim("[D33]   the absolute Spearman of each column with the label", s1.loc["spearman", "gain"], "-0.0229")
    claim("[D33]   extremely randomised trees", s1.loc["extratrees-t100", "gain"], "-0.0015")
    claim("[D33]     their ranking time, s", s1.loc["extratrees-t100", "select_s"], "14.4")
    claim("[D33] stage 2 (15 folds, seeds 42-44): the best learning rate / subsample cell falls to", s2.loc["xgb-lr0.05-sub1", "gain"], "-0.0007")
    claim("[D33]     lower end", selector_gain_ci(s2.loc["xgb-lr0.05-sub1", "diffs"])[0], "-0.0015")
    claim("[D33]     upper end", selector_gain_ci(s2.loc["xgb-lr0.05-sub1", "diffs"])[1], "0.0000")
    for cell, g, lo, hi, up in (("lightgbm-t300", "-0.0023", "-0.0032", "-0.0014", "2"),
                                ("lightgbm-t100", "-0.0040", "-0.0049", "-0.0030", "0"),
                                (HYBRID, "0.0003", "-0.0006", "0.0013", "9")):
        claim(f"[D33]   {cell}", s2.loc[cell, "gain"], g)
        claim(f"[D33]     lower end", selector_gain_ci(s2.loc[cell, "diffs"])[0], lo)
        claim(f"[D33]     upper end", selector_gain_ci(s2.loc[cell, "diffs"])[1], hi)
        claim(f"[D33]     folds ahead of 15", s2.loc[cell, "up"], up)
    claim("[D33]   the baseline fold: ranking, s", s2.loc[BASE_CELL, "select_s"], "6.8")
    claim("[D33]     fitting, s", s2.loc[BASE_CELL, "fit_s"], "10.1")
    claim("[D33]     the whole fold, s", s2.loc[BASE_CELL, "select_s"] + s2.loc[BASE_CELL, "fit_s"], "16.9")
    claim("[D33]   the variance pre-filter is cheaper by a factor of",
          s2.loc[BASE_CELL, "select_s"] / s2.loc[HYBRID, "select_s"], "2.8")
    claim("[D33]   the champion's fold spent ranking, share (the earlier measurement's setting)",
          (lambda m: float(m.loc["xgboost gain, 300 trees (current)", "select_s"] /
                           (m.loc["xgboost gain, 300 trees (current)", "select_s"] + m.loc["xgboost gain, 300 trees (current)", "fit_s"])))(
              pd.read_csv(R / "selector_comparison.csv").groupby("selector")[["select_s", "fit_s"]].mean()), "0.90")
    sc = pd.read_csv(R / "selector_model_confirm.csv").set_index("arm")
    claim("[D33] CONFIRM genes: the variance pre-filter against the baseline selector", sc.loc[HYBRID, "d_vs_baseline"], "-0.0001")
    claim("[D33]     lower end", sc.loc[HYBRID, "d_lo"], "-0.0019")
    claim("[D33]     upper end", sc.loc[HYBRID, "d_hi"], "0.0018")
    claim("[D33] positive control: the baseline cell against the stored depth-grid cell, stage 1 seed 41",
          s1.loc[BASE_CELL, "rho"] - float(selector_paired(pd.read_csv(R / "selector_grid.csv"), 1, "depth").loc["d4t300", "rho"]), "0.0000")
    claim("[D33] positive control: the baseline arm on CONFIRM against the stored headline",
          float(sc.loc[BASE_CELL, "rho"]) - float(pd.read_csv(R / "tune_confirm.csv").set_index("arm").loc["d099x", "rho"]), "0.0000")


# ---------------------------------------------------------------------------------------------------------------------------
if __name__ == "__main__":
    from .standalone import run_alone
    run_alone(run, "paper")
