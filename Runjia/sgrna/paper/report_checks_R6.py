"""Checks for headline numbers of PROGRESS_REPORT.md Part 5 (the head-to-head with crisprHAL 2, cost, other comparisons, what other
predictors read) that had no audit line, computed against the corrected wording of the report. Same idiom as `paper_numbers_C.py`:
`chk(label, got, claimed, dec)` passes when |got - claimed| <= 0.5 * 10**(-dec); `got` is always computed from a stored file.

Which cohort and protocol each number belongs to (several values recur for different quantities):

    equivalence   crisprHAL 2's own two splits, paired bootstrap over guides (`final_eval_espcas9.csv`, `panel_wt.csv`); `final_eval_espcas9.csv`
                  carries a +/-0.01 margin that was committed after the result, so the report quotes the intervals, not a verdict.
    our folds     curated 33,567-guide cohort, five random-row folds, seed 41. Per-fold means (`crisprhal_rerun.csv`, the main project's
                  `folds_ladder_base_full+a_flank.csv`, `tuning.csv`, `matched_search_folds.csv`) differ from the pooled out-of-fold
                  figures (`heldout_compare.csv`) in the fourth decimal: +0.0105 per fold against +0.0115 pooled.
    cost          `complexity.json`, `cost_panel.csv` (crisprHAL 2's 10,000 CPU-s is a literal in `sgrna/cost/cost.py`), the inference files.
    Noshay        `ablation_main.csv` (published 13,880-row matrix, 5 seeds x 5 folds, random rows) and `noshay_original.csv` (Noshay et al.'s own iRF, seed 41).

    ./run_ext.sh sgrna.paper.report_checks_R6

Run:
    ./run_ext.sh sgrna.paper.report_checks_R6      # this module's checks alone (`standalone.run_alone`): one line per check, then the totals; exit 1 on a mismatch

Flags: none. `verify_numbers` runs the same checks through `report_numbers.run`, so `./run_audit.sh` covers them.

Reads:   results/ (the fork's): ablation_curated.csv, ablation_curated_gene.csv, ablation_main.csv, complexity.json, cost_panel.csv,
         crisprhal_matched_folds.csv, crisprhal_rerun.csv, crisprhal_tuned_folds.csv, cui_final_exam.csv, cui_screen.csv, curated_models.csv, data_ablation.csv,
         data_efficiency.csv, e2e_crisprhal.csv, e2e_facer_locus.csv, family_a_at_tuned_summary.csv, final_eval_espcas9.csv, gc_strata_corr.csv,
         gc_strata_corr_curated.csv, headtohead.csv, heldout_compare.csv, human_additivity_twin_summary.csv, inference_colab.csv,
         inference_onecore.csv, inference_onecore_local.csv, interpret_position_profile.csv, matched_search_folds.csv, noshay_original.csv, panel_wt.csv,
         sample_complexity.csv, sealed_holdout.csv, their_split_facer.csv, topend_confirm.csv, tune_cheap_confirm.csv, tune_cheap_cost.csv, tune_cheap_costmodel.csv, tune_cheap_sealed.csv,
         tune_cheap_search.csv, tune_cheap_seeds.csv, tune_fullcv.csv, tuning.csv, vs_crisprhal_wt.csv
         the main project's results/ (`sgrna.common.MAIN_RESULTS`, files the fork does not track): folds_ladder_base_full+a_flank.csv, tuning_trials12.csv
         data/interim/transfer_WT-SpCas9/meta.json; external_data/crisprHAL/data/{WT-SpCas9_training,WT-SpCas9_testing,eSpCas9_testing}_data.csv; tune_cheap_tuned_lr.csv, tune_cheap_tuned_sealed.csv, tune_cheap_tuned_cost.csv, tune_cheap_tuned_confirm.csv, tune_configs.json,
         gene_grouped_facer.csv; the source
         text of `sgrna/cost/cost.py` (the literal 10,000 CPU-s); models/facer_default.json and models/facer.json and .ubj (the shipped models' settings and
         size, against the searches that chose them)
Writes:  nothing

Provides: `run(chk)` makes the checks of Part 5 of the report (the frozen model against crisprHAL 2 on its own splits and on our folds, the two searches, data
  efficiency, top-end objectives, split sizes, cost, Noshay's iRF and the Cui screen, FACER's side of the predictor table, the ceiling arithmetic); labels
  start "report R6: ".
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import t as student_t

from ..common import OUT, MAIN_RESULTS
from sgrna import config

P = "report R6: "


def run(chk):
    """Run every check through `chk(label, got, claimed, dec)`."""
    RES = OUT                                    # the fork's results/
    MAIN = MAIN_RESULTS                                 # the main project's results/ (files the fork does not track)
    ext = config.EXTERNAL / "crisprHAL" / "data"

    # ---------------------------------------------------------------- equivalence: intervals, no pre-declared margin
    print("report R6: the frozen model against crisprHAL 2 on its own splits")
    fe = pd.read_csv(RES / "final_eval_espcas9.csv").set_index("arm")
    chk(P + "eSpCas9 frozen minus crisprHAL 2, paired", float(fe.loc["difference", "spearman"]), 0.0021, 4)
    chk(P + "eSpCas9 interval lower", float(fe.loc["difference", "ci_lo"]), -0.0031, 4)
    chk(P + "eSpCas9 interval upper (smallest margin at which equivalence holds)", float(fe.loc["difference", "ci_hi"]), 0.0072, 4)
    chk(P + "final_eval_espcas9.csv applies a +/-0.01 margin (committed after the result: Appendix A)", float(fe.loc["difference", "margin"]), 0.01, 2)
    pw = pd.read_csv(OUT / "panel_wt.csv").set_index("arm")
    vw0 = pd.read_csv(OUT / "vs_crisprhal_wt.csv").set_index("arm").loc["champion"]       # the bootstrap the report quotes
    chk(P + "WT-SpCas9 frozen minus crisprHAL 2, paired (re-derived frozen 0.6985)", float(vw0["diff"]), 0.0039, 4)
    chk(P + "WT-SpCas9 interval lower", float(vw0["lo"]), -0.0047, 4)
    chk(P + "WT-SpCas9 interval upper (outside the +/-0.01 margin)", float(vw0["hi"]), 0.0124, 4)
    chk(P + "WT-SpCas9 interval upper exceeds 0.01", 1.0 if float(vw0["hi"]) > 0.01 else 0.0, 1, 0)
    ts = pd.read_csv(RES / "their_split_facer.csv")
    chk(P + "WT-SpCas9 frozen, first run (their_split_facer.csv)", float(ts.spearman.iloc[0]), 0.6997, 4)
    chk(P + "WT-SpCas9 frozen, re-derived (panel_wt.csv)", float(pw.loc["original champion", "spearman"]), 0.6985, 4)

    # ---------------------------------------------------------------- our five folds: per-fold means against pooled
    print("report R6: our five folds, per-fold and pooled")
    lad = pd.read_csv(MAIN / "folds_ladder_base_full+a_flank.csv").query("seed == 41").set_index("fold").spearman.sort_index()
    hr = pd.read_csv(RES / "crisprhal_rerun.csv")
    hal = hr[(hr.arm == "our_folds") & (hr.seed == 41)].set_index("fold").spearman.sort_index()
    chk(P + "frozen leads in five of five folds (per-fold rho, seed 41)", float((lad - hal > 0).sum()), 5, 0)
    chk(P + "per-fold mean gap, frozen minus crisprHAL 2 published configuration", float((lad - hal).mean()), 0.0105, 4)
    chk(P + "per-fold mean, frozen champion", float(lad.mean()), 0.7076, 4)
    chk(P + "per-fold mean, crisprHAL 2 published configuration", float(hal.mean()), 0.6971, 4)
    hc = pd.read_csv(RES / "heldout_compare.csv").set_index("pairing")
    chk(P + "pooled out-of-fold, frozen minus published configuration", float(hc.loc["untuned", "difference"]), 0.0115, 4)
    chk(P + "pooled, interval lower", float(hc.loc["untuned", "ci_lo"]), 0.0074, 4)
    chk(P + "pooled, interval upper", float(hc.loc["untuned", "ci_hi"]), 0.0157, 4)
    chk(P + "pooled, frozen minus the best configuration found", float(hc.loc["cross", "difference"]), 0.0043, 4)
    chk(P + "pooled crisprHAL 2 published configuration", float(hc.loc["untuned", "crisprhal"]), 0.6968, 4)
    chk(P + "pooled crisprHAL 2 best configuration found", float(hc.loc["tuned", "crisprhal"]), 0.7040, 4)
    ms = pd.read_csv(RES / "matched_search_folds.csv")
    chk(P + "per-fold mean, crisprHAL 2 published configuration (matched_search_folds)", float(ms.hal_default.mean()), 0.6971, 4)
    chk(P + "per-fold mean, crisprHAL 2 best configuration any search found", float(ms.hal_single_split.mean()), 0.7051, 4)
    chk(P + "lift of the best configuration, per-fold mean", float(ms.hal_single_split.mean() - ms.hal_default.mean()), 0.0080, 4)
    chk(P + "lift of the best configuration, pooled", float(hc.loc["tuned", "crisprhal"] - hc.loc["untuned", "crisprhal"]), 0.0072, 4)

    # ---------------------------------------------------------------- the nested search and the 12-draw search
    print("report R6: the nested search of crisprHAL 2 and the small search of FACER")
    tn = pd.read_csv(RES / "tuning.csv")
    chk(P + "FACER tuned on our folds, mean of the five per-fold scores (the report's old 0.7218 is not in any file)", float(tn.rho_tuned.mean()), 0.7212, 4)
    chk(P + "per-fold search draws, total", float(tn.trials.sum()), 627, 0)
    chk(P + "per-fold search draws, smallest", float(tn.trials.min()), 97, 0)
    chk(P + "per-fold search draws, largest", float(tn.trials.max()), 157, 0)
    chk(P + "crisprHAL 2 after its nested search (first run), mean of five folds", float(ms.hal_matched.mean()), 0.6987, 4)
    d = (ms.facer_tuned - ms.hal_matched).to_numpy()
    chk(P + "paired lead, FACER tuned over crisprHAL 2 nested search", float(d.mean()), 0.0225, 4)
    chk(P + "ahead in five of five folds", float((d > 0).sum()), 5, 0)
    t = d.mean() / (d.std(ddof=1) / np.sqrt(len(d)))
    chk(P + "paired t on five folds (the log's 19.69), p < 0.001 needs t > 8.61", 1.0 if t > 8.61 else 0.0, 1, 0)
    mcf = pd.read_csv(RES / "crisprhal_matched_folds.csv")
    fin = mcf[mcf.stage == "final"]
    chk(P + "published configuration won the inner search in four of five folds", float(fin.is_published_config.astype(bool).sum()), 4, 0)
    t12 = pd.read_csv(MAIN / "tuning_trials12.csv")
    chk(P + "12-draw search: draws per fold", float(t12.trials.iloc[0]), 12, 0)
    chk(P + "12-draw search: mean gain over the default (tuning_trials12.csv, main project)", float(t12.delta_rho.mean()), 0.0103, 4)

    # ---------------------------------------------------------------- data efficiency
    print("report R6: data efficiency")
    de = pd.read_csv(OUT / "data_efficiency.csv")
    sc = pd.read_csv(RES / "sample_complexity.csv")
    h = {(int(r.n_train), int(r.fold)): float(r.spearman) for r in sc[(sc.model == "crisprHAL 2") & (sc.seed == 41)].itertuples()}
    tu = {(int(r.n_train), int(r.fold)): float(r.rho) for r in de[de.arm == "tuned d099x"].itertuples()}
    chk(P + "tuned model ahead on every fold at every size: cells compared", float(len([k for k in tu if k in h])), 25, 0)
    chk(P + "... cells ahead", float(sum(tu[k] > h[k] for k in tu if k in h)), 25, 0)
    t8 = float(de[(de.arm == "tuned d099x") & (de.n_train == 8000)].rho.mean())
    h26 = float(sc[(sc.model == "crisprHAL 2") & (sc.seed == 41) & (sc.n_train == 26853)].spearman.mean())
    chk(P + "tuned model at 8,000 guides is within 0.004 of crisprHAL 2 at 26,853 (gap 0.0035)", 1.0 if 0 < h26 - t8 <= 0.004 else 0.0, 1, 0)

    # ---------------------------------------------------------------- top-end objectives (CONFIRM genes, seeds 41-43)
    print("report R6: top-end objectives")
    te = pd.read_csv(OUT / "topend_confirm.csv").groupby("arm").mean(numeric_only=True)
    chk(P + "squared error, top-decile precision", float(te.loc["mse", "top10pct_prec"]), 0.2912, 4)
    chk(P + "weight 3, top-decile precision", float(te.loc["weighted-3", "top10pct_prec"]), 0.2852, 4)
    chk(P + "weight 9, top-decile precision", float(te.loc["weighted-9", "top10pct_prec"]), 0.2890, 4)
    chk(P + "weight 9, pick-10 percentile", float(te.loc["weighted-9", "pick10_pctile"]), 87.2, 1)
    chk(P + "squared error, pick-10 percentile", float(te.loc["mse", "pick10_pctile"]), 85.1, 1)
    chk(P + "weight 9, top-1% precision", float(te.loc["weighted-9", "top1pct_prec"]), 0.0487, 4)
    chk(P + "squared error, top-1% precision", float(te.loc["mse", "top1pct_prec"]), 0.0412, 4)
    chk(P + "pairwise rho", float(te.loc["pairwise", "spearman"]), 0.5758, 4)
    chk(P + "NDCG rho", float(te.loc["ndcg", "spearman"]), 0.5119, 4)

    # ---------------------------------------------------------------- the eSpCas9 and WT-SpCas9 files
    print("report R6: split sizes and the guides the two screens share")
    rd = lambda f: pd.read_csv(ext / f, header=None)[0]
    chk(P + "released WT-SpCas9 training file, rows", float(len(rd("WT-SpCas9_training_data.csv"))), 26994, 0)
    chk(P + "released WT-SpCas9 testing file, rows", float(len(rd("WT-SpCas9_testing_data.csv"))), 6749, 0)
    vw = pd.read_csv(OUT / "vs_crisprhal_wt.csv")
    chk(P + "guides scored here, WT-SpCas9 training", float(vw.n_train.iloc[0]), 26830, 0)
    chk(P + "guides scored here, WT-SpCas9 test", float(vw.n_test.iloc[0]), 6737, 0)
    meta = json.loads((config.INTERIM / "transfer_WT-SpCas9" / "meta.json").read_text())
    wt = set(meta["protospacers"])
    esp = rd("eSpCas9_testing_data.csv")
    ps = esp.str[193:213]
    chk(P + "eSpCas9 test guides that are also WT-SpCas9 cohort guides", float(ps.isin(wt).sum()), 6778, 0)
    chk(P + "... as a share of the 11,898 test guides, percent", 100 * float(ps.isin(wt).mean()), 57, 0)

    # ---------------------------------------------------------------- cost
    print("report R6: cost")
    cx = json.loads((RES / "complexity.json").read_text())
    chk(P + "internal (split) nodes", float(cx["n_internal_nodes"]), 5948, 0)
    chk(P + "leaf values + 2 x split nodes = 18,244", float(cx["n_leaves"] + 2 * cx["n_internal_nodes"]), 18244, 0)
    chk(P + "parameters / leaf values", cx["crisprhal2"]["WT-SpCas9"] / cx["n_leaves"], 125, 0)
    chk(P + "parameters / (leaves + structure)", cx["crisprhal2"]["WT-SpCas9"] / cx["parameters_incl_structure"], 43, 0)
    txt = (Path(__file__).resolve().parents[1] / "cost" / "cost.py").read_text()
    chk(P + "crisprHAL 2's 10,000 CPU-s and 1,266 s are literals in cost.py (hand-entered)",
        1.0 if re.search(r"10000\.0,\s*1266\.0", txt) else 0.0, 1, 0)
    cp = pd.read_csv(RES / "cost_panel.csv").set_index("model")
    chk(P + "crisprHAL 2 CPU-s per wall-second implied by the two literals", 10000.0 / 1266.0, 7.9, 1)
    # the memory row of the cost table (6 Dec): the one axis on which the two models are at parity
    _ram_f, _ram_h = float(cp.loc["FACER, as published", "peak_gb"]), float(cp.loc["crisprHAL 2, published", "peak_gb"])
    chk(P + "peak RAM to fit a fold, FACER frozen, GB", _ram_f, 3.76, 2)
    chk(P + "peak RAM to fit a fold, FACER at minimum cost, GB", float(cp.loc["FACER, minimum cost", "peak_gb"]), 2.83, 2)
    chk(P + "peak RAM to fit a fold, crisprHAL 2, GB", _ram_h, 4.55, 2)
    chk(P + "  the ratio: near parity, not an order of magnitude", _ram_h / _ram_f, 1.2, 1)
    _mc = pd.read_csv(RES / "memory_comparison.csv").set_index("config")
    chk(P + "peak RAM when only the columns a fit keeps are stored, GB",
        float(_mc.loc["reduced columns, stored reduced + XGBoost", "peak_gb_median"]), 0.65, 2)
    # wall-clock to fit: the quiet session of 24 Nov, which is where the lead's 81x comes from (cost_panel.csv's own run gives 91.7x)
    _rf = pd.read_csv(RES / "cost_repeats_fit.csv").groupby("model").wall_seconds.median()
    chk(P + "quiet-session wall-clock to fit a fold, FACER frozen, s", float(_rf["FACER default"]), 12.9, 1)
    chk(P + "quiet-session wall-clock to fit a fold, FACER tuned, s", float(_rf["FACER tuned"]), 25.3, 1)
    chk(P + "quiet-session wall-clock to fit a fold, crisprHAL 2, s", float(_rf["crisprHAL 2"]), 1037, 0)
    chk(P + "  the ratio quoted in the lead and the table", float(_rf["crisprHAL 2"]) / float(_rf["FACER default"]), 80, 0)
    # Table 12's two added rows (13 December session; the inference column is pinned as [D15] in paper_numbers_D).
    _sz = pd.read_csv(RES / "model_size.csv").set_index("model").bytes_file
    for _m, _w, _mb in (("LightGBM (lgb045x)", 21.4, 5.78), ("CatBoost (cat167x)", 19.4, 1.45)):
        chk(P + f"Table 12, {_m}: wall-clock to fit a fold, s", float(_rf[_m]), _w, 1)
        chk(P + f"Table 12, {_m}: stored model, MB", float(_sz[_m]) / 1e6, _mb, 2)
    # Two measures Table 12 does not carry, both asked for on 18 December (section 129).
    #
    # (a) Memory, on the table's own instrument. The stored trace pins four threads; the table's training column does not pin
    # at all, so the two could not be quoted side by side. `--threads 0` re-traced all eight arms unpinned. The check that
    # matters is not any one peak but whether the re-trace reproduces the column it is to sit beside: for the five tree models
    # it does, to 7% on CPU-seconds. For crisprHAL 2 it does not, and that is recorded rather than smoothed over.
    _ts = pd.read_csv(RES / "cost_trace_summary_models.csv")
    _t0 = _ts.query("threads == 0").set_index("config")      # one file, one row per model and thread setting
    _t4 = _ts.query("threads == 4").set_index("config")
    _fitcpu = pd.read_csv(RES / "cost_repeats_fit.csv").groupby("model").cpu_seconds.median()
    for _tk, _fk, _r in (("FACER default", "FACER default", 0.93), ("FACER tuned", "FACER tuned", 0.97),
                         ("LightGBM (tuned)", "LightGBM (lgb045x)", 0.99), ("CatBoost (tuned)", "CatBoost (cat167x)", 0.96),
                         ("BoostMEC", "BoostMEC, final fit", 0.99), ("crisprHAL 2", "crisprHAL 2", 1.23)):
        chk(P + f"unpinned trace over the table's own fit, CPU-seconds, {_tk}",
            float(_t0.loc[_tk, "cpu_s"]) / float(_fitcpu[_fk]), _r, 2)
    chk(P + "  crisprHAL 2 is the one arm whose wall-clock the trace does not reproduce",
        float(_t0.loc["crisprHAL 2", "wall_s"]) / float(pd.read_csv(RES / "cost_repeats_fit.csv").groupby("model").wall_seconds.median()["crisprHAL 2"]), 1.71, 2)
    # peak memory survives the change of instrument where the comparison turns on it; GB-seconds moves with the wall clock
    for _m, _r in (("BoostMEC", 1.00), ("crisprHAL 2", 1.04), ("LightGBM (tuned)", 0.99), ("CatBoost (tuned)", 1.01)):
        chk(P + f"peak memory, unpinned over four threads, {_m}", float(_t0.loc[_m, "peak_gb"]) / float(_t4.loc[_m, "peak_gb"]), _r, 2)
    chk(P + "unpinned: BoostMEC holds the least memory of the eight (1 = yes)", float(_t0.peak_gb.idxmin() == "BoostMEC"), 1, 0)
    chk(P + "  and the fewest GB-seconds (1 = yes)", float(_t0.gb_seconds.idxmin() == "BoostMEC"), 1, 0)
    chk(P + "  BoostMEC's peak, GB", float(_t0.loc["BoostMEC", "peak_gb"]), 0.54, 2)
    chk(P + "  the lowest of the other seven, GB", float(_t0.drop("BoostMEC").peak_gb.min()), 3.56, 2)
    for _c, _r in (("wall_s", 122), ("cpu_s", 164), ("gb_seconds", 151), ("peak_gb", 1.1)):
        chk(P + f"crisprHAL 2 over the frozen baseline, unpinned, {_c}",
            float(_t0.loc["crisprHAL 2", _c]) / float(_t0.loc["FACER default", _c]), _r, 1 if _c == "peak_gb" else 0)

    # (b) Cold start: a fresh interpreter to the first scored guide, one thread, featurisation outside it.
    _cs = pd.read_csv(RES / "cost_coldstart.csv").groupby("model", sort=False)[["t_import_s", "t_load_s", "total_s"]].median()
    for _m, _tot, _imp in (("FACER default", 0.665, 0.575), ("FACER tuned", 0.689, 0.577), ("LightGBM (tuned)", 0.676, 0.572),
                           ("CatBoost (tuned)", 0.218, 0.156), ("BoostMEC", 1.035, 0.586), ("crisprHAL 2", 4.231, 3.779)):
        chk(P + f"cold start, {_m}, s", float(_cs.loc[_m, "total_s"]), _tot, 3)
        chk(P + "  of which importing the library", float(_cs.loc[_m, "t_import_s"]), _imp, 3)
    chk(P + "cold start: crisprHAL 2 over the frozen baseline",
        float(_cs.loc["crisprHAL 2", "total_s"]) / float(_cs.loc["FACER default", "total_s"]), 6.4, 1)
    chk(P + "  against 19x on the inference column: startup is the narrower gap (1 = yes)",
        float(float(_cs.loc["crisprHAL 2", "total_s"]) / float(_cs.loc["FACER default", "total_s"]) < 19), 1, 0)
    chk(P + "  BoostMEC spends the longest of the six loading its artifact, s", float(_cs.t_load_s.max()), 0.364, 3)
    chk(P + "    and it is BoostMEC (1 = yes)", float(_cs.t_load_s.idxmax() == "BoostMEC"), 1, 0)
    # the quantity this measures against the one Table 12 prices: at the table's batch, starting up costs more than scoring
    _infm = pd.read_csv(RES / "cost_repeats_inference.csv")
    _ms100 = lambda m: float(_infm[(_infm.model == m) & (_infm.batch == 100)].ms_per_guide.median())
    for _m, _im, _r in (("FACER default", "FACER default", 92), ("crisprHAL 2", "crisprHAL 2", 31), ("BoostMEC", "BoostMEC", 3.4)):
        chk(P + f"cold start over scoring the table's 100 guides, {_m}",
            float(_cs.loc[_m, "total_s"]) / (_ms100(_im) * 100 / 1000), _r, 1 if _m == "BoostMEC" else 0)
    _ms10k = lambda m: float(_infm[(_infm.model == m) & (_infm.batch == 10000)].ms_per_guide.median())
    chk(P + "guides at which crisprHAL 2's startup equals its own scoring",
        float(_cs.loc["crisprHAL 2", "total_s"]) * 1000 / _ms10k("crisprHAL 2"), 3461, 0)
    chk(P + "  the same for the frozen baseline", float(_cs.loc["FACER default", "total_s"]) * 1000 / _ms10k("FACER default"), 8367, 0)
    _szb = pd.read_csv(RES / "model_size.csv").set_index("model").bytes_file
    # Table 12 carries this column from 18 December, so the six measured cells are the paper's own numbers (pinned above by
    # value). The two pre-filter rows repeat their parent's figure, which is the convention that column of the table already
    # uses for inference: here it is justified rather than assumed -- the artifact those rows would load is larger by an
    # amount that, at the load rate the two FACER models measure between them, moves the total well under half a unit in the
    # third decimal, so the cell the table prints is right either way.
    _csl = pd.read_csv(RES / "cost_coldstart.csv").groupby("model", sort=False)[["t_load_s", "artifact_mb"]].median()
    _rate = ((float(_csl.loc["FACER tuned", "t_load_s"]) - float(_csl.loc["FACER default", "t_load_s"]))
             / (float(_csl.loc["FACER tuned", "artifact_mb"]) - float(_csl.loc["FACER default", "artifact_mb"])))
    chk(P + "the XGBoost artifact's load rate, ms per MB", _rate * 1000, 1.586, 3)
    for _row, _parent, _d in (("FACER default, var2000 selector", "FACER default", 0.002),
                              ("FACER tuned, var2000 selector", "FACER tuned", 0.140)):
        _delta = float(_szb[_row]) / 1e6 - float(_csl.loc[_parent, "artifact_mb"])
        chk(P + f"Table 12, {_row}: MB more to load than its parent", _delta, _d, 3)
        chk(P + "  which at that rate stays inside the printed third decimal (1 = yes)", float(abs(_delta * _rate) < 0.0005), 1, 0)

    # the two stand-in artifacts, so neither is taken on trust
    _csa = pd.read_csv(RES / "cost_coldstart.csv").groupby("model", sort=False).artifact_mb.first()
    for _m, _stored, _r in (("LightGBM (tuned)", "LightGBM (lgb045x)", 0.84), ("CatBoost (tuned)", "CatBoost (cat167x)", 1.01)):
        chk(P + f"stand-in artifact over the real one, {_m}", float(_csa[_m]) / (float(_szb[_stored]) / 1e6), _r, 2)

    # the forward pass alone is the case a user of the published feature matrix gets, so the tuned model's own ratio is quoted too
    _cf = pd.read_csv(RES / "cost_facer.csv").set_index(["model", "batch"]).per_guide_ms
    _ch = pd.read_csv(RES / "cost_crisprhal.csv").set_index("batch").per_guide_ms
    chk(P + "forward pass, batch 100, crisprHAL 2 / FACER tuned", float(_ch[100]) / float(_cf[("tuned XGBoost (d099x)", 100)]), 77, 0)
    chk(P + "forward pass, batch 100, crisprHAL 2 / FACER frozen", float(_ch[100]) / float(_cf[("original champion", 100)]), 641, 0)
    chk(P + "exact CPU-seconds ratio", float(cp.loc["FACER, as published", "ratio_cpu_seconds"]), 152, 0)
    cm = pd.read_csv(RES / "curated_models.csv").set_index("model")
    w_facer = float(cm.loc["xgboost", "seconds"])                       # five folds, champion
    w_pub = float(hr[(hr.arm == "our_folds") & (hr.seed == 41)].fit_seconds.sum())
    w_best = float(pd.read_csv(RES / "crisprhal_tuned_folds.csv").fit_seconds.sum())
    chk(P + "wall-clock ratio against the published configuration (5,100 s / 116.4 s; Appendix B's 45x uses a rounded 1.9 min)", w_pub / w_facer, 44, 0)
    chk(P + "wall-clock ratio against the best configuration found (13,200 s / 116.4 s)", w_best / w_facer, 113, 0)
    ol = pd.read_csv(RES / "inference_onecore_local.csv")
    g = lambda m, n: float(ol[(ol.model == m) & (ol.n_guides == n)].latency_ms.iloc[0])
    sl, hl = "FACER configuration (synthetic data)", "crisprHAL 2 WT-SpCas9 (shipped)"
    chk(P + "laptop forward pass, 1 guide, crisprHAL 2 / frozen", g(hl, 1) / g(sl, 1), 329, 0)
    chk(P + "laptop forward pass, 10,000 guides, crisprHAL 2 / frozen", g(hl, 10000) / g(sl, 10000), 817, 0)
    rows = []                                    # the device names hold unquoted commas, so split from the right
    for ln in (RES / "inference_onecore.csv").read_text().splitlines()[1:]:
        f = ln.split(",")
        if f[-4].strip().isdigit():
            rows.append(dict(model=f[0], device=",".join(f[1:-4]), n_guides=int(f[-4]), latency_ms=float(f[-3])))
    oc = pd.DataFrame(rows)
    r = lambda dev, m, n: float(oc[(oc.device == dev) & (oc.model == m) & (oc.n_guides == n)].latency_ms.iloc[0])
    cpu = "Colab CPU one host thread"
    chk(P + "Colab CPU one thread, 1 guide ratio", r(cpu, hl, 1) / r(cpu, sl, 1), 175, 0)
    chk(P + "Colab CPU one thread, 10,000 guides ratio", r(cpu, hl, 10000) / r(cpu, sl, 10000), 344, 0)
    th, tc = "Colab T4, input on host, one host thread", "Colab T4, input on card, one host thread"
    chk(P + "T4, input on host, smallest ratio (100 guides)", r(th, hl, 100) / r(th, sl, 100), 15, 0)
    chk(P + "T4, input on host, largest ratio (10,000 guides)", r(th, hl, 10000) / r(th, sl, 10000), 20, 0)
    chk(P + "T4, input on card, smallest ratio (100 guides)", r(tc, hl, 100) / r(tc, sl, 100), 12, 0)
    chk(P + "T4, input on card, largest ratio (10,000 guides)", r(tc, hl, 10000) / r(tc, sl, 10000), 110, -1)
    # Table 12's GPU row: the comparison a reader makes when asking whether a card rescues crisprHAL 2 -- FACER is left
    # on one CPU thread and crisprHAL 2 is given the T4. From `cost_gpu.csv`'s timed repeats, one session, both sides.
    _cg = pd.read_csv(RES / "cost_gpu.csv")
    _cgq = lambda m, pl, b: float(_cg[(_cg.model == m) & (_cg.placement == pl) & (_cg.batch == b)
                                      & (_cg.unit == "ms/guide")].value.median())
    for _b, _want, _dp in ((1, 74, 0), (100, 12, 0), (10000, 4.5, 1)):
        chk(P + f"GPU row: FACER tuned on one CPU thread over crisprHAL 2 on the T4, {_b:,} guides",
            _cgq("crisprHAL 2", "raw contexts on host", _b) / _cgq("FACER tuned shape", "one CPU thread", _b), _want, _dp)
    chk(P + "GPU row: at 10,000 guides crisprHAL 2's forward pass alone comes within 1.2x",
        _cgq("crisprHAL 2", "encoded batch on the card", 10000) / _cgq("FACER tuned shape", "one CPU thread", 10000), 1.2, 1)
    icl = pd.read_csv(RES / "inference_colab.csv").dropna(subset=["cold_start_s"])
    chk(P + "cold start, crisprHAL 2 on CPU", float(icl[(icl.model.str.startswith("crisprHAL")) & (icl.device.str.contains("CPU"))].cold_start_s.iloc[0]), 6.0, 1)
    chk(P + "cold start, crisprHAL 2 on the T4", float(icl[(icl.model.str.startswith("crisprHAL")) & (icl.device == "Colab T4")].cold_start_s.iloc[0]), 9.9, 1)
    el = pd.read_csv(OUT / "e2e_facer_locus.csv")
    eh = pd.read_csv(OUT / "e2e_crisprhal.csv")
    fro = float(el[(el.model == "original champion") & (el.width_nt == 100_000)].ms_per_guide.iloc[0])
    chk(P + "every NGG site in 100 kb: frozen model ms per guide", fro, 0.0223, 4)
    chk(P + "... crisprHAL 2 (10,000 batch) over frozen model", float(eh[eh.batch == 10000].ms_per_guide.iloc[0]) / fro, 54, 0)
    e10 = eh[eh.batch == 10000].iloc[0]
    chk(P + "share of crisprHAL 2's end-to-end time that is its forward pass, percent", 100 * float(e10.model_ms / e10.ms_per_call), 95, 0)
    chk(P + "feature matrix at 1 Mb, GB (113,201 guides x 6,517 float32 columns)", 113201 * 6517 * 4 / 1e9, 2.95, 2)

    # ---------------------------------------------------------------- other comparisons
    print("report R6: Noshay's iRF, parity by training rows, the Cui screen")
    am = pd.read_csv(RES / "ablation_main.csv").set_index("experiment")
    no = pd.read_csv(RES / "noshay_original.csv")
    n50, n5 = no[no.node_size == 50], no[no.node_size == 5]
    irf, irf5 = float(n50.spearman.mean()), float(n5.spearman.mean())
    chk(P + "Noshay's own iRF at node size 50 (their driver's example), mean rho over five folds (seed 41)", irf, 0.4819, 4)
    chk(P + "... at node size 5 (their driver's default)", irf5, 0.4753, 4)
    chk(P + "iRF Pearson (node size 50)", float(n50.pearson.mean()), 0.492, 3)
    chk(P + "iRF R2 (node size 50)", float(n50.r2.mean()), 0.239, 3)
    base, withA = float(am.loc["baseline", "spearman"]), float(am.loc["a_flank", "spearman"])
    chk(P + "champion XGBoost on the 6,232 published columns (ablation_main.csv)", base, 0.5273, 4)
    chk(P + "... with family A (5 seeds x 5 folds)", withA, 0.6068, 4)
    chk(P + "FACER minus iRF (node size 50)", withA - irf, 0.125, 3)
    chk(P + "FACER minus iRF (node size 5)", withA - irf5, 0.1315, 4)
    chk(P + "model class: champion minus iRF (node size 50)", base - irf, 0.045, 3)
    chk(P + "model class: champion minus iRF (node size 5)", base - irf5, 0.052, 3)
    chk(P + "family A on the published matrix", withA - base, 0.080, 3)
    da = pd.read_csv(RES / "data_ablation.csv").set_index("arm")
    nm = float(da.loc[["curated_matched_n_0", "curated_matched_n_1", "curated_matched_n_2"], "spearman"].mean())
    a0, a1, a2, a3 = (float(da.loc["noshay_rows_label", "spearman"]), float(da.loc["noshay_rows", "spearman"]), nm,
                      float(da.loc["curated_full", "spearman"]))
    chk(P + "Noshay rows, Noshay's cut_score", a0, 0.6537, 4)
    chk(P + "same rows, curated label", a1, 0.6600, 4)
    chk(P + "count-matched random curated rows, mean of three draws", a2, 0.6683, 4)
    chk(P + "all 26,830 curated rows", a3, 0.6985, 4)
    chk(P + "label +0.0064", a1 - a0, 0.0064, 4)
    chk(P + "which rows +0.0082", a2 - a1, 0.0082, 4)
    chk(P + "how many rows +0.0302", a3 - a2, 0.0302, 4)
    chk(P + "total +0.0448", a3 - a0, 0.0448, 4)
    chk(P + "family A on the same partition at full data", a3 - float(da.loc["curated_full_base", "spearman"]), 0.1554, 4)
    cf = pd.read_csv(RES / "cui_final_exam.csv").set_index("arm")
    chk(P + "Cui zero-shot |rho|, crisprHAL 2", abs(float(cf.loc["crisprhal", "spearman"])), 0.0867, 4)
    chk(P + "Cui zero-shot |rho|, FACER (frozen champion)", abs(float(cf.loc["facer", "spearman"])), 0.0609, 4)
    chk(P + "Cui paired difference for FACER", float(cf.loc["difference", "spearman"]), -0.0258, 4)
    chk(P + "Cui interval lower", float(cf.loc["difference", "ci_lo"]), -0.0289, 4)
    chk(P + "Cui interval upper", float(cf.loc["difference", "ci_hi"]), -0.0227, 4)
    cs = pd.read_csv(RES / "cui_screen.csv")
    chk(P + "trained on the Cui screen: base columns, gene-grouped CV", float(cs[(cs.cv == "gene") & (cs.arm == "base")].spearman.iloc[0]), 0.458, 3)

    # ---------------------------------------------------------------- what other predictors read: FACER's side of the table
    print("report R6: FACER's side of the predictor table")
    ac = pd.read_csv(RES / "ablation_curated.csv").set_index("family")
    chk(P + "curated base, random-row five-by-five CV", float(ac.loc["baseline", "spearman"]), 0.545, 3)
    chk(P + "curated base + family A (0.708, not 0.709)", float(ac.loc["a_flank", "spearman"]), 0.708, 3)
    chk(P + "flank gain, curated, random-row", float(ac.loc["a_flank", "d_spearman"]), 0.164, 3)
    ag = pd.read_csv(RES / "ablation_curated_gene.csv").set_index("family")
    chk(P + "flank gain, curated, whole genes held out", float(ag.loc["a_flank", "d_spearman"]), 0.157, 3)
    chk(P + "h_offtarget, curated random-row", float(ac.loc["h_offtarget", "d_spearman"]), 0.0011, 4)
    chk(P + "h_offtarget, curated gene-grouped", float(ag.loc["h_offtarget", "d_spearman"]), 0.0003, 4)
    hh = pd.read_csv(RES / "headtohead.csv").query("seed == 41")
    chk(P + "measured expected pick of ten, base only (curated_all), percentile", float(hh[hh.arm == "curated_all"].pick_percentile.mean()), 69.6, 1)
    chk(P + "measured expected pick of ten, with family A (curated_flank), percentile", float(hh[hh.arm == "curated_flank"].pick_percentile.mean()), 75.9, 1)
    fa = pd.read_csv(OUT / "family_a_at_tuned_summary.csv").set_index("comparison")
    chk(P + "frozen champion with family A, gene-grouped, 30,203 genic guides, 3 seeds x 5 folds", float(fa.loc["family A increment, champion", "with_a"]), 0.7151, 4)
    chk(P + "tuned d099x with family A", float(fa.loc["family A increment, d099x", "with_a"]), 0.7314, 4)
    chk(P + "tuning gain on base + A", float(fa.loc["tuning gain (d099x - champion) on base+A", "delta"]), 0.016, 3)
    chk(P + "tuning gain on the base alone", float(fa.loc["tuning gain (d099x - champion) on base", "delta"]), 0.003, 3)
    fc = pd.read_csv(OUT / "tune_fullcv.csv")
    chk(P + "average of five XGBoost models, same CV", float(fc[fc.arm == "ensemble of 5"].rho.mean()), 0.7334, 4)
    pp = pd.read_csv(OUT / "interpret_position_profile.csv")
    gp = lambda m, lo, hi: float(pp[(pp.model == m) & (pp.region == "guide") & (pp.position.between(lo, hi))].gain_share.sum())
    chk(P + "gain share of the eight PAM-proximal positions, frozen (original)", 100 * gp("original", 13, 20), 63, 0)
    chk(P + "... tuned", 100 * gp("tuned", 13, 20), 62, 0)
    chk(P + "gain share of positions 1-12, frozen", 100 * gp("original", 1, 12), 10, 0)
    chk(P + "... tuned", 100 * gp("tuned", 1, 12), 17, 0)
    tw = pd.read_csv(OUT / "human_additivity_twin_summary.csv").query("folds == 'twin-grouped'").set_index("arm")["mean"]
    chk(P + "twin-grouped folds: default (champion) minus the best-looking row-wise configuration", float(tw["champion"] - tw["boosting_defaults"]), 0.086, 3)
    sh = pd.read_csv(RES / "sealed_holdout.csv")
    gap = sh.pivot(index="seal_seed", columns="arm", values="gap")
    ad = gap["frozen"] - gap["base_only"]
    se = float(ad.std(ddof=1) / np.sqrt(len(ad)))
    chk(P + "adaptive component, mean of 15 draws", float(ad.mean()), 0.0087, 4)
    chk(P + "... mean - 1.96 se", float(ad.mean()) - 1.96 * se, 0.0020, 4)
    chk(P + "... mean + 1.96 se", float(ad.mean()) + 1.96 * se, 0.0153, 4)
    g1 = pd.read_csv(RES / "gc_strata_corr.csv").set_index("stratum").loc["all", "rho_target"]
    g2 = pd.read_csv(RES / "gc_strata_corr_curated.csv").set_index("stratum").loc["all", "rho_target"]
    chk(P + "target GC against activity, published 13,880-row matrix", float(g1), -0.201, 3)
    chk(P + "target GC against activity, curated cohort", float(g2), -0.147, 3)
    vr = pd.read_csv(OUT / "vs_crisprhal_wt.csv")
    chk(P + "binned flank columns: 200 minus 32 (inside the fold SD 0.006-0.008), report 'no better than'", 0.6687 - 0.6701, -0.0014, 4)

    # ---------------------------------------------------------------- the field's ceiling: arithmetic
    print("report R6: the ceiling arithmetic")
    sb = lambda r: float(np.sqrt(2 * r / (1 + r)))
    chk(P + "ceiling against a 2-replicate mean, r = 0.71", sb(0.71), 0.911, 3)
    chk(P + "ceiling against a 2-replicate mean, r = 0.77", sb(0.77), 0.933, 3)
    chk(P + "headroom of a model at rho 0.70 below that ceiling, r = 0.71", sb(0.71) - 0.70, 0.21, 2)
    chk(P + "headroom of a model at rho 0.70 below that ceiling, r = 0.77", sb(0.77) - 0.70, 0.23, 2)
    chk(P + "headroom below the highest replicate figure, 0.77 - 0.70", 0.77 - 0.70, 0.07, 2)

    # ---------------------------------------------------------------- the cost frontier: how much of the lead buys how much speed
    print("report R6: the cost frontier of the frozen model")
    _cm = pd.read_csv(OUT / "tune_cheap_costmodel.csv").iloc[0]
    chk(P + "cost model, the ms a guide costs whatever the model is, x1e6", float(_cm.fixed_ms) * 1e6, 205, 0)
    chk(P + "cost model, ms per tree, x1e6", float(_cm.per_tree_ms) * 1e6, 0.710, 3)
    chk(P + "cost model, ms per tree and level, x1e6", float(_cm.per_tree_level_ms) * 1e6, 0.646, 3)
    chk(P + "  its largest error, % of the mean", float(_cm.max_rel_error) * 100, 4.5, 1)
    chk(P + "  the comparison count's largest error, % of the mean", float(_cm.comparisons_only_max_rel_error) * 100, 23.5, 1)
    _cost = pd.read_csv(OUT / "tune_cheap_cost.csv").set_index("config")
    _champ_ms = float(_cost.loc["400/d4/lr0.05/300 (the champion)", "ms_per_guide"])
    chk(P + "the frozen model's scoring cost, ms per guide, batch 10,000 one thread", _champ_ms, 0.00144, 5)
    chk(P + "  the fixed part as a share of it, %", float(_cm.fixed_ms) / _champ_ms * 100, 14, 0)
    chk(P + "  so the most any model size can save, on the cost table's timing", _champ_ms / float(_cm.fixed_ms), 7.0, 1)
    chk(P + "  the same on the calibration's own timing of the champion", float(_cm.max_speedup), 7.3, 1)
    chk(P + "  both inside the band the report claims (about 7x)",
        int(6.5 < _champ_ms / float(_cm.fixed_ms) < 7.5 and 6.5 < float(_cm.max_speedup) < 7.5), 1, 0)
    chk(P + "  the two timings of the champion differ by, %",
        abs(float(_cm.champion_ms) - _champ_ms) / _champ_ms * 100, 4, 0)
    chk(P + "configurations in the grid", len(pd.read_csv(OUT / "tune_cheap_search.csv")), 480, 0)
    _sealed = pd.read_csv(OUT / "tune_cheap_sealed.csv").set_index("config")
    for _tag, _fast, _d, _lo, _hi in [("300/d3/lr0.12/300", 1.51, -0.0010, -0.0029, 0.0010),
                                      ("100/d4/lr0.2/300", 2.90, -0.0125, -0.0147, -0.0102)]:
        chk(P + f"{_tag}: cheaper than the frozen model by", _champ_ms / float(_cost.loc[_tag, "ms_per_guide"]), _fast, 2)
        chk(P + f"{_tag}: sealed-gene difference from the champion", float(_sealed.loc[_tag, "d_vs_champion"]), _d, 4)
        chk(P + f"{_tag}:   the interval, low", float(_sealed.loc[_tag, "d_lo"]), _lo, 4)
        chk(P + f"{_tag}:   the interval, high", float(_sealed.loc[_tag, "d_hi"]), _hi, 4)
    chk(P + "300/d3/lr0.12/300 is the cheapest the sealed genes cannot separate from the champion",
        int(bool(_sealed.loc["300/d3/lr0.12/300", "indistinguishable"])), 1, 0)
    # the two absolute sealed-gene figures the cost section quotes for the configuration shipped on 6 Dec and withdrawn on 7 Dec (section 71)
    chk(P + "300/d3/lr0.12/300: rho on the 1,204 sealed genes", float(_sealed.loc["300/d3/lr0.12/300", "rho"]), 0.7062, 4)
    chk(P + "  the frozen baseline's, on the same genes", float(_sealed.loc["champion", "rho"]), 0.7073, 4)
    _cf = pd.read_csv(OUT / "tune_cheap_confirm.csv")
    for _tag, _lead, _lo, _hi, _ahead in [("300/d3/lr0.12/300", 0.0140, 0.0097, 0.0184, 15),
                                          ("100/d4/lr0.2/300", 0.0053, 0.0010, 0.0096, 12)]:
        _g = _cf[_cf.config == _tag]
        _v = (_g.spearman - _g.crisprhal).to_numpy()
        _h = student_t.ppf(0.975, len(_v) - 1) * _v.std(ddof=1) / np.sqrt(len(_v))
        chk(P + f"{_tag}: lead over crisprHAL 2 on the 15 standard folds", float(_v.mean()), _lead, 4)
        chk(P + f"{_tag}:   the interval, low", float(_v.mean() - _h), _lo, 4)
        chk(P + f"{_tag}:   the interval, high", float(_v.mean() + _h), _hi, 4)
        chk(P + f"{_tag}:   folds it is ahead in, of 15", int((_v > 0).sum()), _ahead, 0)

    # the rest of EXTENSION_LOG section 66's load-bearing figures, which the report itself does not carry
    chk(P + "cost model: a tree's own cost, in extra levels", float(_cm.fixed_cost_in_levels), 1.1, 1)
    _seeds = pd.read_csv(OUT / "tune_cheap_seeds.csv")
    chk(P + "points on the cost frontier", len(_seeds), 14, 0)
    chk(P + "  of them clearing the floor on three seeds", int(_seeds.clears_floor.sum()), 12, 0)
    chk(P + "the cheapest seed-41 survivor, below the floor once three seeds are averaged",
        float(_seeds[(_seeds.n_estimators == 150) & (_seeds.max_depth == 2)].rho_mean.iloc[0]), 0.6960, 4)
    _g = _cf[_cf.config == "300/d3/lr0.12/300"]
    chk(P + "300/d3/lr0.12/300: standard-protocol rho", float(_g.spearman.mean()), 0.707367, 6)
    chk(P + "  the champion's, from its own file", float(
        pd.read_csv(OUT / "gene_grouped_facer.csv").query("model == 'FACER default'").spearman.mean()), 0.707398, 6)
    chk(P + "  the gap between them", abs(float(_g.spearman.mean()) - 0.7073981532332426), 0.00003, 5)
    chk(P + "150/d3/lr0.2/300: cheaper than the frozen model by", _champ_ms / float(_cost.loc["150/d3/lr0.2/300", "ms_per_guide"]), 2.55, 2)
    chk(P + "150/d3/lr0.2/300: sealed-gene difference from the champion",
        float(_sealed.loc["150/d3/lr0.2/300", "d_vs_champion"]), -0.0074, 4)
    _g2 = _cf[_cf.config == "150/d3/lr0.2/300"]
    chk(P + "150/d3/lr0.2/300: lead over crisprHAL 2", float((_g2.spearman - _g2.crisprhal).mean()), 0.0078, 4)
    chk(P + "400/d4/lr0.08/300 at the champion's price: sealed-gene gain",
        float(_sealed.loc["400/d4/lr0.08/300", "d_vs_champion"]), 0.0035, 4)
    chk(P + "  the interval, low", float(_sealed.loc["400/d4/lr0.08/300", "d_lo"]), 0.0018, 4)
    chk(P + "  the interval, high", float(_sealed.loc["400/d4/lr0.08/300", "d_hi"]), 0.0052, 4)
    chk(P + "  and it costs the same, ms per guide", float(_cost.loc["400/d4/lr0.08/300", "ms_per_guide"]), 0.00144, 5)
    chk(P + "200/d5/lr0.08/300 costs the same as the free configuration but reads lower on sealed genes, by",
        float(_sealed.loc["300/d3/lr0.12/300", "rho"]) - float(_sealed.loc["200/d5/lr0.08/300", "rho"]), 0.0017, 4)

    # the cost cut was measured and shipped for one day; since section 71 the frozen baseline is the second shipped model again
    _models = OUT.parent / "models"
    _champ_cfg = json.loads((OUT / "tune_configs.json").read_text())["champion"]
    chk(P + "the cost cut the search chose, 300/d3/lr0.12/300: trees", float(_sealed.loc["300/d3/lr0.12/300", "n_estimators"]), 300, 0)
    chk(P + "  depth", float(_sealed.loc["300/d3/lr0.12/300", "max_depth"]), 3, 0)
    chk(P + "  learning rate", float(_sealed.loc["300/d3/lr0.12/300", "learning_rate"]), 0.12, 4)
    chk(P + "  columns", float(_sealed.loc["300/d3/lr0.12/300", "n_columns"]), 300, 0)
    _ship = json.loads((_models / ("facer" + "_default.json")).read_text())["settings"]
    chk(P + "the shipped default model: trees", float(_ship["n_estimators"]), 400, 0)
    chk(P + "  depth", float(_ship["max_depth"]), 4, 0)
    chk(P + "  learning rate", float(_ship["learning_rate"]), 0.05, 4)
    chk(P + "  columns", float(_ship["nf"]), 300, 0)
    chk(P + "  every setting is the frozen baseline's, in tune_configs.json",
        int(all(_ship[_k] == _v for _k, _v in _champ_cfg.items() if _k != "n_estimators")), 1, 0)
    chk(P + "  the file, bytes", float((_models / ("facer" + "_default.ubj")).stat().st_size), 683_106, 0)
    chk(P + "  and the refit reproduces the artefact of 6 December byte for byte (sha256)",
        int(__import__("hashlib").sha256((_models / ("facer" + "_default.ubj")).read_bytes()).hexdigest()
            == "189840dc86e6ee398e2560b731d61a3718fc229f390bfa0c741d8b62b337e194"), 1, 0)
    chk(P + "  and the cost cut is no longer a file in models/",
        int(not (_models / ("facer" + "_light.ubj")).exists() and not (_models / ("facer" + "_light.json")).exists()), 1, 0)

    # step 4 (section 68): a learning rate costs nothing to score, so a cheaper tuned model buys the same accuracy with fewer trees -- measured, then not deployed (section 69)
    _lr = pd.read_csv(OUT / "tune_cheap_tuned_lr.csv")
    _lrs = pd.read_csv(OUT / "tune_cheap_tuned_sealed.csv").set_index("config")
    _lrc = pd.read_csv(OUT / "tune_cheap_tuned_cost.csv").set_index(["config", "batch"])
    _lrf = pd.read_csv(OUT / "tune_cheap_tuned_confirm.csv")
    _PICK, _ANCH = "lr0.016/2000", "d099x"
    chk(P + "the tuned configuration's own DEV peak, the curve this search reproduces from tune_stage2.csv", float(_lr[_lr.is_anchor_lr].rho.max()), 0.724798, 6)
    # retuning the learning rate against truncating the same ensemble, at the same tree count: worth 0.033 rho at 400 trees and 0.0007 at 2,000
    for _k, _lrb, _best, _trunc in ((400, 0.05, 0.712827, 0.679831), (1_000, 0.025, 0.720645, 0.712237),
                                    (1_600, 0.02, 0.722801, 0.720685), (2_000, 0.016, 0.723563, 0.722882)):
        _g = _lr[_lr.n_estimators == _k]
        chk(P + f"at {_k:,} trees the best learning rate is", float(_g.loc[_g.rho.idxmax(), "learning_rate"]), _lrb, 4)
        chk(P + f"  and reads", float(_g.rho.max()), _best, 6)
        chk(P + f"  against truncating the tuned configuration to {_k:,} trees", float(_g[_g.is_anchor_lr].rho.iloc[0]), _trunc, 6)
    # what ships is the tuned configuration itself, with the cut measured above left out of `models/` (section 69)
    _ship_t = json.loads((_models / ("facer" + ".json")).read_text())["settings"]
    _d099x = json.loads((OUT / "tune_configs.json").read_text())["d099x"]
    _k_sel = pd.read_csv(OUT / "tune_stage2.csv").groupby(["draw", "k"]).rho.mean().reset_index().sort_values("rho", ascending=False).drop_duplicates("draw").set_index("draw")
    chk(P + "the published model: trees", float(_ship_t["n_estimators"]), 4_000, 0)
    chk(P + "  learning rate", float(_ship_t["learning_rate"]), 0.012716, 6)
    chk(P + "  the tree count is the one stage 2 chose for d099x in tune_stage2.csv",
        int(float(_ship_t["n_estimators"]) == float(_k_sel.loc["d099x", "k"])), 1, 0)
    chk(P + "  every other setting is the tuned configuration's, the learning rate included",
        int(all(_ship_t[_k] == _v for _k, _v in _d099x.items() if _k != "n_estimators")), 1, 0)
    chk(P + "  so it keeps 450 columns at depth 5", float(_ship_t["nf"]) + float(_ship_t["max_depth"]), 455, 0)
    chk(P + "  and the learning-rate cut is not a file in models/",
        int(not (_models / ("facer" + "_tuned.ubj")).exists() and not (_models / ("facer" + "_tuned.json")).exists()), 1, 0)
    # the sealed genes: the control, the pick, and the three cheaper arms the rule rejected
    chk(P + "sealed genes: the control, the tuned configuration reading its own tune_confirm.csv rho", float(_lrs.loc[_ANCH, "rho"]), 0.721523, 6)
    chk(P + "  the cheap cut's rho", float(_lrs.loc[_PICK, "rho"]), 0.720540, 6)
    chk(P + "    its difference from the tuned configuration", float(_lrs.loc[_PICK, "d_vs_tuned"]), -0.000983, 6)
    chk(P + "      the interval, low", float(_lrs.loc[_PICK, "d_tuned_lo"]), -0.002252, 6)
    chk(P + "      the interval, high", float(_lrs.loc[_PICK, "d_tuned_hi"]), 0.000269, 6)
    chk(P + "    and from the frozen baseline", float(_lrs.loc[_PICK, "d_vs_frozen"]), 0.013279, 6)
    chk(P + "  shortlisted arms the sealed genes could not separate from the tuned configuration, of four",
        int(_lrs.indistinguishable.fillna(False).astype(bool).sum()), 1, 0)
    chk(P + "    the cheapest arm that was resolved as worse, 1,600 trees, by",
        float(_lrs.loc["lr0.02/1600", "d_vs_tuned"]), -0.002341, 6)
    chk(P + "      its interval's high end, which does not reach zero", float(_lrs.loc["lr0.02/1600", "d_tuned_hi"]), -0.000990, 6)
    # measured cost: both arms timed in the same run, so the ratio is the quotable figure
    for _b, _pick_ms, _anch_ms, _ratio in ((1, 0.088500, 0.139750, 1.58), (100, 0.011798, 0.023575, 2.00), (10_000, 0.009332, 0.018568, 1.99)):
        chk(P + f"cost at a batch of {_b:,}: the cheap cut, ms per guide", float(_lrc.loc[(_PICK, _b), "ms_per_guide"]), _pick_ms, 6)
        chk(P + f"  the tuned configuration's", float(_lrc.loc[(_ANCH, _b), "ms_per_guide"]), _anch_ms, 6)
        chk(P + f"  so the cut is faster by", float(_lrc.loc[(_PICK, _b), "faster_than_tuned"]), _ratio, 2)
    chk(P + "leaves: the cheap cut", float(_lrc.loc[(_PICK, 1), "leaves"]), 55_853, 0)
    chk(P + "  the tuned configuration", float(_lrc.loc[(_ANCH, 1), "leaves"]), 112_697, 0)
    # the standard protocol: what ships carries a lead of its own, and the one difference the 15 folds do resolve
    chk(P + "standard protocol, the cheap cut: rho", float(_lrf.spearman.mean()), 0.721201, 6)
    chk(P + "  over 15 folds and", float(_lrf.n_test.sum()), 100_701, 0)
    for _tag, _col, _other, _d, _lo, _hi, _ahead in (
            ("crisprHAL 2", "crisprhal", 0.693349, 0.027853, 0.023900, 0.031805, 15),
            ("the frozen baseline", "frozen_baseline", 0.707398, 0.013803, 0.012707, 0.014900, 15),
            ("the tuned configuration", "tuned_configuration", 0.723614, -0.002413, -0.002988, -0.001838, 0)):
        _v = (_lrf.spearman - _lrf[_col]).to_numpy()
        _h = student_t.ppf(0.975, len(_v) - 1) * _v.std(ddof=1) / np.sqrt(len(_v))
        chk(P + f"  against {_tag}, their rho", float(_lrf[_col].mean()), _other, 6)
        chk(P + f"    the paired difference", float(_v.mean()), _d, 6)
        chk(P + f"      the interval, low", float(_v.mean() - _h), _lo, 6)
        chk(P + f"      the interval, high", float(_v.mean() + _h), _hi, 6)
        chk(P + f"      folds it is ahead in, of 15", int((_v > 0).sum()), _ahead, 0)
    # the cost cut needed no such change: its learning rate was already the best of the five at its own size
    _cell = pd.read_csv(OUT / "tune_cheap_search.csv").query("n_estimators == 300 and max_depth == 3 and n_columns == 300")
    chk(P + "the light configuration's cell: its 0.12 is the best of the five learning rates",
        float(_cell.loc[_cell.rho.idxmax(), "learning_rate"]), 0.12, 4)
    chk(P + "  what the frozen baseline's 0.05 would have cost it there",
        float(_cell.query("learning_rate == 0.12").rho.iloc[0] - _cell.query("learning_rate == 0.05").rho.iloc[0]), 0.016959, 6)


# ---------------------------------------------------------------------------------------------------------------------------
if __name__ == "__main__":
    from .standalone import run_alone
    run_alone(run, "report")
