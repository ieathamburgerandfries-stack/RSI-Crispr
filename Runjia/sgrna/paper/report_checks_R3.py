"""Checks behind review R3 of PROGRESS_REPORT.md (Finding 5, interpretability; Finding 6, the label's ceiling).

Same idiom as `paper_numbers_C.py`: `chk(label, got, claimed, dec)` passes when |got - claimed| <= 0.5 * 10**(-dec); `got` is always
computed from a stored file or by re-running a short piece of the producing code (about two minutes in all), `claimed` is the value as
the report writes it. The report's claims here sit on four different protocols, so the label of each check says which:

  importance across model families, the drop-and-refit probe   the published 13,880-row matrix + family A (6,580 columns), random-row
                                                               three-fold CV, seed 41 (`importance_model_*.csv`, `faithfulness_*.csv`)
  the three tests that need no refit                           the curated 33,567-guide cohort, one fit of the production recipe on a
                                                               four whole-gene folds of five (`interp_extra.py`)
  removing a position, and forcing its base                    the curated cohort, random-row five-fold CV at seeds 41, 42 and 43, `facer_default`
                                                               (`importance_positions_*.csv`, written by `interpret.importance --parts positions`)
  the compact model                                            the 30,203 genic guides, gene-grouped folds (`compact_model_*.csv`)
  FACER against crisprHAL 2                                   crisprHAL 2's WT-SpCas9 split, 100 or 1,000 or 1,500 test guides
                                                               (`interp_compare_*.csv`)
  the ceiling                                                  crisprHAL 2's per-replicate counts (`curated_ceiling.json`)

    ./run_ext.sh sgrna.paper.report_checks_R3

Run:
    ./run_ext.sh sgrna.paper.report_checks_R3      # this module's checks alone: one line per check, then the totals; exit 1 on a mismatch (about two minutes: it refits)

Flags: none. `verify_numbers` runs the same checks through `report_numbers.run`, so `./run_audit.sh` covers them.

Reads:   results/ (the fork's): additivity_reduced.csv, attribution_seeds.csv, attribution_seeds_shap.csv, attribution_summary.csv, attribution_summary_shap.csv,
         compact_model_shap_columns.csv, curated_ceiling.json, faithfulness_groups.csv, faithfulness_shap_share.csv,
         faithfulness_groups_reduced.csv, faithfulness_top20_full.csv, family_a_at_tuned_summary.csv, importance_model_blocks.csv, importance_model_pairs.csv,
         importance_positions_ablate.csv, importance_positions_profile.csv, importance_positions_compare.csv, importance_positions_audit.csv,
         importance_positions_shipped.csv,
         interp_compare_faithfulness.csv, interp_compare_faithfulness_diff.csv, interp_compare_flank_edits.csv, interp_compare_readable.csv,
         interp_compare_stability.csv, interp_compare_validity.csv, interp_compare_validity_diff.csv, interp_counterfactual.csv, interp_interaction_blocks.csv,
         interp_interaction_pairs.csv, interp_interactions.csv, interp_sensitivity_n.csv, interpretability.csv, tune_confirm.csv
         external_data/crisprHAL/rawData/E_coli_WTSpCas9_counts.tsv and external_data/crisprHAL/data/WT-SpCas9_{training,testing}_data.csv (the ceiling);
         data/interim/expanded_X.npy and expanded_meta.json
         the checks that refit or recompute go through the audit's hooks (`a_flank`, `interp_extra`, `vs_crisprhal_interpret`, `load_curated_index`, `_edit`,
         `load_dataset`, `reduced_columns`), which read the curated index and the cached matrices
Writes:  nothing

Provides: `run(chk)` makes the checks of Finding 5 (the gain artefact and the faithfulness probe, the positional ablation against its count-matched control and the
  forced-base substitution, the three tests that need no refit, the shuffle edit by column group, FACER against crisprHAL 2 with protocol and interval labels) and
  Finding 6 (the label's ceiling, re-derived from crisprHAL 2's replicate counts); labels start "report R3: ".
"""
from __future__ import annotations

import os

import json
import math
import zlib

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from ..common import OUT
from sgrna import config

P = "report R3: "


def _full_arm(d):
    """The published arm of a `models` table: the full pool at seed 41 (the table also holds the narrow-pool arms and seeds 42, 43)."""
    return d[(d["pool"] == "full") & (d.pool_seed == 41) & (d.seed == 41)].reset_index(drop=True)


def _binary(block):
    """The binary-indicator kinds: the guide's one-hot columns and the flank's bases within 10 nt."""
    return block.startswith("protospacer indicators") or block == "flank: bases within 10 nt"


def _importance(chk, RES):
    print("R3 importance: the gain artefact, and what the faithfulness probe reads")
    b = _full_arm(pd.read_csv(RES / "importance_model_blocks.csv"))
    b["binary"] = b.block.map(_binary)
    s = (b[b.binary].groupby(["method", "model", "fold"]).share.sum().groupby(["method", "model"]).mean() * 100)
    chk(P + "XGBoost share on binary indicators, gain (published matrix + A, 3 folds)", float(s[("native", "xgboost")]), 57, 0)
    chk(P + "XGBoost share on binary indicators, SHAP", float(s[("shap", "xgboost")]), 31, 0)
    chk(P + "LightGBM share on binary indicators, SHAP", float(s[("shap", "lightgbm")]), 31, 0)
    chk(P + "blocks in the seven-family importance run", float(b.block.nunique()), 14, 0)
    ag = pd.read_csv(OUT / "attribution_summary.csv").set_index("kind")
    chk(P + "two-model run, gain: guide-indicator share, XGBoost (%)", float(ag.loc["target: position/k-mer indicator", "xgboost_share"] * 100), 48, 0)
    chk(P + "two-model run, gain: guide-indicator share, LightGBM (%)", float(ag.loc["target: position/k-mer indicator", "lightgbm_share"] * 100), 18, 0)
    chk(P + "two-model run, gain: largest gap on any of six kinds (points)", float(ag["difference"].abs().max() * 100), 30, 0)
    # The precision of those three figures: the same part at three seeds (`attribution_seeds.csv`, the fork's results/).
    sd = pd.read_csv(OUT / "attribution_seeds.csv")
    ind = sd[sd.kind == "target: position/k-mer indicator"].set_index("seed").xgboost_share * 100
    gap = sd.groupby("seed").difference.apply(lambda v: v.abs().max()) * 100
    chk(P + "two-model run: seeds compared", float(sd.seed.nunique()), 3, 0)
    chk(P + "two-model run, gain: guide-indicator share at seed 42 (%)", float(ind[42]), 48, 0)
    chk(P + "two-model run, gain: guide-indicator share at seed 43 (%)", float(ind[43]), 50, 0)
    chk(P + "two-model run, gain: largest gap at seed 42 (points)", float(gap[42]), 32, 0)
    chk(P + "two-model run, gain: largest gap at seed 43 (points)", float(gap[43]), 33, 0)
    chk(P + "two-model run, gain: three-seed spread of the share (points)", float(ind.max() - ind.min()), 2.7, 1)
    chk(P + "two-model run, gain: three-seed spread of the gap (points)", float(gap.max() - gap.min()), 2.9, 1)
    chk(P + "two-model run, gain: seed 41 re-run today, share (%)", float(ind[41]), 48, 0)
    chk(P + "two-model run, gain: seed 41 re-run today, gap (points)", float(gap[41]), 30, 0)
    # and that the stored single draw sits inside the three-seed range on both
    stored_share = float(ag.loc["target: position/k-mer indicator", "xgboost_share"] * 100)
    stored_gap = float(ag["difference"].abs().max() * 100)
    chk(P + "two-model run: the stored files are the sweep's own seed 41, share and gap",
        float(abs(stored_share - ind[41]) < 1e-9) + float(abs(stored_gap - gap[41]) < 1e-9), 2, 0)
    # the SHAP reading of the same run, and its own seed spread
    sdx = pd.read_csv(OUT / "attribution_seeds_shap.csv")
    indx = sdx[sdx.kind == "target: position/k-mer indicator"].set_index("seed").xgboost_share * 100
    chk(P + "two-model run, SHAP: three-seed spread of the guide-indicator share (points)", float(indx.max() - indx.min()), 0.9, 1)
    shared = sdx.groupby("seed").shared_in_top.first()
    chk(P + "two-model run, SHAP: top-50 columns shared, fewest", float(shared.min()), 41, 0)
    chk(P + "two-model run, SHAP: top-50 columns shared, most", float(shared.max()), 45, 0)
    sharedg = sd.groupby("seed").shared_in_top.first()
    chk(P + "two-model run, gain: top-50 columns shared, fewest", float(sharedg.min()), 14, 0)
    chk(P + "two-model run, gain: top-50 columns shared, most", float(sharedg.max()), 21, 0)
    ags = pd.read_csv(OUT / "attribution_summary_shap.csv")
    chk(P + "two-model run, SHAP: kinds of column", float(len(ags)), 6, 0)
    chk(P + "two-model run, SHAP: largest gap on any kind (points)", float(ags["difference"].abs().max() * 100), 0.3, 1)

    # The seven-family run on three seeds, as the paragraph after the table quotes it. Every bound is read off the
    # sweep's own summary, and the two contrasts are computed against the spreads rather than written down.
    _mb = pd.read_csv(OUT / "importance_model_blocks.csv")
    _mb = _mb[(_mb["pool"] == "full") & (_mb.pool_seed == 41)]
    chk(P + "seven families, three seeds: fits behind the sweep", float(_mb.groupby(["seed", "fold", "model"]).ngroups), 63, 0)
    ms = pd.read_csv(OUT / "importance_model_seeds.csv").groupby("statistic").value.agg(["min", "max"])
    for label, row, lo, hi in (
            ("SHAP per column", "trees, shap: agreement per column", 0.4883, 0.4963),
            ("SHAP per block", "trees, shap: agreement per block", 0.7657, 0.8004),
            ("the library default per column", "trees, native: agreement per column", 0.0295, 0.0505),
            ("the library default per block", "trees, native: agreement per block", 0.5311, 0.5432),
            ("the default over all 21 pairs", "all 21 pairs, native: agreement per column", -0.0748, -0.0568)):
        chk(P + f"seven families, three seeds: {label}, lowest", float(ms.loc[row, "min"]), lo, 4)
        chk(P + f"seven families, three seeds: {label}, highest", float(ms.loc[row, "max"]), hi, 4)
    _spread = lambda r: float(ms.loc[r, "max"] - ms.loc[r, "min"])
    _shc, _shb = _spread("trees, shap: agreement per column"), _spread("trees, shap: agreement per block")
    chk(P + "seven families: the column-against-block gap the two spreads are read against",
        float(ms.loc["trees, shap: agreement per block", "max"] - ms.loc["trees, shap: agreement per column", "max"]), 0.304, 3)
    chk(P + "  ... the column spread behind it", _shc, 0.008, 3)
    chk(P + "  ... the block spread behind it", _shb, 0.035, 3)
    chk(P + "  ... so the gap is this many times the larger spread", float(0.304 / max(_shc, _shb)), 8.8, 1)
    chk(P + "seven families: XGBoost's binary share under gain, spread (points)",
        _spread("xgboost share on binary indicators, native") * 100, 0.5, 1)
    chk(P + "seven families: XGBoost's binary share under SHAP, spread (points)",
        _spread("xgboost share on binary indicators, shap") * 100, 0.7, 1)
    chk(P + "seven families: the 57-against-31 share contrast those spreads are read against (points)",
        float(ms.loc["xgboost share on binary indicators, native", "max"]
              - ms.loc["xgboost share on binary indicators, shap", "max"]) * 100, 26, 0)
    chk(P + "seven families: seed 41 is the highest of the three on both SHAP figures, so the table quotes the top of each range",
        float(abs(ms.loc["trees, shap: agreement per column", "max"] - 0.4963) < 1e-4)
        + float(abs(ms.loc["trees, shap: agreement per block", "max"] - 0.8004) < 1e-4), 2, 0)

    # the drop-and-refit probe
    red = pd.read_csv(RES / "faithfulness_groups_reduced.csv")
    top = red[red.arm == "top 20 columns"].delta
    chk(P + "reduced 775-column set: refit without the top 20 SHAP columns, mean change in rho", float(top.mean()), -0.015, 3)
    chk(P + "... the largest of the six model-fold fits", float(top.max()), -0.011, 3)
    chk(P + "... the smallest of the six", float(top.min()), -0.020, 3)
    chk(P + "reduced set: without 20 random columns", float(red[red.arm == "random 20 columns"].delta.mean()), 0.001, 3)
    full = pd.read_csv(RES / "faithfulness_groups.csv")
    thing = full[full.arm == "top things removed"].n_columns_removed
    chk(P + "full matrix: fewest columns in the 'top things removed' arm", float(thing.min()), 3, 0)
    chk(P + "full matrix: most columns in the 'top things removed' arm", float(thing.max()), 12, 0)
    chk(P + "full matrix: 'top things removed', largest |mean change| over the depths", float(full[full.arm == "top things removed"].groupby("things_removed").delta.mean().abs().max()), 0.0, 2)
    sh = pd.read_csv(OUT / "faithfulness_shap_share.csv")
    g = lambda rep, n: sh[(sh.representation == rep) & (sh.top_n.astype(str) == str(n))].iloc[0]
    chk(P + "share of SHAP in the top 20, full matrix (%)", float(g("full", 20).pct_of_shap), 34.6, 1)
    chk(P + "share of SHAP in the top 20, reduced set (%)", float(g("reduced", 20).pct_of_shap), 37.5, 1)
    half = sh[sh.top_n.astype(str).str.startswith("n for")]
    chk(P + "columns holding half of the SHAP, full matrix", float(half[half.representation == "full"].pct_of_shap.iloc[0]), 44, 0)
    chk(P + "columns holding half of the SHAP, reduced set", float(half[half.representation == "reduced"].pct_of_shap.iloc[0]), 37, 0)
    ft = OUT / "faithfulness_top20_full.csv"
    if ft.exists():
        t = pd.read_csv(ft)
        chk(P + "full matrix: refit without the top 20 SHAP columns, mean change in rho (6 model-fold fits)", float(t.delta.mean()), -0.002, 3)
        chk(P + "... the largest of the six", float(t.delta.max()), 0.002, 3)
        chk(P + "... the smallest of the six", float(t.delta.min()), -0.005, 3)
        chk(P + "model-fold fits behind it", float(len(t)), 6, 0)
    else:
        print(f"  (skipped: {ft.name} is not installed; the report's full-matrix figure rests on it)")
    from .hooks import reduced_columns
    from .hooks import load_dataset
    _, _, names, _, fam = load_dataset(["a_flank"], verbose=False)
    chk(P + "columns of the full matrix (published + family A)", float(len(names)), 6580, 0)
    chk(P + "columns of the reduced set (364 + 63 + 348)", float(len(reduced_columns(list(names), fam))), 775, 0)
    ip = pd.read_csv(RES / "interpretability.csv")
    chk(P + "drop-top-20 probe, four models, largest |faithfulness|", float(ip.faithfulness.abs().max()), 0.02, 2)
    chk(P + "drop-top-20 probe: models", float(ip.model.nunique()), 4, 0)
    pr = _full_arm(pd.read_csv(RES / "importance_model_pairs.csv"))
    nat = pr[pr.method == "native"].copy()
    nat["pair"] = nat.model_a + "-" + nat.model_b
    boost = {"xgboost", "lightgbm", "catboost"}
    bb = nat[nat.model_a.isin(boost) & nat.model_b.isin(boost)].rho_column.mean()
    tr = nat[nat.model_a.isin(boost | {"random_forest", "extra_trees"}) & nat.model_b.isin(boost | {"random_forest", "extra_trees"})].rho_column.mean()
    chk(P + "adding the forests lowers the default per-column agreement (boosters only, then five tree families)", float(bb > tr), 1, 0)


def _interp_extra(chk, RES):
    print("R3 the three tests that need no refit (interp_extra.py)")
    from .hooks import interp_extra as ie
    f = ie._fit(verbose=False)
    chk(P + "production recipe: held-out rho on the fifth whole-gene fold (the paper's design, seed 41, fold 0)", f["rho"], 0.722, 3)
    chk(P + "... guides fitted on", float(len(f["tr"])), 26853, 0)
    chk(P + "... guides held out", float(len(f["te"])), 6714, 0)
    chk(P + "columns of the production matrix (6,169 base + 348 family A)", float(f["nbase"] + len(f["an"])), 6517, 0)
    sn = pd.read_csv(RES / "interp_sensitivity_n.csv").set_index(["unit", "n", "attribution"]).pearson
    for (u, n, a), v in (((("column", 1, "SHAP"), 0.922), (("column", 1, "ridge surrogate"), 0.190), (("column", 1, "SHAP, columns permuted"), 0.022),
                          (("column", 100, "SHAP"), 0.961), (("column", 100, "ridge surrogate"), 0.213), (("column", 100, "SHAP, columns permuted"), -0.006),
                          (("block", 1, "SHAP"), 0.960), (("block", 1, "ridge surrogate"), 0.273), (("block", 1, "SHAP, columns permuted"), 0.039),
                          (("block", 6, "SHAP"), 0.977), (("block", 6, "ridge surrogate"), 0.316), (("block", 6, "SHAP, columns permuted"), 0.043))):
        chk(P + f"sensitivity-n, {u}s, n = {n}, {a}", float(sn[(u, n, a)]), v, 3)
    it = pd.read_csv(RES / "interp_interactions.csv").iloc[0]
    chk(P + "interaction test: rows", float(it.rows), 400, 0)
    chk(P + "interaction test: single-column terms, share of the variance (%)", float(it.share_variance_main * 100), 69.8, 1)
    chk(P + "interaction test: pairwise terms, share of the variance (%)", float(it.share_variance_interaction * 100), 13.9, 1)
    chk(P + "interaction test: off-diagonal share of the absolute mass (%)", float(it.share_abs_mass_offdiagonal * 100), 52.6, 1)
    B = pd.read_csv(RES / "interp_interaction_blocks.csv", index_col=0)
    tot, bd = B.values.sum(), float(np.trace(B.values))
    chk(P + "interaction test: between-block share of the absolute mass (%)", float((1 - bd / tot) * 100), 42.8, 1)
    chk(P + "interaction test: within-block off-diagonal share (%)", float((bd / tot - (1 - it.share_abs_mass_offdiagonal)) * 100), 9.8, 1)
    off = B.values.copy(); np.fill_diagonal(off, 0)
    idx = list(B.index)
    pro = [i for i, k in enumerate(idx) if k.startswith("protospacer")]
    fla = [i for i, k in enumerate(idx) if k.startswith("flank")]
    pp = sum(off[i, j] for i in pro for j in pro); ff = sum(off[i, j] for i in fla for j in fla); pf = sum(off[i, j] for i in pro for j in fla) * 2
    chk(P + "between-block interaction mass: two protospacer blocks (%)", float(pp / off.sum() * 100), 44, 0)
    chk(P + "between-block interaction mass: two flank blocks (%)", float(ff / off.sum() * 100), 14, 0)
    chk(P + "between-block interaction mass: a flank and a protospacer block (%)", float(pf / off.sum() * 100), 41, 0)
    pairs = pd.read_csv(RES / "interp_interaction_pairs.csv")
    chk(P + "strongest interaction pair is p18dimer.Hbond.energyraw x p19dimer.Hbond.stackingraw", float(
        {pairs.col_i[0], pairs.col_j[0]} == {"p18dimer.Hbond.energyraw", "p19dimer.Hbond.stackingraw"}), 1, 0)
    chk(P + "... its mean |interaction|", float(pairs.mean_abs_interaction[0]), 0.036, 3)
    chk(P + "second pair is the GC fraction of the 250 nt windows upstream and downstream, mean |interaction|", float(
        pairs.mean_abs_interaction[1] if {pairs.col_i[1], pairs.col_j[1]} == {"eng.flank.comp.up250.gc", "eng.flank.comp.dn250.gc"} else -1), 0.035, 3)
    cf = pd.read_csv(RES / "interp_counterfactual.csv").set_index("edit")
    chk(P + "flank edit, GC +5 points", float(cf.loc["GC +5 points, both flanks", "mean_change"]), 0.41, 2)
    chk(P + "... lower end", float(cf.loc["GC +5 points, both flanks", "ci_lo"]), 0.37, 2)
    chk(P + "... upper end", float(cf.loc["GC +5 points, both flanks", "ci_hi"]), 0.46, 2)
    chk(P + "flank edit, GC -5 points", float(cf.loc["GC -5 points, both flanks", "mean_change"]), -0.81, 2)
    chk(P + "... lower end", float(cf.loc["GC -5 points, both flanks", "ci_lo"]), -0.86, 2)
    chk(P + "... upper end", float(cf.loc["GC -5 points, both flanks", "ci_hi"]), -0.77, 2)
    chk(P + "label sd", float(cf.label_sd.iloc[0]), 3.29, 2)
    chk(P + "flank edit, 5% of bases swapped at fixed GC", float(cf.loc["5% of bases swapped, GC kept", "mean_change"]), 0.004, 3)
    chk(P + "flank edit, 20% of bases swapped at fixed GC", float(cf.loc["20% of bases swapped, GC kept", "mean_change"]), 0.021, 3)
    chk(P + "flank edit, order shuffled", float(cf.loc["order shuffled, composition kept", "mean_change"]), 0.19, 2)
    chk(P + "flank edit, fall over rise (about twice)", float(cf.loc["GC -5 points, both flanks", "mean_change"] / -cf.loc["GC +5 points, both flanks", "mean_change"]), 2.0, 1)
    chk(P + "flank edits: guides", float(cf.guides.iloc[0]), 1500, 0)
    from .hooks import load_curated_index

    ix = load_curated_index(verbose=False).drop_duplicates("protospacer")
    gc = lambda s: (s.count("G") + s.count("C")) / len(s) * 100
    chk(P + "sd of upstream 1 kb flank GC across the curated guides (points)", float(ix.upstream.map(gc).std()), 4.5, 1)
    chk(P + "sd of downstream 1 kb flank GC (points)", float(ix.downstream.map(gc).std()), 4.6, 1)
    return f, ix


def _build_edit(f, ix_of_pick, edit, frac, kind_name, build_x):
    r2 = np.random.default_rng(zlib.crc32(kind_name.encode()))
    from .hooks import _edit
    e = ix_of_pick.copy()
    e["upstream"] = [_edit(s, edit, r2, frac, "up") for s in ix_of_pick["upstream"]]
    e["downstream"] = [_edit(s, edit, r2, frac, "down") for s in ix_of_pick["downstream"]]
    return build_x(e)


def _group(c):
    if c.startswith("eng.flank.comp."):
        return "comp." + c.split(".")[-1]
    if c.startswith("eng.flank.win."):
        return "win"
    if c.startswith("eng.flank.qct."):
        return "qct"
    if c.startswith("eng.flank.seq."):
        return "seq"
    return "base"


def _shuffle(chk):
    """Which columns carry the response to a shuffle of the flank beyond the near 20 nt: the production recipe, then the shipped model."""
    print("R3 the shuffle edit, by column group")
    from .hooks import load_curated_index
    from .hooks import a_flank
    from .hooks import interp_extra as ie
    from .hooks import vs_crisprhal_interpret as V

    NAME, EDIT = "order shuffled, composition kept", "shuffle"

    def prep_index(protos_pick):
        idx = load_curated_index(verbose=False).drop_duplicates("protospacer").set_index("protospacer").reindex(protos_pick).reset_index()
        idx = idx.rename(columns={"index": "protospacer"}); idx[config.ID_COL] = idx["protospacer"]; idx["located"] = True
        return idx

    # ---- production recipe (test 3)
    f = ie._fit(verbose=False)
    m = f["m"]
    rng = np.random.default_rng(ie.SEED)
    pick = rng.choice(f["te"], 1500, replace=False)
    idx = prep_index(f["protos"][pick])
    an = f["an"]; pos = {c: i for i, c in enumerate(f["cols"])}; a_cols = [c for c in an if c in pos]
    Xfull = np.asarray(np.load(config.INTERIM / "expanded_X.npy", mmap_mode="r"), dtype=np.float32)[pick]
    med = np.where(np.isnan(f["med"][f["top"]]), 0.0, f["med"][f["top"]])

    def build(index):
        blk = a_flank.build(index).set_index(config.ID_COL).reindex(index[config.ID_COL])
        Xb = np.full((len(index), len(f["cols"])), np.nan, dtype=np.float32)
        for j, i in enumerate(f["top"]):
            if i < f["nbase"]:
                Xb[:, j] = Xfull[:, i]
        for c in a_cols:
            Xb[:, pos[c]] = blk[c].to_numpy(dtype=np.float32)
        r, c = np.where(np.isnan(Xb)); Xb[r, c] = med[c]
        return Xb

    X0 = build(idx); p0 = m.predict(X0)
    chk(P + "unedited rebuild reproduces the stored matrix (mean |difference| in the prediction)", float(np.mean(np.abs(p0 - m.predict(f["Xte"][np.searchsorted(f["te"], pick)])))), 0.0, 4)
    X1 = _build_edit(f, idx, EDIT, 0.0, NAME, build)
    groups = {}
    for c in a_cols:
        groups.setdefault(_group(c), []).append(pos[c])
    chk(P + "production recipe: run-length (maxrun) columns among its 300", float(len(groups.get("comp.maxrun", []))), 0, 0)
    chk(P + "production recipe: shuffle, mean change in the prediction", float((m.predict(X1) - p0).mean()), 0.19, 2)

    def only(v):
        Xo = X0.copy(); Xo[:, v] = X1[:, v]
        return float((m.predict(Xo) - p0).mean())

    chk(P + "production recipe: shuffle, windowed quantum columns edited alone", only(groups["win"]), 0.14, 2)
    chk(P + "production recipe: shuffle, windowed GC columns edited alone", only(groups["comp.gc"]), 0.06, 2)
    cols = f["cols"]
    ch = {c: float(np.abs(X1[:, cols.index(c)] - X0[:, cols.index(c)]).mean() * 100) for c in cols if c.startswith("eng.flank.comp.") and c.endswith(".gc")}
    w = [v for k, v in ch.items() if not k.endswith("1000.gc")]
    chk(P + "shuffle: smallest mean |change| of window GC over the 50, 250 and 500 nt windows (points)", float(min(w)), 2, 0)
    chk(P + "shuffle: largest mean |change| (points)", float(max(w)), 6, 0)
    chk(P + "shuffle: change of the 1 kb GC (points)", float(max(v for k, v in ch.items() if k.endswith("1000.gc"))), 0.0, 1)

    # ---- the shipped tuned model on crisprHAL 2's WT split (the comparison section)
    D = V._wt_split()
    chk(P + "WT split: training guides", float((~D["in_test"]).sum()), 26830, 0)
    chk(P + "WT split: test guides", float(D["in_test"].sum()), 6737, 0)
    tr = V._train_rows(D, "shipped")
    fs = V.fit_full(D, tr, 41)
    names = np.asarray(D["names"]); nb = D["n_base"]
    chk(P + "shipped model: columns", float(len(fs["cols"])), 450, 0)
    chk(P + "shipped model: run-length (maxrun) columns among its 450", float(sum(_group(c) == "comp.maxrun" for c in names[fs["cols"]])), 0, 0)
    X, protos, pk = D["X"], D["protos"], D["pos"]
    idx2 = prep_index(protos[pk])
    a_names = names[nb:]

    def build2(index):
        blk = a_flank.build(index).set_index(config.ID_COL).reindex(index[config.ID_COL])
        Xr = X[pk].copy()
        for j, c in enumerate(a_names):
            if c in blk.columns:
                Xr[:, nb + j] = blk[c].to_numpy(dtype=np.float32)
        return Xr

    Y0 = build2(idx2); q0 = fs["m"].predict(fs["prep"](Y0))
    Y1 = _build_edit(fs, idx2, EDIT, 0.0, NAME, build2)
    chk(P + "shipped model: shuffle, mean change in the prediction", float((fs["m"].predict(fs["prep"](Y1)) - q0).mean()), 0.26, 2)
    grp = {}
    for j, c in enumerate(a_names):
        grp.setdefault(_group(c), []).append(nb + j)

    def only2(v):
        Yo = Y0.copy(); Yo[:, v] = Y1[:, v]
        return float((fs["m"].predict(fs["prep"](Yo)) - q0).mean())

    chk(P + "shipped model: shuffle, windowed quantum columns edited alone", only2(grp["win"]), 0.21, 2)
    chk(P + "shipped model: shuffle, windowed GC columns edited alone", only2(grp["comp.gc"]), 0.07, 2)


def _compare(chk, RES):
    print("R3 FACER against crisprHAL 2: protocol and interval labels")
    fa = pd.read_csv(OUT / "interp_compare_faithfulness.csv")
    real = fa[~fa.shuffled_control].set_index(["model", "n"])
    chk(P + "sensitivity-n: guides", float(fa.rows.min()), 100, 0)
    chk(P + "sensitivity-n: block subsets per block count", float(fa.subsets.min()), 40, 0)
    d = pd.read_csv(OUT / "interp_compare_faithfulness_diff.csv").set_index(["model", "n"])
    for n in (1, 3, 6):
        for model in ("FACER (shipped)", "FACER-104"):
            o, h = real.loc[(model, n)], real.loc[("crisprHAL 2", n)]
            se = math.hypot(o.se, h.se)
            chk(P + f"faithfulness interval is the difference +/- 1.96 se, {model}, {n} blocks: lower end", float(o.pearson - h.pearson - 1.96 * se), float(d.loc[(model, n), "lo"]), 4)
    chk(P + "faithfulness: every lower bound above 0, both FACER readings", float((d.lo > 0).all()), 1, 0)
    st = pd.read_csv(OUT / "interp_compare_stability.csv").set_index(["model", "unit", "comparison"])
    chk(P + "refit pairs over seeds", float(st.loc[("crisprHAL 2", "substitution map (80)", "refit seeds"), "pairs"]), 3, 0)
    chk(P + "refit pairs over halves", float(st.loc[("crisprHAL 2", "substitution map (80)", "random halves"), "pairs"]), 2, 0)
    a = st.loc[("FACER-104", "attribution: guide channels (80)", "refit seeds")]; b = st.loc[("crisprHAL 2", "attribution: guide channels (80)", "refit seeds")]
    chk(P + "FACER-104 and crisprHAL 2 channel agreement over seeds: ranges overlap", float(a["min"] <= b["max"] and b["min"] <= a["max"]), 1, 0)
    a = st.loc[("FACER (shipped)", "substitution map (80)", "random halves")]; b = st.loc[("crisprHAL 2", "substitution map (80)", "random halves")]
    chk(P + "substitution map over halves: crisprHAL 2's lowest pair above FACER's highest", float(b["min"] > a["max"]), 1, 0)
    vd = pd.read_csv(OUT / "interp_compare_validity_diff.csv").set_index("model")
    chk(P + "substitution map against the model-free map: FACER-104's interval excludes 0", float(vd.loc["FACER-104", "lo"] > 0), 1, 0)
    chk(P + "... the shipped FACER's interval includes 0", float(vd.loc["FACER (shipped)", "lo"] < 0 < vd.loc["FACER (shipped)", "hi"]), 1, 0)
    rd = pd.read_csv(OUT / "interp_compare_readable.csv")
    s = rd[(rd.population == "five curated folds (out-of-fold)") & (rd.surrogate == "boosted trees (champion settings)") & (rd.model == "FACER")].iloc[0]
    chk(P + "boosted surrogate, five folds: share of accuracy kept, FACER minus crisprHAL 2", float(s.retained_minus_hal), -0.015, 3)
    chk(P + "... its interval is below 0", float(s.retained_hi < 0), 1, 0)
    fe = pd.read_csv(OUT / "interp_compare_flank_edits.csv")
    chk(P + "flank edits of the comparison: guides per model", float(fe.guides.min()), 1500, 0)
    am = pd.read_csv(OUT / "interp_compare_validity.csv")
    chk(P + "attribution-implied map against the model-free map, crisprHAL 2 minus FACER-104 (shipped fits)", float(
        am[(am.model == "crisprHAL 2") & (am.fit == "shipped") & (am.readout == "attribution-implied map (80)")].spearman.iloc[0]
        - am[(am.model == "FACER-104") & (am.fit == "shipped") & (am.readout == "attribution-implied map (80)")].spearman.iloc[0]), 0.005, 3)
    cs = pd.read_csv(OUT / "compact_model_shap_columns.csv")
    chk(P + "compact model: the seven largest columns by mean |SHAP|", float(set(cs.column[:7]) == {"p20.G", "p20.T", "p20.C", "p20.A", "p18.G", "p15.C", "p14.C"}), 1, 0)
    chk(P + "compact model: A at position 20 ranks sixth", float(list(cs.column).index("p20.A")), 5, 0)
    ad = pd.read_csv(RES / "additivity_reduced.csv").set_index("arm")
    r = ad.loc["reduced 427 (mono+di+hand)"]
    chk(P + "427-column reduced set: ridge", float(r.ridge), 0.503, 3)
    chk(P + "427-column reduced set: LightGBM", float(r.lightgbm), 0.526, 3)
    chk(P + "427-column reduced set: ridge over LightGBM", float(r.ridge / r.lightgbm), 0.956, 3)

    # The additive decomposition of that gap (`interpret/additivity_gam.py`): what ridge leaves out is curvature inside a column,
    # not interaction between columns. Every arm is the same rows, folds and columns as `additivity_reduced.csv`, so the depth-4
    # arm doubles as a positive control -- it has to reproduce the *re-derived* file, whose protocol it copies.
    ag = pd.read_csv(OUT / "additivity_gam.csv")
    red = pd.read_csv(OUT / "rederived" / "additivity_reduced.csv").set_index("arm")
    def _g(arm, model):
        return float(ag[(ag.arm == arm) & (ag.model == model)].spearman.iloc[0])
    _full, _red4, _red7 = "full 6,232 (base only)", "reduced 427 (mono+di+hand)", "reduced 775 (+a_flank)"
    chk(P + "positive control: the depth-4 arm against the re-derived file, 427 columns",
        _g(_red4, "control_lgb") - float(red.loc[_red4, "lightgbm"]), 0.0, 7)
    chk(P + "full 6,232: additive boosting (depth 1, 4,000 trees)", _g(_full, "stumps_long"), 0.5284, 4)
    chk(P + "full 6,232: depth-4 boosting on the same folds", _g(_full, "control_lgb"), 0.5283, 4)
    chk(P + "full 6,232: interaction, additive to depth 4", _g(_full, "control_lgb") - _g(_full, "stumps_long"), -0.0001, 4)
    chk(P + "full 6,232: curvature, ridge to additive", _g(_full, "stumps_long") - float(red.loc[_full, "ridge"]), 0.0339, 4)
    chk(P + "full 6,580: additive over depth 4 (share)",
        _g("full 6,580 (+a_flank)", "stumps_long") / _g("full 6,580 (+a_flank)", "control_lgb"), 0.997, 3)
    chk(P + "427 columns: additive over depth 4 (share)", _g(_red4, "stumps_long") / _g(_red4, "control_lgb"), 0.969, 3)
    chk(P + "427 columns: curvature, ridge to additive", _g(_red4, "stumps_long") - float(red.loc[_red4, "ridge"]), 0.0029, 4)
    chk(P + "427 columns: interaction, additive to depth 4", _g(_red4, "control_lgb") - _g(_red4, "stumps_long"), 0.0159, 4)
    chk(P + "775 columns: curvature, ridge to additive", _g(_red7, "stumps_long") - float(red.loc[_red7, "ridge"]), 0.0155, 4)
    chk(P + "775 columns: interaction, additive to depth 4", _g(_red7, "control_lgb") - _g(_red7, "stumps_long"), 0.0178, 4)
    # the capacity control: 400 stumps instead of 4,000 answer the opposite way
    _s400 = ag[ag.model == "stumps"].spearman
    chk(P + "400 stumps: the lowest of the four arms", float(_s400.min()), 0.4720, 4)
    chk(P + "400 stumps: the highest", float(_s400.max()), 0.5265, 4)
    chk(P + "400 stumps: arms where they fall below ridge (all four)", float(sum(
        float(ag[(ag.arm == a) & (ag.model == "stumps")].spearman.iloc[0]) < float(red.loc[a, "ridge"]) for a in red.index)), 4, 0)
    # the curated cohort, where the model classes were ranked
    cm = pd.read_csv(OUT / "curated_models_protocol.csv").query("n_pool == 6517").set_index("model")
    chk(P + "curated: model classes compared", float(len(cm)), 10, 0)
    chk(P + "curated: the GAM (one spline per column)", float(cm.loc["gam_splines", "spearman"]), 0.6934, 4)
    chk(P + "curated: additive boosting", float(cm.loc["boosted_stumps", "spearman"]), 0.6886, 4)
    chk(P + "curated: the GAM's share of the champion", float(cm.loc["gam_splines", "spearman"] / cm.loc["xgboost", "spearman"]), 0.979, 3)
    chk(P + "curated: additive boosting's share", float(cm.loc["boosted_stumps", "spearman"] / cm.loc["xgboost", "spearman"]), 0.972, 3)
    _gap = float(cm.loc["xgboost", "spearman"] - cm.loc["ridge", "spearman"])
    chk(P + "curated: the gap ridge leaves", _gap, 0.0605, 4)
    chk(P + "curated: the share of it curvature closes", float(cm.loc["gam_splines", "spearman"] - cm.loc["ridge", "spearman"]) / _gap, 0.75, 2)
    chk(P + "curated: the GAM's distance from the champion", float(cm.loc["xgboost", "spearman"] - cm.loc["gam_splines", "spearman"]), 0.0149, 4)


def _ceiling(chk, RES):
    print("R3 the ceiling")
    from scipy.stats import spearmanr as sp
    cc = json.loads((RES / "curated_ceiling.json").read_text())
    arm = cc["arms"]["1-1 / 2-2"]
    chk(P + "guides passing the filter at an average control count of 73", float(cc["n_after_cutoff"]), 33871, 0)
    chk(P + "replicate agreement, plain CPM log-ratio", arm["replicate_spearman"], 0.8097, 4)
    chk(P + "ceiling, plain CPM log-ratio", arm["ceiling"], 0.946, 3)
    chk(P + "ceiling, other pairing of the replicates", cc["arms"]["1-2 / 2-1"]["ceiling"], 0.9453, 4)
    chk(P + "released score against the plain log-ratio, |rho|", abs(cc["reconstruction"]["spearman"]), 0.957, 3)
    d = pd.read_csv(config.EXTERNAL / "crisprHAL" / "rawData" / "E_coli_WTSpCas9_counts.tsv", sep="\t")
    cols = ["Cas1_S", "Cas2_S", "dCas1_NS", "dCas2_NS"]
    f = d[(d.dCas1_NS + d.dCas2_NS) / 2 >= 73].reset_index(drop=True)
    C = f[cols].to_numpy(float)
    sb = lambda r: math.sqrt(2 * r / (1 + r))
    cpm = C / d[cols].sum().to_numpy(float) * 1e6
    u = np.log2((cpm[:, 0] + .5) / (cpm[:, 2] + .5)); v = np.log2((cpm[:, 1] + .5) / (cpm[:, 3] + .5))
    chk(P + "plain log-ratio re-derived from the counts: replicate agreement", float(sp(u, v).statistic), 0.8097, 4)
    meta = json.loads((config.INTERIM / "expanded_meta.json").read_text())
    lab = pd.DataFrame({"sgRNA": meta["protospacers"], "y": meta["y"]})
    agree, ceil, rho = [], [], []
    for seed in range(1, 6):
        rng = np.random.default_rng(seed)
        D1 = np.zeros((len(f), 128), np.float32); D2 = np.zeros((len(f), 128), np.float32)
        for m_ in range(128):
            clr = np.zeros_like(C)
            for j in range(4):
                gm = rng.gamma(C[:, j] + 0.5); l = np.log2(gm / gm.sum()); clr[:, j] = l - l.mean()
            D1[:, m_] = clr[:, 0] - clr[:, 2]; D2[:, m_] = clr[:, 1] - clr[:, 3]
        a1, a2 = D1.mean(1), D2.mean(1)
        r_ = float(sp(a1, a2).statistic)
        agree.append(r_); ceil.append(sb(r_))
        mm = lab.merge(pd.DataFrame({"sgRNA": f.sgRNA, "a": (a1 + a2) / 2}), on="sgRNA")
        rho.append(abs(float(sp(mm.y, mm.a).statistic)))
    chk(P + "Dirichlet-CLR estimate (prior 0.5, 128 draws, five seeds): replicate agreement", float(np.mean(agree)), 0.798, 3)
    chk(P + "... ceiling", float(np.mean(ceil)), 0.942, 3)
    chk(P + "... spread of the ceiling over the five seeds is below 0.001", float(np.ptp(ceil) < 0.001), 1, 0)
    chk(P + "... |rho| with the released score", float(np.mean(rho)), 0.993, 3)
    chk(P + "... its ceiling is below the plain log-ratio's (so 0.946 is not a lower bound)", float(np.mean(ceil) < arm["ceiling"]), 1, 0)
    tc = pd.read_csv(OUT / "tune_confirm.csv").set_index("arm")
    chk(P + "gap to the ceiling at the tuned model on the CONFIRM genes", float(arm["ceiling"] - tc.loc["d099x", "rho"]), 0.22, 2)
    chk(P + "gap to the ceiling at the frozen champion on the CONFIRM genes", float(arm["ceiling"] - tc.loc["champion", "rho"]), 0.24, 2)
    fa = pd.read_csv(OUT / "family_a_at_tuned_summary.csv").set_index("comparison")
    chk(P + "gap to the ceiling at the best single tuned model (gene-grouped CV)", float(arm["ceiling"] - fa.loc["family A increment, d099x", "with_a"]), 0.215, 3)
    hal = config.EXTERNAL / "crisprHAL" / "data"
    tr = pd.read_csv(hal / "WT-SpCas9_training_data.csv", header=None)[0].astype(str).str.upper().str[189:209]
    te = pd.read_csv(hal / "WT-SpCas9_testing_data.csv", header=None)[0].astype(str).str.upper().str[189:209]
    chk(P + "rows in crisprHAL 2's released WT-SpCas9 files", float(len(tr) + len(te)), 33743, 0)
    chk(P + "distinct guides in them", float(len(set(tr) | set(te))), 33567, 0)
    chk(P + "distinct test guides / training guides not in the test file", float(len(set(te))), 6737, 0)
    chk(P + "... training guides after removing those in the test file", float(len(set(tr) - set(te))), 26830, 0)


def _positions(chk, RES):
    print("R3 positions: removing a protospacer position, and forcing its base")
    # importance_positions_ablate.csv: one row per (seed, fold, depth, position, arm); arm "none" is the undropped
    # baseline, "position" drops every column that is a function of the position, "random" drops as many columns
    # drawn uniformly from all 6,517. Losses are paired within (seed, fold, depth).
    a = pd.read_csv(RES / "importance_positions_ablate.csv")
    key = ["seed", "fold", "depth"]
    bl = a[a.arm == "none"].set_index(key).spearman
    def loss(name):
        d = a[a.arm == name].copy()
        d["loss"] = bl.reindex(pd.MultiIndex.from_frame(d[key])).to_numpy() - d.spearman.to_numpy()
        return d
    pos, ran = loss("position"), loss("random")
    chk(P + "positions: baseline rho at depth 4 (curated cohort, 15 folds)", float(a[(a.arm == "none") & (a.depth == 4)].spearman.mean()), 0.7085, 4)
    chk(P + "positions: baseline rho at depth 8", float(a[(a.arm == "none") & (a.depth == 8)].spearman.mean()), 0.7097, 4)
    chk(P + "positions: columns dropped with position 20", float(pos[pos.position == 20].n_dropped.max()), 355, 0)
    chk(P + "positions: columns dropped with position 11 (a middle position)", float(pos[pos.position == 11].n_dropped.max()), 1287, 0)
    for q, d, want in ((20, 4, 0.1120), (20, 8, 0.1190), (18, 4, 0.0698), (14, 4, 0.0170), (4, 4, 0.0048), (7, 4, 0.0005), (7, 8, 0.0002)):
        chk(P + f"positions: rho lost by dropping position {q} at depth {d}", float(pos[(pos.position == q) & (pos.depth == d)].loss.mean()), want, 4)
    for q, d, want in ((20, 4, 0.0012), (20, 8, 0.0009), (18, 4, 0.0012), (14, 4, 0.0028), (4, 4, 0.0028)):
        chk(P + f"positions: rho lost by dropping as many random columns ({q}, depth {d})", float(ran[(ran.position == q) & (ran.depth == d)].loss.mean()), want, 4)
    for q, d, want in ((20, 4, 0.1108), (20, 8, 0.1181), (18, 4, 0.0686), (14, 4, 0.0142), (4, 4, 0.0020)):
        j = pd.concat([pos[(pos.position == q) & (pos.depth == d)].set_index(["seed", "fold"]).loss.rename("p"),
                       ran[(ran.position == q) & (ran.depth == d)].set_index(["seed", "fold"]).loss.rename("r")], axis=1).dropna()
        e = j.p - j.r
        chk(P + f"positions: paired excess over the matched control, position {q} at depth {d}", float(e.mean()), want, 4)
        if (q, d) == (20, 4):
            chk(P + "... its 1.96 SE interval, low", float(e.mean() - 1.96 * e.std(ddof=1) / len(e) ** 0.5), 0.1095, 4)
            chk(P + "... high", float(e.mean() + 1.96 * e.std(ddof=1) / len(e) ** 0.5), 0.1121, 4)
            chk(P + "... folds in which the positional drop costs more", float((j.p > j.r).sum()), 15, 0)
            chk(P + "... folds in which the random drop beats the undropped baseline", float((j.r < 0).sum()), 3, 0)
            chk(P + "... the same at depth 8", float((loss("random").pipe(lambda d: d[(d.position == 20) & (d.depth == 8)]).loss < 0).sum()), 6, 0)
            chk(P + "positions: ratio of the positional loss to its matched control, position 20 at depth 4", float(j.p.mean() / j.r.mean()), 93, 0)
    j8 = pd.concat([pos[(pos.position == 20) & (pos.depth == 8)].set_index(["seed", "fold"]).loss.rename("p"),
                    ran[(ran.position == 20) & (ran.depth == 8)].set_index(["seed", "fold"]).loss.rename("r")], axis=1).dropna()
    chk(P + "positions: the same ratio at depth 8", float(j8.p.mean() / j8.r.mean()), 133, 0)
    chk(P + "positions: the leak check at position 20 (4-class accuracy off the survivors)", float(pos[pos.position == 20].leak_accuracy.mean()), 0.3622, 4)
    chk(P + "positions: the largest leak of the 20, which is position 20's own", float(pos.groupby("position").leak_accuracy.mean().max()), 0.3622, 4)
    # The majority rate the leak is compared against is a property of the cohort's base composition, not of any fit:
    # `_pos_majority` runs over all 33,567 rows rather than the held-out ones, so it is recomputed here, not stored.
    from .hooks import _pos_cohort, _pos_majority
    _codes = _pos_cohort()[3]
    _leak = pos.groupby("position").leak_accuracy.mean()
    _resid = (_leak - pd.Series({p: _pos_majority(_codes[:, p - 1]) for p in _leak.index})) * 100
    chk(P + "positions: positions the leak is measured at", float(len(_leak)), 20, 0)
    chk(P + "positions: majority rate at position 20, over the whole cohort", float(_pos_majority(_codes[:, 19])), 0.3069, 4)
    chk(P + "positions:   its leak above that majority (percentage points)", float(_resid[20]), 5.535, 3)
    chk(P + "positions:   the position whose leak sits closest to its majority", float(_resid.idxmin()), 20, 0)
    chk(P + "positions: the position whose leak sits furthest above it", float(_resid.idxmax()), 7, 0)
    chk(P + "positions:   that largest residual (percentage points)", float(_resid.max()), 9.02, 2)

    # importance_positions_profile.csv: one row per (seed, fold, position); mean_range_sd is the mean over held-out
    # guides of the spread of the prediction across the four forced bases, in SD of the label.
    pr = pd.read_csv(RES / "importance_positions_profile.csv")
    rng = pr.groupby("position").mean_range_sd.mean()
    chk(P + "positions: counterfactual range at position 20 (SD of the label)", float(rng[20]), 0.7916, 4)
    chk(P + "positions: at position 18", float(rng[18]), 0.6109, 4)
    chk(P + "positions: at position 7, the narrowest", float(rng.min()), 0.0413, 4)
    w = pr.pivot_table(index=["seed", "fold"], columns="position", values="mean_range_sd")
    chk(P + "positions: folds in which position 20 is the widest", float((w.idxmax(axis=1) == 20).sum()), 15, 0)
    chk(P + "positions: its narrowest margin over the runner-up", float((w[20] - w.drop(columns=20).max(axis=1)).min()), 0.1606, 4)
    for d, want in ((4, 0.905), (8, 0.916)):
        L = pos[pos.depth == d].groupby("position").loss.mean()
        chk(P + f"positions: ablation loss against counterfactual range, depth {d} (Spearman)", float(spearmanr(L, rng.reindex(L.index)).statistic), want, 3)
    # The flat PAM-distal end, restated on three seeds (12 Dec): position 7 is no longer the only position that is not
    # worse in every fold, so the counts are pinned rather than the uniqueness claim the single-seed run supported.
    for d, want in ((4, 10), (8, 9)):
        chk(P + f"positions: folds in which dropping position 7 costs anything, depth {d}",
            float((pos[(pos.position == 7) & (pos.depth == d)].loss > 0).sum()), want, 0)
    for d, want in ((4, 4), (8, 7)):
        chk(P + f"positions: positions not worse in every one of the 15 folds, depth {d}",
            float((~pos[pos.depth == d].groupby("position").loss.apply(lambda x: (x > 0).all())).sum()), want, 0)
    chk(P + "positions: depth 4 against depth 8 (Spearman)",
        float(spearmanr(pos[pos.depth == 4].groupby("position").loss.mean(), pos[pos.depth == 8].groupby("position").loss.mean()).statistic), 0.994, 3)

    # importance_positions_compare.csv: the counterfactual effect of each base beside the model-free marginal one.
    c = pd.read_csv(RES / "importance_positions_compare.csv")
    c20 = c[c.position == 20].set_index("base")
    for b, want in (("A", 0.2278), ("C", -0.2002), ("G", -0.3485), ("T", 0.3209)):
        chk(P + f"positions: counterfactual effect of {b} at position 20 (SD)", float(c20.loc[b, "counterfactual_sd"]), want, 4)
    chk(P + "positions: spread of the four counterfactual effects at position 20", float(c20.counterfactual_sd.max() - c20.counterfactual_sd.min()), 0.6693, 4)
    chk(P + "... and of the four marginal ones (mechanism_position_base.csv)", float(c20.marginal_sd.max() - c20.marginal_sd.min()), 0.6694, 4)
    chk(P + "... bases on which the two agree in sign at position 20", float(c20.same_sign.sum()), 4, 0)
    chk(P + "positions: largest |counterfactual - marginal| at position 20 (SD)", float((c20.counterfactual_sd - c20.marginal_sd).abs().max()), 0.0580, 4)
    chk(P + "positions: largest across-fold SD of those four", float(c20.counterfactual_sd_across_folds.max()), 0.0059, 4)

    # importance_positions_audit.csv: the structural checks the substitution rests on, each with its own expectation.
    au = pd.read_csv(RES / "importance_positions_audit.csv")
    chk(P + "positions: audit checks that pass", float(au.ok.sum()), float(len(au)), 0)
    g = lambda frag: float(au[au.check.str.contains(frag, regex=False)].value.iloc[0])
    chk(P + "positions: maximum rebuild error over 800 columns x 800 guides", g("rebuilt bit for bit"), 0.0, 6)
    chk(P + "positions: family-A columns that read the protospacer", g("flank columns that read"), 4, 0)
    chk(P + "positions: columns a function of position 20", g("a function of position 20"), 355, 0)
    chk(P + "... of them V indicators", g("V indicators (340 possible"), 338, 0)
    chk(P + "... of them quantum descriptors", g("quantum descriptors"), 17, 0)

    # importance_positions_shipped.csv: the two shipped artifacts swept over their own training rows.
    sh = pd.read_csv(RES / "importance_positions_shipped.csv")
    sw = sh.pivot_table(index="position", columns="model", values="mean_range_sd")
    chk(P + "positions: shipped facer_default at position 20 (own training rows)", float(sw.loc[20, "facer_default"]), 0.7926, 4)
    chk(P + "... its distance from the held-out refits", float(abs(sw.loc[20, "facer_default"] - rng[20])), 0.0011, 4)
    chk(P + "positions: shipped facer at position 20", float(sw.loc[20, "facer"]), 0.8535, 4)
    chk(P + "positions: both artifacts rank position 20 first", float((sw.idxmax() == 20).all()), 1, 0)

    # the cohort holds no two guides differing at a single position, so the substitution extrapolates
    from .hooks import load_curated_index
    ix = load_curated_index()
    proto = ix["protospacer"].astype(str)
    chk(P + "positions: distinct protospacers in the curated cohort", float(proto.nunique()), 33567, 0)
    for q in (20, 18, 1):
        stem = proto.str[:q - 1] + "." + proto.str[q:]
        chk(P + f"positions: guide pairs differing only at position {q}", float((proto.groupby(stem).nunique() > 1).sum()), 0, 0)


def run(chk):
    """Run every check of review R3 through `chk(label, got, claimed, dec)`."""
    RES = OUT                 # the fork's results/
    _importance(chk, RES)
    _positions(chk, RES)
    _interp_extra(chk, RES)
    _shuffle(chk)        # re-runs the flank-edit refits (about a minute)
    _compare(chk, RES)
    _ceiling(chk, RES)   # the ALDEx2 re-implementation (about a minute)


# ---------------------------------------------------------------------------------------------------------------------------
if __name__ == "__main__":
    from .standalone import run_alone
    run_alone(run, "report")
