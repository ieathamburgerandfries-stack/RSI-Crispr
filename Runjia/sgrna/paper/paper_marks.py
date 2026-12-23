"""Audit of `PAPER_EDITS.md`: every number that file states about a marked (♄) or written-in (🜸) sentence of the paper, recomputed from the stored file it came from.

`PAPER_EDITS.md` says what is wrong with each marked sentence of the shared Doc, and the argument is carried by numbers read out of
`results/`. Those numbers are not in the paper and several are in no other document, so without this module they would be the only
unaudited figures the project writes down. Each check here recomputes one of them from its file by the route the entry claims.

The paper's own figures are not re-checked here: `paper_numbers*` and `report_checks_*` already recompute the numbers the Doc and
PROGRESS_REPORT quote. What this module covers is the *comparison* each entry makes -- the family the main table leaves out, the window
cell the search chose, the arm whose interval straddles zero -- and the protocol facts that the entries rest on (how many folds and
seeds a source file holds, which library fitted it).

Numbers quoted from the paper itself (a table cell, a sentence) sit in `<!-- quoted -->` blocks in `PAPER_EDITS.md` and are exempt from
the document-token rule in `verify_numbers`, so they are not pinned here either: the defect being reported is that the paper says them.
Three figures of the human arm (Appendix F.6.1 and F.6.3) and the five rows of Appendix E.6 come from the teammates' files, which the
fork does not track; `PAPER_EDITS.md` quotes those from the paper and names the shared file, so nothing here reads them.

    ./run_ext.sh sgrna.paper.paper_marks

Same idiom as `report_checks_R8`: `run(chk)` takes `chk(label, got, claimed, dec)` (pass when |got - claimed| <= half a unit in the last
quoted digit); `got` is computed from a file, `claimed` is the value exactly as `PAPER_EDITS.md` writes it. Labels start 'paper marks: '
and name the entry of Part 2 they belong to.

`PAPER_EDITS.md` lists only what is still outstanding, so most labels here no longer have an entry beside them: an entry leaves that file
once its sentence has been corrected, and its checks stay here so the figures it rested on remain audited. The labels that still back an open
entry are `[19]`, `[26]`, `[27]`, `[28]` and `[30]`; entry 31, the figure list, states no number of its own. Eight entries are
open, carrying ten ♄ -- eight in the report tab and two in the appendix -- and ten 🜸: three in the report tab, placed by the
authors on 19 December, and seven in the appendix, five of them the authors' and two heading the figure list written from this
side on 20 December (sections 146 and 148). Counted from a full read
of the Doc on 20 December, after the authors rewrote all five written-from-here passages on 19 December,
after Table 9's first row was marked, and after the seven marks on the new reference entries were taken off again;
the one without a label of its own is 11, whose figures are the kingdom-transfer ones pinned under `[16]` and, since 15 December, `[27]`. Every other label pins a figure whose sentence is now right, which is a reason to keep checking it, not to
stop. Entry 15's two figures are pinned by `report_checks_R1` and `paper_numbers_A` rather than here, and entry 29's by `report_checks_R6`,
Table 12's cold-start column having become the paper's own numbers on 18 December, and the lowest flank-GC decile,
quoted differently by the paper and by PROGRESS_REPORT, is reconciled under the label `[decile]`.

A 🜸 passage is the opposite case: appendix D.4's note and table were written from this side, on instruction, so
their figures *are* the paper's and are pinned here anyway -- the passage was to be rewritten by a person, and the rewrite must not change what
the numbers say. No 🜸 is left in the Doc, but the pins stay: what they guard is the numbers surviving a rewrite, which is as true after the
mark comes off as before. The checks labelled `[S11]` cover both of its columns, the three comparison statistics the note quotes, and the search depth
each row claims.

The cohort and protocol behind each number, because the same value recurs for different quantities:

    curated     crisprHAL 2's 33,567-guide release, base 6,169 columns, whole-gene folds, 3 seeds x 5 folds
                (`ablation_paper_folds_summary.csv`, `curated_joint.csv`); the window arms are the same folds on seed 41 alone
                (`flank_scale_summary.csv`, `flank_window_tune_summary.csv`)
    published   Noshay et al.'s 13,880-row matrix, 6,232 columns, five random-row folds on five seeds (`ablation_main.csv`,
                `gc_strata_ablation.csv`, `shift_null.csv`)
    transfer    one LightGBM fit per seed on the whole source screen, scored on the whole target screen (`transfer_model.csv`), against
                five random-row folds inside the target screen (`transfer.csv`)
    human       Noshay et al.'s human matrix, 16,490 rows and 13,138 distinct 20-mers: five random-row folds on seed 41
                (`folds_human_base_cv.csv`, `folds_human_base_plus_a_flank.csv`) against twin-grouped folds, 3 seeds x 5
                (`human_shape_ablation_twin.csv`)
    kingdom     the columns the E. coli and human matrices share, champion settings, test rows resampled 2,000 times
                (`kingdom_transfer_boot.csv`), against the teammate's own bootstrap over all 6,216 shared columns, which is what
                Table 9's first row now quotes (`Jacky/human-boundary/results/cross_kingdom_bootstrap.json`)

Run:
    ./run_ext.sh sgrna.paper.paper_marks      # this module's checks alone (`standalone.run_alone`): one line per check, then the totals; exit 1 on a mismatch

Flags: none. `verify_numbers` calls `run(chk)`, so `./run_audit.sh` covers these too.

Reads:   results/ (the fork's): ablation_main.csv, ablation_paper_folds_summary.csv, curated_joint.csv, flank_scale_summary.csv,
         flank_window_tune_summary.csv, folds_human_base_cv.csv, folds_human_base_plus_a_flank.csv, gc_strata_ablation.csv,
         human_shape_ablation_twin.csv, kingdom_transfer_boot.csv, lgb_vs_xgb.csv, lgb_vs_xgb_confirm.csv, mix_cat_stage1.csv,
         mix_lgb_stage1.csv, shift_null.csv, transfer.csv, transfer_esp_unseen_guides.csv, transfer_model.csv, tune_stage1.csv
         Also hypotheses_h2_curve.csv, hypotheses_followup_concentration.csv and signal_decile.csv for the decile reconciliation,
         results/tune_configs.json for which configuration the unsearched arm is, and data/interim/features/i_shape.csv, where the
         features have been built: entry 23 counts its columns as well as deriving them.
Writes:  nothing.
"""
from __future__ import annotations

import json
import pandas as pd

from .. import config
from ..common import OUT

P = "paper marks: "

# The code files the appendix's "Codes used:" lines name, in its own order, quoted from the Doc on 9 December 2026. Entry 19 rests on
# these resolving: a reader who follows the appendix has to be able to find each one.
CITED_CODE = ("build_guide_index.py", "genome.py", "qct.py", "config.py", "a_flank.py", "a_flank_fast.pyw", "__init__.py",
              "build_features.py", "b_energy.py", "c_folding.py", "d_mechanics.py", "e_nucleoid.py", "f_methylation.py",
              "g_transcription.py", "h_offtarget.py", "i_shape.py", "shape_build.py", "dnashape.py", "geom.py", "j_periodicity.py",
              "d_supercoiling.py", "run_ablation.py", "curated_ablation.py", "family_a_controls.py", "run_human_boundary.py",
              "run_human_strand_audit.py")


def run(chk) -> None:
    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entry 1 (closed: the exception is stated in the Doc): which protocol each main table is on. The Methods state whole-gene folds and three seeds; these are the files.
    am = pd.read_csv(OUT / "ablation_main.csv").set_index("experiment")
    chk(P + "[1] Tables 2 and 9 (published matrix): folds behind the baseline arm, five seeds x five random rows",
        float(am.loc["baseline", "folds_done"]), 25, 0)
    fs = pd.read_csv(OUT / "flank_scale_summary.csv").set_index("arm")
    chk(P + "[1] Table 5 (flank composition): seeds behind the GC window sweep, three since 7 December", float(fs.loc["gc W=250", "seeds"]), 3, 0)
    chk(P + "[1]   and behind every arm of its parts window and partition", float(fs[fs.part.isin(("window", "partition"))].seeds.min()), 3, 0)
    chk(P + "[1] Table 4 (genomic offsets): seeds behind the reach ladder", float(fs.loc["family A window shifted 1", "seeds"]), 3, 0)
    # Which configuration the "Untuned FACER" row of Tables 11 and 12 is: the frozen baseline that ships as
    # configuration `champion`, not XGBoost's own defaults. Five of the library's ten settings differ (depth, learning
    # rate, trees, subsample and colsample), and the 300-column budget beside them is not a library setting at all.
    _fd = json.loads((OUT / "tune_configs.json").read_text())["champion"]      # byte for byte what `models/facer_default.json` held until 21 December
    _lib = dict(max_depth=6, learning_rate=0.3, n_estimators=100, subsample=1.0, colsample_bytree=1.0,
                min_child_weight=1, reg_lambda=1.0, reg_alpha=0.0, gamma=0.0, max_bin=256)
    chk(P + "[1] the unsearched configuration's settings that differ from XGBoost's library defaults",
        float(sum(_fd[k] != v for k, v in _lib.items())), 5, 0)
    chk(P + "[1]   and the settings the library would have agreed on", float(sum(_fd[k] == v for k, v in _lib.items())), 5, 0)
    for _k, _v in (("n_estimators", 400), ("max_depth", 4), ("learning_rate", 0.05), ("nf", 300)):
        chk(P + f"[1]   the frozen baseline's {_k}", float(_fd[_k]), _v, 3)
    tm = pd.read_csv(OUT / "transfer_model.csv")
    chk(P + "[1] Table 7 (transfer): fits by a library other than XGBoost", float((tm.model != "lightgbm").sum()), 0, 0)
    hb = pd.read_csv(OUT / "folds_human_base_cv.csv")
    chk(P + "[1] Table 8, random-row row (human): folds", float(len(hb)), 5, 0)
    chk(P + "[1] Table 8, random-row row (human): seeds", float(hb.seed.nunique()), 1, 0)
    tw = pd.read_csv(OUT / "human_shape_ablation_twin.csv").set_index("arm")
    chk(P + "[1] Table 8, guide-grouped row (human): folds",
        float(len(str(tw.loc["h_base", "fold_rho"]).split(";"))), 15, 0)

    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entry 4 (closed: the note names the four omitted families): the families Table 3 leaves out, same file and protocol as the families it keeps.
    ab = pd.read_csv(OUT / "ablation_paper_folds_summary.csv").set_index("family")
    g = ab["gain_same_selection"]
    for fam, claimed in (("d_supercoiling", 0.1363), ("i_shape", 0.1174), ("e_nucleoid", 0.0651), ("g_transcription", 0.0455)):
        chk(P + f"[4] curated, whole-gene folds: increment of {fam}, a family Table 3 omits", float(g[fam]), claimed, 4)
    kept = ("b_energy", "c_folding", "f_methylation", "j_periodicity", "h_offtarget")
    chk(P + "[4] curated: largest increment Table 3 does keep besides A and D", float(g[list(kept)].max()), 0.0181, 4)
    chk(P + "[4] curated: omitted families whose increment beats every kept one besides A and D",
        float((g[["d_supercoiling", "i_shape", "e_nucleoid", "g_transcription"]] > g[list(kept)].max()).sum()), 4, 0)

    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entry 10 (closed: the sentence now says what was tested): the structural mechanism, measured. Shape beyond family A against measured supercoiling beyond family A.
    # These two were pinned until 23 December as `curated_joint.csv` minus this file's family A rho -- a random-row arm minus a whole-gene baseline, which is
    # not a quantity. The pin passed because its expected value had been derived from the same subtraction. `paper_folds_on_a` measures the arms directly, on
    # these folds, against a family A baseline refit through the same code, so the reading below is one protocol throughout and carries a paired interval.
    oa = pd.read_csv(OUT / "ablation_on_a_paper_folds_summary.csv").set_index("family")
    a_rho = float(ab.loc["a_flank", "rho"])
    chk(P + "[10] curated: family A alone", a_rho, 0.7074, 4)
    chk(P + "[10] curated: the refit family A baseline agrees with it", float(oa["base_a_rho"].iloc[0]), a_rho, 4)
    for _fam, _lab, _g, _lo, _hi, _pos in (("i_shape", "DNA shape (I)", 0.0001, -0.0014, 0.0016, 9),
                                           ("d_supercoiling", "measured supercoiling (K)", 0.0238, 0.0224, 0.0251, 15)):
        chk(P + f"[10] curated: {_lab} on top of family A", float(oa.loc[_fam, "gain_on_a"]), _g, 4)
        chk(P + f"[10]   its interval, low", float(oa.loc[_fam, "gain_on_a_lo"]), _lo, 4)
        chk(P + f"[10]   its interval, high", float(oa.loc[_fam, "gain_on_a_hi"]), _hi, 4)
        chk(P + f"[10]   folds of 15 that move the right way", float(oa.loc[_fam, "folds_positive"]), _pos, 0)

    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entry 9 (closed: the ranking holds, the in-plateau maximum does not): "GC is the most informative descriptor". Since 7 December every window arm has three seeds, so both halves of the
    # ranking are paired over 15 folds: GC against the four base fractions at the nine windows they share, and the 200 nt cell against
    # its neighbours. The seed-41 cells of the asymmetric search are kept beside them, because the search is what chose 200 nt.
    import numpy as _np
    from scipy.stats import t as _t
    _fsd = pd.read_csv(OUT / "flank_scale.csv")
    _b = _fsd[_fsd.arm == "base"].set_index(["seed", "fold"]).rho
    _g = lambda arm: (_fsd[_fsd.arm == arm].set_index(["seed", "fold"]).rho - _b).dropna()
    _ci = lambda v: (float(v.mean()), float(v.mean() - _t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / _np.sqrt(len(v))),
                     float(v.mean() + _t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / _np.sqrt(len(v))))
    w = pd.read_csv(OUT / "flank_window_tune_summary.csv").set_index("arm")
    chk(P + "[9] curated, seed 41: GC gain at the 200 nt cell the search chose", float(w.loc["gc up=200 down=200", "gain_41"]), 0.1063, 4)
    chk(P + "[9]   its margin over the 250 nt cell on those five folds", float(w.loc["gc up=200 down=200", "minus_250_250_41"]), 0.0015, 4)
    chk(P + "[9] curated, three seeds: GC at 200 nt, the highest of the 14 windows", _ci(_g("gc W=200"))[0], 0.1062, 4)
    chk(P + "[9]   its margin over 250 nt, paired over the 15 folds", _ci(_g("gc W=200") - _g("gc W=250"))[0], 0.0005, 4)
    chk(P + "[9]     the interval's lower end (it contains zero)", _ci(_g("gc W=200") - _g("gc W=250"))[1], -0.0004, 4)
    chk(P + "[9]     upper end", _ci(_g("gc W=200") - _g("gc W=250"))[2], 0.0013, 4)
    chk(P + "[9] curated, three seeds: GC at 250 nt", _ci(_g("gc W=250"))[0], 0.1057, 4)
    chk(P + "[9]   the four base fractions at the same window", _ci(_g("base4 W=250"))[0], 0.1027, 4)
    chk(P + "[9]   GC minus the four fractions there, paired", _ci(_g("gc W=250") - _g("base4 W=250"))[0], 0.0030, 4)
    chk(P + "[9]     lower end of that interval (clear of zero)", _ci(_g("gc W=250") - _g("base4 W=250"))[1], 0.0020, 4)
    chk(P + "[9]     upper end", _ci(_g("gc W=250") - _g("base4 W=250"))[2], 0.0040, 4)
    # [26] Table 11, after the LightGBM and CatBoost rows were added on instruction and the whole rho column
    # was taken to four decimals: every cell of it, recomputed from the file that arm lives in. The three tuned
    # arms are a tie, so the precision matters -- at three decimals all three read 0.724 and the table used to
    # truncate the shipped model's to 0.723, which would have shown a 0.001 loss that is not there.
    _t11 = pd.read_csv(OUT / "lgb_vs_xgb.csv").set_index("model")
    _gg3 = pd.read_csv(OUT / "gene_grouped_vs_crisprhal.csv")
    _gg3 = _gg3[_gg3.seeds == 3].set_index("model")
    _bm = pd.read_csv(OUT / "boostmec_released.csv")
    for _label, _got, _want in (
            ("Untuned FACER", float(_gg3.loc["FACER default", "mean"]), 0.7074),
            ("Tuned FACER", float(_gg3.loc["FACER tuned", "mean"]), 0.7236),
            ("LightGBM (tuned), lgb045x", float(_t11.loc["lgb045x", "mean"]), 0.7237),
            ("CatBoost (tuned), cat167x", float(_t11.loc["cat167x", "mean"]), 0.7243),
            ("BoostMEC (retrained)", float(_bm.rho.mean()), 0.6201),
            ("crisprHAL 2 (retrained)", float(_gg3.loc["FACER default", "crisprhal_mean"]), 0.6933)):
        chk(P + f"[26] Table 11: {_label}", _got, _want, 4)
    chk(P + "[26] Table 11: folds behind every row, the standard protocol", float(len(_bm)), 15, 0)
    chk(P + "[26]   and the same count for the two rows added", float(_t11.loc["lgb045x", "n_folds"] + _t11.loc["cat167x", "n_folds"]), 30, 0)
    # the reason the rows cannot be read as a ranking
    chk(P + "[26] Table 11: the three tuned arms span", float(_t11.loc[["lgb045x", "FACER tuned", "cat167x"], "mean"].max()
                                                             - _t11.loc[["lgb045x", "FACER tuned", "cat167x"], "mean"].min()), 0.0007, 4)
    chk(P + "[26]   at three decimals all three would read this", float(round(float(_t11.loc["cat167x", "mean"]), 3)), 0.724, 3)

    # [24] (closed on 15 December: the two cells now give a range instead of a maximum, so the dash beside them is consistent
    # and both marks came off). What the cells say now is the span of the 14 window arms, and what they used to say is the
    # single largest of them; both are recomputed here the same way as every other cell of the table.
    for _desc, _W, _pt, _lo, _hi, _spanlo, _spanhi in (("purine", 5000, 0.0002, -0.0010, 0.0013, -0.0006, 0.0002),
                                                      ("amino", 250, 0.0006, -0.0002, 0.0014, -0.0006, 0.0006)):
        _ws = sorted(int(a.split("W=")[1]) for a in _fsd.arm.unique() if a.startswith(f"{_desc} W="))
        chk(P + f"[24] {_desc}: windows swept, as the GC row", float(len(_ws)), 14, 0)
        _pts = [_ci(_g(f"{_desc} W={W}")) for W in _ws]
        chk(P + f"[24]   the cell the table carries now, lower end of the span over those windows", min(c[0] for c in _pts), _spanlo, 4)
        chk(P + f"[24]     upper end, which is the maximum the cell used to give alone", max(c[0] for c in _pts), _spanhi, 4)
        chk(P + f"[24]   arms of the 14 whose interval contains zero, which is why no window is named", float(sum(c[1] < 0 < c[2] for c in _pts)), 14, 0)
        _best = max(_ws, key=lambda W: _ci(_g(f"{_desc} W={W}"))[0])
        chk(P + f"[24]   the window that maximum sits at, which the table still leaves blank", float(_best), _W, 0)
        chk(P + f"[24]   that maximum, the figure the table gave before this edit", _ci(_g(f"{_desc} W={_best}"))[0], _pt, 4)
        chk(P + f"[24]     lower end (the interval contains zero)", _ci(_g(f"{_desc} W={_best}"))[1], _lo, 4)
        chk(P + f"[24]     upper end", _ci(_g(f"{_desc} W={_best}"))[2], _hi, 4)
        chk(P + f"[24]   and it is not GC's 200 nt", float(_best == 200), 0, 0)
    # The caption was narrowed to "where a maximum is given" in the same batch, so the two rows it still covers are pinned
    # against the cells the Doc carries: both are 95% t-intervals over the same 15 folds as every other arm of the sweep.
    for _arm, _lab3, _pt3, _lo3, _hi3 in (("gc W=200", "GC at 200 nt", 0.1062, 0.1008, 0.1115),
                                          ("base4 W=250", "the four base fractions at 250 nt", 0.1027, 0.0973, 0.1081)):
        chk(P + f"[24] the rows the caption still covers, {_lab3}: the maximum", _ci(_g(_arm))[0], _pt3, 4)
        chk(P + f"[24]   its interval, lower end", _ci(_g(_arm))[1], _lo3, 4)
        chk(P + f"[24]   upper end", _ci(_g(_arm))[2], _hi3, 4)
        chk(P + f"[24]   folds behind it, as behind the two rows that no longer give one", float(len(_g(_arm))), 15, 0)
    # [25] D.2 says crisprHAL 2 is used as shipped for every re-run in that section, but the input-width runs
    # were at batch 256, and the batch alone costs this much on the two protocols where both batches were run.
    _ws = pd.read_csv(OUT / "crisprhal_wide_window_summary.csv").set_index("arm")
    _hr = pd.read_csv(OUT / "crisprhal_rerun.csv")
    _pub = _hr[(_hr.arm == "our_folds") & (_hr.seed == 41)].spearman
    chk(P + "[25] 378 nt at batch 256, five random-row folds", float(_ws.loc["native_378", "crisprhal_mean"]), 0.6810, 4)
    chk(P + "[25]   the same folds at the published batch of 1,024", float(_pub.mean()), 0.6971, 4)
    chk(P + "[25]   so the batch alone costs", float(_ws.loc["native_378", "crisprhal_mean"] - _pub.mean()), -0.0161, 4)
    _gg = pd.read_csv(OUT / "gene_grouped_vs_crisprhal.csv")
    _gg = _gg[_gg.seeds == 1]
    _g256 = float(_gg[_gg.against.str.contains("256")].crisprhal_mean.iloc[0])
    _g1024 = float(_gg[_gg.against == "crisprHAL 2"].crisprhal_mean.iloc[0])
    chk(P + "[25] whole-gene folds at batch 256", _g256, 0.6796, 4)
    chk(P + "[25]   and at the published batch", _g1024, 0.6928, 4)
    chk(P + "[25]   the same cost on that protocol", _g256 - _g1024, -0.0131, 4)

    # [17] Appendix F.3's provenance row. Its own figure is a correct quotation of the aligned-flank file, which is why the row
    # was re-pointed at Table 9's Family A rows on 15 December rather than deleted; what it cannot be is the source of Table 9's
    # first row, whose pair comes from the teammate's bootstrap (pinned under [16]) and which that file has no interval for.
    _jh = config.ROOT / "RSI-Crispr" / "Jacky" / "human-boundary" / "results"
    if (_jh / "family_a_kingdom_transfer.csv").is_file():
        _af = pd.read_csv(_jh / "family_a_kingdom_transfer.csv").set_index("arm")
        chk(P + "[17] aligned-flank file, base columns, E. coli -> human: the row's own figure", float(_af.loc["base", "ecoli_to_human"]), -0.0489, 4)
        chk(P + "[17]   arms in that file", float(len(_af)), 4, 0)
        chk(P + "[17]   columns in it that carry an interval of any kind",
            float(sum(any(k in c for k in ("_lo", "_hi", "ci_", "sd", "se")) for c in _af.reset_index().columns)), 0, 0)

    # [27] Table 9. On 15 December the teammate published a percentile bootstrap of every arm of the aligned-flank file
    # (`family_a_kingdom_transfer_bootstrap_ci.csv`, 2,000 resamples of frozen predictions, seed 41), which is what the three
    # Family A rows had never had. Those intervals were filled in on instruction; the baseline's human -> E. coli cell was
    # marked instead, because the figure the paper gives there is the earlier `cross_kingdom_bootstrap.json` pair, and this
    # run of the same transfer puts it an order of magnitude nearer zero with an interval that contains it.
    _jh2 = config.ROOT / "RSI-Crispr" / "Jacky" / "human-boundary" / "results"
    if (_jh2 / "family_a_kingdom_transfer_bootstrap_ci.csv").is_file():
        _bt = pd.read_csv(_jh2 / "family_a_kingdom_transfer_bootstrap_ci.csv").set_index(["arm", "direction"])
        chk(P + "[27] Table 9: resamples behind every interval", float(_bt.n_boot.max()), 2000, 0)
        for _arm, _dir, _lab4, _pt4, _lo4, _hi4 in (
                ("base", "ecoli_to_human", "baseline, E. coli -> human", -0.049, -0.064, -0.034),
                ("base", "human_to_ecoli", "baseline, human -> E. coli (the marked cell)", -0.010, -0.026, +0.007),
                ("a_flank", "ecoli_to_human", "family A alone, E. coli -> human", +0.042, +0.027, +0.056),
                ("a_flank", "human_to_ecoli", "family A alone, human -> E. coli", +0.108, +0.092, +0.125),
                ("base+a_flank", "ecoli_to_human", "baseline + A, E. coli -> human", +0.022, +0.007, +0.037),
                ("base+a_flank", "human_to_ecoli", "baseline + A, human -> E. coli", +0.017, -0.000, +0.034),
                ("base+a_flank_human_fitted", "human_to_ecoli", "baseline + A fitted on human, human -> E. coli", -0.009, -0.026, +0.007)):
            chk(P + f"[27]   {_lab4}", float(_bt.loc[(_arm, _dir), "published_point"]), _pt4, 3)
            chk(P + f"[27]     lower end", float(_bt.loc[(_arm, _dir), "ci_lo"]), _lo4, 3)
            chk(P + f"[27]     upper end", float(_bt.loc[(_arm, _dir), "ci_hi"]), _hi4, 3)
        chk(P + "[27]   the marked direction: its interval reaches above zero (1 = yes)",
            float(_bt.loc[("base", "human_to_ecoli"), "ci_hi"] > 0), 1, 0)
        # What the row gives instead is the earlier bootstrap, which is a different fit of the same transfer and not the
        # file the appendix names for the row. The two agree in one direction and not in the other, which is the mark.
        _ck = config.ROOT / "RSI-Crispr" / "Jacky" / "human-boundary" / "results" / "cross_kingdom_bootstrap.json"
        if _ck.is_file():
            _old = {t["name"]: t for t in json.loads(_ck.read_text())["transfers"]}
            for _nm, _lab5, _pt5, _lo5, _hi5 in (("ecoli_to_human", "E. coli -> human", -0.048, -0.062, -0.033),
                                                 ("human_to_ecoli", "human -> E. coli", -0.056, -0.073, -0.038)):
                chk(P + f"[27]   the row as the paper gives it, {_lab5}", float(_old[_nm]["point"]), _pt5, 3)
                chk(P + f"[27]     lower end", float(_old[_nm]["lo"]), _lo5, 3)
                chk(P + f"[27]     upper end", float(_old[_nm]["hi"]), _hi5, 3)
            for _nm, _arm6, _lab6, _d6 in (("ecoli_to_human", "base", "E. coli -> human", 0.0010),
                                           ("human_to_ecoli", "base", "human -> E. coli", -0.0454)):
                chk(P + f"[27]   {_lab6}: the two fits differ by",
                    float(_old[_nm]["point"] - _bt.loc[(_arm6, _nm), "published_point"]), _d6, 4)
            # On 18 December Appendix G's Table 9 line was corrected to name both files, one per row group, so a reader can see
            # the split. What makes the split matter rather than merely exist is pinned here: in one direction the two fits'
            # intervals have no point in common, and the rows do not even test on the same guides.
            chk(P + "[27]   human -> E. coli: the two intervals do not overlap (1 = they do not)",
                float(_old["human_to_ecoli"]["hi"] < _bt.loc[("base", "human_to_ecoli"), "ci_lo"]), 1, 0)
            chk(P + "[27]   E. coli -> human: the two intervals do overlap (1 = they do)",
                float(_old["ecoli_to_human"]["hi"] > _bt.loc[("base", "ecoli_to_human"), "ci_lo"]), 1, 0)
            _ckj = json.loads(_ck.read_text())
            chk(P + "[27]   first row's fit: shared columns", float(_ckj["n_shared_features"]), 6216, 0)
            chk(P + "[27]     E. coli guides", float(_ckj["n_ecoli"]), 13880, 0)
            chk(P + "[27]     human guides", float(_ckj["n_human"]), 17421, 0)
            if (_jh / "family_a_kingdom_transfer.csv").is_file():
                chk(P + "[27]   the other rows' fit: shared columns at the baseline arm", float(_af.loc["base", "n_shared"]), 6169, 0)
                chk(P + "[27]     E. coli guides", float(_af.loc["base", "n_ecoli"]), 13877, 0)
                chk(P + "[27]     human guides", float(_af.loc["base", "n_human"]), 16490, 0)
                chk(P + "[27]   the quoted row tests on this many more human guides",
                    float(_ckj["n_human"] - _af.loc["base", "n_human"]), 931, 0)

    # [28] Table 12's BoostMEC row. Each of its three cells quotes its file correctly, so nothing here re-checks the cells
    # themselves (`paper_numbers_D` pins the fit under [D15] and the size under its SIZE table). What is pinned is the entry's
    # claim that the three are not one measurement: the released artifact and the timed refit are different models, the quoted
    # fit time is the smaller of two in one file, and the column's uniform exclusion of featurisation is not uniform in effect.
    _inf28 = pd.read_csv(OUT / "cost_repeats_inference.csv")
    _fit28 = pd.read_csv(OUT / "cost_repeats_fit.csv")
    _sz28 = pd.read_csv(OUT / "model_size.csv").set_index("model")
    _ms = lambda m, b: float(_inf28[(_inf28.model == m) & (_inf28.batch == b)].ms_per_guide.median())
    _wall = lambda m: float(_fit28[_fit28.model == m].wall_seconds.median())
    # the five models the table compares (its other two rows are crisprHAL 2 on a card and one pre-filter arm; the untuned
    # row left the table on 19 December and stopped being quoted anywhere on 20 December, sections 147 and 148)
    _FIVE_INF = ("FACER tuned", "LightGBM (lgb045x)", "CatBoost (cat167x)", "crisprHAL 2", "BoostMEC")
    _FIVE_SZ = ("FACER tuned", "LightGBM (lgb045x)", "CatBoost (cat167x)", "crisprHAL 2", "BoostMEC (released)")
    chk(P + "[28] BoostMEC is the slowest of the five to predict at the table's batch of 100 (1 = yes)",
        float(max(_FIVE_INF, key=lambda m: _ms(m, 100)) == "BoostMEC"), 1, 0)
    chk(P + "[28]   times crisprHAL 2", _ms("BoostMEC", 100) / _ms("crisprHAL 2", 100), 2.3, 1)
    chk(P + "[28]   times FACER", _ms("BoostMEC", 100) / _ms("FACER tuned", 100), 34, 0)
    chk(P + "[28] BoostMEC is the largest of the five on disk (1 = yes)",
        float(max(_FIVE_SZ, key=lambda m: float(_sz28.loc[m, "bytes_file"])) == "BoostMEC (released)"), 1, 0)
    # the released artifact against the model that was timed: different data, different tree count, so different file size
    chk(P + "[28] the released artifact: trees", float(_sz28.loc["BoostMEC (released)", "trees"]), 1582, 0)
    chk(P + "[28]   guides it was fitted on", float(_sz28.loc["BoostMEC (released)", "n_train"]), 23902, 0)
    chk(P + "[28] the refit the table times: trees", float(_fit28[_fit28.model == "BoostMEC, final fit"].trees.median()), 898, 0)
    chk(P + "[28]   guides it was fitted on", float(_fit28[_fit28.model == "BoostMEC, final fit"].n_train.median()), 26853, 0)
    chk(P + "[28]   percent of the released artifact's trees",
        100 * float(_fit28[_fit28.model == "BoostMEC, final fit"].trees.median()) / float(_sz28.loc["BoostMEC (released)", "trees"]), 57, 0)
    # the two fit figures in one file: the same tree count, the larger one including the ten-fold search that fixes it
    chk(P + "[28] the quoted fit alone, s", _wall("BoostMEC, final fit"), 13.1, 1)
    chk(P + "[28]   with the ten-fold cross-validation that fixes the tree count, s", _wall("BoostMEC, with its tree count"), 29.3, 1)
    chk(P + "[28]   both rows carry the same tree count (1 = yes)",
        float(_fit28[_fit28.model == "BoostMEC, final fit"].trees.median()
              == _fit28[_fit28.model == "BoostMEC, with its tree count"].trees.median()), 1, 0)
    # what the column leaves out, at the per-guide rate the inference column measures at its largest batch
    _feat28 = lambda m: 26853 * _ms(m, 10000) / 1000
    chk(P + "[28] featurising the 26,853 training guides, FACER's path, s", _feat28("FACER tuned"), 2.6, 1)
    chk(P + "[28]   BoostMEC's path, s", _feat28("BoostMEC"), 86.1, 1)
    chk(P + "[28]   what the column leaves out, as a share of FACER's own fit", _feat28("FACER tuned") / _wall("FACER tuned"), 0.10, 2)
    chk(P + "[28] fitting from raw sequence, FACER, s", _feat28("FACER tuned") + _wall("FACER tuned"), 27.9, 1)
    chk(P + "[28]   BoostMEC, with its own tree count, s", _feat28("BoostMEC") + _wall("BoostMEC, with its tree count"), 115.5, 1)
    chk(P + "[28]   times apart that way", (_feat28("BoostMEC") + _wall("BoostMEC, with its tree count"))
        / (_feat28("FACER tuned") + _wall("FACER tuned")), 4.1, 1)
    chk(P + "[28]   and the row as printed makes BoostMEC this many times the faster",
        _wall("FACER tuned") / _wall("BoostMEC, final fit"), 1.92, 2)

    # [human+A] The appendix quotes the human baseline + A arm twice, and on 15 December the standard-protocol one was chosen
    # on instruction. F.5.3's anchor and Table S19 are the teammate's one-seed five-fold ladder, which the fork's own re-run of
    # that protocol reproduces; F.6.1 is the same arm repeated on three seeds, and names its file. The last row of Table S25 is
    # a different arm of the ladder that happens to agree with F.6.1's cell to four decimals, which is worth a pin of its own.
    if (_jh / "human_discovery_ladder.csv").is_file():
        _hl = pd.read_csv(_jh / "human_discovery_ladder.csv").set_index("experiment")
        chk(P + "[human+A] ladder, one seed: folds behind every arm", float(_hl.n_folds.max()), 5, 0)
        chk(P + "[human+A]   guide-derived baseline at the bacterial champion", float(_hl.loc["base_champion", "spearman"]), 0.3819, 4)
        chk(P + "[human+A]   baseline + A, the figure F.5.3 anchors its column to", float(_hl.loc["baseA_champion", "spearman"]), 0.4343, 4)
        chk(P + "[human+A]   the increment, which F.5.1 quotes", float(_hl.loc["baseA_champion", "spearman"] - _hl.loc["base_champion", "spearman"]), 0.0525, 4)
        _hf = pd.read_csv(OUT / "folds_human_base_plus_a_flank.csv").spearman.mean()
        chk(P + "[human+A]   the fork's own run of the same protocol, same arm", float(_hf), 0.4343, 4)
        chk(P + "[human+A]     the gap between the two, on the same protocol", float(_hf - _hl.loc["baseA_champion", "spearman"]), 0.0000, 4)
        chk(P + "[human+A]   Table S25's last row, a different arm of the same ladder", float(_hl.loc["baseA_shape_mech_fold", "spearman"]), 0.4310, 4)
    if (_jh / "human_discovery_capacity_3seed.csv").is_file():
        _hc = pd.read_csv(_jh / "human_discovery_capacity_3seed.csv").set_index("experiment")
        chk(P + "[human+A] three seeds: folds behind every arm", float(_hc.n_folds.max()), 15, 0)
        chk(P + "[human+A]   guide-derived baseline at the bacterial champion", float(_hc.loc["base_champion", "spearman"]), 0.3835, 4)
        chk(P + "[human+A]   baseline + A, the standard-protocol figure the paper now keeps", float(_hc.loc["baseA_champion", "spearman"]), 0.4310, 4)
        chk(P + "[human+A]   the increment on that protocol, against the ladder's +0.0525",
            float(_hc.loc["baseA_champion", "spearman"] - _hc.loc["base_champion", "spearman"]), 0.0475, 4)
        chk(P + "[human+A]   under human-fitted settings the same arm reaches", float(_hc.loc["baseA_human_hps", "spearman"]), 0.5011, 4)
    _b4w = sorted(int(a.split("W=")[1]) for a in _fsd.arm.unique() if a.startswith("base4 W="))
    _lead = {W: _ci(_g(f"gc W={W}") - _g(f"base4 W={W}")) for W in _b4w}
    chk(P + "[9]   windows of the nine where GC wins with an interval clear of zero", float(sum(1 for v in _lead.values() if v[1] > 0)), 8, 0)
    chk(P + "[9]     the one that does not is 1,000 nt (1 = yes)", float([W for W, v in _lead.items() if v[1] <= 0] == [1000]), 1, 0)

    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entry 5 (closed: the paired row is in Table 7 now): the eSpCas9 retention percentage, with and without the guides the model trained on.
    u = pd.read_csv(OUT / "transfer_esp_unseen_guides.csv").set_index(["arm", "scope"])["spearman"]
    esp = tm[(tm.source == "WT-SpCas9") & (tm.target == "eSpCas9") & (tm.arm == "base+a_flank")]
    loc = pd.read_csv(OUT / "transfer.csv")
    loc = loc[(loc.dataset == "eSpCas9") & (loc.arm == "base+a_flank") & (loc.cv == "random")].spearman.mean()
    chk(P + "[5] transfer, all eSpCas9 guides: the arriving rho (base+A)", float(esp.spearman.mean()), 0.6891, 4)
    chk(P + "[5] transfer, the 25,922 guides absent from the SpCas9 screen: base", float(u[("base", "unseen")]), 0.5585, 4)
    chk(P + "[5]   base+A", float(u[("base+a_flank", "unseen")]), 0.6615, 4)
    chk(P + "[5]   family A's increment there", float(u[("base+a_flank", "unseen")] - u[("base", "unseen")]), 0.1030, 4)
    chk(P + "[5] transfer: the locally trained eSpCas9 rho the retention is divided by", float(loc), 0.7837, 4)
    chk(P + "[5]   retention on all guides (%)", 100 * float(esp.spearman.mean()) / float(loc), 87.9, 1)
    chk(P + "[5]   retention on the absent guides alone (%)", 100 * float(u[("base+a_flank", "unseen")]) / float(loc), 84.4, 1)
    # the paired re-measurement that settles the entry (section 72): local and arriving on the same held-out rows of the target's
    # grouped folds, three seeds, the XGBoost champion on both sides.
    _rt = pd.read_csv(OUT / "transfer_retention.csv")
    def _esp(arm, rows):
        g = _rt[(_rt.source == "WT-SpCas9") & (_rt.target == "eSpCas9") & (_rt.arm == arm) & (_rt.rows == rows)].set_index(["seed", "fold"])
        return g.arriving / g.local, g.arriving, g.local
    for _rows, _lab2, _loc2, _arr2, _ret2, _lo2, _hi2, _n2 in (
            ("all held-out", "all held-out rows", 0.7888, 0.6936, 87.9, 87.8, 88.0, 11898),
            ("absent from the source library", "the guides absent from the SpCas9 screen", 0.7843, 0.6664, 85.0, 84.7, 85.2, 5184)):
        _r2, _a2, _l2 = _esp("base+a_flank", _rows)
        chk(P + f"[5] paired, eSpCas9, {_lab2}: held-out rows per fold", float(_rt[(_rt.target == "eSpCas9") & (_rt.rows == _rows)].n_rows.mean()), _n2, 0)
        chk(P + f"[5]   the target's own model", float(_l2.mean()), _loc2, 4)
        chk(P + f"[5]   the arriving model on the same rows", float(_a2.mean()), _arr2, 4)
        chk(P + f"[5]   retention (%)", 100 * float(_r2.mean()), _ret2, 1)
        _w2 = float(_t.ppf(0.975, len(_r2) - 1) * _r2.std(ddof=1) / _np.sqrt(len(_r2)))
        chk(P + f"[5]     interval, lower end (%)", 100 * (float(_r2.mean()) - _w2), _lo2, 1)
        chk(P + f"[5]     upper end (%)", 100 * (float(_r2.mean()) + _w2), _hi2, 1)
    _d5 = _esp("base+a_flank", "all held-out")[0] - _esp("base+a_flank", "absent from the source library")[0]
    chk(P + "[5] paired: points of retention the shared library is worth", 100 * float(_d5.mean()), 2.96, 2)
    chk(P + "[5]   its interval, lower end", 100 * (float(_d5.mean()) - float(_t.ppf(0.975, 14) * _d5.std(ddof=1) / _np.sqrt(15))), 2.67, 2)
    chk(P + "[5]   upper end", 100 * (float(_d5.mean()) + float(_t.ppf(0.975, 14) * _d5.std(ddof=1) / _np.sqrt(15))), 3.24, 2)
    _g5 = _esp("base+a_flank", "absent from the source library")[1] - _esp("base", "absent from the source library")[1]
    chk(P + "[5]   family A's share of the arriving rho on those unseen guides", float(_g5.mean()), 0.1031, 4)
    _l5 = _esp("base+a_flank", "absent from the source library")[0] - _esp("base", "absent from the source library")[0]
    chk(P + "[5]   the retention it adds there (points)", 100 * float(_l5.mean()), 2.84, 2)

    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entry 6 (closed: the sentence is defensible on one protocol): the human arm's three estimates. The two the main text reports are on different fold counts.
    ha = pd.read_csv(OUT / "folds_human_base_plus_a_flank.csv")
    chk(P + "[6] human, five random-row folds on seed 41: base", float(hb.spearman.mean()), 0.3819, 4)
    chk(P + "[6]   base+A", float(ha.spearman.mean()), 0.4343, 4)
    chk(P + "[6]   the increment", float(ha.spearman.mean() - hb.spearman.mean()), 0.0525, 4)
    chk(P + "[6] human, twin-grouped folds (3 seeds x 5): base", float(tw.loc["h_base", "spearman"]), 0.3063, 4)
    chk(P + "[6]   base+A", float(tw.loc["h_base+A", "spearman"]), 0.3289, 4)
    chk(P + "[6]   the increment, the figure the main text quotes",
        float(tw.loc["h_base+A", "spearman"] - tw.loc["h_base", "spearman"]), 0.0226, 4)

    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entries 7 and 11: the only bootstrapped cross-kingdom intervals in the project are on the shared-column arm, and the
    # direction coming back includes zero before family A is added to anything.
    kb = pd.read_csv(OUT / "kingdom_transfer_boot.csv").set_index(["direction", "settings"])
    e2h, h2e = ("ecoli -> human", "champion"), ("human -> ecoli", "champion")
    chk(P + "[7] kingdom, shared columns: E. coli -> human", float(kb.loc[e2h, "spearman"]), -0.0465, 4)
    chk(P + "[7]   lower end", float(kb.loc[e2h, "ci_lo"]), -0.0612, 4)
    chk(P + "[7]   upper end", float(kb.loc[e2h, "ci_hi"]), -0.0311, 4)
    chk(P + "[7] kingdom, shared columns: human -> E. coli", float(kb.loc[h2e, "spearman"]), -0.0157, 4)
    chk(P + "[7]   lower end", float(kb.loc[h2e, "ci_lo"]), -0.0323, 4)
    chk(P + "[7]   upper end, above zero", float(kb.loc[h2e, "ci_hi"]), 0.0009, 4)

    # Part 2, entry 16 (new, 8 December): Appendix F.3 prints a bootstrap interval for this run that the run does not hold. Its second
    # figure is more negative than any arm of the file, and the direction it reports as excluding zero is the one that does not.
    chk(P + "[16] kingdom: the most negative transfer in the file, over both directions and both settings", float(kb.spearman.min()), -0.0465, 4)
    chk(P + "[16]   arms whose interval excludes zero (the two E. coli -> human rows)", float(kb.excludes_zero.sum()), 2, 0)
    chk(P + "[16]   human -> E. coli at the champion's settings: the interval reaches above zero", float(kb.loc[h2e, "ci_hi"] > 0), 1, 0)

    # The teammate published a second bootstrap of the same two transfers on 9 December (`Jacky/human-boundary/results/
    # cross_kingdom_bootstrap.json`, which nothing else in the audit reads). It agrees with the fork on E. coli -> human and
    # disagrees on human -> E. coli, where it excludes zero and the fork's interval does not -- the direction the paper's Table 9
    # and its discussion rest on. Pinned here so the disagreement cannot drift unnoticed; see PAPER_EDITS.md, "Two bootstrapped
    # pairs for Table 9's first row".
    _jb = config.ROOT / "RSI-Crispr" / "Jacky" / "human-boundary" / "results"
    if (_jb / "cross_kingdom_bootstrap.json").is_file():

        _ck = {t["name"]: t for t in json.loads((_jb / "cross_kingdom_bootstrap.json").read_text())["transfers"]}
        chk(P + "[16] teammate's bootstrap, E. coli -> human: the point", float(_ck["ecoli_to_human"]["point"]), -0.0479, 4)
        chk(P + "[16]   against the fork's, same direction and settings", float(kb.loc[kb.index[0], "spearman"]), -0.0465, 4)
        chk(P + "[16]   they differ by", abs(float(_ck["ecoli_to_human"]["point"]) - float(kb.loc[kb.index[0], "spearman"])), 0.0014, 4)
        chk(P + "[16] teammate's bootstrap, human -> E. coli: the point", float(_ck["human_to_ecoli"]["point"]), -0.0555, 4)
        chk(P + "[16]   its interval excludes zero", float(_ck["human_to_ecoli"]["hi"] < 0), 1, 0)
        chk(P + "[16]   the fork's point for the same direction", float(kb.loc[h2e, "spearman"]), -0.0157, 4)
        chk(P + "[16]   they differ by", abs(float(_ck["human_to_ecoli"]["point"]) - float(kb.loc[h2e, "spearman"])), 0.0398, 4)
        # the teammate's own aligned-flank run, which Table 9's three Family A rows come from, is the third figure for this quantity
        _fa = pd.read_csv(_jb / "family_a_kingdom_transfer.csv").set_index("arm")
        chk(P + "[16]   their aligned-flank base arm, human -> E. coli", float(_fa.loc["base", "human_to_ecoli"]), -0.0101, 4)
        chk(P + "[16]   which is nearer the fork's figure than their own bootstrap is",
            float(abs(_fa.loc["base", "human_to_ecoli"] - kb.loc[h2e, "spearman"]) < abs(_fa.loc["base", "human_to_ecoli"] - _ck["human_to_ecoli"]["point"])), 1, 0)
        chk(P + "[16]   and that run still carries no interval of any kind (columns)", float(len(_fa.columns)), 5, 0)

    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entry 13 (closed: the table has an increment column now): the GC-strata table carries no increment column, and the increment is what varies across the strata.
    gs = pd.read_csv(OUT / "gc_strata_ablation.csv").pivot_table(index="stratum", columns="arm", values="spearman")
    d = gs["a_flank"] - gs["baseline"]
    chk(P + "[13] published, protospacer-GC strata: family A's increment in the lowest stratum (0.20-0.40)", float(d.loc[0]), 0.1277, 4)
    chk(P + "[13]   in the 0.55-0.60 stratum, where it is smallest", float(d.loc[3]), 0.0460, 4)
    chk(P + "[13]   the stratum it is smallest in", float(int(d.idxmin())), 3, 0)
    # the other three strata, which went into the paper's GC strata table (Table S17) as a new column on 7 December
    for _st, _rng, _claim in ((1, "0.40-0.50", 0.0752), (2, "0.50-0.55", 0.0595), (4, "0.60-0.85", 0.0580)):
        chk(P + f"[13]   in the {_rng} stratum", float(d.loc[_st]), _claim, 4)

    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entry 18 (new, 8 December): Table 5's purine and amino cells hold the span of each family's fourteen window estimates,
    # not an interval, which is what the caption now claims they are. Each arm's own interval contains zero.
    _pa = pd.read_csv(OUT / "flank_scale_summary.csv")
    _pa = _pa[_pa.part == "partition"]
    for _fam, _lo, _hi in (("purine", -0.0006, 0.0002), ("amino", -0.0006, 0.0006)):
        _f = _pa[_pa.arm.str.startswith(_fam)]
        chk(P + f"[18] curated, {_fam} windows: arms in the family", float(len(_f)), 14, 0)
        chk(P + f"[18]   the smallest of their gains", float(_f.gain.min()), _lo, 4)
        chk(P + f"[18]   the largest", float(_f.gain.max()), _hi, 4)
        chk(P + f"[18]   arms whose own interval excludes zero", float(((_f.gain_lo > 0) | (_f.gain_hi < 0)).sum()), 0, 0)
    # ------------------------------------------------------------------------------------------------------------------------------
    # The lowest flank-GC decile, quoted twice with different answers (the paper -3.154, PROGRESS_REPORT.md -3.09 and a
    # deficit of -3.10). It is one statistic on one support: both cuts run over the same 30,203 genic guides, and they
    # differ only in whether the guides sitting exactly on the decile edge are in or out. `flank_signal.decile` uses
    # searchsorted(side="right"), which puts them in the second decile; the hypotheses modules use f <= quantile(f, 0.10),
    # which keeps them. Recomputed from the same arrays on 14 December, the 103 guides on the edge average -1.261, far
    # above either figure, which is the whole of the 0.063 between them; an equal-count cut of 3,020 falls between the
    # two at -3.129 [-3.331, -2.920]. All three intervals are about 0.42 wide, so no reading turns on the choice.
    _de = pd.read_csv(OUT / "signal_decile.csv")
    _cv = pd.read_csv(OUT / "hypotheses_h2_curve.csv"); _cv = _cv[_cv.kind == "pooled"].sort_values("bin")
    _cc = pd.read_csv(OUT / "hypotheses_followup_concentration.csv").iloc[0]
    chk(P + "[decile] the paper's cut: guides in the lowest decile", float(_de.n.iloc[0]), 2981, 0)
    chk(P + "[decile]   PROGRESS_REPORT.md's cut, same quantity", float(_cv.n.iloc[0]), 3086, 0)
    chk(P + "[decile]   guides the two cuts disagree about, all of them on the edge", float(_cv.n.iloc[0] - _de.n.iloc[0]), 105, 0)
    chk(P + "[decile]   an exact tenth of the support both of them run over", float(_de.n.sum()) / 10, 3020.3, 1)
    chk(P + "[decile]   and the other cut's support, so the same guides", float(_cv.n.sum()), 30203, 0)
    chk(P + "[decile] the paper's mean label there", float(_de.mean_label.iloc[0]), -3.154, 3)
    chk(P + "[decile]   PROGRESS_REPORT.md's", float(_cv.mean_label.iloc[0]), -3.091, 3)
    chk(P + "[decile]   so the two differ by", float(_cv.mean_label.iloc[0] - _de.mean_label.iloc[0]), 0.063, 3)
    chk(P + "[decile]   against the width of the paper's own interval", float(_de.hi.iloc[0] - _de.lo.iloc[0]), 0.416, 3)
    chk(P + "[decile]   the deficit PROGRESS_REPORT.md quotes beside it", float(_cc.deficit), -3.103, 3)

    _w = _pa[_pa.arm == "purine W=400"].iloc[0]
    chk(P + "[18] curated: the widest single arm, purine at 400 nt", float(_w.gain), -0.0006, 4)
    chk(P + "[18]   lower end", float(_w.gain_lo), -0.0017, 4)
    chk(P + "[18]   upper end", float(_w.gain_hi), 0.0004, 4)
    # Corrected on 14 December: each cell now gives the largest of the fourteen gains with that arm's own 95% interval,
    # so the caption's claim holds for every row. A span of fourteen point estimates is not an interval for one of them,
    # and here it is the narrower object: purine's fourteen gains span 0.0008 while one arm's interval is about 0.0023 wide.
    for _fam, _g, _lo, _hi in (("purine", 0.0002, -0.0010, 0.0013), ("amino", 0.0006, -0.0002, 0.0014)):
        _f = _pa[_pa.arm.str.startswith(_fam)]
        _b = _f.loc[_f.gain.idxmax()]
        chk(P + f"[18] Table 5, {_fam}: the largest of the fourteen gains, which the cell now gives", float(_b.gain), _g, 4)
        chk(P + f"[18]   its own lower end", float(_b.gain_lo), _lo, 4)
        chk(P + f"[18]   its own upper end, so the interval contains zero", float(_b.gain_hi), _hi, 4)
        chk(P + f"[18]   the span of the fourteen, which the cell used to give", float(_f.gain.max() - _f.gain.min()), 0.0008 if _fam == "purine" else 0.0013, 4)
        chk(P + f"[18]   against the width of that one arm's interval", float(_b.gain_hi - _b.gain_lo), 0.0023 if _fam == "purine" else 0.0016, 4)

    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entry 12: Appendix E.4's table cannot be a rebuild at 1 bp -- it re-pairs stored rows, so it starts at 1 kb.
    sn = pd.read_csv(OUT / "shift_null.csv")
    chk(P + "[12] published, shift null: the smallest non-zero offset the table holds (bp)",
        float(sn.loc[sn.shift_bp > 0, "shift_bp"].min()), 1000, 0)
    chk(P + "[12]   offsets below 1 kb", float((sn.shift_bp.between(1, 999)).sum()), 0, 0)


    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entry 19: the code files the appendix names resolve -- the local half of the entry, whose other half (what the two
    # GitHub repositories contain) needs a network call and so is not audited.
    _fork = {p.name for p in (OUT.parent / "sgrna").rglob("*.py")}
    chk(P + "[19] code files the appendix names", float(len(CITED_CODE)), 26, 0)
    chk(P + "[19]   of them in the fork", float(sum(n in _fork for n in CITED_CODE)), 23, 0)
    _out = [n for n in CITED_CODE if n not in _fork]
    chk(P + "[19]   not in the fork", float(len(_out)), 3, 0)
    chk(P + "[19]   while a_flank_fast.py does exist in the fork", float("a_flank_fast.py" in _fork), 1, 0)
    _mates = config.ROOT / "RSI-Crispr"
    if _mates.is_dir():
        _theirs = {q.name for q in _mates.rglob("*.py") if "Runjia" not in q.parts}
        chk(P + "[19]   of those three, in a teammate's folder", float(sum(n in _theirs for n in _out)), 2, 0)
        chk(P + "[19]   so resolving nowhere (a_flank_fast.pyw)", float(sum(n not in _theirs for n in _out)), 1, 0)

    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entry 23 (new, 14 December): appendix B.9's column arithmetic for family I cannot reach its own total. The
    # sentence multiplies the scales by the two statistics, the four widths and the two sides -- which is right, and gives
    # 144 -- and then adds 24 for the curvature proxy, which would make 168. The proxy is one column per side and width,
    # so the term is 8. Derived from the module's own constants, which is why this runs on a clone with no built features;
    # the built file is counted too where it exists.
    from ..features import i_shape as _ish
    _nsc, _ntag = len(_ish.SCALE_NAMES), len(_ish.WINDOWS) * 2
    chk(P + "[23] family I: shape scales, after the documented exclusion of stiff_roll", float(_nsc), 9, 0)
    chk(P + "[23]   widths, read on both sides, so segments per guide", float(_ntag), 8, 0)
    chk(P + "[23]   the summary columns, which is what the sentence's product gives", float(_nsc * 2 * _ntag), 144, 0)
    chk(P + "[23]   the total the same sentence claims, and Table S3's n_cols for family I", float(_nsc * 2 * _ntag + _ntag), 152, 0)
    chk(P + "[23]   so the curvature term the sentence needs, against the 24 it states", float(152 - _nsc * 2 * _ntag), 8, 0)
    _ishf = config.FEATURE_DIR / "i_shape.csv"
    if _ishf.exists():
        _cols = _ishf.read_text().split("\n", 1)[0].split(",")[1:]
        chk(P + "[23]   built file: feature columns", float(len(_cols)), 152, 0)
        chk(P + "[23]   built file: of them curvature", float(sum(".curv." in c for c in _cols)), 8, 0)

    # ------------------------------------------------------------------------------------------------------------------------------
    # The passage that carried 🜸: Table S11 and the note of appendix D.5, restructured on 10 December to one table with a withheld-genes
    # column and a transfer column, each carrying the paired difference against the shipped fit. The matched-folds column
    # and the cat015 row are gone from the Doc, so the statistics that belonged to them are no longer pinned here -- a
    # pin for a number a document has stopped making is a pin that cannot fail, which is worse than none.
    lc = pd.read_csv(OUT / "lgb_vs_xgb_confirm.csv").set_index("arm")
    # The CONFIRM column carries rho with its own 95% interval from 12 December, when the "(reference)" cell was replaced
    # by the interval the file already held. The paired difference stays beside it: the three marginal intervals are about
    # 0.027 wide and overlap almost completely, so only the paired one separates the libraries at all.
    for name, label, claimed, lo_, hi_ in (("FACER tuned (refit)", "XGBoost (tuned, 202 draws)", 0.7215, 0.7078, 0.7349),
                                           ("lgb045x", "LightGBM (tuned, 200 draws)", 0.7221, 0.7086, 0.7356),
                                           ("cat167x", "CatBoost (tuned, 200 draws)", 0.7229, 0.7088, 0.7367)):
        chk(P + f"[S11] withheld CONFIRM genes: {label}", float(lc.loc[name, "rho"]), claimed, 4)
        chk(P + "[S11]   low end of its own interval", float(lc.loc[name, "rho_lo"]), lo_, 4)
        chk(P + "[S11]   high end of its own interval", float(lc.loc[name, "rho_hi"]), hi_, 4)
    for name, d_, lo_, hi_ in (("lgb045x", 0.0005, -0.0009, 0.0021), ("cat167x", 0.0013, -0.0009, 0.0037)):
        chk(P + f"[S11]   {name} against the shipped fit, paired", float(lc.loc[name, "d_vs_first"]), d_, 4)
        chk(P + "[S11]     low end", float(lc.loc[name, "d_lo"]), lo_, 4)
        chk(P + "[S11]     high end, so the interval contains zero", float(lc.loc[name, "d_hi"]), hi_, 4)
    # the transfer column, new on 10 December: the same three models on crisprHAL 2's eSpCas9 split
    le = pd.read_csv(OUT / "vs_crisprhal_espcas9.csv").set_index("arm")
    for name, label, claimed in (("tuned XGBoost (d099x)", "XGBoost (tuned, 202 draws)", 0.8107),
                                 ("LightGBM (lgb045x)", "LightGBM (tuned, 200 draws)", 0.8090),
                                 ("CatBoost (cat167x)", "CatBoost (tuned, 200 draws)", 0.8081)):
        chk(P + f"[S11] crisprHAL 2 eSpCas9 split: {label}", float(le.loc[name, "rho"]), claimed, 4)
    for name, d_, lo_, hi_ in (("LightGBM (lgb045x)", -0.0017, -0.0028, -0.0006),
                               ("CatBoost (cat167x)", -0.0026, -0.0043, -0.0010)):
        chk(P + f"[S11]   {name} against the shipped fit, paired", float(le.loc[name, "d_vs_ref"]), d_, 4)
        chk(P + "[S11]     low end", float(le.loc[name, "ref_lo"]), lo_, 4)
        chk(P + "[S11]     high end, below zero, which is what the note turns on", float(le.loc[name, "ref_hi"]), hi_, 4)
    # what the note says the deeper search bought, by the same construction report_checks_R7 uses
    _cbk = pd.read_csv(OUT / "mix_cat_stage1.csv").groupby(["draw", "k"]).rho.mean().groupby("draw").max()
    chk(P + "[S11] the note: what the extra 170 draws were worth on the development folds",
        float(_cbk.max() - _cbk[_cbk.index.isin([f"cat{i:03d}" for i in range(30)])].max()), 0.0021, 4)
    # and the three cost ratios it quotes, each against the shipped fit
    _l10 = (lambda c: c[c.batch == 10000].set_index("model").per_guide_ms)(pd.read_csv(OUT / "cost_facer.csv"))
    _msz = pd.read_csv(OUT / "model_size.csv").set_index("model").bytes_file
    _fs = pd.read_csv(OUT / "lgb_vs_xgb_folds.csv").groupby("model").fit_seconds.mean()
    chk(P + "[S11]   CatBoost fit time, as a share of the shipped fit's",
        float(_fs["cat167x"] / _fs["FACER tuned (refit)"]), 0.61, 2)
    chk(P + "[S11]   ... its time to score a guide", float(_l10["CatBoost (cat167x)"] / _l10["tuned XGBoost (d099x)"]), 0.06, 2)
    chk(P + "[S11]   ... its bytes on disk", float(_msz["CatBoost (cat167x)"] / _msz["FACER tuned"]), 0.14, 2)
    for f_, claimed in (("tune_stage1.csv", 202), ("mix_lgb_stage1.csv", 200), ("mix_cat_stage1.csv", 200)):
        chk(P + f"[S11] draws the row labels claim: {f_}", float(pd.read_csv(OUT / f_).draw.nunique()), claimed, 0)
    # All three rows now claim the same depth, so all three need a second stage: the finalist is the draw with the
    # highest mean rho across seeds 42-44 at its own best tree count, the rule that reproduces lgb045x from LightGBM's file.
    chk(P + "[S11]   searches with a second stage, one per row",
        float(sum((OUT / f_).exists() for f_ in ("tune_stage2.csv", "mix_lgb_stage2.csv", "mix_cat_stage2.csv"))), 3, 0)
    for f_, name in (("mix_lgb_stage2.csv", "lgb045x"), ("mix_cat_stage2.csv", "cat167x")):
        _s2 = pd.read_csv(OUT / f_)
        chk(P + f"[S11]   and the finalist that rule picks from {f_}: {name}",
            float(_s2.groupby(["draw", "k"]).rho.mean().groupby("draw").max().idxmax() == name), 1, 0)
    chk(P + "[S11]   the tree count behind the CatBoost row",
        float(pd.read_csv(OUT / "mix_cat_stage2.csv").query("draw == 'cat167x'").groupby("k").rho.mean().idxmax()), 2400, 0)

    # Appendix D.6 and the table that was then its Table D.2 (a property removed per row) were taken out of the Doc by the user on 12 December:
    # that design measured each property together with the fact that the rest had been tuned around it, so it did not
    # support its own conclusion. Its 25 checks went with it -- a pin for a number the paper has stopped making cannot
    # fail, which is worse than no pin. The two figures worth keeping are the random-ranking null (-0.0917) and the
    # search's +0.0162 over matched baseline settings; both are still stated and checked in PROGRESS_REPORT.md through
    # report_checks_R7.
    #
    # The second table of appendix D is now a different one, added the same day in place of a sentence that counted the model classes
    # without showing any: ten classes on one protocol (the 6,517-column pool, three seeds), so the rows are comparable
    # with each other. They are NOT comparable with Table S10, whose rows are tuned fits scored on the withheld CONFIRM
    # genes -- this protocol's XGBoost is 0.7083 where Table S10's shipped fit is 0.7215, which is why the two are separate
    # tables and not extra rows in one.
    _d2 = pd.read_csv(OUT / "curated_models_protocol.csv").query("n_pool == 6517").set_index("model")
    for _m, _label, _rho, _sd in (("lightgbm", "LightGBM", 0.7086, 0.0065),
                                  ("xgboost", "XGBoost", 0.7083, 0.0073),
                                  ("gam_splines", "GAM (cubic splines)", 0.6934, 0.0060),
                                  ("boosted_stumps", "Boosted stumps", 0.6886, 0.0066),
                                  ("extra_trees", "Extra trees", 0.6539, 0.0077),
                                  ("ridge", "Ridge", 0.6478, 0.0076),
                                  ("random_forest", "Random forest", 0.6477, 0.0085),
                                  ("pls", "PLS", 0.6452, 0.0074),
                                  ("elastic_net", "Elastic net", 0.6365, 0.0079),
                                  ("knn", "k-nearest neighbours", 0.6016, 0.0093)):
        chk(P + f"[S12] {_label}", float(_d2.loc[_m, "spearman"]), _rho, 4)
        chk(P + "[S12]   ... its sd over the three seeds", float(_d2.loc[_m, "spearman_sd"]), _sd, 4)
    chk(P + "[S12] rows in the table, which is every class this protocol covers", float(len(_d2)), 10, 0)
    chk(P + "[S12]   ... every one of them on three seeds", float((_d2.n_seeds == 3).all()), 1, 0)
    chk(P + "[S12]   ... and on one arm, so the rows are comparable", float(_d2.arm.nunique()), 1, 0)

    # The sentence D.5 ends on, corrected on instruction on 11 December and marked ♄: it used to say a gain-based
    # reading had not been measured on the lossless representation, which the 11 December ladder had made false.
    # "The change" there is a change of library, so the three libraries are the subset that answers it -- not the
    # five tree families the report's own ladder quotes, and not all seven classes in the file.
    _LIBS = ("xgboost", "lightgbm", "catboost")
    # One table since 14 December, keyed by `pool`, `pool_seed` and `seed`; every arm here is at seed 41.
    def _pairs(_pool, _pool_seed=41):
        _d = pd.read_csv(OUT / "importance_model_pairs.csv")
        _d = _d[(_d["pool"] == _pool) & (_d.pool_seed == _pool_seed) & (_d.seed == 41)]
        return _d[_d.model_a.isin(_LIBS) & _d.model_b.isin(_LIBS) & (_d.method == "native")]
    _l6 = _pairs("lossless")
    chk(P + "[D.5] the three libraries' gain rankings, over the pool", float(_l6.rho_column_all.mean()), 0.64, 2)
    chk(P + "[D.5]   ... over blocks", float(_l6.rho_block.mean()), 0.62, 2)
    chk(P + "[D.5]   ... column by column, on the union support", float(_l6.rho_column.mean()), 0.31, 2)
    chk(P + "[D.5]   ... and the three pairs behind those means", float(_l6.groupby(["model_a", "model_b"]).ngroups), 3, 0)
    # "a width-matched control ... agrees more still": every draw has to beat the rung, or the sentence is wrong
    chk(P + "[D.5] width-matched draws that agree more than the rung they control",
        float(sum(_pairs("matched", _s).rho_column_all.mean() > _l6.rho_column_all.mean()
                  for _s in (41, 42, 43))), 3, 0)

    # D.5's roster paragraph, added on instruction on 11 December: every class that was run and what tuning it got.
    # The counts are claims in their own right, so they are recomputed from the two files rather than written down.
    _SEARCHED = {"xgboost", "lightgbm", "catboost"}                 # the full two-stage search
    _STAGE1 = {"extra_trees", "mlp", "ridge"}                       # a stage-1 search of their own, in the blending work
    _BOOST = _SEARCHED | {"hist_gbm", "dart", "lgbm_huber"}
    _BLEND = {"stack"}                                              # a blend of the others, not a class
    _Dp = pd.read_csv(OUT / "model_comparison.csv").groupby("model").spearman.mean()
    _Cc = pd.read_csv(OUT / "curated_models_protocol.csv").query("n_pool == 6517").set_index("model").spearman
    _all = set(_Dp.index) | set(_Cc.index)
    chk(P + "[D.5] model classes run in all", float(len(_all)), 18, 0)
    chk(P + "[D.5]   ... of which searched at all (two-stage plus stage-1)", float(len(_SEARCHED | _STAGE1)), 6, 0)
    chk(P + "[D.5]   ... and never searched at any point",
        float(len(_all - _SEARCHED - _STAGE1 - _BLEND)), 11, 0)
    for _lab, _srs, _best, _ref in (("published", _Dp, 0.586, 0.609), ("curated", _Cc, 0.693, 0.709)):
        _cand = [m for m in set(_srs.index) - _BOOST - _BLEND - _STAGE1]
        chk(P + f"[D.5] {_lab} matrix: best never-searched non-booster", float(_srs[max(_cand, key=_srs.get)]), _best, 3)
        chk(P + f"[D.5]   ... against LightGBM on the same matrix", float(_srs["lightgbm"]), _ref, 3)
    _mcf = pd.read_csv(OUT / "mix_confirm.csv").set_index("arm").rho
    for _a, _v in (("et (best)", 0.666), ("mlp (best)", 0.692), ("ridge (best)", 0.647), ("xgb ensemble (5)", 0.725)):
        chk(P + f"[D.5] a search of its own did not close the gap: {_a}", float(_mcf[_a]), _v, 3)
    # "the three that were searched already led the untuned table of classes", the blend of them aside
    _untuned = _Dp.drop(index=list(_BLEND)).sort_values(ascending=False)
    chk(P + "[D.5] the three searched libraries are the top three untuned classes",
        float(sorted(_untuned.index[:3]) == sorted(_SEARCHED)), 1, 0)

    # [D.5], the paragraph added 11 December: "A last arm tests the library on its own ground".
    # Written from this side (it carried the seventh 🜸 until the marks came off on 15 December), so every figure in it is pinned here too.
    _ce = pd.read_csv(OUT / "categorical_encoding.csv")
    _ce["key"] = _ce.seed.astype(str) + "/" + _ce.fold.astype(str)
    _cm = _ce.pivot_table(index="depth", columns="arm", values="spearman")
    _cbest = {c: int(_cm[c].idxmax()) for c in _cm.columns}

    def _cp(x, y, dx, dy=None):
        dy = dx if dy is None else dy
        _a = _ce[(_ce.depth == dx) & (_ce.arm == x)].set_index("key").spearman
        _b = _ce[(_ce.depth == dy) & (_ce.arm == y)].set_index("key").spearman
        _d = (_a - _b).dropna()
        return _d.mean(), int((_d > 0).sum()), len(_d)

    chk(P + "[D.5] fifteen folds behind the paragraph", float(_ce.key.nunique()), 15, 0)
    _enc = [_cp("cat_onehot80", "cat_ctr", _d) for _d in (4, 6, 8, 10)]
    chk(P + "[D.5]   one-hot over target statistics, smallest of the four depths",
        min(e[0] for e in _enc), 0.0101, 4)
    chk(P + "[D.5]   ... and largest", max(e[0] for e in _enc), 0.0135, 4)
    chk(P + "[D.5]   ... on fifteen of fifteen folds at every depth",
        float(all(e[1] == 15 for e in _enc)), 1, 0)
    chk(P + "[D.5]   CatBoost's lead on the narrow representation at depth 4",
        _cp("cat_onehot80", "xgb_onehot80", 4)[0], -0.0100, 4)
    chk(P + "[D.5]   ... and at depth 10", _cp("cat_onehot80", "xgb_onehot80", 10)[0], 0.0291, 4)
    chk(P + "[D.5]   on the shipped three hundred columns, at depth 4",
        _cp("cat_sel300", "xgb_sel300", 4)[0], -0.0180, 4)
    chk(P + "[D.5]   ... and at depth 10", _cp("cat_sel300", "xgb_sel300", 10)[0], 0.0103, 4)
    chk(P + "[D.5]   the lead changes sign inside the range, on both representations",
        float(_cp("cat_onehot80", "xgb_onehot80", 4)[0] < 0 < _cp("cat_onehot80", "xgb_onehot80", 10)[0]
              and _cp("cat_sel300", "xgb_sel300", 4)[0] < 0 < _cp("cat_sel300", "xgb_sel300", 10)[0]), 1, 0)
    chk(P + "[D.5]   at own best depths, XGBoost ahead on the shipped columns by",
        -_cp("cat_sel300", "xgb_sel300", _cbest["cat_sel300"], _cbest["xgb_sel300"])[0], 0.0033, 4)
    chk(P + "[D.5]   ... and behind on the narrow ones by",
        _cp("cat_onehot80", "xgb_onehot80", _cbest["cat_onehot80"], _cbest["xgb_onehot80"])[0], 0.0093, 4)
    _gap = _cp("cat_onehot80", "xgb_sel300", _cbest["cat_onehot80"], _cbest["xgb_sel300"])
    chk(P + "[D.5]   the best narrow arm behind the reference", -_gap[0], 0.0221, 4)
    chk(P + "[D.5]   ... on all fifteen folds", float(_gap[1]), 0, 0)
    _cd = pd.read_csv(OUT / "categorical_encoding_derivable.csv").iloc[0]
    chk(P + "[D.5]   the unnamed indicators' worst held-out R2", float(_cd.min_unnamed_r2), 1.0, 4)
    chk(P + "[D.5]   twenty protospacer positions given as categorical columns", float(_cd.n_positional / 4), 22.0, 0)
    chk(P + "[D.5]   family A given to the narrow arms", float(_cd.n_flank_given_to_narrow), 348, 0)

    # Entry 22 (fixed 13 December): D.5's cost sentence. "The shipped model" is the tuned one -- its 0.14x storage ratio was the
    # only one of the three that identified a baseline, and it only matches the tuned model. The sentence used to say 0.61x for
    # the fit (a fold-fit figure of another session) and 0.06x for scoring, the latter from `cost_facer.csv`, which times the
    # model and nothing else; every other cost figure in the paper, Table 12 included, is the end-to-end path of `cost_repeats`,
    # so the two numbers were replaced with that instrument's: 0.79x and 0.86x at the batch of 100 Table 12 is measured at (the
    # fit ratio became 0.77x on 18 December, when FACER's two controls were re-timed beside the pre-filter arms: section 125). All
    # three ratios are now CatBoost over the tuned model, which is what the sentence says. The old numbers stay checked below:
    # 0.06x is kept as the figure the model-only timer gives, because that is the ratio the sentence must not drift back to.
    _rf22 = pd.read_csv(OUT / "cost_repeats_fit.csv").groupby("model").wall_seconds.median()
    _ri22 = pd.read_csv(OUT / "cost_repeats_inference.csv").groupby(["model", "batch"]).ms_per_guide.median()
    _sz22 = pd.read_csv(OUT / "model_size.csv").set_index("model").bytes_file
    _cf22 = pd.read_csv(OUT / "cost_facer.csv").set_index(["model", "batch"]).per_guide_ms
    chk(P + "[D.5 entry 22] CatBoost over tuned FACER, fit (the sentence says 0.77x)",
        float(_rf22["CatBoost (cat167x)"]) / float(_rf22["FACER tuned"]), 0.77, 2)
    # The Doc states no ratio here: "0.81" occurs nowhere in either tab at the read of 23 December, so the label no longer
    # quotes a sentence. The pin stays as a relation between two stored cells, re-measured off the minted artefact (section 168).
    chk(P + "[D.5 entry 22]   scoring a guide end to end, batch 100 (CatBoost over tuned FACER, from the two stored cells)", 
        float(_ri22[("CatBoost (cat167x)", 100)]) / float(_ri22[("FACER tuned", 100)]), 0.80, 2)
    chk(P + "[D.5 entry 22]   scoring a guide end to end, batch 10,000",
        float(_ri22[("CatBoost (cat167x)", 10000)]) / float(_ri22[("FACER tuned", 10000)]), 0.84, 2)
    chk(P + "[D.5 entry 22]   storage, the one ratio the sentence always got right",
        float(_sz22["CatBoost (cat167x)"]) / float(_sz22["FACER tuned"]), 0.14, 2)
    _mo22 = float(_cf22[("CatBoost (cat167x)", 10000)]) / float(_cf22[("tuned XGBoost (d099x)", 10000)])
    chk(P + "[D.5 entry 22]   model only, batch 10,000: where the sentence's old 0.06x came from", _mo22, 0.057, 3)
    chk(P + "[D.5 entry 22]   the two harnesses disagree by",
        (float(_ri22[("CatBoost (cat167x)", 10000)]) / float(_ri22[("FACER tuned", 10000)])) / _mo22, 14.6, 1)

    # ------------------------------------------------------------------------------------------------------------------------------
    # [66] Table 4, recomputed from its file on 19 December (section 143a). It used to subtract Table 3's baseline (0.5461)
    # instead of the reach run's own (0.54663, the basis of `aligned_gain_same_folds`), which put every gain 0.00053 high and
    # made the residue at 10 kb 6.7 times what was measured. These check the table as it now stands: every cell is the file's.
    _r66 = pd.read_csv(OUT / "flank_reach_retention.csv")
    _w66 = _r66[_r66.method == "window"].set_index("offset_bp")
    _b66 = 0.7074 - float(_w66["aligned_gain_same_folds"].iloc[0])
    chk(P + "[66] the baseline the reach run measures against, which Table 4 now uses", _b66, 0.54663, 5)
    _t66 = {0: (0.7074, 0.1608, 100.00), 1: (0.6875, 0.1409, 87.64), 10: (0.6750, 0.1284, 79.86), 100: (0.6533, 0.1067, 66.35),
            1000: (0.5967, 0.0501, 31.16), 10000: (0.5467, 0.0001, 0.05), 100000: (0.5468, 0.0001, 0.08), 1000000: (0.5454, -0.0012, -0.75)}
    for _off, (_rho, _d, _pct) in _t66.items():
        _g = float(_w66["aligned_gain_same_folds"].iloc[0]) if _off == 0 else float(_w66.loc[_off, "gain"])
        chk(P + f"[66] Table 4 at {_off:,} bp, gain", _g, _d, 4)
        chk(P + f"[66]   retained %", 100.0 if _off == 0 else 100 * float(_w66.loc[_off, "retention"]), _pct, 2)
        chk(P + f"[66]   and the rho column is the baseline plus that gain", _b66 + _g, _rho, 4)

    # ------------------------------------------------------------------------------------------------------------------------------
    # [65] The Conclusion's efficiency sentence. Its fitting figure is NOT pinned here: the sentence moved to the shipped model
    # on 20 December, and `report_checks_R6` pins that ratio against `cost_repeats_fit.csv`. Six pins that carried the ratio
    # against the frozen model were retired on 22 December -- the paper does not quote that ratio, so there was nothing for
    # them to be pinned against; see EXTENSION_LOG.md section 160 for the figures they held. The frozen model's own fit stays
    # pinned in `paper_numbers_D`'s D.15 block.
    _e65h = pd.read_csv(OUT / "e2e_crisprhal.csv").set_index("batch").ms_per_guide
    _e65f = pd.read_csv(OUT / "e2e_facer.csv").query("model == 'original champion'").set_index("batch").ms_per_guide
    chk(P + "[65] inference: the sentence says 19x, end to end at a batch of 100 (unchanged)", float(_e65h[100] / _e65f[100]), 19.0, 1)
    _i65 = pd.read_csv(OUT / "cost_repeats_inference.csv").groupby(["model", "batch"]).ms_per_guide.median()
    chk(P + "[65]   and the repeats file, which prints as 19 too", float(_i65[("crisprHAL 2", 100)] / _i65[("FACER default", 100)]), 18.6, 1)
    _s65 = pd.read_csv(OUT / "model_size.csv").set_index("model").bytes_file
    chk(P + "[65] storage: the sentence says about 93% less, and the files give %",
        100 * (1 - float(_s65["FACER default"]) / float(_s65["crisprHAL 2"])), 92.92, 2)

    # ------------------------------------------------------------------------------------------------------------------------------
    # Draft 2's Conclusion is its own text -- it exists in no other tab, so merging the Actual Report into it again cannot touch it.
    # Its three cost figures were checked on 13 December when "default FACER" in it was replaced with the label its own tables use;
    # the storage one is pinned here because it is a percentage the paper states and no file holds.
    _szd = pd.read_csv(OUT / "model_size.csv").set_index("model").bytes_file
    chk(P + "[draft 2] untuned FACER's stored bytes", float(_szd["FACER default"]), 682427, 0)
    chk(P + "[draft 2]   crisprHAL 2's", float(_szd["crisprHAL 2"]), 9633304, 0)
    chk(P + "[draft 2]   storage the Conclusion says is saved, %", 100 * (1 - float(_szd["FACER default"]) / float(_szd["crisprHAL 2"])), 92.92, 2)


if __name__ == "__main__":
    from .standalone import run_alone

    run_alone(run, "paper")
