"""Audit of `PAPER_EDITS.md`: every number that file states about a marked (♄) sentence of the paper, recomputed from the stored file it came from.

`PAPER_EDITS.md` says what is wrong with each marked sentence of the shared Doc, and the argument is carried by numbers read out of
`results/`. Those numbers are not in the paper and several are in no other document, so without this module they would be the only
unaudited figures the project writes down. Each check here recomputes one of them from its file by the route the entry claims.

The paper's own figures are not re-checked here: `paper_numbers*` and `report_checks_*` already recompute the numbers the Doc and
PROGRESS_REPORT quote. What this module covers is the *comparison* each entry makes -- the family the main table leaves out, the window
cell the search chose, the arm whose interval straddles zero -- and the protocol facts that the entries rest on (how many folds and
seeds a source file holds, which library fitted it).

Numbers quoted from the paper itself (a table cell, a sentence) sit in `<!-- quoted -->` blocks in `PAPER_EDITS.md` and are exempt from
the document-token rule in `verify_numbers`, so they are not pinned here either: the defect being reported is that the paper says them.
Three figures of the human arm (Appendix F.6.1 and F.6.3) and the five rows of Appendix E.7 come from the teammates' files, which the
fork does not track; `PAPER_EDITS.md` quotes those from the paper and names the shared file, so nothing here reads them.

    ./run_ext.sh sgrna.paper.paper_marks

Same idiom as `report_checks_R8`: `run(chk)` takes `chk(label, got, claimed, dec)` (pass when |got - claimed| <= half a unit in the last
quoted digit); `got` is computed from a file, `claimed` is the value exactly as `PAPER_EDITS.md` writes it. Labels start 'paper marks: '
and name the entry of Part 2 they belong to.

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
                (`kingdom_transfer_boot.csv`)

Run:
    ./run_ext.sh sgrna.paper.paper_marks      # this module's checks alone (`standalone.run_alone`): one line per check, then the totals; exit 1 on a mismatch

Flags: none. `verify_numbers` calls `run(chk)`, so `./run_audit.sh` covers these too.

Reads:   results/ (the fork's): ablation_main.csv, ablation_paper_folds_summary.csv, curated_joint.csv, flank_scale_summary.csv,
         flank_window_tune_summary.csv, folds_human_base_cv.csv, folds_human_base_plus_a_flank.csv, gc_strata_ablation.csv,
         human_shape_ablation_twin.csv, kingdom_transfer_boot.csv, shift_null.csv, transfer.csv, transfer_esp_unseen_guides.csv,
         transfer_model.csv
Writes:  nothing.
"""
from __future__ import annotations

import pandas as pd

from ..common import OUT

P = "paper marks: "


def run(chk) -> None:
    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entry 1: which protocol each main table is on. The Methods state whole-gene folds and three seeds; these are the files.
    am = pd.read_csv(OUT / "ablation_main.csv").set_index("experiment")
    chk(P + "[1] Tables 2 and 9 (published matrix): folds behind the baseline arm, five seeds x five random rows",
        float(am.loc["baseline", "folds_done"]), 25, 0)
    fs = pd.read_csv(OUT / "flank_scale_summary.csv").set_index("arm")
    chk(P + "[1] Table 5 (flank composition): seeds behind the GC window sweep", float(fs.loc["gc W=250", "seeds"]), 1, 0)
    chk(P + "[1] Table 4 (genomic offsets): seeds behind the reach ladder", float(fs.loc["family A window shifted 1", "seeds"]), 3, 0)
    tm = pd.read_csv(OUT / "transfer_model.csv")
    chk(P + "[1] Table 6 (transfer): fits by a library other than XGBoost", float((tm.model != "lightgbm").sum()), 0, 0)
    hb = pd.read_csv(OUT / "folds_human_base_cv.csv")
    chk(P + "[1] Table 7, random-row row (human): folds", float(len(hb)), 5, 0)
    chk(P + "[1] Table 7, random-row row (human): seeds", float(hb.seed.nunique()), 1, 0)
    tw = pd.read_csv(OUT / "human_shape_ablation_twin.csv").set_index("arm")
    chk(P + "[1] Table 7, guide-grouped row (human): folds",
        float(len(str(tw.loc["h_base", "fold_rho"]).split(";"))), 15, 0)

    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entry 4: the families Table 3 leaves out, same file and protocol as the families it keeps.
    ab = pd.read_csv(OUT / "ablation_paper_folds_summary.csv").set_index("family")
    g = ab["gain_same_selection"]
    for fam, claimed in (("d_supercoiling", 0.1363), ("i_shape", 0.1174), ("e_nucleoid", 0.0651), ("g_transcription", 0.0455)):
        chk(P + f"[4] curated, whole-gene folds: increment of {fam}, a family Table 3 omits", float(g[fam]), claimed, 4)
    kept = ("b_energy", "c_folding", "f_methylation", "j_periodicity", "h_offtarget")
    chk(P + "[4] curated: largest increment Table 3 does keep besides A and D", float(g[list(kept)].max()), 0.0181, 4)
    chk(P + "[4] curated: omitted families whose increment beats every kept one besides A and D",
        float((g[["d_supercoiling", "i_shape", "e_nucleoid", "g_transcription"]] > g[list(kept)].max()).sum()), 4, 0)

    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entry 10: the structural mechanism, measured. Shape beyond family A against measured supercoiling beyond family A.
    cj = pd.read_csv(OUT / "curated_joint.csv").set_index("arm")
    a_rho = float(ab.loc["a_flank", "rho"])
    chk(P + "[10] curated: family A alone", a_rho, 0.7074, 4)
    chk(P + "[10] curated: DNA shape (I) on top of family A", float(cj.loc["a_flank+i_shape", "spearman"]) - a_rho, 0.0018, 4)
    chk(P + "[10] curated: measured supercoiling (K) on top of family A",
        float(cj.loc["a_flank+d_supercoiling", "spearman"]) - a_rho, 0.0253, 4)

    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entry 9: "GC is the most informative descriptor". The 200 nt cell was chosen by a 33-cell search on seed 41; the four
    # base fractions were only ever scored on the coarse grid, where the two are 0.0019 apart.
    w = pd.read_csv(OUT / "flank_window_tune_summary.csv").set_index("arm")
    chk(P + "[9] curated, seed 41: GC gain at the 200 nt cell the search chose", float(w.loc["gc up=200 down=200", "gain_41"]), 0.1063, 4)
    chk(P + "[9]   its spread over the five folds", float(w.loc["gc up=200 down=200", "gain_sd_41"]), 0.0113, 4)
    chk(P + "[9]   its margin over the 250 nt cell", float(w.loc["gc up=200 down=200", "minus_250_250_41"]), 0.0015, 4)
    chk(P + "[9]   the 250 nt cell on seeds 42 and 43, the only replication run", float(w.loc["gc up=250 down=250", "gain_rep"]), 0.1062, 4)
    chk(P + "[9] curated, seed 41: GC at 250 nt on the coarse grid", float(fs.loc["gc W=250", "gain"]), 0.1048, 4)
    chk(P + "[9]   the four base fractions at the same cell", float(fs.loc["base4 W=250", "gain"]), 0.1029, 4)
    chk(P + "[9]   GC minus the four fractions, matched cell", float(fs.loc["gc W=250", "gain"] - fs.loc["base4 W=250", "gain"]), 0.0019, 4)
    chk(P + "[9]   their per-fold spreads, GC and four fractions", float(fs.loc["gc W=250", "gain_sd_over_folds"]), 0.0108, 4)
    chk(P + "[9]   (the four-fraction spread)", float(fs.loc["base4 W=250", "gain_sd_over_folds"]), 0.0115, 4)

    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entry 5: the eSpCas9 retention percentage, with and without the guides the model trained on.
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

    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entry 6: the human arm's three estimates. The two the main text reports are on different fold counts.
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

    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entry 13: the GC-strata table carries no increment column, and the increment is what varies across the strata.
    gs = pd.read_csv(OUT / "gc_strata_ablation.csv").pivot_table(index="stratum", columns="arm", values="spearman")
    d = gs["a_flank"] - gs["baseline"]
    chk(P + "[13] published, protospacer-GC strata: family A's increment in the lowest stratum (0.20-0.40)", float(d.loc[0]), 0.1277, 4)
    chk(P + "[13]   in the 0.55-0.60 stratum, where it is smallest", float(d.loc[3]), 0.0460, 4)
    chk(P + "[13]   the stratum it is smallest in", float(int(d.idxmin())), 3, 0)

    # ------------------------------------------------------------------------------------------------------------------------------
    # Part 2, entry 12: Appendix E.4's table cannot be a rebuild at 1 bp -- it re-pairs stored rows, so it starts at 1 kb.
    sn = pd.read_csv(OUT / "shift_null.csv")
    chk(P + "[12] published, shift null: the smallest non-zero offset the table holds (bp)",
        float(sn.loc[sn.shift_bp > 0, "shift_bp"].min()), 1000, 0)
    chk(P + "[12]   offsets below 1 kb", float((sn.shift_bp.between(1, 999)).sum()), 0, 0)


if __name__ == "__main__":
    from .standalone import run_alone

    run_alone(run, "paper")
