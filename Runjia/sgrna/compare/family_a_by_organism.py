"""Family A raises held-out rho in every organism it was built for: +0.161 in E. coli, +0.104 for eSpCas9, +0.059 in C. rodentium and +0.023 in human, positive in every fold.

One table, assembled from the stored results of the runs that produced them (nothing is re-fitted here). Each row is a screen, how its folds were made, and what the 348 flank
columns added to the columns that read only the 20-mer ("base"): the held-out Spearman rho of each arm and the paired gain, with how many folds (or seeds) the gain was positive in.

    E. coli SpCas9     whole-gene folds, 5 x 3 seeds        the XGBoost champion          ablation_paper_folds_summary.csv
    E. coli eSpCas9    five contiguous genome arcs, 5 x 3   LightGBM                      transfer.csv (cv = arc5)
    C. rodentium Tev   10 kb bins, 5 x 3                    LightGBM                      transfer.csv (cv = bin10k)
    human (hg38)       folds that keep identical 20-mers    the XGBoost champion          human_shape_ablation_twin.csv
                       together, 5 x 3 (the matrix has no gene identifier)

and two zero-shot transfers between organisms (train on one screen, score the other, no refitting), which are sequence-disjoint: E. coli SpCas9 -> C. rodentium TevSpCas9 and
back (`transfer_model.csv`, LightGBM, 3 seeds), and the first of those two directions again under each of the three tuned configurations
(`rodentium_tuned_transfer.csv`, 3 seeds), which is where to look for whether the tuning was fitted to the E. coli screen rather than to the biology. The sizes of the gains are not comparable across rows (different enzymes, assays, models and fold designs); the sign is. Mouse and
zebrafish tables, and the dCas9 screens, are not here: the first have a 77 nt window and no genome position to read 1 kb of flank from, the second measure another quantity.

Written to `results/family_a_by_organism.csv`.

    ./run_ext.sh sgrna.compare.family_a_by_organism

Run:
    ./run_ext.sh sgrna.compare.family_a_by_organism

Flags: none. The bare command reads the four stored result files below, builds the table (one row per screen or transfer direction: guides, protocol, model,
    number of folds or seeds, base rho, rho with family A, gain, its standard deviation, how many folds or seeds were positive, the smallest gain) and prints it
    without the protocol and model columns; nothing is fitted.

Reads:   results/ablation_paper_folds_summary.csv (E. coli SpCas9, row `a_flank`), results/transfer.csv (eSpCas9 with cv `arc5`, TevSpCas9 with cv `bin10k`),
         results/human_shape_ablation_twin.csv (arms `h_base` and `h_base+A`, the per-fold rho), results/transfer_model.csv (the two zero-shot directions,
         `base` and `base+a_flank` arms), results/rodentium_tuned_transfer.csv (the same zero-shot direction under the three tuned
         configurations, `sgrna.compare.rodentium_tuned`); all five are read from the fork's results/, whereas `sgrna.compare.transfer` writes transfer.csv and
         transfer_model.csv to the main project's results/
Writes:  results/family_a_by_organism.csv (ten rows)
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from ..common import OUT

RESULTS = OUT


def _folds(df: pd.DataFrame, dataset: str, cv: str) -> tuple[pd.Series, pd.Series]:
    s = df[(df.dataset == dataset) & (df.cv == cv)]
    p = s.pivot_table(index=["seed", "fold"], columns="arm", values="spearman")
    return p["base"], p["base+a_flank"]


def _row(organism, screen, guides, protocol, model, unit, base, withA) -> dict:
    """One row, with the paired gain and a 95% interval over the units it is paired on (folds, or seeds for a transfer).

    The interval is a resolution statement inside one screen, not a comparison between screens: the folds of one
    design partition the same guides, and the designs differ in what they hold out.
    """
    from scipy.stats import t as student_t

    gain = np.asarray(withA, float) - np.asarray(base, float)
    h = float(student_t.ppf(0.975, len(gain) - 1) * gain.std(ddof=1) / np.sqrt(len(gain))) if len(gain) > 1 else float("nan")
    return dict(organism=organism, screen=screen, guides=guides, protocol=protocol, model=model, unit=unit, n=len(gain),
                base_rho=float(np.mean(base)), with_family_A_rho=float(np.mean(withA)), gain=float(gain.mean()),
                gain_lo=float(gain.mean()) - h, gain_hi=float(gain.mean()) + h,
                gain_sd=float(gain.std(ddof=1)), n_positive=int((gain > 0).sum()), gain_min=float(gain.min()))


def main() -> int:
    rows = []
    # E. coli SpCas9, the paper's whole-gene folds, paired fold by fold the way `curated_ablation.summary_paper_folds` pairs them:
    # the like-for-like base is the 20-mer under the same 300-column selection every family arm gets.
    pf = pd.read_csv(OUT / "ablation_paper_folds.csv")
    sel = pf[pf.arm == "20-mer, 300 selected"].set_index(["seed", "fold"]).rho
    fs = pd.read_csv(OUT / "flank_scale.csv")
    fam = fs[fs.arm == "family A shifted 0"].set_index(["seed", "fold"]).rho
    ix = fam.index.intersection(sel.index)
    rows.append(_row("E. coli", "SpCas9 (curated)", 33567, "whole-gene folds", "XGBoost champion", "folds",
                     sel.loc[ix].to_numpy(), fam.loc[ix].to_numpy()))
    t = pd.read_csv(RESULTS / "transfer.csv")
    for screen, ds, cv, guides, protocol in (("eSpCas9", "eSpCas9", "arc5", 59489, "five contiguous genome arcs"), ("TevSpCas9", "TevSpCas9", "bin10k", 25210, "10 kb bins")):
        b, a = _folds(t, ds, cv)
        rows.append(_row("E. coli" if ds == "eSpCas9" else "C. rodentium", screen, guides, protocol, "LightGBM", "folds", b.to_numpy(), a.to_numpy()))
    h = pd.read_csv(OUT / "human_shape_ablation_twin.csv").set_index("arm")
    hb = np.array([float(x) for x in h.loc["h_base", "fold_rho"].split(";")])
    ha = np.array([float(x) for x in h.loc["h_base+A", "fold_rho"].split(";")])
    rows.append(_row("human", "Noshay et al. matrix on hg38", int(h.loc["h_base", "n"]), "folds keeping identical 20-mers together", "XGBoost champion", "folds", hb, ha))
    # the same cohort under the locus-grouped design, which is the human analogue of the E. coli row above: guides within
    # 10 kb of each other on a chromosome go to one fold, so a guide's twin (49% of the rows have one) is held out too
    hl = pd.read_csv(OUT / "human_shape_ablation_locus.csv").set_index("arm")
    hlb = np.array([float(x) for x in hl.loc["h_base", "fold_rho"].split(";")])
    hla = np.array([float(x) for x in hl.loc["h_base+A", "fold_rho"].split(";")])
    rows.append(_row("human", "Noshay et al. matrix on hg38", int(hl.loc["h_base", "n"]), "locus-grouped folds (10 kb)", "XGBoost champion", "folds", hlb, hla))
    m = pd.read_csv(RESULTS / "transfer_model.csv")
    for src, dst, org, name in (("WT-SpCas9", "TevSpCas9", "C. rodentium", "E. coli SpCas9 -> C. rodentium TevSpCas9"), ("TevSpCas9", "WT-SpCas9", "E. coli", "C. rodentium TevSpCas9 -> E. coli SpCas9")):
        g = m[(m.source == src) & (m.target == dst) & m.arm.isin(["base", "base+a_flank"])].pivot_table(index="seed", columns="arm", values="spearman")
        rows.append(_row(org, name, int(m[(m.source == src) & (m.target == dst)].n_test.iloc[0]), "zero-shot transfer, sequence-disjoint", "LightGBM", "seeds", g["base"].to_numpy(), g["base+a_flank"].to_numpy()))
    # the same transfer under the three tuned configurations (sgrna.compare.rodentium_tuned, which refits; these rows are read, not
    # re-fitted). Its untuned LightGBM control arm is left out here because row 6 above already carries it, from transfer_model.csv.
    rt = pd.read_csv(RESULTS / "rodentium_tuned_transfer.csv")
    for mdl, label in (("d099x", "XGBoost (tuned, shipped)"), ("lgb045x", "LightGBM (tuned)"), ("cat167x", "CatBoost (tuned)")):
        g = rt[(rt.model == mdl) & rt.arm.isin(["base", "base+a_flank"])].pivot_table(index="seed", columns="arm", values="spearman")
        rows.append(_row("C. rodentium", "E. coli SpCas9 -> C. rodentium TevSpCas9", int(rt[rt.model == mdl].n_test.iloc[0]),
                         "zero-shot transfer, sequence-disjoint", label, "seeds", g["base"].to_numpy(), g["base+a_flank"].to_numpy()))
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "family_a_by_organism.csv", index=False)
    print(out.drop(columns=["protocol", "model"]).round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
