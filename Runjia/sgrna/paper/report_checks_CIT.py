"""Checks on the report's citation-related numbers (tag CIT): each `got` is computed from a stored file.

Same idiom as `paper_numbers_C.py`: `chk(label, got, claimed, dec)` passes when |got - claimed| <= 0.5 * 10**(-dec). The claimed values
are the ones PROGRESS_REPORT.md carries after the citation corrections.

    published matrix   `data/raw/ecoli_feature_matrix.csv` is the supplementary table of Noshay et al. 2023 as saved here (its title row
                       reads 'Suppemental Table 2: E.coli iRF feature matrix'): 13,880 data rows, 6,232 feature columns, no guide
                       sequences. The paper's own Table 1 lists 40,468 guides (32,374 train); that number is a literature figure and
                       cannot be recomputed from a file here.
    iRF program        `results/noshay_original.csv`: Noshay et al.'s own iRF (jailGroup/RangerBasediRF) on five folds of those 13,880 rows (seed 41), at node sizes 5 and 50.
    crisprHAL files    `external_data/crisprHAL/data`: the released WT-SpCas9 and eSpCas9 files and the input-length line of its README.

    ./run_ext.sh sgrna.paper.report_checks_CIT

Run:
    ./run_ext.sh sgrna.paper.report_checks_CIT      # this module's checks alone (`standalone.run_alone`): one line per check, then the totals; exit 1 on a mismatch

Flags: none. `verify_numbers` runs the same checks through `report_numbers.run`, so `./run_audit.sh` covers them.

Reads:   data/raw/ecoli_feature_matrix.csv and data/raw/human_feature_matrix.csv (header and first column only); results/noshay_original.csv;
         external_data/crisprHAL/data/{WT-SpCas9,eSpCas9}_{training,testing}_data.csv (first column only) and external_data/crisprHAL/README.md
Writes:  nothing

Provides: `run(chk)` makes the citation-related checks of the report (labels start "report CIT: "): the row and column counts of the two published matrices, the
  iRF program's five-fold means at both node sizes (Pearson, R2, Spearman), and the row counts and input lengths of crisprHAL 2's released files.
"""
from __future__ import annotations

import re

import pandas as pd

from ..common import OUT
from sgrna import config

P = "report CIT: "


def run(chk):
    """Run every CIT check through `chk(label, got, claimed, dec)`."""
    RES = OUT
    hal = config.EXTERNAL / "crisprHAL"

    # ------------------------------------------------ the published matrix (Noshay et al. 2023 supplementary tables)
    print("report CIT: the published matrices")
    cols = pd.read_csv(config.BASE_MATRIX, header=config.BASE_MATRIX_HEADER_ROW, nrows=0).columns
    ids = pd.read_csv(config.BASE_MATRIX, header=config.BASE_MATRIX_HEADER_ROW, usecols=[0]).iloc[:, 0]
    chk(P + "published E. coli matrix: data rows", float(len(ids)), 13880, 0)
    chk(P + "published E. coli matrix: distinct sgRNA identifiers", float(ids.nunique()), 13880, 0)
    chk(P + "published E. coli matrix: feature columns (all columns but sgRNAID and cut.score)", float(len(cols) - 2), 6232, 0)
    hum = config.RAW / "human_feature_matrix.csv"
    hcols = pd.read_csv(hum, header=config.BASE_MATRIX_HEADER_ROW, nrows=0).columns
    hids = pd.read_csv(hum, header=config.BASE_MATRIX_HEADER_ROW, usecols=[0], dtype=str).iloc[:, 0]
    chk(P + "published human matrix: data rows", float(len(hids)), 17421, 0)
    chk(P + "published human matrix: feature columns", float(len(hcols) - 2), 6233, 0)

    # ------------------------------------------------ Noshay et al.'s own iRF program against their Table 1
    print("report CIT: Noshay et al.'s own iRF program (results/noshay_original.csv)")
    no = pd.read_csv(RES / "noshay_original.csv")
    n50, n5 = no[no.node_size == 50], no[no.node_size == 5]
    chk(P + "their iRF program: rows scored (n_train + n_test of fold 1)", float(n50.n_train.iloc[0] + n50.n_test.iloc[0]), 13880, 0)
    chk(P + "their iRF program: folds at node size 5 and at node size 50", float(len(n5) * 100 + len(n50)), 505, 0)
    chk(P + "their iRF program: every training run exited with code 134 (the abort inside MPI_Finalize) after writing its forest (1 = yes)", float((no.train_exit_code == 134).all()), 1, 0)
    chk(P + "their iRF program, node size 50: mean Pearson over five folds", float(n50.pearson.mean()), 0.4919, 4)
    chk(P + "their iRF program, node size 50: mean R2 over five folds", float(n50.r2.mean()), 0.2389, 4)
    chk(P + "their iRF program, node size 50: mean Spearman over five folds", float(n50.spearman.mean()), 0.4819, 4)
    chk(P + "their iRF program, node size 5: mean Pearson over five folds", float(n5.pearson.mean()), 0.4847, 4)
    chk(P + "their iRF program, node size 5: mean R2 over five folds", float(n5.r2.mean()), 0.2310, 4)
    chk(P + "their iRF program, node size 5: mean Spearman over five folds", float(n5.spearman.mean()), 0.4753, 4)

    # ------------------------------------------------ crisprHAL: released files and input lengths
    print("report CIT: crisprHAL released files")
    n = lambda f: float(len(pd.read_csv(hal / "data" / f, header=None, usecols=[0])))
    chk(P + "released WT-SpCas9 training file: rows (the paper's Table 2 says 26,795)", n("WT-SpCas9_training_data.csv"), 26994, 0)
    chk(P + "released WT-SpCas9 testing file: rows (the paper's Table 2 says 6,700)", n("WT-SpCas9_testing_data.csv"), 6749, 0)
    chk(P + "released eSpCas9 training file: rows", n("eSpCas9_training_data.csv"), 47591, 0)
    chk(P + "released eSpCas9 testing file: rows", n("eSpCas9_testing_data.csv"), 11898, 0)
    readme = (hal / "README.md").read_text(encoding="utf-8")
    for tag, total in (("SpCas9/TevSpCas9", 37), ("eSpCas9", 406), ("WT-SpCas9", 378)):
        m = re.search(rf"{re.escape(tag)} prediction: ```(\d+) nucleotides = (\d+) upstream, 20 sgRNA, (\d+) downstream", readme)
        chk(P + f"crisprHAL README: {tag} input length", float(m.group(1)), total, 0)
        chk(P + f"crisprHAL README: {tag} upstream + 20 + downstream adds up to the length",
            float(int(m.group(2)) + 20 + int(m.group(3))), total, 0)
    m = re.search(r"SpCas9/TevSpCas9 prediction: ```\d+ nucleotides = (\d+) upstream, 20 sgRNA, (\d+) downstream", readme)
    chk(P + "crisprHAL Tev input: 3 nt upstream", float(m.group(1)), 3, 0)
    chk(P + "crisprHAL Tev input: 14 nt downstream (the NGG PAM plus 11)", float(m.group(2)), 14, 0)


# ---------------------------------------------------------------------------------------------------------------------------
if __name__ == "__main__":
    from .standalone import run_alone
    run_alone(run, "report")
