"""The gene-grouped head-to-head with crisprHAL 2 on the project's standard protocol: three seeds, 15 folds.

Why this exists. `vs_crisprhal.py --condition gene-folds` runs the whole-gene head-to-head on **one** seed (41), but the
project's standard protocol for every Delta rho in the paper is whole-gene five-fold cross-validation with **three** seeds
(41, 42, 43), mean +- sd over the 15 folds (`EXTENSION_LOG.md` section 29, Methods' one protocol sentence). So the one
number in the comparison that could be on the standard protocol and is not is this one. Everything else in the head-to-head
is on crisprHAL 2's own train/test splits, which is protocol (6) of Appendix A3 and cannot be moved: retraining their model
on our folds would destroy the "as released" claim that comparison makes.

This module adds the two further seeds. Since 14 December there is one table for each of the two outputs rather than a
one-seed file and a three-seed file beside it: `gene_grouped_facer.csv` is keyed by `seed` and this module replaces the rows
of the seeds it runs, and `gene_grouped_vs_crisprhal.csv` is keyed by `seeds` (1 or 3) and `n_folds` (5 or 15), so the
five-fold arms -- which are the only ones that carry crisprHAL 2 at batch 256, and are the positive control this run is
checked against -- sit beside the fifteen-fold ones instead of in a file of their own.

Grouping, as in `gene-folds`: whole genes, with guides outside every annotated gene grouped by their 100 kb block
(`harness.curated.load_groups("gene_else_block100k", ...)`, through `standard_folds`), so all 33,567 curated guides are kept. Note that this is **not** the 30,203-guide genic
subset of `tune_fullcv.csv`, so 0.7151 there and 0.7070 here are different cohorts and are not interchangeable.

    prepare    FACER's default (champion) and tuned (d099x) models on 5 folds x 3 seeds, and the Colab input file with one
               fold column per seed                                       gene_grouped_facer.csv (rows of the seeds run)
    assemble   crisprHAL 2's 15 per-fold rho from the Colab run, paired against FACER's on the same folds
                                                                          gene_grouped_vs_crisprhal.csv (its seeds=3 rows)

Run:
    ./run_ext.sh sgrna.compare.gene_grouped3 --run prepare          # resumes: a (seed, fold) already in the file is skipped
    # then colab/crisprhal_gene_grouped_3seeds.py on a T4 (about 80 minutes), and save its csv into results/
    ./run_ext.sh sgrna.compare.gene_grouped3 --run assemble

Flags:
    --run {prepare,assemble}   which step (required)
    --seeds N [N ...]          seeds of the fold split (default 41 42 43; 41 reproduces the existing one-seed file's folds)

Reads:   data/interim/crisprhal_widewindow_input.csv.gz (the 2,023 nt windows and labels), the curated base features and the
         family A block (`harness.curated`), results/tune_configs.json and tune_stage2.csv (via `vs_crisprhal.member_specs`);
         `assemble` reads results/crisprhal_gene_grouped_3seeds.csv (written by the Colab file)
Writes:  results/gene_grouped_facer.csv (model, seed, fold, n_test, spearman; the rows of the seeds run, the others kept),
         data/interim/crisprhal_widewindow_input_genefolds3.csv.gz (the Colab input: one `gene_fold_s<seed>` column per seed),
         results/gene_grouped_vs_crisprhal.csv, its seeds=3 rows (model, against, seeds, n_folds, mean, sd, crisprhal_mean, crisprhal_sd,
         lead_mean, lead_sd, folds_ahead, paired_t_p)
"""

from __future__ import annotations

import argparse

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, ttest_rel

from sgrna import config

from ..common import OUT
from .vs_crisprhal import member_specs, train_predict

SEEDS = (41, 42, 43)
ARMS = (("FACER default", "champion"), ("FACER tuned", "d099x"))
FACER_OUT = OUT / "gene_grouped_facer.csv"
HAL_IN = OUT / "crisprhal_gene_grouped_3seeds.csv"
RESULT = OUT / "gene_grouped_vs_crisprhal.csv"
COLAB_IN = config.INTERIM / "crisprhal_widewindow_input_genefolds3.csv.gz"


def prepare(seeds=SEEDS) -> pd.DataFrame:
    from ..harness.curated import standard_folds

    protos, y, X, folds = standard_folds(seeds)

    src = pd.read_csv(config.INTERIM / "crisprhal_widewindow_input.csv.gz")
    for s in seeds:
        fmap = pd.Series(folds[s], index=protos)
        assert src.protospacer.isin(fmap.index).all(), "a window row is not in the curated index"
        src[f"gene_fold_s{s}"] = src.protospacer.map(fmap).astype(int)
    src.to_csv(COLAB_IN, index=False)
    print(f"  {COLAB_IN.name}: {len(src):,} rows, fold columns " +
          ", ".join(f"s{s} {np.bincount(folds[s]).tolist()}" for s in seeds), flush=True)

    prev = pd.read_csv(FACER_OUT) if FACER_OUT.exists() else pd.DataFrame()
    rows = prev.to_dict("records") if len(prev) else []
    done = {(int(r["seed"]), int(r["fold"])) for r in rows}
    specs = member_specs([name for _, name in ARMS])
    for s in seeds:
        for k in range(5):
            if (s, k) in done:
                print(f"  seed {s} fold {k}: already done", flush=True)
                continue
            va = folds[s] == k
            preds, _ = train_predict(specs, X[~va], y[~va], X[va], s)
            for arm, name in ARMS:
                rows.append(dict(model=arm, seed=s, fold=k, n_test=int(va.sum()),
                                 spearman=float(spearmanr(y[va], preds[name]).statistic)))
            pd.DataFrame(rows).to_csv(FACER_OUT, index=False)
            print(f"  seed {s} fold {k}: default {rows[-2]['spearman']:.4f}  tuned {rows[-1]['spearman']:.4f}", flush=True)
    return pd.DataFrame(rows)


def assemble() -> pd.DataFrame:
    if not HAL_IN.exists():
        raise SystemExit(f"{HAL_IN} not found: run colab/crisprhal_gene_grouped_3seeds.py and save its csv there first")
    s = pd.read_csv(FACER_OUT)
    h = pd.read_csv(HAL_IN)
    key = ["seed", "fold"]
    rows = []
    for arm, _ in ARMS:
        a = s[s.model == arm].set_index(key).spearman.sort_index()
        b = h.set_index(key).spearman.sort_index()
        i = a.index.intersection(b.index)
        assert len(i) == len(a) == len(b), f"fold sets differ: FACER {len(a)}, crisprHAL {len(b)}, shared {len(i)}"
        d = a.loc[i] - b.loc[i]
        rows.append(dict(model=arm, against="crisprHAL 2", mean=float(a.loc[i].mean()), sd=float(a.loc[i].std(ddof=1)),
                         n_folds=len(i), crisprhal_mean=float(b.loc[i].mean()), crisprhal_sd=float(b.loc[i].std(ddof=1)),
                         lead_mean=float(d.mean()), lead_sd=float(d.std(ddof=1)), folds_ahead=int((d > 0).sum()),
                         paired_t_p=float(ttest_rel(a.loc[i], b.loc[i]).pvalue)))
    r = pd.DataFrame(rows)
    r.to_csv(RESULT, index=False)
    print(r.round(4).to_string(index=False))
    return r


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--run", choices=("prepare", "assemble"), required=True)
    ap.add_argument("--seeds", type=int, nargs="+", default=list(SEEDS))
    a = ap.parse_args()
    if a.run == "prepare":
        prepare(tuple(a.seeds))
    else:
        assemble()


if __name__ == "__main__":
    main()
