"""The curated E. coli cohort as the experiments load it: the 6,169 base columns and the label, one feature family aligned to the guides, and the group label of each guide.

These three loaders were private helpers of `cohorts/curated_ablation.py` (`_base`, `_block`, `_groups`) that 53 modules imported across packages; they live here, under public names, because they are the
shared input of nearly every experiment and the audit. The bodies are unchanged.

    X, y, names, protos = load_base()
    block, block_names = load_block("a_flank", protos)
    group, has_group = load_groups("gene", protos)

Library: no command line; imported by the modules of build, cohorts, compare, controls, cost, design, features, interpret, paper and tuning (41 files at the
  last grep of `harness.curated` over sgrna/ and colab/).

Provides:
    load_base()   (X, y, names, protos) of the curated cohort: X the 6,169 regenerated base columns as a float32 array, y the label, names the column names,
      protos the 20-mer protospacer of each row (the guide order every curated block is aligned to)
    load_block(fam, protos)   (values, names) of one feature family aligned to `protos` (a float32 array and its column names), with the columns that are
      empty on this cohort dropped; FileNotFoundError when the family's file is missing or has no populated column
    load_groups(kind, protos)   (group, has_group): the group label of each guide (an object array) and a boolean mask of the guides that have one, for `kind`
      "gene" (the host gene; guides outside every gene have no group), "block100k" (the 100 kb block of the chromosome), or
      "gene_else_block100k" (the standard protocol's grouping: the gene where there is one, else the block, so every guide has a group and the
      mask is all true); ValueError for any other kind
    standard_folds(seeds)   (protos, y, X, {seed: fold id per guide}) of the standard protocol: all 33,567 curated guides, the base columns with
      family A appended, five folds per seed under the "gene_else_block100k" grouping. `compare.gene_grouped3` and `tuning.tune_cheap` each
      built this themselves, with the same steps and parameters; `compare.lgb_vs_xgb` imported one of the two

Reads:   data/interim/expanded_X.npy and expanded_meta.json (load_base); data/interim/features/<family>_curated.csv (load_block);
         data/interim/curated_guide_index.csv through `sgrna.build.build_features.load_curated_index` (load_groups)
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from .. import config


def load_base():
    """The curated cohort: 6,169 regenerated columns, their label, their order."""
    meta = json.loads((config.INTERIM / "expanded_meta.json").read_text())
    X = np.asarray(np.load(config.INTERIM / "expanded_X.npy", mmap_mode="r"),
                   dtype=np.float32)
    y = np.asarray(meta["y"], dtype=float)
    return X, y, list(meta["feature_names"]), np.asarray(meta["protospacers"])


def load_block(fam: str, protos: np.ndarray):
    """One family, aligned to the curated guides. Returns (values, names)."""
    path = config.INTERIM / "features" / f"{fam}_curated.csv"
    if not path.exists():
        raise FileNotFoundError(f"{path.name} not built")
    b = pd.read_csv(path).set_index(config.ID_COL).reindex(protos)
    v = b.to_numpy(dtype=np.float32)
    keep = ~np.all(np.isnan(v), axis=0)          # drop columns empty on this cohort
    if keep.sum() == 0:
        # b_energy built "successfully" with zero feature columns on this cohort,
        # which save_block accepts. An empty block is a failed build, not a null
        # result -- refuse it rather than reporting a delta of exactly zero.
        raise FileNotFoundError(f"{path.name} has no populated feature columns")
    return v[:, keep], [c for c, k in zip(b.columns, keep) if k]


def standard_folds(seeds=(41, 42, 43)):
    """The standard protocol's input: all 33,567 curated guides, base plus family A, grouped by gene or 100 kb block.

    `compare/gene_grouped3.py::_folds` and `tuning/tune_cheap.py::standard_folds` each built this, with the same five
    steps and the same parameters, and differed only in which of the four values they returned. Callers take what they
    need from the tuple.
    """
    from . import folds as sg

    X, y, _, protos = load_base()
    A, _ = load_block("a_flank", protos)
    X = np.hstack([X, A]).astype(np.float32)
    g, _ = load_groups("gene_else_block100k", protos)
    return protos, y, X, {s: sg.fold_ids(g, 5, s) for s in seeds}


def load_groups(kind: str, protos: np.ndarray):
    """Group label per curated guide, and the rows that have one.

    Grouping by gene is the arm that matters on this cohort: gene identity
    explains 29% of the curated label against 16% of the published one
    (`cohort_groups.py`), so plain KFold has more to leak here, not less.
    Guides that fall outside every annotated gene -- 3,364 of 33,567 -- have no
    gene group, and they are dropped rather than given singleton groups, which
    would leave each of them in its own fold and defeat the point. **Every arm
    then runs on the same subset, baseline included**, so the deltas stay
    internally comparable even though their levels are not comparable to the
    random-row table.
    """
    from ..build.build_features import load_curated_index

    idx = load_curated_index(verbose=False).set_index(config.ID_COL)
    if kind == "gene":
        g = idx["gene_name"].reindex(protos)
    elif kind == "block100k":
        g = (pd.to_numeric(idx["left"], errors="coerce") // 100_000).reindex(protos)
    elif kind == "gene_else_block100k":
        # The standard protocol's grouping: the host gene where there is one, and otherwise the guide's 100 kb block, so
        # that no guide is dropped and none sits in a fold of its own. This was `controls.mappability_stratum._groups`,
        # a private helper that ten modules in six packages imported; the body is unchanged.
        gene = idx["gene_name"].reindex(protos)
        left = pd.to_numeric(idx["left"], errors="coerce").reindex(protos).to_numpy(float)
        return np.array([x if isinstance(x, str) and x else f"ig{int(l // 100_000)}"
                         for x, l in zip(gene, left)], dtype=object), np.ones(len(protos), dtype=bool)
    else:
        raise ValueError(f"unknown grouping {kind!r}")
    ok = g.notna().to_numpy()
    return g.to_numpy(dtype=object), ok
