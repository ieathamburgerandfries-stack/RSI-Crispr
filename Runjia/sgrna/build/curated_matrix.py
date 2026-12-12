"""Featurise the 33,567 guides of the E. coli screen (Guo et al., 2018) as crisprHAL 2 curated them, and cache the matrix every model loads.

`featurise.py` reproduces 6,169 of the published matrix's 6,232 columns from a protospacer alone, verified at 100% on real guides,
so the training set is no longer limited to the 13,880 rows Noshay et al. published. The source is crisprHAL's curated release of
the same screen: 33,567 unique guides with read-count-filtered activity scores, **24,950 of them not in the published matrix**.

`build_index()` first locates each guide on the genome, with 1,000 nt of flank on either side, and writes `curated_guide_index.csv`, the table every later step of the cohort reads (gene groups, positions, strands, flanks); `build()` then
writes `expanded_X.npy` (33,567 x 6,169, float32) and `expanded_meta.json` (guide order, labels, column names, which guides
are also in the published matrix) under `data/interim/`; `harness.curated.load_base()` and every experiment on the cohort read
them. The columns come from `base_fast.matrix_fast`, which equals `featurise.matrix` on all 33,567 guides (`controls/equiv_check.py`).

    python -m sgrna.build.curated_matrix --build      # about 1 second with the array featuriser, cached

Run:
    ./run_ext.sh sgrna.build.curated_matrix [--force]       # locate the curated guides (index) and featurise them (matrix); each is skipped if it exists and --force is absent

Flags:
    --build             accepted and ignored: the command always builds the cache when it is missing
    --force             rebuild the index and the cache even if `curated_guide_index.csv`, `expanded_X.npy` and `expanded_meta.json` exist (default: reuse them)

Imported by: compare.headtohead.

Provides:
    load_crisprhal()                      DataFrame of crisprHAL's curated WT-SpCas9 guides (training and testing files together, duplicates removed): context,
        score, protospacer (bases 190-209 of the 378-mer), pam
    build_index(force=False, verbose=True)   the curated guide index as a DataFrame (columns sgRNAID, protospacer, score, located, n_genome_copies, strand, left, right, pam, upstream,
        downstream); written to `curated_guide_index.csv` when it is missing or `force`; the first copy is used for a guide with several NGG sites
    build(force=False, verbose=True)      the command above (index first); returns (the memory-mapped matrix, its metadata dict)

Reads:   external_data/crisprHAL/data/WT-SpCas9_training_data.csv and WT-SpCas9_testing_data.csv; data/reference/NC_000913.2.fasta (the index); data/interim/guide_index.csv (which guides are also in the
         published matrix -- optional: without it the `in_published` flag is left out of the meta and everything else is built, which is how a machine with no published matrix
         builds this cohort); data/interim/v_column_mapping.json and data/interim/qct_lookup_tables.json (through `base_fast`; both ship in `sgrna/build/` as well, see run_bootstrap.sh)
Writes:  data/interim/curated_guide_index.csv (every column equal to the one the results were made with, up to the last printed digit of the `score`);
         data/interim/expanded_X.npy (guides x 6,169 columns, float32) and data/interim/expanded_meta.json (protospacers, labels, column names, in_published
         flags where the published index is there, shape)
"""


from __future__ import annotations

import argparse
import json
import sys

import numpy as np
import pandas as pd

from .. import config
from . import base_fast

CACHE_X = config.INTERIM / "expanded_X.npy"
CACHE_META = config.INTERIM / "expanded_meta.json"
CURATED_INDEX = config.INTERIM / "curated_guide_index.csv"
INDEX_COLUMNS = ["sgRNAID", "protospacer", "score", "located", "n_genome_copies", "strand", "left", "right", "pam", "upstream", "downstream"]

SPACER_LENGTH = 20


def load_crisprhal() -> pd.DataFrame:
    """Curated WT-SpCas9 guides: protospacer, activity score, 378 nt context."""
    frames = []
    for name in ("WT-SpCas9_training_data.csv", "WT-SpCas9_testing_data.csv"):
        rows = []
        for line in open(config.CRISPRHAL / name):
            seq, _, val = line.rpartition(",")
            rows.append((seq.strip(), float(val)))
        frames.append(pd.DataFrame(rows, columns=["context", "score"]))
    hal = pd.concat(frames, ignore_index=True)
    # The 378-mer is 189 nt upstream + 20 protospacer + 3 PAM + 166 downstream.
    hal["protospacer"] = hal["context"].str[189:209]
    hal["pam"] = hal["context"].str[209:212]
    return hal.drop_duplicates("protospacer").reset_index(drop=True)


def build_index(force: bool = False, verbose: bool = True) -> pd.DataFrame:
    """The curated guides located on NC_000913.2 with `config.FLANK` nt of flank each side (`curated_guide_index.csv`), built when it is missing or `force`."""
    if CURATED_INDEX.exists() and not force:
        return pd.read_csv(CURATED_INDEX, low_memory=False)
    from . import genome

    hal = load_crisprhal()
    g = genome.load_genome()
    rows = []
    for proto, score in zip(hal["protospacer"], hal["score"]):
        hits = genome.locate_protospacer(proto, g)
        row = dict(sgRNAID=proto, protospacer=proto, score=score, located=bool(hits), n_genome_copies=len(hits))
        if hits:
            h = hits[0]
            ctx = genome.guide_context(h["left"], h["right"], h["strand"], config.FLANK, g)
            row.update(strand=h["strand"], left=h["left"], right=h["right"], pam=h["pam"], upstream=ctx["upstream"], downstream=ctx["downstream"])
        rows.append(row)
    out = pd.DataFrame(rows, columns=INDEX_COLUMNS)
    out.to_csv(CURATED_INDEX, index=False)
    if verbose:
        print(f"  located {int(out['located'].sum()):,} of {len(out):,} curated guides on the genome -> {CURATED_INDEX.name}")
    return out


def build(force: bool = False, verbose: bool = True):
    """Locate (`build_index`) and featurise every curated guide, and cache the result."""
    build_index(force=force, verbose=verbose)
    if CACHE_X.exists() and CACHE_META.exists() and not force:
        meta = json.loads(CACHE_META.read_text())
        return np.load(CACHE_X, mmap_mode="r"), meta

    hal = load_crisprhal()
    if verbose:
        print(f"  {len(hal):,} unique curated guides")

    ok = hal["protospacer"].str.fullmatch(r"[ACGT]{20}")
    hal = hal[ok].reset_index(drop=True)
    if verbose and (~ok).sum():
        print(f"  dropped {(~ok).sum()} guides with ambiguous bases")

    X, names = base_fast.matrix_fast(hal["protospacer"])

    # Which of these are already in the published matrix? Useful for reporting
    # and for holding the overlap out as a sanity check. The published index comes from Noshay et al.'s matrix (step
    # 1.2 of the guide), which a machine set up by `run_bootstrap.sh` with no --matrix does not have. Then the flag is
    # left out of the meta rather than written all-False, so a reader that needs it (`compare/headtohead`) fails
    # instead of silently taking every guide for a new one; everything else here is built as usual.
    from ..io_utils import load_guide_index

    in_published = None
    if config.GUIDE_INDEX.exists():
        known = set(load_guide_index()["protospacer"].dropna())
        in_published = hal["protospacer"].isin(known).to_numpy()
        if verbose:
            print(f"  {in_published.sum():,} overlap the published matrix, "
                  f"{(~in_published).sum():,} are new")
    elif verbose:
        print(f"  note: {config.GUIDE_INDEX} is not there, so expanded_meta.json carries no in_published flag "
              f"(it needs the published matrix, step 1.2); the matrix and every other field are built as usual")

    np.save(CACHE_X, X.astype(np.float32))
    meta = {
        "protospacers": hal["protospacer"].tolist(),
        "y": hal["score"].tolist(),
        "feature_names": names,
        **({"in_published": in_published.tolist()} if in_published is not None else {}),
        "shape": list(X.shape),
    }
    CACHE_META.write_text(json.dumps(meta))
    if verbose:
        print(f"  cached {CACHE_X.name} {X.shape}")
    return np.load(CACHE_X, mmap_mode="r"), meta


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--build", action="store_true", help="featurise and cache (the default)")
    ap.add_argument("--force", action="store_true", help="rebuild even if cached")
    args = ap.parse_args(argv)
    build(force=args.force)
    return 0


if __name__ == "__main__":
    sys.exit(main())
