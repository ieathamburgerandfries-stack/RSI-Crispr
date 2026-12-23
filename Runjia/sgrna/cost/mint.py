"""Fit each of our own configurations once on all 33,567 curated guides and save it, so every cost cell reads off one object.

Table 12 asks four questions of each model -- how fast it scores, how long it takes to fit, how large it is, and how long a
user waits for the first guide -- and until now a single row could answer them from up to three different objects. `FACER
tuned` was the released artefact for size and scoring; `LightGBM (lgb045x)` and `CatBoost (cat167x)` were fitted on all the
curated guides for scoring but sized from a fold fit built with four hyperparameters instead of the tuned set, and their cold
start came from a stand-in fitted on Gaussian noise; the variance pre-filter's row was a fold fit throughout and borrowed its
parent's scoring cell outright. None of those differences was hidden -- each is in the module that made it -- but a reader
comparing two cells of one row was comparing two models.

This mints the artefact instead. One fit per configuration on all 33,567 curated guides, through
`tuning.mix_ecoli.fit_predict(..., return_model=True)` so the tuned parameters keep one home, saved beside `models/facer.*`
in the format `design.design_guide` already loads. Afterwards the scoring timing, the file size and the cold start all open
the same file, and `sha256` in `model_size.csv` is what says so.

Published models are left alone, on their authors' protocol: `crisprHAL 2` ships `WT-SPCAS9.keras`, `BoostMEC (released)`
ships `model.txt`, and `BoostMEC (retrained)` is their convergence rule on their fold, which is what that row claims to be.
Reporting a released tool under our training protocol would mean reporting a model its authors never built. The cost of
keeping both conventions is that the training sets differ -- ours see 33,567 guides, BoostMEC's released model 23,902 -- and
that difference runs against us, since more training data means more nodes to walk: our models are sized and timed at a
disadvantage, not an advantage.

Usage:
    ./run_ext.sh sgrna.cost.mint                                      # mint every configuration below
    ./run_ext.sh sgrna.cost.mint --only lgb045x                       # one of them
    ./run_ext.sh sgrna.cost.mint --dry-run                            # say what would be written, fit nothing

Flags:
    --only TAG [TAG ...]   mint these configurations instead of all of them (`lgb045x`, `cat167x`, `d099x-pf2000`)
    --dry-run              print the artefacts that would be written and their current state, and fit nothing
    --threads N            threads for fitting (default 10; the saved model is set to one thread for scoring either way)

Reads:   data/interim/ via `harness.curated.load_base` and `load_block` (the 33,567 curated guides and the Family A block),
         models/facer.json (the tuned model's own 450-column selection and stored medians, which `lgb045x` and `cat167x`
         share so that the three differ only in library and tree count), and `compare.vs_crisprhal.member_specs` for each
         configuration's tuned parameters
Writes:  models/<tag>.{ubj,txt,cbm} and models/<tag>.json (`column_index`, `medians` and the provenance fields
         `models/facer.json` carries), and one `model_size.csv` row per configuration through `model_size.upsert_rows`,
         with `sha256` of the artefact as the join key every later measurement checks itself against
"""
import argparse
import gzip
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np

from .model_size import RUNJIA, upsert_rows

MODELS = RUNJIA / "models"

#   label in model_size.csv            configuration     file suffix   how its columns are chosen
MINT = (("LightGBM (lgb045x)", "lgb045x", ".txt", "facer"),
        ("CatBoost (cat167x)", "cat167x", ".cbm", "facer"),
        ("FACER tuned, var2000 selector", "d099x-pf2000", ".ubj", "prefilter"))


def _counts(kind, m, cfg, k):
    """Trees, nodes and leaves of the fitted model, counted as `model_size.facer` counts them for the same library."""
    if kind == "xgb":
        df = m.get_booster().trees_to_dataframe()
        leaves = int((df.Feature == "Leaf").sum())
        return dict(trees=int(df.Tree.nunique()), nodes=int(len(df)), leaves=leaves, inner_nodes=int(len(df) - leaves),
                    columns_used=int(len(set(df.Feature) - {"Leaf"})), max_depth=int(cfg["max_depth"]))
    if kind == "lgb":
        df = m.booster_.trees_to_dataframe()
        leaves = int(df.split_feature.isna().sum())
        return dict(trees=int(m.booster_.num_trees()), nodes=int(len(df)), leaves=leaves, inner_nodes=int(len(df) - leaves),
                    columns_used=int(df.split_feature.dropna().nunique()), max_depth=int(cfg["max_depth"]))
    depth, trees = int(cfg["depth"]), int(m.tree_count_)          # oblivious trees: the counts are exact, not counted
    return dict(trees=trees, nodes=trees * 2 ** depth + trees * depth, leaves=trees * 2 ** depth,
                inner_nodes=trees * depth, columns_used=int(np.count_nonzero(m.get_feature_importance())),
                max_depth=depth)


def _save(kind, m, path: Path) -> None:
    (m.booster_ if kind == "lgb" else m).save_model(str(path))


def mint(only=None, dry_run: bool = False, threads: int = 10) -> None:
    sys.path.insert(0, str(RUNJIA))
    from sgrna.compare.vs_crisprhal import member_specs
    from sgrna.harness.curated import load_base, load_block
    from sgrna.harness.run_ablation import _impute, top_columns
    from sgrna.tuning import mix_ecoli as M

    todo = [r for r in MINT if not only or r[1] in only]
    if only and (miss := set(only) - {r[1] for r in MINT}):
        raise SystemExit(f"--only: no such configuration {sorted(miss)}; this module mints {[r[1] for r in MINT]}")
    if dry_run:
        for lab, tag, ext, how in todo:
            art = MODELS / f"{tag}{ext}"
            print(f"  {lab:32s} -> models/{tag}{ext} and models/{tag}.json "
                  f"({'exists, would be replaced' if art.exists() else 'new'}); columns: {how}", flush=True)
        print(f"\n  models/facer.ubj is not in this list and is not touched "
              f"({(MODELS / 'facer.ubj').stat().st_size:,} bytes)", flush=True)
        return

    X, y, _, protos = load_base()
    A, _ = load_block("a_flank", protos)
    X = np.hstack([X, A]).astype(np.float32)
    print(f"  the curated matrix: {X.shape[0]:,} guides x {X.shape[1]:,} columns", flush=True)
    facer_meta = json.loads((MODELS / "facer.json").read_text())
    pf_top = None
    rows = []
    for lab, tag, ext, how in todo:
        kind, _, k, cfg = member_specs([tag.split("-pf")[0]])[0]
        cfg = dict(cfg, n_estimators=k)
        if how == "facer":
            cols = np.asarray(facer_meta["column_index"])
            med = np.asarray(facer_meta["medians"], dtype=np.float32)
            assert len(cols) == int(cfg["nf"]), f"{tag}: stored selection is {len(cols)}, the configuration asks {cfg['nf']}"
        else:                                                   # the pre-filter picks its own columns, on these same guides
            pf = int(tag.split("-pf")[1])
            if pf_top is None:
                Ai, _ = _impute(X, X[:1])
                pf_top = top_columns(Ai, y, 41, 900, prefilter=pf)
            cols = np.asarray(pf_top[: int(cfg["nf"])])
            med = np.nanmedian(X[:, cols], axis=0)
            med = np.where(np.isnan(med), 0.0, med).astype(np.float32)
        B = X[:, cols]
        Xf = np.where(np.isnan(B), med, B)
        M.THREADS = threads
        t0 = time.perf_counter()
        m = M.fit_predict(kind, cfg, Xf, y, Xf[:1], 41, return_model=True)
        secs = time.perf_counter() - t0
        try:
            m.set_params(n_jobs=1)                              # scored on one thread, as every cost measurement scores
        except Exception:
            pass                                                # CatBoost refuses to reparameterise a fitted model; `load_shipped`
                                                                # asks for one thread at predict time instead, where it is read
        art = MODELS / f"{tag}{ext}"
        _save(kind, m, art)
        raw = art.read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        (MODELS / f"{tag}.json").write_text(json.dumps(
            {"model": tag, "settings": cfg, "seed": 41, "n_train": int(len(y)),
             "n_columns_offered": int(X.shape[1]), "columns": [facer_meta["columns"][i] for i in range(len(cols))]
             if how == "facer" else None, "column_index": [int(c) for c in cols],
             "medians": [float(v) for v in med], "sha256": sha,
             "trained_on": f"all {len(y):,} curated guides of the E. coli SpCas9 screen, seed 41, "
                           f"{'the tuned model' + chr(39) + 's own 450-column selection' if how == 'facer' else 'the variance pre-filter' + chr(39) + 's own selection'}",
             "minted_by": "sgrna.cost.mint"}, indent=1))
        c = _counts(kind, m, cfg, k)
        rows.append(dict(model=lab, **c, columns_selected=int(cfg["nf"]), bytes_file=len(raw),
                         bytes_json=float("nan"), bytes_gzip=len(gzip.compress(raw, 9)), parameters=np.nan,
                         n_train=int(len(y)), sha256=sha))
        print(f"  {lab:32s} {c['trees']:,} trees, {c['leaves']:,} leaves, {len(raw):,} bytes, "
              f"fitted in {secs:.0f} s -> models/{tag}{ext}  sha256 {sha[:12]}", flush=True)
    upsert_rows(rows)
    print(f"\n  {len(rows)} artefact(s) minted; models/facer.ubj untouched at "
          f"{(MODELS / 'facer.ubj').stat().st_size:,} bytes", flush=True)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--only", nargs="+", help="mint these configurations instead of all of them")
    ap.add_argument("--dry-run", action="store_true", help="say what would be written, fit nothing")
    ap.add_argument("--threads", type=int, default=10, help="threads for fitting")
    a = ap.parse_args(argv)
    mint(only=a.only, dry_run=a.dry_run, threads=a.threads)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
