"""crisprHAL 2 needs 1.7 to 2.5 times as many labelled guides as FACER to reach the same accuracy, at every accuracy level that both models reach. The one architecture-free comparison.

Every cost measure in Part 3 depends on how the computation is organised --
FLOPs on the architecture, CPU-seconds on the hardware, bytes moved on the
access pattern. **Sample complexity does not.** It asks how much labelled data a
method needs to reach a given accuracy, which is a property of the method's
inductive bias and nothing else, and it is the comparison the report flags as
"the fair fight neither of us has run".

Protocol, identical for both models so the curves are comparable:

  * The test set is **fold 1** of `KFold(5, shuffle=True, random_state=41)` over
    `expanded_meta.json`'s order -- the same split every other head-to-head arm
    uses. It is fixed across every training size, so the curves differ only in
    what the model was trained on.
  * Training subsets are drawn from the remaining 26,853 guides, nested so that
    a larger subset contains the smaller ones. Nesting matters: without it, a
    dip in the curve could be a lucky or unlucky subset rather than a sample-size
    effect.
  * Epochs, settings and architecture are held at each model's published
    defaults. Tuning at every size would measure tuning, not sample complexity.

    python -m sgrna.compare.sample_complexity --model facer
    .venv-crisprhal/bin/python -m sgrna.compare.sample_complexity --model crisprhal

`--model tuned` is the same curve again with the tuned model (`data_efficiency.csv`): fold k of the same split, the same nested subsets of 4,000 to 26,853 guides (seed 41), selection refitted at every size, against
crisprHAL 2's stored curve above (seed 41). Its arms are the champion, the tuned XGBoost d099x, and a size-scaled variant that keeps the tuned settings but sets the tree count by a 10% inner validation split (early
stopping), since 4,000 trees at a small n may overfit:

    python -m sgrna.compare.sample_complexity --model tuned [--folds 1 2] [--sizes 4000 8000]

Run:
    ./run_ext.sh sgrna.compare.sample_complexity --model facer [--seeds N ...] [--folds N ...]
    PY=../../.venv-crisprhal/bin/python ./run_ext.sh sgrna.compare.sample_complexity --model crisprhal [--seeds N ...] [--folds N ...]  # TensorFlow interpreter
    ./run_ext.sh sgrna.compare.sample_complexity --model tuned [--folds N ...] [--sizes N ...]
    ./run_ext.sh sgrna.compare.sample_complexity                                                           # the bare command is `--model none`: only prints the summary

Flags:
    --model {facer,crisprhal,tuned,prepare,none}   which curve to fit (default none, which fits nothing and prints the summary of the stored file). `facer`: FACER's
                        default LightGBM, column selection refitted at every size, on the curated rows with family A. `crisprhal`: their architecture at its
                        published defaults (their model-specific epochs, batch 1,024; needs TensorFlow). `tuned`: champion, tuned d099x and d099x with early
                        stopping on a 10% inner split, all XGBoost, at seed 41. `facer` and `crisprhal` skip rows already in the file and end by printing the
                        summary; `tuned` ends by printing its own table beside crisprHAL 2's stored seed-41 curve
    --seeds N [N ...]   `facer` and `crisprhal` only: the seeds of the nested subsets and of the model (default 41 42 for `facer`, 41 for `crisprhal`);
                        ignored by `tuned`, which uses 41
    --folds N [N ...]   which folds of `KFold(5, shuffle=True, random_state=41)` are the test sets, 1 to 5 (default all five)
    --sizes N [N ...]   `tuned` only: the training sizes (default 4000 8000 13880 20000 26853, the sizes of the other two curves); `facer` and `crisprhal`
                        always use the default sizes and drop any larger than the training fold

Reads:   data/interim/expanded_X.npy and expanded_meta.json (the curated cohort and its order), data/interim/features/a_flank_curated.csv (family A);
         `crisprhal`: external_data/crisprHAL (their model code and the WT-SpCas9 files); `tuned`: results/tune_configs.json, results/tune_stage2.csv (through
         `sgrna.tuning.tune_ecoli`) and sample_complexity.csv
Writes:  sample_complexity.csv in the main project's results/ (`config.RESULTS`, which `run_ext.sh` does not redirect; `facer` and `crisprhal`: one row per
         model, seed, fold and training size, replacing a row with the same key); results/data_efficiency.csv (`tuned`: one row per arm, fold and size,
         rewritten after every size)
         Unmarked `results/` is `EXT_OUT` (the fork's Runjia/results); `config.RESULTS` is the results/ folder of
         RSI09_ROOT, the main project.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys
import time

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import r2_score
from sklearn.model_selection import KFold

if __package__ in (None, ""):                 # run as a script from the TF venv
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
    from sgrna import config
else:
    from .. import config

MAIN_OUT = config.RESULTS / "sample_complexity.csv"
SIZES = (4000, 8000, 13880, 20000, 26853)


def _fixed_split(n: int, seed: int = 41, fold: int = 1):
    """Fold `fold` of the shared 5-fold split: the same test sets as every other arm.

    Originally this returned fold 1 only, which made the curve a statement about
    one test set. A claim of the form "model A needs half the labelled guides"
    has to survive the choice of test set, so the fold is now a parameter and
    the summary aggregates over it.
    """
    splits = list(KFold(5, shuffle=True, random_state=seed).split(np.arange(n)))
    tr, va = splits[fold - 1]
    return tr, va


def _nested_subsets(train_idx: np.ndarray, sizes, seed: int):
    """Shuffle once, then take prefixes, so each subset contains the smaller ones."""
    order = np.random.default_rng(seed).permutation(train_idx)
    return {s: order[:s] for s in sizes if s <= len(order)}


def _append(row: dict):
    df = pd.DataFrame([row])
    if MAIN_OUT.exists() and MAIN_OUT.stat().st_size:
        prev = pd.read_csv(MAIN_OUT)
        key = ["model", "seed", "fold", "n_train"]
        prev = prev[~(prev[key].astype(str)
                      .apply(tuple, axis=1)
                      .isin([tuple(str(row[k]) for k in key)]))]
        df = pd.concat([prev, df], ignore_index=True)
    df.to_csv(MAIN_OUT, index=False)


def facer(sizes=SIZES, seeds=(41, 42), folds=(1, 2, 3, 4, 5), verbose: bool = True):
    """FACER's curve: selection and champion refitted at every training size."""
    import lightgbm as lgb

    from .headtohead import _assemble
    from ..harness.run_ablation import _impute, top_columns
    from ..tuning.tune import DEFAULT

    X, y, names = _assemble("curated_flank", verbose=verbose)
    done = set()
    if MAIN_OUT.exists() and MAIN_OUT.stat().st_size:
        p = pd.read_csv(MAIN_OUT)
        done = set(zip(p["model"], p["seed"], p.get("fold", 1), p["n_train"]))

    for fold in folds:
      tr_all, va = _fixed_split(len(y), fold=fold)
      for seed in seeds:
        for n, idx in _nested_subsets(tr_all, sizes, seed).items():
            if ("FACER", seed, fold, n) in done:
                continue
            t0 = time.time()
            X_tr, X_va = _impute(X[idx], X[va])
            top = top_columns(X_tr, y[idx], seed, config.N_FEATURES)
            m = lgb.LGBMRegressor(random_state=seed, n_jobs=-1, verbose=-1,
                                  **DEFAULT)
            m.fit(X_tr[:, top], y[idx])
            pred = m.predict(X_va[:, top])
            row = dict(model="FACER", seed=seed, fold=fold, n_train=int(n),
                       n_test=int(len(va)),
                       spearman=float(spearmanr(y[va], pred).statistic),
                       r2=float(r2_score(y[va], pred)),
                       fit_seconds=round(time.time() - t0, 1))
            _append(row)
            if verbose:
                print(f"  FACER fold {fold} n={n:6d} seed {seed}: rho "
                      f"{row['spearman']:.4f}  ({row['fit_seconds']:.0f}s)",
                      flush=True)


def crisprhal(sizes=SIZES, seeds=(41,), folds=(1, 2, 3, 4, 5), verbose: bool = True):
    """crisprHAL 2's curve: their architecture, their defaults, our split."""
    import tensorflow as tf

    from sgrna.compare.crisprhal_runs import MODEL, META_PATH, _load_hal, _read, build_hal

    models, default_epochs, proc = _load_hal()
    meta = json.loads(META_PATH.read_text())
    protos = np.asarray(meta["protospacers"])
    y = np.asarray(meta["y"], dtype=float)
    hal = pd.concat([_read("train"), _read("test")]).drop_duplicates("protospacer")
    seqs = hal.set_index("protospacer")["seq"].reindex(protos).to_numpy()

    done = set()
    if MAIN_OUT.exists() and MAIN_OUT.stat().st_size:
        p = pd.read_csv(MAIN_OUT)
        done = set(zip(p["model"], p["seed"], p.get("fold", 1), p["n_train"]))

    for fold in folds:
      tr_all, va = _fixed_split(len(y), fold=fold)
      X_va = proc.onehotencode(seqs[va])
      for seed in seeds:
        for n, idx in _nested_subsets(tr_all, sizes, seed).items():
            if ("crisprHAL 2", seed, fold, n) in done:
                continue
            tf.keras.backend.clear_session()
            tf.keras.utils.set_random_seed(seed)
            t0 = time.time()
            m = build_hal(models, MODEL, summary=False)
            m.train(proc.onehotencode(seqs[idx]), y[idx],
                    epochs=default_epochs, batch_size=1024, verbose=0)
            pred = np.asarray(m.predict(X_va, verbose=0)).ravel()
            row = dict(model="crisprHAL 2", seed=seed, fold=fold, n_train=int(n),
                       n_test=int(len(va)),
                       spearman=float(spearmanr(y[va], pred).statistic),
                       r2=float(r2_score(y[va], pred)),
                       fit_seconds=round(time.time() - t0, 1))
            _append(row)
            if verbose:
                print(f"  crisprHAL fold {fold} n={n:6d} seed {seed}: rho "
                      f"{row['spearman']:.4f}  ({row['fit_seconds']/60:.1f} min)",
                      flush=True)


def tuned(sizes=SIZES, folds=(1, 2, 3, 4, 5), seed: int = 41):
    """The data-efficiency curve of the tuned model: champion, tuned d099x, and d099x with early stopping, on the same folds and nested subsets as `facer` (written to data_efficiency.csv)."""
    import xgboost as xgb

    from sgrna.harness.curated import load_base, load_block
    from sgrna.harness.run_ablation import _impute, top_columns

    from ..common import OUT as EXT_OUT
    from ..tuning import tune_ecoli as T

    X, y, _, protos = load_base()
    A, _ = load_block("a_flank", protos)
    X = np.hstack([X, A])
    cfgs = json.loads((EXT_OUT / "tune_configs.json").read_text())
    sel = T.selected()
    rows = []
    splits = list(KFold(5, shuffle=True, random_state=41).split(np.arange(len(y))))
    for fold, (tr_all, va) in enumerate(splits, start=1):
        if fold not in folds:
            continue
        order = np.random.default_rng(seed).permutation(tr_all)
        for n in sizes:
            idx = order[:n]
            Xa, Xb = _impute(X[idx], X[va])
            top = top_columns(Xa, y[idx], seed, 900)
            for arm, name, early in (("champion", "champion", False), ("tuned d099x", "d099x", False), ("tuned d099x, early-stopped", "d099x", True)):
                cfg = dict(cfgs[name], n_estimators=int(sel.loc[name, "k"]))
                cols = top[:int(cfg["nf"])]
                if early:
                    rng = np.random.default_rng(seed)
                    p = rng.permutation(n)
                    nv = n // 10
                    va_i, tr_i = p[:nv], p[nv:]
                    m = xgb.XGBRegressor(**dict(T.xgb_params(cfg, seed), early_stopping_rounds=200)).fit(
                        Xa[tr_i][:, cols], y[idx][tr_i], eval_set=[(Xa[va_i][:, cols], y[idx][va_i])], verbose=False)
                    pred = m.predict(Xb[:, cols])
                    trees = int(m.best_iteration) + 1
                else:
                    pred = T.fit_predict(cfg, Xa[:, cols], y[idx], Xb[:, cols], seed)[cfg["n_estimators"]]
                    trees = cfg["n_estimators"]
                rows.append(dict(arm=arm, fold=fold, n_train=n, trees=trees, rho=float(spearmanr(y[va], pred).statistic)))
            print(f"  fold {fold} n {n}: " + " ".join(f"{r['arm'][:14]} {r['rho']:.4f}" for r in rows[-3:]), flush=True)
            pd.DataFrame(rows).to_csv(EXT_OUT / "data_efficiency.csv", index=False)
    d = pd.DataFrame(rows)
    hal = pd.read_csv(MAIN_OUT)
    hal = hal[(hal.model == "crisprHAL 2") & (hal.seed == 41)]
    t = d.pivot_table(index="n_train", columns="arm", values="rho")
    t["crisprHAL 2 (stored)"] = hal.groupby("n_train").spearman.mean()
    print(t.round(4))
    return d


def summary():
    d = pd.read_csv(MAIN_OUT)
    piv = d.pivot_table(index="n_train", columns="model", values="spearman")
    print("\n== Spearman against training size, fixed test set ==")
    print(piv.round(4).to_string())
    if piv.shape[1] == 2:
        # Absolute thresholds are what the report quotes and the only form that
        # compares the two models on one scale. "Share of each model's own best"
        # is printed second and labelled as diagnostic, because it is a
        # statement about each curve's own shape -- two models can both reach
        # 95% of themselves at the same n while being far apart in rho, and
        # quoting it as a data-efficiency claim invites exactly that confusion.
        print("\n== training guides needed to reach an ABSOLUTE rho (reportable) ==")
        for thr in (0.62, 0.66, 0.68):
            line = {}
            for col in piv.columns:
                hit = piv.index[piv[col] >= thr]
                line[col] = int(hit.min()) if len(hit) else None
            print(f"  rho >= {thr:.2f}: " +
                  "  ".join(f"{k} {v}" for k, v in line.items()))

        full = piv.max()
        print("\n== diagnostic only, NOT a data-efficiency claim: "
              "share of each model's own best ==")
        for frac in (0.90, 0.95, 0.99):
            line = {}
            for col in piv.columns:
                hit = piv.index[piv[col] >= frac * full[col]]
                line[col] = int(hit.min()) if len(hit) else None
            print(f"  {frac:.0%} of own best: " +
                  "  ".join(f"{k} {v}" for k, v in line.items()))
    return d


COLAB_INPUT = pathlib.Path(__file__).resolve().parents[2] / "colab" / "sample_complexity_labels.csv.gz"


def prepare() -> pathlib.Path:
    """Write the only input the Colab run needs from this side: the curated protospacers in `expanded_meta.json`'s order and their labels.

    The fits themselves need three things -- the guide order (so `_fixed_split`
    and `_nested_subsets` rebuild the same subsets), the curated label, and the
    378-nt context of each guide. Only the first two are ours: crisprHAL's own
    repository carries a 378-nt row for **every one** of the 33,567 curated
    protospacers, so the Colab cell clones that for the sequences and the
    network both, and needs no upload. 0.6 MB gzipped, deterministic (mtime 0),
    so re-running this does not churn the file's bytes.
    """
    import gzip

    meta = json.loads((config.INTERIM / "expanded_meta.json").read_text())
    body = pd.DataFrame({"protospacer": np.asarray(meta["protospacers"]),
                         "y": np.asarray(meta["y"], dtype=float)}).to_csv(index=False).encode()
    COLAB_INPUT.parent.mkdir(parents=True, exist_ok=True)
    with gzip.GzipFile(COLAB_INPUT, "wb", mtime=0) as fh:
        fh.write(body)
    print(f"{COLAB_INPUT.relative_to(COLAB_INPUT.parents[1])}: {len(body.splitlines()) - 1:,} guides, "
          f"{COLAB_INPUT.stat().st_size / 1e6:.2f} MB gzipped")
    return COLAB_INPUT


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--model", choices=["facer", "crisprhal", "tuned", "prepare", "none"],
                    default="none")
    ap.add_argument("--seeds", type=int, nargs="*", default=None)
    ap.add_argument("--folds", type=int, nargs="*", default=None)
    ap.add_argument("--sizes", type=int, nargs="*", default=None, help="tuned: training sizes (default: the five of the curve)")
    a = ap.parse_args(argv)
    if a.model == "prepare":
        prepare()
        return 0
    if a.model == "facer":
        facer(seeds=tuple(a.seeds) if a.seeds else (41, 42),
               folds=tuple(a.folds) if a.folds else (1, 2, 3, 4, 5))
    elif a.model == "tuned":
        tuned(sizes=tuple(a.sizes) if a.sizes else SIZES, folds=tuple(a.folds) if a.folds else (1, 2, 3, 4, 5))
        return 0
    elif a.model == "crisprhal":
        crisprhal(seeds=tuple(a.seeds) if a.seeds else (41,),
                  folds=tuple(a.folds) if a.folds else (1, 2, 3, 4, 5))
    summary()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
