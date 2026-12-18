"""FACER's default model stores 6,338 leaf values against 790,533 parameters for crisprHAL 2, but the tuned FACER model is larger on disk than crisprHAL 2's file.

Three parts (a positional argument; no argument runs `facer`): `facer` and `hal` write `model_size.csv`, `complexity` writes `complexity.json` and counts the same objects on a model fitted on the whole cohort.

FACER's deployed model is the boosted trees alone (the 300-tree selector that picks the columns is not needed at prediction time, only the list of selected
columns). Both are refitted here on one training fold of the curated cohort exactly as `vs_crisprhal.train_predict` fits them, and the booster is counted:
trees, total nodes, leaves (the numbers a model has to remember: one value per leaf, a split per inner node) and the size of the saved file (XGBoost's binary UBJ format, and its JSON form). crisprHAL 2 is
counted from its released Keras file (parameters) and the file on disk; each file is also gzipped (level 9), so that LightGBM's text format (BoostMEC, `boostmec.py size`),
XGBoost's binary one and Keras' zip can be compared on the bytes that carry information.

    OMP_NUM_THREADS=2 ./run_ext.sh sgrna.cost.model_size                    # FACER, main environment
    OMP_NUM_THREADS=2 ./run_ext.sh sgrna.cost.model_size facer --prefilter 2000   # the two FACER models on the variance pre-filter's columns
    .venv-crisprhal/bin/python -m sgrna.cost.model_size hal               # crisprHAL 2, TensorFlow environment
    ./run_ext.sh sgrna.cost.model_size complexity                          # the default model fitted on the whole cohort: how much of it is used

------------------------------------------------------------------------------------------------------------------------------
complexity
------------------------------------------------------------------------------------------------------------------------------
A convolutional network is quoted by its trainable parameter count because that
is what is fitted and what has to be stored: crisprHAL 2's WT-SpCas9 model holds
**790,533** of them across 37 layers (823,301 for eSpCas9). A gradient-boosted
tree ensemble has no weight matrices, so the honest analogue is what the fit
actually stores:

  * one **leaf value** per leaf -- these are the fitted real numbers, the closest
    thing to a weight;
  * one (feature index, threshold) pair per **internal node** -- the structure,
    chosen rather than optimised by gradient, but still fitted from the data.

Both are reported below, so the comparison can be made on either definition.

Three numbers matter more than the total for interpretability, and have no CNN
equivalent at all:

  * **`max_depth`** caps the interaction order. At 4, no term in the model
    involves more than four features -- a hard structural bound, not an
    empirical observation.
  * **how many of the 6,517 columns the fit ever looks at**, and how
    concentrated the gain is across them.
  * **how much of the model a straight line reproduces** -- 95.6% of rho on a
    decorrelated basis (Appendix B), which says the fitted function is mostly a
    sum of one-dimensional effects and can be read as one.

Run:
    (the part is the first command-line word, `sys.argv[1]`; there are no `--` flags; with no word it runs `facer`, with `facer`, `hal` or `complexity` that part, and with any other word, `--help` included, it prints this header and runs nothing)
    OMP_NUM_THREADS=2 ./run_ext.sh sgrna.cost.model_size                                  # `facer`, the default
    PY=<project>/.venv-crisprhal/bin/python ./run_ext.sh sgrna.cost.model_size hal       # crisprHAL 2, TensorFlow interpreter (as `cost_chain.sh` runs it)
    ./run_ext.sh sgrna.cost.model_size complexity                                         # the default model on the whole cohort

Flags: `--prefilter N` (`facer` only, see below); otherwise none -- the first command-line word selects the part:
    facer              (default) FACER's default (`champion`) and tuned (`d099x`) models fitted on the training part of the first fold of a five-fold split
                        with seed 41, then counted: trees, nodes, leaves, inner nodes, columns used and offered, maximum depth, and the bytes of the saved XGBoost file (UBJ),
                        its JSON form and the gzipped UBJ; replaces those two rows of `model_size.csv`.
                        `--prefilter N` selects the columns through `top_columns`' label-free variance pre-filter to N columns instead, sizes only the two
                        FACER models and writes them as `<model>, varN selector`, beside the unfiltered rows rather than replacing them. The fitted model
                        differs because the columns differ, which is the whole reason this is measured and not assumed (section 126)
    hal                 crisprHAL 2's released Keras file `WT-SPCAS9.keras`: parameter count, bytes and gzipped bytes; replaces its row of `model_size.csv`
    complexity          the champion model fitted on the whole cohort (base + family A, 300 columns selected): trees, leaves, internal nodes, parameter counts
                        with and without structure, how many columns it ever splits on, how many carry half the gain, the share of the top ten, with crisprHAL 2's parameter
                        counts beside them (`HAL_PARAMS`, typed in); writes `complexity.json`
Environment: environment variable EXT_OUT names the folder of both files (default `Runjia/results`); `hal` sets TF_CPP_MIN_LOG_LEVEL to 3.

Reads:   data/interim/expanded_X.npy, expanded_meta.json and features/a_flank_curated.csv (`facer`, `complexity`); results/tune_configs.json, tune_stage2.csv
         and mix_finalists.csv (`facer`, for the configurations and tree counts); external_data/crisprHAL/models/WT-SPCAS9.keras (`hal`);
         results/model_size.csv (to keep the other models' rows)
Writes:  results/model_size.csv (`facer`, `hal`; one row per model, the rows of other models, such as BoostMEC's, are kept, each where it already sits -- `upsert_rows`,
         which `compare/boostmec.py` writes its own row through as well) and results/complexity.json
         (`complexity`)
"""
from __future__ import annotations

import gzip
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
RUNJIA = HERE.parents[2]
ROOT = HERE.parents[3]
from . import OUT as _OUT                                                # the package's one output folder
OUTF = _OUT / "model_size.csv"
COMPLEXITY_OUT = OUTF.parent / "complexity.json"
HAL_PARAMS = {"WT-SpCas9": 790_533, "eSpCas9": 823_301, "layers": 37}


def facer() -> None:
    sys.path.insert(0, str(RUNJIA))
    import tempfile

    import xgboost as xgb
    from sklearn.model_selection import KFold

    from sgrna.harness.curated import load_base, load_block
    from sgrna.compare.vs_crisprhal import member_specs
    from sgrna.harness.run_ablation import _impute, top_columns
    from sgrna.tuning import tune_ecoli as T

    X, y, names, protos = load_base()
    A, _ = load_block("a_flank", protos)
    X = np.hstack([X, A]).astype(np.float32)
    tr, va = next(iter(KFold(5, shuffle=True, random_state=41).split(np.arange(len(y)))))
    Xtr, ytr = X[tr], y[tr]
    Atr, _ = _impute(Xtr, Xtr[:1])
    pf = None                                   # --prefilter N: size the model the variance pre-filter's columns give
    if "--prefilter" in sys.argv:
        pf = int(sys.argv[sys.argv.index("--prefilter") + 1])
    top = top_columns(Atr, ytr, 41, 900, prefilter=pf)
    suffix = "" if pf is None else f", var{pf} selector"
    rows = []
    members = (("FACER default", "champion"), ("FACER tuned", "d099x"))  if pf is not None else (
              ("FACER default", "champion"), ("FACER tuned", "d099x"),
              ("LightGBM (lgb045x)", "lgb045x"), ("CatBoost (cat167x)", "cat167x"))
    for lab, member in members:
        lab = lab + suffix
        kind, name, k, cfg = member_specs([member])[0]
        cfg = dict(cfg, n_estimators=k)
        cols = top[:int(cfg["nf"])]
        Xa, _ = _impute(Xtr[:, cols], Xtr[:1, cols])
        with tempfile.TemporaryDirectory() as d:
            if kind == "xgb":
                m = xgb.XGBRegressor(**T.xgb_params(cfg, 41)).fit(Xa, T._target(ytr, cfg["target"]))
                df = m.get_booster().trees_to_dataframe()
                leaves = int((df.Feature == "Leaf").sum())
                trees, nodes, inner = int(df.Tree.nunique()), int(len(df)), int(len(df) - leaves)
                used, depth = int(len(set(df.Feature) - {"Leaf"})), int(cfg["max_depth"])
                m.save_model(f"{d}/m.ubj"); native = Path(f"{d}/m.ubj")
                m.save_model(f"{d}/m.json"); js = Path(f"{d}/m.json").stat().st_size
            elif kind == "lgb":
                # constructed as cost.latency._surrogate does, so the size and the latency describe one model
                import lightgbm as lgb
                m = lgb.LGBMRegressor(n_estimators=k, learning_rate=cfg["learning_rate"], num_leaves=int(cfg["num_leaves"]),
                                      max_depth=int(cfg["max_depth"]), n_jobs=1, verbose=-1).fit(Xa, ytr)
                df = m.booster_.trees_to_dataframe()
                leaves = int(df.split_feature.isna().sum())
                trees, nodes, inner = int(m.booster_.num_trees()), int(len(df)), int(len(df) - leaves)
                used = int(df.split_feature.dropna().nunique()); depth = int(cfg["max_depth"])
                m.booster_.save_model(f"{d}/m.txt"); native = Path(f"{d}/m.txt")
                js = float("nan")
            else:
                from catboost import CatBoostRegressor
                m = CatBoostRegressor(iterations=k, learning_rate=cfg["learning_rate"], depth=int(cfg["depth"]),
                                      thread_count=1, verbose=0).fit(Xa, ytr)
                # oblivious trees: every tree is `depth` split conditions and 2**depth leaves, so the counts are exact
                depth = int(cfg["depth"]); trees = int(m.tree_count_)
                leaves = trees * 2 ** depth; inner = trees * depth; nodes = leaves + inner
                used = int(np.count_nonzero(m.get_feature_importance()))
                m.save_model(f"{d}/m.cbm"); native = Path(f"{d}/m.cbm")
                js = float("nan")
            size, size_gz = native.stat().st_size, len(gzip.compress(native.read_bytes(), 9))
        rows.append(dict(model=lab, trees=trees, nodes=nodes, leaves=leaves, inner_nodes=inner, columns_used=used,
                         columns_selected=int(cfg["nf"]), max_depth=depth, bytes_file=size, bytes_json=js,
                         bytes_gzip=size_gz, parameters=np.nan, n_train=len(tr)))
        print(f"  {lab}: {rows[-1]}", flush=True)
    upsert_rows(rows)


def upsert_rows(rows, path: Path | None = None) -> None:
    """Write `rows` into the models table, each replacing the row of the same model **where that row already sits**.

    Dropping the row and appending the new one instead -- what all three writers of this file used to do -- moves it to
    the end on every re-run. That is a byte difference with no change in any value, and it is why `reproduce.py`'s
    `boostmec-size` case failed: the stored file has BoostMEC third, a re-run put it last, every number identical. A
    model the file does not name yet is appended.
    """
    path = path or OUTF
    out = pd.read_csv(path) if path.exists() else pd.DataFrame()
    for row in rows:
        new = pd.DataFrame([row])
        hit = [i for i in range(len(out)) if out.iloc[i]["model"] == row["model"]] if len(out) else []
        out = (pd.concat([out.iloc[:hit[0]], new, out.iloc[hit[0] + 1:]], ignore_index=True) if hit
               else pd.concat([out, new], ignore_index=True))
    out.to_csv(path, index=False)


def hal() -> None:
    import os

    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    import keras

    hal_dir = ROOT / "external_data" / "crisprHAL"
    sys.path.insert(0, str(hal_dir))
    cwd = os.getcwd()
    os.chdir(hal_dir)
    m = keras.models.load_model("models/WT-SPCAS9.keras", compile=False)
    os.chdir(cwd)
    row = dict(model="crisprHAL 2", parameters=int(m.count_params()), bytes_file=int((hal_dir / "models" / "WT-SPCAS9.keras").stat().st_size),
               bytes_gzip=len(gzip.compress((hal_dir / "models" / "WT-SPCAS9.keras").read_bytes(), 9)))
    print(f"  crisprHAL 2: {row}", flush=True)
    upsert_rows([row])


def complexity(seed: int = 41, verbose: bool = True):
    import json

    import xgboost as xgb

    sys.path.insert(0, str(RUNJIA))
    from sgrna import config
    from sgrna.harness.curated import load_base, load_block
    from sgrna.harness.run_ablation import _impute, champion_params, top_columns

    X, y, names, protos = load_base()
    v, fnames = load_block("a_flank", protos)
    X = np.hstack([X, v])
    names = list(names) + list(fnames)
    X, _ = _impute(X, X[:1])

    top = top_columns(X, y, seed, config.N_FEATURES)
    m = xgb.XGBRegressor(**champion_params(seed))
    m.fit(X[:, top], y)

    trees = m.get_booster().trees_to_dataframe()
    leaves = trees[trees["Feature"] == "Leaf"]
    splits = trees[trees["Feature"] != "Leaf"]
    used = splits["Feature"].nunique()
    depth = trees.groupby("Tree")["ID"].count()

    gain = (pd.Series(m.feature_importances_, index=[names[i] for i in top])
            .sort_values(ascending=False))
    share = gain / gain.sum()
    top10 = float(share.head(10).sum())
    n_half = int((share.cumsum() <= 0.5).sum() + 1)

    out = dict(
        n_trees=int(trees["Tree"].nunique()),
        max_depth=int(champion_params(seed)["max_depth"]),
        n_leaves=int(len(leaves)),
        n_internal_nodes=int(len(splits)),
        parameters_leaf_values_only=int(len(leaves)),
        parameters_incl_structure=int(len(leaves) + 2 * len(splits)),
        columns_available=int(X.shape[1]),
        columns_offered_to_the_fit=int(config.N_FEATURES),
        columns_ever_split_on=int(used),
        columns_carrying_half_the_gain=n_half,
        top10_gain_share=round(top10, 4),
        mean_nodes_per_tree=round(float(depth.mean()), 1),
        crisprhal2=HAL_PARAMS,
        ridge_share_of_boosting_rho=0.956,
        top_columns=list(gain.head(15).round(4).items()),
    )
    COMPLEXITY_OUT.write_text(json.dumps(out, indent=2))
    if verbose:
        r = out["parameters_incl_structure"]
        print(f"  {out['n_trees']} trees, depth <= {out['max_depth']}, "
              f"{out['n_leaves']:,} leaves, {out['n_internal_nodes']:,} splits")
        print(f"  fitted numbers: {out['n_leaves']:,} leaf values; "
              f"{r:,} including structure")
        print(f"  crisprHAL 2 (WT-SpCas9): {HAL_PARAMS['WT-SpCas9']:,} "
              f"trainable parameters, {HAL_PARAMS['layers']} layers")
        print(f"  ratio: {HAL_PARAMS['WT-SpCas9'] / r:.0f}x on the inclusive "
              f"count, {HAL_PARAMS['WT-SpCas9'] / out['n_leaves']:.0f}x on leaves")
        print(f"  columns: {out['columns_ever_split_on']} of "
              f"{out['columns_offered_to_the_fit']} offered ever split on; "
              f"{n_half} carry half the gain; top 10 hold {top10:.1%}")
        print(f"written -> {COMPLEXITY_OUT}")
    return out


if __name__ == "__main__":
    {"facer": facer, "hal": hal, "complexity": complexity}.get(sys.argv[1] if len(sys.argv) > 1 else "facer", lambda: print(__doc__))()      # an unknown word, `--help` included, prints this header and starts nothing
