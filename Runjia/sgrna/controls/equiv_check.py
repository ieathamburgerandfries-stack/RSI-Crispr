"""Recorded equivalence of the array-based featurisers with the originals, of the predictions built on them, and of the shared fit helper with the inline fit it replaced.

Whole curated cohort (33,567 guides): `base_fast.matrix_fast` against the stored base matrix, `a_flank_fast.build_matrix` against the
stored family A block; then a model trained on the stored matrices predicts 3,000 held-out guides from the stored features and from
the fast ones; the largest absolute difference is recorded. Under `--fit-helper` the module does a second, separate thing on the same
split: `folds.fit` and `folds.boost` against the inline `XGBRegressor(**champion_params(seed))` fit that each experiment used to write
out for itself, at four settings, and the same fit at three thread counts, because `folds.boost` defaults to `folds.N_JOBS` where
`champion_params` asks for -1. The two write different files and never run together.

    python -m sgrna.controls.equiv_check

Report section: Part 5.

Run:
    ./run_ext.sh sgrna.controls.equiv_check                 # the featurisers and the predictions built on them
    ./run_ext.sh sgrna.controls.equiv_check --fit-helper    # the shared fit helper against the inline champion fit

Flags:
    --fit-helper   record the fit helper instead of the featurisers, in `fit_helper_equivalence.csv`: `folds.fit` and `folds.boost` against the inline
      `XGBRegressor(**champion_params(seed))` fit that each experiment used to write out for itself, on the same 24,000/3,000 split, at four settings (the
      champion at seeds 41 and 42, depth 5 on top of it, and 200 trees at a learning rate of 0.1 at seed 43), and the champion at three thread counts; then the
      settings of the seven models `interpret/importance._model` builds, read off the built objects, as a tripwire on that module's `OWN_SETTINGS` and on
      `harness.evaluate._make`. The only flag, and the two parts are kept apart because the featuriser part records timings, which do not reproduce between runs,
      and the report quotes them.
    (bare command)   rebuilds the base and family A matrices of the curated cohort with the array-based featurisers, compares them with the stored
  ones, fits the champion and d099x models (the selected tree count of each, from the stage-2 tuning table) on the first 24,000 guides with the stored
  features, predicts guides 24,000 to 26,999 from the stored and from the fast features, and writes the record. Importing the module does nothing; the work is in
  main() and fit_helper().

Reads:   data/interim/expanded_X.npy and expanded_meta.json (the stored base matrix); data/interim/features/a_flank_curated.csv (the stored family A block);
         data/interim/curated_guide_index.csv; data/interim/qct_lookup_tables.json; data/interim/v_column_mapping.json; results/tune_configs.json and
         results/tune_stage2.csv (the model settings and their tree counts)
Writes:  results/featuriser_equivalence.csv (columns item, value: name equality, NaN-pattern equality and largest absolute difference of the base and family A
         columns, the number of guides, milliseconds per guide of each featuriser, and the largest absolute prediction difference of each model)
         results/fit_helper_equivalence.csv, under --fit-helper (columns item, value: the settings compared, whether `folds.fit` and `folds.boost` match the
         inline fit exactly, their largest absolute difference from it, whether the champion predicts the same at n_jobs -1, 3 and 1, and nine rows for the model
         factory: how many names it builds, and the tree counts, leaves and alphas of each)
"""
import json
import time

import numpy as np
import pandas as pd

from sgrna import config
from sgrna.build import featurise, qct
from sgrna.harness.curated import load_base, load_block
from sgrna.harness.run_ablation import _impute, top_columns

from ..build import a_flank_fast as AF
from ..build import base_fast as BF
from ..tuning import tune_ecoli as T
from ..common import OUT

def main():
    """Rebuild the equivalence record and write it."""
    X, y, names, protos = load_base(); A, An = load_block("a_flank", protos)
    tables, vm = qct.load_tables(), featurise.load_v_mapping()
    idx = pd.read_csv(config.INTERIM / "curated_guide_index.csv").set_index("sgRNAID").reindex(protos).reset_index()
    idx = idx.rename(columns={"index": "sgRNAID"}); idx["located"] = True
    t = time.perf_counter(); Mb, bn = BF.matrix_fast(list(protos), vm, tables); tb = time.perf_counter() - t
    t = time.perf_counter(); Ma, an = AF.build_matrix(idx, tables); ta = time.perf_counter() - t
    rows = [dict(item="base columns: names equal", value=float(list(names) == list(bn))),
            dict(item="base columns: NaN pattern equal", value=float((np.isnan(X) == np.isnan(Mb)).all())),
            dict(item="base columns: max abs difference", value=float(np.nanmax(np.abs(X - Mb)))),
            dict(item="family A columns: names equal", value=float(list(An) == list(an))),
            dict(item="family A columns: NaN pattern equal", value=float((np.isnan(A) == np.isnan(Ma)).all())),
            dict(item="family A columns: max abs difference after float32 cast", value=float(np.nanmax(np.abs(A - Ma.astype(np.float32))))),
            dict(item="guides compared", value=float(len(protos))),
            dict(item="base ms per guide (whole cohort, one call)", value=tb / len(protos) * 1000),
            dict(item="family A ms per guide (whole cohort, one call)", value=ta / len(protos) * 1000)]
    Xs, Xf = np.hstack([X, A]), np.hstack([Mb, Ma.astype(np.float32)])
    tr, te = np.arange(0, 24000), np.arange(24000, 27000)
    Xa, Xb = _impute(Xs[tr], Xs[te]); _, Xc = _impute(Xs[tr], Xf[te])
    top = top_columns(Xa, y[tr], 41, None)
    cfgs = json.loads((OUT / "tune_configs.json").read_text()); sel = T.selected()
    for name in ("champion", "d099x"):
        cfg = dict(cfgs[name], n_estimators=int(sel.loc[name, "k"])); cols = top[:int(cfg["nf"])]; k = cfg["n_estimators"]
        p1 = T.fit_predict(cfg, Xa[:, cols], y[tr], Xb[:, cols], 41)[k]; p2 = T.fit_predict(cfg, Xa[:, cols], y[tr], Xc[:, cols], 41)[k]
        rows.append(dict(item=f"{name}: prediction max abs difference, stored vs fast features", value=float(np.abs(p1 - p2).max())))
    pd.DataFrame(rows).to_csv(OUT / "featuriser_equivalence.csv", index=False)
    print(pd.DataFrame(rows).to_string(index=False))


def fit_helper():
    """`folds.fit` and `folds.boost` against the inline champion fit they replaced, and the same fit at three thread counts."""
    # The shared fit helper against the inline champion fit that the experiments used to spell out for themselves. `folds.fit`
    # returns the fitted model and `folds.boost` is that fit followed by `predict`, so both have to agree with the inline fit to
    # the last bit, at the champion's settings and with overrides on top. The thread count is recorded beside them because
    # `folds.boost` defaults to `folds.N_JOBS` where `champion_params` asks for -1, and a migrated call site inherits that default.
    import xgboost as xgb

    from ..harness import folds as fh
    from ..harness.run_ablation import champion_params

    X, y, names, protos = load_base(); A, An = load_block("a_flank", protos)
    Xs = np.hstack([X, A])
    tr, te = np.arange(0, 24000), np.arange(24000, 27000)
    Xa, Xb = _impute(Xs[tr], Xs[te])
    top = top_columns(Xa, y[tr], 41, config.N_FEATURES)
    rows, ytr = [], y[tr]
    Atr, Ate = Xa[:, top], Xb[:, top]
    worst, same = 0.0, True
    for seed, extra in ((41, None), (42, None), (41, dict(max_depth=5)), (43, dict(n_estimators=200, learning_rate=0.1))):
        pp = dict(champion_params(seed)); pp.update(extra or {})
        inline = xgb.XGBRegressor(**pp).fit(Atr, ytr).predict(Ate)
        viafit = fh.fit(Atr, ytr, seed, extra, n_jobs=None).predict(Ate)
        viabst = fh.boost(Atr, ytr, Ate, seed, extra, n_jobs=None)
        same &= bool(np.array_equal(inline, viafit) and np.array_equal(inline, viabst))
        worst = max(worst, float(np.abs(inline - viafit).max()), float(np.abs(inline - viabst).max()))
    threads = [xgb.XGBRegressor(**dict(champion_params(41), n_jobs=j)).fit(Atr, ytr).predict(Ate) for j in (-1, 3, 1)]
    rows = [dict(item="folds.fit and folds.boost: settings compared with the inline champion fit", value=4.0),
            dict(item="folds.fit and folds.boost: predictions identical to the inline fit", value=float(same)),
            dict(item="folds.fit and folds.boost: max abs prediction difference", value=worst),
            dict(item="champion prediction identical at n_jobs -1, 3 and 1",
                 value=float(all(np.array_equal(threads[0], q) for q in threads[1:])))]

    # The model factory, read off the models it builds rather than off the source. `interpret/importance.py` used to construct these
    # seven itself, five of them from a LightGBM block written out five times; it now calls `harness.evaluate._make` with three
    # settings of its own on top. These rows are the settings that collapse could have moved, so a later edit to either the factory
    # or `importance.OWN_SETTINGS` fails the audit instead of quietly changing `importance_model_*.csv`.
    from ..interpret.importance import _model

    names = ("xgboost", "lightgbm", "random_forest", "extra_trees", "ridge", "elastic_net", "catboost")
    built = {n: _model(n, 41) for n in names}
    gp = {n: m.get_params() for n, m in built.items()}        # CatBoost's get_all_params needs a fitted model; get_params does not
    rows += [dict(item="model factory: names the importance run builds", value=float(len(built))),
             dict(item="model factory: xgboost trees", value=float(gp["xgboost"]["n_estimators"])),
             dict(item="model factory: lightgbm trees", value=float(gp["lightgbm"]["n_estimators"])),
             dict(item="model factory: lightgbm leaves", value=float(gp["lightgbm"]["num_leaves"])),
             dict(item="model factory: random_forest trees, this module's own setting", value=float(gp["random_forest"]["n_estimators"])),
             dict(item="model factory: extra_trees trees, this module's own setting", value=float(gp["extra_trees"]["n_estimators"])),
             dict(item="model factory: ridge alpha", value=float(gp["ridge"]["alpha"])),
             dict(item="model factory: elastic_net alpha, this module's own setting", value=float(gp["elastic_net"]["alpha"])),
             dict(item="model factory: catboost iterations", value=float(gp["catboost"]["iterations"]))]
    pd.DataFrame(rows).to_csv(OUT / "fit_helper_equivalence.csv", index=False)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fit-helper", action="store_true",
                    help="record the fit helper against the inline champion fit instead of the featurisers")
    fit_helper() if ap.parse_args().fit_helper else main()
