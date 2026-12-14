"""Fold assignment by whole groups, and the fit-and-score step that the held-out-gene experiments share.

`fold_ids` puts whole groups (a gene, or a 100 kb block for guides outside any gene) into folds, so that no group is split between training and test: this is the paper's fold design, and nine experiments
and the design benchmark use it. `fit_predict` is the one fit those experiments repeat: impute, rank the columns with the throw-away selector (`run_ablation.top_columns`), keep the top `n_features`, fit the champion (`boost`) and predict.
Both were helpers of `controls/sealed_holdout_gene.py`, which other modules imported as `sg` and whose module-level `N_JOBS` five of them set (`folds.N_JOBS = threads`).

Library: no command line; imported by sgrna.cohorts.curated_ablation, sgrna.cohorts.data_ablation, sgrna.cohorts.shape_ablate, sgrna.compare.boostmec,
  sgrna.compare.cui_screen, sgrna.compare.human_baseline, sgrna.compare.human_shape, sgrna.compare.vs_crisprhal, sgrna.controls.diagnose, sgrna.controls.equiv_check,
  sgrna.controls.genome_build, sgrna.controls.mappability_stratum, sgrna.controls.rederive, sgrna.controls.sealed, sgrna.controls.selector_audit,
  sgrna.design.design_benchmark, sgrna.interpret.flank_scale, sgrna.interpret.flank_signal, sgrna.interpret.importance, sgrna.interpret.interp_extra,
  sgrna.interpret.redescription and sgrna.interpret.representation.

Provides:
    N_JOBS   threads used by the fits below when `n_jobs` is not given (3); callers set `folds.N_JOBS = threads` before a long run
    fold_ids(groups, n_splits=5, seed=41)   an integer array, the fold (0 to n_splits - 1) of each row: whole groups in random order, each placed in the fold
      that is smallest so far
    fit(X_tr, y_tr, seed=41, params=None, n_jobs=..., sample_weight=None)   the champion XGBoost (with `params` on top), fitted on columns that
      are already imputed and selected, returned as the model: the experiments that read SHAP, importances or the booster off a fit need it
    boost(X_tr, y_tr, X_te, seed=41, params=None, n_jobs=...)   predictions on `X_te` of that same fit, which is all it is -- `fit(...).predict(X_te)`
    fit_predict(X_tr, y_tr, X_te, params=None, n_features=None, seed=41, n_jobs=...)   median-impute from the training rows, keep the top `n_features` columns
      by `run_ablation.top_columns` (all columns when it is None), fit the champion and return the predictions on `X_te`; `n_jobs=None` leaves both models at their own
      n_jobs of -1
    run_arm(X, y, names, parts, label, tag, groups=None, seeds=(41, 42, 43), n_features=None, overrides=None, lead=None)   cross-validate the base columns plus extra
      blocks `parts` (a list of `(array, names, family)`) with `run_ablation.cross_validate`, resuming from `results/folds_<tag>.csv`, and return the row of an arm
      table: `arm`, the entries of `lead`, `n_cols`, `n_ext`, the mean and sd of Spearman over the folds, R2, the mean number of extra columns selected and the
      per-fold Spearman joined by `;`
    append_arms(rows, path)   write `rows` (a dict or a list of dicts, one per arm) to the table at `path`, replacing arms of the same name and keeping the rest
"""
from __future__ import annotations

import numpy as np

N_JOBS = 3


def fold_ids(groups: np.ndarray, n_splits: int = 5, seed: int = 41) -> np.ndarray:
    """Whole groups to folds: groups in random order, each to the currently smallest fold."""
    rng = np.random.default_rng(seed)
    u, inv = np.unique(groups, return_inverse=True)
    sizes = np.bincount(inv)
    fold_of = np.empty(len(u), dtype=int)
    load = np.zeros(n_splits)
    for g in rng.permutation(len(u)):
        k = int(np.argmin(load))
        fold_of[g] = k
        load[k] += sizes[g]
    return fold_of[inv]


def fit(X_tr, y_tr, seed=41, params=None, n_jobs=..., sample_weight=None):
    """Fit the champion (with `params` on top) on already-imputed, already-selected columns and return the fitted model.

    The model itself, not its predictions, because more than half of the experiments that fit the champion need it afterwards: to read
    SHAP off it, to read `feature_importances_`, to dump or save the booster, to time `predict` on its own, or to score several
    perturbed test matrices from the one fit. `boost` is this function followed by `predict`.
    """
    import xgboost as xgb

    from .run_ablation import champion_params

    jobs = N_JOBS if n_jobs is ... else n_jobs
    p = dict(champion_params(seed))
    p.update(params or {})
    if jobs is not None:
        p["n_jobs"] = jobs
    m = xgb.XGBRegressor(**p)
    m.fit(X_tr, y_tr, sample_weight=sample_weight)
    return m


def boost(X_tr, y_tr, X_te, seed=41, params=None, n_jobs=...):
    """Fit the champion (with `params` on top) on already-imputed, already-selected columns and predict `X_te`."""
    return fit(X_tr, y_tr, seed, params, n_jobs).predict(X_te)


def fit_predict(X_tr, y_tr, X_te, params=None, n_features=None, seed=41, n_jobs=...):
    """Impute, select `n_features` columns by the throw-away selector, fit the champion (with `params` on top) and predict `X_te`.

    `n_jobs`: the module's `N_JOBS` by default (set `folds.N_JOBS = threads` before a long run); an integer overrides it; `None` leaves both models at the 
    `n_jobs=-1` of their own parameter sets, which is what `controls/sealed.py --parts holdout` and the human-matrix experiments have always used.
    """
    from .run_ablation import _impute, top_columns

    X_tr, X_te = _impute(X_tr, X_te)
    if n_features and n_features < X_tr.shape[1]:
        top = top_columns(X_tr, y_tr, seed, n_features, n_jobs=n_jobs)
        X_tr, X_te = X_tr[:, top], X_te[:, top]
    return boost(X_tr, y_tr, X_te, seed, params, n_jobs)


def run_arm(X, y, names, parts, label, tag, groups=None, seeds=(41, 42, 43), n_features=None, overrides=None, lead=None):
    """Cross-validate the base columns `X` plus the extra blocks `parts` and return the arm's row (see the header). `lead` goes right after `arm` in the row."""
    import pandas as pd

    from .. import config
    from .run_ablation import cross_validate, top_columns

    Xs, nms, fams = [X], list(names), ["base"] * len(names)
    for arr, nm, fam in parts:
        Xs.append(arr); nms += nm; fams += [fam] * len(nm)
    Xa = np.hstack(Xs)
    res = cross_validate(Xa, y, nms, fams, n_features=n_features or config.N_FEATURES, seeds=list(seeds), n_splits=config.N_SPLITS, verbose=False,
                         groups=groups, tag=tag, experiment=label, champion_overrides=overrides)
    folds = pd.read_csv(config.RESULTS / f"folds_{tag}.csv")
    folds = folds[folds.experiment == label].sort_values(["seed", "fold"])
    return dict(arm=label, **(lead or {}), n_cols=Xa.shape[1], n_ext=sum(a.shape[1] for a, _, _ in parts),
                spearman=res["summary"]["spearman"]["mean"], spearman_sd=res["summary"]["spearman"]["sd"], r2=res["summary"]["r2"]["mean"],
                n_selected_ext=float(folds.n_engineered_selected.mean()), fold_rho=";".join(f"{v:.5f}" for v in folds.spearman))


def append_arms(rows, path):
    """Write `rows` (a dict, or a list of dicts, each with an `arm`) to the table at `path`: an arm already there is replaced, the others are kept."""
    import pandas as pd

    new = pd.DataFrame([rows] if isinstance(rows, dict) else rows)
    if path.exists():
        old = pd.read_csv(path)
        new = pd.concat([old[~old["arm"].isin(new["arm"])], new], ignore_index=True)
    new.to_csv(path, index=False)
