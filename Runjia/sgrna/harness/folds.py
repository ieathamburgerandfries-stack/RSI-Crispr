"""Fold assignment by whole groups, and the fit-and-score step that the held-out-gene experiments share.

`fold_ids` puts whole groups (a gene, or a 100 kb block for guides outside any gene) into folds, so that no group is split between training and test: this is the paper's fold design, and nine experiments
and the design benchmark use it. `fit_predict` is the one fit those experiments repeat: impute, rank the columns with the throw-away selector (`rank_columns`), keep the top `n_features`, fit the champion (`boost`) and predict.
Both were helpers of `controls/sealed_holdout_gene.py`, which other modules imported as `sg` and whose module-level `N_JOBS` five of them set (`folds.N_JOBS = threads`).

Library: no command line; imported by sgrna.cohorts.curated_ablation, sgrna.compare.boostmec, sgrna.compare.human_baseline, sgrna.compare.vs_crisprhal,
  sgrna.controls.mappability_stratum, sgrna.controls.sealed, sgrna.design.design_benchmark, sgrna.interpret.flank_scale, sgrna.interpret.flank_signal and
  sgrna.interpret.interp_extra.

Provides:
    N_JOBS   threads used by the fits below when `n_jobs` is not given (3); callers set `folds.N_JOBS = threads` before a long run
    fold_ids(groups, n_splits=5, seed=41)   an integer array, the fold (0 to n_splits - 1) of each row: whole groups in random order, each placed in the fold
      that is smallest so far
    rank_columns(X_tr, y_tr, seed=41, n_jobs=...)   column indices, best first, by the gain of the throw-away XGBoost selector fitted on the training rows
    boost(X_tr, y_tr, X_te, seed=41, params=None, n_jobs=...)   predictions on `X_te` of the champion XGBoost (with `params` on top) fitted on columns that
      are already imputed and selected
    fit_predict(X_tr, y_tr, X_te, params=None, n_features=None, seed=41, n_jobs=...)   median-impute from the training rows, keep the top `n_features` columns
      by `rank_columns` (all columns when it is None), fit the champion and return the predictions on `X_te`; `n_jobs=None` leaves both models at their own
      n_jobs of -1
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


def rank_columns(X_tr, y_tr, seed=41, n_jobs=...):
    """Column indices, best first, by the throw-away selector (XGBoost on gain) fitted on the training rows. `n_jobs` as in `fit_predict`."""
    import xgboost as xgb

    from .run_ablation import selector_params

    jobs = N_JOBS if n_jobs is ... else n_jobs
    sp = dict(selector_params(seed))
    if jobs is not None:
        sp["n_jobs"] = jobs
    sel = xgb.XGBRegressor(**sp)
    sel.fit(X_tr, y_tr)
    return np.argsort(sel.feature_importances_)[::-1]


def boost(X_tr, y_tr, X_te, seed=41, params=None, n_jobs=...):
    """Fit the champion (with `params` on top) on already-imputed, already-selected columns and predict `X_te`."""
    import xgboost as xgb

    from .run_ablation import champion_params

    jobs = N_JOBS if n_jobs is ... else n_jobs
    p = dict(champion_params(seed))
    p.update(params or {})
    if jobs is not None:
        p["n_jobs"] = jobs
    m = xgb.XGBRegressor(**p)
    m.fit(X_tr, y_tr)
    return m.predict(X_te)


def fit_predict(X_tr, y_tr, X_te, params=None, n_features=None, seed=41, n_jobs=...):
    """Impute, select `n_features` columns by the throw-away selector, fit the champion (with `params` on top) and predict `X_te`.

    `n_jobs`: the module's `N_JOBS` by default (set `folds.N_JOBS = threads` before a long run); an integer overrides it; `None` leaves both models at the 
    `n_jobs=-1` of their own parameter sets, which is what `controls/sealed.py --parts holdout` and the human-matrix experiments have always used.
    """
    from .run_ablation import _impute

    X_tr, X_te = _impute(X_tr, X_te)
    if n_features and n_features < X_tr.shape[1]:
        top = rank_columns(X_tr, y_tr, seed, n_jobs)[:n_features]
        X_tr, X_te = X_tr[:, top], X_te[:, top]
    return boost(X_tr, y_tr, X_te, seed, params, n_jobs)
