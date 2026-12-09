"""A model that is additive by construction -- one spline per column, or depth-1 boosted stumps -- reaches 100.0% of depth-4 boosting's rho on the full 6,232-column published matrix (0.5284 against 0.5283) and 96.9% on the decorrelated 427-column basis, so the 4-6% that ridge cannot reach there is curvature inside single columns and not interaction between them: splitting ridge -> additive -> depth 4 puts +0.0339 on curvature and -0.0001 on interaction for the full matrix, +0.0029 and +0.0159 for the reduced one. On the curated cohort the same two classes reach 97.7% and 97.2% of the champion (`curated_models.csv`), closing 73% of the gap ridge leaves.

Why this exists
---------------
`additivity_reduced.csv` (Finding 5) shows ridge reaching 95.6% of boosting's
rho on a decorrelated 427-column basis and 93.7% with family A, and the report
reads the remaining 4-6% as "how much accuracy needs interactions". That
reading has a hole: ridge is additive **and linear**, so the gap it leaves
contains two things at once -- interaction between columns, and curvature
within a column. The AT-rich step of Finding 7 (the lowest flank-GC decile
sits about 3.16 units below the rest) is curvature, not interaction, and a
linear coefficient cannot fit a step.

This module separates them with two models that are additive by construction:

  gam_splines   a cubic B-spline basis per column (`--knots` interior knots),
                then ridge over the whole expansion. Each column contributes an
                arbitrary smooth function of itself and nothing else: a GAM.
                Interaction order 1, curvature unrestricted.
  stumps        gradient boosting at depth 1. Every tree splits one column
                once, so the sum is again additive with unrestricted curvature,
                reached by the same algorithm as the depth-4 arm it is compared
                with -- the cleanest possible control for "is it the depth?".
  stumps_long   the same at ten times the trees, because a depth-1 tree is a
                weaker learner and a null from 400 of them could be budget
                rather than structure.
  control_lgb   depth 4, 400 trees: reproduces the stored `lightgbm` column of
                `additivity_reduced.csv` on the same folds, so a drift in the
                data or the environment shows up as a failed positive control
                rather than as a finding.

If the additive models land within about 0.01 of depth-4 boosting, the
interaction term in the report's account is small and Finding 2's per-column
reading of the signal is safe to state as a mechanism. If they land where ridge
does, the gap really is interaction and the per-column reading is incomplete.

The arms are the four column sets of `additivity_reduced.csv`, so every number
here is comparable with the stored ridge and boosting figures: the published
matrix, seed 41, five random-row folds, no column selection.

    ./run_ext.sh sgrna.interpret.additivity_gam                        # the two decorrelated arms, all four models
    ./run_ext.sh sgrna.interpret.additivity_gam --arms all             # the two full-matrix arms as well
    ./run_ext.sh sgrna.interpret.additivity_gam --models gam_splines --knots 10

Flags:
    --arms NAMES        which column sets to run: `reduced` (default, the 427- and 775-column bases), `full` (the 6,232- and
                        6,580-column ones), `all`, or comma-separated keys of `ARMS`
    --models NAMES      which models: comma-separated keys of `MODELS` (default all four), or `all`
    --knots N           interior knots of the per-column spline basis (default 6; the expansion is N + degree - 1 = N + 2
                        columns per input column)
    --seeds S           comma-separated fold seeds (default 41, the seed `additivity_reduced.csv` was run on)
    --max-expanded N    skip `gam_splines` on an arm whose spline expansion would exceed N columns (default 12,000): ridge on
                        the full matrix's expansion needs more memory than the comparison is worth, and the skip is recorded
                        in the output rather than passed over

Reads:   results/additivity_reduced.csv and results/rederived/additivity_reduced.csv (the two reference columns), and the
         published matrix through `build.build_matrix.load_dataset(["a_flank"])` (`data/interim/base_X.npy`,
         `base_meta.json`, `features/a_flank.csv`, all under the main project's root), and the column sets from
         `interpret.representation.column_sets`. For the positive control's target, `results/additivity_reduced.csv`.
Writes:  results/additivity_gam.csv (arm, n_columns, model, spearman, fold_sd, share_of_boosting, share_of_stored_boosting,
         seconds, note), one row per arm and model, replacing the rows of an earlier run for the same pair. The two shares are
         against the re-derived and the stored `lightgbm` column of `additivity_reduced.csv`, which disagree (see below).

Provides: `ARMS` maps each arm key to its label in `additivity_reduced.csv`; `MODELS` maps each model key to the function that
  builds it; `fit_arm(...)` returns one row; `main(argv=None)` is the command above.
"""
from __future__ import annotations

import argparse
import time

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.model_selection import KFold

from .. import config
from ..common import OUT

ARMS = {"reduced_427": "reduced 427 (mono+di+hand)",
        "reduced_775": "reduced 775 (+a_flank)",
        "full_6232": "full 6,232 (base only)",
        "full_6580": "full 6,580 (+a_flank)"}
REDUCED = ("reduced_427", "reduced_775")
FULL = ("full_6232", "full_6580")
MODELS = ("gam_splines", "stumps", "stumps_long", "control_lgb")


def _columns(names, fam):
    """The four column sets of `additivity_reduced.csv`, built the way it builds them."""
    from ..interpret.representation import column_sets

    fam = np.asarray(fam)
    base = np.where(fam == "base")[0]
    flank = np.where(fam != "base")[0]
    s = column_sets([names[i] for i in base])
    red = np.sort(np.concatenate([base[s["mono_di_364"]], base[s["hand_named_only"]]]))
    return {"reduced_427": red,
            "reduced_775": np.sort(np.concatenate([red, flank])),
            "full_6232": base,
            "full_6580": np.sort(np.concatenate([base, flank]))}


def _fit_gam(A, B, y_tr, knots):
    """One cubic spline basis per column, then ridge over the expansion: additive, curvature free."""
    from sklearn.linear_model import RidgeCV
    from sklearn.preprocessing import SplineTransformer, StandardScaler

    keep = A.std(axis=0) > 0                      # a constant column has no spline basis
    A, B = A[:, keep], B[:, keep]
    sc = StandardScaler().fit(A)
    A, B = sc.transform(A), sc.transform(B)
    sp = SplineTransformer(n_knots=knots, degree=3, include_bias=False).fit(A)
    A, B = sp.transform(A), sp.transform(B)
    m = RidgeCV(alphas=np.logspace(-2, 5, 29)).fit(A, y_tr)
    return m.predict(B), A.shape[1]


def _fit_lgb(A, B, y_tr, seed, depth, trees):
    import lightgbm as lgb

    m = lgb.LGBMRegressor(n_estimators=trees, learning_rate=0.05, max_depth=depth,
                          num_leaves=2 if depth == 1 else 31, verbose=-1, random_state=seed)
    m.fit(A, y_tr)
    return m.predict(B), A.shape[1]


def fit_arm(X, y, cols, model: str, seeds, knots: int, max_expanded: int) -> dict:
    """Mean rho over the folds of every seed, on one column set with one model."""
    from ..harness.run_ablation import _impute

    if model == "gam_splines" and len(cols) * (knots + 2) > max_expanded:
        return dict(spearman=np.nan, fold_sd=np.nan, seconds=0.0,
                    note=f"skipped: {len(cols)} columns x {knots + 2} basis functions exceeds --max-expanded {max_expanded}")
    t0, rhos, width = time.time(), [], 0
    for seed in seeds:
        for tr, va in KFold(config.N_SPLITS, shuffle=True, random_state=seed).split(X):
            A, B = _impute(X[np.ix_(tr, cols)], X[np.ix_(va, cols)])
            if model == "gam_splines":
                pred, width = _fit_gam(A, B, y[tr], knots)
            elif model == "stumps":
                pred, width = _fit_lgb(A, B, y[tr], seed, 1, config.N_ESTIMATORS)
            elif model == "stumps_long":
                pred, width = _fit_lgb(A, B, y[tr], seed, 1, 10 * config.N_ESTIMATORS)
            else:
                pred, width = _fit_lgb(A, B, y[tr], seed, 4, config.N_ESTIMATORS)
            rhos.append(float(spearmanr(y[va], pred).statistic))
    return dict(spearman=float(np.mean(rhos)), fold_sd=float(np.std(rhos, ddof=1)),
                seconds=round(time.time() - t0, 1),
                note=f"{width} columns fitted" if model == "gam_splines" else "")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0][:200])
    ap.add_argument("--arms", default="reduced", help="reduced (default), full, all, or comma-separated keys of ARMS")
    ap.add_argument("--models", default="all", help="all (default) or comma-separated keys of MODELS")
    ap.add_argument("--knots", type=int, default=6, help="interior knots of the per-column spline basis (default 6)")
    ap.add_argument("--seeds", default="41", help="comma-separated fold seeds (default 41)")
    ap.add_argument("--max-expanded", type=int, default=12000, help="skip gam_splines above this expanded width (default 12,000)")
    a = ap.parse_args(argv)
    arms = {"reduced": list(REDUCED), "full": list(FULL), "all": list(ARMS)}.get(a.arms)
    if arms is None:
        arms = [k.strip() for k in a.arms.split(",") if k.strip()]
    models = list(MODELS) if a.models == "all" else [m.strip() for m in a.models.split(",") if m.strip()]
    bad = [k for k in arms if k not in ARMS] + [m for m in models if m not in MODELS]
    if bad:
        raise SystemExit(f"unknown arm or model {bad}; arms are {', '.join(ARMS)} and models {', '.join(MODELS)}")
    seeds = tuple(int(s) for s in a.seeds.split(","))

    from ..build.build_matrix import load_dataset

    X, y, names, ids, fam = load_dataset(["a_flank"], verbose=False)
    sets = _columns(names, fam)
    # Two reference columns, because the stored file and its re-derivation disagree: `results/rederived/additivity_reduced.csv`
    # was produced by the protocol this module copies (`controls/rederive.py::_cv_rho`) and is the apples-to-apples comparison;
    # the stored original, whose producing code was lost, is what `PROGRESS_REPORT.md` quotes. `rederivation_check.csv` already
    # records the pair as DIFFERS, by 0.63 of the largest value of `boosting_minus_ridge`.
    stored = pd.read_csv(OUT / "additivity_reduced.csv").set_index("arm")
    rederived = pd.read_csv(OUT / "rederived" / "additivity_reduced.csv").set_index("arm")
    rows = []
    for arm in arms:
        cols = sets[arm]
        lgb_stored = float(stored.loc[ARMS[arm], "lightgbm"])
        lgb_red = float(rederived.loc[ARMS[arm], "lightgbm"])
        for model in models:
            r = fit_arm(X, y, cols, model, seeds, a.knots, a.max_expanded)
            ok = r["spearman"] == r["spearman"]
            r.update(arm=ARMS[arm], n_columns=len(cols), model=model,
                     share_of_boosting=round(r["spearman"] / lgb_red, 6) if ok else np.nan,
                     share_of_stored_boosting=round(r["spearman"] / lgb_stored, 6) if ok else np.nan)
            rows.append(r)
            print(f"  {ARMS[arm]:28s} {model:12s} rho {r['spearman']:.4f}  "
                  f"({r['share_of_boosting']:.1%} of the re-derived depth-4 {lgb_red:.4f}, "
                  f"{r['share_of_stored_boosting']:.1%} of the stored {lgb_stored:.4f})  {r['seconds']:.0f} s  {r['note']}", flush=True)
    df = pd.DataFrame(rows)[["arm", "n_columns", "model", "spearman", "fold_sd", "share_of_boosting",
                             "share_of_stored_boosting", "seconds", "note"]]
    f = OUT / "additivity_gam.csv"
    if f.exists():
        old = pd.read_csv(f)
        df = pd.concat([old.merge(df[["arm", "model"]], how="left", indicator=True)
                        .query("_merge == 'left_only'").drop(columns="_merge"), df])
    df.sort_values(["arm", "model"]).to_csv(f, index=False)
    print(f"  wrote {f}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
