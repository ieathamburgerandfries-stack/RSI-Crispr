"""Does giving CatBoost the protospacer as native categorical columns, the representation it was designed for, change anything? No -- it costs -0.0128 against plain one-hot of the same columns, 0 of 15 folds, and the whole narrow representation is -0.0282 behind the shipped one. But with the encoding held fixed CatBoost beats XGBoost by +0.0180 on 15 of 15 folds, which is twenty-five times the 0.0007 that separates the three libraries at equal budget, so "the library is not load-bearing" holds for the shipped representation and not in general.

Every CatBoost arm in this project so far was fitted on the one-hot indicator matrix, where ordered target
statistics and automatic feature combinations are inert. This module exercises them, and decomposes what
changes into three parts that are each measured by holding the other two fixed:

  encoding   one-hot indicators against CatBoost's target statistics, library and input fixed (the only
             difference is `one_hot_max_size`, so this isolates the mechanism and nothing else)
  library    CatBoost against XGBoost with the encoding fixed on both sides
  depth      the narrow representation has to *compose* what the published columns precompute, so depth 4
             is not neutral between the arms; `--sweep` shows where each saturates

A fourth arm, XGBoost on the 20 positions coded as integers 0-3, is kept only to show what a naive control
would have claimed: it scores -0.0199 below the same library on one-hot, so a comparison against it credits
the categorical mechanism with an encoding handicap that is not its doing.

The comparison is information-fair, which is checked rather than assumed (`--derivable`): all 218 base
columns the selector keeps are deterministic functions of the 20-mer -- 88 whose names point at a position
are constant within the bases they name, and the remaining 130 are binary indicators a depth-14 tree
reproduces with held-out R^2 = 1.0000 -- and all 348 family-A columns are given to the narrow arms too. So
the narrow representation carries at least the information the 300 selected columns do. What it lacks is
the *precomputation*: the kept columns are overwhelmingly physicochemistry (hydrogen-bond energies, HOMO-LUMO
gaps, electron counts per position), not k-mer indicators, so the deficit measures what the published matrix
saves the model from rediscovering.

    python -m sgrna.cohorts.categorical_encoding --arms
    python -m sgrna.cohorts.categorical_encoding --sweep
    python -m sgrna.cohorts.categorical_encoding --derivable

------------------------------------------------------------------------------------------------------------------------------
    --arms              the eight arms at depth 4 and depth 8 on the project's standard three seeds (41-43), five random-row
                        folds each: the shipped reference (XGBoost on the 300 columns the gain ranker keeps inside each fold),
                        CatBoost on the same 300, and on one narrow representation (the 20 protospacer positions + the 348
                        family-A columns) the four cells of library x encoding, plus the integer-coded control and a
                        sequence-only arm with no flank columns at all
    --sweep             depth 4, 6, 8, 10 and 12 for all four cells of library x encoding, seed 41's five folds. Matched depth is
                        **not** neutral between them -- CatBoost's target statistics plateau at depth 8-10 while XGBoost on one-hot
                        peaks at depth 6 and declines after -- so any comparison at one fixed depth picks a winner, and every claim
                        about the library or the encoding is read at each arm's own best depth as well as at the matched one
    --derivable         the information-fairness check described above; fits nothing, writes the counts
    --seeds [N ...]     --arms only: which seeds (default 41 42 43)
    --depths [N ...]    --arms only: which depths (default 4 8)

Protocol: random-row KFold(5, shuffle, random_state=seed) on the 33,567-guide curated cohort, matched settings throughout
(400 trees, learning rate 0.05, 0.8 row subsampling, 0.8 column subsampling for XGBoost), nothing tuned for any arm -- the
same convention as `curated_ablation --class-protocol`, so the reference reproduces that design's stored `xgboost` row
(0.7081 here against 0.7083 there). Absolute values are random-row and so are inflated against the whole-gene figures; only
the paired differences between arms are read.

Reads:   data/interim/expanded_X.npy and expanded_meta.json, plus the family-A block, all through `cohorts.data_ablation.load`
Writes:  categorical_encoding.csv (seed, fold, depth, arm, n_columns, spearman, seconds), categorical_encoding_sweep.csv
         (fold, depth, arm, spearman) and categorical_encoding_derivable.csv (one row: the counts behind the fairness check),
         all in `EXT_OUT`
"""
from __future__ import annotations

import argparse
import re
import time

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.model_selection import KFold

from ..common import OUT as EXT_OUT
from .data_ablation import load

OUT = EXT_OUT / "categorical_encoding.csv"
SWEEP_OUT = EXT_OUT / "categorical_encoding_sweep.csv"
DERIV_OUT = EXT_OUT / "categorical_encoding_derivable.csv"

NP = 20                      # protospacer positions
N_SELECT = 300               # the shipped selection budget
XGB = dict(n_estimators=400, learning_rate=0.05, subsample=0.8, colsample_bytree=0.8,
           tree_method="hist", n_jobs=-1, random_state=0)
CAT = dict(iterations=400, learning_rate=0.05, subsample=0.8, verbose=0,
           allow_writing_files=False, random_seed=0)
POSITIONAL = re.compile(r"^p(\d+)(monomer|dimer|trimer|tetramer|basepair)")
WIDTH = {"monomer": 1, "basepair": 1, "dimer": 2, "trimer": 3, "tetramer": 4}


def _cohort():
    X, y, names, protos, *_rest, n_base = load(verbose=False)
    seq = np.array([list(p[:NP]) for p in np.asarray(protos)])
    onehot = np.concatenate([(seq == b).astype(np.float32) for b in "ACGT"], axis=1)
    ordinal = np.vectorize({c: i for i, c in enumerate("ACGT")}.get)(seq).astype(np.float32)
    return X, y, list(names), seq, onehot, ordinal, X[:, n_base:], int(n_base)


def _cat_frame(seq, flank, rows):
    """The input both CatBoost arms get: NP string columns then the numeric flank block."""
    f = pd.DataFrame(np.hstack([seq[rows], flank[rows].astype(object)]))
    for c in range(NP, f.shape[1]):
        f[c] = f[c].astype(float)
    return f


def _fit_xgb(Xtr, ytr, Xte, depth):
    from xgboost import XGBRegressor
    m = XGBRegressor(max_depth=depth, **XGB).fit(Xtr, ytr)
    return m.predict(Xte), m


def _fit_cat(tr, ytr, te, depth, cat_idx=None, **kw):
    from catboost import CatBoostRegressor, Pool
    m = CatBoostRegressor(depth=depth, **CAT, **kw)
    if cat_idx is None:
        m.fit(tr, ytr)
        return m.predict(te)
    m.fit(Pool(tr, ytr, cat_features=cat_idx))
    return m.predict(Pool(te, cat_features=cat_idx))


def arms(seeds=(41, 42, 43), depths=(4, 8)) -> pd.DataFrame:
    X, y, names, seq, onehot, ordinal, flank, n_base = _cohort()
    narrow = np.hstack([onehot, flank]).astype(np.float32)
    ordnar = np.hstack([ordinal, flank]).astype(np.float32)
    ci = list(range(NP))
    rows = []
    for seed in seeds:
        for k, (itr, ite) in enumerate(KFold(5, shuffle=True, random_state=seed).split(X)):
            ytr, yte = y[itr], y[ite]
            # the shipped ranker: an XGBoost gain fit inside the training rows only
            _, ranker = _fit_xgb(X[itr], ytr, X[ite], 4)
            top = np.argsort(ranker.feature_importances_)[::-1][:N_SELECT]
            tr_c, te_c = _cat_frame(seq, flank, itr), _cat_frame(seq, flank, ite)
            for depth in depths:
                todo = {
                    "xgb_sel300":     (lambda d=depth: _fit_xgb(X[itr][:, top], ytr, X[ite][:, top], d)[0], N_SELECT),
                    "cat_sel300":     (lambda d=depth: _fit_cat(X[itr][:, top], ytr, X[ite][:, top], d), N_SELECT),
                    "xgb_onehot80":   (lambda d=depth: _fit_xgb(narrow[itr], ytr, narrow[ite], d)[0], narrow.shape[1]),
                    "cat_onehot80":   (lambda d=depth: _fit_cat(tr_c, ytr, te_c, d, ci, one_hot_max_size=10), narrow.shape[1]),
                    "cat_ctr":        (lambda d=depth: _fit_cat(tr_c, ytr, te_c, d, ci), NP + flank.shape[1]),
                    "xgb_ordinal":    (lambda d=depth: _fit_xgb(ordnar[itr], ytr, ordnar[ite], d)[0], ordnar.shape[1]),
                    "cat_ctr_seqonly": (lambda d=depth: _fit_cat(pd.DataFrame(seq[itr]), ytr, pd.DataFrame(seq[ite]), d, ci), NP),
                }
                for arm, (fn, width) in todo.items():
                    t0 = time.time()
                    p = fn()
                    rows.append(dict(seed=seed, fold=k, depth=depth, arm=arm, n_columns=width,
                                     spearman=float(spearmanr(p, yte).statistic), seconds=time.time() - t0))
                print(f"  seed {seed} fold {k} depth {depth}: " + "  ".join(
                    f"{r['arm']}={r['spearman']:.4f}" for r in rows[-len(todo):]), flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(OUT, index=False)
    print(f"\nwritten -> {OUT}")
    _summary(d)
    return d


def _summary(d):
    piv = d.pivot_table(index=["seed", "fold"], columns=["arm", "depth"], values="spearman")
    print("\nmean over folds:")
    for (arm, depth), v in d.groupby(["arm", "depth"]).spearman.mean().items():
        print(f"  {arm:17s} d{depth:<3d} {v:.4f}")
    def pair(a, b, da, db, label):
        if (a, da) not in piv or (b, db) not in piv:
            return
        v = piv[(a, da)] - piv[(b, db)]
        print(f"  {label:60s} {v.mean():+.4f}  {int((v > 0).sum())}/{len(v)} folds")
    print("\nthe decomposition:")
    pair("cat_ctr", "cat_onehot80", 8, 8, "encoding: target statistics vs one-hot, CatBoost, d8")
    pair("cat_onehot80", "xgb_onehot80", 8, 8, "library: CatBoost vs XGBoost, both one-hot, d8")
    pair("xgb_onehot80", "xgb_ordinal", 8, 8, "the naive control's handicap: one-hot vs integers, XGBoost, d8")
    pair("cat_ctr", "xgb_ordinal", 8, 8, "  ... so a comparison against integers would claim")
    pair("cat_ctr", "xgb_sel300", 8, 4, "native categorical (d8) vs the shipped representation (d4)")
    pair("cat_sel300", "xgb_sel300", 4, 4, "CatBoost vs XGBoost on the 300 the gain ranker keeps")


def sweep(depths=(4, 6, 8, 10, 12)) -> pd.DataFrame:
    X, y, names, seq, onehot, ordinal, flank, n_base = _cohort()
    narrow = np.hstack([onehot, flank]).astype(np.float32)
    ordnar = np.hstack([ordinal, flank]).astype(np.float32)
    ci = list(range(NP))
    rows = []
    for k, (itr, ite) in enumerate(KFold(5, shuffle=True, random_state=41).split(X)):
        ytr, yte = y[itr], y[ite]
        tr_c, te_c = _cat_frame(seq, flank, itr), _cat_frame(seq, flank, ite)
        for depth in depths:
            for arm, fn in (("cat_ctr", lambda d=depth: _fit_cat(tr_c, ytr, te_c, d, ci)),
                            ("cat_onehot80", lambda d=depth: _fit_cat(tr_c, ytr, te_c, d, ci, one_hot_max_size=10)),
                            ("xgb_onehot80", lambda d=depth: _fit_xgb(narrow[itr], ytr, narrow[ite], d)[0]),
                            ("xgb_ordinal", lambda d=depth: _fit_xgb(ordnar[itr], ytr, ordnar[ite], d)[0])):
                rows.append(dict(fold=k, depth=depth, arm=arm,
                                 spearman=float(spearmanr(fn(), yte).statistic)))
        print(f"  fold {k} done", flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(SWEEP_OUT, index=False)
    m = d.pivot_table(index="depth", columns="arm", values="spearman")
    print("\ndepth" + "".join(f"{c:>16}" for c in m.columns))
    for dep, r in m.iterrows():
        print(f"  {dep:<3d}" + "".join(f"{r[c]:16.4f}" for c in m.columns))
    print(f"\nwritten -> {SWEEP_OUT}")
    return d


def derivable() -> pd.DataFrame:
    """Is the narrow representation information-fair? Every base column the selector keeps must be a
    function of the 20-mer, or the narrow arms are missing data and the deficit is not about encoding."""
    from sklearn.tree import DecisionTreeRegressor
    from sklearn.metrics import r2_score
    X, y, names, seq, onehot, ordinal, flank, n_base = _cohort()
    itr, ite = next(iter(KFold(5, shuffle=True, random_state=41).split(X)))
    _, ranker = _fit_xgb(X[itr], y[itr], X[ite], 4)
    top = np.argsort(ranker.feature_importances_)[::-1][:N_SELECT]
    base_sel = [i for i in top if i < n_base]
    pos_ok = pos_n = 0
    unnamed = []
    for i in base_sel:
        mt = POSITIONAL.match(names[i])
        if not mt:
            unnamed.append(i)
            continue
        lo = int(mt.group(1)) - 1
        key = np.array(["".join(r) for r in seq[:, lo:min(lo + WIDTH[mt.group(2)], NP)]])
        pos_n += 1
        pos_ok += int(pd.DataFrame({"k": key, "v": X[:, i]}).groupby("k").v.nunique().eq(1).all())
    r2 = []
    for i in unnamed:
        t = DecisionTreeRegressor(max_depth=14, random_state=0).fit(onehot[itr], X[itr, i])
        r2.append(r2_score(X[ite, i], t.predict(onehot[ite])))
    r2 = np.asarray(r2)
    row = dict(n_selected=N_SELECT, n_family_a=N_SELECT - len(base_sel), n_base=len(base_sel),
               n_positional=pos_n, n_positional_determined=pos_ok, n_unnamed=len(unnamed),
               n_unnamed_r2_ge_999=int((r2 >= 0.999).sum()), min_unnamed_r2=float(r2.min()),
               n_flank_given_to_narrow=int(flank.shape[1]))
    d = pd.DataFrame([row])
    d.to_csv(DERIV_OUT, index=False)
    print(f"selected: {row['n_base']} base + {row['n_family_a']} family A")
    print(f"  positional base columns determined by the bases their name points at: "
          f"{pos_ok}/{pos_n}")
    print(f"  remaining base columns with held-out R^2 >= 0.999 from the {NP} positions: "
          f"{row['n_unnamed_r2_ge_999']}/{len(unnamed)} (min {r2.min():.4f})")
    print(f"  family-A columns given to the narrow arms: {flank.shape[1]}")
    print(f"\nwritten -> {DERIV_OUT}")
    return d


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--arms", action="store_true", help="the eight arms at the given depths")
    ap.add_argument("--sweep", action="store_true", help="the depth-saturation curve")
    ap.add_argument("--derivable", action="store_true", help="the information-fairness check")
    ap.add_argument("--seeds", type=int, nargs="*", default=[41, 42, 43], help="--arms only")
    ap.add_argument("--depths", type=int, nargs="*", default=[4, 8], help="--arms only")
    a = ap.parse_args()
    if not (a.arms or a.sweep or a.derivable):
        ap.error("choose --arms, --sweep or --derivable")
    if a.derivable:
        derivable()
    if a.sweep:
        sweep()
    if a.arms:
        arms(seeds=tuple(a.seeds), depths=tuple(a.depths))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
