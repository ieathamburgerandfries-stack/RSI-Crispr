"""Mixing model families barely helps: no blend beats the tuned XGBoost ensemble by more than +0.0019 rho on held-out genes, and adding weaker families at equal weight lowers it.

The tuned XGBoost models of `tune_ecoli.py` are close to one another (depth 4-5, slow learning, many trees), so averaging
five of them adds only +0.003 over the best one. Averaging helps in proportion to how differently the members err, so this
module adds model families with different inductive biases, each given its own modest random search on the same DEV genes and
folds, and is judged on the same held-out CONFIRM genes:

  xgb    the tuned finalists (from `tune_ecoli`)
  lgb    LightGBM (leaf-wise trees), 40 draws
  cat    CatBoost (symmetric, oblivious trees), 30 draws
  et     extra-trees (bagged, unboosted), 3 draws
  mlp    a small neural network on the selected columns, 8 draws
  ridge  linear model on all 6,517 columns (the additive baseline)

Selection of columns is the same fixed selector ranking as before (top `nf` of the cached ranking), except ridge, which sees all
columns. Blending is by equal weights on z-scored predictions and by non-negative least squares fitted on DEV out-of-fold
predictions only; the CONFIRM genes are used once, at the end.

    python -m sgrna.tuning.mix_ecoli --search lgb --draws 40
    python -m sgrna.tuning.mix_ecoli --finalize
    python -m sgrna.tuning.mix_ecoli --blend

Report section: Part 5.

The three steps run in this order (`--search`, then `--finalize`, then `--blend`) when several are given in one command; each needs the one before it to have run
once. Every command first loads the cohort and the DEV / CONFIRM gene split of `tune_ecoli`, and a command with none of the three flags only loads it and exits.
`--finalize` and `--blend` also need `tune_ecoli --stage 1`, `--stage 2` and `--confirm` to have run: the XGBoost finalists, the cached column rankings and the
champion's CONFIRM predictions come from them.

Run:
    ./run_ext.sh sgrna.tuning.mix_ecoli --search lgb --draws 40     # step 1, once per family: lgb, cat, et, mlp, ridge
    ./run_ext.sh sgrna.tuning.mix_ecoli --finalize                  # step 2: out-of-fold predictions on DEV and predictions on CONFIRM for the finalists
    ./run_ext.sh sgrna.tuning.mix_ecoli --blend                     # step 3: blends scored on CONFIRM
    ./run_ext.sh sgrna.tuning.mix_ecoli --stage2 lgb                # step 1b: the top 15 lgb draws on three more DEV partitions
    ./run_ext.sh sgrna.tuning.mix_ecoli --plateau                   # what the next 100 draws of each family would be worth

Flags:
    --search {lgb,cat,et,mlp,ridge}   step 1: random search of one model family. For each draw it samples a configuration (a fixed stream per family) and scores it
                                      on the five DEV gene-grouped folds of seed 41, at several tree counts for lgb (200 to 3,000) and cat (200 to 2,000) and once
                                      for the others; resumable (draws already in the result file are skipped). ridge ignores `--draws` and runs one configuration,
                                      on all columns. Writes results/mix_configs_{kind}.json (the configurations) and results/mix_{kind}_stage1.csv (draw, seed,
                                      fold, k, rho per row).
    --draws N       number of configurations `--search` draws (default 20); has no other effect
    --stage2 {lgb,cat}  step 1b: `tune_ecoli`'s stage 2 for that family -- the best `--top` stage-1 draws re-scored on the
                    DEV folds of seeds 42, 43 and 44, a draw whose best tree count sat at its cap re-run under `name + "x"`
                    with twice the cap. Matched to the XGBoost search so that an unequal budget cannot explain a library
                    gap. Resumable per draw; writes results/mix_{kind}_stage2.csv
    --top N         finalists `--stage2` re-scores (default 15, the number `tune_ecoli` stage 2 keeps)
    --finalize      step 2: takes the finalists (the 2 best lgb draws, 2 best cat, 1 each of et, mlp and ridge by mean stage-1 rho, plus the 5 best XGBoost finalists
                    of `tune_ecoli` stage 2; a family with no stage-1 file is skipped), saves their out-of-fold predictions on the DEV genes (the seed-42 folds, for
                    the blend weights) and their predictions on the CONFIRM genes after training on all of DEV (seeds 41, 42, 43; ridge seed 41 only). Existing
                    prediction files are reused. Writes results/mix_finalists.csv (kind, name, k, stage1_rho) and the prediction files named under Writes.
    --plateau       prints the expected best of n draws for xgb (from `tune_ecoli`'s stage 1), lgb and cat, and writes
                    results/search_plateau.csv. Needs no cohort and no fitting: it reads the stage-1 scores already stored,
                    so it answers "is this family searched to a plateau?" without spending a draw. Runs before the three
                    steps when given with them, and on its own exits without loading the cohort.
    --blend         step 3: scores on the CONFIRM genes the champion, the XGBoost average of five, each family alone (its best draw, and the average of its
                    finalists), the equal-weight blends xgb+lgb, xgb+cat, xgb+lgb+cat, xgb+lgb+cat+et, xgb+lgb+cat+et+mlp and all families, and a blend whose family
                    weights come from non-negative least squares on the DEV out-of-fold predictions. Intervals and differences from the champion and from the XGBoost
                    average are bootstrapped over genes (1,000 resamples). Prints the table and writes results/mix_confirm.csv, results/mix_nnls_weights.csv,
                    results/mix_residual_corr.csv (correlation of the families' out-of-fold residuals) and results/mix_pred_corr.csv (Spearman correlation of their
                    predictions).

Reads:   data/interim/expanded_X.npy and expanded_meta.json (the base columns), data/interim/features/a_flank_curated.csv, results/tune_configs.json and
         results/tune_stage2.csv (the XGBoost finalists), results/mix_configs_{kind}.json and results/mix_{kind}_stage1.csv (steps 2 and 3),
         results/mix_finalists.csv (step 3), data/interim/post_freeze/tune/rank_dev_s{seed}.npz and rank_devall_s{seed}.npy (column rankings from `tune_ecoli`),
         conf_champion_k400_s{seed}.npy (the champion's CONFIRM predictions)
Writes:  results/mix_{kind}_stage2.csv (`--stage2`: draw, seed, fold, k, rho), results/search_plateau.csv (`--plateau`: family, n_draws_scored, n, expected_best, gain_from_half, observed_best,
         n_within_0p001), results/mix_configs_{kind}.json, results/mix_{kind}_stage1.csv, results/mix_finalists.csv, results/mix_confirm.csv, results/mix_nnls_weights.csv,
         results/mix_residual_corr.csv, results/mix_pred_corr.csv, data/interim/post_freeze/tune/mixoof_{name}_s42.npy and mixconf_{name}_k{k}_s{seed}.npy (the
         predictions of step 2; `rank_dev_s{seed}.npz` is also written if it does not exist yet)
"""
from __future__ import annotations

import argparse
import json
import time

import numpy as np
import pandas as pd
from scipy.optimize import nnls
from scipy.stats import spearmanr

from sgrna.harness.run_ablation import _impute

from . import tune_ecoli as T
from ..common import OUT
from ..harness.metrics import zscore as _z

THREADS = 6
KG = {"lgb": (200, 400, 800, 1200, 1600, 2000, 3000), "cat": (200, 400, 800, 1200, 1600, 2000)}
KG_EXT = {"lgb": KG["lgb"] + (4000, 6000), "cat": KG["cat"] + (2400, 3000, 4000)}   # for a draw whose best tree count sat at its cap
S2_SEEDS = (42, 43, 44)                                                             # `tune_ecoli`'s stage-2 fold seeds, so the two searches are matched
def CFGF(kind):
    return OUT / f"mix_configs_{kind}.json"


def all_cfgs():
    out = {}
    for f in sorted(OUT.glob("mix_configs_*.json")):
        out.update(json.loads(f.read_text()))
    return out


# ------------------------------------------------------------------ search spaces
def sample(kind: str, i: int) -> dict:
    r = np.random.default_rng({"lgb": 20_000, "cat": 30_000, "et": 40_000, "mlp": 50_000}[kind] + i)
    if kind == "lgb":
        return dict(num_leaves=int(r.choice([7, 15, 31, 63])), learning_rate=float(np.exp(r.uniform(np.log(0.01), np.log(0.1)))),
                    min_child_samples=int(r.choice([5, 10, 20, 40, 80])), feature_fraction=float(r.uniform(0.3, 1.0)),
                    bagging_fraction=float(r.uniform(0.5, 1.0)), lambda_l2=float(np.exp(r.uniform(np.log(0.1), np.log(50)))),
                    lambda_l1=float(r.choice([0, 0.1, 1])), max_depth=int(r.choice([-1, 4, 6])),
                    nf=int(r.choice([300, 450, 600, 900])), n_estimators=3000)
    if kind == "cat":
        return dict(depth=int(r.choice([4, 5, 6, 7, 8])), learning_rate=float(np.exp(r.uniform(np.log(0.03), np.log(0.15)))),
                    l2_leaf_reg=float(np.exp(r.uniform(0, np.log(30)))), rsm=float(r.uniform(0.3, 1.0)),
                    subsample=float(r.uniform(0.5, 1.0)), border_count=int(r.choice([64, 254])),
                    nf=int(r.choice([300, 450, 600, 900])), n_estimators=2000)
    if kind == "et":
        return dict(max_features=float(r.uniform(0.2, 0.6)), min_samples_leaf=int(r.choice([1, 2, 4])),
                    nf=int(r.choice([300, 600, 900])), n_estimators=600)
    if kind == "mlp":
        return dict(hidden=list([(256, 128), (512, 256), (128, 64)][int(r.integers(0, 3))]),
                    dropout=float(r.uniform(0.1, 0.4)), weight_decay=float(np.exp(r.uniform(np.log(1e-5), np.log(1e-2)))),
                    lr=float(np.exp(r.uniform(np.log(3e-4), np.log(3e-3)))), nf=int(r.choice([450, 900])), epochs=60)
    raise ValueError(kind)


# ------------------------------------------------------------------ fitting
def fit_predict(kind, cfg, X_tr, y_tr, X_te, seed, ks=None, return_model=False):
    """Return {k: predictions}; k is a tree count for the boosted models and 0 for the rest.

    `return_model` returns the fitted estimator instead of predictions, for `cost.mint`, which saves these models as
    artefacts: the tuned parameters then have one home, and the object that is timed is the object that is sized.
    """
    if kind == "xgb":
        return T.fit_predict(cfg, X_tr, y_tr, X_te, seed, ks, return_model=return_model)
    if kind == "lgb":
        import lightgbm as lgb
        m = lgb.LGBMRegressor(n_estimators=int(cfg["n_estimators"]), learning_rate=cfg["learning_rate"], num_leaves=int(cfg["num_leaves"]),
                              min_child_samples=int(cfg["min_child_samples"]), colsample_bytree=cfg["feature_fraction"],
                              subsample=cfg["bagging_fraction"], subsample_freq=1, reg_lambda=cfg["lambda_l2"],
                              reg_alpha=cfg["lambda_l1"], max_depth=int(cfg["max_depth"]), random_state=seed, n_jobs=THREADS,
                              verbose=-1).fit(X_tr, y_tr)
        if return_model:
            return m
        return {k: m.predict(X_te, num_iteration=k) for k in (ks or (cfg["n_estimators"],)) if k <= cfg["n_estimators"]}
    if kind == "cat":
        from catboost import CatBoostRegressor
        m = CatBoostRegressor(iterations=int(cfg["n_estimators"]), learning_rate=cfg["learning_rate"], depth=int(cfg["depth"]),
                              l2_leaf_reg=cfg["l2_leaf_reg"], rsm=cfg["rsm"], bootstrap_type="Bernoulli", subsample=cfg["subsample"],
                              border_count=int(cfg["border_count"]), thread_count=THREADS, verbose=0, random_seed=seed).fit(X_tr, y_tr)
        if return_model:
            return m
        return {k: m.predict(X_te, ntree_end=k) for k in (ks or (cfg["n_estimators"],)) if k <= cfg["n_estimators"]}
    if kind == "et":
        from sklearn.ensemble import ExtraTreesRegressor
        m = ExtraTreesRegressor(n_estimators=int(cfg["n_estimators"]), max_features=cfg["max_features"],
                                min_samples_leaf=int(cfg["min_samples_leaf"]), n_jobs=THREADS, random_state=seed).fit(X_tr, y_tr)
        return {0: m.predict(X_te)}
    if kind == "mlp":
        return {0: _mlp(cfg, X_tr, y_tr, X_te, seed)}
    if kind == "ridge":
        from sklearn.linear_model import RidgeCV
        mu, sd = X_tr.mean(0), X_tr.std(0) + 1e-6
        m = RidgeCV(alphas=np.logspace(1, 5, 9)).fit((X_tr - mu) / sd, y_tr)
        return {0: m.predict((X_te - mu) / sd)}
    raise ValueError(kind)


def _mlp(cfg, X_tr, y_tr, X_te, seed):
    """Run in a separate process: torch next to xgboost / lightgbm in one process stalled silently (see mlp_worker.py)."""
    import subprocess
    import sys
    import tempfile
    from pathlib import Path
    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        np.savez(d / "in.npz", X_tr=X_tr, y_tr=y_tr, X_te=X_te)
        (d / "cfg.json").write_text(json.dumps(cfg))
        subprocess.run([sys.executable, "-m", "sgrna.tuning.mlp_worker", str(d / "in.npz"), str(d / "cfg.json"), str(d / "out.npy"),
                        str(seed)], check=True, timeout=1800)
        return np.load(d / "out.npy")


def columns(cfg, top, X_tr_full, X_te_full, kind):
    if kind == "ridge":
        return _impute(X_tr_full, X_te_full)
    cols = top[:int(cfg["nf"])]
    return _impute(X_tr_full[:, cols], X_te_full[:, cols])


# ------------------------------------------------------------------ stage 1 search per family
def search(co, kind, draws, seed=41):
    cfgs = json.loads(CFGF(kind).read_text()) if CFGF(kind).exists() else {}
    resf = OUT / f"mix_{kind}_stage1.csv"
    res = pd.read_csv(resf) if resf.exists() else pd.DataFrame()
    done = set(res.draw.unique()) if len(res) else set()
    ks = KG.get(kind)
    t0 = time.time()
    for i in range(draws if kind != "ridge" else 1):
        name = f"{kind}{i:03d}"
        if name in done:
            continue
        cfg = sample(kind, i) if kind != "ridge" else dict(nf=0)
        cfgs[name] = cfg; CFGF(kind).write_text(json.dumps(cfgs, indent=1))
        rows = []
        for fold, (tr, va, top) in enumerate(T.rankings(co, seed)):
            A, B = columns(cfg, top, co.X[tr], co.X[va], kind)
            for k, p in fit_predict(kind, cfg, A, co.y[tr], B, seed, ks).items():
                rows.append(dict(seed=seed, fold=fold, k=k, rho=float(spearmanr(co.y[va], p).statistic)))
        df = pd.DataFrame(rows); df.insert(0, "draw", name)
        res = pd.concat([res, df], ignore_index=True); res.to_csv(resf, index=False)
        k, r = T.best_k(rows)
        print(f"  {name} {json.dumps({a: (round(b, 3) if isinstance(b, float) else b) for a, b in cfg.items() if a != 'n_estimators'})} "
              f"best k {k} rho {r:.4f} ({time.time() - t0:.0f}s)", flush=True)


def best_of(kind, top=1):
    res = pd.read_csv(OUT / f"mix_{kind}_stage1.csv")
    m = res.groupby(["draw", "k"]).rho.mean().reset_index().sort_values("rho", ascending=False).drop_duplicates("draw")
    return [(r.draw, int(r.k), float(r.rho)) for r in m.head(top).itertuples()]


def draw_k(kind, name):
    """The tree count that scored best for one draw, for a draw that is not a finalist (`compare.vs_crisprhal.member_specs`).

    From stage 2 if the draw was re-scored there, else from stage 1 -- the same precedence `tune_ecoli.selected` gives the
    XGBoost finalists, so a tree count is never chosen on the protocol a model is then scored on.
    """
    for f in (OUT / f"mix_{kind}_stage2.csv", OUT / f"mix_{kind}_stage1.csv"):
        if f.exists():
            m = pd.read_csv(f).query("draw == @name").groupby("k").rho.mean()
            if len(m):
                return int(m.idxmax())
    raise KeyError(f"{name} is in no mix_{kind}_stage*.csv")


def stage2(co, kind, top=15, seeds=S2_SEEDS):
    """`tune_ecoli`'s stage 2, for one of the other families: the top `top` stage-1 draws re-scored on three further DEV partitions.

    Matched to the XGBoost search deliberately, because an unequal budget is the main alternative explanation for the
    library gap: the same number of finalists (15), the same fold seeds (42, 43, 44), and the same escape from the tree cap
    -- a draw whose stage-1 best tree count sat at its cap is re-run under `name + "x"` with twice the cap and the extended
    grid, which is exactly how `d099x` came to exist. Stage 1 chose on seed 41 alone, so this is the step that separates a
    configuration that is good from one that was lucky on five folds.

    Resumes per draw; writes results/mix_{kind}_stage2.csv (draw, seed, fold, k, rho).
    """
    cfgf = CFGF(kind)
    cfgs = json.loads(cfgf.read_text())
    s1 = pd.read_csv(OUT / f"mix_{kind}_stage1.csv")
    best = (s1.groupby(["draw", "k"]).rho.mean().reset_index().sort_values("rho", ascending=False)
              .drop_duplicates("draw").set_index("draw"))
    resf = OUT / f"mix_{kind}_stage2.csv"
    res = pd.read_csv(resf) if resf.exists() else pd.DataFrame()
    done = set(res.draw.unique()) if len(res) else set()
    t0 = time.time()
    for name in list(best.index[:top]):
        cfg, ks, label = cfgs[name], KG[kind], name
        if int(best.loc[name, "k"]) >= int(cfg["n_estimators"]):
            label = name + "x"
            cfg = dict(cfg, n_estimators=max(KG_EXT[kind]))
            cfgs[label] = cfg
            cfgf.write_text(json.dumps(cfgs, indent=1))
            ks = KG_EXT[kind]
        if label in done:
            continue
        rows = []
        for sd in seeds:
            for fold, (tr, va, topc) in enumerate(T.rankings(co, sd)):
                A, B = columns(cfg, topc, co.X[tr], co.X[va], kind)
                for k, pr in fit_predict(kind, cfg, A, co.y[tr], B, sd, ks).items():
                    rows.append(dict(seed=sd, fold=fold, k=k, rho=float(spearmanr(co.y[va], pr).statistic)))
        df = pd.DataFrame(rows); df.insert(0, "draw", label)
        res = pd.concat([res, df], ignore_index=True); res.to_csv(resf, index=False)
        k, r = T.best_k(rows)
        print(f"  {label}  stage-1 rho {best.loc[name, 'rho']:.4f} -> stage-2 best k {k} rho {r:.4f} ({time.time() - t0:.0f}s)", flush=True)


def _draw_scores(family):
    """Per-draw stage-1 score (mean rho over the five DEV folds at the draw's own best tree count), random draws only."""
    f = OUT / ("tune_stage1.csv" if family == "xgb" else f"mix_{family}_stage1.csv")
    res = pd.read_csv(f)
    res = res[~res.draw.isin(("champion", "depth6"))]                   # the two anchors are not random draws
    return res.groupby(["draw", "k"]).rho.mean().groupby("draw").max().sort_values()


def plateau(families=("xgb", "lgb", "cat"), grid=(10, 20, 40, 80, 120, 160, 200)) -> pd.DataFrame:
    """Has the random search stopped paying? The exact expected best of n draws, from the draws already scored.

    For N scored draws with sorted scores v, the best of a random subset of size n has P(max <= v_i) = C(i, n) / C(N, n),
    so E[best of n] = sum_i v_i (C(i, n) - C(i-1, n)) / C(N, n) -- exact, no resampling and no RNG. `gain_from_half` is
    E[best of n] - E[best of n/2]: the value of the doubling that got there, which is what decides whether another
    doubling is worth buying. Compare it with the fold spread of the best draw (printed): a gain an order of magnitude
    under it is a plateau in the only sense a random search can have one.
    """
    from math import comb
    rows = []
    for fam in families:
        try:
            v = _draw_scores(fam).values
        except FileNotFoundError:
            continue
        N = len(v)

        def E(n, v=v, N=N):
            n = min(n, N)
            return float(sum(v[i] * (comb(i + 1, n) - comb(i, n)) for i in range(N)) / comb(N, n))

        ns = [g for g in grid if g <= N]
        if N not in ns:
            ns.append(N)
        for n in ns:
            rows.append(dict(family=fam, n_draws_scored=N, n=n, expected_best=E(n),
                             gain_from_half=E(n) - E(max(1, n // 2)), observed_best=float(v[-1]),
                             n_within_0p001=int((v >= v[-1] - 0.001).sum())))
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "search_plateau.csv", index=False)
    print(out.round(5).to_string(index=False))
    for fam in out.family.unique():
        f = OUT / ("tune_stage1.csv" if fam == "xgb" else f"mix_{fam}_stage1.csv")
        res = pd.read_csv(f)
        res = res[~res.draw.isin(("champion", "depth6"))]
        best = res.groupby(["draw", "k"]).rho.mean().groupby("draw").max().idxmax()
        g = res[res.draw == best].groupby("k")
        print(f"  {fam}: best draw {best}, best k {g.rho.mean().idxmax()}, fold sd {g.rho.std(ddof=1).min():.4f}")
    print(f"\n  wrote {OUT / 'search_plateau.csv'}")
    return out


# ------------------------------------------------------------------ finalize: OOF on DEV, CONFIRM predictions
def finalists(top_per_kind=None):
    top_per_kind = top_per_kind or {"lgb": 2, "cat": 2, "et": 1, "mlp": 1, "ridge": 1}
    out = []
    for kind, n in top_per_kind.items():
        try:
            out += [(kind, *b) for b in best_of(kind, n)]
        except FileNotFoundError:
            pass
    sel = T.selected()
    xg = [n for n in sel.index if n not in ("champion", "depth6")][:5]
    out += [("xgb", n, int(sel.loc[n, "k"]), float(sel.loc[n, "rho"])) for n in xg]
    return out


def finalize(co, oof_seed=42, conf_seeds=(41, 42, 43)):
    cfgs = {**json.loads(T.OUT.joinpath("tune_configs.json").read_text()), **all_cfgs()}
    rows = []
    for kind, name, k, s1 in finalists():
        cfg = dict(cfgs[name]);
        if kind in ("xgb", "lgb", "cat"):
            cfg["n_estimators"] = k
        # DEV out-of-fold predictions on the seed-42 partition
        f = T.DIR / f"mixoof_{name}_s{oof_seed}.npy"
        if not f.exists():
            oof = np.full(len(co.y), np.nan)
            for fold, (tr, va, top) in enumerate(T.rankings(co, oof_seed)):
                A, B = columns(cfg, top, co.X[tr], co.X[va], kind)
                oof[va] = list(fit_predict(kind, cfg, A, co.y[tr], B, oof_seed, (k,) if kind in ("xgb", "lgb", "cat") else None).values())[0]
            np.save(f, oof)
        # CONFIRM predictions (trained on all DEV)
        for sd in conf_seeds if kind != "ridge" else conf_seeds[:1]:
            g = T.DIR / f"mixconf_{name}_k{k}_s{sd}.npy"
            if g.exists():
                continue
            top = np.load(T.DIR / f"rank_devall_s{sd}.npy")
            A, B = columns(cfg, top, co.X[co.dev], co.X[co.conf], kind)
            p = list(fit_predict(kind, cfg, A, co.y[co.dev], B, sd, (k,) if kind in ("xgb", "lgb", "cat") else None).values())[0]
            np.save(g, p)
        print(f"  finalized {kind} {name} k={k}", flush=True)
        rows.append(dict(kind=kind, name=name, k=k, stage1_rho=s1))
    pd.DataFrame(rows).to_csv(OUT / "mix_finalists.csv", index=False)


def blend(co, conf_seeds=(41, 42, 43), oof_seed=42, B=1000):
    fin = pd.read_csv(OUT / "mix_finalists.csv")
    y_dev, y_conf, g_conf = co.y[co.dev], co.y[co.conf], co.g[co.conf]
    P_conf, P_oof = {}, {}
    for r in fin.itertuples():
        seeds = conf_seeds if r.kind != "ridge" else conf_seeds[:1]
        P_conf[r.name] = np.array([np.load(T.DIR / f"mixconf_{r.name}_k{r.k}_s{sd}.npy") for sd in seeds])
        P_oof[r.name] = np.load(T.DIR / f"mixoof_{r.name}_s{oof_seed}.npy")[co.dev]
    names = list(fin.name)
    # champion for reference
    champ = np.array([np.load(T.DIR / f"conf_champion_k400_s{sd}.npy") for sd in conf_seeds])
    kind_of = dict(zip(fin.name, fin.kind))

    def avg(ns, w=None):
        w = np.ones(len(ns)) / len(ns) if w is None else np.asarray(w) / np.sum(w)
        out = []
        for i in range(len(conf_seeds)):
            out.append(sum(wi * _z(P_conf[n][min(i, len(P_conf[n]) - 1)]) for wi, n in zip(w, ns)))
        return np.array(out)

    xg = [n for n in names if kind_of[n] == "xgb"]
    arms = {"champion": champ, "xgb ensemble (5)": avg(xg)}
    for kind in ("lgb", "cat", "et", "mlp", "ridge"):
        ns = [n for n in names if kind_of[n] == kind]
        if ns:
            arms[f"{kind} (best)"] = avg(ns[:1])
            if len(ns) > 1:
                arms[f"{kind} ensemble ({len(ns)})"] = avg(ns)
    fam = {k: [n for n in names if kind_of[n] == k] for k in ("xgb", "lgb", "cat", "et", "mlp", "ridge")}
    fam = {k: v for k, v in fam.items() if v}
    # family-level equal-weight blends
    def fam_pred(k):
        return avg(fam[k])
    for combo in (("xgb", "lgb"), ("xgb", "cat"), ("xgb", "lgb", "cat"), ("xgb", "lgb", "cat", "et"),
                  ("xgb", "lgb", "cat", "et", "mlp"), tuple(fam)):
        if all(c in fam for c in combo):
            arms["equal blend: " + "+".join(combo)] = np.mean([fam_pred(c) for c in combo], axis=0)
    # NNLS weights from DEV out-of-fold predictions (family level)
    Z = np.column_stack([_z(np.mean([_z(P_oof[n]) for n in fam[k]], axis=0)) for k in fam])
    w, _ = nnls(Z, _z(y_dev))
    print("NNLS family weights (DEV out-of-fold):", dict(zip(fam, np.round(w / w.sum(), 3))))
    pd.DataFrame({"family": list(fam), "weight": w / w.sum()}).to_csv(OUT / "mix_nnls_weights.csv", index=False)
    arms["NNLS blend (weights from DEV OOF)"] = np.sum([wi * fam_pred(k) for wi, k in zip(w / w.sum(), fam)], axis=0)
    point, bs = T._boot_rho(y_conf, g_conf, arms, B=B)
    rows = []
    for a in arms:
        d = bs[a] - bs["champion"]; e = bs[a] - bs["xgb ensemble (5)"]
        rows.append(dict(arm=a, rho=point[a], rho_lo=np.percentile(bs[a], 2.5), rho_hi=np.percentile(bs[a], 97.5),
                         d_vs_champion=point[a] - point["champion"], dc_lo=np.percentile(d, 2.5), dc_hi=np.percentile(d, 97.5),
                         d_vs_xgb_ens=point[a] - point["xgb ensemble (5)"], dx_lo=np.percentile(e, 2.5), dx_hi=np.percentile(e, 97.5)))
    out = pd.DataFrame(rows); out.to_csv(OUT / "mix_confirm.csv", index=False)
    # diversity: correlation of DEV out-of-fold residuals between family bests
    res = {k: _z(P_oof[fam[k][0]]) - _z(y_dev) for k in fam}
    pd.DataFrame(res).corr().round(3).to_csv(OUT / "mix_residual_corr.csv")
    pd.DataFrame({k: _z(P_oof[fam[k][0]]) for k in fam}).corr(method="spearman").round(3).to_csv(OUT / "mix_pred_corr.csv")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--search", choices=["lgb", "cat", "et", "mlp", "ridge"])
    ap.add_argument("--draws", type=int, default=20)
    ap.add_argument("--finalize", action="store_true")
    ap.add_argument("--blend", action="store_true")
    ap.add_argument("--plateau", action="store_true")
    ap.add_argument("--stage2", choices=["lgb", "cat"])
    ap.add_argument("--top", type=int, default=15)
    a = ap.parse_args()
    if a.plateau:
        plateau()
        if not (a.search or a.stage2 or a.finalize or a.blend):
            return
    co = T.Cohort()
    if a.search:
        search(co, a.search, a.draws)
    if a.stage2:
        stage2(co, a.stage2, a.top)
    if a.finalize:
        finalize(co)
    if a.blend:
        pd.set_option("display.width", 250)
        print(blend(co).round(4).to_string(index=False))


if __name__ == "__main__":
    main()
