"""What the column selector is worth to the tuned model, and what it costs: two grids on the development genes, with a rule for accuracy and a rule for speed.

The pipeline ranks the 6,517 columns with a throwaway XGBoost (gain), fitted inside each training fold, and the model is fitted on its top columns. That
selector's settings (depth 4, 300 trees, learning rate 0.05, subsample and colsample 0.8) come from the baseline script and were never searched. What was
audited elsewhere is everything around them: the budget (300 columns against every column; 150 to 900 in the tuning search, up to 2,500 in its budget check), the library (LightGBM), the ranking rule
(gain against SHAP, a redundancy penalty, a correlation filter, a variance filter) and 100 trees against 300 (`controls/selector_audit.py`; `selector_audit.csv`,
`selector_comparison.csv`) -- but all of that was measured with the *champion* on random-row folds, where the selector is nine tenths of the cost of a fold and
the model takes only its top 300 columns. This module asks the same questions of the model that is shipped: the tuned winner d099x, which takes 450 columns and
4,000 trees, on gene-grouped folds of the development genes. It is scored at its stored tree count, not at a best tree count per cell, so no cell gains from
choosing among counts; its own settings were chosen with the baseline selector, which slightly favours the baseline.

Two grids, `--grid`:
  depth    the selector's depth and tree count (`DEPTHS` x `TREES`: 36 cells), plus the baseline refitted with three other random seeds, which is the noise floor
           of the selector itself. Results in `selector_grid.csv`.
  model    the selector's learning rate and row subsample (`LRS` x `SUBS`: 16 cells, one of them the baseline), then nine other ways to rank a column:
           LightGBM at 300 and at 100 trees, extremely randomised trees, a single decision tree, the absolute Spearman correlation of each column with the label,
           the column variance (label-free), a **random** ranking (the control that says what ranking is worth at all), and two hybrids that keep the
           `PREFILTER` columns of largest variance and rank those with XGBoost or with LightGBM. Results in `selector_model.csv`.

Design (the same three steps for both grids, all on the DEV genes; the CONFIRM genes are not read until step 3):
  stage 1   every cell on five gene-grouped DEV folds of seed 41, paired with the baseline cell on the same folds
  stage 2   the `--top` cells with the largest stage-1 gain, the `--fast` cheapest cells inside the equivalence band, and the baseline, on three further fold
            partitions (seeds 42 43 44): 15 paired folds
  step 3    `--confirm`: a cell that passes either rule below is trained on all DEV genes and scored on the CONFIRM genes (seeds 41 42 43), gene bootstrap of the
            difference from the baseline selector

Two rules, both written before the first fit of the grid they judge:
  accuracy   a cell is a **candidate** if its stage-2 mean gain is at least `MARGIN` = +0.002 rho and it is ahead of the baseline in at least `MIN_UP` = 12 of the
             15 folds. +0.002 is 15% of the whole span of tuning (+0.0131) and as large as the column budget's effect in the search (+0.002 per standard deviation
             of the budget); the selector reseeds set the noise floor, and the rule is not read below it.
  speed      a cell is a **speed candidate** if ranking with it costs at most 1/`SPEEDUP` = half the baseline's seconds, its stage-2 mean gain is at least
             `EQUIV` = -0.001, and the lower end of that gain's 95% interval is above `EQUIV_LO` = -0.003. This is a non-inferiority test, and -0.003 is about
             twice the selector's own seed noise (0.0015) and a quarter of the whole tuning gain. A cell that is faster but loses more than that is not a
             candidate however fast it is.
With no candidate under either rule, `--confirm` says so and scores nothing.

Run:
    ./run_ext.sh sgrna.tuning.selector_grid --stage 1                           # the depth grid on seed 41; resumes
    ./run_ext.sh sgrna.tuning.selector_grid --stage 2                           # its best cells and the baseline on seeds 42 43 44
    ./run_ext.sh sgrna.tuning.selector_grid --confirm                           # candidates (if any) on the CONFIRM genes
    ./run_ext.sh sgrna.tuning.selector_grid --grid model --stage 1              # the learning-rate, subsample and model-class grid; likewise --stage 2, --confirm
    ./run_ext.sh sgrna.tuning.selector_grid --summary                           # print the stored tables of one grid; loads no cohort

Flags:
    --grid {depth,model}   which grid to run (default depth): `depth` is the selector's depth and tree count, `model` its learning rate, row subsample and model
                    class. Each has its own result file, its own baseline cell and its own confirm file; `--summary` prints the one named.
    --stage N       1 or 2 (no default; any other value does nothing). 1 scores every cell of the grid (and, on the depth grid, the reseeded baselines) on the five
                    DEV folds of seed 41 and writes their per-fold rho to the grid's result file (stage, cell, the grid's own setting columns, seed, fold, rho,
                    n_nonzero, select_s, fit_s; n_nonzero is the number of columns the selector gives any importance). 2 re-scores the baseline and the cells
                    stage 2 picks on the folds of `--seeds` and appends to the same file. Both resume: a cell already in the file is not scored again.
    --confirm       train the baseline selector and each candidate on all DEV genes, fit the tuned model on the top columns and score the CONFIRM genes, for seeds
                    41 42 43, with a gene bootstrap (1,000 resamples) of rho and of the paired difference from the baseline; prints the table and writes the grid's
                    confirm file (arm, rho, rho_lo, rho_hi, d_vs_baseline, d_lo, d_hi, per_seed). Needs stage 2.
    --summary       print the stored stage-1, stage-2 and confirm tables of `--grid` and the verdict of both rules; given alone it loads no cohort, given with a
                    stage or --confirm it prints after them. Default: printed after any stage or --confirm.
    --depths N [N ...]   depth grid, stage 1: selector depths of the grid (default 2 3 4 5 6 8); ignored by the model grid, whose cells are in the code
    --trees N [N ...]    depth grid, stage 1: selector tree counts of the grid (default 100 200 300 500 1000 2000); ignored by the model grid
    --reseeds N     depth grid, stage 1: how many other random seeds of the baseline selector to score, 0 to 3 (default 3); ignored by the model grid
    --top N         stage 2: how many of the best stage-1 cells to re-score (default 3)
    --fast N        stage 2: how many of the *cheapest* stage-1 cells inside the equivalence band to re-score as well, on top of `--top` (default 2; 0 for none).
                    They are the cells that can pass the speed rule, which the accuracy ranking would not reach.
    --seeds N [N ...]    stage 2: fold-partition seeds, which are also the selector's and the model's seeds (default 42 43 44)
    --cfg NAME      the tuned configuration scored (a row of results/tune_configs.json and tune_stage2.csv; default d099x)
    --cells NAME [NAME ...]   --confirm: score these cells (names as in the grid's file, e.g. d3t500 or lightgbm-t100) instead of the candidates

Reads:   results/tune_configs.json and tune_stage2.csv (the configuration and its tree count), the cohort and the DEV / CONFIRM split of `tune_ecoli`
         (data/interim/expanded_X.npy, a_flank_curated.csv, curated_guide_index.csv), the fold rankings cached by `tune_ecoli` (only for the rows of each fold)
Writes:  results/selector_grid.csv (depth grid) and results/selector_model.csv (model grid); results/selector_grid_confirm.csv or results/selector_model_confirm.csv
         only when a cell of that grid passes a rule

Result of the depth grid (run once, 1 December 2026): no setting of the selector's depth or tree count beats the baseline's depth 4 with 300 trees. Stage 1 (36 cells, seed 41): paired
gains from -0.0359 (depth 2, 100 trees: 75 columns with any gain for the 450 requested) to +0.0021 (depth 3, 1,000 trees, ahead in 5 of 5 folds), against a noise floor of
+-0.0004 (the baseline selector refitted with three other random seeds); the deepest and longest selector, depth 8 with 2,000 trees, costs 0.0140. Stage 2: the best cell
falls to -0.0002 [-0.0014, +0.0009] over 15 folds of seeds 42 to 44, and the next two to -0.0003 and -0.0005; no cell reached the +0.002 of the rule, so the CONFIRM genes
were not scored.

Result of the model grid (run once, 6 December 2026): the selector's learning rate and row subsample are a plateau like its depth and tree count -- the 16 cells
span 0.0028 on seed 41 (+0.0011 for lr 0.05 with no row subsampling, -0.0017 for lr 0.02 with none), and the best of them falls to -0.0007 [-0.0015, +0.0000] on
15 fresh folds -- and of nine other ways to rank a column none passes the accuracy rule. A random 450 of the 6,517 columns costs -0.0917, which is what ranking
is worth at all; the two rules that need no model cost far more than any model does (column variance -0.0049, absolute Spearman with the label -0.0229, the
latter because the most individually correlated columns are also the most redundant); a single decision tree -0.0078; extremely randomised trees -0.0015, and
slower (14.4 s against 6.8 s). LightGBM, which ties the champion on random-row folds, costs this model -0.0023 [-0.0032, -0.0014] at 300 trees (ahead in 2 of
15 folds) and -0.0040 [-0.0049, -0.0030] at 100 trees (0 of 15). One cell passes the speed rule: the variance pre-filter to 2,000 columns followed by the same
XGBoost, +0.0003 [-0.0006, +0.0013] over 15 folds (ahead in 9 of 15) and -0.0001 [-0.0019, +0.0018] on the CONFIRM genes, at 2.8x the ranking speed -- which
follows from the baseline selector giving any gain to only 887 of the 6,517 columns. Positive controls: the model grid's baseline cell equals the depth grid's
stored d4t300 at seed 41 (rho 0.7233) and its CONFIRM arm equals the stored d099x headline to every digit (0.721523346273116). `config.SELECTOR` is unchanged.
"""
from __future__ import annotations

import argparse
import json
import time

import numpy as np
import pandas as pd
import xgboost as xgb
from scipy.stats import rankdata, spearmanr

from sgrna.harness.run_ablation import _impute, selector_params

from ..common import OUT
from . import tune_ecoli as T

RESULT = "selector_grid.csv"
CONFIRM_FILE = "selector_grid_confirm.csv"
MODEL_RESULT = "selector_model.csv"
MODEL_CONFIRM = "selector_model_confirm.csv"
SEED1 = 41
BASE = (4, 300)                                  # the baseline selector: depth 4, 300 trees ...
BASE_LR, BASE_SUB = 0.05, 0.8                    # ... at the learning rate and row subsample of the frozen baseline script
DEPTHS = (2, 3, 4, 5, 6, 8)
TREES = (100, 200, 300, 500, 1000, 2000)
LRS = (0.02, 0.05, 0.1, 0.2)
SUBS = (0.3, 0.5, 0.8, 1.0)
PREFILTER = 2000                                 # columns the label-free variance pre-filter keeps before a model ranks them
RESEED_OFFSETS = (100, 200, 300)
MARGIN, MIN_UP = 0.002, 12                       # the accuracy rule
EQUIV, EQUIV_LO, SPEEDUP = -0.001, -0.003, 2.0   # the speed rule


def cell_name(depth: int, trees: int, reseed: int = 0) -> str:
    return f"d{depth}t{trees}" + (f"r{reseed}" if reseed else "")


def xgb_name(lr: float, sub: float) -> str:
    return f"xgb-lr{lr:g}-sub{sub:g}"


def spec(**kw) -> dict:
    """One selector specification: the baseline's, with whatever is given overridden."""
    return dict(dict(kind="xgboost", depth=BASE[0], trees=BASE[1], lr=BASE_LR, sub=BASE_SUB, reseed=0), **kw)


def model_cells() -> list:
    """(name, specification) of the second grid: the selector's learning rate and row subsample, then other ranking models."""
    cells = [(xgb_name(lr, s), spec(lr=lr, sub=s)) for lr in LRS for s in SUBS]
    cells += [("lightgbm-t300", spec(kind="lightgbm")),
              ("lightgbm-t100", spec(kind="lightgbm", trees=100)),
              ("extratrees-t100", spec(kind="extratrees", trees=100)),
              ("tree", spec(kind="tree")),
              ("spearman", spec(kind="spearman")),
              ("variance", spec(kind="variance")),
              ("random", spec(kind="random")),
              (f"var{PREFILTER}-xgb", spec(kind="prefilter-xgboost")),
              (f"var{PREFILTER}-lgb", spec(kind="prefilter-lightgbm", trees=100))]
    return sorted(cells, key=lambda c: c[0] != xgb_name(BASE_LR, BASE_SUB))      # the baseline first, so a resumed run always holds it


MODEL_SPECS = dict(model_cells())
GRIDS = {
    "depth": dict(result=RESULT, confirm=CONFIRM_FILE, base=cell_name(*BASE), cols=("depth", "trees", "reseed"),
                  spec_of=lambda r: spec(depth=int(r["depth"]), trees=int(r["trees"]), reseed=int(r["reseed"]))),
    "model": dict(result=MODEL_RESULT, confirm=MODEL_CONFIRM, base=xgb_name(BASE_LR, BASE_SUB), cols=("kind", "trees", "lr", "sub"),
                  spec_of=lambda r: MODEL_SPECS[r["cell"]]),
}


def _library(lib: str, sp: dict, sd: int, A: np.ndarray, y: np.ndarray) -> np.ndarray:
    if lib == "xgboost":
        p = dict(selector_params(sd), max_depth=int(sp["depth"]), n_estimators=int(sp["trees"]),
                 learning_rate=float(sp["lr"]), subsample=float(sp["sub"]))
        return xgb.XGBRegressor(**p).fit(A, y).feature_importances_
    if lib == "lightgbm":
        import lightgbm as lgb       # the settings of `run_ablation.make_selector(seed, "lightgbm")`, with the tree count left free
        return lgb.LGBMRegressor(n_estimators=int(sp["trees"]), learning_rate=float(sp["lr"]), max_depth=int(sp["depth"]),
                                 subsample=float(sp["sub"]), colsample_bytree=0.8, random_state=sd, n_jobs=-1,
                                 verbose=-1, importance_type="gain").fit(A, y).feature_importances_
    raise ValueError(f"unknown library {lib!r}")


def _rank(sp: dict, seed: int, A: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Column importances from one selector specification, fitted on the training rows of one fold.

    Every kind returns one value per column of `A`, so the caller takes its top `nf` the same way for all of them. The
    two `prefilter-` kinds keep the `PREFILTER` columns of largest variance -- computed on the training rows, without the
    label -- rank those with the named library and leave the rest at zero plus nothing, which keeps a column that was
    offered and earned no gain above a column that was never offered. `random` is the control that says what the ranking
    is worth at all; `variance` and `spearman` are the two rules that need no model.
    """
    kind = sp["kind"]
    sd = int(seed) + int(sp.get("reseed", 0))
    if kind.startswith("prefilter-"):
        keep = np.argsort(A.var(axis=0))[::-1][:PREFILTER]
        out = np.zeros(A.shape[1])
        out[keep] = np.asarray(_library(kind.split("-", 1)[1], sp, sd, A[:, keep], y), dtype=float) + float(np.finfo(np.float32).tiny)
        return out
    if kind in ("xgboost", "lightgbm"):
        return _library(kind, sp, sd, A, y)
    if kind == "extratrees":
        from sklearn.ensemble import ExtraTreesRegressor
        return ExtraTreesRegressor(n_estimators=int(sp["trees"]), max_depth=12, max_features=0.1,
                                   random_state=sd, n_jobs=-1).fit(A, y).feature_importances_
    if kind == "tree":
        from sklearn.tree import DecisionTreeRegressor
        return DecisionTreeRegressor(max_depth=12, max_features=0.3, random_state=sd).fit(A, y).feature_importances_
    if kind == "spearman":
        r = rankdata(A, axis=0).astype(np.float32)
        r -= r.mean(axis=0)
        ry = (rankdata(y) - (len(y) + 1) / 2).astype(np.float32)
        return np.abs((r * ry[:, None]).sum(axis=0) / (np.sqrt((r ** 2).sum(axis=0) * (ry ** 2).sum()) + 1e-12))
    if kind == "variance":
        return A.var(axis=0)
    if kind == "random":
        return np.random.default_rng(sd).random(A.shape[1])
    raise ValueError(f"unknown selector kind {kind!r}")


def _model(name: str):
    """The tuned configuration with its stored tree count (the count chosen with the baseline selector, kept fixed for every cell)."""
    cfg = json.loads((OUT / "tune_configs.json").read_text())[name]
    k = int(T.selected().loc[name, "k"])
    return dict(cfg, n_estimators=k), k


def _read(grid: str = "depth") -> pd.DataFrame:
    f = OUT / GRIDS[grid]["result"]
    return pd.read_csv(f) if f.exists() else pd.DataFrame()


def _specs(grid: str) -> dict:
    """name -> specification, for every cell the grid can score (the model grid from the code, the depth grid from its stored rows)."""
    g = GRIDS[grid]
    if grid == "model":
        return dict(MODEL_SPECS)
    res = _read(grid)
    return {r["cell"]: g["spec_of"](r) for _, r in res.drop_duplicates("cell").iterrows()}


# ------------------------------------------------------------------ scoring
def score_cell(co, cfg, k, seed, name, sp, stage, cols):
    rows = []
    for fold, (tr, va, _) in enumerate(T.rankings(co, seed)):
        A, B = _impute(co.X[tr], co.X[va])
        t0 = time.time()
        imp = np.asarray(_rank(sp, seed, A, co.y[tr]), dtype=float)
        sel_s = time.time() - t0
        cols_i = np.argsort(imp)[::-1][:int(cfg["nf"])]
        t0 = time.time()
        p = T.fit_predict(cfg, A[:, cols_i], co.y[tr], B[:, cols_i], seed, (k,))[k]
        rows.append(dict(stage=stage, cell=name, **{c: sp.get(c) for c in cols}, seed=seed, fold=fold,
                         rho=float(spearmanr(co.y[va], p).statistic), n_nonzero=int((imp > 0).sum()),
                         select_s=round(sel_s, 1), fit_s=round(time.time() - t0, 1)))
    return rows


def run_cells(co, cfg_name, cells, seeds, stage, grid="depth"):
    cfg, k = _model(cfg_name)
    g = GRIDS[grid]
    res = _read(grid)
    t0 = time.time()
    for seed in seeds:
        for name, sp in cells:
            if len(res) and ((res.stage == stage) & (res.cell == name) & (res.seed == seed)).any():
                continue
            rows = score_cell(co, cfg, k, seed, name, sp, stage, g["cols"])
            res = pd.concat([res, pd.DataFrame(rows)], ignore_index=True)
            res.to_csv(OUT / g["result"], index=False)
            print(f"  stage {stage} seed {seed} {name:16s} rho {np.mean([r['rho'] for r in rows]):.4f}  nonzero {np.mean([r['n_nonzero'] for r in rows]):6.0f}  "
                  f"selector {np.mean([r['select_s'] for r in rows]):5.1f}s  ({time.time() - t0:.0f}s)", flush=True)


def stage1(co, cfg_name, depths, trees, reseeds, grid="depth"):
    if grid == "model":
        run_cells(co, cfg_name, model_cells(), (SEED1,), 1, grid)
        return
    cells = [(cell_name(*BASE), spec())] \
        + [(cell_name(d, t), spec(depth=d, trees=t)) for d in depths for t in trees if (d, t) != BASE] \
        + [(cell_name(*BASE, o), spec(reseed=o)) for o in RESEED_OFFSETS[:reseeds]]
    run_cells(co, cfg_name, cells, (SEED1,), 1, grid)


def paired(res: pd.DataFrame, stage: int, grid: str = "depth") -> pd.DataFrame:
    """Per cell: mean rho, mean paired difference from the grid's baseline cell on the same folds, its sd, folds ahead, folds, columns with any gain, seconds."""
    g = GRIDS[grid]
    d = res[res.stage == stage]
    w = d.pivot_table(index=["seed", "fold"], columns="cell", values="rho")
    base = w[g["base"]]
    rows = []
    for c in w.columns:
        diff = (w[c] - base).dropna()
        m = d[d.cell == c].iloc[0]
        rows.append(dict(cell=c, **{k: m[k] for k in g["cols"]}, rho=w[c].mean(), gain=diff.mean(),
                         sd=diff.std(ddof=1) if c != g["base"] else 0.0, up=int((diff > 0).sum()), n=len(diff),
                         nonzero=d[d.cell == c].n_nonzero.mean(), select_s=d[d.cell == c].select_s.mean(),
                         fit_s=d[d.cell == c].fit_s.mean(), diffs=diff.to_numpy()))
    return pd.DataFrame(rows).set_index("cell")


def stage2(co, cfg_name, top, seeds, grid="depth", fast=2):
    g = GRIDS[grid]
    p = paired(_read(grid), 1, grid)
    if "reseed" in p.columns:
        p = p[p.reseed == 0]
    p = p[p.index != g["base"]].sort_values("gain", ascending=False)
    pick = list(p.head(top).index)
    print("stage 2 re-scores, best by gain:", ", ".join(f"{c} ({p.loc[c, 'gain']:+.4f})" for c in pick), flush=True)
    if fast:
        base_s = float(paired(_read(grid), 1, grid).loc[g["base"], "select_s"])
        cheap = p[(p.gain >= EQUIV_LO) & (p.select_s <= base_s / SPEEDUP)].sort_values("select_s")
        add = [c for c in cheap.index if c not in pick][:fast]
        if add:
            print("  and the cheapest within the equivalence band:", ", ".join(f"{c} ({p.loc[c, 'select_s']:.1f}s against {base_s:.1f}s)" for c in add), flush=True)
        pick += add
    specs = _specs(grid)
    cells = [(g["base"], specs[g["base"]])] + [(c, specs[c]) for c in pick]
    run_cells(co, cfg_name, cells, tuple(seeds), 2, grid)


def _gain_ci(diffs, B=20000, seed=0):
    rng = np.random.default_rng(seed)
    b = [rng.choice(diffs, diffs.size).mean() for _ in range(B)]
    return float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))


def candidates(res: pd.DataFrame, grid: str = "depth") -> list:
    """Cells that pass the accuracy rule: a stage-2 mean gain of at least MARGIN, ahead in MIN_UP folds or more."""
    g = GRIDS[grid]
    if not len(res) or not (res.stage == 2).any():
        return []
    p = paired(res, 2, grid)
    return [c for c, r in p.iterrows() if c != g["base"] and r.gain >= MARGIN and r.up >= MIN_UP]


def speed_candidates(res: pd.DataFrame, grid: str = "depth") -> list:
    """Cells that pass the speed rule: at least SPEEDUP times cheaper to rank with, mean gain at least EQUIV, and a lower
    bound of the paired difference above EQUIV_LO (that is, not worse by more than twice the selector's own seed noise)."""
    g = GRIDS[grid]
    if not len(res) or not (res.stage == 2).any():
        return []
    p = paired(res, 2, grid)
    base_s = float(p.loc[g["base"], "select_s"])
    return [c for c, r in p.iterrows()
            if c != g["base"] and r.select_s <= base_s / SPEEDUP and r.gain >= EQUIV and _gain_ci(r.diffs)[0] > EQUIV_LO]


def confirm(co, cfg_name, cells=None, seeds=(41, 42, 43), B=1000, grid="depth"):
    g = GRIDS[grid]
    res = _read(grid)
    cells = list(cells) if cells else sorted(set(candidates(res, grid)) | set(speed_candidates(res, grid)))
    if not cells:
        print("no candidate: no stage-2 cell has a mean gain of at least "
              f"{MARGIN:+.3f} in {MIN_UP}+ of its folds, and none is {SPEEDUP:g}x cheaper within the equivalence band, "
              "so the CONFIRM genes are not scored")
        return None
    cfg, k = _model(cfg_name)
    specs = _specs(grid)
    arms = [g["base"]] + [c for c in cells if c != g["base"]]
    preds = {}
    for arm in arms:
        P = []
        for sd in seeds:
            A, Bm = _impute(co.X[co.dev], co.X[co.conf])
            imp = np.asarray(_rank(specs[arm], sd, A, co.y[co.dev]), dtype=float)
            cols = np.argsort(imp)[::-1][:int(cfg["nf"])]
            P.append(T.fit_predict(cfg, A[:, cols], co.y[co.dev], Bm[:, cols], sd, (k,))[k])
        preds[arm] = np.array(P)
        print(f"  confirm {arm}: rho {np.mean([spearmanr(co.y[co.conf], p).statistic for p in P]):.4f}", flush=True)
    y, gg = co.y[co.conf], co.g[co.conf]
    point, bs = T._boot_rho(y, gg, preds, B=B)
    rows = []
    for a in arms:
        d = bs[a] - bs[arms[0]]
        rows.append(dict(arm=a, rho=point[a], rho_lo=np.percentile(bs[a], 2.5), rho_hi=np.percentile(bs[a], 97.5), d_vs_baseline=point[a] - point[arms[0]],
                         d_lo=np.percentile(d, 2.5), d_hi=np.percentile(d, 97.5), per_seed=";".join(f"{spearmanr(y, p).statistic:.4f}" for p in preds[a])))
    out = pd.DataFrame(rows)
    out.to_csv(OUT / g["confirm"], index=False)
    return out


# ------------------------------------------------------------------ report
def summary(grid: str = "depth"):
    g = GRIDS[grid]
    res = _read(grid)
    if not len(res):
        print(f"no results yet for the {grid} grid: run --grid {grid} --stage 1")
        return
    pd.set_option("display.width", 220)
    for stage in (1, 2):
        if not (res.stage == stage).any():
            continue
        p = paired(res, stage, grid)
        p = p.sort_values(["reseed", "depth", "trees"]) if "reseed" in p.columns else p.sort_values("gain", ascending=False)
        n = int(p.n.max())
        print(f"\n{grid} grid, stage {stage}: paired with the baseline selector ({g['base']}) on the same {n} folds")
        t = p.drop(columns="diffs").copy()
        t["gain_ci"] = ""
        if stage == 2:
            for c, r in p.iterrows():
                if c != g["base"]:
                    lo, hi = _gain_ci(r.diffs)
                    t.loc[c, "gain_ci"] = f"[{lo:+.4f}, {hi:+.4f}]"
        print(t[list(g["cols"]) + ["rho", "gain", "sd", "up", "n", "nonzero", "select_s", "fit_s"] + (["gain_ci"] if stage == 2 else [])].round(4).to_string())
        if stage == 1 and "reseed" in p.columns:
            rs = p[p.reseed > 0]
            if len(rs):
                print(f"noise floor (the baseline selector with other random seeds): {', '.join(f'{v:+.4f}' for v in rs.gain)}; "
                      f"per-fold sd of the difference {rs.sd.min():.4f} to {rs.sd.max():.4f}")
    acc, fast = candidates(res, grid), speed_candidates(res, grid)
    print(f"\naccuracy rule: stage-2 mean gain >= {MARGIN:+.3f} and ahead in >= {MIN_UP} folds -> {', '.join(acc) if acc else 'none'}")
    print(f"speed rule: at least {SPEEDUP:g}x cheaper to rank with, mean gain >= {EQUIV:+.3f} and its lower bound > {EQUIV_LO:+.3f} -> {', '.join(fast) if fast else 'none'}")
    f = OUT / g["confirm"]
    if f.exists():
        print("\nCONFIRM genes (trained on all DEV genes, seeds 41 42 43, gene bootstrap):")
        print(pd.read_csv(f).round(4).to_string(index=False))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--grid", choices=tuple(GRIDS), default="depth")
    ap.add_argument("--stage", type=int)
    ap.add_argument("--confirm", action="store_true")
    ap.add_argument("--summary", action="store_true")
    ap.add_argument("--depths", type=int, nargs="+", default=list(DEPTHS))
    ap.add_argument("--trees", type=int, nargs="+", default=list(TREES))
    ap.add_argument("--reseeds", type=int, default=3, choices=range(len(RESEED_OFFSETS) + 1))
    ap.add_argument("--top", type=int, default=3)
    ap.add_argument("--fast", type=int, default=2)
    ap.add_argument("--seeds", type=int, nargs="+", default=[42, 43, 44])
    ap.add_argument("--cfg", default="d099x")
    ap.add_argument("--cells", nargs="+")
    a = ap.parse_args(argv)
    if a.stage is None and not a.confirm and not a.summary:
        ap.error("give --stage 1, --stage 2, --confirm or --summary")
    if a.stage in (1, 2) or a.confirm:
        co = T.Cohort(T.PLANS[1])
        if a.stage == 1:
            stage1(co, a.cfg, a.depths, a.trees, a.reseeds, a.grid)
        if a.stage == 2:
            stage2(co, a.cfg, a.top, a.seeds, a.grid, a.fast)
        if a.confirm:
            out = confirm(co, a.cfg, a.cells, grid=a.grid)
            if out is not None:
                print(out.round(4).to_string(index=False))
    summary(a.grid)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
