"""No depth or tree count of the column selector beats the inherited depth 4 with 300 trees: the best of 36 settings, +0.0021 on its own seed, is -0.0002 on 15 fresh folds.

The pipeline ranks the 6,517 columns with a throwaway XGBoost (gain), fitted inside each training fold, and the model is fitted on its top columns. That
selector's settings (depth 4, 300 trees, learning rate 0.05, subsample and colsample 0.8) come from the baseline script and were never searched. What was
audited is everything around them: the budget (300 columns against every column; 150 to 900 in the tuning search, up to 2,500 in its budget check), the library (LightGBM), the ranking rule
(gain against SHAP, a redundancy penalty, a correlation filter, a variance filter) and 100 trees against 300 (`controls/selector_audit.py`; `selector_audit.csv`,
`selector_comparison.csv`). This module varies depth and trees, the two settings that decide how many columns receive any gain at all and how well they are
ordered. The tuned winner d099x (depth 5, 450 columns, 4,000 trees) is scored at its stored tree count, not at a best tree count per cell, so no cell gains
from choosing among counts; its own settings were chosen with the baseline selector, which slightly favours the baseline.

Design (the same three steps as `tune_ecoli`, all on the DEV genes; the CONFIRM genes are not read until step 3):
  stage 1   depths x tree counts (`DEPTHS`, `TREES`: 36 cells, 5 gene-grouped DEV folds of seed 41) plus the baseline selector refitted with three other random
            seeds (the noise floor of the selector itself); every cell is paired with the baseline cell (depth 4, 300 trees) on the same folds
  stage 2   the `--top` cells with the largest stage-1 gain, and the baseline, on three further fold partitions (seeds 42 43 44): 15 paired folds
  step 3    `--confirm`: a cell that passes the rule below is trained on all DEV genes and scored on the CONFIRM genes (seeds 41 42 43), gene bootstrap of the
            difference from the baseline selector

Rule, written before the first fit: a cell is a **candidate** if its stage-2 mean gain is at least `MARGIN` = +0.002 rho and it is ahead of the baseline in at
least `MIN_UP` = 12 of the 15 folds. +0.002 is 15% of the whole span of tuning (+0.0131) and as large as the column budget's effect in the
search (+0.002 per standard deviation of the budget); the selector reseeds set the noise floor, and the rule is not read below it. With no candidate, `--confirm` says so and
scores nothing.

Run:
    ./run_ext.sh sgrna.tuning.selector_grid --stage 1                 # the fine grid on seed 41; resumes
    ./run_ext.sh sgrna.tuning.selector_grid --stage 2                 # the best cells and the baseline on seeds 42 43 44
    ./run_ext.sh sgrna.tuning.selector_grid --confirm                 # candidates (if any) on the CONFIRM genes
    ./run_ext.sh sgrna.tuning.selector_grid --summary                 # print the stored tables; loads no cohort

Flags:
    --stage N       1 or 2 (no default; any other value does nothing). 1 scores every depth x trees cell and the reseeded baselines on the five DEV folds of seed 41
                    and writes their per-fold rho to results/selector_grid.csv (stage, cell, depth, trees, reseed, seed, fold, rho, n_nonzero, select_s, fit_s;
                    n_nonzero is the number of columns the selector gives any gain). 2 re-scores the baseline and the `--top` cells of stage 1 on the folds of `--seeds`
                    and appends to the same file. Both resume: a cell already in the file is not scored again.
    --confirm       train the baseline selector and each candidate on all DEV genes, fit the tuned model on the top columns and score the CONFIRM genes, for seeds
                    41 42 43, with a gene bootstrap (1,000 resamples) of rho and of the paired difference from the baseline; prints the table and writes
                    results/selector_grid_confirm.csv (arm, rho, rho_lo, rho_hi, d_vs_baseline, d_lo, d_hi, per_seed). Needs stage 2.
    --summary       print the stored stage-1, stage-2 and confirm tables and the verdict of the rule; given alone it loads no cohort, given with a stage or
                    --confirm it prints after them. Default: printed after any stage or --confirm.
    --depths N [N ...]   stage 1: selector depths of the grid (default 2 3 4 5 6 8)
    --trees N [N ...]    stage 1: selector tree counts of the grid (default 100 200 300 500 1000 2000)
    --reseeds N     stage 1: how many other random seeds of the baseline selector to score, 0 to 3 (default 3)
    --top N         stage 2: how many of the best stage-1 cells to re-score (default 3)
    --seeds N [N ...]    stage 2: fold-partition seeds, which are also the selector's and the model's seeds (default 42 43 44)
    --cfg NAME      the tuned configuration scored (a row of results/tune_configs.json and tune_stage2.csv; default d099x)
    --cells NAME [NAME ...]   --confirm: score these cells (names as in the file, e.g. d3t500) instead of the candidates

Reads:   results/tune_configs.json and tune_stage2.csv (the configuration and its tree count), the cohort and the DEV / CONFIRM split of `tune_ecoli`
         (data/interim/expanded_X.npy, a_flank_curated.csv, curated_guide_index.csv), the fold rankings cached by `tune_ecoli` (only for the rows of each fold)
Writes:  results/selector_grid.csv; results/selector_grid_confirm.csv only when a cell passes the rule

Result (run once, 1 December 2026): no setting of the selector's depth or tree count beats the baseline's depth 4 with 300 trees. Stage 1 (36 cells, seed 41): paired
gains from -0.0359 (depth 2, 100 trees: 75 columns with any gain for the 450 requested) to +0.0021 (depth 3, 1,000 trees, ahead in 5 of 5 folds), against a noise floor of
+-0.0004 (the baseline selector refitted with three other random seeds); the deepest and longest selector, depth 8 with 2,000 trees, costs 0.0140. Stage 2: the best cell
falls to -0.0002 [-0.0014, +0.0009] over 15 folds of seeds 42 to 44, and the next two to -0.0003 and -0.0005; no cell reached the +0.002 of the rule, so the CONFIRM genes
were not scored.
"""
from __future__ import annotations

import argparse
import json
import time

import numpy as np
import pandas as pd
import xgboost as xgb
from scipy.stats import spearmanr

from sgrna.harness.run_ablation import _impute, selector_params

from ..common import OUT
from . import tune_ecoli as T

RESULT = "selector_grid.csv"
CONFIRM_FILE = "selector_grid_confirm.csv"
SEED1 = 41
BASE = (4, 300)                                  # the baseline selector: depth 4, 300 trees
DEPTHS = (2, 3, 4, 5, 6, 8)
TREES = (100, 200, 300, 500, 1000, 2000)
RESEED_OFFSETS = (100, 200, 300)
MARGIN, MIN_UP = 0.002, 12


def cell_name(depth: int, trees: int, reseed: int = 0) -> str:
    return f"d{depth}t{trees}" + (f"r{reseed}" if reseed else "")


def _selector(seed: int, depth: int, trees: int):
    return xgb.XGBRegressor(**dict(selector_params(seed), max_depth=int(depth), n_estimators=int(trees)))


def _model(name: str):
    """The tuned configuration with its stored tree count (the count chosen with the baseline selector, kept fixed for every cell)."""
    cfg = json.loads((OUT / "tune_configs.json").read_text())[name]
    k = int(T.selected().loc[name, "k"])
    return dict(cfg, n_estimators=k), k


def _read() -> pd.DataFrame:
    f = OUT / RESULT
    return pd.read_csv(f) if f.exists() else pd.DataFrame()


# ------------------------------------------------------------------ scoring
def score_cell(co, cfg, k, seed, depth, trees, reseed, stage):
    rows = []
    for fold, (tr, va, _) in enumerate(T.rankings(co, seed)):
        A, B = _impute(co.X[tr], co.X[va])
        t0 = time.time()
        imp = _selector(seed + reseed, depth, trees).fit(A, co.y[tr]).feature_importances_
        sel_s = time.time() - t0
        cols = np.argsort(imp)[::-1][:int(cfg["nf"])]
        t0 = time.time()
        p = T.fit_predict(cfg, A[:, cols], co.y[tr], B[:, cols], seed, (k,))[k]
        rows.append(dict(stage=stage, cell=cell_name(depth, trees, reseed), depth=depth, trees=trees, reseed=reseed, seed=seed, fold=fold,
                         rho=float(spearmanr(co.y[va], p).statistic), n_nonzero=int((imp > 0).sum()), select_s=round(sel_s, 1),
                         fit_s=round(time.time() - t0, 1)))
    return rows


def run_cells(co, cfg_name, cells, seeds, stage):
    cfg, k = _model(cfg_name)
    res = _read()
    t0 = time.time()
    for seed in seeds:
        for depth, trees, reseed in cells:
            name = cell_name(depth, trees, reseed)
            if len(res) and ((res.stage == stage) & (res.cell == name) & (res.seed == seed)).any():
                continue
            rows = score_cell(co, cfg, k, seed, depth, trees, reseed, stage)
            res = pd.concat([res, pd.DataFrame(rows)], ignore_index=True)
            res.to_csv(OUT / RESULT, index=False)
            print(f"  stage {stage} seed {seed} {name:12s} rho {np.mean([r['rho'] for r in rows]):.4f}  nonzero {np.mean([r['n_nonzero'] for r in rows]):6.0f}  "
                  f"selector {np.mean([r['select_s'] for r in rows]):5.1f}s  ({time.time() - t0:.0f}s)", flush=True)


def stage1(co, cfg_name, depths, trees, reseeds):
    cells = [(BASE[0], BASE[1], 0)] + [(d, t, 0) for d in depths for t in trees if (d, t) != BASE] + [(BASE[0], BASE[1], o) for o in RESEED_OFFSETS[:reseeds]]
    run_cells(co, cfg_name, cells, (SEED1,), 1)


def paired(res: pd.DataFrame, stage: int) -> pd.DataFrame:
    """Per cell: mean rho, mean paired difference from the baseline cell on the same folds, its sd, folds ahead, folds, columns with any gain."""
    d = res[res.stage == stage]
    w = d.pivot_table(index=["seed", "fold"], columns="cell", values="rho")
    base = w[cell_name(*BASE)]
    rows = []
    for c in w.columns:
        diff = (w[c] - base).dropna()
        m = d[d.cell == c].iloc[0]
        rows.append(dict(cell=c, depth=int(m.depth), trees=int(m.trees), reseed=int(m.reseed), rho=w[c].mean(), gain=diff.mean(),
                         sd=diff.std(ddof=1) if c != cell_name(*BASE) else 0.0, up=int((diff > 0).sum()), n=len(diff),
                         nonzero=d[d.cell == c].n_nonzero.mean(), select_s=d[d.cell == c].select_s.mean(), diffs=diff.to_numpy()))
    return pd.DataFrame(rows).set_index("cell")


def stage2(co, cfg_name, top, seeds):
    p = paired(_read(), 1)
    p = p[(p.reseed == 0) & (p.index != cell_name(*BASE))].sort_values("gain", ascending=False)
    pick = p.head(top)
    print("stage 2 re-scores:", ", ".join(f"{c} ({r.gain:+.4f})" for c, r in pick.iterrows()), flush=True)
    cells = [(BASE[0], BASE[1], 0)] + [(int(r.depth), int(r.trees), 0) for _, r in pick.iterrows()]
    run_cells(co, cfg_name, cells, tuple(seeds), 2)


def candidates(res: pd.DataFrame) -> list:
    if not len(res) or not (res.stage == 2).any():
        return []
    p = paired(res, 2)
    return [c for c, r in p.iterrows() if c != cell_name(*BASE) and r.gain >= MARGIN and r.up >= MIN_UP]


def confirm(co, cfg_name, cells=None, seeds=(41, 42, 43), B=1000):
    res = _read()
    cells = list(cells) if cells else candidates(res)
    if not cells:
        print("no candidate: no stage-2 cell has a mean gain of at least "
              f"{MARGIN:+.3f} in {MIN_UP}+ of its folds, so the CONFIRM genes are not scored")
        return None
    cfg, k = _model(cfg_name)
    meta = res.drop_duplicates("cell").set_index("cell")
    arms = [cell_name(*BASE)] + [c for c in cells if c != cell_name(*BASE)]
    preds = {}
    for arm in arms:
        depth, trees = int(meta.loc[arm, "depth"]), int(meta.loc[arm, "trees"])
        P = []
        for sd in seeds:
            A, Bm = _impute(co.X[co.dev], co.X[co.conf])
            imp = _selector(sd, depth, trees).fit(A, co.y[co.dev]).feature_importances_
            cols = np.argsort(imp)[::-1][:int(cfg["nf"])]
            P.append(T.fit_predict(cfg, A[:, cols], co.y[co.dev], Bm[:, cols], sd, (k,))[k])
        preds[arm] = np.array(P)
        print(f"  confirm {arm}: rho {np.mean([spearmanr(co.y[co.conf], p).statistic for p in P]):.4f}", flush=True)
    y, g = co.y[co.conf], co.g[co.conf]
    point, bs = T._boot_rho(y, g, preds, B=B)
    rows = []
    for a in arms:
        d = bs[a] - bs[arms[0]]
        rows.append(dict(arm=a, rho=point[a], rho_lo=np.percentile(bs[a], 2.5), rho_hi=np.percentile(bs[a], 97.5), d_vs_baseline=point[a] - point[arms[0]],
                         d_lo=np.percentile(d, 2.5), d_hi=np.percentile(d, 97.5), per_seed=";".join(f"{spearmanr(y, p).statistic:.4f}" for p in preds[a])))
    out = pd.DataFrame(rows)
    out.to_csv(OUT / CONFIRM_FILE, index=False)
    return out


# ------------------------------------------------------------------ report
def summary():
    res = _read()
    if not len(res):
        print("no results yet: run --stage 1")
        return
    pd.set_option("display.width", 200)
    for stage in (1, 2):
        if not (res.stage == stage).any():
            continue
        p = paired(res, stage).sort_values(["reseed", "depth", "trees"])
        n = int(p.n.max())
        print(f"\nstage {stage}: paired with the baseline selector (depth {BASE[0]}, {BASE[1]} trees) on the same {n} folds")
        t = p.drop(columns="diffs").copy()
        t["gain_ci"] = ""
        if stage == 2:
            rng = np.random.default_rng(0)
            for c, r in p.iterrows():
                if c != cell_name(*BASE):
                    b = [rng.choice(r.diffs, r.diffs.size).mean() for _ in range(20000)]
                    t.loc[c, "gain_ci"] = f"[{np.percentile(b, 2.5):+.4f}, {np.percentile(b, 97.5):+.4f}]"
        print(t[["depth", "trees", "reseed", "rho", "gain", "sd", "up", "n", "nonzero", "select_s"] + (["gain_ci"] if stage == 2 else [])].round(4).to_string())
        if stage == 1:
            rs = p[p.reseed > 0]
            if len(rs):
                print(f"noise floor (the baseline selector with other random seeds): {', '.join(f'{v:+.4f}' for v in rs.gain)}; "
                      f"per-fold sd of the difference {rs.sd.min():.4f} to {rs.sd.max():.4f}")
    cands = candidates(res)
    print(f"\nrule: stage-2 mean gain >= {MARGIN:+.3f} and ahead in >= {MIN_UP} folds -> candidates: {', '.join(cands) if cands else 'none'}")
    f = OUT / CONFIRM_FILE
    if f.exists():
        print("\nCONFIRM genes (trained on all DEV genes, seeds 41 42 43, gene bootstrap):")
        print(pd.read_csv(f).round(4).to_string(index=False))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--stage", type=int)
    ap.add_argument("--confirm", action="store_true")
    ap.add_argument("--summary", action="store_true")
    ap.add_argument("--depths", type=int, nargs="+", default=list(DEPTHS))
    ap.add_argument("--trees", type=int, nargs="+", default=list(TREES))
    ap.add_argument("--reseeds", type=int, default=3, choices=range(len(RESEED_OFFSETS) + 1))
    ap.add_argument("--top", type=int, default=3)
    ap.add_argument("--seeds", type=int, nargs="+", default=[42, 43, 44])
    ap.add_argument("--cfg", default="d099x")
    ap.add_argument("--cells", nargs="+")
    a = ap.parse_args(argv)
    if a.stage is None and not a.confirm and not a.summary:
        ap.error("give --stage 1, --stage 2, --confirm or --summary")
    if a.stage in (1, 2) or a.confirm:
        co = T.Cohort(T.PLANS[1])
        if a.stage == 1:
            stage1(co, a.cfg, a.depths, a.trees, a.reseeds)
        if a.stage == 2:
            stage2(co, a.cfg, a.top, a.seeds)
        if a.confirm:
            out = confirm(co, a.cfg, a.cells)
            if out is not None:
                print(out.round(4).to_string(index=False))
    summary()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
