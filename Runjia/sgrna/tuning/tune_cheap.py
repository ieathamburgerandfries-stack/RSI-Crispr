"""Cost-constrained retuning of the two models that ship: the cheapest FACER that still beats crisprHAL 2, and the cheapest learning rate that keeps the tuned model's accuracy.

The published feature matrix means a user never runs a featuriser, so their only cost is the forward pass, and a boosted ensemble's
forward cost is one root-to-leaf walk per tree: `n_estimators x max_depth` comparisons per guide. The frozen baseline spends 400 x 4 = 1,600
of them and leads crisprHAL 2 by +0.01405 rho on the standard protocol (`gene_grouped_vs_crisprhal_3seeds.csv`). That lead is headroom:
this module spends it on cost.

Steps 0 to 3 are the first question, with the frozen baseline as the anchor and crisprHAL 2 as the floor. Step 4 is the second, with the deployed tuned
model as both. Neither search sees the folds its answer is judged on:

  step 0  `--calibrate` time a (trees, depth) grid and fit `ms per guide = k + a x trees + b x trees x depth`. The comparison count
                       `n_estimators x max_depth` is the obvious cost axis and it is the wrong one, because of `k`: the cost a guide carries
                       whatever the model is, a sixth of the champion's here, which caps the speed-up a smaller model can reach. A tree's own
                       cost is about one extra level, so neither trees nor depth is free. Step 1 ranks by the fitted ms per guide; without
                       this file it falls back to the comparison count.

  step 1  `--search`   a grid over trees, depth, learning rate and column count on gene-grouped folds of the DEV genes only (seed 41),
                       then its cost frontier re-scored on seeds 41, 42 and 43. A configuration survives if its DEV rho is at least the
                       champion's DEV rho minus 0.01405 -- the champion's own measured lead over crisprHAL 2, which is how the floor
                       reaches a fold set crisprHAL 2 was never run on. The frontier, not the cheapest corner: at each cost the most
                       accurate survivor, dropping any point a cheaper one already beats, because spending slightly above the minimum
                       buys rho back quickly. `--seeds` runs this re-scoring alone against a grid already on disk.
  step 2  `--confirm`  the frontier on the standard protocol: the same 15 whole-gene folds (5 folds x seeds 41, 42, 43, gene and
                       100 kb block grouping) that `compare.gene_grouped3` scored both models on, selection fitted inside each training
                       fold, paired per fold against the stored crisprHAL 2 scores. A configuration passes if the paired difference's 95%
                       interval stays above zero, that is it is still ahead and not merely not-behind.
  step 2b `--sealed`   the frontier on the 1,204 CONFIRM genes no grid ever saw, trained on all of DEV, paired against the champion scored
                       the same way. Step 2's *levels* carry selection -- a DEV gene is in the held-out part of one standard fold, so part
                       of a standard-protocol score is a score on genes the choice had seen -- and this step has none of it.
  step 3  `--cost`     measured cost of the finalists: ms per guide at a batch of 10,000 on one thread, leaf count, and fit seconds.

  step 4  `--lr-sweep`  the deployed tuned model's learning rate, which steps 0-3 cannot touch on the baseline. A learning rate costs
                       nothing to score, and the tuned configuration's 0.0127 was found with the tree count free to reach its 4,000 cap,
                       so the ensemble is paying for a step size that was never priced. A prefix of a boosted ensemble *is* the model
                       trained with that many trees, so one fit per learning rate gives its whole tree-count curve through
                       `iteration_range`. The anchor's own learning rate is swept on stage 2's seeds as a control: its curve has to come
                       back as the one in `tune_stage2.csv`.
  step 4b `--lr-sealed` the shortlist on the 1,204 sealed CONFIRM genes, by the protocol the headline rho is quoted on, paired against
                       the tuned model and against the frozen baseline. The anchor is scored here too, and has to return its 0.7215.
                       What ships is the cheapest arm whose paired difference from the tuned configuration has an interval containing
                       zero -- the rule the light model was chosen by, declared before the numbers were seen.
  step 4c `--lr-cost`  measured ms per guide of those arms at a batch of 1, 100 and 10,000, with leaves, fit seconds and model bytes.
                       Step 0's cost model is calibrated on the baseline's 300 columns and 256 bins, so the tuned family is timed.
  step 4d `--lr-confirm` the configuration step 4b chose, on the same 15 standard whole-gene folds as step 2, paired per fold against
                       crisprHAL 2 and against the tuned configuration, so what ships carries a standard-protocol lead of its own.

Disclosure: the configuration is chosen on the DEV genes, which are inside the training part of every standard fold, so a *level* from
step 2 is not selection-free and is not quotable as one. The claim is the paired difference against crisprHAL 2 on folds neither model's
settings were chosen on, which is the same footing as the champion's own +0.01405.

Outcome: 300 trees at depth 3 with learning rate 0.12 shipped as `models/facer_light.*` on 6 Dec, in place of the default-settings
model it cannot be told apart from on the sealed genes (`EXTENSION_LOG.md` section 67), and was withdrawn on 7 Dec: the saving is 1.51x
and the point estimate is behind (rho 0.7062 against 0.7073), so the frozen baseline ships again as `models/facer_default.*` and this
configuration is a measurement rather than a file (section 71). `tune_cheap_sealed.csv` and `tune_cheap_cost.csv` are what the cost
section of `PROGRESS_REPORT.md` quotes for it.

    python -m sgrna.tuning.tune_cheap --search --confirm --cost
    python -m sgrna.tuning.tune_cheap --lr-sweep --lr-sealed --lr-cost

Run:
    ./run_ext.sh sgrna.tuning.tune_cheap --calibrate       # step 0: what a tree and a level really cost, before anything is ranked
    ./run_ext.sh sgrna.tuning.tune_cheap --search          # step 1: the grid on DEV folds, then its cost frontier on three seeds
    ./run_ext.sh sgrna.tuning.tune_cheap --seeds           # step 1b alone: the frontier of a saved grid on three seeds
    ./run_ext.sh sgrna.tuning.tune_cheap --confirm         # step 2: the frontier on the 15 standard folds, paired against crisprHAL 2
    ./run_ext.sh sgrna.tuning.tune_cheap --sealed          # step 2b: the frontier on the sealed CONFIRM genes, against the champion
    ./run_ext.sh sgrna.tuning.tune_cheap --cost            # step 3: measured ms per guide and leaf count for the finalists
    ./run_ext.sh sgrna.tuning.tune_cheap --lr-sweep        # step 4: every learning rate's whole tree-count curve for the deployed tuned model
    ./run_ext.sh sgrna.tuning.tune_cheap --lr-sealed       # step 4b: the shortlist on the sealed genes, paired against the tuned model and the baseline
    ./run_ext.sh sgrna.tuning.tune_cheap --lr-cost         # step 4c: measured ms per guide at three batches, leaves and bytes
    ./run_ext.sh sgrna.tuning.tune_cheap --lr-confirm      # step 4d: the chosen configuration on the 15 standard folds
With no flag the command loads the cohort, prints the floor it will use and exits, which is the cheap way to check the setup.

Flags:
    --calibrate     step 0 (writes tune_cheap_costmodel.csv and tune_cheap_costpoints.csv)
    --search        step 1 (writes tune_cheap_search.csv and tune_cheap_seeds.csv)
    --seeds         step 1b alone: the frontier of the saved tune_cheap_search.csv on three seeds (rewrites tune_cheap_seeds.csv)
    --confirm       step 2 (writes tune_cheap_confirm.csv; needs tune_cheap_seeds.csv)
    --sealed        step 2b (writes tune_cheap_sealed.csv; needs tune_cheap_seeds.csv)
    --cost          step 3 (writes tune_cheap_cost.csv; needs tune_cheap_confirm.csv)
    --n-confirm N   how many frontier points step 2 scores, cheapest first (default 99, that is all of them)
    --n-keep N      how many frontier points step 1 re-scores on three seeds (default 12)
    --lr-sweep      step 4 (writes tune_cheap_tuned_lr.csv)
    --lr-sealed     step 4b (writes tune_cheap_tuned_sealed.csv; needs tune_cheap_tuned_lr.csv)
    --lr-cost       step 4c (writes tune_cheap_tuned_cost.csv; needs tune_cheap_tuned_sealed.csv)
    --lr-confirm    step 4d (writes tune_cheap_tuned_confirm.csv; needs tune_cheap_tuned_sealed.csv)
    --n-lr N        how many shortlisted points step 4b scores, cheapest first (default 4)
    --quick         a 24-point grid instead of the full one, for a smoke test; the files it writes are not the reported ones

Reads:   the curated cohort through `harness.curated.load_base` and `load_block("a_flank")`, the DEV / CONFIRM split of `tuning.tune_ecoli`,
         results/gene_grouped_vs_crisprhal_3seeds.csv (the floor) and results/crisprhal_gene_grouped_3seeds.csv (crisprHAL 2 per fold);
         for step 4 also results/tune_configs.json (the tuned configuration and the baseline), results/tune_stage2.csv and results/tune_confirm.csv (the two controls) and results/gene_grouped_facer_3seeds.csv (the tuned configuration per standard fold)
Writes:  data/interim/post_freeze/tune_cheap/rank_standard_s<seed>_f<fold>.npy (the standard protocol's own column rankings, cached outside the
             repository so a re-run of step 2 does not refit the selector), results/tune_cheap_costmodel.csv (the fitted per-tree and per-level cost, and the error of each model),
         results/tune_cheap_costpoints.csv (the timed (trees, depth) grid behind it), results/tune_cheap_search.csv (grid, seed 41, DEV folds: n_estimators, max_depth, learning_rate, n_columns, comparisons, rho,
             fit_seconds, clears_floor), results/tune_cheap_seeds.csv (the cost frontier on seeds 41-43), results/tune_cheap_confirm.csv
             (per standard fold and the paired summary against crisprHAL 2), results/tune_cheap_sealed.csv (the frontier and the champion
             on the sealed CONFIRM genes, with the gene-bootstrap paired difference), results/tune_cheap_cost.csv (measured cost),
         results/tune_cheap_tuned_lr.csv (step 4: rho at every learning rate and tree count on the DEV folds), results/tune_cheap_tuned_sealed.csv
             (step 4b: the shortlist and both references on the sealed genes), results/tune_cheap_tuned_cost.csv (step 4c: measured cost at three batches),
         results/tune_cheap_tuned_confirm.csv (step 4d: the chosen configuration per standard fold, beside crisprHAL 2, the frozen baseline and the tuned configuration)

Provides: `FLOOR_LEAD` (0.01405); `calibrate()`; `ms_hat(trees, depth)`; `grid(quick=False)`; `frontier(s, floor)`; `dev_floor()`; `seed_rescore(...)`; `rescore_saved(...)`;
          `dev_search(...)`; `standard_folds(seeds)`; `confirm(...)`; `sealed(...)`; `cost(...)`; and for step 4 `TUNED` ("d099x"), `LR_CAPS`, `LR_KS`, `LR_SEEDS`,
          `LR_SLACK`, `LR_BATCHES`, `lr_sweep(...)`, `lr_frontier(...)`, `lr_shortlist(n)`, `lr_sealed(...)`, `lr_cost(...)`, `lr_confirm()`.
"""
from __future__ import annotations

import argparse
import json
import time

import numpy as np
import pandas as pd
import xgboost as xgb
from scipy.stats import spearmanr, t as student_t

from sgrna import config

from ..common import INTERIM, OUT
from ..harness.run_ablation import _impute, champion_params, make_selector

SEEDS = (41, 42, 43)
FLOOR_LEAD = 0.01405            # the champion's measured paired lead over crisprHAL 2 on the standard protocol
HAL_IN = OUT / "crisprhal_gene_grouped_3seeds.csv"
LEAD_IN = OUT / "gene_grouped_vs_crisprhal_3seeds.csv"


def grid(quick: bool = False):
    """Configurations as (n_estimators, max_depth, learning_rate, n_columns), cheapest first."""
    trees = (40, 80, 150, 400) if quick else (40, 60, 80, 100, 150, 200, 300, 400)
    depth = (3, 4) if quick else (2, 3, 4, 5)
    lr = (0.1, 0.3) if quick else (0.05, 0.08, 0.12, 0.2, 0.3)
    nf = (300,) if quick else (100, 200, 300)
    out = [(n, d, float(l), f) for n in trees for d in depth for l in lr for f in nf]
    return sorted(out, key=lambda c: c[0] * c[1])


def _params(seed: int, n_estimators: int, max_depth: int, learning_rate: float) -> dict:
    """The champion's settings with only the three cost-bearing ones moved."""
    p = champion_params(seed)
    p.update(n_estimators=int(n_estimators), max_depth=int(max_depth), learning_rate=float(learning_rate))
    return p


def _fit_score(X, y, folds, cfg, seed):
    """Mean rho over the folds and the seconds spent fitting. `folds` is a list of (train rows, validation rows, ranked columns)."""
    n, d, lr, nf = cfg
    rhos, secs = [], 0.0
    for tr, va, top in folds:
        cols = top[:nf]
        A, B = _impute(X[tr][:, cols], X[va][:, cols])
        m = xgb.XGBRegressor(**_params(seed, n, d, lr))
        t0 = time.perf_counter()
        m.fit(A, y[tr])
        secs += time.perf_counter() - t0
        rhos.append(float(spearmanr(m.predict(B), y[va]).statistic))
    return float(np.mean(rhos)), secs


def frontier(s, floor):
    """The non-dominated survivors: for each cost, the best DEV rho, dropping any point a cheaper one already beats.

    The cheapest survivor is not the only interesting one. Spending a little more than the minimum buys rho back quickly, so the object
    worth confirming is the frontier -- at each cost, the most accurate configuration -- not the cheap corner of it. This is a seed-41
    shortlist and not a result: every point on it is re-scored on three seeds below and confirmed on the standard folds in step 2.

    Cost is the *measured* ms per guide of `calibrate`, not the comparison count, which promises savings a fixed per-guide cost does not
    allow and prefers depth 2 for no good reason.
    """
    s = s.copy()
    s["ms_hat"] = ms_hat(s.n_estimators, s.max_depth)
    ok = s[s.clears_floor].sort_values(["ms_hat", "rho", "n_columns"], ascending=[True, False, True])
    best, out = -1.0, []
    for _, r in ok.iterrows():
        if r.rho > best:
            best, _ = float(r.rho), out.append(r)
    return pd.DataFrame(out).reset_index(drop=True)


# --------------------------------------------------------------------------------------------------------- step 0: what the cost really is
CM_OUT = OUT / "tune_cheap_costmodel.csv"
CAL_TREES = (100, 200, 300, 400)
CAL_DEPTH = (2, 3, 4, 5)


def _time_predict(m, b, repeats: int = 7):
    """Best of `repeats` timings of one predict call on `b`, in ms per row. Best, not mean: the floor is the machine, the rest is noise."""
    m.set_params(n_jobs=1)
    m.predict(b)                                                    # warm the caches
    best = float("inf")
    for _ in range(repeats):
        t0 = time.perf_counter()
        m.predict(b)
        best = min(best, time.perf_counter() - t0)
    return best * 1e3 / len(b)


def calibrate(n_batch: int = 10_000):
    """Time a (trees, depth) grid and fit ms per guide = k + a x trees + b x trees x depth.

    `n_estimators x max_depth` is the comparison count and it is the wrong cost axis, but not because depth is free: fitted, a tree's own
    cost is about one extra level, so trees and levels are priced alike. What the comparison count misses is `k`, the cost a guide carries
    whatever the model is -- the batch, the column reads, the call -- which is a sixth of the champion's cost here and therefore caps any
    speed-up from shrinking the model. Ranking on comparisons promises savings that do not arrive and prefers depth 2 for no good reason.
    Fitting it with two terms and no `k` is what produced the 'depth is nearly free' reading; the three-term fit is the honest one, and it
    is what step 1 ranks by. The intercept does not change the ordering, only the ratios the ordering is quoted as.
    """
    X, y, fold_ids = standard_folds((41,))
    va = fold_ids[41] == 0
    A, _ = _impute(X[~va], X[:1])
    sel = make_selector(41)
    sel.fit(A, y[~va])
    cols = np.argsort(sel.feature_importances_)[::-1][:config.N_FEATURES]
    A = np.ascontiguousarray(A[:, cols])
    b = np.ascontiguousarray(np.resize(A, (n_batch, A.shape[1])))
    rows = []
    for n in CAL_TREES:
        for d in CAL_DEPTH:
            m = xgb.XGBRegressor(**_params(41, n, d, 0.1))
            m.fit(A, y[~va])
            ms = _time_predict(m, b)
            rows.append(dict(n_estimators=n, max_depth=d, comparisons=n * d, ms_per_guide=ms))
            print(f"    {n:4d} trees  depth {d}   {ms:.5f} ms/guide", flush=True)
    t = pd.DataFrame(rows)
    y = t.ms_per_guide.values
    M = np.c_[np.ones(len(t)), t.n_estimators, t.n_estimators * t.max_depth]
    (k_, a_, b_), *_ = np.linalg.lstsq(M, y, rcond=None)
    err = np.abs(M @ [k_, a_, b_] - y) / y.mean()
    (c_,), *_ = np.linalg.lstsq(t.comparisons.values[:, None], y, rcond=None)
    err_c = np.abs(t.comparisons.values * c_ - y) / y.mean()
    t["ms_hat"] = M @ [k_, a_, b_]
    t.to_csv(OUT / "tune_cheap_costpoints.csv", index=False)
    champ = float(t[(t.n_estimators == config.N_ESTIMATORS) & (t.max_depth == 4)].ms_per_guide.iloc[0])
    pd.DataFrame([dict(fixed_ms=k_, per_tree_ms=a_, per_tree_level_ms=b_, batch=n_batch, n_points=len(t),
                       max_rel_error=float(err.max()), rms_rel_error=float(np.sqrt((err ** 2).mean())),
                       comparisons_only_ms=c_, comparisons_only_max_rel_error=float(err_c.max()),
                       fixed_cost_in_levels=float(a_ / b_), champion_ms=champ,
                       max_speedup=float(champ / k_))]).to_csv(CM_OUT, index=False)
    print(f"\n  ms/guide = {k_ * 1e6:.1f}e-6 + {a_ * 1e6:.3f}e-6 x trees + {b_ * 1e6:.3f}e-6 x trees x depth   "
          f"(max error {err.max() * 100:.1f}% of the mean; {err_c.max() * 100:.1f}% for comparisons alone)", flush=True)
    print(f"  a tree's own fixed cost is {a_ / b_:.1f} extra levels, so neither trees nor depth is free; what the comparison count misses "
          f"is the {k_ * 1e6:.0f}e-6 ms a guide costs whatever the model is", flush=True)
    print(f"  that is {k_ / champ * 100:.0f}% of the champion's {champ:.5f} ms/guide, so no choice of model size beats "
          f"{champ / k_:.1f}x at this batch", flush=True)
    return t


def ms_hat(trees, depth):
    """Predicted ms per guide from the fitted cost model, or the comparison count if nothing has been calibrated yet."""
    if not CM_OUT.exists():
        return np.asarray(trees) * np.asarray(depth) * 1e-6
    cm = pd.read_csv(CM_OUT).iloc[0]
    return cm.fixed_ms + np.asarray(trees) * (cm.per_tree_ms + cm.per_tree_level_ms * np.asarray(depth))


# ---------------------------------------------------------------------------------------------------------------- step 1: the DEV grid
def dev_floor():
    """The champion on the DEV folds, and the floor a candidate has to clear: its rho less its own measured lead over crisprHAL 2."""
    from .tune_ecoli import Cohort, rankings

    lead = pd.read_csv(LEAD_IN).set_index(["model", "against"])
    stored_lead = float(lead.loc[("FACER default", "crisprHAL 2"), "lead_mean"])
    assert abs(stored_lead - FLOOR_LEAD) < 5e-5, f"the stored lead moved: {stored_lead}"

    co = Cohort()
    champ = (config.N_ESTIMATORS, 4, 0.05, config.N_FEATURES)
    rho_champ, secs_champ = _fit_score(co.X, co.y, rankings(co, 41), champ, 41)
    floor = rho_champ - FLOOR_LEAD
    print(f"  champion on DEV folds: rho {rho_champ:.4f} ({secs_champ:.1f} s to fit five folds), "
          f"{champ[0] * champ[1]:,} comparisons per guide", flush=True)
    print(f"  floor = champion - {FLOOR_LEAD} = {floor:.4f}\n", flush=True)
    return co, rho_champ, floor


def seed_rescore(co, keep, floor):
    """Every frontier point on seeds 41, 42 and 43, so neither the shortlist nor its ordering is a seed-41 fluke."""
    from .tune_ecoli import rankings

    X, y = co.X, co.y
    print(f"  the {len(keep)}-point cost frontier on seeds 41, 42 and 43:", flush=True)
    srows = []
    for _, r in keep.iterrows():
        cfg = (int(r.n_estimators), int(r.max_depth), float(r.learning_rate), int(r.n_columns))
        per = {}
        for sd in SEEDS:
            per[sd], _ = _fit_score(X, y, rankings(co, sd), cfg, sd)
        m = float(np.mean(list(per.values())))
        srows.append(dict(n_estimators=cfg[0], max_depth=cfg[1], learning_rate=cfg[2], n_columns=cfg[3],
                          comparisons=cfg[0] * cfg[1], ms_hat=float(ms_hat(cfg[0], cfg[1])),
                          rho_s41=per[41], rho_s42=per[42], rho_s43=per[43],
                          rho_mean=m, clears_floor=bool(m >= floor)))
        print(f"    {cfg[0]:4d}/d{cfg[1]}/lr{cfg[2]:<5}/{cfg[3]}  {float(ms_hat(cfg[0], cfg[1])):.5f} ms/guide   "
              f"rho {per[41]:.4f} {per[42]:.4f} {per[43]:.4f}  mean {m:.4f}  {'CLEARS' if m >= floor else 'below'}", flush=True)
    out = pd.DataFrame(srows).sort_values("ms_hat")
    out.to_csv(OUT / "tune_cheap_seeds.csv", index=False)
    return out


def rescore_saved(n_keep: int = 12):
    """Step 1b on its own: the frontier of a grid already on disk, re-scored on three seeds. Saves re-running the grid."""
    f = OUT / "tune_cheap_search.csv"
    if not f.exists():
        raise SystemExit("run --search first (tune_cheap_search.csv is missing)")
    co, _, floor = dev_floor()
    return seed_rescore(co, frontier(pd.read_csv(f), floor).head(n_keep), floor)


def dev_search(quick: bool = False, n_keep: int = 12):
    co, _, floor = dev_floor()
    X, y = co.X, co.y
    from .tune_ecoli import rankings
    folds41 = rankings(co, 41)

    rows = []
    for cfg in grid(quick):
        rho, secs = _fit_score(X, y, folds41, cfg, 41)
        n, d, lr, nf = cfg
        rows.append(dict(n_estimators=n, max_depth=d, learning_rate=lr, n_columns=nf, comparisons=n * d,
                         rho=rho, fit_seconds=secs, clears_floor=bool(rho >= floor)))
        if rho >= floor:
            print(f"  {n:4d} trees  depth {d}  lr {lr:<5}  {nf} cols   {n * d:5,} comparisons   rho {rho:.4f}  CLEARS", flush=True)
    s = pd.DataFrame(rows)
    s.to_csv(OUT / "tune_cheap_search.csv", index=False)
    ok = s[s.clears_floor]
    print(f"\n  {len(ok)} of {len(s)} configurations clear the floor on seed 41; "
          f"cheapest {int(ok.comparisons.min()):,} comparisons against the champion's 1,600", flush=True)
    print("", flush=True)
    return seed_rescore(co, frontier(s, floor).head(n_keep), floor)


# ---------------------------------------------------------------------------------------------------------------- step 2: the standard folds
def _standard_ranking(seed: int, fold: int, A, y_tr):
    """The standard protocol's own top-900 column ranking for one (seed, fold), cached: it belongs to the protocol, not to a candidate."""
    cache = INTERIM / "tune_cheap"
    cache.mkdir(parents=True, exist_ok=True)
    f = cache / f"rank_standard_s{seed}_f{fold}.npy"
    if f.exists():
        return np.load(f)
    sel = make_selector(seed)
    sel.fit(A, y_tr)
    top = np.argsort(sel.feature_importances_)[::-1][:900]
    np.save(f, top)
    return top


def standard_folds(seeds=SEEDS):
    """Exactly the folds `compare.gene_grouped3` scored both models on: all curated guides, gene and 100 kb block grouping."""
    from ..controls.mappability_stratum import _groups
    from ..harness import folds as sg
    from ..harness.curated import load_base, load_block

    X, y, _, protos = load_base()
    A, _ = load_block("a_flank", protos)
    X = np.hstack([X, A]).astype(np.float32)
    g = _groups(protos)
    return X, y, {s: sg.fold_ids(g, 5, s) for s in seeds}


def confirm(n_confirm: int = 4):
    seeds_file = OUT / "tune_cheap_seeds.csv"
    if not seeds_file.exists():
        raise SystemExit("run --search first (tune_cheap_seeds.csv is missing)")
    cand = pd.read_csv(seeds_file)
    cand = cand[cand.clears_floor].sort_values("ms_hat").head(n_confirm)
    if not len(cand):
        raise SystemExit("no configuration cleared the floor on three seeds")
    half = pd.read_csv(HAL_IN).set_index(["seed", "fold"])
    hal = half.spearman

    X, y, fold_ids = standard_folds()
    print(f"  standard protocol: {X.shape[0]:,} guides, {X.shape[1]:,} columns, 5 folds x {len(SEEDS)} seeds", flush=True)

    # the pairing is only meaningful if these are the same folds crisprHAL 2 was scored on: its file records each fold's test size, so check
    for sd in SEEDS:
        for k in range(5):
            mine, theirs = int((fold_ids[sd] == k).sum()), int(half.loc[(sd, k), "n_test"])
            assert mine == theirs, f"fold (seed {sd}, fold {k}) holds {mine:,} guides here and {theirs:,} in {HAL_IN.name}"
    print(f"  fold sizes match {HAL_IN.name} in all {5 * len(SEEDS)} folds, so the per-fold pairing is against the same guides", flush=True)

    # rank the columns once per (seed, fold) and reuse for every candidate: the ranking is part of the protocol, not of the configuration
    ranks = {}
    for sd in SEEDS:
        for k in range(5):
            va = fold_ids[sd] == k
            A, _ = _impute(X[~va], X[:1])
            ranks[(sd, k)] = _standard_ranking(sd, k, A, y[~va])
    print(f"    {len(ranks)} fold rankings ready (cached under {INTERIM.name}/tune_cheap/)", flush=True)

    rows = []
    for _, r in cand.iterrows():
        cfg = (int(r.n_estimators), int(r.max_depth), float(r.learning_rate), int(r.n_columns))
        tag = f"{cfg[0]}/d{cfg[1]}/lr{cfg[2]}/{cfg[3]}"
        for sd in SEEDS:
            for k in range(5):
                va = fold_ids[sd] == k
                cols = ranks[(sd, k)][:cfg[3]]
                A, B = _impute(X[~va][:, cols], X[va][:, cols])
                m = xgb.XGBRegressor(**_params(sd, cfg[0], cfg[1], cfg[2]))
                m.fit(A, y[~va])
                rows.append(dict(config=tag, comparisons=cfg[0] * cfg[1], seed=sd, fold=k,
                                 n_test=int(va.sum()), spearman=float(spearmanr(m.predict(B), y[va]).statistic),
                                 crisprhal=float(hal.loc[(sd, k)])))
        d = pd.DataFrame(rows)
        d = d[d.config == tag]
        diff = (d.spearman - d.crisprhal).to_numpy()
        se = diff.std(ddof=1) / np.sqrt(len(diff))
        half = student_t.ppf(0.975, len(diff) - 1) * se
        print(f"  {tag:22s} {cfg[0] * cfg[1]:5,} comp   rho {d.spearman.mean():.4f}   "
              f"crisprHAL 2 {d.crisprhal.mean():.4f}   lead {diff.mean():+.4f} [{diff.mean() - half:+.4f}, {diff.mean() + half:+.4f}]   "
              f"ahead in {int((diff > 0).sum())} of {len(diff)}   {'PASSES' if diff.mean() - half > 0 else 'FAILS'}", flush=True)
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "tune_cheap_confirm.csv", index=False)
    return out


# ------------------------------------------------------------------------------------------------------- step 2b: the sealed CONFIRM genes
def _devall_ranking(co, seed: int):
    """The top-900 column ranking fitted on all of DEV for one seed -- the one the stored CONFIRM numbers used, cached beside them."""
    rk = co.plan.cache / f"rank_devall_s{seed}.npy"
    if rk.exists():
        return np.load(rk)
    A, _ = _impute(co.X[co.dev], co.X[co.conf][:1])
    selr = make_selector(seed)
    selr.fit(A, co.y[co.dev])
    top = np.argsort(selr.feature_importances_)[::-1][:900]
    np.save(rk, top)
    return top


def sealed(n_sealed: int = 99, B: int = 1000):
    """Every frontier point on the 1,204 sealed CONFIRM genes: the one reading with no selection of any kind in it.

    Step 2's *levels* carry selection. The grid chose these settings on the DEV genes, and each DEV gene sits in the held-out part of one
    of the five standard folds, so a standard-protocol rho is partly a score on genes the choice had seen. The CONFIRM genes were in no
    grid, so this step is the clean one, and it is the protocol the headline rho is quoted on. The champion is scored here too, by the same
    code on the same columns, because what matters is the paired difference and not either level.
    """
    from .tune_ecoli import _boot_rho, Cohort

    cand = pd.read_csv(OUT / "tune_cheap_seeds.csv")
    cand = cand[cand.clears_floor].sort_values("ms_hat").head(n_sealed)
    if not len(cand):
        raise SystemExit("no configuration cleared the floor on three seeds")

    co = Cohort()
    print(f"  DEV {len(co.dev):,} guides / CONFIRM {len(co.conf):,} guides in "
          f"{len(set(co.g[co.conf])):,} genes no grid ever saw", flush=True)
    arms = {f"{int(r.n_estimators)}/d{int(r.max_depth)}/lr{r.learning_rate}/{int(r.n_columns)}":
            (int(r.n_estimators), int(r.max_depth), float(r.learning_rate), int(r.n_columns)) for _, r in cand.iterrows()}
    arms["champion"] = (config.N_ESTIMATORS, 4, 0.05, config.N_FEATURES)

    preds = {}
    for arm, cfg in arms.items():
        P = []
        for sd in SEEDS:
            cols = _devall_ranking(co, sd)[:cfg[3]]
            A, Bm = _impute(co.X[co.dev][:, cols], co.X[co.conf][:, cols])
            m = xgb.XGBRegressor(**_params(sd, cfg[0], cfg[1], cfg[2]))
            m.fit(A, co.y[co.dev])
            P.append(m.predict(Bm))
        preds[arm] = np.array(P)
        print(f"    {arm:24s} fitted on DEV, scored on CONFIRM, three seeds", flush=True)

    y, g = co.y[co.conf], co.g[co.conf]
    point, bs = _boot_rho(y, g, preds, B=B)
    rows = []
    for arm, cfg in arms.items():
        d = bs[arm] - bs["champion"]
        lo, hi = float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))
        rows.append(dict(config=arm, comparisons=cfg[0] * cfg[1], n_estimators=cfg[0], max_depth=cfg[1],
                         learning_rate=cfg[2], n_columns=cfg[3], rho=point[arm],
                         rho_lo=float(np.percentile(bs[arm], 2.5)), rho_hi=float(np.percentile(bs[arm], 97.5)),
                         d_vs_champion=point[arm] - point["champion"], d_lo=lo, d_hi=hi,
                         indistinguishable=bool(lo < 0 < hi) if arm != "champion" else None,
                         cheaper_by=(config.N_ESTIMATORS * 4) / (cfg[0] * cfg[1])))
    out = pd.DataFrame(rows).sort_values("comparisons")
    for _, r in out.iterrows():
        verdict = ("the reference" if r.config == "champion" else
                   "same as the champion" if r.indistinguishable else "BETTER" if r.d_vs_champion > 0 else "worse")
        print(f"  {r.config:24s} {int(r.comparisons):5,} comp ({r.cheaper_by:4.2f}x cheaper)   rho {r.rho:.4f} "
              f"[{r.rho_lo:.4f}, {r.rho_hi:.4f}]   vs champion {r.d_vs_champion:+.4f} [{r.d_lo:+.4f}, {r.d_hi:+.4f}]   {verdict}", flush=True)
    out.to_csv(OUT / "tune_cheap_sealed.csv", index=False)
    return out


# ---------------------------------------------------------------------------------------------------------------- step 3: measured cost
def cost():
    cf = OUT / "tune_cheap_confirm.csv"
    if not cf.exists():
        raise SystemExit("run --confirm first (tune_cheap_confirm.csv is missing)")
    d = pd.read_csv(cf)
    passing = []
    for tag, g in d.groupby("config"):
        diff = (g.spearman - g.crisprhal).to_numpy()
        se = diff.std(ddof=1) / np.sqrt(len(diff))
        half = student_t.ppf(0.975, len(diff) - 1) * se
        passing.append((tag, int(g.comparisons.iloc[0]), float(diff.mean()), float(diff.mean() - half), bool(diff.mean() - half > 0)))
    X, y, fold_ids = standard_folds((41,))
    va = fold_ids[41] == 0
    A, _ = _impute(X[~va], X[:1])
    top = _standard_ranking(41, 0, A, y[~va])
    batch = np.ascontiguousarray(np.resize(A, (10_000, A.shape[1])))
    rows = []
    for tag, comp, lead, lo, ok in passing + [("400/d4/lr0.05/300 (the champion)", 1600, float("nan"), float("nan"), True)]:
        n, rest = tag.split("/d", 1)
        dpt, rest = rest.split("/lr", 1)
        lr, nf = rest.split("/", 1)
        nf = int(nf.split()[0])
        cols = top[:nf]
        m = xgb.XGBRegressor(**_params(41, int(n), int(dpt), float(lr)))
        t0 = time.perf_counter()
        m.fit(A[:, cols], y[~va])
        fit_s = time.perf_counter() - t0
        m.set_params(n_jobs=1)
        b = np.ascontiguousarray(batch[:, cols])
        m.predict(b)
        best = min((lambda s: (m.predict(b), time.perf_counter() - s)[1])(time.perf_counter()) for _ in range(7))
        leaves = sum(dmp.count("leaf=") for dmp in m.get_booster().get_dump())
        rows.append(dict(config=tag, comparisons=comp, lead_over_crisprhal=lead, lead_lower_95=lo, passes=ok,
                         ms_per_guide=best * 1e3 / len(b), leaves=leaves, fit_seconds_one_fold=fit_s))
        print(f"  {tag:34s} {comp:5,} comp   {best * 1e3 / len(b):.5f} ms/guide   {leaves:,} leaves   fit {fit_s:.1f} s", flush=True)
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "tune_cheap_cost.csv", index=False)
    return out


# ------------------------------------------------------------- step 4: the learning rate of the deployed tuned model
# Steps 0-3 retune the frozen baseline, whose learning rate (0.05) is part of what the report measures against and so cannot move.
# The deployed tuned model is under no such constraint: its 0.0127 came from a search that was spending accuracy, with the tree count
# free to reach its 4,000 cap, and a learning rate costs nothing to score. Raising it buys the same accuracy from fewer trees, which is
# the only lever a published feature matrix leaves (section 65). The anchor here is the tuned configuration itself, not crisprHAL 2.
TUNED = "d099x"                         # the tuned shipped model's configuration, as `tuning.tune_ecoli` named it
LR_CAPS = {0.016: 4000, 0.02: 3000, 0.025: 2400, 0.03: 2400, 0.05: 1600, 0.08: 1000}
LR_KS = (100, 200, 300, 400, 600, 800, 1000, 1200, 1600, 2000, 2400, 3000, 4000)
LR_SEEDS = (42, 43, 44)                 # stage 2's own seeds, so the anchor's curve here is the one already on record
LR_SLACK = 0.005                        # how far below the anchor's DEV peak a candidate may read and still be worth sealing


def _tuned_base():
    """The deployed tuned model's configuration, read from the search that chose it."""
    base = json.loads((OUT / "tune_configs.json").read_text())[TUNED]
    return base, float(base["learning_rate"]), int(base["n_estimators"])


def lr_sweep(seeds=LR_SEEDS):
    """Every learning rate's whole tree-count curve on the DEV folds, one fit each.

    A prefix of a boosted ensemble *is* the model trained with that many trees, so `iteration_range` gives a learning rate's entire
    curve from one fit -- the same trick stage 2 used to choose 4,000. Each learning rate is fitted to a cap chosen so its total step
    `lr x trees` is at least the anchor's own, then scored at every tree count up to it. The anchor's learning rate is swept too, on
    stage 2's seeds, which makes its curve the one already in `tune_stage2.csv`: if this code path does not reproduce that file the
    comparison is not the comparison it claims to be, so it asserts.
    """
    from .tune_ecoli import Cohort, score_dev

    base, anchor_lr, anchor_cap = _tuned_base()
    plan = {anchor_lr: anchor_cap}
    plan.update(LR_CAPS)
    co = Cohort()
    print(f"  anchor {TUNED}: lr {anchor_lr:.6f}, up to {anchor_cap:,} trees, depth {base['max_depth']}, {base['nf']} columns; "
          f"{len(plan)} learning rates on {len(seeds) * 5} DEV folds", flush=True)
    rows = []
    for lr, cap in plan.items():
        ks = tuple(k for k in LR_KS if k <= cap)
        t0 = time.perf_counter()
        r = []
        for sd in seeds:
            r += score_dev(co, dict(base, learning_rate=float(lr), n_estimators=int(cap)), sd, ks)
        d = pd.DataFrame(r).groupby("k").rho.agg(["mean", "count"])
        for k, g in d.iterrows():
            rows.append(dict(learning_rate=float(lr), n_estimators=int(k), n_folds=int(g["count"]),
                             rho=float(g["mean"]), is_anchor_lr=bool(lr == anchor_lr)))
        print(f"  lr {lr:<8.4f} cap {cap:4d} ({time.perf_counter() - t0:4.0f} s)   peak rho {d['mean'].max():.4f} "
              f"at {int(d['mean'].idxmax()):,} trees", flush=True)
    out = pd.DataFrame(rows)

    s2 = pd.read_csv(OUT / "tune_stage2.csv")
    s2 = s2[(s2.draw == TUNED) & s2.seed.isin(seeds)].groupby("k").rho.mean()
    mine = out[out.is_anchor_lr].set_index("n_estimators").rho
    shared = sorted(set(s2.index) & set(mine.index))
    gap = max(abs(float(s2[k]) - float(mine[k])) for k in shared)
    assert gap < 1e-9, f"the anchor's own curve does not reproduce tune_stage2.csv: max |d| {gap:.3e}"
    print(f"\n  control: the anchor's curve reproduces tune_stage2.csv at all {len(shared)} shared tree counts (max |d| {gap:.1e})",
          flush=True)
    out.to_csv(OUT / "tune_cheap_tuned_lr.csv", index=False)
    lr_frontier(out, verbose=True)
    return out


def lr_frontier(s=None, verbose: bool = False):
    """Per tree count, the best learning rate -- and the anchor's own reading at that count, which is what truncating it alone would give."""
    s = pd.read_csv(OUT / "tune_cheap_tuned_lr.csv") if s is None else s
    peak = float(s[s.is_anchor_lr].rho.max())
    anchor_at = s[s.is_anchor_lr].set_index("n_estimators").rho
    rows = []
    for k, g in s.groupby("n_estimators"):
        b = g.loc[g.rho.idxmax()]
        rows.append(dict(n_estimators=int(k), learning_rate=float(b.learning_rate), rho=float(b.rho),
                         d_vs_anchor=float(b.rho) - peak, rho_truncated=float(anchor_at.get(k, float("nan"))),
                         gain_over_truncating=float(b.rho) - float(anchor_at.get(k, float("nan"))),
                         shortlisted=bool(float(b.rho) >= peak - LR_SLACK)))
    f = pd.DataFrame(rows).sort_values("n_estimators")
    if verbose:
        print(f"\n  the anchor's DEV peak is {peak:.4f}; a candidate is shortlisted if it reads within {LR_SLACK} of it\n", flush=True)
        print("   trees   best lr    rho      vs the anchor   truncating the anchor instead   retuning gains", flush=True)
        for _, r in f.iterrows():
            print(f"  {int(r.n_estimators):6,}   {r.learning_rate:<7.4f}  {r.rho:.4f}   {r.d_vs_anchor:+.4f}        "
                  f"{r.rho_truncated:.4f}                      {r.gain_over_truncating:+.4f}"
                  f"{'   SHORTLIST' if r.shortlisted else ''}", flush=True)
    return f


def lr_shortlist(n: int = 4):
    """The cheapest `n` shortlisted points: what step 4b scores on the sealed genes."""
    f = lr_frontier()
    return f[f.shortlisted].sort_values("n_estimators").head(n)


def lr_sealed(n: int = 4, B: int = 1000):
    """The shortlist on the 1,204 sealed CONFIRM genes, paired against the deployed tuned model and against the frozen baseline.

    Same protocol as `tune_ecoli.confirm`, which is where the headline rho comes from: fitted on all of DEV with the ranking those
    numbers used, scored on genes no search of any kind has seen, three seeds, differences bootstrapped over genes. The anchor is
    scored here by this code rather than quoted, so the difference is paired; its level is the control -- it has to come back at the
    0.7215 on record in `tune_confirm.csv`.

    The rule for what ships is the light model's, declared before these numbers were seen: the cheapest arm whose paired difference
    from the tuned configuration has a 95% interval containing zero, that is the cheapest one the sealed genes cannot separate from it.
    """
    from .tune_ecoli import _boot_rho, Cohort, selected, xgb_params

    base, anchor_lr, anchor_cap = _tuned_base()
    sel = lr_shortlist(n)
    if not len(sel):
        raise SystemExit("no learning rate came within the slack of the anchor's DEV peak")
    co = Cohort()
    print(f"  DEV {len(co.dev):,} guides / CONFIRM {len(co.conf):,} in {len(set(co.g[co.conf])):,} genes no search ever saw", flush=True)

    nf = int(base["nf"])
    arms = {f"lr{r.learning_rate:g}/{int(r.n_estimators)}": dict(base, learning_rate=float(r.learning_rate),
                                                                 n_estimators=int(r.n_estimators)) for _, r in sel.iterrows()}
    arms[TUNED] = dict(base, n_estimators=int(selected().loc[TUNED, "k"]))
    frozen = dict(json.loads((OUT / "tune_configs.json").read_text())["champion"])
    arms["frozen baseline"] = frozen

    preds = {}
    for arm, cfg in arms.items():
        P = []
        for sd in SEEDS:
            cols = _devall_ranking(co, sd)[:int(cfg["nf"])]
            A, Bm = _impute(co.X[co.dev][:, cols], co.X[co.conf][:, cols])
            m = xgb.XGBRegressor(**xgb_params(cfg, sd)).fit(A, co.y[co.dev])
            P.append(m.predict(Bm))
        preds[arm] = np.array(P)
        print(f"    {arm:22s} {int(cfg['n_estimators']):5,} trees, depth {int(cfg['max_depth'])}, {int(cfg['nf'])} columns   "
              f"fitted on DEV, scored on CONFIRM, three seeds", flush=True)

    y, g = co.y[co.conf], co.g[co.conf]
    point, bs = _boot_rho(y, g, preds, B=B)
    rows = []
    for arm, cfg in arms.items():
        da, df_ = bs[arm] - bs[TUNED], bs[arm] - bs["frozen baseline"]
        rows.append(dict(config=arm, n_estimators=int(cfg["n_estimators"]), max_depth=int(cfg["max_depth"]),
                         learning_rate=float(cfg["learning_rate"]), n_columns=int(cfg["nf"]), rho=point[arm],
                         rho_lo=float(np.percentile(bs[arm], 2.5)), rho_hi=float(np.percentile(bs[arm], 97.5)),
                         d_vs_tuned=point[arm] - point[TUNED], d_tuned_lo=float(np.percentile(da, 2.5)),
                         d_tuned_hi=float(np.percentile(da, 97.5)),
                         indistinguishable=bool(np.percentile(da, 2.5) < 0 < np.percentile(da, 97.5)) if arm != TUNED else None,
                         d_vs_frozen=point[arm] - point["frozen baseline"], d_frozen_lo=float(np.percentile(df_, 2.5)),
                         d_frozen_hi=float(np.percentile(df_, 97.5)),
                         trees_vs_tuned=int(cfg["n_estimators"]) / int(arms[TUNED]["n_estimators"])))
    out = pd.DataFrame(rows).sort_values("n_estimators")
    stored = float(pd.read_csv(OUT / "tune_confirm.csv").set_index("arm").loc[TUNED, "rho"])
    got = float(out.set_index("config").loc[TUNED, "rho"])
    assert abs(got - stored) < 5e-4, f"the anchor reads {got:.6f} here and {stored:.6f} in tune_confirm.csv"
    print(f"\n  control: the anchor reads {got:.4f} here against the {stored:.4f} on record in tune_confirm.csv\n", flush=True)
    for _, r in out.iterrows():
        verdict = ("the anchor" if r.config == TUNED else "the baseline" if r.config == "frozen baseline" else
                   "SAME as the tuned model" if r.indistinguishable else "BETTER" if r.d_vs_tuned > 0 else "worse")
        print(f"  {r.config:22s} {int(r.n_estimators):5,} trees ({r.trees_vs_tuned:4.2f}x)   rho {r.rho:.4f} "
              f"[{r.rho_lo:.4f}, {r.rho_hi:.4f}]   vs tuned {r.d_vs_tuned:+.4f} [{r.d_tuned_lo:+.4f}, {r.d_tuned_hi:+.4f}]   "
              f"vs the baseline {r.d_vs_frozen:+.4f}   {verdict}", flush=True)
    out.to_csv(OUT / "tune_cheap_tuned_sealed.csv", index=False)
    return out


LR_BATCHES = (1, 100, 10_000)                   # the batches `cost_facer.csv` reports, so the two tables are comparable


def lr_cost(batches=LR_BATCHES):
    """Measured cost of the sealed arms: ms per guide on one thread at each batch of `cost_facer.csv`, with leaves, fit seconds and bytes.

    The fitted cost model of step 0 is calibrated on the frozen baseline's 300 columns and 256 bins; the tuned family has 450 and 64,
    so these are timed, not predicted. A batch of 1 is dominated by XGBoost's per-call overhead and a batch of 10,000 by the trees,
    which is why both are here: the ratio a user sees depends on how many guides they score at once.
    """
    from .tune_ecoli import Cohort, xgb_params

    sf = OUT / "tune_cheap_tuned_sealed.csv"
    if not sf.exists():
        raise SystemExit("run --lr-sealed first (tune_cheap_tuned_sealed.csv is missing)")
    base, _, _ = _tuned_base()
    co = Cohort()
    cols_full = _devall_ranking(co, 41)
    rows = []
    for _, r in pd.read_csv(sf).iterrows():
        cfg = dict(base, learning_rate=float(r.learning_rate), n_estimators=int(r.n_estimators),
                   max_depth=int(r.max_depth), nf=int(r.n_columns))
        if r.config == "frozen baseline":
            cfg = dict(json.loads((OUT / "tune_configs.json").read_text())["champion"])
        cols = cols_full[:int(cfg["nf"])]
        A, _ = _impute(co.X[co.dev][:, cols], co.X[co.conf][:1, cols])
        m = xgb.XGBRegressor(**xgb_params(cfg, 41))
        t0 = time.perf_counter()
        m.fit(A, co.y[co.dev])
        fit_s = time.perf_counter() - t0
        f = INTERIM / "tune_cheap" / "size_probe.ubj"
        f.parent.mkdir(parents=True, exist_ok=True)
        m.get_booster().save_model(str(f))
        leaves, nbytes = sum(d.count("leaf=") for d in m.get_booster().get_dump()), f.stat().st_size
        f.unlink()
        timed = []
        for nb in batches:
            b = np.ascontiguousarray(np.resize(A, (int(nb), A.shape[1])))
            ms = _time_predict(m, b)
            timed.append(ms)
            rows.append(dict(config=r.config, n_estimators=int(cfg["n_estimators"]), max_depth=int(cfg["max_depth"]),
                             learning_rate=float(cfg["learning_rate"]), n_columns=int(cfg["nf"]), rho_sealed=float(r.rho),
                             batch=int(nb), ms_per_guide=ms, leaves=leaves, fit_seconds=fit_s, model_bytes=nbytes))
        print(f"  {r.config:22s} {int(cfg['n_estimators']):5,} trees   "
              + "   ".join(f"batch {nb:,}: {ms:.5f} ms/guide" for nb, ms in zip(batches, timed))
              + f"   {leaves:,} leaves   {nbytes / 1e6:.2f} MB   fit {fit_s:.0f} s", flush=True)
    out = pd.DataFrame(rows)
    ref = out[out.config == TUNED].set_index("batch").ms_per_guide
    out["faster_than_tuned"] = [ref[b] / m for b, m in zip(out.batch, out.ms_per_guide)]
    out.to_csv(OUT / "tune_cheap_tuned_cost.csv", index=False)
    print("", flush=True)
    for nb in batches:
        d = out[out.batch == nb]
        print(f"  batch {nb:,}: " + ",  ".join(f"{r.config} {r.faster_than_tuned:.2f}x" for _, r in d.iterrows()), flush=True)
    return out


def lr_confirm():
    """The shipped tuned configuration on the 15 standard whole-gene folds, paired per fold against crisprHAL 2 and against the tuned configuration.

    The sealed genes of step 4b are the headline protocol, but the light model's claim also carries a standard-protocol lead over
    crisprHAL 2, and the deployed tuned model should carry the same one. These are exactly the folds `compare.gene_grouped3` scored both
    models on, with the rankings step 2 cached, so the pairing is against the same guides for all three arms: crisprHAL 2's stored
    per-fold rho and the tuned configuration's stored per-fold rho both come from file, and only the shipped configuration is refitted.
    """
    from .tune_ecoli import xgb_params

    base, _, _ = _tuned_base()
    sel = pd.read_csv(OUT / "tune_cheap_tuned_sealed.csv").set_index("config")
    pick = sel.drop(index=[TUNED, "frozen baseline"]).query("indistinguishable == True").sort_values("n_estimators")
    if not len(pick):
        raise SystemExit("no shortlisted configuration was indistinguishable from the tuned model on the sealed genes")
    tag = str(pick.index[0])
    cfg = dict(base, learning_rate=float(pick.loc[tag, "learning_rate"]), n_estimators=int(pick.loc[tag, "n_estimators"]))
    print(f"  the configuration step 4b chose: {tag} -- {int(cfg['n_estimators']):,} trees at learning rate {cfg['learning_rate']:g}", flush=True)

    hal = pd.read_csv(HAL_IN).set_index(["seed", "fold"])
    mine_ref = pd.read_csv(OUT / "gene_grouped_facer_3seeds.csv")
    ref = mine_ref[mine_ref.model == "FACER tuned"].set_index(["seed", "fold"]).spearman
    ref0 = mine_ref[mine_ref.model == "FACER default"].set_index(["seed", "fold"]).spearman
    X, y, fold_ids = standard_folds()
    rows = []
    for sd in SEEDS:
        for k in range(5):
            va = fold_ids[sd] == k
            assert int(va.sum()) == int(hal.loc[(sd, k), "n_test"]), f"fold (seed {sd}, fold {k}) is not the stored fold"
            cached = (INTERIM / "tune_cheap" / f"rank_standard_s{sd}_f{k}.npy").exists()    # step 2 left these behind; imputing the full matrix to rebuild one is not free
            A0 = None if cached else _impute(X[~va], X[:1])[0]
            cols = _standard_ranking(sd, k, A0, y[~va])[:int(cfg["nf"])]
            A, B = _impute(X[~va][:, cols], X[va][:, cols])
            m = xgb.XGBRegressor(**xgb_params(cfg, sd)).fit(A, y[~va])
            rows.append(dict(config=tag, seed=sd, fold=k, n_test=int(va.sum()),
                             spearman=float(spearmanr(m.predict(B), y[va]).statistic),
                             crisprhal=float(hal.loc[(sd, k), "spearman"]), tuned_configuration=float(ref.loc[(sd, k)]),
                             frozen_baseline=float(ref0.loc[(sd, k)])))
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "tune_cheap_tuned_confirm.csv", index=False)
    print(f"  {len(out)} folds, {out.n_test.sum():,} held-out guides in all; rho {out.spearman.mean():.6f} (sd {out.spearman.std(ddof=1):.4f})", flush=True)
    for name, other in (("crisprHAL 2", out.crisprhal), ("the frozen baseline", out.frozen_baseline),
                        ("the tuned configuration", out.tuned_configuration)):
        d = (out.spearman - other).to_numpy()
        h = student_t.ppf(0.975, len(d) - 1) * d.std(ddof=1) / np.sqrt(len(d))
        print(f"    against {name:24s} {other.mean():.6f}   difference {d.mean():+.6f} [{d.mean() - h:+.6f}, {d.mean() + h:+.6f}]   "
              f"ahead in {int((d > 0).sum())} of {len(d)}", flush=True)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--calibrate", action="store_true", help="step 0: time a (trees, depth) grid and fit the cost model step 1 ranks by")
    ap.add_argument("--search", action="store_true", help="step 1: the grid on DEV folds, then three seeds")
    ap.add_argument("--seeds", action="store_true", help="step 1b alone: the frontier of a grid already on disk, on three seeds")
    ap.add_argument("--confirm", action="store_true", help="step 2: the frontier on the 15 standard folds")
    ap.add_argument("--sealed", action="store_true", help="step 2b: the frontier on the 1,204 sealed CONFIRM genes, against the champion")
    ap.add_argument("--cost", action="store_true", help="step 3: measured ms per guide for the finalists")
    ap.add_argument("--lr-sweep", action="store_true",
                    help="step 4: every learning rate's tree-count curve for the deployed tuned model, on the DEV folds")
    ap.add_argument("--lr-sealed", action="store_true", help="step 4b: the shortlist on the sealed CONFIRM genes")
    ap.add_argument("--lr-cost", action="store_true", help="step 4c: measured ms per guide, leaves and bytes of the sealed arms")
    ap.add_argument("--lr-confirm", action="store_true",
                    help="step 4d: the configuration step 4b chose, on the 15 standard folds, paired against crisprHAL 2 and the tuned configuration")
    ap.add_argument("--n-lr", type=int, default=4, help="how many shortlisted points step 4b scores, cheapest first")
    ap.add_argument("--n-confirm", type=int, default=99, help="how many frontier points step 2 scores, cheapest first")
    ap.add_argument("--n-keep", type=int, default=12, help="how many frontier points step 1 re-scores on three seeds")
    ap.add_argument("--quick", action="store_true", help="a 24-point grid, for a smoke test")
    a = ap.parse_args()
    if not (a.calibrate or a.search or a.seeds or a.confirm or a.sealed or a.cost or a.lr_sweep or a.lr_sealed or a.lr_cost or a.lr_confirm):
        from .tune_ecoli import Cohort
        co = Cohort()
        lead = pd.read_csv(LEAD_IN).set_index(["model", "against"])
        print(f"cohort {co.X.shape}, DEV {len(co.dev):,} guides, CONFIRM {len(co.conf):,}")
        print(f"the champion leads crisprHAL 2 by {float(lead.loc[('FACER default', 'crisprHAL 2'), 'lead_mean']):+.5f} "
              f"on the standard protocol; that is the headroom this module spends on cost")
        print(f"grid: {len(grid())} configurations ({len(grid(True))} with --quick)")
        return 0
    if a.calibrate:
        print("step 0: what one guide really costs")
        calibrate()
    if a.search:
        print("step 1: the grid on DEV folds")
        dev_search(a.quick, a.n_keep)
    if a.seeds:
        print("step 1b: the frontier of the saved grid, on three seeds")
        rescore_saved(a.n_keep)
    if a.confirm:
        print("\nstep 2: the frontier on the standard protocol, paired against crisprHAL 2")
        confirm(a.n_confirm)
    if a.sealed:
        print("\nstep 2b: the frontier on the sealed CONFIRM genes, paired against the champion")
        sealed()
    if a.cost:
        print("\nstep 3: measured cost")
        cost()
    if a.lr_sweep:
        print("step 4: the learning rate of the deployed tuned model, on the DEV folds")
        lr_sweep()
    if a.lr_sealed:
        print("\nstep 4b: the shortlist on the sealed CONFIRM genes, paired against the tuned model")
        lr_sealed(a.n_lr)
    if a.lr_cost:
        print("\nstep 4c: measured cost of the sealed arms")
        lr_cost()
    if a.lr_confirm:
        print("\nstep 4d: the chosen configuration on the 15 standard folds")
        lr_confirm()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
