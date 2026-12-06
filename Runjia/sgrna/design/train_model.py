"""Fit the shipped FACER models (tuned and light) on all 33,567 curated guides and save them with everything needed to score a new guide.

A model is the column selection (the top `nf` of the 6,517 base + flank columns by a throw-away boosted-tree ranking), the medians that fill missing values, and the
boosted trees (XGBoost), at seed 41. **Neither shipped model is one of the report's two measured configurations: both are cut for cost, and both have their
cost-bearing settings read back out of the search that chose them, so a shipped file cannot drift from its own justification.** The tuned model takes the tuned
configuration `d099x` (450 columns, depth 5) and moves only its learning rate, 0.0127 to 0.016, which lets 2,000 trees do the work of 4,000: twice the throughput
for a sealed-gene difference of -0.0010 [-0.0023, +0.0003] rho, an interval that contains zero (`tune_cheap_tuned_sealed.csv`, `EXTENSION_LOG.md` section 68).
The light model takes the frozen baseline (depth 4, 400 trees, lr 0.05, 300 columns) and moves three settings to 300 trees at depth 3 with lr 0.12, which it
replaced in `models/` for 1.51 times the throughput at -0.0010 [-0.0029, +0.0010] (`tune_cheap_sealed.csv`, section 67). Both are written to
`Runjia/models/` as `facer_<name>.ubj` (the trees) and `facer_<name>.json` (columns, medians, provenance).

    python -m sgrna.design.train_model                 # both
    python -m sgrna.design.train_model --model tuned

Run:
    ./run_ext.sh sgrna.design.train_model [--model tuned|light|both] [--threads 8]     # refits and overwrites the files in `Runjia/models/`

Flags:
    --model {tuned,light,both}   which shipped model to fit: `tuned` (configuration lr0.016/2000), `light` (configuration 300/d3/lr0.12/300) or both, in that order
                        (default both)
    --threads N         threads of the final XGBoost fit (`n_jobs`; default 8); the column ranking uses its own settings

Imported by: no module (`design_guide` reads the files it writes).

Provides: `train(which, threads=8, verbose=True)` fits one model (`which` is "tuned" or "light") and returns the path of its `.ubj` file; `settings(which)` the
    configuration it fits; constants SEED (41), TUNED and LIGHT (the two configurations' names in the searches), NAMES (shipped name to configuration) and PAPER
    (the accuracy quoted in the metadata).

Reads:   data/interim/expanded_X.npy, expanded_meta.json and features/a_flank_curated.csv (the 33,567 curated guides with family A); results/tune_configs.json
         (the two configurations the searches started from); results/tune_cheap_tuned_sealed.csv (the tuned model's learning rate and tree count) and
         results/tune_cheap_sealed.csv (the light model's three cost-bearing settings)
Writes:  models/facer_tuned.ubj and facer_tuned.json, models/facer_light.ubj and facer_light.json (under `Runjia/`; the trees, and the selected columns,
         medians, label quantiles and provenance)
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np

from .design_guide import MODELS, model_path

SEED = 41
TUNED = "lr0.016/2000"                       # the tuned configuration, as `tuning.tune_cheap` step 4 names it
LIGHT = "300/d3/lr0.12/300"                  # the light configuration, as `tuning.tune_cheap` step 1 names it
NAMES = {"tuned": TUNED, "light": LIGHT}
PAPER = {"tuned": "rho 0.7205 on the 1,204 genes no setting was chosen on, which those genes cannot tell from the 0.7215 of the tuned configuration d099x it is a cheaper cut of (difference -0.0010 [-0.0023, +0.0003]) at twice the scoring throughput; 0.7212 (sd 0.0083) in five-fold CV holding whole genes out, 15 folds, ahead of crisprHAL 2 by +0.0279 and of the frozen baseline by +0.0138 in all 15, and behind d099x there by -0.0024",
         "light": "rho 0.7062 on the 1,204 genes no setting was chosen on, which cannot be told from the 0.7073 of the default-settings configuration it replaced (difference -0.0010 [-0.0029, +0.0010]) at 1.51 times less scoring cost; 0.7074 (sd 0.0089) in five-fold CV holding whole genes out, 15 folds, ahead of crisprHAL 2 by +0.0140 in all 15"}


def settings(which: str) -> dict:
    """The settings of a shipped model, read from the search that chose them -- the learning-rate search for the tuned model, the cost-constrained grid for the light one."""
    import pandas as pd

    from ..common import OUT

    cfgs = json.loads((OUT / "tune_configs.json").read_text())
    if which == "tuned":
        r = pd.read_csv(OUT / "tune_cheap_tuned_sealed.csv").set_index("config").loc[NAMES[which]]
        return dict(cfgs["d099x"], n_estimators=int(r.n_estimators), learning_rate=float(r.learning_rate))
    r = pd.read_csv(OUT / "tune_cheap_sealed.csv").set_index("config").loc[NAMES[which]]
    return dict(cfgs["champion"], n_estimators=int(r.n_estimators), max_depth=int(r.max_depth),
                learning_rate=float(r.learning_rate), nf=int(r.n_columns))


def train(which: str, threads: int = 8, verbose: bool = True) -> Path:
    import xgboost as xgb

    from ..harness.curated import load_base, load_block
    from ..harness.run_ablation import _impute, make_selector
    from ..tuning import tune_ecoli as T

    cfg = settings(which)
    X, y, names, protos = load_base()
    A, an = load_block("a_flank", protos)
    XA = np.hstack([X, A])
    allnames = list(names) + list(an)
    t0 = time.time()
    Xi, _ = _impute(XA, XA[:1])
    sel = make_selector(SEED)
    sel.fit(Xi, y)
    top = np.argsort(sel.feature_importances_)[::-1][:int(cfg["nf"])]
    model = xgb.XGBRegressor(**dict(T.xgb_params(cfg, SEED), n_jobs=threads)).fit(Xi[:, top], y)
    med = np.nanmedian(XA[:, top], axis=0)
    med = np.where(np.isnan(med), 0.0, med)
    MODELS.mkdir(exist_ok=True)
    model.save_model(str(model_path(which, ".ubj")))
    meta = dict(model=which, settings=cfg, seed=SEED, n_train=int(len(y)), n_columns_offered=int(XA.shape[1]), columns=[allnames[i] for i in top], column_index=[int(i) for i in top],
                medians=[float(m) for m in med], label="cut.score: depletion of cells carrying the guide, higher = more cutting", label_quantiles={str(q): float(np.quantile(y, q / 100)) for q in (10, 25, 50, 75, 90)},
                trained_on="the 33,567 curated guides of the E. coli SpCas9 screen (Guo et al. 2018, curated by Browne et al. 2026), base columns + 348 flank columns",
                accuracy_in_the_paper=PAPER[which])
    model_path(which, ".json").write_text(json.dumps(meta))
    if verbose:
        print(f"  {which}: {len(top)} columns, {cfg['n_estimators']} trees, {time.time() - t0:.0f} s -> {model_path(which, '.ubj')}")
    return model_path(which, ".ubj")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--model", choices=("tuned", "light", "both"), default="both")
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args(argv)
    for w in (("tuned", "light") if a.model == "both" else (a.model,)):
        train(w, a.threads)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
