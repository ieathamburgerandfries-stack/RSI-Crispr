"""Fit the two shipped FACER models on all 33,567 curated guides and save them with everything needed to score a new guide.

A model is the column selection (the top `nf` of the 6,517 base + flank columns by a throw-away boosted-tree ranking), the medians that fill missing values, and the
boosted trees (XGBoost), at seed 41. **`facer` is the published model, with nothing moved: the tuned configuration `d099x` (450 columns, 4,000 trees, depth 5,
learning rate 0.0127), so the file a user downloads is the model the report measures, fitted on every curated guide instead of out of fold.** The light model
takes the frozen baseline (depth 4, 400 trees, lr 0.05, 300 columns) and moves three settings to 300 trees at depth 3 with lr 0.12, which it replaced in `models/`
for 1.51 times the throughput at a sealed-gene difference of -0.0010 [-0.0029, +0.0010] rho, an interval that contains zero (`tune_cheap_sealed.csv`,
`EXTENSION_LOG.md` section 67). Each model's settings are read back out of the search that chose them, so a shipped file cannot drift from its own justification.
They are written to `Runjia/models/` as `facer.ubj` and `facer_light.ubj` (the trees) with `facer.json` and `facer_light.json` beside them (columns, medians,
provenance).

    python -m sgrna.design.train_model                 # both
    python -m sgrna.design.train_model --model facer

Run:
    ./run_ext.sh sgrna.design.train_model [--model facer|light|both] [--threads 8]     # refits and overwrites the files in `Runjia/models/`

Flags:
    --model {facer,light,both}   which shipped model to fit: `facer` (the tuned configuration d099x), `light` (configuration 300/d3/lr0.12/300) or both, in
                        that order (default both)
    --threads N         threads of the final XGBoost fit (`n_jobs`; default 8); the column ranking uses its own settings

Imported by: no module (`design_guide` reads the files it writes).

Provides: `train(which, threads=8, verbose=True)` fits one model (`which` is "facer" or "light") and returns the path of its `.ubj` file; `settings(which)` the
    configuration it fits; constants SEED (41), LIGHT (the light configuration's name in the search), NAMES (shipped name to configuration) and PAPER (the
    accuracy quoted in the metadata).

Reads:   data/interim/expanded_X.npy, expanded_meta.json and features/a_flank_curated.csv (the 33,567 curated guides with family A); results/tune_configs.json
         and tune_stage2.csv (the tuned configuration and its tree count); results/tune_cheap_sealed.csv (the light model's three cost-bearing settings)
Writes:  models/facer.ubj and facer.json, models/facer_light.ubj and facer_light.json (under `Runjia/`; the trees, and the selected columns,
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
LIGHT = "300/d3/lr0.12/300"                  # the light configuration, as `tuning.tune_cheap` step 1 names it
NAMES = {"facer": "d099x", "light": LIGHT}
PAPER = {"facer": "rho 0.7215 on the 1,204 genes no setting was chosen on (the headline figure); 0.7314 (sd 0.0065) in five-fold CV holding whole genes out, 15 folds, where its settings were chosen",
         "light": "rho 0.7062 on the 1,204 genes no setting was chosen on, which cannot be told from the 0.7073 of the default-settings configuration it replaced (difference -0.0010 [-0.0029, +0.0010]) at 1.51 times less scoring cost; 0.7074 (sd 0.0089) in five-fold CV holding whole genes out, 15 folds, ahead of crisprHAL 2 by +0.0140 in all 15"}


def settings(which: str) -> dict:
    """The settings of a shipped model, read from the search that chose them: stage 2 for the published model, the cost-constrained grid for the light one."""
    import pandas as pd

    from ..common import OUT
    from ..tuning import tune_ecoli as T

    cfgs = json.loads((OUT / "tune_configs.json").read_text())
    if which == "facer":
        return dict(cfgs["d099x"], n_estimators=int(T.selected().loc["d099x", "k"]))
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
    ap.add_argument("--model", choices=("facer", "light", "both"), default="both")
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args(argv)
    for w in (("facer", "light") if a.model == "both" else (a.model,)):
        train(w, a.threads)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
