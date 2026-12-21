"""Fit the shipped FACER model on all 33,567 curated guides and save it with everything needed to score a new guide.

A model is the column selection (the top `nf` of the 6,517 base + flank columns by a throw-away boosted-tree ranking), the medians that fill missing values, and the
boosted trees (XGBoost), at seed 41. **`facer` is the published model, with nothing moved: the tuned configuration `d099x` (450 columns, 4,000 trees, depth 5,
learning rate 0.0127), so the file a user downloads is the model the report measures, fitted on every curated guide instead of out of fold.** Two other
configurations shipped here and were dropped: the cost cut `facer_light` (300 trees at depth 3, lr 0.12) between 6 and 7 December, for buying 1.51 times the
throughput for too little to keep a third file for (`EXTENSION_LOG.md` section 71), and the unsearched configuration `champion` (depth 4, 400 trees, lr 0.05,
300 columns) on 21 December, for being an intermediate nothing downstream of this folder had a use for (section 149). Both are still *configurations*: every
ablation is fitted under `champion`, and `cost.cost_repeats` still times it, fitting it here as it fits the other libraries. The settings are read back out of
the search that chose them, so a shipped file cannot drift from its own justification. The model is written to `Runjia/models/` as `facer.ubj` (the trees) with
`facer.json` beside it (columns, medians, provenance).

    python -m sgrna.design.train_model                 # both
    python -m sgrna.design.train_model

Run:
    ./run_ext.sh sgrna.design.train_model [--threads 8]      # refits and overwrites the two files in `Runjia/models/`

Flags:
    --threads N         threads of the final XGBoost fit (`n_jobs`; default 8); the column ranking uses its own settings

Imported by: no module (`design_guide` reads the files it writes).

Provides: `train(threads=8, verbose=True)` fits the model and returns the path of its `.ubj` file; `settings()` the configuration it fits; constants SEED (41),
    NAME (the configuration's name in `tune_configs.json`) and PAPER (the accuracy quoted in the metadata).

Reads:   data/interim/expanded_X.npy, expanded_meta.json and features/a_flank_curated.csv (the 33,567 curated guides with family A); results/tune_configs.json
         and tune_stage2.csv (both configurations and their tree counts)
Writes:  models/facer.ubj and facer.json (under `Runjia/`; the trees, and the selected columns, medians, label quantiles and provenance)
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np

from .design_guide import MODELS, model_path

SEED = 41
NAME = "d099x"                                         # the configuration's name in `results/tune_configs.json`
PAPER = "rho 0.7215 on the 1,204 genes no setting was chosen on (the headline figure); 0.7314 (sd 0.0065) in five-fold CV holding whole genes out, 15 folds, where its settings were chosen"


def settings() -> dict:
    """The shipped model's settings, read from the search that chose them: the stage-2 row of `d099x`."""
    from ..common import OUT
    from ..tuning import tune_ecoli as T

    cfgs = json.loads((OUT / "tune_configs.json").read_text())
    return dict(cfgs[NAME], n_estimators=int(T.selected().loc[NAME, "k"]))


def train(threads: int = 8, verbose: bool = True) -> Path:
    import xgboost as xgb

    from ..harness.curated import load_base, load_block
    from ..harness.run_ablation import _impute, top_columns
    from ..tuning import tune_ecoli as T

    cfg = settings()
    X, y, names, protos = load_base()
    A, an = load_block("a_flank", protos)
    XA = np.hstack([X, A])
    allnames = list(names) + list(an)
    t0 = time.time()
    Xi, _ = _impute(XA, XA[:1])
    top = top_columns(Xi, y, SEED, int(cfg["nf"]))
    model = xgb.XGBRegressor(**dict(T.xgb_params(cfg, SEED), n_jobs=threads)).fit(Xi[:, top], y)
    med = np.nanmedian(XA[:, top], axis=0)
    med = np.where(np.isnan(med), 0.0, med)
    MODELS.mkdir(exist_ok=True)
    model.save_model(str(model_path(".ubj")))
    meta = dict(model="facer", settings=cfg, seed=SEED, n_train=int(len(y)), n_columns_offered=int(XA.shape[1]), columns=[allnames[i] for i in top], column_index=[int(i) for i in top],
                medians=[float(m) for m in med], label="cut.score: depletion of cells carrying the guide, higher = more cutting", label_quantiles={str(q): float(np.quantile(y, q / 100)) for q in (10, 25, 50, 75, 90)},
                trained_on="the 33,567 curated guides of the E. coli SpCas9 screen (Guo et al. 2018, curated by Browne et al. 2026), base columns + 348 flank columns",
                accuracy_in_the_paper=PAPER)
    model_path(".json").write_text(json.dumps(meta))
    if verbose:
        print(f"  facer: {len(top)} columns, {cfg['n_estimators']} trees, {time.time() - t0:.0f} s -> {model_path('.ubj')}")
    return model_path(".ubj")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--threads", type=int, default=8)
    a = ap.parse_args(argv)
    train(a.threads)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
