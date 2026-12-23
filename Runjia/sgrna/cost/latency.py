"""Scoring latency of FACER against crisprHAL 2, on one thread, in the three forms it has been measured: the model alone (0.002 ms per guide for FACER's unsearched configuration against 1.32 ms for crisprHAL 2 at a batch of 100), end to end with featurisation, and over a stretch of chromosome the way a design tool scores it.

The repeated, quiet-session timings that the report quotes are `cost_repeats`; these parts are the single-pass benchmarks that came before it, kept because their result files are audited. Training cost is the wrong clock for a
guide-design tool (a user fits once and then scores every candidate guide for every target), and these parts measure the clock that matters. Models are fitted on random data of the real width and tree count, so
timings do not depend on what was learned; every library runs on one thread (XGBoost `n_jobs=1`, LightGBM `n_jobs=1`, CatBoost `thread_count=1`, TensorFlow intra- and inter-op threads 1, and the BLAS thread variables below).

  model        the model alone on random input of the right width, batches of 1, 100 and 10,000               -> cost_facer.csv       (--members adds the mixed ensemble)
  featurise    the 6,517 columns per guide, including the 1,000-nt flank windows, warm and on one thread       -> cost_featurise.csv
  e2e          featurisation + column selection + imputation + model, on the cohort's guides                  -> e2e_facer.csv
  locus        every NGG site of a stretch of chromosome through the per-locus precompute: the design path    -> e2e_facer_locus.csv
  design       the same stretch for the two shipped models, by both routes: the full block, and only their own columns -> e2e_facer_design.csv
               and where the full path's time goes, component by component                                             -> e2e_facer_design_parts.csv
  inference    one fit of the champion, then latency and throughput of scoring 1, 100 and 10,000 guides      -> inference_cost.csv    (the oldest of the three; FACER only, see below)
  hal-model    crisprHAL 2's shipped WT-SpCas9 network alone, TensorFlow, one thread                          -> cost_crisprhal.csv
  hal-e2e      crisprHAL 2 with its one-hot encoding of random 378-nt contexts, then the network              -> e2e_crisprhal.csv

    python -m sgrna.cost.latency --parts model featurise e2e locus --members d099x,...
    python -m sgrna.cost.latency --parts inference --reps 5
    .venv-crisprhal/bin/python sgrna/cost/latency.py --parts hal-model hal-e2e --hal <project root>      # the TensorFlow side runs as a script, under the other interpreter
    python -m sgrna.cost.latency --parts model --quick                                                   # one repeat, batches 1 and 100: a smoke test that writes the same columns

The two `hal-*` parts write to `<project root>/RSI-Crispr-fork/Runjia/results/` and import only numpy, pandas and TensorFlow; the other parts need the package. Timings move with machine load and cannot be reproduced to the
byte, so no `reproduce` case covers this module (`--quick` checks the code path and the columns, not the numbers). It replaced `cost_bench`, `e2e_bench` and `inference_cost`.

Report section: Part 5.

Run:
    ./run_ext.sh sgrna.cost.latency --parts model featurise e2e locus [--members d099x,...]     # the FACER parts, one thread, in one process
    ./run_ext.sh sgrna.cost.latency --parts inference [--reps 5]
        # the single-fit part (runs at the libraries' default thread counts when it is the only part)
    ./run_ext.sh sgrna.cost.latency --parts model --quick                                       # smoke test
    <project>/.venv-crisprhal/bin/python sgrna/cost/latency.py --parts hal-model hal-e2e --hal <project root>
        # the TensorFlow parts, as a script under the TensorFlow interpreter, from `Runjia/`

Flags:
    --parts PART [PART ...]   which measurements to run (required; choices model, featurise, e2e, locus, design, inference, hal-model, hal-e2e); what each computes and
                        which file it writes is in the table above; the parts run in the order given; the `hal-*` parts need the TensorFlow interpreter and
                        import nothing else of the package
    --arm LABEL=NAMES   one more named model for the model, e2e and locus parts, as a label and comma-separated member names, repeatable. Unlike `--members` it
                        names the arm, so a single-library model can be measured beside the others instead of being labelled "mixed ensemble" -- which is how
                        the LightGBM and CatBoost finalists get their own cost rows. The library comes from `mix_finalists.csv`'s `kind`, so a LightGBM member
                        is timed as LightGBM, at its own tree count and column width.
    --members NAMES     comma-separated finalists of the mixed ensemble, configuration names from `results/tune_configs.json` or `results/mix_finalists.csv`
                        (default none); adds a fourth model, "mixed ensemble", to the model, e2e and locus parts, next to "original champion" (champion), "tuned
                        XGBoost (d099x)" and "XGBoost average of 5" (d099x, d077x, d021x, d080x, d000x)
    --hal ROOT          the project root (the folder that holds `external_data/` and `RSI-Crispr-fork/`), needed by hal-model and hal-e2e, which read
                        `<ROOT>/external_data/crisprHAL` and write into `<ROOT>/RSI-Crispr-fork/Runjia/results/` (default empty: those parts stop with an error)
    --reps N            repeats of the inference part (default 5); the other parts use fixed repeat counts
    --quick             one repeat per measurement, batches 1 and 100 only (not 10,000), the two narrower loci (1,000 nt and 100,000 nt), 30 guides for
                        featurise and scoring of 1 and 100 guides for inference: a smoke test that writes the same columns as the full run (default: off)

Environment: the module sets OMP_NUM_THREADS, OPENBLAS_NUM_THREADS, VECLIB_MAXIMUM_THREADS and MKL_NUM_THREADS to 1 before numpy loads, except when `inference`
    is the only part named on the command line; the `hal-*` parts set TF_CPP_MIN_LOG_LEVEL to 3; the output folder is `EXT_OUT` as everywhere (through
    `cost.OUT`, the package's one definition, which this module took from `common.OUT` until 18 December -- the same place under
    `run_ext.sh`, a different one without it: `common.OUT` falls back to the main project's results/, `cost.OUT` to the fork's).

Imported by: cost.cost_repeats (`_make_models`: the FACER models fitted on random data of the real width and tree count; `e2e_runner`: the call that scores guides from raw sequence; `raw_times`: the timing loop).

Reads:   results/tune_configs.json, tune_stage2.csv and mix_finalists.csv (the configurations and tree counts; mix_finalists.csv is optional for `model`);
         data/interim/curated_guide_index.csv (featurise, e2e); data/interim/qct_lookup_tables.json and v_column_mapping.json (featurise, e2e, locus);
         data/reference/NC_000913.2.fasta (locus); data/interim/expanded_X.npy, expanded_meta.json and features/a_flank_curated.csv (featurise, inference);
         external_data/crisprHAL/models/WT-SPCAS9.keras (hal-*)
Writes:  results/cost_facer.csv, cost_featurise.csv, e2e_facer.csv, e2e_facer_locus.csv, e2e_facer_design.csv, e2e_facer_design_parts.csv, inference_cost.csv (one per part, as in the table); the `hal-*`
         parts write cost_crisprhal.csv and e2e_crisprhal.csv to `<ROOT>/RSI-Crispr-fork/Runjia/results/`
"""
import os
import sys

# The end-to-end and model timings run on one thread for every library. The variables must be set before numpy loads, which is why they are set here: for every part except the single-fit `inference`
# (whose fit time is a different measurement, at the library's default threads), and whenever the module is imported by another one (`cost_repeats` imports `_make_models` and has always run this way).
if not (__name__ == "__main__" and {a for a in sys.argv[1:] if not a.startswith("-") and a in {"model", "featurise", "e2e", "locus", "design", "inference", "hal-model", "hal-e2e"}} == {"inference"}):
    for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[_v] = "1"

import argparse
import json
import time

from pathlib import Path

import numpy as np
import pandas as pd

QUICK = False
RUNJIA = Path(__file__).resolve().parents[2]          # `Runjia/`, which holds `models/` -- the fitted artefacts `real_models` loads


def _batches():
    return (1, 100) if QUICK else (1, 100, 10000)


def _reps(full: int) -> int:
    return 1 if QUICK else full


def raw_times(fn, reps):
    """Seconds taken by each of `reps` calls of `fn`, in order (no warm-up call: the caller makes it). Also used by `cost_repeats`."""
    ts = []
    for _ in range(reps):
        t = time.perf_counter(); fn(); ts.append(time.perf_counter() - t)
    return ts


def _time(fn, reps):
    return float(np.median(raw_times(fn, reps))) * 1000.0


def e2e_runner(sub, vm, tables, fns):
    """A call that scores the guides of `sub` from the raw 20-mer and flanks, as the design path does: the array featurisers, the two blocks joined, then every model of `fns`. Also used by `cost_repeats`."""
    from ..build import a_flank_fast as AF
    from ..build import base_fast as BF

    def run():
        Mb, _ = BF.matrix_fast(sub["protospacer"].tolist(), vm, tables)
        Ma, _ = AF.build_matrix(sub, tables)
        X = np.hstack([Mb, Ma.astype(np.float32)])
        return [f(X) for f in fns]
    return run


# ---------------------------------------------------------------------------------------------------------------- the model alone
EXTRA_ARMS: list[str] = []          # filled from --arm before the parts run


def _registry():
    """(selected tree counts, configurations, blend finalists or None, a fresh default_rng(0)) -- the prologue both
    `model_side` and `_make_models` opened with, line for line."""
    from . import OUT                # the cost package's one output folder (section 127), not `common.OUT`: the two differ when EXT_OUT is unset
    from ..tuning import mix_ecoli as M
    from ..tuning import tune_ecoli as T

    f = OUT / "mix_finalists.csv"
    return (T.selected(), {**json.loads((OUT / "tune_configs.json").read_text()), **M.all_cfgs()},
            pd.read_csv(f).set_index("name") if f.exists() else None, np.random.default_rng(0))


def _surrogate(name, sel, cfgs, fin, rng, scatter: bool, return_model: bool = False):
    """One model of the deployed kind, tree count and width, fitted on random data: (predict fn, nf, kind, k).

    `model_side` and `_make_models` each held a `make(name)` closure doing exactly this. They differed in two things,
    which are now the `scatter` argument: whether the scorer gathers its columns from the full 6,517 and fills NaNs with
    stored medians (the deployed path) or reads a prefix of them, and whether the column positions and medians are drawn
    at all. The draw order is unchanged, so the surrogates are the same models as before.
    """
    from ..tuning import tune_ecoli as T

    # `member_specs` is the one place that resolves a name to (library, tree count): the blend finalists from
    # mix_finalists.csv, the XGBoost draws from tune_ecoli.selected, and any other search draw through draw_k. This
    # function used to re-derive it and got it wrong -- it called every non-finalist name XGBoost, so a search draw
    # that is not a blend member raised KeyError instead of being timed as its own library. Going through member_specs
    # also means a cost number and an accuracy number for the same name describe the same model.
    from ..compare.vs_crisprhal import member_specs
    kind, _, k, cfg = member_specs([name])[0]
    cfg = dict(cfg, n_estimators=k)
    nf = int(cfg.get("nf", 0)) or 6517
    cols = med = None
    if scatter:
        cols = np.sort(rng.choice(6517, nf, replace=False)); med = rng.standard_normal(nf).astype(np.float32)
    Xf = rng.standard_normal((3000, nf)).astype(np.float32); yf = rng.standard_normal(3000)
    if kind == "xgb":
        import xgboost as xgb
        m = xgb.XGBRegressor(**dict(T.xgb_params(cfg, 0), n_jobs=1)).fit(Xf, yf)
    elif kind == "lgb":
        import lightgbm as lgb
        m = lgb.LGBMRegressor(n_estimators=k, learning_rate=cfg["learning_rate"], num_leaves=int(cfg["num_leaves"]), max_depth=int(cfg["max_depth"]),
                              n_jobs=1, verbose=-1).fit(Xf, yf)
    elif kind == "cat":
        from catboost import CatBoostRegressor
        m = CatBoostRegressor(iterations=k, learning_rate=cfg["learning_rate"], depth=int(cfg["depth"]), thread_count=1, verbose=0).fit(Xf, yf)
    else:
        return None, nf, kind, k
    if return_model:                 # `cost.coldstart` saves the estimator itself, to time loading it in a fresh process
        return None, nf, kind, k, m
    if scatter:
        def fn(X):
            B = X[:, cols]
            return m.predict(np.where(np.isnan(B), med, B))
    else:
        def fn(X):
            return m.predict(X[:, :nf])
    return fn, nf, kind, k


def _arm_sets(mix_names):
    """{label: member names} for the model, e2e and locus parts: the three standing arms, then `--arm`, then the blend.

    `model_side` and `main` each held this dict as a literal, so a new arm had to be added twice and `--arm` would have
    reached the model part and silently not the other two.
    """
    sets = {"original champion": ["champion"], "tuned XGBoost (d099x)": ["d099x"],
            "XGBoost average of 5": ["d099x", "d077x", "d021x", "d080x", "d000x"]}
    for spec in EXTRA_ARMS:                      # LABEL=a,b -- a named arm, so it is not labelled "mixed ensemble"
        label, _, names = spec.partition("=")
        if not label or not names:
            raise SystemExit(f"--arm wants LABEL=NAMES, got {spec!r}")
        sets[label] = [n for n in names.split(",") if n]
    if mix_names:
        sets["mixed ensemble"] = list(mix_names)
    return sets


def model_side(mix_names):
    sel, cfgs, fin, rng = _registry()
    rows = []

    sets = _arm_sets(mix_names)
    for lab, names in sets.items():
        fns = [_surrogate(n, sel, cfgs, fin, rng, scatter=False) for n in names]
        fns = [f for f in fns if f[0] is not None]
        for b in _batches():
            X = rng.standard_normal((b, 6517)).astype(np.float32)
            reps = _reps(200 if b == 1 else (20 if b == 100 else 3))
            ms = _time(lambda: [f[0](X) for f in fns], reps)
            rows.append(dict(model=lab, batch=b, latency_ms=ms, per_guide_ms=ms / b, n_members=len(fns),
                             total_trees=int(sum(f[3] for f in fns if f[2] != "et"))))
            print(f"  {lab:26s} batch {b:6d}: {ms:9.2f} ms", flush=True)
    return rows


def featurise_side(n=300):
    """Warm, one-thread cost of the 6,517 columns per guide (tables preloaded, 5 guides first to warm caches)."""
    from sgrna import config
    from sgrna.build import featurise, qct
    from sgrna.features import a_flank
    from sgrna.harness.curated import load_base
    n = 30 if QUICK else n
    _, _, _, protos = load_base()
    idx = pd.read_csv(config.INTERIM / "curated_guide_index.csv").set_index("sgRNAID")
    tables, vm = qct.load_tables(), featurise.load_v_mapping()
    P = list(protos[:n]); sub = idx.reindex(P).reset_index().rename(columns={"index": "sgRNAID"}); sub["located"] = True
    featurise.matrix(P[:5], v_mapping=vm, tables=tables, verbose=False); a_flank.build(sub.iloc[:5], tables=tables)
    t = time.perf_counter(); featurise.matrix(P, v_mapping=vm, tables=tables, verbose=False); b = time.perf_counter() - t
    t = time.perf_counter(); a_flank.build(sub, tables=tables); a = time.perf_counter() - t
    return [dict(part="base (6,169 columns from the 20-mer)", n_guides=n, per_guide_ms=b / n * 1000),
            dict(part="family A (348 columns from the 1,000-nt flank windows)", n_guides=n, per_guide_ms=a / n * 1000),
            dict(part="total", n_guides=n, per_guide_ms=(a + b) / n * 1000)]


# ---------------------------------------------------------------------------------------------------------------- end to end
def _make_models(sets):
    """One callable per model, fitted on random data of the real width and tree count (imported by `cost_repeats`)."""
    sel, cfgs, fin, rng = _registry()

    return {lab: [_surrogate(n, sel, cfgs, fin, rng, scatter=True)[0] for n in names] for lab, names in sets.items()}


#   configuration -> (artefact tag, library, suffix) in `Runjia/models/`. `facer` is the released model; the other three are
#   minted by `cost.mint` on the same 33,567 guides, so that each one's size, scoring rate and cold start read off one file.
SHIPPED = {"d099x": ("facer", "xgb", ".ubj"),
           "lgb045x": ("lgb045x", "lgb", ".txt"),
           "cat167x": ("cat167x", "cat", ".cbm"),
           "d099x-pf2000": ("d099x-pf2000", "xgb", ".ubj")}


def load_shipped(kind: str, path):
    """The artefact, loaded by its own library and set to score on one thread, as every cost measurement scores."""
    if kind == "xgb":
        import xgboost as xgb
        m = xgb.XGBRegressor(); m.load_model(str(path)); m.set_params(n_jobs=1)
        return m, None
    if kind == "lgb":
        import lightgbm as lgb
        b = lgb.Booster(model_file=str(path)); b.params["num_threads"] = 1
        return b, (lambda A: b.predict(A, num_threads=1))
    from catboost import CatBoostRegressor
    m = CatBoostRegressor(); m.load_model(str(path))            # a fitted model cannot be reparameterised: ask at predict time
    return m, (lambda A: m.predict(A, thread_count=1))
PREFILTERED = {"d099x-pf2000": ("d099x", 2000)}         # scoring label -> (configuration, variance pre-filter width); see `prefiltered_model`


def _curated_matrix():
    """The 6,517 curated columns and their labels, in the order the featurisers build them (what `cost_repeats.fit` trains on)."""
    from ..harness.curated import load_base, load_block
    X, y, _, protos = load_base()
    A, _ = load_block("a_flank", protos)
    return np.hstack([X, A]).astype(np.float32), y


def _scorer(m, cols, med, predict=None):
    """The deployed scorer: gather the model's own columns out of the 6,517, fill what the featurisers left missing with the stored medians."""
    f = predict or m.predict

    def fn(X):
        B = X[:, cols]
        return f(np.where(np.isnan(B), med, B))
    return fn


def prefiltered_model(member: str, pf: int, verbose: bool = True):
    """The configuration refitted on the columns the label-free variance pre-filter leaves, on fold 1's training rows.

    `--prefilter` is a `fit`-only flag, so until now the pre-filtered model had a training time and a file size and no
    scoring figures at all: Table 12 carried its parent's inference and cold-start cells in their place. This rebuilds
    the object `cost.model_size.facer --prefilter` sizes -- the same split, seed, ranker and parameters, line for line --
    so that every cell of that row describes one model. The caller prints the bytes against `model_size.csv`, where a
    disagreement means one of the two recipes has drifted.
    """
    import xgboost as xgb
    from sklearn.model_selection import KFold

    from ..compare.vs_crisprhal import member_specs
    from ..harness.curated import load_base, load_block
    from ..harness.run_ablation import _impute, top_columns
    from ..tuning import tune_ecoli as T

    kind, _, k, cfg = member_specs([member])[0]
    if kind != "xgb":
        raise ValueError(f"prefiltered_model: {member} is {kind!r}; only xgb is built this way")
    X, y, _, protos = load_base()
    A, _ = load_block("a_flank", protos)
    X = np.hstack([X, A]).astype(np.float32)
    tr, _ = next(iter(KFold(5, shuffle=True, random_state=41).split(np.arange(len(y)))))
    Xtr, ytr = X[tr], y[tr]
    Atr, _ = _impute(Xtr, Xtr[:1])                      # the ranker sees the imputed training block, as in model_size
    top = top_columns(Atr, ytr, 41, 900, prefilter=pf)
    cfg = dict(cfg, n_estimators=k)
    cols = np.asarray(top[: int(cfg["nf"])])
    Xa, _ = _impute(Xtr[:, cols], Xtr[:1, cols])
    med = np.nanmedian(Xtr[:, cols], axis=0)            # the scorer's fill values: the same medians `_impute` just used
    med = np.where(np.isnan(med), 0.0, med).astype(np.float32)
    t0 = time.perf_counter()
    m = xgb.XGBRegressor(**T.xgb_params(cfg, 41)).fit(Xa, T._target(ytr, cfg["target"]))
    m.set_params(n_jobs=1)
    if verbose:
        print(f"  {member} on the var{pf} selector: {m.get_booster().num_boosted_rounds():,} trees, {len(cols)} columns, "
              f"fitted on {len(tr):,} guides in {time.perf_counter() - t0:.0f} s", flush=True)
    return m, cols, med


def real_models(sets, verbose: bool = True):
    """One callable per model, from a real estimator fitted on the real curated guides -- the counterpart of `_make_models`.

    `_make_models` fits every configuration on 3,000 rows of Gaussian noise. That gives a model of the right library, tree count, depth and
    width, but not of the right *shape*: a boosted tree's prediction cost is the work of walking its trees, and trees grown on noise are not
    the trees that ship. Against crisprHAL 2, whose timing has always used the real shipped weights, that made the two halves of the
    comparison different kinds of object (section 144). This builds the real thing on both sides.

The published model is loaded from `models/facer.ubj` -- the artefact `design.design_guide` scores with, fitted on all
    33,567 curated guides. Every other configuration ships no artefact, so it is fitted here on the same guides and the same selected columns
    (`d099x`, `lgb045x` and `cat167x` are all nf 450, the tuned FACER's own column set, so those three differ only in library and tree count),
    seed 41, with `tuning.mix_ecoli.fit_predict`'s parameters line for line. Until 21 December the unsearched `champion` was loaded from
    `models/facer_default.ubj` as well; that artefact no longer ships (section 149), so it is fitted here like the rest. Fitting costs about a minute and is
    deterministic. The scorer is the deployed one for every model: the stored column positions and medians, not drawn ones.
    """
    import json as _json
    from ..compare.vs_crisprhal import member_specs

    names = [n for ns in sets.values() for n in ns]
    need_fit = [n for n in names if n not in SHIPPED and n not in PREFILTERED]
    X = y = None
    if need_fit:
        t0 = time.perf_counter()
        X, y = _curated_matrix()
        if verbose:
            print(f"  real curated matrix {X.shape[0]:,} x {X.shape[1]:,} in {time.perf_counter() - t0:.0f} s", flush=True)

    built = {}
    for name in dict.fromkeys(names):
        if name in SHIPPED:
            tag, kind, ext = SHIPPED[name]
            art = RUNJIA / "models" / f"{tag}{ext}"
            if not art.exists():
                raise SystemExit(f"{name}: {art} is missing; mint it first with `./run_ext.sh sgrna.cost.mint --only {tag}`")
            meta = _json.loads((RUNJIA / "models" / f"{tag}.json").read_text())
            m, predict = load_shipped(kind, art)
            cols, med = np.asarray(meta["column_index"]), np.asarray(meta["medians"], dtype=np.float32)
            want = int(meta.get("settings", {}).get("nf", 0)) or len(cols)
            assert len(cols) == want, f"{name}: shipped width {len(cols)} is not the artefact's own {want}"
            built[name] = _scorer(m, cols, med, predict=predict)
            if verbose:
                print(f"  {name:13s} shipped models/{tag}{ext}: {len(cols)} columns, "
                      f"fitted on {int(meta.get('n_train', 0)):,} guides", flush=True)
            continue
        if name in PREFILTERED:                                  # only until `cost.mint` has written its artefact
            m, cols, med = prefiltered_model(*PREFILTERED[name], verbose=verbose)
            built[name] = _scorer(m, cols, med)
            continue
        kind, _, k, cfg = member_specs([name])[0]
        nf = int(cfg["nf"])
        meta = _json.loads((RUNJIA / "models" / "facer.json").read_text())        # nf 450 is the tuned model's own selection
        assert nf == len(meta["column_index"]), f"{name}: nf {nf} is not the stored selection's {len(meta['column_index'])}"
        cols, med = np.asarray(meta["column_index"]), np.asarray(meta["medians"], dtype=np.float32)
        B = X[:, cols]
        Xf = np.where(np.isnan(B), med, B)
        t0 = time.perf_counter()
        if kind == "lgb":
            import lightgbm as lgb
            m = lgb.LGBMRegressor(n_estimators=int(k), learning_rate=cfg["learning_rate"], num_leaves=int(cfg["num_leaves"]),
                                  min_child_samples=int(cfg["min_child_samples"]), colsample_bytree=cfg["feature_fraction"],
                                  subsample=cfg["bagging_fraction"], subsample_freq=1, reg_lambda=cfg["lambda_l2"],
                                  reg_alpha=cfg["lambda_l1"], max_depth=int(cfg["max_depth"]), random_state=41, n_jobs=1,
                                  verbose=-1).fit(Xf, y)
            built[name] = _scorer(m, cols, med)
        elif kind == "cat":
            from catboost import CatBoostRegressor
            m = CatBoostRegressor(iterations=int(k), learning_rate=cfg["learning_rate"], depth=int(cfg["depth"]),
                                  l2_leaf_reg=cfg["l2_leaf_reg"], rsm=cfg["rsm"], bootstrap_type="Bernoulli", subsample=cfg["subsample"],
                                  border_count=int(cfg["border_count"]), thread_count=1, verbose=0, random_seed=41).fit(Xf, y)
            built[name] = _scorer(m, cols, med)
        else:
            raise ValueError(f"{name}: no shipped model and no real fit for kind {kind!r}")
        if verbose:
            print(f"  {name:10s} fitted on {len(y):,} real guides: {k:,} trees, {nf} columns, {time.perf_counter() - t0:.0f} s", flush=True)
    return {lab: [built[n] for n in ns] for lab, ns in sets.items()}


def e2e_side(sets):
    from sgrna import config
    from sgrna.build import featurise, qct
    idx = pd.read_csv(config.INTERIM / "curated_guide_index.csv"); idx["located"] = idx["located"].astype(bool)
    tables, vm = qct.load_tables(), featurise.load_v_mapping()
    models = _make_models(sets)

    rows = []
    for lab, fns in models.items():
        for b in _batches():
            run = e2e_runner(idx.iloc[:b].copy(), vm, tables, fns)
            run()
            ms = _time(run, _reps(200 if b == 1 else (20 if b == 100 else 3)))
            rows.append(dict(model=lab, batch=b, ms_per_call=ms, ms_per_guide=ms / b))
            print(f"  {lab:26s} batch {b:6d}: {ms:9.2f} ms  ({ms / b:.4f} ms/guide)", flush=True)
    return rows


def locus_side(sets, widths=(1_000, 100_000, 1_000_000), start=1_000_000):
    """Score every NGG site in a stretch of chromosome, through the per-locus precompute: the design path, end to end."""
    from sgrna.build import featurise, qct
    from ..build import base_fast as BF
    from ..build import flank_locus as FL
    widths = widths[:2] if QUICK else widths
    tables, vm = qct.load_tables(), featurise.load_v_mapping()
    codes = FL.genome_codes()
    models = _make_models(sets)

    rows = []
    for lab, fns in models.items():
        for width in widths:
            l0, sg = FL.ngg_sites(codes, start, start + width)
            plus = sg > 0
            n = len(l0)

            def run():
                Mb, _ = BF.matrix_fast(None, vm, tables, codes=FL.protospacer_codes(codes, l0, plus))
                Ma, _ = FL.build_matrix(l0, sg, codes, tables)
                X = np.hstack([Mb, Ma.astype(np.float32)])
                return [f(X) for f in fns]
            run()
            ms = _time(run, _reps(10 if n < 5_000 else (3 if n < 50_000 else 1)))
            rows.append(dict(model=lab, width_nt=width, n_guides=n, ms_per_call=ms, ms_per_guide=ms / n))
            print(f"  {lab:26s} {width:>9,} nt, {n:6,} sites: {ms:9.2f} ms  ({ms / n:.4f} ms/guide)", flush=True)
    return rows



def design_side(widths=(1_000, 100_000, 1_000_000), start=1_000_000):
    """The shipped model over a stretch of chromosome, by both routes: the full 6,517-column block, and only its own columns.

    `locus_side` times models fitted on random data with a random column set, which is right for the model's own clock but understates
    what restricting the featuriser is worth: a random 300 of 6,517 touches almost every k-mer unit and summary series, where a fitted
    model's columns are concentrated. This part loads `models/facer` and runs its real column set through
    `Facer.predict_at_sites` (only its own columns) and through `Facer.predict_features` on the full block (the route the design path
    took before), asserting that the two give identical scores before timing either.
    """
    from sgrna.build import featurise, qct

    from ..build import base_fast as BF
    from ..build import flank_locus as FL
    from ..design.design_guide import Facer
    widths = widths[:2] if QUICK else widths
    tables, vm = qct.load_tables(), featurise.load_v_mapping()
    codes = FL.genome_codes()
    rows = []
    for lab in ("facer",):
        f = Facer()
        for width in widths:
            l0, sg = FL.ngg_sites(codes, start, start + width)
            plus = sg > 0
            n = len(l0)

            def full(l0=l0, sg=sg, plus=plus, f=f):
                Mb, _ = BF.matrix_fast(None, vm, tables, codes=FL.protospacer_codes(codes, l0, plus))
                Ma, _ = FL.build_matrix(l0, sg, codes, tables)
                return f.predict_features(np.hstack([Mb, Ma.astype(np.float32)]))

            def restricted(l0=l0, sg=sg, f=f):
                return f.predict_at_sites(codes, l0, sg)

            d = float(np.max(np.abs(full() - restricted())))
            assert d == 0.0, f"{lab} at {width} nt: the two routes differ by {d}"
            reps = _reps(10 if n < 5_000 else (3 if n < 50_000 else 1))
            ms_full, ms_res = _time(full, reps), _time(restricted, reps)
            rows.append(dict(model=lab, width_nt=width, n_guides=n, n_columns=len(f.index),
                             full_ms_per_guide=ms_full / n, restricted_ms_per_guide=ms_res / n,
                             speedup=ms_full / ms_res, identical=True))
            print(f"  {lab:11s} {width:>9,} nt, {n:6,} sites: full {ms_full / n:.4f} -> restricted {ms_res / n:.4f} ms/guide "
                  f"({ms_full / ms_res:.2f}x, scores identical)", flush=True)
    return rows


def design_parts(width=100_000, start=1_000_000):
    """Where the full design path's time goes, component by component, for each shipped model: the breakdown that says the model is not the cost."""
    from sgrna.build import featurise, qct

    from ..build import base_fast as BF
    from ..build import flank_locus as FL
    from ..design.design_guide import Facer
    tables, vm = qct.load_tables(), featurise.load_v_mapping()
    codes = FL.genome_codes()
    l0, sg = FL.ngg_sites(codes, start, start + width)
    plus = sg > 0
    n = len(l0)
    rows = []
    for mlab in ("facer",):
        f = Facer()
        pc = FL.protospacer_codes(codes, l0, plus)
        Mb, _ = BF.matrix_fast(None, vm, tables, codes=pc)
        Ma, _ = FL.build_matrix(l0, sg, codes, tables)
        X = np.hstack([Mb, Ma.astype(np.float32)])
        Xs = np.array(X[:, f.index], dtype=np.float32)
        r, c = np.where(np.isnan(Xs))
        Xs[r, c] = f.median[c]

        def subset(X=X, f=f):
            Y = np.array(X[:, f.index], dtype=np.float32)
            rr, cc = np.where(np.isnan(Y))
            Y[rr, cc] = f.median[cc]
            return Y
        parts = (("protospacer codes", lambda: FL.protospacer_codes(codes, l0, plus)),
                 ("base featuriser, 6,169 columns", lambda: BF.matrix_fast(None, vm, tables, codes=pc)),
                 ("family A, 348 columns", lambda: FL.build_matrix(l0, sg, codes, tables)),
                 ("join the two blocks", lambda: np.hstack([Mb, Ma.astype(np.float32)])),
                 ("column subset and imputation", subset),
                 ("model prediction", lambda: f.model.predict(Xs)))
        ms = {lab: _time(fn, _reps(3)) for lab, fn in parts}
        tot = sum(ms.values())
        for lab, v in ms.items():
            rows.append(dict(model=mlab, width_nt=width, n_guides=n,
                             part=lab, ms=v, ms_per_guide=v / n, share_of_total=v / tot))
            print(f"  {mlab:11s} {lab:32s} {v:8.2f} ms  {100 * v / tot:5.1f}%", flush=True)
    return rows


# ---------------------------------------------------------------------------------------------------------------- the first benchmark: one fit, then latency, throughput, cold start
def inference_side(n_score=(1, 100, 10_000), reps: int = 5, seed: int = 41, verbose: bool = True):
    """Fit the champion once; time scoring 1, 100 and 10,000 guides. A boosted ensemble's forward cost is one root-to-leaf walk per tree (n_trees x depth comparisons), not the same unit of work as a dense network's FLOPs."""
    import xgboost as xgb

    from .. import config
    from ..harness.curated import load_base, load_block
    from ..harness.run_ablation import _impute, champion_params, top_columns

    X, y, names, protos = load_base()
    A, _ = load_block("a_flank", protos)
    X = np.hstack([X, A]).astype(np.float32)

    tr = np.arange(len(X))
    Xi, _ = _impute(X[tr], X[:1])
    top = top_columns(Xi, y, seed, config.N_FEATURES)
    m = xgb.XGBRegressor(**champion_params(seed))
    t0 = time.perf_counter()
    m.fit(Xi[:, top], y)
    fit_s = time.perf_counter() - t0
    booster = m.get_booster()
    n_trees = len(booster.get_dump())

    rows = []
    for n in (n_score[:2] if QUICK else n_score):
        batch = np.ascontiguousarray(Xi[:n, top])
        m.predict(batch)                       # warm the cache
        ts = []
        for _ in range(_reps(reps)):
            t0 = time.perf_counter()
            m.predict(batch)
            ts.append(time.perf_counter() - t0)
        med = float(np.median(ts))
        rows.append(dict(model="FACER champion", n_guides=n, n_columns=len(top), n_trees=n_trees, latency_s=med, guides_per_s=n / med if med else np.nan,
                         fit_seconds=fit_s))
        if verbose:
            print(f"  score {n:>7,} guides: {med * 1e3:9.2f} ms  {n / med:12,.0f} guides/s", flush=True)
    out = pd.DataFrame(rows)
    if verbose:
        ours = out[out.model.str.startswith("FACER")].iloc[-1]
        theirs = out[out.model.str.startswith("crisprHAL")]
        print(f"\n  one fit took {fit_s:.1f} s; scoring runs at {ours.guides_per_s:,.0f} guides/s")
        if len(theirs):
            t = theirs.iloc[-1]
            print(f"  against {t.guides_per_s:,.0f} guides/s for crisprHAL 2 on the same CPU, a factor of {ours.guides_per_s / t.guides_per_s:,.0f} on throughput")
            print(f"  and {t.cold_start_s:.1f} s of cold start before its first prediction, against a fraction of a second for ours")
        print("  these numbers move with machine load; the gap does not")
        print(f"  comparison of work per guide: {n_trees} trees x depth 4 = {n_trees * 4:,} comparisons against a dense network's forward pass")
    return out


# ---------------------------------------------------------------------------------------------------------------- crisprHAL 2 (run as a script under the TensorFlow interpreter)
def hal_model_side(root):
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    import tensorflow as tf
    tf.config.threading.set_intra_op_parallelism_threads(1); tf.config.threading.set_inter_op_parallelism_threads(1)
    import keras
    os.chdir(os.path.join(root, "external_data", "crisprHAL"))
    model = keras.models.load_model("models/WT-SPCAS9.keras", compile=False)
    rows = []
    for b in _batches():
        X = np.random.default_rng(0).integers(0, 2, (b, 378, 4)).astype(np.float32)
        model.predict(X[:1], verbose=0)
        reps = _reps(30 if b == 1 else (8 if b == 100 else 2))
        ms = _time(lambda: model.predict(X, batch_size=min(b, 256), verbose=0), reps)
        rows.append(dict(model="crisprHAL 2 (shipped WT-SPCAS9, TensorFlow, one thread)", batch=b, latency_ms=ms, per_guide_ms=ms / b, n_members=1, total_trees=0))
        print(rows[-1], flush=True)
    return rows


def hal_e2e_side(root):
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    import tensorflow as tf
    tf.config.threading.set_intra_op_parallelism_threads(1); tf.config.threading.set_inter_op_parallelism_threads(1)
    import keras
    hal = os.path.join(root, "external_data", "crisprHAL")
    sys.path.insert(0, hal); os.chdir(hal)
    from processing import processing
    proc = processing()
    model = keras.models.load_model("models/WT-SPCAS9.keras", compile=False)
    rng = np.random.default_rng(0)
    rows = []
    for b in _batches():
        ctx = ["".join(rng.choice(list("ACGT"), 378)) for _ in range(b)]
        model.predict(proc.onehotencode(ctx[:1]), verbose=0)
        enc = _time(lambda: proc.onehotencode(ctx), _reps(30 if b == 1 else (5 if b == 100 else 1)))
        X = proc.onehotencode(ctx)
        mod = _time(lambda: model.predict(X, batch_size=min(b, 256), verbose=0), _reps(30 if b == 1 else (8 if b == 100 else 2)))
        rows.append(dict(model="crisprHAL 2 (encode + model)", batch=b, ms_per_call=enc + mod, ms_per_guide=(enc + mod) / b, encode_ms=enc, model_ms=mod))
        print(rows[-1], flush=True)
    return rows


PARTS = ("model", "featurise", "e2e", "locus", "design", "inference", "hal-model", "hal-e2e")


def main(argv=None) -> int:
    global QUICK
    ap = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    ap.add_argument("--parts", nargs="+", choices=PARTS, required=True)
    ap.add_argument("--members", default="", help="the finalists of the mixed ensemble, comma-separated (model, e2e, locus)")
    ap.add_argument("--arm", action="append", default=[], help="one more named arm: LABEL=a,b (repeatable; model, e2e, locus)")
    ap.add_argument("--hal", default="", help="the project root, for the hal-* parts (TensorFlow environment)")
    ap.add_argument("--reps", type=int, default=5, help="repeats of the inference part")
    ap.add_argument("--quick", action="store_true", help="one repeat, batches 1 and 100, narrower loci: a smoke test that writes the same columns")
    a = ap.parse_args(argv)
    EXTRA_ARMS[:] = a.arm                    # --arm LABEL=a,b, read by model_side and the e2e/locus parts
    QUICK = a.quick
    mix = [m for m in a.members.split(",") if m]
    sets = _arm_sets(mix)
    for part in a.parts:
        if part.startswith("hal-"):
            if not a.hal:
                ap.error(f"--hal <project root> is needed for {part}")
            name, rows = (("cost_crisprhal.csv", hal_model_side(a.hal)) if part == "hal-model" else ("e2e_crisprhal.csv", hal_e2e_side(a.hal)))
            pd.DataFrame(rows).to_csv(os.path.join(a.hal, "RSI-Crispr-fork", "Runjia", "results", name), index=False)
            continue
        from . import OUT                # the cost package's one output folder; the hal-* parts above run without the package
        if part == "model":
            pd.DataFrame(model_side(mix)).to_csv(OUT / "cost_facer.csv", index=False)
        elif part == "featurise":
            pd.DataFrame(featurise_side()).to_csv(OUT / "cost_featurise.csv", index=False)
        elif part == "e2e":
            pd.DataFrame(e2e_side(sets)).to_csv(OUT / "e2e_facer.csv", index=False)
        elif part == "locus":
            pd.DataFrame(locus_side(sets)).to_csv(OUT / "e2e_facer_locus.csv", index=False)
        elif part == "design":
            pd.DataFrame(design_side()).to_csv(OUT / "e2e_facer_design.csv", index=False)
            pd.DataFrame(design_parts()).to_csv(OUT / "e2e_facer_design_parts.csv", index=False)
        elif part == "inference":
            inference_side(reps=a.reps).to_csv(OUT / "inference_cost.csv", index=False)
    return 0


if __name__ == "__main__":
    if __package__ in (None, ""):             # run as a script under the TensorFlow interpreter: no package, so no relative imports
        sys.path.insert(0, os.getcwd())
    raise SystemExit(main())
