"""Cost with its spread: every timing repeated, every repeat kept, so a ratio comes with a distribution and not a bare range.

The earlier cost tables quote medians of very few repeats (three at 10,000 guides, one for crisprHAL 2), so a statement such as '13x to 21x faster' gave a range
that mixes the effect of batch size with measurement noise and cannot be read as an interval. Here each configuration is timed many times on an otherwise idle
machine, one host thread, and the raw timings are written out (`cost_repeats_inference.csv`, one row per repeat) for a violin plot; ratios are formed per
repeat pair and summarised by their median and 95% range. Fit times are repeated the same way (`cost_repeats_fit.csv`): FACER's unsearched configuration (300 columns
selected from 6,517 by a 300-tree XGBoost, then 400 trees) and the tuned model (4,000 trees, depth 5) on one training fold, process CPU-seconds and wall seconds,
each repeated; crisprHAL 2's published configuration is fitted five times on the same training fold (`hal_fit`, about 17 minutes of wall-clock each). The T4 fits of
the width experiment (`crisprhal_wide_window_folds.csv`) are stored results, not repeated here; BoostMEC is timed by `compare/boostmec.py` (parts `inference` and `fit`) into the same two files.

Quiet means that nothing of ours runs at the same time (the commands are chained one after another by `cost_chain.sh`) and that the machine's one-minute load
average is written next to every configuration (`load1_start`, `load1_end`; browsers and chat programs were open, nothing else). Each row carries the session it
was timed in, and `cost_repeats_machine.json` the processor and library versions. A table collects the sessions that timed its models, one per command and four
in each of the two files, because a model is added to a table by timing that model alone and never by re-timing the ones already in it (see `_only`).

    OMP_NUM_THREADS=1 python -m sgrna.cost.cost_repeats inference          # FACER, main environment
    .venv-crisprhal/bin/python -m sgrna.cost.cost_repeats hal              # crisprHAL 2, TensorFlow environment
    python -m sgrna.cost.cost_repeats fit                                   # fit times, main environment
    .venv-crisprhal/bin/python -m sgrna.cost.cost_repeats hal_fit          # crisprHAL 2 fit times on this CPU, TensorFlow environment
    OMP_NUM_THREADS=1 python -m sgrna.cost.cost_repeats featurisers         # the original featurisers against the array ones, alternating, one session
    python -m sgrna.cost.cost_repeats summary

Run:
    (the part is the first command-line word; there are no `--` flags; the two crisprHAL 2 parts need the TensorFlow interpreter, `PY=<project>/.venv-crisprhal/bin/python
    ./run_ext.sh ...`, as `cost_chain.sh` does)
    ./run_ext.sh sgrna.cost.cost_repeats inference        # FACER default and tuned and the two other libraries, raw 20-mer plus flanks to score, one thread
    PY=<project>/.venv-crisprhal/bin/python ./run_ext.sh sgrna.cost.cost_repeats hal          # crisprHAL 2 inference, one thread
    ./run_ext.sh sgrna.cost.cost_repeats fit              # FACER fit times
    ./run_ext.sh sgrna.cost.cost_repeats fit --prefilter 2000 champion d099x   # the same two fits with the variance pre-filter, for the speed comparison
    PY=<project>/.venv-crisprhal/bin/python ./run_ext.sh sgrna.cost.cost_repeats hal_fit      # crisprHAL 2 fit times, five fits of about 17 minutes each
    ./run_ext.sh sgrna.cost.cost_repeats featurisers      # original against array featurisers
    ./run_ext.sh sgrna.cost.cost_repeats summary          # print the distributions and the crisprHAL 2 / FACER ratios; writes nothing
    ./run_ext.sh sgrna.cost.cost_repeats plan lgb045x cat167x   # which configurations `inference` and `fit` would time under those names; times nothing (the `--reproduce` case)
    ./run_ext.sh sgrna.cost.cost_repeats                  # no part, or an unknown one: prints this text

Flags: `--prefilter N` (`fit` only, see below); otherwise none -- the first command-line word selects the part (`sys.argv[1]`), and any further words restrict `inference` and `fit` to those
    configurations by member name (`inference lgb045x cat167x` times only the two libraries, into their own session, keeping every other
    model's rows -- the way BoostMEC and crisprHAL 2 entered these files from their own commands):
    inference           FACER default (configuration `champion`), FACER tuned (`d099x`) and, from 13 December, the two other libraries at their 200-draw
                        finalists (`lgb045x`, `cat167x`, the configurations appendix D.1 scores), as `latency.real_models` builds them -- **the real fitted models**:
                        FACER tuned from `models/facer.ubj` as shipped, the other three fitted here on the same 33,567 curated
                        guides and the same 450 columns (section 144; until 19 December these were surrogates fitted on 3,000 rows of Gaussian noise): the featurisers `base_fast.matrix_fast` and `a_flank_fast.build_matrix` on the first b curated guides, then the model;
                        batches b = 1, 100 and 10,000 with 300, 60 and 15 repeats
    featurisers         the FACER unsearched configuration scored through the original featurisers (`featurise.matrix`, `features.a_flank.build`) and through the array
                        ones, alternating repeat by repeat (100, 20 and 3 repeats at batches 1, 100 and 10,000); stops with an AssertionError if the two paths do not give the
                        same scores (atol 1e-5)
    hal                 crisprHAL 2 (the shipped WT-SPCAS9 Keras model) on the **real 378-nt contexts of the first b curated guides**, in the curated order, so
                        both sides of the comparison score the same guides (section 144; until 19 December these were random ACGT strings). One-hot encoded and
                        predicted, with 200, 40 and 8 repeats at batches 1, 100 and 10,000
    fit                 FACER default (10 fits), tuned (5 fits) and, from 13 December, LightGBM `lgb045x` and CatBoost `cat167x` (5 fits each) on the
                        training part of the first fold of a five-fold split with seed 41 (26,853 guides):
                        process CPU seconds and wall seconds per fit.
                        `--prefilter N` times the same fits with `top_columns`' label-free variance pre-filter to N columns in front of the
                        ranker, and labels those rows `<model>, varN selector` so they sit beside the unfiltered ones in the same file rather
                        than replacing them. The pre-filter is a **speed measurement only**: it changes which columns are selected, so it is
                        off everywhere else and no stored accuracy number is computed with it (section 62, section 125)
    hal_fit             crisprHAL 2's published configuration (48 epochs, batch 1,024) fitted 5 times on the same training part, wall and process CPU seconds;
                        every thread TensorFlow chooses is used
    summary             per model and batch the number of repeats, median, mean, sd and 2.5% and 97.5% quantiles of the ms per guide, and crisprHAL 2 / FACER
                        time ratios (median and 95% range of 4,000 random pairings)
    plan                the configurations `inference` and `fit` would time, both under the names given and unrestricted, and the message an unknown name gets;
                        times nothing and writes nothing, which makes it the one part `./run_audit.sh --reproduce` can check (against `results/cost_repeats_plan.txt`)
Environment: for `inference`, `hal` and `featurisers` the module sets OMP_NUM_THREADS, OPENBLAS_NUM_THREADS, VECLIB_MAXIMUM_THREADS and MKL_NUM_THREADS to 1
    before importing anything (whatever the caller set); `hal` and `hal_fit` set TF_CPP_MIN_LOG_LEVEL to 3; environment variable EXT_OUT names the folder of
    every file below (default `Runjia/results`).

Imported by: compare.boostmec, which uses `INF`, `SESSION`, `load1()` (the one-minute load average), `machine(extra)` (append the processor and library versions
    to the machine file) and `save_fit(rows)` (write fit timings, keeping the rows of the other models).

Reads:   data/interim/curated_guide_index.csv, qct_lookup_tables.json and v_column_mapping.json (`inference`, `featurisers`, and the index also for `hal`);
         models/facer.json and facer.ubj, the shipped model's `inference` times (`latency.real_models`);
         data/interim/expanded_X.npy and features/a_flank_curated.csv again for the two libraries it fits;
         external_data/crisprHAL/data/WT-SpCas9_training_data.csv and WT-SpCas9_testing_data.csv for the real contexts of `hal`; results/tune_configs.json,
         tune_stage2.csv and mix_finalists.csv (the models of `inference`, `fit`); data/interim/expanded_X.npy, expanded_meta.json and
         features/a_flank_curated.csv (`fit`); external_data/crisprHAL/models/WT-SPCAS9.keras (`hal`); external_data/crisprHAL/data/WT-SpCas9_training_data.csv
         and WT-SpCas9_testing_data.csv with data/interim/expanded_meta.json (`hal_fit`); results/cost_repeats_inference.csv (`summary`)
Writes:  results/cost_repeats_inference.csv (`inference`, `hal`: one row per repeat; the rows of the models run are replaced, others kept),
         results/cost_repeats_fit.csv (`fit`, `hal_fit`; same rule), results/cost_repeats_featurisers.csv (`featurisers`), and for every part but `summary` one
         more entry appended to results/cost_repeats_machine.json
"""
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    if sys.argv[1:2] in (["inference"], ["hal"], ["featurisers"]):
        os.environ[_v] = "1"

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve()
RUNJIA = HERE.parents[2]
ROOT = HERE.parents[3]
from . import OUT as RESULTS                                             # the package's one output folder, so a scratch run never touches the tracked files
INF = RESULTS / "cost_repeats_inference.csv"
FIT = RESULTS / "cost_repeats_fit.csv"
REPS = {1: 300, 100: 60, 10_000: 15}
SPEC = {"FACER default": "champion", "FACER tuned": "d099x",                     # label in the two tables -> configuration name, for `inference`
        "LightGBM (lgb045x)": "lgb045x", "CatBoost (cat167x)": "cat167x",
        "FACER tuned, variance pre-filter": "d099x-pf2000"}                     # `--prefilter` is fit-only, so this arm is how that row gets a scoring figure of its own
FITS = (("FACER default", "champion", 10), ("FACER tuned", "d099x", 5),          # the same, with the number of fits, for `fit`
        ("LightGBM (lgb045x)", "lgb045x", 5), ("CatBoost (cat167x)", "cat167x", 5))


SESSION = time.strftime("%Y-%m-%d %H:%M")


def load1() -> float:
    return round(os.getloadavg()[0], 2)


def settle(below: float = 2.5, cap: float = 900.0, poll: float = 15.0) -> float:
    """Block until the one-minute load average falls below `below`, or `cap` seconds pass; returns the load it gave up at.

    Timing a model straight after fitting it measures the fit as well: the ten-fold tree-count search runs ten
    LightGBM fits at once, and the one-minute average was still 18.75 when the first retrained BoostMEC timing
    started, against 2.32 for the released arm and 1.78 for the pre-filter. The rates came out 15% high with a
    skew of +1.64 and one repetition at twice the median -- the shape of a disturbed run, not of a slower model.
    Every arm in these tables has to be measured on the same machine state, so anything that fits first waits here.
    """
    t0 = time.time()
    while load1() >= below and time.time() - t0 < cap:
        time.sleep(poll)
    l = load1()
    waited = time.time() - t0
    if waited > poll:
        print(f"  waited {waited:.0f} s for the load average to fall to {l:.2f}", flush=True)
    if l >= below:
        msg = (f"the load average is {l:.2f} after waiting {waited:.0f} s, not below {below}. Something else on this "
               f"machine is busy, so these timings would measure it and be written under a clean label. Wait for the "
               f"machine to go quiet and run this again, or pass --allow-load to measure anyway and discard later.")
        if "--allow-load" not in sys.argv:
            raise SystemExit(f"cost_repeats.settle: {msg}")
        print(f"  WARNING: {msg}", flush=True)
    return l


def _timings(fn, reps):
    from sgrna.cost.latency import raw_times
    fn()
    return raw_times(fn, reps)


def machine(extra: dict | None = None) -> dict:
    """What the timings were taken on, appended to `cost_repeats_machine.json` (one entry per session and command)."""
    import platform
    import subprocess
    info = dict(session=SESSION, cpu=subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], capture_output=True, text=True).stdout.strip(),
                cores=os.cpu_count(), python=platform.python_version(), load1_at_start=load1(), argv=sys.argv[1:])
    for mod in ("numpy", "xgboost", "lightgbm", "tensorflow", "RNA"):
        try:
            info[mod] = __import__(mod).__version__
        except Exception:
            pass
    info.update(extra or {})
    path = RESULTS / "cost_repeats_machine.json"
    old = json.loads(path.read_text()) if path.exists() else []
    path.write_text(json.dumps(old + [info], indent=1))
    return info


def _only(members, want=None):
    """The configurations named after the part on the command line, or all of them when none are named (`want` overrides the command line, for `plan`).

    Adding a model to a table means timing that model, not re-timing the ones already in it: `inference lgb045x cat167x`
    times the two libraries into their own session and `save_*` keeps every other model's rows, which is how BoostMEC and
    crisprHAL 2 got into these files from their own commands. An unknown name stops the command instead of timing nothing.
    """
    want = set(sys.argv[2:]) if want is None else set(want)
    if not want:
        return members
    bad = want - set(members)
    if bad:
        raise SystemExit(f"cost_repeats: no such configuration here: {sorted(bad)}; this part times {sorted(members)}")
    return [m for m in members if m in want]


def inference():
    sys.path.insert(0, str(RUNJIA))
    from sgrna import config
    from sgrna.build import featurise, qct
    from sgrna.cost.latency import e2e_runner, real_models

    idx = pd.read_csv(config.INTERIM / "curated_guide_index.csv")
    idx["located"] = idx["located"].astype(bool)
    tables, vm = qct.load_tables(), featurise.load_v_mapping()
    keep = _only(list(SPEC.values()))
    models = real_models({lab: [m] for lab, m in SPEC.items() if m in keep})
    machine()
    rows = []
    for lab, fns in models.items():
        for b, reps in REPS.items():
            run = e2e_runner(idx.iloc[:b].copy(), vm, tables, fns)
            l0 = load1()
            ts = _timings(run, reps)
            l1 = load1()
            for i, t in enumerate(ts):
                rows.append(dict(model=lab, batch=b, rep=i, ms_per_guide=1000 * t / b, session=SESSION, load1_start=l0, load1_end=l1))
            print(f"  {lab:16s} batch {b:6d}: median {np.median([r['ms_per_guide'] for r in rows if r['model'] == lab and r['batch'] == b]):.4f} ms/guide", flush=True)
    old = pd.read_csv(INF) if INF.exists() else pd.DataFrame()
    pd.concat([old[~old.model.isin(models)] if len(old) else old, pd.DataFrame(rows)]).to_csv(INF, index=False)


def featurisers():
    """The same FACER unsearched configuration scored through the original per-guide featurisers and through the array-based ones, alternating in one session.

    Both paths give identical columns (`controls/equiv_check.py`), so this isolates what the array rewrite is worth: raw sequence to score, one thread,
    `featurise.matrix` + `features.a_flank.build` against `base_fast.matrix_fast` + `a_flank_fast.build_matrix`, then the same column selection, imputation and
    400-tree model. Repeats alternate (original, array, original, ...) so that any drift of the machine hits both alike.
    """
    sys.path.insert(0, str(RUNJIA))
    from sgrna import config
    from sgrna.build import a_flank_fast as AF
    from sgrna.build import base_fast as BF
    from sgrna.build import featurise, qct
    from sgrna.cost.latency import _make_models
    from sgrna.features import a_flank as A

    idx = pd.read_csv(config.INTERIM / "curated_guide_index.csv")
    idx["located"] = idx["located"].astype(bool)
    tables, vm = qct.load_tables(), featurise.load_v_mapping()
    (fn,) = _make_models({"FACER default": ["champion"]})["FACER default"]
    machine()
    reps = {1: 100, 100: 20, 10_000: 3}
    rows = []
    for b, n in reps.items():
        sub = idx.iloc[:b].copy()

        def original():
            Mb, _ = featurise.matrix(sub["protospacer"].tolist(), v_mapping=vm, tables=tables, verbose=False)
            Ma = A.build(sub, tables=tables).drop(columns=config.ID_COL).to_numpy(np.float32)
            return fn(np.hstack([Mb.astype(np.float32), Ma]))

        def array():
            Mb, _ = BF.matrix_fast(sub["protospacer"].tolist(), vm, tables)
            Ma, _ = AF.build_matrix(sub, tables)
            return fn(np.hstack([Mb, Ma.astype(np.float32)]))

        assert np.allclose(original(), array(), atol=1e-5), "the two paths disagree"
        l0 = load1()
        for rep in range(n):
            for lab, f in (("original featurisers", original), ("array featurisers", array)):
                t = time.perf_counter()
                f()
                rows.append(dict(model="FACER default, " + lab, batch=b, rep=rep, ms_per_guide=1000 * (time.perf_counter() - t) / b,
                                 session=SESSION, load1_start=l0, load1_end=load1()))
        for lab in ("original featurisers", "array featurisers"):
            print(f"  {lab:22s} batch {b:6d}: median {np.median([r['ms_per_guide'] for r in rows if r['batch'] == b and lab in r['model']]):.4f} ms/guide", flush=True)
    pd.DataFrame(rows).to_csv(RESULTS / "cost_repeats_featurisers.csv", index=False)


def hal():
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    import tensorflow as tf
    tf.config.threading.set_intra_op_parallelism_threads(1)
    tf.config.threading.set_inter_op_parallelism_threads(1)
    import keras
    hal_dir = ROOT / "external_data" / "crisprHAL"
    sys.path.insert(0, str(hal_dir))
    cwd = os.getcwd()
    os.chdir(hal_dir)
    from processing import processing
    proc = processing()
    model = keras.models.load_model("models/WT-SPCAS9.keras", compile=False)
    os.chdir(cwd)
    sys.path.insert(0, str(RUNJIA))
    from sgrna import config
    from sgrna.compare.crisprhal_runs import _read
    idx = pd.read_csv(config.INTERIM / "curated_guide_index.csv")
    seqs = (pd.concat([_read("train"), _read("test")]).drop_duplicates("protospacer")
            .set_index("protospacer")["seq"].reindex(idx["protospacer"]))
    assert seqs.notna().all() and (seqs.str.len() == 378).all(), "every curated guide needs its real 378-nt context"
    seqs = seqs.tolist()
    machine()
    rows = []
    for b, reps in REPS.items():                      # the same counts as `inference`, so the two sets of rows are peers;
                                                      # until 22 December this was {1: 200, 100: 40, 10_000: 8}, two thirds of
                                                      # each, which made crisprHAL 2's observed spread narrower than the tree
                                                      # models' for no reason but having been measured less (the observed range
                                                      # grows with the count: resampling FACER tuned at batch 100 gives a mean
                                                      # width of 0.0049 ms at 8 draws against 0.0079 at 60). Equalising costs
                                                      # under two minutes: the extra repeats are 1.6 s, 2.8 s and 85 s.
        ctx = seqs[:b]

        def run():
            X = proc.onehotencode(ctx)
            return model.predict(X, batch_size=min(b, 256), verbose=0)
        l0 = load1()
        ts = _timings(run, reps)
        l1 = load1()
        for i, t in enumerate(ts):
            rows.append(dict(model="crisprHAL 2", batch=b, rep=i, ms_per_guide=1000 * t / b, session=SESSION, load1_start=l0, load1_end=l1))
        print(f"  crisprHAL 2 batch {b:6d}: median {np.median([r['ms_per_guide'] for r in rows if r['batch'] == b]):.4f} ms/guide", flush=True)
    old = pd.read_csv(INF) if INF.exists() else pd.DataFrame()
    pd.concat([old[old.model != "crisprHAL 2"] if len(old) else old, pd.DataFrame(rows)]).to_csv(INF, index=False)


def fit():
    sys.path.insert(0, str(RUNJIA))
    import resource

    pf = None                                   # --prefilter N: time the same fits with the variance pre-filter in front of the ranker
    if "--prefilter" in sys.argv:
        i = sys.argv.index("--prefilter")
        pf = int(sys.argv[i + 1])
        del sys.argv[i:i + 2]                   # `_only` reads the rest of the line as member names, so the flag must not survive
    suffix = "" if pf is None else f", var{pf} selector"

    from sgrna.harness.curated import load_base, load_block
    from sgrna.compare.vs_crisprhal import member_specs, train_predict
    from sklearn.model_selection import KFold

    X, y, names, protos = load_base()
    A, _ = load_block("a_flank", protos)
    X = np.hstack([X, A]).astype(np.float32)
    tr, va = next(iter(KFold(5, shuffle=True, random_state=41).split(np.arange(len(y)))))
    machine()
    rows = []
    keep = _only([m for _, m, _ in FITS])
    for lab, member, reps in [t for t in FITS if t[1] in keep]:
        specs = member_specs([member])
        for i in range(reps):
            l0 = load1()
            c0, w0 = time.process_time(), time.perf_counter()
            r0 = resource.getrusage(resource.RUSAGE_CHILDREN)
            train_predict(specs, X[tr], y[tr], X[va][:10], seed=41 + i, prefilter=pf)
            cpu = time.process_time() - c0
            rows.append(dict(model=lab + suffix, rep=i, cpu_seconds=cpu, wall_seconds=time.perf_counter() - w0, n_train=len(tr), session=SESSION, load1_start=l0, load1_end=load1()))
            print(f"  {lab}{suffix} fit {i + 1}/{reps}: {cpu:.0f} CPU-s, {rows[-1]['wall_seconds']:.0f} s wall", flush=True)
            save_fit(rows)


def save_fit(rows):
    """Write the fit timings of the models in `rows`, keeping the rows of the other models (FACER, BoostMEC and crisprHAL 2 are timed by different commands)."""
    new = pd.DataFrame(rows)
    old = pd.read_csv(FIT) if FIT.exists() else pd.DataFrame()
    pd.concat([old[~old.model.isin(set(new.model))] if len(old) else old, new]).to_csv(FIT, index=False)


def hal_fit(reps: int = 5):                           # 5, to match FACER tuned, LightGBM and CatBoost in `FITS`; 3 until 22 December
    """crisprHAL 2's published configuration (48 epochs, batch 1,024) fitted on this CPU on the training part of fold 1 of FACER's cost folds (26,853 guides), timed on
    an otherwise idle machine; wall and process CPU seconds. Run from the TensorFlow environment; every thread TensorFlow chooses is used, as when one trains on a laptop.

        .venv-crisprhal/bin/python -m sgrna.cost.cost_repeats hal_fit
    """
    import json as _json

    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    import tensorflow as tf
    from scipy.stats import spearmanr  # noqa: F401  (kept so a broken environment fails before the long fit)
    from sklearn.model_selection import KFold

    hal_dir = ROOT / "external_data" / "crisprHAL"
    sys.path.insert(0, str(hal_dir))
    cwd = os.getcwd()
    os.chdir(hal_dir)
    from models import models, modelVersionDefaultEpochs
    from processing import processing
    from sgrna.compare.crisprhal_runs import build_hal
    proc = processing()
    os.chdir(cwd)
    epochs = modelVersionDefaultEpochs["WT-SPCAS9"]
    meta = _json.loads((ROOT / "data" / "interim" / "expanded_meta.json").read_text())
    protos, y = np.asarray(meta["protospacers"]), np.asarray(meta["y"], dtype=float)
    up = 189

    def rd(split):
        d = pd.read_csv(hal_dir / "data" / f"WT-SpCas9_{split}ing_data.csv", header=None, names=["seq", "y"])
        d["protospacer"] = d["seq"].str[up:up + 20]
        return d
    hal = pd.concat([rd("train"), rd("test")]).drop_duplicates("protospacer")
    seqs = hal.set_index("protospacer")["seq"].reindex(protos).to_numpy()
    tr, _ = next(iter(KFold(5, shuffle=True, random_state=41).split(seqs)))
    X = proc.onehotencode(seqs[tr])
    machine(dict(tf_intra_threads=tf.config.threading.get_intra_op_parallelism_threads(), epochs=epochs, n_train=len(tr)))
    rows = []
    for i in range(reps):
        tf.keras.backend.clear_session()
        tf.keras.utils.set_random_seed(41 + i)
        m = build_hal(models, "WT-SPCAS9", summary=False)
        l0 = load1()
        c0, w0 = time.process_time(), time.perf_counter()
        m.train(X, y[tr], epochs=epochs, batch_size=1024, verbose=0)
        cpu, wall = time.process_time() - c0, time.perf_counter() - w0
        rows.append(dict(model="crisprHAL 2", rep=i, cpu_seconds=cpu, wall_seconds=wall, n_train=len(tr), session=SESSION, load1_start=l0, load1_end=load1()))
        print(f"  crisprHAL 2 fit {i + 1}/{reps}: {wall / 60:.1f} min wall, {cpu / 60:.1f} CPU-min, load {l0} to {load1()}", flush=True)
        save_fit(rows)


def plan():
    """Which configurations the timed parts would run, printing and timing nothing: the one part of this module that can be reproduced.

    `inference` and `fit` measure, so they cannot be checked against stored bytes, and before this part the command that added a model to a table
    had no gate at all. What can be checked is the selection `_only` makes, which is what renaming a configuration would break -- silently, if an
    unknown name were let through. `./run_audit.sh --reproduce --only cost-repeats` runs `plan lgb045x cat167x`, the selection the 13 December 2026
    session was timed under, and fails if those names no longer pick out those two configurations and nothing else.
    """
    named = sorted(set(sys.argv[2:]))
    print("cost_repeats plan: what the timed parts would run, timing nothing")
    print("  named on the command line: " + (", ".join(named) if named else "(none, so every configuration)"))
    for part, rows, note in (("inference", [(lab, m, "") for lab, m in SPEC.items()], "  batches " + ", ".join(f"{b} x {r} repeats" for b, r in REPS.items())),
                             ("fit", [(lab, m, f", {r} fits") for lab, m, r in FITS], "")):
        print(f"  {part}{note}")
        members = [m for _, m, _ in rows]
        for tag, sel in (("named", _only(members)), ("all", members)):
            print(f"    {tag:5s} ({len(sel)})  " + "; ".join(f"{lab} -> {m}{rep}" for lab, m, rep in rows if m in sel))
    try:
        _only(list(SPEC.values()), {"nosuch"})
    except SystemExit as exc:
        print(f"  an unknown name is refused: {exc}")


def summary():
    d = pd.read_csv(INF)
    g = d.groupby(["model", "batch"]).ms_per_guide
    s = g.agg(["count", "median", "mean", "std", lambda x: x.quantile(0.025), lambda x: x.quantile(0.975)])
    s.columns = ["reps", "median", "mean", "sd", "q025", "q975"]
    print(s.round(4).to_string())
    h = d[d.model == "crisprHAL 2"].set_index(["batch", "rep"]).ms_per_guide
    for lab in ("FACER default", "FACER tuned"):
        for b in REPS:
            sl = d[(d.model == lab) & (d.batch == b)].ms_per_guide.to_numpy()
            hh = h.loc[b].to_numpy()
            rng = np.random.default_rng(0)
            r = rng.choice(hh, 4000) / rng.choice(sl, 4000)
            print(f"  crisprHAL 2 / {lab} at batch {b:>6}: median {np.median(r):7.1f}x  95% range {np.percentile(r, 2.5):7.1f}x to {np.percentile(r, 97.5):7.1f}x")


if __name__ == "__main__":
    {"inference": inference, "featurisers": featurisers, "hal": hal, "fit": fit, "hal_fit": hal_fit, "summary": summary,
     "plan": plan}.get(sys.argv[1] if len(sys.argv) > 1 else "", lambda: print(__doc__))()
