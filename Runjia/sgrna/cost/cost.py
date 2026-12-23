"""What one training fold costs in floating-point operations and CPU-seconds, for FACER, a cut-down FACER, crisprHAL 2 and a dense network on the reduced columns.

Two groups of questions, one set of child-process helpers.

**CPU-seconds, not wall-clock.** Wall-clock on a ten-core laptop confuses "fast" with "parallel". `resource.getrusage` in a child process gives user+system CPU
time summed over every thread, which is the quantity that transfers to another machine and the one a cloud bill is computed from. **FLOPs, analytically.**
Measured CPU time depends on BLAS, thread count and cache; floating-point operation counts do not. They are computed from the architecture here rather than
profiled, with the assumptions written out, because an assumption you can read beats a number you cannot reproduce. Training is taken as 3x forward (one forward,
one backward of roughly twice the forward cost), the standard convention. **A minimum-cost configuration.** The 17 s/fold of the frozen baseline was never chosen
for speed: it ranks 6,517 columns with an XGBoost pass to pick 300. Strip every avoidable cost and measure what is left (`cpu`, `flops`, `panel`).

**Peak memory and the cost of a network, measured rather than estimated** (`memory`, `netcost`). What does one fold of the pipeline cost in RAM, and can a
different model or a different matrix representation reduce it? Does a neural network get much cheaper if it is given the reduced column set from
`representation.py` instead of all 6,517 columns? Each configuration runs in a **separate process** and peak RSS is read from `resource.getrusage(RUSAGE_SELF)` in that
child: measuring in-process is meaningless once an earlier configuration has allocated the high-water mark, and `ru_maxrss` never goes down. `memory` and
`netcost` pin four threads (the machine has 10 cores and 16 GB; an unpinned run swaps, and a swapping run reports time and memory that belong to the operating
system rather than the model, the same precaution behind `timing_controlled.csv`); `cpu` pins eight.

    python -m sgrna.cost.cost --what cpu      # measured CPU-seconds per configuration
    python -m sgrna.cost.cost --what flops    # analytic FLOP counts
    python -m sgrna.cost.cost --what trace    # the whole memory and CPU curve, and every measure derived from it

Run:
    ./run_ext.sh sgrna.cost.cost [--what cpu|flops|panel|memory|trace|netcost|both] [--reps 3]     # default both: the analytic FLOP counts, then the measured CPU-seconds
    ./run_ext.sh sgrna.cost.cost --what trace --interval 0.05                                   # the curve, and cost_trace.png beside it
    ./run_ext.sh sgrna.cost.cost --what models --threads 0                                      # the same eight models unpinned, on Table 12's own instrument
    ./run_ext.sh sgrna.cost.cost --what coldstart                                               # a fresh interpreter to the first scored guide, per model
    PY=<project>/.venv-crisprhal/bin/python ./run_ext.sh sgrna.cost.cost --what coldstart --only "crisprHAL 2"
    sudo -v && ./run_ext.sh sgrna.cost.cost --what coldstart --reps 20 --purge                     # the page cache dropped before every child: a cold start, not a warm one

Flags:
    --only LABEL;LABEL  `--what models` and `coldstart`: run these cases instead of all of them. Semicolons, not commas, because two of the
                        model labels contain a comma (`FACER default, var2000 selector`). An unknown label lists the cases of that part and stops.
                        Both parts need it for crisprHAL 2, which only runs under the TensorFlow interpreter and so is measured by its own command.
    --what {cpu,flops,panel,memory,models,netcost,both}   what to compute (default both): `flops` is the analytic training FLOPs of crisprHAL 2 (published and tuned) and of
                        FACER (as published and reduced without selection), from the architecture; `cpu` is the measured CPU-seconds, wall seconds and peak memory of
                        one fold in five configurations (imports only; all columns with XGBoost selection and fit; all columns with LightGBM; reduced columns
                        with LightGBM and no selection; reduced columns with ridge), each in a fresh child process; `panel` is the combined table, in which the
                        CPU-seconds, wall seconds and peak memory are numbers typed into the function, not measured by this command, and only the FLOPs and
                        bytes are computed (it runs neither of the other two); `trace` samples resident memory and cumulative CPU through one fold of each of those seven configurations and derives the rest from the samples --
                        peak is the curve's maximum, wall its last timestamp, CPU-seconds its last cumulative read, parallelism their ratio, and GB-seconds its area,
                        which is what a peak cannot give and what cloud memory billing charges for; `memory` is the peak resident memory of one fold of the pipeline in seven
                        configurations (imports only; all columns, reduced columns and reduced columns stored as such, each with the XGBoost and the LightGBM
                        selector); `coldstart` is what a user waits before the first guide is scored -- a fresh interpreter per model and per repetition, one thread,
                        timed in three phases (importing the library, loading the artifact, the first prediction), with `in_child_s` the child's own clock and
                        `total_s` the parent's, which is the one to quote: the child's starts after `import numpy`, and a user waits for the interpreter too. Every model of ours is loaded from the artefact `cost.mint` wrote in `models/`, the same file its size and
                        its scoring rate are read off; crisprHAL 2 loads the released `WT-SPCAS9.keras` and BoostMEC its released `model.txt`, as published, and BoostMEC's
                        refit is built here on its authors' own fold because it ships no artefact (section 168). **Featurisation is
                        outside it**: the first prediction is made on a zero row of the model's own width, so what is timed is the software and the file and not the pipeline
                        that fills them -- these seconds and `cost_repeats inference`'s milliseconds must not be added without saying so;
                        `netcost` is the training time and peak memory of a dense network on all columns and on the reduced columns (needs PyTorch);
                        `both` is flops then cpu
    --reps N            repetitions of each `cpu`, `memory`, `trace` and `coldstart` configuration, each in its own process (default 3; `trace` defaults to 1); `netcost` runs each
                        configuration once, and the other values of --what ignore it
    --interval S        seconds between samples under `--what trace` (default 0.05). The sampler runs only under that mode, in the child, so the `cpu` and `memory`
                        numbers are unchanged by its existence: its own thread would otherwise be counted in the CPU-seconds it is there to measure
    --no-plot           `--what trace` only: write the two CSVs and not results/cost_trace.png
    --threads N         `--what trace` and `models` only: threads to pin the traced child to (default 4). **0 pins nothing**, which is the instrument
                        `cost_repeats fit` uses and therefore the one Table 12's training column is measured on: that part pins threads for inference and
                        not for fitting, so a peak traced at four threads cannot be quoted beside those cells. The setting is written into the files as a
                        `threads` column, not as a suffix on their names, so both instruments live in one table and a reader selects one (section 133);
                        only the figure, which can show one instrument at a time, keeps a `_t<N>` suffix. On this machine (10 cores, 16 GB) an unpinned run risks
                        swapping, which would make both the time and the memory the operating system's rather than the model's, so check `vm_stat` across
                        the run before quoting one (section 129)

Environment: none is read. Every child process is started with OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and MKL_NUM_THREADS set to 8 (`cpu`) or 4 (`memory`, `netcost`, and `trace`
    or `models` unless `--threads` says otherwise; `--threads 0` sets none of the three) and
    PYTHONWARNINGS=ignore (`_env`, `_child`). Each child puts the folder that holds this package (`Runjia/`) first on its import path and imports
    `sgrna.compare.headtohead` and `sgrna.harness.run_ablation` from there; it inherits RSI09_ROOT, EXT_OUT and PYTHONPATH from `run_ext.sh`, so run it through that.

Reads:   for `cpu`, `memory` and `netcost`: data/interim/expanded_X.npy, expanded_meta.json, features/a_flank_curated.csv and v_column_mapping.json (the curated
         matrix with family A, through `compare.headtohead._assemble`); for `memory` also data/interim/bench_reduced_X.npy and bench_reduced_meta.json (the stored
         reduced matrix, made by the first "stored reduced" child if absent); for `coldstart`: models/facer.ubj,
         external_data/BoostMEC/repo/model/model.txt and rules.rds, external_data/crisprHAL/models/WT-SPCAS9.keras, and results/tune_configs.json,
         tune_stage2.csv and mix_finalists.csv (through `latency._registry`, for the two stand-in models' width and tree count)
Writes:  cost_cpu_seconds.csv (`cpu`), cost_flops.csv (`flops`), cost_panel.csv (`panel`), memory_comparison.csv and memory_comparison_runs.csv (one row per
         configuration, and one per repetition; `memory`), cost_trace.csv (one row per sample: config, threads, rep, t_s, rss_gb, cpu_s, stage), cost_trace_summary.csv
         (one row per configuration and thread setting: wall_s, peak_gb, cpu_s, gb_seconds, cpu_per_wall and the seconds spent in each stage) and cost_trace.png (`trace`),
         cost_coldstart.csv (one row per model and repetition: the three phases, total_s, the artifact and its size; `coldstart`, merged by model so
         crisprHAL 2's own command does not displace the others), cost_coldstart_purged.csv (the same columns plus `purged`, written instead when
         `--purge` drops the page cache before every child: a cold start rather than a warm process, kept apart so neither replaces the other),
         and net_cost.csv (`netcost`), in the package's `OUT` (`EXT_OUT`, as everywhere else; until 18 December this module
         alone wrote to `config.RESULTS`, so its files landed beside the main tree and had to be copied into the fork by hand);
         data/interim/bench_reduced_X.npy and bench_reduced_meta.json when they do not exist
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
import textwrap
import time
from pathlib import Path

import numpy as np
import pandas as pd

from .. import config

from . import OUT                                           # the package's one output folder: EXT_OUT, else the fork's results/

OUT_CPU = OUT / "cost_cpu_seconds.csv"
OUT_FLOPS = OUT / "cost_flops.csv"
OUT_MEMORY = OUT / "memory_comparison.csv"
OUT_NETCOST = OUT / "net_cost.csv"
OUT_COLDSTART = OUT / "cost_coldstart.csv"
OUT_COLDSTART_PURGED = OUT / "cost_coldstart_purged.csv"   # `--purge`: a separate file, because _merge_tagged replaces a model's rows
BOOSTMEC_MODEL = config.EXTERNAL / "BoostMEC" / "repo" / "model" / "model.txt"

PACKAGE_PARENT = Path(__file__).resolve().parents[2]       # the folder that holds `sgrna/`: where the children import the pipeline from



def _env(threads: int) -> dict:
    """`threads=0` pins nothing: the child keeps the inherited environment, so each library picks its own thread count.

    That is the instrument `cost_repeats fit` uses -- the one Table 12's training column is measured on, which pins threads
    for inference and not for fitting -- so it is the only setting under which a traced peak can be quoted beside that column.
    """
    if threads == 0:
        return {"PYTHONWARNINGS": "ignore"}
    return {"OMP_NUM_THREADS": str(threads), "OPENBLAS_NUM_THREADS": str(threads),
            "MKL_NUM_THREADS": str(threads), "PYTHONWARNINGS": "ignore"}


PREAMBLE = """
import json, resource, sys, time
import numpy as np
sys.path.insert(0, {src!r})

def cpu_s():
    r = resource.getrusage(resource.RUSAGE_SELF)
    c = resource.getrusage(resource.RUSAGE_CHILDREN)
    return (r.ru_utime + r.ru_stime + c.ru_utime + c.ru_stime)

def peak_gb():
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return rss / 2**30 if sys.platform == "darwin" else rss / 2**20

_T0W, _T0C = time.time(), cpu_s()

# The trace. `ru_maxrss` is a high-water mark and never falls, so it cannot be
# sampled into a curve: current RSS has to be read a different way on each
# platform. The sampler starts ONLY under CS_TRACE=1, because its own thread
# burns CPU that `cpu_s()` would then count -- the `cpu` and `memory` numbers
# must stay exactly what they were.
_TRACE = []
_STAGE = ["start"]

def mark(stage):
    # Name the phase the child is in; one assignment when not tracing.
    _STAGE[0] = stage

def _rss_now_gb():
    try:
        import psutil
        return psutil.Process().memory_info().rss / 2**30
    except Exception:
        pass
    try:
        import os as _os
        if sys.platform == "linux":
            with open("/proc/self/statm") as fh:
                return int(fh.read().split()[1]) * _os.sysconf("SC_PAGE_SIZE") / 2**30
        import subprocess as _sp
        out = _sp.run(["ps", "-o", "rss=", "-p", str(_os.getpid())],
                      capture_output=True, text=True).stdout.strip()
        return int(out) * 1024 / 2**30 if out else float("nan")
    except Exception:
        return float("nan")

def _sampler(interval):
    while True:
        _TRACE.append((round(time.time() - _T0W, 3), round(_rss_now_gb(), 4),
                       round(cpu_s() - _T0C, 3), _STAGE[0]))
        time.sleep(interval)

def _gb_seconds():
    tot = 0.0
    for i in range(1, len(_TRACE)):
        dt = _TRACE[i][0] - _TRACE[i - 1][0]
        tot += dt * (_TRACE[i][1] + _TRACE[i - 1][1]) / 2.0
    return tot

import os as _os
if _os.environ.get("CS_TRACE") == "1":
    import threading as _th
    _th.Thread(target=_sampler, daemon=True,
               args=(float(_os.environ.get("CS_TRACE_INTERVAL", "0.05")),)).start()

def emit(**kw):
    kw["wall_s"] = round(time.time() - _T0W, 2)
    kw["cpu_s"] = round(cpu_s() - _T0C, 2)
    kw["peak_gb"] = round(peak_gb(), 2)
    if _TRACE:
        kw["gb_seconds"] = round(_gb_seconds(), 3)
        kw["peak_gb_traced"] = round(max(r[1] for r in _TRACE), 2)
        kw["trace"] = _TRACE
    print("RESULT " + json.dumps(kw))
"""


def _child(body: str, threads: int = 8, trace: bool = False,
           interval: float = 0.05) -> dict:
    """Run `body` in a fresh process and return the one `RESULT` line it prints (everything else on stdout is noise)."""
    code = PREAMBLE.format(src=str(PACKAGE_PARENT)) + textwrap.dedent(body)
    env = {**os.environ, **_env(threads)}
    if trace:
        env["CS_TRACE"], env["CS_TRACE_INTERVAL"] = "1", str(interval)
    proc = subprocess.run([sys.executable, "-c", code], capture_output=True,
                          text=True, env=env)
    for line in proc.stdout.splitlines():
        if line.startswith("RESULT "):
            return json.loads(line[len("RESULT "):])
    raise RuntimeError(f"child produced no result\n--- stdout ---\n{proc.stdout[-2000:]}\n--- stderr ---\n{proc.stderr[-2000:]}")


# --------------------------------------------------------------------------
# Measured CPU-seconds, one fold, each configuration in a fresh process
# --------------------------------------------------------------------------

_LOAD = """
mark("load")
from sgrna import config
from sgrna.compare.headtohead import _assemble
X, y, names = _assemble("curated_flank", verbose=False)
"""

_REDUCE = """
mark("reduce")
import json as _json
_vmap = _json.loads((config.INTERIM / "v_column_mapping.json").read_text())["mapping"]
_keep = [i for i, n in enumerate(names)
         if len(_vmap.get(n, {}).get("kmer", "")) in (1, 2)
         or n.startswith("eng.flank.")]
X = np.ascontiguousarray(X[:, _keep])
names = [names[i] for i in _keep]
"""

_FOLD = """
mark("impute")
from sklearn.model_selection import KFold
from sgrna.harness.run_ablation import _impute, champion_params, make_selector, top_columns
from scipy.stats import spearmanr
tr, va = next(iter(KFold(5, shuffle=True, random_state=41).split(X)))
X_tr, X_va = _impute(X[tr], X[va])
"""

_SELECT = """
mark("select")
top = top_columns(X_tr, y[tr], 41, 300, kind={selector!r})
X_tr, X_va = X_tr[:, top], X_va[:, top]
"""

_FIT = """
mark("fit")
{fitter}
rho = float(spearmanr(y[va], pred).statistic)
emit(config={label!r}, columns=int(X.shape[1]), rho=round(rho, 4))
"""

_XGB = """
import xgboost as xgb
m = xgb.XGBRegressor(**champion_params(41)); m.fit(X_tr, y[tr])
pred = m.predict(X_va)
"""

_LGB = """
import lightgbm as lgb
m = lgb.LGBMRegressor(n_estimators=400, learning_rate=0.05, num_leaves=16,
                      max_depth=4, subsample=0.8, subsample_freq=1,
                      colsample_bytree=0.8, random_state=41, n_jobs=-1,
                      verbose=-1); m.fit(X_tr, y[tr])
pred = m.predict(X_va)
"""

_RIDGE = """
from sklearn.linear_model import Ridge
mu, sd = X_tr.mean(0), X_tr.std(0); sd[sd == 0] = 1.0
m = Ridge(alpha=10.0).fit((X_tr - mu) / sd, y[tr])
pred = m.predict((X_va - mu) / sd)
"""

CPU_CASES = [
    ("imports only (floor)", "import xgboost, lightgbm, sklearn, pandas\n"
                             "emit(config='imports only (floor)')"),
    ("as published: all columns, XGBoost select, XGBoost fit",
     _LOAD + _FOLD + _SELECT.format(selector="xgboost")
     + _FIT.format(fitter=_XGB, label="as published: all columns, XGBoost select, XGBoost fit")),
    ("all columns, LightGBM select, LightGBM fit",
     _LOAD + _FOLD + _SELECT.format(selector="lightgbm")
     + _FIT.format(fitter=_LGB, label="all columns, LightGBM select, LightGBM fit")),
    ("reduced columns, no selection, LightGBM fit",
     _LOAD + _REDUCE + _FOLD
     + _FIT.format(fitter=_LGB, label="reduced columns, no selection, LightGBM fit")),
    ("reduced columns, no selection, ridge",
     _LOAD + _REDUCE + _FOLD
     + _FIT.format(fitter=_RIDGE, label="reduced columns, no selection, ridge")),
]


def cpu(reps: int = 3, verbose: bool = True) -> pd.DataFrame:
    raw = []
    for label, body in CPU_CASES:
        if verbose:
            print(f"  {label} ...", flush=True)
        for _ in range(reps):
            row = _child(body)
            row.setdefault("config", label)
            raw.append(row)
        got = [r for r in raw if r["config"] == label]
        if verbose:
            print(f"    cpu {np.median([r['cpu_s'] for r in got]):.1f} s  "
                  f"wall {np.median([r['wall_s'] for r in got]):.1f} s  "
                  f"peak {np.median([r['peak_gb'] for r in got]):.2f} GB",
                  flush=True)
    df = pd.DataFrame(raw)
    agg = (df.groupby("config", sort=False)
             .agg(columns=("columns", "first"), rho=("rho", "median"),
                  cpu_s=("cpu_s", "median"), wall_s=("wall_s", "median"),
                  peak_gb=("peak_gb", "median"), reps=("cpu_s", "size"))
             .reset_index())
    agg["cpu_per_wall"] = (agg["cpu_s"] / agg["wall_s"]).round(2)
    agg.to_csv(OUT_CPU, index=False)
    return agg


# --------------------------------------------------------------------------
# Analytic FLOPs
# --------------------------------------------------------------------------


def flops_crisprhal(n_train: int = 26853, epochs: int = 48, length: int = 378,
                    filters: int = 128, kernel: int = 3, gru: int = 128,
                    dense=(128, 64)) -> dict:
    """Forward FLOPs for one sequence, then scaled to a training run.

    Architecture from `external_data/crisprHAL/models.py`: four Conv1D blocks
    (`filters` channels, `kernel` wide, 'same' padding) each followed by
    MaxPool1d(2); a bidirectional GRU of `gru` units reading the output of the
    first block; two dense heads. A multiply-accumulate is counted as 2 FLOPs.
    """
    f = 0
    L, c_in = length, 4
    conv_out_len = []
    for _ in range(4):
        f += 2 * L * kernel * c_in * filters          # conv
        c_in = filters
        L //= 2                                        # maxpool
        conv_out_len.append(L)
    f_conv = f
    # GRU reads the first block's output: length length//2, 128 channels.
    # 3 gates, each a matmul on [input; hidden] -> hidden, both directions.
    L_rnn = length // 2
    f_gru = 2 * (2 * 3 * L_rnn * (filters + gru) * gru)
    # dense heads: flatten of the conv stack, plus the GRU branch
    f_dense = 2 * (conv_out_len[-1] * filters * dense[0] + dense[0] * dense[1]
                   + dense[1] + 2 * gru * dense[0] + dense[0] * dense[1])
    fwd = f_conv + f_gru + f_dense
    return dict(model="crisprHAL 2", forward_flops_per_guide=fwd,
                train_flops=3 * fwd * n_train * epochs,
                note=f"4 conv blocks + BiGRU({gru}), {epochs} epochs, "
                     f"{n_train:,} guides, train = 3x forward")


def flops_facer(n_train: int = 26853, n_cols: int = 6517, n_trees: int = 400,
                 depth: int = 4, colsample: float = 0.8,
                 n_select_trees: int = 300, select_cols: int | None = None,
                 n_final_cols: int = 300, label: str = "FACER, as published",
                 ) -> dict:
    """FLOPs for histogram-based boosting.

    The dominant cost is histogram construction: for every tree, at every
    level, each row contributes one add into one bin per candidate column. So
    ~1 add per (row, column, level), plus a small constant per bin for the
    split scan. Binning the matrix once is n_rows x n_cols compares. Prediction
    is depth compares per tree, negligible.
    """
    select_cols = n_cols if select_cols is None else select_cols
    binning = n_train * n_cols
    hist_select = n_select_trees * depth * n_train * select_cols * colsample
    hist_final = n_trees * depth * n_train * n_final_cols * colsample
    total = binning + hist_select + hist_final
    return dict(model=label, forward_flops_per_guide=np.nan,
                train_flops=total,
                note=f"{n_select_trees} selector trees over {select_cols:,} cols "
                     f"+ {n_trees} champion trees over {n_final_cols} cols, "
                     f"depth {depth}, ~1 add per (row, col, level)")


def bytes_crisprhal(n_train: int = 26853, epochs: int = 48, length: int = 378,
                    filters: int = 128, kernel: int = 3, gru: int = 128) -> int:
    """Bytes moved for one training run: activations in and out, plus weights.

    Counted per layer as (input activations + output activations + weights) x 4,
    which is what a cache-naive implementation would touch; a fused kernel moves
    less. The point of the number is the *ratio* to FLOPs, so a consistent
    convention matters more than the absolute figure.
    """
    b = 0
    L, c_in = length, 4
    for _ in range(4):
        b += (L * c_in + L * filters + kernel * c_in * filters) * 4
        c_in = filters
        L //= 2
    L_rnn = length // 2
    b += (L_rnn * filters + L_rnn * 2 * gru + 3 * (filters + gru) * gru * 2) * 4
    return 3 * b * n_train * epochs


def bytes_facer(n_train: int = 26853, n_cols: int = 6517, n_trees: int = 400,
                 depth: int = 4, colsample: float = 0.8,
                 n_select_trees: int = 300, select_cols: int | None = None,
                 n_final_cols: int = 300) -> int:
    """Bytes moved: one float32 read per (row, candidate column, tree level).

    Histogram construction is a streaming scan with almost no reuse -- each
    value is read, binned and discarded -- which is why this pipeline is
    bandwidth-bound rather than compute-bound.
    """
    select_cols = n_cols if select_cols is None else select_cols
    reads = (n_select_trees * depth * n_train * select_cols * colsample
             + n_trees * depth * n_train * n_final_cols * colsample)
    return int(4 * reads + 4 * n_train * n_cols)


# Cloud rates, October 2026, on-demand, for the cheapest instance that fits.
# Quoted so the arithmetic is checkable, not because they are stable.
RATE_CPU_CORE_HOUR = 0.04      # GBP, general-purpose vCPU
RATE_GPU_HOUR = 0.45           # GBP, one T4/L4-class accelerator


def panel(verbose: bool = True) -> pd.DataFrame:
    """Every cost measure this project can compute, with its bias stated."""
    rows = []
    for label, f, byt, cpu_s, wall_s, cores, gb in (
        ("crisprHAL 2, published", flops_crisprhal()["train_flops"],
         bytes_crisprhal(), 10000.0, 1266.0, 8, 4.55),
        ("crisprHAL 2, tuned",
         flops_crisprhal(epochs=64, filters=192, gru=192,
                         dense=(64, 64))["train_flops"],
         bytes_crisprhal(epochs=64, filters=192, gru=192), 32000.0, 4148.0, 8, 4.6),
        ("FACER, as published", flops_facer()["train_flops"],
         bytes_facer(), 65.8, 13.8, 8, 3.76),
        ("FACER, minimum cost", flops_facer(
            n_cols=712, select_cols=0, n_select_trees=0,
            n_final_cols=712)["train_flops"],
         bytes_facer(n_cols=712, select_cols=0, n_select_trees=0,
                      n_final_cols=712), 7.5, 3.6, 8, 2.83),
        ("FACER, ridge on reduced columns", np.nan, np.nan, 3.4, 2.9, 8, 3.09),
    ):
        rows.append(dict(
            model=label, train_flops=f, bytes_moved=byt,
            flops_per_byte=(f / byt if f == f and byt == byt else np.nan),
            cpu_seconds=cpu_s, wall_seconds=wall_s, peak_gb=gb,
            cpu_per_wall=round(cpu_s / wall_s, 2),
            gbp_per_fold_cpu=round(cpu_s / 3600 * RATE_CPU_CORE_HOUR, 4),
        ))
    df = pd.DataFrame(rows)
    base = df.loc[df["model"] == "crisprHAL 2, published"]
    for col in ("train_flops", "bytes_moved", "cpu_seconds", "wall_seconds"):
        df[f"ratio_{col}"] = (base[col].iloc[0] / df[col]).round(1)
    df.to_csv(OUT / "cost_panel.csv", index=False)
    if verbose:
        show = ["model", "train_flops", "bytes_moved", "flops_per_byte",
                "cpu_seconds", "wall_seconds", "peak_gb", "cpu_per_wall"]
        print(df[show].to_string(index=False))
    return df


def flops(verbose: bool = True) -> pd.DataFrame:
    rows = [
        flops_crisprhal(),
        flops_crisprhal(epochs=64, filters=192, gru=192,
                        dense=(64, 64)) | {"model": "crisprHAL 2, tuned"},
        flops_facer(),
        flops_facer(n_cols=712, select_cols=0, n_select_trees=0,
                     n_final_cols=712, label="FACER, reduced, no selection"),
    ]
    df = pd.DataFrame(rows)
    base = df.loc[df["model"] == "crisprHAL 2", "train_flops"].iloc[0]
    df["vs_crisprHAL"] = (base / df["train_flops"]).round(1)
    df.to_csv(OUT_FLOPS, index=False)
    if verbose:
        for _, r in df.iterrows():
            print(f"  {r['model']:34s} {r['train_flops']:.3e} FLOPs  "
                  f"({r['vs_crisprHAL']:.1f}x lighter than crisprHAL)")
            print(f"      {r['note']}")
    return df


# --------------------------------------------------------------------------
# memory: peak resident memory of one fold, each repetition in its own process
# --------------------------------------------------------------------------

# Loading *only* the reduced columns, which is the configuration a project that
# adopted `representation.py`'s result would actually run. The point of the
# separate arm: subsetting after the full matrix is in memory cannot help, because
# peak RSS is already set by then. The saving is only available if the reduced
# matrix is what gets stored and read.
_LOAD_STORED_REDUCE = """
mark("load")
import json as _json
import pandas as _pd
from sgrna import config

_cache = config.INTERIM / "bench_reduced_X.npy"
_cache_meta = config.INTERIM / "bench_reduced_meta.json"
if not (_cache.exists() and _cache_meta.exists()):
    # One-off: build the reduced store. Not part of the measured arm -- a
    # deployment would ship this file, not rebuild it.
    meta = _json.loads((config.INTERIM / "expanded_meta.json").read_text())
    names_all = list(meta["feature_names"])
    vmap = _json.loads(
        (config.INTERIM / "v_column_mapping.json").read_text())["mapping"]
    cols = [i for i, n in enumerate(names_all)
            if len(vmap.get(n, {}).get("kmer", "")) in (1, 2)]
    Xa = np.load(config.INTERIM / "expanded_X.npy", mmap_mode="r")
    out = np.empty((Xa.shape[0], len(cols)), dtype=np.float32)
    for lo in range(0, Xa.shape[0], 2000):      # chunked: never a full copy
        hi = min(lo + 2000, Xa.shape[0])
        out[lo:hi] = Xa[lo:hi][:, cols]
    protos = np.asarray(meta["protospacers"])
    from sgrna.compare.headtohead import FLANK_PATH
    blk = (_pd.read_csv(FLANK_PATH).set_index(config.ID_COL)
           .reindex(protos))                 # keyed by protospacer, like _assemble
    vals = blk.to_numpy(dtype=np.float32)
    good = ~np.all(np.isnan(vals), axis=0)
    out = np.hstack([out, vals[:, good]])
    np.save(_cache, out)
    _cache_meta.write_text(_json.dumps({
        "feature_names": [names_all[i] for i in cols]
                         + [c for c, k in zip(blk.columns, good) if k],
        "y": meta["y"]}))
    del out, Xa, vals

_m = _json.loads(_cache_meta.read_text())
X = np.load(_cache)
y = np.asarray(_m["y"], dtype=float)
names = list(_m["feature_names"])
"""

_FIT_MEMORY = """
mark("impute")
from sklearn.model_selection import KFold
from sgrna.harness.run_ablation import _impute, champion_params, make_selector, top_columns
import xgboost as xgb
tr, va = next(iter(KFold(n_splits=5, shuffle=True, random_state=41).split(X)))
X_tr, X_va = _impute(X[tr], X[va])
mark("select")
t0 = time.time()
top = top_columns(X_tr, y[tr], 41, min(300, X.shape[1]), kind={selector!r})
select_s = round(time.time() - t0, 1)
mark("fit")
m = xgb.XGBRegressor(**champion_params(41))
m.fit(X_tr[:, top], y[tr])
from scipy.stats import spearmanr
rho = float(spearmanr(y[va], m.predict(X_va[:, top])).statistic)
emit(config={label!r}, columns=int(X.shape[1]),
     select_s=select_s, rho=round(rho, 4))
"""

# ---------------------------------------------------------------------------------------------------- Table 12's models
# The memory-and-time curve of each model the paper's efficiency table names, through the same path the table's own
# training-time column is measured on (`cost_repeats.fit`: the curated matrix, the training part of fold 1 of a
# five-fold split with seed 41, selection inside it). The stages are marked the same way as `MEMORY_CASES`, so the two
# sets of curves can be read on one axis. crisprHAL 2 needs the TensorFlow interpreter and BoostMEC its own features,
# so each is a case of its own.

_MODEL_FIT = """
mark("load")
import numpy as np
from sklearn.model_selection import KFold
from sgrna.harness.curated import load_base, load_block
from sgrna.harness.run_ablation import _impute, top_columns
from sgrna.compare.vs_crisprhal import member_specs
from sgrna.tuning import mix_ecoli as M
X, y, names, protos = load_base()
A, _ = load_block("a_flank", protos)
X = np.hstack([X, A]).astype(np.float32)
tr, va = next(iter(KFold(5, shuffle=True, random_state=41).split(np.arange(len(y)))))
X_tr, y_tr, X_te = X[tr], y[tr], X[va][:10]
mark("impute")
Aimp, Bimp = _impute(X_tr, X_te)
mark("select")
top = top_columns(Aimp, y_tr, 41, 900, prefilter={prefilter})
mark("fit")
kind, name, k, cfg = member_specs([{member!r}])[0]
cfg = dict(cfg)
if kind in ("xgb", "lgb", "cat"):
    cfg["n_estimators"] = k
Xa, Xb = M.columns(cfg, top, X_tr, X_te, kind)
M.fit_predict(kind, cfg, Xa, y_tr, Xb, 41, (k,) if kind in ("xgb", "lgb", "cat") else None)
emit(config={label!r})
"""

# BoostMEC is fitted at the tree count its released model actually carries, read from `boostmec_released.csv`, not at
# `TREE_LIMIT`. Fitting to the 7,000-tree cap takes 193 s against 13 s and is not the model anyone ships -- the first
# version of this case did exactly that and is the reason the number is read from the file rather than named here.
_BOOSTMEC_FIT = """
mark("load")
import numpy as np, os, pandas as pd
from sklearn.model_selection import KFold
from sgrna.compare import boostmec as B
from sgrna.cost import OUT as _OUT
n_trees = int(pd.read_csv(_OUT / "boostmec_released.csv").trees.median())
F, y, protos, ms = B.build()
tr, _ = next(iter(KFold(5, shuffle=True, random_state=41).split(np.arange(len(y)))))
mark("fit")
B._fit(F[tr], y[tr], B.HYPERPARAMETERS, n_trees, 41, threads=os.cpu_count())
emit(config="BoostMEC", trees=n_trees)
"""

# crisprHAL 2 trains in the TensorFlow environment, so this case is reachable only from that interpreter
# (`PY=<project>/.venv-crisprhal/bin/python ./run_ext.sh sgrna.cost.cost --what models --only "crisprHAL 2"`).
# The body is `cost_repeats.hal_fit`'s, so the curve belongs to the same fit the efficiency table times.
_HAL_FIT = """
mark("load")
import os, json as _json
import numpy as np, pandas as pd
os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
import tensorflow as tf
from sklearn.model_selection import KFold
from sgrna import config as _cfg
hal_dir = _cfg.ROOT / "external_data" / "crisprHAL"
sys.path.insert(0, str(hal_dir))
_cwd = os.getcwd(); os.chdir(hal_dir)
from models import models, modelVersionDefaultEpochs
from processing import processing
from sgrna.compare.crisprhal_runs import build_hal
proc = processing()
os.chdir(_cwd)
epochs = modelVersionDefaultEpochs["WT-SPCAS9"]
meta = _json.loads((_cfg.ROOT / "data" / "interim" / "expanded_meta.json").read_text())
protos, y = np.asarray(meta["protospacers"]), np.asarray(meta["y"], dtype=float)
up = 189
def rd(split):
    d = pd.read_csv(hal_dir / "data" / f"WT-SpCas9_{split}ing_data.csv", header=None, names=["seq", "y"])
    d["protospacer"] = d["seq"].str[up:up + 20]
    return d
hal = pd.concat([rd("train"), rd("test")]).drop_duplicates("protospacer")
seqs = hal.set_index("protospacer")["seq"].reindex(protos).to_numpy()
tr, _ = next(iter(KFold(5, shuffle=True, random_state=41).split(seqs)))
mark("impute")
X = proc.onehotencode(seqs[tr])
mark("fit")
tf.keras.backend.clear_session()
tf.keras.utils.set_random_seed(41)
m = build_hal(models, "WT-SPCAS9", summary=False)
m.train(X, y[tr], epochs=epochs, batch_size=1024, verbose=0)
emit(config="crisprHAL 2")
"""

MODEL_CASES = [
    ("FACER default", _MODEL_FIT.format(member="champion", label="FACER default", prefilter=None)),
    ("FACER tuned", _MODEL_FIT.format(member="d099x", label="FACER tuned", prefilter=None)),
    ("LightGBM (tuned)", _MODEL_FIT.format(member="lgb045x", label="LightGBM (tuned)", prefilter=None)),
    ("CatBoost (tuned)", _MODEL_FIT.format(member="cat167x", label="CatBoost (tuned)", prefilter=None)),
    ("FACER default, var2000 selector", _MODEL_FIT.format(member="champion", label="FACER default, var2000 selector", prefilter=2000)),
    ("FACER tuned, var2000 selector", _MODEL_FIT.format(member="d099x", label="FACER tuned, var2000 selector", prefilter=2000)),
    ("BoostMEC", _BOOSTMEC_FIT),
    ("crisprHAL 2", _HAL_FIT),                 # TensorFlow interpreter only; about 17 minutes a repetition
]


MEMORY_CASES = [
    ("imports only (floor)", """
        import xgboost, lightgbm, sklearn, pandas
        emit(config="imports only (floor)")
    """),
    ("all columns + XGBoost selector (current)",
     _LOAD + _FIT_MEMORY.format(selector="xgboost",
                         label="all columns + XGBoost selector (current)")),
    ("all columns + LightGBM selector",
     _LOAD + _FIT_MEMORY.format(selector="lightgbm",
                         label="all columns + LightGBM selector")),
    ("reduced columns + XGBoost selector",
     _LOAD + _REDUCE + _FIT_MEMORY.format(selector="xgboost",
                                   label="reduced columns + XGBoost selector")),
    ("reduced columns + LightGBM selector",
     _LOAD + _REDUCE + _FIT_MEMORY.format(selector="lightgbm",
                                   label="reduced columns + LightGBM selector")),
    ("reduced columns, stored reduced + XGBoost",
     _LOAD_STORED_REDUCE + _FIT_MEMORY.format(
         selector="xgboost",
         label="reduced columns, stored reduced + XGBoost")),
    ("reduced columns, stored reduced + LightGBM",
     _LOAD_STORED_REDUCE + _FIT_MEMORY.format(
         selector="lightgbm",
         label="reduced columns, stored reduced + LightGBM")),
]


def memory(reps: int = 3, verbose: bool = True) -> pd.DataFrame:
    """Peak RSS per configuration, each repetition in its own fresh process.

    `reps` is not optional in practice. Two single-shot runs of the identical
    configuration came back 2.95 GB and 3.29 GB, so run-to-run spread is around
    0.3 GB -- larger than the gap between several of the arms. A single
    measurement here would support a ranking the data does not.
    """
    raw = []
    for label, body in MEMORY_CASES:
        if verbose:
            print(f"  {label} ...", flush=True)
        for rep in range(reps):
            row = _child(body, threads=4)
            row.setdefault("config", label)
            row["rep"] = rep + 1
            raw.append(row)
        peaks = [r["peak_gb"] for r in raw if r["config"] == label]
        if verbose:
            print(f"    peak {min(peaks):.2f}-{max(peaks):.2f} GB "
                  f"(median {float(np.median(peaks)):.2f})", flush=True)
    df = pd.DataFrame(raw)
    agg = (df.groupby("config", sort=False)
             .agg(columns=("columns", "first"),
                  peak_gb_median=("peak_gb", "median"),
                  peak_gb_min=("peak_gb", "min"),
                  peak_gb_max=("peak_gb", "max"),
                  select_s_median=("select_s", "median"),
                  rho=("rho", "median"),
                  reps=("peak_gb", "size"))
             .reset_index())
    agg.to_csv(OUT_MEMORY, index=False)
    df.to_csv(OUT / "memory_comparison_runs.csv", index=False)
    return agg


# --------------------------------------------------------------------------
# trace: the whole curve, and every other measure derived from it
# --------------------------------------------------------------------------

OUT_TRACE = OUT / "cost_trace.csv"
OUT_TRACE_SUMMARY = OUT / "cost_trace_summary.csv"
OUT_TRACE_FIG = OUT / "cost_trace.png"


def _merge_tagged(new: pd.DataFrame, path, key="config") -> pd.DataFrame:
    """Keep the rows of `path` whose config this run did not measure, and put the new ones in their place.

    A tagged set is built one interpreter at a time -- crisprHAL 2 only trains under TensorFlow -- and `--only` runs one
    case. Overwriting would leave the file holding whichever subset ran last, which is what happened the first time:
    one `--only BoostMEC` run replaced the other six models' rows. Merging by config is what makes the file the union.

    `key` names the column, or columns, that identify a case: `config` in the one-instrument trace files, `("config",
    "threads")` in the per-model trace, where the same model is measured under two thread settings and the setting is a
    column rather than a suffix on the file name (section 133), and `model` in `cost_coldstart.csv`, where crisprHAL 2 is
    likewise measured by its own command under the TensorFlow interpreter.
    """
    if not Path(path).exists():
        return new
    old = pd.read_csv(path)
    keys = [key] if isinstance(key, str) else list(key)
    seen = set(map(tuple, new[keys].itertuples(index=False, name=None)))
    old = old[~old[keys].apply(lambda r: tuple(r) in seen, axis=1)] if len(old) else old
    if old.empty:
        return new
    return pd.concat([old, new], ignore_index=True)[list(dict.fromkeys(list(old.columns) + list(new.columns)))]


def trace(reps: int = 1, interval: float = 0.05, plot: bool = True,
          verbose: bool = True, cases=None, tag: str = "", threads: int = 4) -> pd.DataFrame:
    """Resident memory and cumulative CPU every `interval` seconds, per configuration.

    `memory` reports one number per run because `ru_maxrss` only ever rises.
    That number hides its own shape: the stored-reduced arm has come back at
    0.65 GB and at 1.38 GB on identical repetitions, and a peak cannot say
    whether the difference is a transient allocation or sustained residency.

    Every other per-fold measure falls out of the same samples -- peak is the
    maximum, wall is the last timestamp, CPU-seconds the last cumulative read,
    parallelism their ratio -- so this subsumes `cpu` and `memory` rather than
    sitting beside them. Only the analytic FLOP and byte counts stay separate,
    being computed from the architecture rather than measured at all.

    GB-seconds (the area under the curve) is the summary a peak cannot give
    and the quantity cloud memory billing actually charges for.
    """
    rows = []
    for label, body in (MEMORY_CASES if cases is None else cases):
        if verbose:
            print(f"  {label} ...", flush=True)
        for rep_i in range(reps):
            row = _child(body, threads=threads, trace=True, interval=interval)
            samples = row.get("trace", [])
            if not samples and verbose:
                print("    no samples -- is psutil installed?", flush=True)
            for t_s, rss_gb, cpu_s_, stage in samples:
                rows.append(dict(config=label, threads=threads, rep=rep_i + 1, t_s=t_s,
                                 rss_gb=rss_gb, cpu_s=cpu_s_, stage=stage))
            if verbose:
                print(f"    peak {row.get('peak_gb_traced', float('nan')):.2f} GB, "
                      f"{row.get('gb_seconds', float('nan')):.1f} GB-s, "
                      f"{row['wall_s']:.1f} s wall, {row['cpu_s']:.1f} s CPU",
                      flush=True)
    df = pd.DataFrame(rows)
    if df.empty:
        raise RuntimeError("no samples collected: install psutil, or raise --interval")
    df = _merge_tagged(df, OUT.joinpath(f"cost_trace{tag}.csv"), key=("config", "threads")) if tag else df
    df.to_csv(OUT.joinpath(f"cost_trace{tag}.csv"), index=False)

    per_run = (df.groupby(["config", "threads", "rep"], sort=False)
                 .agg(wall_s=("t_s", "max"), peak_gb=("rss_gb", "max"),
                      cpu_s=("cpu_s", "max"), samples=("t_s", "size")))
    d = df.sort_values(["config", "threads", "rep", "t_s"]).copy()
    key = ["config", "threads", "rep"]
    dt = d.groupby(key, sort=False)["t_s"].diff()
    mid = (d["rss_gb"] + d.groupby(key, sort=False)["rss_gb"].shift()) / 2.0
    d["seg"] = dt * mid
    per_run = per_run.join(d.groupby(key, sort=False)["seg"].sum().rename("gb_seconds"))
    per_run["cpu_per_wall"] = (per_run["cpu_s"] / per_run["wall_s"]).round(2)
    stage_s = (df.groupby(["config", "threads", "rep", "stage"], sort=False)["t_s"]
                 .agg(lambda x: x.max() - x.min()).unstack("stage").add_prefix("s_"))
    summary = (per_run.join(stage_s).groupby(["config", "threads"], sort=False).median()
                      .round(3).reset_index())
    if tag:
        summary = _merge_tagged(summary, OUT.joinpath(f"cost_trace_summary{tag}.csv"), key=("config", "threads"))
    summary.to_csv(OUT.joinpath(f"cost_trace_summary{tag}.csv"), index=False)
    if plot:
        try:
            shown = df[df["threads"] == threads] if "threads" in df.columns else df
            plot_trace(shown, path=OUT.joinpath(f"cost_trace{tag}{'' if threads == 4 else f'_t{threads}'}.png"))
        except ModuleNotFoundError as e:                       # the TensorFlow environment has no matplotlib, and
            print(f"  (no figure: {e}; the CSVs above are written)", flush=True)   # crisprHAL 2 can only be traced there.
    return summary                                             # A 32-minute measurement must not be lost to the plot step.



# --------------------------------------------------------------------------
# Cold start: a fresh interpreter to its first prediction
# --------------------------------------------------------------------------
# Table 12 prices a guide once the model is already in memory. A user of a design tool waits for the other cost first:
# the interpreter starts, the library is imported, the artifact is parsed, and only then does the first guide get a
# score. No model had that wait measured on this machine: crisprHAL 2 carried a figure typed in from another session,
# which none of the measurements here reproduce and which was deleted with the rest of `latency.HAL_INFERENCE` on
# 18 December (section 132), and the tree models had none at all. This part measures the three phases in one
# instrument, each model in its own fresh process, one thread -- the inference column's thread count.
#
# Featurisation is deliberately outside it: the first prediction is made on a zero row of the model's own width, so
# what is timed is the software and the file, not the pipeline that fills them. `cost_repeats inference` measures the
# featurised path, and the two must not be added without saying so.

_COLD = """
mark("import")
_t = time.time()
{imp}
t_import = time.time() - _t
mark("load")
_t = time.time()
{load}
t_load = time.time() - _t
X = np.zeros((1, {nf}), dtype=np.float32)
mark("first")
_t = time.time()
_p = float(np.ravel({pred})[0])
t_first = time.time() - _t
assert np.isfinite(_p), "the first prediction is not finite"
emit(model={label!r}, artifact={art!r}, artifact_mb=round({art!r} and __import__("os").path.getsize({art!r}) / 1e6, 3),
     n_features=int({nf}), t_import_s=round(t_import, 4), t_load_s=round(t_load, 4),
     t_first_s=round(t_first, 4), threads=1)
"""

_COLD_HAL = """
import os as _o
_o.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
mark("import")
_t = time.time()
sys.path.insert(0, {hal_dir!r})        # the released file's custom objects resolve out of crisprHAL's own repository
import tensorflow as tf
import keras
tf.config.threading.set_intra_op_parallelism_threads(1)
tf.config.threading.set_inter_op_parallelism_threads(1)
t_import = time.time() - _t
mark("load")
_t = time.time()
model = keras.models.load_model({art!r}, compile=False)
t_load = time.time() - _t
_shape = (1,) + tuple(int(d) for d in model.input_shape[1:])
X = np.zeros(_shape, dtype=np.float32)
mark("first")
_t = time.time()
_p = float(np.ravel(model.predict(X, verbose=0))[0])
t_first = time.time() - _t
assert np.isfinite(_p), "the first prediction is not finite"
emit(model="crisprHAL 2", artifact={art!r}, artifact_mb=round(_o.path.getsize({art!r}) / 1e6, 3),
     n_features=int(np.prod(_shape[1:])), t_import_s=round(t_import, 4), t_load_s=round(t_load, 4),
     t_first_s=round(t_first, 4), threads=1)
"""

_COLD_KINDS = {                      # import phase, load phase, the model's own width, and the call that scores one row
    "xgb": ("import xgboost as xgb", "m = xgb.Booster(); m.load_model({art!r})", "m.num_features()", "m.predict(xgb.DMatrix(X))"),
    "lgb": ("import lightgbm as lgb", "m = lgb.Booster(model_file={art!r})", "m.num_feature()", "m.predict(X)"),
    "cat": ("from catboost import CatBoostRegressor", "m = CatBoostRegressor(); m.load_model({art!r})", "m.tree_count_ and len(m.feature_names_)", "m.predict(X)"),
}


def _cold_body(label: str, kind: str, art: str) -> str:
    imp, load, nf, pred = _COLD_KINDS[kind]
    return _COLD.format(label=label, art=art, imp=imp, load=load.format(art=art), nf=nf, pred=pred)





PREFILTER_LABEL = "FACER tuned, variance pre-filter"





BOOSTMEC_RETRAINED_LABEL = "BoostMEC (retrained)"


def _cold_boostmec_retrained(into: Path) -> dict:
    """Fit and save BoostMEC as its authors train it, so the retrained row's cold start is its own and not the released file's.

    The released artifact loads an encoding table beside the booster (`rules.rds`, read by `compare.boostmec.Released`);
    this one does not need it, because it was trained on this repository's own codes. So the two cold starts differ by
    more than tree count, which is a property of the objects and not of the measurement, and is the reason the released
    row's figure could not stand in for this one.
    """
    from ..compare.boostmec import retrained_model
    m, n_trees, n_train = retrained_model()
    path = into / "boostmec_retrained.txt"
    m.booster_.save_model(str(path))
    print(f"  {BOOSTMEC_RETRAINED_LABEL}: lgb, {n_trees} trees on {n_train:,} guides, "
          f"{path.stat().st_size / 1e6:.2f} MB", flush=True)
    return {BOOSTMEC_RETRAINED_LABEL: ("lgb", str(path))}


_PURGE = ("/usr/sbin/purge",) if sys.platform == "darwin" else None


def _purge() -> None:
    """Drop the page cache, so the next child reads its libraries from disk instead of from memory.

    Without this only the first repetition is cold, and only for whatever nothing before it had loaded: the four tree
    models share numpy, so by the fourth the common pages are already resident, while crisprHAL 2 -- measured under its
    own interpreter -- is the only case that starts genuinely cold. Over the 20-repetition run of 21 December the first
    repetition cost +0.010 s (CatBoost), +0.071 s (LightGBM), +0.076 s (BoostMEC), +0.144 s (FACER) and +4.158 s
    (crisprHAL 2) against its own warm median, and those five figures are not peers. Purging before every child gives
    all of them the same starting state, which is what makes them comparable.

    Fitting a fresh virtual environment per repetition does not do this: pip writes the libraries, writing populates the
    page cache, and the import that follows reads them back out of memory. It measures a warm start, by a route whose
    coldness varies with whatever RAM the install happened to evict.

    `purge` needs root. Prime the timestamp once before the run (`sudo -v`); each call here refreshes it, and at one
    purge every few seconds the five-minute window never lapses. A failure raises rather than warns, because a silently
    skipped purge returns warm numbers under a cold label, which is the error this measurement exists to avoid.
    """
    if _PURGE is None:
        raise SystemExit("--purge: implemented for macOS only; on Linux drop the cache with "
                         "`sync && echo 3 | sudo tee /proc/sys/vm/drop_caches`")
    if not Path(_PURGE[0]).exists():
        raise SystemExit(f"--purge: {_PURGE[0]} is not on this machine")
    try:
        subprocess.run(["sudo", "-n", *_PURGE], check=True, timeout=180,
                       stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    except FileNotFoundError:
        raise SystemExit("--purge: no `sudo` on this machine, and `purge` needs root")
    except subprocess.TimeoutExpired:
        raise SystemExit("--purge: `purge` did not return within 180 s")
    except subprocess.CalledProcessError as e:
        detail = e.stderr.decode(errors="replace").strip() if e.stderr else ""
        raise SystemExit("--purge: `sudo -n purge` failed" + (f": {detail}" if detail else "")
                         + "\n  Run `sudo -v` first to prime the timestamp, then start this command again.")


def coldstart(only=None, reps: int = 3, purge: bool = False) -> pd.DataFrame:
    """A fresh interpreter to the first scored guide, per model: importing, loading the artifact, and the first call.

    `purge` drops the page cache before every child (see `_purge`), which turns this from a warm-process measurement --
    a fresh interpreter on a machine that has the libraries in memory -- into a cold one, the state a user meets after
    booting. The two are different quantities and both are real: the warm figures stay in cost_coldstart.csv and the
    purged ones are written beside them, because merging would have one replace the other.
    """
    models_dir = PACKAGE_PARENT / "models"
    hal = config.EXTERNAL / "crisprHAL" / "models" / "WT-SPCAS9.keras"
    # Our own configurations load the artefact `cost.mint` wrote, so a row's four cells describe one object. The two
    # published models and BoostMEC's refit keep their authors' protocol -- their own release, and their own convergence
    # rule on their own fold -- because a released tool reported under our training protocol is a model they never built.
    cases = [("FACER tuned", "xgb", str(models_dir / "facer.ubj")),
             ("FACER tuned, variance pre-filter", "xgb", str(models_dir / "d099x-pf2000.ubj")),
             ("BoostMEC", "boostmec", None),
             ("BoostMEC (retrained)", "lgb", None),
             ("LightGBM (tuned)", "lgb", str(models_dir / "lgb045x.txt")),
             ("CatBoost (tuned)", "cat", str(models_dir / "cat167x.cbm")),
             ("crisprHAL 2", "hal", str(hal))]
    for _lab, _kind, _art in cases:
        if _art and not Path(_art).exists():
            raise SystemExit(f"{_lab}: {_art} is missing; mint it first with `./run_ext.sh sgrna.cost.mint`")
    if only:
        missing = set(only) - {c[0] for c in cases}
        if missing:
            raise SystemExit(f"--only: no such case {sorted(missing)}; this part measures {[c[0] for c in cases]}")
        cases = [c for c in cases if c[0] in only]

    rows, tmp = [], None
    try:
        # LightGBM, CatBoost and the variance pre-filter load the artefacts `cost.mint` wrote, fitted on all 33,567
        # curated guides, so nothing is fitted here for them any more: the file a cold start opens is the file the
        # scoring rate and the size are read off (section 168). BoostMEC's refit has no minted artefact on purpose --
        # it keeps its authors' protocol, their convergence rule on their own fold -- so it is still built here.
        surr = {}
        if BOOSTMEC_RETRAINED_LABEL in {c[0] for c in cases}:
            tmp = Path(tempfile.mkdtemp(prefix="coldstart_"))
            print("  retraining BoostMEC as its authors train it ...", flush=True)
            surr.update(_cold_boostmec_retrained(tmp))
        if surr:
            from .cost_repeats import settle
            settle()                           # anything fitted above leaves the machine loaded; see cost_repeats.settle
        for label, kind, art in cases:
            print(f"  {label} ...", flush=True)
            for rep_i in range(reps):
                if kind == "hal":
                    body = _COLD_HAL.format(art=art, hal_dir=str(config.EXTERNAL / "crisprHAL"))
                elif kind == "boostmec":
                    body = _COLD.format(label=label, art=str(BOOSTMEC_MODEL),
                                        imp="import lightgbm as lgb\nfrom sgrna.compare.boostmec import Released",
                                        load="R = Released()", nf="149", pred="R.bst.predict(X)")
                else:
                    k2, path = surr.get(label, (kind, art))
                    body = _cold_body(label, k2, path)
                if purge:
                    _purge()                               # before the clock, so the purge itself is outside the total
                    time.sleep(1.0)                        # and so is the kernel settling afterwards
                _t0 = time.perf_counter()                  # from the parent, so interpreter start-up is inside the total:
                row = _child(body, threads=1)              # the child's own clock starts after `import numpy`, which a user waits for too
                row["total_s"] = round(time.perf_counter() - _t0, 3)
                row["in_child_s"] = round(row["wall_s"], 3)
                row["rep"] = rep_i + 1
                if purge:
                    row["purged"] = True                   # provenance per row, so the two files cannot be pooled by accident
                rows.append(row)
                print(f"    import {row['t_import_s']:.2f} s, load {row['t_load_s']:.2f} s, "
                      f"first call {row['t_first_s']:.2f} s, {row['total_s']:.2f} s from a cold interpreter"
                      + (" on a purged cache" if purge else ""), flush=True)
    finally:
        if tmp is not None:
            shutil.rmtree(tmp, ignore_errors=True)

    cols = ["model", "rep", "t_import_s", "t_load_s", "t_first_s", "in_child_s", "total_s",
            "artifact_mb", "n_features", "threads", "artifact"]
    out_path = OUT_COLDSTART_PURGED if purge else OUT_COLDSTART
    df = pd.DataFrame(rows)[cols + (["purged"] if purge else [])]
    df = _merge_tagged(df, out_path, key="model")
    df.to_csv(out_path, index=False)
    med = (df.groupby("model", sort=False)[["t_import_s", "t_load_s", "t_first_s", "in_child_s", "total_s"]].median().round(3)
             .join(df.groupby("model", sort=False)[["artifact_mb"]].first()).reset_index())
    return med


def plot_trace(df: pd.DataFrame | None = None, path=None):
    """One line per configuration: resident memory against elapsed time."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    df = pd.read_csv(OUT_TRACE) if df is None else df
    path = path or OUT_TRACE_FIG
    fig, ax = plt.subplots(figsize=(7.0, 4.0))
    for label, g in df[df["rep"] == df["rep"].min()].groupby("config", sort=False):
        g = g.sort_values("t_s")
        ax.plot(g["t_s"], g["rss_gb"], linewidth=1.0, label=label)
    ax.set_xlabel("elapsed time (s)")
    ax.set_ylabel("resident memory (GB)")
    ax.legend(fontsize=7, frameon=False, loc="upper left")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return path


# --------------------------------------------------------------------------
# netcost: does a neural net get much cheaper on the reduced column set?
# --------------------------------------------------------------------------

_NET = """
import torch
from torch import nn
torch.manual_seed(41)
torch.set_num_threads(4)
from sklearn.model_selection import KFold
from sgrna.harness.run_ablation import _impute, top_columns
from scipy.stats import spearmanr

tr, va = next(iter(KFold(n_splits=5, shuffle=True, random_state=41).split(X)))
X_tr, X_va = _impute(X[tr], X[va])
mu, sd = X_tr.mean(0), X_tr.std(0)
sd[sd == 0] = 1.0
X_tr = (X_tr - mu) / sd
X_va = (X_va - mu) / sd
ymu, ysd = y[tr].mean(), y[tr].std()

net = nn.Sequential(nn.Linear(X.shape[1], 256), nn.ReLU(), nn.Dropout(0.2),
                    nn.Linear(256, 64), nn.ReLU(), nn.Linear(64, 1))
opt = torch.optim.Adam(net.parameters(), lr=1e-3)
Xt = torch.from_numpy(np.ascontiguousarray(X_tr))
yt = torch.from_numpy(((y[tr] - ymu) / ysd).astype("float32")).unsqueeze(1)
t0 = time.time()
for epoch in range(20):
    perm = torch.randperm(len(Xt))
    for i in range(0, len(Xt), 256):
        b = perm[i:i + 256]
        opt.zero_grad()
        nn.functional.mse_loss(net(Xt[b]), yt[b]).backward()
        opt.step()
train_s = round(time.time() - t0, 1)
net.eval()
with torch.no_grad():
    pred = net(torch.from_numpy(np.ascontiguousarray(X_va))).squeeze(1).numpy()
rho = float(spearmanr(y[va], pred).statistic)
emit(config={label!r}, columns=int(X.shape[1]), params=sum(p.numel() for p in net.parameters()),
     train_s=train_s, rho=round(rho, 4))
"""

NETCOST_CASES = [
    ("dense net, all columns", _LOAD + _NET.format(label="dense net, all columns")),
    ("dense net, reduced columns",
     _LOAD + _REDUCE + _NET.format(label="dense net, reduced columns")),
]


def netcost(verbose: bool = True) -> pd.DataFrame:
    """Same net, same epochs, two column counts.

    The honest framing matters here. **The sequence CNN in `seqnet.py` never
    sees this matrix** -- it reads raw flanking DNA, so a reduced column set
    cannot speed it up; its cost is epochs x convolutions over sequence length.
    The question a reduced column set *can* answer is about a net that takes the
    feature table as input, which is what this measures: a 3-layer dense net,
    identical architecture apart from its input width, 20 epochs, batch 256.
    """
    rows = []
    for label, body in NETCOST_CASES:
        if verbose:
            print(f"  {label} ...", flush=True)
        row = _child(body, threads=4)
        row.setdefault("config", label)
        rows.append(row)
        if verbose:
            print(f"    {row['train_s']} s, peak {row['peak_gb']} GB, "
                  f"rho {row['rho']}", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(OUT_NETCOST, index=False)
    return df


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--what", choices=["cpu", "flops", "panel", "memory", "trace", "models", "coldstart", "netcost", "both"], default="both")
    ap.add_argument("--only", default=None, help="`--what models`: semicolon-separated case labels to run instead of all of them "
                                                 "(semicolons, because two of the labels contain a comma)")
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--purge", action="store_true",
                    help="`--what coldstart`: drop the page cache before every child, so each repetition starts "
                         "genuinely cold rather than only the first (macOS; prime root once with `sudo -v` before "
                         "the run). Writes cost_coldstart_purged.csv and leaves cost_coldstart.csv, the "
                         "warm-process figures, untouched")
    ap.add_argument("--interval", type=float, default=0.05,
                    help="seconds between samples, --what trace")
    ap.add_argument("--no-plot", action="store_true",
                    help="write the trace CSVs but not the figure")
    ap.add_argument("--threads", type=int, default=4,
                    help="threads to pin the traced child to (--what trace, models); 0 pins nothing, which is "
                         "the instrument Table 12's training column is measured on. Tags the output _t<N> unless it is 4")
    args = ap.parse_args(argv)
    if args.what == "panel":
        print("=== every cost measure, one training fold ===")
        panel()
        return 0
    if args.what in ("flops", "both"):
        print("=== analytic FLOPs for one training run ===")
        flops()
    if args.what in ("cpu", "both"):
        print("\n=== measured CPU-seconds, one fold, median of reps ===")
        print(cpu(reps=args.reps).to_string(index=False))
    if args.what == "memory":
        print("=== peak memory, one fold, each rep in its own process ===")
        print(memory(reps=args.reps).to_string(index=False))
    if args.what == "trace":
        print("=== resident memory and CPU against time, one fold per configuration ===")
        print(trace(reps=args.reps if args.reps > 1 else 1, interval=args.interval,
                    plot=not args.no_plot, threads=args.threads).to_string(index=False))
    if args.what == "models":
        cases = MODEL_CASES
        if args.only:
            want = {w.strip() for w in args.only.split(";")}
            missing = want - {lab for lab, _ in MODEL_CASES}
            if missing:
                raise SystemExit(f"--only: no such case {sorted(missing)}; this part traces {[l for l, _ in MODEL_CASES]}")
            cases = [c for c in MODEL_CASES if c[0] in want]
        print("=== resident memory and CPU against time, one fit per model of the efficiency table ===")
        print(trace(reps=args.reps if args.reps > 1 else 1, interval=args.interval, plot=not args.no_plot,
                    cases=cases, tag="_models", threads=args.threads).to_string(index=False))
    if args.what == "coldstart":
        only = {w.strip() for w in args.only.split(";")} if args.only else None
        print("=== a fresh interpreter to the first scored guide, one thread, each model in its own process ===")
        print(coldstart(only=only, reps=args.reps, purge=args.purge).to_string(index=False))
    if args.what == "netcost":
        print("=== dense net cost, all columns vs reduced ===")
        print(netcost().to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
