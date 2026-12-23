"""Run Noshay et al.'s own iterative random forest, the program their paper names, on their published matrix, as their driver runs it.

Everything in this project is measured against a *baseline* built from Noshay et al.'s feature matrix with our own XGBoost. That is not the same as running
*their model*, and the 0.502 in the comparison table was a number read off their Table 1 rather than one produced here. This module runs their program.

What their paper specifies (NAR 51:10147, 'Iterative random forest model' and Table 1):

  * iterative Random Forest (iRF), their Ranger-based implementation at github.com/jailGroup/RangerBasediRF
  * **1,000 decision trees per forest, ten iterations**
  * **five-fold cross-validation**, each run an 80/20 train/test split
  * the full 6,232-column matrix: one-hot positional encoding plus the quantum chemical tensors
  * reported for E. coli, full matrix: **R² 0.2491, Pearson 0.5019**

One gap between that and what can be run here belongs in any statement of the result: **their row count is not reproducible from their own release.** Table 1 says
40,468 sgRNAs (32,374 train); the published supplementary matrix covers 13,880. We run 13,880, so a lower score is expected and is not evidence their figure was wrong.

**Their program.** The paper's Data Availability section names two repositories: github.com/nosha003/sgRNA_iRF (the feature-matrix code and the driver
`iRF_LOOP_SetUp_CrossLayer.py`, which holds the command line they ran) and github.com/jailGroup/RangerBasediRF (the C++ iRF, built on Ranger). Clone the second into
`external_data/RangerBasediRF` and build it with `--build`: it includes `mpi.h` unconditionally and runs its iterations only in its MPI branch, so it needs an MPI
(Open MPI: `brew install open-mpi`); the build is the one its CMakeLists.txt describes (C++11, -O3, every source file), done with `mpicxx`. `--run` then runs it as their driver
does (`--treetype 3 --mtryType 1 --ntree 1000 --targetpartitionsize N --write --impmeasure 1 --useMPI 1 --numIterations 10`, one MPI rank, `--seed` 41 plus the fold number) on
the training rows of each fold of a random five-fold split (`KFold`, shuffled, seed 41) of the published matrix, and predicts the test rows with the saved forest (`--useMPI 0`, as
their driver does). The paper gives no node size (`--targetpartitionsize`): their driver's default is 5 and its example uses 50, and `--node-size` takes both. Ranger cannot read
missing values, so the training-fold median is filled in first (the published matrix has missing values in 3,406 columns). What their program does that matters for reading the
result: its trees draw the `mtry` candidates at every split (`Tree::splitNode`); its `mtry` is set again at every iteration from the weight vector and falls (78, 78, 71, 41, 25, 19,
16, 15, 15, 14 on fold 1, node size 5; recorded in the result); and its nodes stop growing at size N. It exits with signal 6 (code 134) inside `MPI_Finalize` under Open MPI 5,
after it has written its forest and importances: the exit code is recorded, and a fold is accepted only if its log reached that point and the files exist.

Run:
    ./run_ext.sh sgrna.compare.noshay_replicate --build                                                # compile their program (needs mpicxx), once
    ./run_ext.sh sgrna.compare.noshay_replicate --run [--node-size N [N ...]] [--trees N] [--iterations N] [--folds N] [--threads N]   # run it on each fold (resumes), then print the summary
    ./run_ext.sh sgrna.compare.noshay_replicate                                                        # no fitting: print the summary of the stored result file

Flags:
    --build             compile `external_data/RangerBasediRF/cpp_version/src` with `mpicxx` into `.../build/ranger` (stops with a message if `mpicxx` or the source is missing)
    --run               run their program (`.../build/ranger`, through `mpirun --bind-to none -n 1`) on each fold: write the fold as text files under
                        `data/interim/post_freeze/noshay_original/` (about 25 s per fold), train with `--trees` and `--iterations`, predict the held-out rows, record Pearson,
                        Spearman, R2, the fit time and the `mtry` of every iteration, and delete the fold's files. A (node size, seed, fold) already in the result file is skipped, whatever
                        its other settings, so changing `--trees` or `--iterations` needs a fresh file. Needs the build of `--build`
    --node-size N [N ...]   `--targetpartitionsize` of their program, once per value (default 5, their driver's default; their driver's example uses 50)
    --trees N           trees per forest (default 1000, the paper's value)
    --iterations N      iterations of the reweighted forest (default 10, the paper's value)
    --folds N           number of cross-validation folds (default 5)
    --seed N            the seed of the shuffled `KFold` (default 41). Their program was run at seed 41 alone until 23 December, which left Table 10's iRF row on
                        five folds while the XGBoost rows beside it were on twenty-five; seeds 42 to 45 put every row of that table on one support (section 168).
                        One seed per invocation, and the result file resumes on (node size, seed, fold), so a second seed adds to the first rather than being skipped
    --threads N         threads of their program (`--nthreads`, default 10)

Reads:   data/interim/base_X.npy and base_meta.json (the published E. coli matrix, 13,880 guides, cached from data/raw/ecoli_feature_matrix.csv, which is read
         if the cache is absent); for `--build` and `--run`, external_data/RangerBasediRF/ (git clone of github.com/jailGroup/RangerBasediRF)
Writes:  noshay_original.csv in `results/` (`common.OUT`): one row per node size and fold (Pearson, Spearman, R2, fit seconds, the exit code of their training run and
         `mtry_by_iteration`); `external_data/RangerBasediRF/cpp_version/build/ranger` (`--build`)
"""

from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import time

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import r2_score

from .. import common

N_TREES = 1000
N_ITERATIONS = 10

RESULT = common.OUT / "noshay_original.csv"
RANGER_SRC = common.EXTERNAL / "RangerBasediRF" / "cpp_version"
RANGER = RANGER_SRC / "build" / "ranger"
MODEL_NAME = "iRF (Noshay et al.'s own code)"


def build_ranger() -> None:
    """Compile jailGroup/RangerBasediRF as its CMakeLists.txt does (C++11, -O3 -DNDEBUG, every .cpp under src/), with the MPI compiler wrapper."""
    cxx = shutil.which("mpicxx")
    if cxx is None:
        raise SystemExit("mpicxx not found: their program includes mpi.h unconditionally, so it needs an MPI (Open MPI: `brew install open-mpi`)")
    src = RANGER_SRC / "src"
    if not src.is_dir():
        raise SystemExit(f"{src} not found: git clone https://github.com/jailGroup/RangerBasediRF {RANGER_SRC.parent}")
    (RANGER_SRC / "build").mkdir(exist_ok=True)
    cmd = [cxx, "-std=c++11", "-O3", "-DNDEBUG", "-pthread", f"-I{src}", f"-I{src}/utility", f"-I{src}/Forest", f"-I{src}/Tree",
           *sorted(str(p) for p in src.rglob("*.cpp")), "-o", str(RANGER)]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode:
        raise SystemExit(r.stderr[-3000:])
    print(f"  built {RANGER}", flush=True)


def _write_x(path, M, names) -> None:
    pd.DataFrame(M, columns=names).to_csv(path, sep=" ", index=False, float_format="%.9g")


def _write_y(path, v) -> None:
    pd.DataFrame({"cut_score": v}).to_csv(path, index=False, float_format="%.9g")


def run(node_sizes=(5,), seed: int = 41, n_splits: int = 5, n_trees: int = N_TREES, n_iter: int = N_ITERATIONS,
        threads: int = 10, verbose: bool = True) -> pd.DataFrame:
    """Their program on the folds of a shuffled `KFold` (`seed`), with the command line of their driver; one row per node size and fold."""
    from sklearn.model_selection import KFold

    from ..build.build_matrix import load_dataset
    from ..harness.run_ablation import _impute

    mpirun = shutil.which("mpirun")
    if not RANGER.exists() or mpirun is None:
        raise SystemExit(f"{RANGER} or mpirun missing: clone github.com/jailGroup/RangerBasediRF into external_data/, install an MPI, and run --build first")
    X, y, names, _, _ = load_dataset([], verbose=verbose)
    prev = pd.read_csv(RESULT) if RESULT.exists() else pd.DataFrame()
    rows = prev.to_dict("records") if len(prev) else []
    done = {(int(r["node_size"]), int(r.get("seed", 41)), int(r["fold"])) for r in rows}
    work = common.INTERIM / "noshay_original"
    for node in node_sizes:
        for fold, (tr, va) in enumerate(KFold(n_splits=n_splits, shuffle=True, random_state=seed).split(X), start=1):
            if (node, seed, fold) in done:
                if verbose:
                    print(f"    node size {node}, seed {seed}, fold {fold}: already done", flush=True)
                continue
            d = work / f"node{node}_fold{fold}"
            shutil.rmtree(d, ignore_errors=True)
            d.mkdir(parents=True)
            try:
                X_tr, X_va = _impute(X[tr], X[va])
                _write_x(d / "train.txt", X_tr, names)
                _write_y(d / "train_y.txt", y[tr])
                _write_x(d / "test.txt", X_va, names)
                _write_y(d / "test_y.txt", y[va])
                train = [mpirun, "--bind-to", "none", "-n", "1", str(RANGER), "--file", str(d / "train.txt"), "--yfile", str(d / "train_y.txt"),
                         "--treetype", "3", "--mtryType", "1", "--depvarname", "cut_score", "--ntree", str(n_trees), "--targetpartitionsize", str(node),
                         "--write", "--impmeasure", "1", "--nthreads", str(threads), "--useMPI", "1", "--numIterations", str(n_iter), "--outprefix", "irf",
                         "--printPathfile", "0", "--outputDirectory", str(d), "--seed", str(seed + fold)]
                t0 = time.time()
                with open(d / "train.log", "w") as f:
                    code = subprocess.run(train, stdout=f, stderr=subprocess.STDOUT).returncode
                fit_s = time.time() - t0
                log = (d / "train.log").read_text()
                if code and not ("Before MPI_finalize()" in log and (d / "irf.forest").exists() and list(d.glob("irf.importance*"))):
                    raise RuntimeError(f"their training run failed (exit {code}) before writing its forest:\n{log[-1500:]}")
                mtry = [int(m) for m in re.findall(r"^Mtry:\s+(\d+)", (d / "irf0.log").read_text(), flags=re.M)]
                if len(mtry) != n_iter:
                    print(f"    warning: {len(mtry)} mtry lines for {n_iter} iterations", flush=True)
                predict = [str(RANGER), "--file", str(d / "test.txt"), "--yfile", str(d / "test_y.txt"), "--predict", str(d / "irf.forest"), "--treetype", "3",
                           "--depvarname", "cut_score", "--impmeasure", "1", "--nthreads", str(threads), "--useMPI", "0", "--outprefix", "irf_test",
                           "--outputDirectory", str(d)]
                with open(d / "predict.log", "w") as f:
                    if subprocess.run(predict, stdout=f, stderr=subprocess.STDOUT).returncode:
                        raise RuntimeError(f"their prediction run failed:\n{(d / 'predict.log').read_text()[-1500:]}")
                pred = np.array([float(t) for t in (d / "irf_test.prediction").read_text().split("\n")[1:] if t.strip()])
                if len(pred) != len(va):
                    raise RuntimeError(f"{len(pred)} predictions for {len(va)} test rows")
            finally:
                shutil.rmtree(d, ignore_errors=True)
            rows.append(dict(model=MODEL_NAME, node_size=node, fold=fold, seed=seed, n_train=len(tr), n_test=len(va), n_features=X.shape[1],
                             n_trees=n_trees, n_iterations=n_iter, train_exit_code=code, mtry_by_iteration=" ".join(map(str, mtry)),
                             pearson=float(pearsonr(y[va], pred).statistic), spearman=float(spearmanr(y[va], pred).statistic),
                             r2=float(r2_score(y[va], pred)), fit_seconds=round(fit_s, 1)))
            pd.DataFrame(rows).to_csv(RESULT, index=False)
            if verbose:
                r = rows[-1]
                print(f"    node size {node}, fold {fold}: Pearson {r['pearson']:.4f}  rho {r['spearman']:.4f}  R2 {r['r2']:.4f}  ({fit_s / 60:.1f} min)", flush=True)
    return pd.DataFrame(rows)


def summary() -> pd.DataFrame:
    d = pd.read_csv(RESULT)
    for node, g in d.groupby("node_size"):
        print(f"\n  their program, node size {node}: {len(g)} folds, {int(g.n_trees.iloc[0])} trees, {int(g.n_iterations.iloc[0])} iterations; "
              f"mtry by iteration, fold {int(g.fold.iloc[0])}: {g.mtry_by_iteration.iloc[0]}")
        print(g[["fold", "pearson", "spearman", "r2", "fit_seconds", "train_exit_code"]].round(4).to_string(index=False))
        for m, label in (("pearson", "Pearson"), ("spearman", "Spearman"), ("r2", "R2")):
            print(f"    {label:9s} mean {g[m].mean():.4f} (sd over folds {g[m].std():.4f})")
    print("\n  their Table 1 (40,468 guides, 32,374 train): Pearson 0.5019, R2 0.2491   (Spearman is not reported)")
    return d


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--build", action="store_true", help="compile their program with mpicxx")
    ap.add_argument("--run", action="store_true", help="run their program on each fold")
    ap.add_argument("--node-size", type=int, nargs="+", default=[5], help="their --targetpartitionsize, one run per value")
    ap.add_argument("--trees", type=int, default=N_TREES)
    ap.add_argument("--iterations", type=int, default=N_ITERATIONS)
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--seed", type=int, default=41, help="the KFold seed, one run per invocation; 41 to 45 is the protocol every other arm on this matrix uses")
    ap.add_argument("--threads", type=int, default=10, help="threads of their program")
    a = ap.parse_args(argv)
    if a.build:
        build_ranger()
    if a.run:
        run(node_sizes=a.node_size, seed=a.seed, n_splits=a.folds, n_trees=a.trees, n_iter=a.iterations, threads=a.threads)
    if RESULT.exists() or not a.build:
        summary()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
