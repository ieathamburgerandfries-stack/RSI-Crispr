# FACER: reproducing the research

This guide continues the quick start in the [repository README](../README.md), which installs the model and runs the design tool. From there it takes you, one command at a time, to everything else the project can do: rebuilding the
features and the shipped models from the raw data, reproducing the headline numbers, running the comparisons with crisprHAL 2, BoostMEC and Noshay et al.'s iRF, and checking that nothing in the repository has drifted.
This folder holds the pipeline, the shipped models, every result file the pipeline wrote and the documents that state and defend what was found:

```
Runjia/
├── sgrna/        the pipeline, by function: build, features, harness, tuning, cohorts, controls, interpret, compare, cost, design, paper
├── models/       the shipped model `facer`, the unsearched `facer_default` the ablations are fitted under, and the lookup tables they need
├── results/      every tracked result file, in one flat folder
├── colab/        the GPU runs that had to happen on Colab
└── run_ext.sh, run_audit.sh      run any module with the environment it needs; the audit
```

| read | for |
|---|---|
| [`PROGRESS_REPORT.md`](PROGRESS_REPORT.md) | the claims, with the evidence and the limit of each |
| [`CODE_MAP.md`](CODE_MAP.md) | a tour of the code and every module, by the report section it supports |
| [`results/INDEX.md`](results/INDEX.md), [`results/RESULTS.md`](results/RESULTS.md) | every result file with the module that wrote it; each claim with its file and command |
| [`EXTENSION_LOG.md`](EXTENSION_LOG.md) | the working record: what was tried, merged and deleted, and why (deleted files are in git history) |
| [`PAPER_EDITS.md`](PAPER_EDITS.md) | the edits the paper still needs |

`../USE THIS!! FINAL_baseline_ecoli_sgRNA_model_5seeds.py` is the team's original baseline script (XGBoost, five seeds, Colab); this folder reproduces its figure as a check on every change, and
[`baseline_ecoli_sgRNA_model_swappable.py`](baseline_ecoli_sgRNA_model_swappable.py) is the same baseline with the model swappable (XGBoost, LightGBM, CatBoost, random forest, Ridge). The shared
repository also holds `Jacky/` and `Joshua/`, teammates' experiments. Large outputs (`*.npy`, `*.pkl`, reference genomes) are not versioned; see [`../.gitignore`](../.gitignore). FACER was called
SLICER until 1 December 2026, and the old name survives in git history.

Part 1 and steps 2.1 and 2.2 were run from a clean export of the tracked files (an empty `data/interim/`, the inputs of Part 1.1), and the files they write were compared with the stored ones; the times are those of one laptop
(Apple M5, 10 cores). The `pip install` commands were not re-run for this guide; the versions in them are those of the environments the steps were run in. Part 4 is run before every commit of this folder. The long runs (2.3 to 2.5) and
Part 3 are the commands recorded with the stored results and were run for the report (Part 3 again on 28 November, `EXTENSION_LOG.md` section 48), not for this guide.

| I want to | go to | you need | it takes |
|---|---|---|---|
| set up a machine that has only the code, and run all of Part 1 on it | [Part 1.0](#10-all-of-part-1-in-one-command) | the published matrix of 1.1, and nothing else | 3 min 28 s measured, plus the install |
| the same on a machine that cannot get the published matrix (the curated cohort, the models, the design tool) | [Part 1.0](#10-all-of-part-1-in-one-command) | nothing but the code | 2 min 28 s measured, plus the install |
| rebuild the features and the shipped models from the raw data | [Part 1](#part-1-rebuild-the-features-and-the-models-from-the-raw-data) | Part 0 and the inputs of 1.1 | about two minutes |
| reproduce the headline numbers | [Part 2](#part-2-reproduce-the-headline-numbers) | Part 1 | minutes to hours |
| run the comparisons with crisprHAL 2, BoostMEC and Noshay et al.'s iRF | [Part 3](#part-3-the-comparisons-with-crisprhal-2-and-boostmec) | a TensorFlow environment, Docker, Open MPI | minutes to hours |
| check that nothing in the repository has drifted | [Part 4](#part-4-check-the-repository) | Part 1 | minutes |

## Part 0: set up the rest of the pipeline

The quick start installed the five packages the model needs. The rest of the pipeline needs more, in the same environment (PyTorch is the largest download):

```bash
pip install lightgbm==4.7.0 catboost==1.2.10 shap==0.52.0 matplotlib==3.11.2 biopython==1.88 ViennaRNA==2.7.2 torch==2.14.1 joblib==1.6.0 psutil==7.2.2
```

With these and the five of the quick start, every third-party import under `sgrna/` resolves, except the TensorFlow side of Part 3 (its own environment, there) and the Colab helper `harness/notebook.py`. Parts 1 to 4 also need the raw data, which is not in the repository (Part 1.1), and are run through `run_ext.sh`, which sets the three environment variables the modules need:

* `RSI09_ROOT`: the project folder that holds `data/` and `external_data/` (Part 1.1). `run_ext.sh` takes the folder above the repository (`project/` here).
* `EXT_OUT`: where results are written, `Runjia/results`.
* `PYTHONPATH`: includes `Runjia`.

```bash
./run_ext.sh sgrna.<package>.<module> [flags]            # any module, by its dotted path; <project>/.venv/bin/python unless PY=... is set
./run_ext.sh sgrna.<package>.<module> --help             # the flags of that module, from the code
```

A wrong value for one of the three fails with a `FileNotFoundError` that does not say which, so use `run_ext.sh` rather than `python -m`. Every module's header lists its flags, what it reads and what it writes.
**Where results go:** the modules write to `Runjia/results/` (`EXT_OUT`), except the older ones (the head-to-head, transfer, CRISPRi and several fold checkpoints), which write to `<project>/results/`; the header of each module says which, file by file.

## Part 1: rebuild the features and the models from the raw data

This part rebuilds, from the raw inputs, every file the models and the experiments read. Each step below was run from nothing in an empty `data/interim/` and its output compared with the stored one: the files marked "same bytes" are
identical to the ones the results were made with.

### 1.0 All of Part 1 in one command

`./run_bootstrap.sh` is Part 1 from nothing: it puts the inputs of 1.1 in place and runs 1.2 to 1.7. It is for a machine
that has only the code -- a cloud container above all, where the clone arrives with no `data/` beside it. Five of the
seven inputs are fetched from three public repositories, each pinned to the commit this project read it at; one ships in
this repository; the seventh, Noshay et al.'s matrix, is a journal supplement with no fetchable URL, so pass that
yourself. Every input is then checked by SHA-256 against the file the stored results were made with, and the script
stops rather than build on one that differs.

```bash
./run_bootstrap.sh --check                                               # the state of all seven inputs; writes nothing
./run_bootstrap.sh --matrix <path-or-url-of-ecoli_feature_matrix.csv>    # the inputs, then 1.2 to 1.7
./run_bootstrap.sh                                                       # no matrix: the curated cohort, 1.4 to 1.7
```

**Without the published matrix.** Steps 1.2 and 1.3 exist to learn two lookup tables from it, and those two tables ship
in `sgrna/build/` (624 KB). With no `--matrix` the script copies them into `data/interim/` and runs 1.4 to 1.7 only, so
a machine that cannot get the supplement still builds the curated 33,567-guide cohort, the shipped models and the design
tool. Measured the same way on 12 December: **2 min 28 s**, `expanded_X.npy` **byte for byte** identical to the stored
matrix, the four model files **byte for byte** the committed ones, `curated_guide_index.csv` and `a_flank_curated.csv`
equal to **0.0** in every numeric column with every text column equal, and `expanded_meta.json` differing in one thing
only -- the `in_published` flag is absent, because that flag is which guides Noshay et al.'s matrix contains. What this
route does not give you is the published 13,880-guide frame: `guide_index.csv`, `base_X.npy`, `qct_columns.csv`, that
flag, and whatever reads them (`compare.headtohead`, the anchor of 2.1). The audit's own check that the two shipped
tables still equal what the build writes runs wherever `data/interim/` exists, so the shipped pair cannot go stale.

Flags: `--check`, `--matrix SRC` (a local path or an http(s) URL), `--inputs-only`, `--steps LIST` (`index decode curated
features models check`, and `cache` for the published-frame `.npy` of 2.1), `--full` (install the nine packages of Part
0 as well as the five the build needs), `--crisprhal-full` (clone crisprHAL's whole 144 MB, which Part 3 needs for their
published weights, instead of fetching only the two curated files the build reads), `--force` (replace an input that is
there and does not match). `PY=<interpreter>` names an interpreter instead of making `<project>/.venv`. The pinned
package versions are not written in the script: it reads them out of the `pip install` lines of
[the repository README](../README.md) and Part 0 above.

Run from a bare clone on 12 December, with `PY=` naming an interpreter so nothing was installed, it took **3 min 28 s**
end to end and fetched **41.6 MB** (the 198 MB matrix was copied from a local path). What it built was compared with the
stored files: the eight that 1.2 to 1.4 write are **byte for byte** identical, `curated_guide_index.csv` differs only in
that 29 score fields of 33,567 print one more significant digit (read back, all 33,567 compare equal and every other
column is equal in every row), `a_flank_curated.csv` is equal to **0.0** in all 348 columns, the four shipped model
files are **byte for byte**, and `design_check.csv` is equal to **0.0**. On the same
machine `interpret.importance --parts positions --steps audit` then rewrote its stored result byte for byte, and one
re-run arm of its ablation (seed 41, position 20, depth 4) matched the stored rows to **0.0** in Spearman and in the
leak accuracy.

It does not give you Part 4: `./run_audit.sh` reads interim files from cohorts Part 1 does not build (the first it asks
for is `data/interim/post_freeze/human/decoded.csv`), so the audit belongs where the whole of `data/` is.

### 1.1 The inputs

Create a project folder and put the inputs in it. `run_ext.sh` takes the folder above the repository as the project, so lay it out like this:

```
<project>/
├── RSI-Crispr/Runjia/                         this repository (run_ext.sh and `.venv` are looked up from here: <project>/.venv, or set PY=...)
├── data/raw/ecoli_feature_matrix.csv          Noshay et al. 2023's published matrix: 13,880 guides x 6,232 columns (198 MB), from the supplement of NAR 51:10147
├── data/reference/NC_000913.2.fasta           E. coli K-12 MG1655, 4,639,675 bp (NCBI NC_000913.2)
├── data/reference/genes_NC_000913.2.tsv       gene coordinates on the same build, 4,499 genes (needed by the gene-grouped experiments of Part 2)
├── data/reference/dinucleotide_shape_scales.tsv   ships in the repository as sgrna/features/dinucleotide_shape_scales.tsv; copy it here (`j_periodicity` reads it from here; `i_shape` falls back to the shipped copy)
├── sgrna/build/{qct_lookup_tables,v_column_mapping}.json   ship in this repository, and are what steps 1.2 and 1.3 learn from the published matrix; 1.0 copies them into
│                                               data/interim/ when there is no matrix, which is the only way to build the curated cohort without it
├── external_data/crisprHAL/                   github.com/tbrowne5/crisprHAL; the curated guides are data/WT-SpCas9_{training,testing}_data.csv (33,567 unique guides)
└── external_data/precise1k/data/annotation/gene_info.csv   github.com/SBRG/precise1k; the b-number of each gene, read whenever the curated index is loaded. Without it every
                                                b_number is None and the rest of the index is built anyway, so only family G needs it (1.5 and Part 2 run without it)
```

`data/interim/` is created by the steps below (several GB in all). Where each external input came from is recorded in `external_data/README.md` of the project folder; the experiments that use other data (Hi-C, GapR-seq, RegulonDB, dCas9 screens, eukaryotic datasets) name
theirs in their headers (`Reads:`).

### 1.2 Locate the 13,880 published guides on the genome (step 0)

```bash
./run_ext.sh sgrna.build.build_guide_index                # about 10 s
```

The published matrix names each guide by an ID and holds no sequence. The step decodes each 20-mer from the QCT columns, finds it in the genome (13,879 of 13,880 are located, 13,877 once), checks the PAM, and learns the QCT lookup tables.
Writes `data/interim/guide_index.csv`, `qct_lookup_tables.json` and `qct_columns.csv` (same bytes as the stored files).

### 1.3 Map the matrix's binary columns onto k-mers

```bash
./run_ext.sh sgrna.build.decode_v_columns                 # about 5 s
```

5,853 of the 5,887 anonymous `V` columns are one-hot (position, k-mer) indicators; this finds which, and verifies that the 20-mer rebuilds 100.000000% of 1,170,600 values. Writes `data/interim/v_column_mapping.json` (same bytes).

### 1.4 Locate and featurise the 33,567 curated guides

```bash
./run_ext.sh sgrna.build.curated_matrix                   # builds the curated guide index if it is missing, then the matrix; about 3 s
```

Reads crisprHAL's curated guides, locates each on the genome with 1,000 nt of flank on either side, and writes `data/interim/curated_guide_index.csv` and the matrix of 6,169 base columns, `expanded_X.npy` and `expanded_meta.json` (same bytes; the index equals the stored one in every value, the text of a few scores differs in the last printed digit).
`--force` rebuilds both.

### 1.5 Build family A for the curated guides

```bash
./run_ext.sh sgrna.build.build_features --cohort curated --families a_flank       # about 6 s; writes data/interim/features/a_flank_curated.csv
```

348 flank columns for each of the 33,567 guides (identical values to the stored file, maximum difference 0.0). Other families: `--self-contained` builds the ones that need only the genome (`a_flank`, `c_folding`, `d_mechanics`, `f_methylation`,
`h_offtarget`, `i_shape`, `j_periodicity`); `--all` needs the external data of the rest (`b_energy` the CRISPRoff repository, `d_supercoiling` GapR-seq, `e_nucleoid` Hi-C, `g_transcription` RegulonDB and PRECISE-1K).

### 1.6 Fit and save the shipped models

```bash
./run_ext.sh sgrna.design.train_model                     # about a minute: the published model, then the default
```

Selects the top columns (450 for the published model, 300 for the default) by a throw-away boosted-tree ranking, fits XGBoost on all 33,567 guides (`facer`: 4,000 trees, depth 5, learning rate 0.0127, the tuned configuration `d099x` with nothing moved; `facer_default`: 400 trees, depth 4, learning rate 0.05, the unsearched `champion` the ablations use, with nothing moved; seed 41) and writes `models/facer.{ubj,json}` and `models/facer_default.{ubj,json}`. Each model's settings are read back out of the search that chose them, so neither file can drift from its own justification.
The four files come out **byte for byte** the ones in the repository, so the shipped models are exactly what this step makes. `--model facer|default` fits one.

### 1.7 Check the design tool against the training data

```bash
./run_ext.sh sgrna.design.check_design                    # 600 random curated guides, a few seconds; writes results/design_check.csv
```

Given only the genome and the coordinates of 600 guides (294 on the minus strand), the tool must return the same protospacer, PAM and both flanks as the curated index, the same 6,517 columns and the same predictions: the maximum difference is 0.0 in every
check, and asking for each guide's cut site lists that guide at distance 0 in 600 of 600.

## Part 2: reproduce the headline numbers

All of these are cross-validation. Folds hold out whole genes (guides outside genes are grouped in 100 kb blocks), three seeds, so 15 folds; a fold is written to its result file as soon as it is done, and a rerun resumes from the rows that exist.
Every claim of the report, with the file that backs it and the command that produced it, is in [`results/RESULTS.md`](results/RESULTS.md).

**2.1 The harness reproduces its anchor (published matrix, 13,880 guides).**

```bash
./run_ext.sh sgrna.build.build_matrix --cache                              # 1 min once: the matrix as a float32 .npy
./run_ext.sh sgrna.harness.run_ablation --baseline-only --tag anchor_check     # about 2.5 min: XGBoost, top 300 columns, 5 seeds x 5 folds
```

Expected: R² 0.2934 ± 0.0022 and ρ 0.5272 ± 0.0022 (the stored baseline, `results/ablation_main.csv`, is 0.2937 and 0.5273; the frozen reference in `config.BASELINE` is 0.2937 and 0.5278). A change to the pipeline that moves this by more than about
0.001 has changed something. (With `config.SELECTOR = "lightgbm"`, which ranks the columns three times faster, the anchor is R² 0.2897 and ρ 0.5251, `ablation_lgbmsel.csv` in the project's own `results/`, not tracked here: for exploratory sweeps only.) The file lands in `<project>/results/ablation_anchor_check.csv`.

**2.2 Family A at the tuned settings (curated guides).** One seed, one fold, four model settings, with and without family A:

```bash
./run_ext.sh sgrna.cohorts.tuned_ablation --design family_a --seeds 41 --folds 1       # about 3 min
```

Fold 0 of seed 41 gives ρ 0.5655 for the 20-mer alone and 0.7142 with family A at the default settings, equal to the stored rows (`results/family_a_at_tuned.csv`). Without `--seeds` and `--folds` it runs the 15 folds of the one protocol
(+0.1563 at the default settings, +0.1697 at the tuned ones) and writes `results/family_a_at_tuned_summary.csv`. Run it with all four arms: the summary step needs every arm of the design, and fails after the fits if `--arms` names fewer.

**2.3 The window and the flank.** `./run_ext.sh sgrna.interpret.flank_scale` (seed 41: window width, resolution, displacement), then `--parts resolution --seeds 42 43` and `--parts full --seeds 42 43`, gives the +0.161 and its shape
(highest at 200 nt of 14 symmetric windows, fading over about 3 kb).

**2.4 The controls.** `./run_ext.sh sgrna.controls.family_a_controls --parts shift` (the circular-shift null), `sgrna.controls.sealed --parts holdout` (genes no step ever saw), `sgrna.controls.mappability_stratum` (repeats, mappability, read depth).

**2.5 The tuning.** `./run_ext.sh sgrna.tuning.tune_ecoli --stage 1 --draws 200`, then `--stage 2 --top 15` and `--confirm`; the replication on a second gene split is `--split 2`. A long run (stage 1 fits 200 configurations on five gene-grouped folds); the header lists every flag. The tuned settings it chose are
stored in `results/tune_configs.json`, which `train_model` reads, so Part 1.6 does not need this step.

**2.6 Where the rest is.** Each result file has one module that writes it; [`results/INDEX.md`](results/INDEX.md) lists every file with that module, and [`CODE_MAP.md`](CODE_MAP.md) lists every module with its flags in the file's own header.

## Part 3: the comparisons with crisprHAL 2 and BoostMEC

crisprHAL 2 is a TensorFlow model and needs its own environment; BoostMEC needs Docker for the authors' own pipeline. From `Runjia/`, make the TensorFlow environment (CPU only) beside `.venv` in the project folder and clone crisprHAL:

```bash
python3.12 -m venv ../../.venv-crisprhal
../../.venv-crisprhal/bin/pip install tensorflow==2.19.1 keras==3.15.1 numpy==2.1.3 pandas==3.0.6 scipy==1.18.1 scikit-learn==1.9.1 h5py==3.16.0
git clone https://github.com/tbrowne5/crisprHAL ../../external_data/crisprHAL        # skip if Part 1.1 already put it there
```

It is the interpreter for the crisprHAL 2 side of `sgrna.compare.vs_crisprhal` (conditions `hal-espcas9`, `hal-wt`, `transfer-tf`), `sgrna.compare.crisprhal_runs`, `sgrna.interpret.hal_readout`, the crisprHAL 2 half of `sgrna.interpret.vs_crisprhal_interpret` and `sgrna.cost.latency --parts hal-model hal-e2e`; select it with `PY=../../.venv-crisprhal/bin/python`, as below.

**FACER against crisprHAL 2.** `sgrna.compare.vs_crisprhal --condition ...` has one condition per comparison; the ones that need TensorFlow (`hal-espcas9`, `hal-wt`, `transfer-tf`) are run with the other interpreter:

```bash
./run_ext.sh sgrna.compare.vs_crisprhal --condition final-facer                                          # FACER on crisprHAL 2's own splits
PY=../../.venv-crisprhal/bin/python ./run_ext.sh sgrna.compare.vs_crisprhal --condition hal-espcas9         # crisprHAL 2's released weights on the same data
./run_ext.sh sgrna.compare.vs_crisprhal --condition final-compare                                         # the paired difference and its bootstrap interval
```

The retraining of crisprHAL 2 on this project's folds (`sgrna.compare.crisprhal_runs --run rerun|tune|width`) is a long run on a CPU (full 48-epoch fits) and is also run with `PY=../../.venv-crisprhal/bin/python`; the GPU scripts it replaces are in `colab/`.
The full list of conditions, with the file each writes, is the header of `sgrna/compare/vs_crisprhal.py`.

**FACER against BoostMEC.** BoostMEC (Zarate et al. 2022) is run three ways, one `part` at a time (`sgrna/compare/boostmec.py` lists them): its released model in Python (`oracle`, `size`, `inference`, `fit`), its own Docker image run unmodified
(`inspect`, `check`, `time`, `stages`, `rnafold`, `cohort`), and retrained as its authors trained it (`released`, `search`, `compare`, `report`). The image is `oazarate/boostmec:latest` (amd64; on Apple silicon it runs under emulation) and its
repository is cloned to `<project>/external_data/BoostMEC/repo`. Running the unmodified pipeline on all 33,567 guides reproduces the stored features and predictions byte for byte.

**FACER against Noshay et al.'s iRF.** Their program is the C++ iterative random forest named in the Data Availability section of Noshay et al. 2023 (github.com/jailGroup/RangerBasediRF). It includes `mpi.h` unconditionally and runs its iterations only in its MPI branch, so it needs an MPI before it can be built:

```bash
brew install open-mpi                                                                      # macOS; on Linux install Open MPI with your package manager (not tried)
git clone https://github.com/jailGroup/RangerBasediRF ../../external_data/RangerBasediRF
./run_ext.sh sgrna.compare.noshay_replicate --build                                        # compiles it with mpicxx, about 10 s
./run_ext.sh sgrna.compare.noshay_replicate --run --node-size 5 50                         # about 35 minutes: 1,000 trees, 10 iterations, five folds, at each node size
```

It runs their program with the command line of their own driver on the same five random folds (seed 41) of the published 13,880-row matrix and writes `results/noshay_original.csv`: mean ρ 0.4819 at node size 50 and 0.4753 at 5 (their paper gives no node size; their driver's default is 5, its example 50).
Their program exits with signal 6 at the end of every training run, inside `MPI_Finalize` under Open MPI 5, after it has written its forest; the exit code (134) is recorded and the fold is accepted only if the files exist. A refit with the same seed gives identical figures.

**Cost.** `sgrna.cost.latency --parts ...` times scoring a guide (model, featuriser, end to end, per locus); on a quiet machine FACER scores a guide in tens of microseconds to 1.4 ms depending on the path, and is 10.2 MB.

## Part 4: check the repository

```bash
./run_audit.sh                      # about 6 minutes: recompute every number the report quotes from the file that produced it; exits 1 on any mismatch
./run_audit.sh --reproduce          # about 15 minutes: re-run the resumable modules against a scratch copy of results/ and fail if a tracked file changes by a byte
./run_ext.sh sgrna.paper.import_check     # every module imports and importing writes nothing; no undefined name, bad call or duplicate; every header names its flags
./run_ext.sh sgrna.paper.doc_refs         # every module, path and script that a document names exists
./run_ext.sh sgrna.paper.code_map         # regenerate the tables of CODE_MAP.md and results/INDEX.md
```

The audit also runs the import check and the reference check, so `./run_audit.sh` alone is enough before a commit. After moving or merging a module: `git mv`, run these, and add a case to `sgrna/paper/reproduce.py` so the merge is tested against the file it replaced.

## If something goes wrong

| you see | cause | fix |
|---|---|---|
| `FileNotFoundError` for a path under `data/` or `external_data/` | one of `RSI09_ROOT`, `EXT_OUT`, `PYTHONPATH` is wrong, or an input of Part 1.1 is missing | run through `run_ext.sh`; check the project folder is the one above the repository |
| `v_column_mapping.json not found -- run decode_v_columns first` | step 1.3 not run | run 1.3 before 1.4 |
| `curated_guide_index.csv not found` | step 1.4 not run | run 1.4 |
| `ModuleNotFoundError: tensorflow` or `keras` | a crisprHAL 2 condition run in the main environment | prefix the command with `PY=../../.venv-crisprhal/bin/python` |
| `ModuleNotFoundError: lightgbm`, `catboost`, `shap`, `matplotlib`, `Bio` or `torch` | only the five packages of the quick start are installed | run the `pip install` of Part 0 |
| `ModuleNotFoundError: RNA` | ViennaRNA missing (family C and the energy columns) | `pip install ViennaRNA==2.7.2` (Part 0) |
| `these are there and are not the files the stored results were made with` | an input was replaced, truncated or is a different release | `./run_bootstrap.sh --check` names it; `--force` replaces it |
| the audit stops at `data/interim/post_freeze/human/decoded.csv` | `./run_audit.sh` on a machine set up by Part 1.0 only | run the audit where the whole of `data/` is; Part 1.0 builds the curated cohort, not the human, transfer and post-freeze ones |
| a result file differs from the stored one by the last digit | different library versions, or a CSV rewritten by pandas | compare numerically, as `./run_audit.sh --reproduce` does (it states which cases are bytes and which are 1e-14) |
