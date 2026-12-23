# Code map

What the code in this folder is, how it is organised, and which part of the report each module supports. It is written for a reader who has not seen the project, such as a judge or reviewer, and has two halves.
The first is a hand-written tour: the project in a paragraph, the ten blocks of code the report's claims depend on, how a module is laid out, how to run one and what to keep in mind when changing one. Every number in it
appears in the project's own documents (a check in `./run_audit.sh` enforces that). The second half, between the two markers further down, is **generated from the code** (`./run_ext.sh sgrna.paper.code_map`): a table by the
report section each module supports and one table per package. The audit fails if a module is missing from it, so it cannot drift from the files. To install and run the model, read the [repository README](../README.md), and [`README.md`](README.md) to reproduce the research; what was deleted is in git history (`git log --diff-filter=D --name-only`), and what looks removable and is kept is under "What looks removable and is kept" below.

## The project in one paragraph

A 2023 resource published 6,232 features for 13,880 *E. coli* CRISPR guides, but not the guide sequences, so it could not be used on a new target.
The code (1) decodes that matrix back into DNA, (2) finds that the DNA *around* the cut site, which Cas9 does not read, carries the largest
signal in the data, (3) attacks that finding with controls until it survives, (4) builds a small, fast model that matches and, once tuned, beats the
state-of-the-art predictor crisprHAL 2, (5) measures how much of the signal can be predicted at all, and (6) characterises what the signal is made of.

## Terms used

- **ρ** is the Spearman rank correlation between predicted and measured guide efficiency: 1 is a perfect ranking, 0 is none. Ranking is what a guide designer acts on.
- **The published matrix** is the 13,880-guide resource the project started from; **the curated cohort** is crisprHAL's 33,567-guide cleaned version of the same screen, which the models train on.
- **Flank** is the DNA on either side of the 20-nt guide target; **PAM** is the short motif Cas9 needs immediately after it.
- **An ablation** adds or removes one group of features and measures the change in ρ on identical folds. **Gene-grouped cross-validation** keeps all guides of a gene on the same side of the split.
- **Finding N** refers to the numbered findings in `PROGRESS_REPORT.md`.

## How the pieces fit

```
published matrix: 6,232 columns, no sequences
        |  1. decode                           sgrna/build
        v
20-mers, located on the genome (NC_000913.2)
        |  2. read the DNA around each cut     sgrna/features/a_flank.py
        v
+348 flank-composition columns  --->  3. leakage-safe cross-validation harness   sgrna/harness
                                          |
              4. controls (is it real?)   |   5. model vs crisprHAL 2 (accuracy and cost)
              6. explanation  7. ceiling |   8. what the signal is  9. ideas that failed
                                          v
              10. an audit re-computes every number the report quotes
```

## The shape of the code

Organised by what each module is *for* and not by when it was written; the exact totals are the first line of the generated section below. Results are the one place the date shows: `results/` is one flat folder, each file named after the module that writes it.

| layer | where | what it is |
|---|---|---|
| **the pipeline** | `sgrna/build`, `features`, `harness` | The library. Decode the published matrix into a 20-mer, locate every guide on the genome, build the feature families (and the array featurisers that make scoring fast), and run a leakage-safe cross-validation harness. Nothing here answers a scientific question by itself. |
| **the experiments** | `sgrna/tuning`, `cohorts`, `controls`, `interpret`, `compare`, `cost` | One module per question. `tuning` is the hyperparameter search; `cohorts` the ablations and ceilings; `controls` the nulls and audits; `interpret` what the model uses and what the signal is made of; `compare` everything set against something else (crisprHAL 2, BoostMEC, other organisms, other assays); `cost` what it takes to run. They back Findings 1 to 7, Part 5 and the appendices. |
| **the tool** | `sgrna/design` | What the project is for: a genome and a cut site in, the SpCas9 guide FACER predicts will cut best there out, with the family A table for any genome and the checks that both read the same DNA as training did. |
| **the tooling** | `sgrna/paper` | The audit, the figures, the import and reference guards, and the generator of this map. |

Plus `colab/` (the GPU runs that had to happen on Colab), `models/` (the shipped model, the artefacts minted only to be measured, and their lookup tables), `results/` (every number the report cites, as CSV) and the documents: `PROGRESS_REPORT.md` (what is claimed),
`EXTENSION_LOG.md` (the working record, including what was merged and deleted and why) and this file.

**Why there are many files, and fewer than there were.** The report makes many claims and each was tested with its own controls: a claim, its null, its shuffled control and its robustness check are separate questions, and each is the
provenance of a sentence in the report. An audit of the whole folder (22 November 2026) found almost no dead code, because the report names each experiment's result and the audit checks the number. It also found
clusters of modules that ran one pipeline with a different arm table, fold scheme, split seed or model (`EXTENSION_LOG.md` section 33). The rule is one module per question and one flag per variation: those clusters are now one module
each, with the variations as parts, conditions or flags (`flank_scale --parts window partition resolution displacement asymmetric`, `vs_crisprhal --condition ...`, `boostmec <part>`), and every merge was checked by re-running the merged command
against the result file it replaced (`EXTENSION_LOG.md` sections 41 to 48). What stays separate is one analysis each with no shared pipeline. If the folder should be smaller, the lever is the report's scope, not tidying: see the by-section table below.

## The ten blocks

### 1. The decoder: an opaque matrix back into DNA *(Finding 1)*
`sgrna/build/qct.py`, `sgrna/build/decode_v_columns.py`, `sgrna/build/featurise.py`, `sgrna/build/build_guide_index.py`, `sgrna/build/genome.py`

The published matrix names each guide only by an ID. One per-position quantum-chemical column takes exactly four values across all guides, the
valence-electron counts of A, C, G and T, so the 20-mer can be read straight back out. 5,853 of the 5,887 anonymous binary `V` columns turn out to be
the one-hot (position, k-mer) indicators for k = 1 to 4. Every decoded guide is checked by finding it in the genome with an NGG PAM in the right place.
**Result:** 6,169 of 6,232 columns (99.0%) regenerate from a bare 20-mer, verified to 100.000000% of the 3.08 million values rebuilt for 500 guides and of the 85.6 million over all 13,880 guides, and 13,879 of
13,880 guides are located. Any guide can now be featurised, and imported feature families that are functions of the guide could not have added information.

### 2. Family A: features from the DNA around the cut site *(Finding 2)*
`sgrna/features/a_flank.py` (the other ten families, B to J, are in the same folder; several show standalone gains, which the report explains as restatements of family A's composition, of the guide itself, or of gene dosage and strand, not as new information: Appendix B3 and Findings 3 and 8)

For each guide the code reads up to 1,000 nt either side, in the guide's orientation, and builds 348 columns: the identity of the nearest bases
on each side, the paper's own quantum-chemical tables extended past the guide, and window summaries (GC fraction, purine fraction, longest
homopolymer, mean and spread of four descriptor series) over the nearest 50, 250, 500 and 1,000 nt. The windows are nested, so each profile is computed once.
**Result: +0.161 ρ on the curated cohort** (whole genes held out, three seeds; +0.164 on random rows), +0.156 measured on genes no step of the pipeline had seen, and +0.080 on the published matrix. It is a smooth
compositional gradient, not a motif, and it is the largest effect in the project.

### 3. The harness: what every number is measured through *(throughout; Appendix B)*
`sgrna/harness/run_ablation.py`, `sgrna/cohorts/curated_ablation.py`

One rule governs it: **every fit happens inside the training fold**, including the imputation, the ranking of columns and the choice of the top 300 by
gain. An "ablation" is the same rows, folds and model with only the columns changed, so each difference is paired fold by fold. Folds are
grouped by gene (and in some runs by 100 kb block), so a position-based feature cannot score by recognising a locus. Five seeds by five folds; each fold is
written to disk as it finishes. Every claim in the report is a paired difference measured this way.

### 4. The controls: why +0.161 is not an artefact *(Finding 2; Appendix A)*
`sgrna/controls/family_a_controls.py` (`--parts shift`, `windows`, `rows`, `chi`), `sgrna/controls/sealed.py` (`--parts holdout`, `gene`, `crossscreen`, `organism`), `sgrna/controls/selector_audit.py`,
`sgrna/controls/diagnose.py` (`--what floors`), `sgrna/interpret/flank_signal.py`, `sgrna/controls/fold_distance.py`, `sgrna/controls/mappability_stratum.py`

Each of these is an attack on the result, not a confirmation of it.
- **Circular-shift null.** Re-assign each guide the flanks of a position offset around the chromosome. Composition, smoothness and every column's distribution are preserved
  exactly; only the correspondence to the guide is broken. A single offset would be ambiguous, because chromosome-scale GC structure could survive a short one, so the code sweeps
  the offset and reads off how fast the gain decays: a 1 kb shift retains 8% and shifts of 10 kb or more retain none. The effect is local to about a kilobase.
- **Sealed-gene hold-out.** Re-derive every mechanisable choice on a development pool only, then score once on genes no step ever saw. The sealed-gene drop in family A's gain is **+0.0087**, small and not shown to be adaptive overfitting (whole-gene folds inside the pool remove only +0.0007 of it).
- **Permutation floor.** Shuffled flank rows (the harness's `--permute` arm, summarised by `diagnose.py --what floors`) score 0.5264 against a 0.5272 baseline, so the floor is zero.
- **Target-GC strata.** Conditioning on the target's own GC raises the effect (+0.044 to +0.082 on the published matrix), so it is not target GC in disguise.
- **Sequence distance.** The minimum Hamming distance between any validation and training guide is 3, with no identical guide across any split. The same statistic recovers a known
  duplicate-guide leak in the human matrix at 39.1%, which is the positive control.
- **A sealed organism.** The tuned settings were chosen on *E. coli* genes; trained on all of *E. coli* and scored zero-shot on the *C. rodentium* screen, which no choice ever saw, the tuned model still beats the frozen champion by +0.0172 (0.7160 against 0.6986).

### 5. The model against crisprHAL 2: accuracy, then cost *(Part 5, the head-to-head)*
`sgrna/compare/headtohead.py`, `sgrna/tuning/tune_ecoli.py`, `sgrna/compare/vs_crisprhal.py` (`--condition final-facer`, `hal-espcas9`, `final-compare`); for the cost half, `sgrna/build/a_flank_fast.py`, `sgrna/build/base_fast.py`, `sgrna/build/flank_locus.py`, `sgrna/cost/latency.py`

**Accuracy.** The final FACER model, as shipped, leads crisprHAL 2, as released, by **+0.023 to +0.029 ρ** on both of crisprHAL 2's own splits. The comparison is run under four conditions, because the answer depends on which is held equal. On our folds, with both models tuned here, FACER leads by +0.0172. On a different assay neither model was trained on (a boundary of the claim, not a like-for-like comparison), crisprHAL 2 leads by +0.026.
The tuning is designed so that it cannot fool itself: genes are split once into DEV (70%) and CONFIRM (30%), a random search runs on DEV only, and the winners are scored on genes never used to choose anything,
giving **+0.014 ρ**, which replicates on a second split. Before tuning, no difference was detected against crisprHAL 2's released weights (Δρ +0.0021, 95% CI [−0.0031, +0.0072]), and the model fits 81 times faster on the same laptop.

**Cost: 1.41 ms, then 0.093 ms, then 0.036 ms per guide.** The original featuriser walked every nucleotide in Python, which was 1.33 ms of the 1.41 ms it cost to score a guide. The array rewrite produces the same 348 columns, identical on all
33,567 guides. The per-locus version goes further. Neighbouring guides read almost the same DNA, so it scans a stretch of chromosome once into cumulative tracks; every window statistic then
becomes a subtraction, and the one column that is not a sum (the longest homopolymer run) becomes two lookups in a sparse table. It matches the rewrite to 4.6 × 10⁻¹². End to end the model scores a guide in
0.093 ms, and 0.036 ms when designing across a locus, which is 15 to 25 times faster than crisprHAL 2 on one CPU thread for the unsearched configuration, and faster again when designing across a locus (on a Colab T4, crisprHAL 2 costs 3.9 times FACER's laptop path from raw contexts, on two machines: `EXTENSION_LOG.md` section 33).

### 6. Can the model be explained? Redundancy, importance and headroom *(Findings 4 and 5)*
`sgrna/interpret/importance.py`, `sgrna/interpret/representation.py`, `sgrna/interpret/compact_model.py`, `sgrna/interpret/vs_crisprhal_interpret.py`, `sgrna/interpret/hal_readout.py`

Because 99% of the columns restate the same 20-mer, which column a model credits is close to arbitrary. Across model families the library-default importance agrees between models at only **0.050** per column;
SHAP agrees at 0.496 (0.800 per block), so the project reports SHAP, at block level only. `representation.py` shows that the 412 portable columns reproduce the full 6,232 (a difference of
−0.00003 ρ), and that the model is **out of material**: no column it was given correlates with its residuals above 0.028, while family A, held back, correlated at 0.147. The test flagged family A *before
family A existed*, which is its positive control. `compact_model.py` then removes the redundancy on purpose: on 80 guide indicators plus 24 flank composition columns (88% of the full model's ρ) SHAP agrees between model families at 0.87 per column, against 0.50 on the full matrix, and reads out the model-free design rules, so the instability is the redundancy and not the models. `vs_crisprhal_interpret.py` (its crisprHAL 2 half, `hal_readout.py`, runs in the TensorFlow environment) then puts FACER and crisprHAL 2's released network through the same four tests, with the predictions written first: FACER's attributions are the more faithful (sensitivity-*n* 0.961–0.971 against 0.860–0.881), and on stability under refitting, agreement with the model-free map and compressibility the two are tied or crisprHAL 2 is ahead, so FACER is interpretable and is not shown to be more interpretable than crisprHAL 2.

### 7. The ceiling: how much can be predicted at all *(Finding 6)*
`sgrna/cohorts/ceiling.py` (`--parts measured table`)

crisprHAL publishes its per-replicate counts. Pairing each Cas9 replicate with its matched dead-nuclease control gives two independent estimates of the same quantity, which agree at ρ 0.8097;
Spearman–Brown gives the released score's reliability (0.8948), and its square root is the highest ρ any predictor can reach: **0.946** [0.944, 0.947]. The field's "~0.7 upper limit" drops both the square
root and the averaging step; corrected, its own numbers give 0.91 to 0.93, so models at ρ ≈ 0.70 are at about 75 to 77% of what is attainable, not at the top. `--parts table` tabulates the correction
for any replicate agreement.

### 8. What the signal is made of *(Finding 7, after the freeze)*
`sgrna/interpret/mechanism.py`

Because model importance is unreliable here (block 6), nothing in this block reads importance off the model. The code uses partial correlations computed from sequence and label directly, a resolution ablation,
and a depth-2 model whose splits are the pairs. **Results:** the effect is GC, not purine; it is side-symmetric (the two sides agree to within 0.026); it has a single length scale of 250 to 500 nt with no structure
finer than about 250 nt, so four columns (GC and purine over the whole kilobase on each side) carry about three quarters of it; and it interacts with the PAM-proximal seed. Separately, the guide's own position-by-base preferences are uncorrelated between
*E. coli* and human (ρ = −0.052), and 15 of 27 jointly significant cells invert. `eukaryote_rules.py` repeats the comparison on eleven public datasets from human, mouse and zebrafish: the inversion is **bacteria against eukaryotes** (mouse and human maps agree at +0.56, *E. coli*'s agree with none of them), and a model trained on human guides keeps about 70% of its accuracy on mouse guides.

`mechanism.py --test h1 h2 h3` then asks what the *response* to that composition looks like, with each prediction written into the file before it was run. Of three, two held (the flank's effect is steeper beside a favourable seed base, and PAM density does not carry it) and one failed, which was the informative one: pooled across the genome the response to flank GC is not a slope but a **step at the AT-rich end** (the lowest tenth of guides, below 44.4% GC, sit 3.10 label units lower, and nothing varies above it), with a gentler graded component inside genes. The report turns this into four hypotheses with the test that would settle each; the leading one is that nucleoid proteins shield AT-rich DNA, which needs an occupancy track that is not on disk.

### 9. Ideas that were tested and failed, and why that counts *(Appendix B4)*
`sgrna/features/geom.py`, `sgrna/cohorts/shape_ablate.py`, `sgrna/cohorts/tuned_ablation.py` (`--design local_sequence`), `sgrna/compare/lit_followups.py`

DNA shape and 3D structure were tested in the form an earlier null had left open: vectors with direction, including a rigid-body reconstruction of the helical path from the six step parameters. They add −0.0008 to +0.0006 ρ over family A,
and their standalone gains are composition (shuffling the flank keeps them). `tuned_ablation.py --design local_sequence` closes the question for any local shape predictor by handing the model the inner ±50 nt directly: it adds
+0.0002 ρ. Two methods taken from the published literature, a mixed-effect model and a
binarised classifier, were also null, each with a mechanism. The shape null was re-run at larger model capacity and against shuffled-flank controls before being believed.

### 10. The audit: how every quoted number is checked *(throughout)*
`sgrna/paper/verify_numbers.py`, `sgrna/paper/figures.py`, `sgrna/paper/import_check.py`, `sgrna/paper/doc_refs.py`, `sgrna/paper/code_map.py`

`verify_numbers.py` recomputes each number the report quotes from the result file that produced it and compares at the precision quoted; it exits non-zero on any mismatch (several thousand checks, the count is the last line of its output). It has repeatedly caught the authors' own
transcription and rounding errors. Smaller guards sit beside it: every module imports and importing writes nothing, no name is read that is bound nowhere, no call fails to fit its function, and the header of every module names every flag, environment variable and run line the code has (`import_check.py`); every module, path and script a document names exists (`doc_refs.py`); every module is in the generated tables below (`code_map.py`); the numbers in this document all appear in the project's other documents; and `./run_audit.sh --reproduce` re-runs the resumable modules and fails if a tracked result changes by a byte (`reproduce.py`). `figures.py` builds the seven publication
figures to ACS specification from the result files.

## How to read a module

The top of every file is its documentation, in the same order in every file.

1. **The first sentence** is the module's line in the tables below. For an experiment it states the finding or the question.
2. **The prose** gives the question, what was expected before the run, what the result means and where the report cites it.
3. **The usage block** closes the docstring. `Run:` gives the command lines. `Flags:` names every option, positional argument and environment variable with what it changes and its default; a module with parts, conditions or arms lists each
   on its own line with the file it writes. `Reads:` and `Writes:` name the files. A module that is only imported has `Library:` (who imports it) and `Provides:` (its public functions) instead.
4. **The code** does the experiment through the shared harness (`harness/run_ablation.py`, or `tuning/tune_ecoli.py` for the tuned model), with folds written to `results/` as they finish so a crash loses one fold, not a run, and has a
   `__main__` guard so that importing a module does nothing.

The audit enforces the last two points: `paper/import_check.py` fails if a module does not import cleanly or its header leaves out a flag, an environment variable or its run line, so the lists at the top of the files cannot fall behind
the code. `./run_ext.sh sgrna.<package>.<module> --help` prints the options from the code itself.

## How to run something

```bash
./run_bootstrap.sh --matrix <path-or-url>                   # on a machine with only the code: fetch the inputs, then run all of Part 1
./run_ext.sh sgrna.build.a_flank_fast                       # any module, by dotted path; sets the three variables it needs
./run_ext.sh sgrna.cohorts.curated_ablation --all           # the experiments run the same way
./run_audit.sh                                              # recompute every number the report quotes from its file
./run_audit.sh --reproduce                                  # re-run the resumable modules and fail if a tracked result changes
```

`run_ext.sh` exists because the modules need `RSI09_ROOT` (the folder holding `data/`), `EXT_OUT` (where results go) and `PYTHONPATH` set together, and getting one wrong fails with a `FileNotFoundError` that does not say which.
`run_bootstrap.sh` exists because a clone holds no data at all: it fetches what is public, pinned and hash-checked against the files the stored results came from, takes Noshay et al.'s published matrix from wherever you have put it -- or, with no `--matrix`, uses the two lookup tables that ship in `build/` and builds the curated cohort without it -- and then runs Part 1 through `run_ext.sh`, so nothing about the environment is written twice.
`mirror_to_shared.py` is the supported way to copy this folder to the shared repository; the `sync_to_shared.sh` copier that
preceded it, which did none of its checks, was deleted from the project on 7 December. The
shared repository sits beside the fork as `../RSI-Crispr`, re-cloned on 8 December after a week without it (`EXTENSION_LOG.md`
sections 75 and 81); if it is missing, `git clone https://github.com/smal-boi/RSI-Crispr.git ../RSI-Crispr` restores it, and the
tool reads the last mirrored fork commit from that clone's own history, so a fresh clone is enough. The step-by-step guides are the [repository README](../README.md) (install, design a guide) and [`README.md`](README.md) (rebuild, reproduce, audit).

## Settings and caveats for anyone changing code

* **Importance is SHAP, not split gain.** `interpret/importance.shap_importance` is what `interpret/importance.py` and `harness/evaluate.py` call; both accept `--importance native` for the historical gain figures. Across seven model families gain-based
  rankings agree at rho 0.05 per column against 0.50 for SHAP, and gain credits a column for being binary. No gain plot belongs in a paper from here.
* **`config.SELECTOR`** picks the model that ranks columns before the champion is fitted. The default `"xgboost"` is the unsearched configuration's choice; `"lightgbm"` is 3x faster and ranks as well, but moves the anchor from R² 0.2937 / rho 0.5278 to
  0.2897 / 0.5251. Exploratory sweeps only.
* **Two configurations, two libraries.** The 13,880-row anchor uses XGBoost as predictor, which reproduces Noshay et al.'s figure. The curated head-to-head modules default to LightGBM as predictor (`--model lightgbm`) with XGBoost still
  selecting, and the main hyperparameter search in `tuning/` ran on LightGBM. They agree within 0.001 wherever both were run, but a number from one is not a number from the other.
* **Grouped cross-validation is not optional for positional features.** About 20 guides sit in every gene, so plain `KFold` lets a model score by recognising a locus. Report anything positional (K, E, G) under `arc5` or a blocked
  scheme (`run_ablation.GROUP_CHOICES`, `load_groups`).
* **A family's gain is an increment over a base, not a contribution.** Test each family alone, stacked and against permuted columns, or a gain may re-parameterise something already in the matrix (Appendix B3).
* **`cross_validate` resumes from `results/folds_<tag>.csv`.** A recorded fold is skipped, which lets a long run survive a dropped session and is also how a cached result was once replayed into a control arm that never ran. Give every arm
  a tag unique in every distinguishing parameter, not just its first word (`cui_screen._slug`). `--force` of `run_ablation` does not refit folds already recorded; delete the rows to recompute them.
* **Coordinates.** RegulonDB reports positions on U00096.3; the genome here, the GapR-seq tracks and the Bikard screen use U00096.2, up to ~2 kb apart. `g_transcription` re-locates each promoter by its 80-nt RegulonDB sequence instead of
  lifting over. Do not mix the two.
* **After moving or editing a module:** `git mv`, then `./run_ext.sh sgrna.paper.import_check`, `./run_ext.sh sgrna.paper.doc_refs` and `./run_audit.sh`, and regenerate this map with `./run_ext.sh sgrna.paper.code_map`. The tables below and
  `results/INDEX.md` are generated; the audit fails if they omit a module or result file. After merging modules, add a case to `sgrna/paper/reproduce.py` so the merge is checked against the file it replaced.

## What looks removable and is kept

A module or result file stays if **any one** of four things holds, and goes only if none does: (1) `PROGRESS_REPORT.md`, `results/RESULTS.md` or a README names it, or names a result file it writes; (2) the audit (`paper/verify_numbers.py`, `figures.py`) reads it; (3) a module that stays imports it, launches it or reads a file it writes, including files whose names are built at run time (`mix_configs_{kind}.json`, `folds_<tag>.csv`), which a text search cannot see; (4) a teammate's document cites it as evidence (`Jacky/EXPERIMENT_CATALOG.md` indexes much of `results/`). In the sweep of 22 November 2026, of 151 modules and 253 tracked result files only a handful failed all four: the code base is roughly a hundred one-question scripts, each the provenance of a claim, and the problem was navigability rather than dead code. What was deleted is in git history (`git log --diff-filter=D --name-only`); this table records what stays although it looks removable, so that the next sweep does not repeat the reasoning.

| item | why it looks removable | why it stays |
|---|---|---|
| `baseline_ecoli_sgRNA_model_swappable.py` and the top-level `USE THIS!! FINAL_baseline_ecoli_sgRNA_model_5seeds.py` | referenced by no code | the teammates' original baseline, and the place the report says `N_FEATURES = 300` and the champion settings were inherited from (Part 4's decision register): provenance, not clutter |
| `results/rederived/`, `results/rederivation_check.csv` | duplicates of seven `results/*.csv` files | the originals' producers were lost; `controls/rederive.py` rebuilt them, and this is the evidence that they agree |
| `results/folds_human_*.csv`, `folds_humangc_*.csv`, `folds_base_plus_*.csv` (12 files, each under 1 KB) | no document of the report names them and no module reads them | the harness's per-fold records of the human experiments that `Jacky/EXPERIMENT_CATALOG.md` lists as load-bearing (the human ladder, the chromatin tier, the GC+GC² ablation): a teammate's evidence, not this report's claims |
| `results/mix_*_stage1.csv`, `mix_configs_*.json`, `tune_stage1.csv` | 100 to 270 KB search logs nobody cites | `mix_ecoli` and `tune_ecoli` read them by names built at run time, and the latency benchmark times the report's "mixed ensemble" row from them |
| `sgrna/tuning/mlp_worker.py` | imported by nothing | launched as a subprocess, to keep PyTorch out of the XGBoost process (they hang together on macOS) |
| `results/importance_model_pairs.csv`, `_methods.csv`, `_blocks.csv` (`interpret/importance.py`) | no document names them, and they existed only in the untracked main-project folder | Finding 5's headline table is their output: agreement between models' importances, 0.050 / 0.258 / 0.496 per column for the default, permutation and SHAP. The table is the five *tree* families (SHAP is undefined for the linear models), not seven as its caption once said |
| `results/geom_importance.csv` (`cohorts/shape_ablate.py`) | no document names it | the report's Appendix B4 states its conclusion without naming it; the R² 0.963 it once quoted had no producer and did not reproduce (0.968 by ridge, 0.937 by boosting, 0.86 to 0.97 across the five), so the module computes it and the audit checks it |
| the `make_selector` call in `controls/selector_audit.py` | looks like a second copy of the ranker now that `harness.run_ablation.top_columns` is the only other one | that construction *is* the module's subject -- whether ranking by split gain rather than by weight is the right choice -- so routing it through the helper would make the audit test the thing it audits |
| the inline LightGBM settings in `tuning/selector_grid.py` | its own comment says they are the settings of `make_selector(seed, "lightgbm")` | the grid's whole point is to vary the tree count, which `make_selector` fixes; calling the helper would remove the axis being searched |
| `m.feature_importances_` in `interpret/tuned_settings.py` (the column-block tables) | reads the same attribute as the ranker idiom | it is the *fitted champion's* importances, not a throw-away ranker's: the same attribute name on a different object, answering a different question |
| `compare/lgb_vs_xgb.py` | its fold loop repeats `compare.gene_grouped3.prepare`'s, which already fits members on the same 15 folds | the two differ in what they are allowed to change. `gene_grouped3` writes `gene_grouped_facer_3seeds.csv`, whose schema `figures_paper.py`, `paper_numbers_D.py` and `reproduce.py` read, and the Colab input file for crisprHAL 2; it is frozen on two arms by design. `lgb_vs_xgb` is the bench for any member of the search (`--members`, `--selector`), resumes per (model, seed, fold) and writes a file nothing else reads. Merging the general runner into the frozen one was declined on 9 December 2026: it would put three readers' schema at risk to save about fifteen lines |
| `compare/lgb_vs_xgb.confirm` (`--confirm`) | `tuning/tune_ecoli.confirm` and `tuning/mix_ecoli.finalize` already train on all of DEV and score the CONFIRM genes | neither can score the arm this one exists for: `tune_ecoli.confirm` fits XGBoost only and takes its configurations from `tune_configs.json`, and `mix_ecoli.finalize` chooses its own members from the search tables and **rewrites `mix_finalists.csv`**, which seven modules read. Scoring one named non-XGBoost configuration therefore needed a path that selects nothing and rewrites nothing; it caches under the same prediction names, so `finalize` would reuse its fits, and it recomputes the shipped model's held-out rho bit-identically to the stored value |
| `results/asymmetry_strand_audit.csv` (`interpret/flank_signal.py`) | completed work that no section of the report mentions | *Is the PAM-side flank's advantage a transcription effect?* On the published matrix family A gains +0.072 from the downstream flank and +0.027 from the upstream one. The orientation test cannot be run on that screen (all 13,879 guides joined to the gene table are on the template strand); the expression-conditioned test can, and the gap is flat across expression terciles. Kept at the user's decision of 22 November 2026 |
| `results/memory_comparison.csv` (`cost/cost.py --what memory`) | nothing quotes it: memory stopped being priced anywhere on 20 December 2026 (section 148), and before that no section gave a memory figure either | it is the only arm-to-arm record of what storing the reduced matrix saves on a fit, and the same run holds the dense network's time at matched ρ, which `net_cost.csv` alone does not place against the tree arms. Kept at the user's decision of 22 November 2026, and now as a measurement rather than a claim |

### What the paper leaves out, and why its code stays

The report is wider than the paper written from it, so a second question follows the four rules above: if the paper does not carry a
finding, can its code go? Both live tabs of the paper were read on 9 December 2026 and searched for each candidate. **Two findings
are genuinely absent and neither one's code can leave**, because in both cases the code is load-bearing for something the paper
*does* carry:

| absent from the paper | its code | why the code stays |
|---|---|---|
| the model blend -- no occurrence of *blend*, *ensemble*, *mixture*, *CatBoost* or *MLP* in either tab, and the one *CNN* is crisprHAL's own architecture | `tuning/mix_ecoli`, `tuning/mlp_worker` | `compare/vs_crisprhal` and `cost/latency` import `mix_ecoli` at four places: it is the champion machinery behind the paper's Tables 10 and 11, not only the blend finding |
| the dCas9 / CRISPRi boundary experiment (Appendix B5 of the report). The paper's one surviving mention is the appendix F.5.1 sentence that states a CRISPRi result as an *E. coli* one, which `PAPER_EDITS.md` entry 4 marks | `compare/crispri_screens`, `compare/cui_screen`, `compare/strand` | `paper/reproduce.py` launches five `--reproduce` cases from these three, and `report_checks_R2`, `R6` and `R8` recompute report numbers from `cui_screen.csv` and ten more of their files |

A third candidate turned out not to be absent at all: the **shape** work is in the paper three times -- appendix B.9 (Family I), E.3
(the joint, shape and capacity stress test) and F.5.3 (shape, mechanics and folding rebuilt for human) -- and B.9's "Codes used"
line names `i_shape.py`, `shape_build.py`, `dnashape.py` and `geom.py` outright. A guess about what a paper drops is worth
checking against the paper before any file moves.

The general shape of the answer: the paper is the report's external face, the report is audited against the code, and the audit's
`--reproduce` mode runs the code. Code can leave the package only when all three agree it is unused, which is why the figures whose
point the paper does not carry could be deleted on 9 December and no module could.

## What this code does not show

- The lead over crisprHAL 2 is a statement about the two models **as shipped**, which is how both are used in practice. Whether boosted trees beat its architecture under equal tuning is a separate question that has not been tested (the Colab script `colab/crisprhal_retune_own_splits.py` is written, not run).
- No untouched external cutting dataset remains at the same loci. The sealed-gene drop is small (+0.0087) and not shown to be adaptive overfitting, and the tuned settings' benefit survives a genome no choice ever saw (+0.0172); what cannot be undone is the choice of cohort and of family A, both made on *E. coli*.
- Whether the flank effect needs a double-strand break is **not** established. dCas9 CRISPRi screens were tried and could not separate cutting from binding (Appendix B5); their code is not in this tour, and no claim rests on it.
- One organism and two relatives; the human arm was stopped, and its rules are uncorrelated with *E. coli*'s.
- The physical reading of the signal (a bulk property over a few hundred bases) is a hypothesis, not a result.

<!-- generated:begin -->

**130 modules, 49,839 lines** of Python in 12 folders (not counting the `__init__.py` markers).

#### By the report section each module supports

| report section | what it is | modules | lines | result files | where the code lives |
|---|---|---:|---:|---:|---|
| Finding 1 | The published representation is a re-encoding of the guide, and holds about twenty variables | 4 | 2,024 | 37 | build, controls, interpret, paper |
| Finding 2 | The DNA around the cut site predicts cutting — the one large effect, and it is local and compositional | 3 | 1,682 | 20 | controls, harness, interpret |
| Finding 3 | The effect belongs to the DNA, and transfers | 4 | 1,691 | 33 | build, compare, controls, paper |
| Finding 4 | The model is out of *material*, and the tuning gain is evidence for it | 2 | 856 | 23 | cohorts, tuning |
| Finding 5 | On a redundant matrix, per-column importance is unstable across fits, but SHAP at block level and edit tests are faithful; FACER is interpretable, more faithful than crisprHAL 2, and ties or splits with it on stability, truth and compressibility depending on the reading used | 8 | 4,671 | 72 | cohorts, interpret, paper |
| Finding 7 | What the signal is made of: GC over a few hundred bases, a seed region that inverts between kingdoms, and the two coupled | 3 | 1,545 | 37 | compare, interpret, paper |
| Part 2 | Contributions | 1 | 300 | 3 | cohorts |
| Part 4 | The freeze, and what remains | 2 | 885 | 9 | compare, controls |
| Part 5 | Where this sits in the field | 26 | 9,744 | 128 | build, cohorts, compare, controls, cost, design, paper, tuning |
| Appendix A | Controls and nulls | 5 | 1,430 | 56 | harness, paper, tuning |
| Appendix B | The methods and controls behind the findings | 25 | 10,322 | 214 | cohorts, compare, controls, harness, interpret, paper, tuning |
| Appendix B3 | The family ablations on the curated cohort, and what they measure | 13 | 3,092 | 13 | cohorts, features, paper |
| Appendix B4 | The flank's shape and 3D structure add nothing that its composition does not already hold | 6 | 1,889 | 10 | build, cohorts, compare, features |
| Appendix B5 | A boundary experiment, demoted: the dCas9 / CRISPRi screens | 4 | 2,218 | 57 | compare, paper |
| Appendix C0 | Reproducibility: versions, seeds and protocol | 2 | 777 | 7 | (top), interpret |
| tooling | the audit, the figures, the guards and this map | 7 | 3,773 | 0 | paper |
| library | shared code the experiments are built on | 8 | 1,406 | 1 | (top), build |
| — | no section of the report points at it | 7 | 1,534 | 8 | controls, design, paper |

Read the table above as the price list for the report: each claim carries its code and its result files with it. A module is placed in the section that cites it (or the result files it writes) most often. The `—` row, if there is one, is completed work that no section of the report points at. Each such file is listed in the table "What looks removable and is kept" above, with what it found; they were kept by decision, not by oversight.

#### Result files that exist only outside this repository

None: every result file a module writes by name is tracked, apart from the bulk prediction and per-fold records.

#### Package by package

### `sgrna/` (the package root: 3 files, 392 lines)

Three single files at the root of the package, not folders: `config.py` (project paths and shared constants), `io_utils.py` (reading the base matrix and writing feature blocks) and `common.py` (output folders and the resolver for results this repository does not track). Nearly every other module imports them.

| module | lines | what it does | reported in | writes |
|---|---:|---|---|---|
| `common.py` | 68 | Output folders for the experiment modules, and the resolver for the main project's results that this repository does not track. | library | `sample_complexity.csv` |
| `config.py` | 228 | Project paths and shared constants. | Appendix C0 | — |
| `io_utils.py` | 96 | Shared conventions for reading the base matrix and writing feature blocks. | library | — |

### `sgrna/build/`  —  12 modules, 3,064 lines

Decode the published matrix, locate every guide on the genome, rebuild features for guides outside it, and the array featurisers that score a guide in tens of microseconds.

| module | lines | what it does | reported in | writes |
|---|---:|---|---|---|
| `a_flank_fast` | 216 | Family A without a Python loop over nucleotides: the same 348 columns, computed on arrays. | Part 5 | — |
| `base_fast` | 200 | The 6,169 base columns without a Python loop over columns or guides: the same matrix as `featurise.matrix`, on arrays -- or only the few hundred of them a fitted model kept, 20 to 27 times faster and identical. | Part 5 | — |
| `build_features` | 246 | Build feature families for the published rows or for the 33,567-guide cohort, one CSV per family. | library | — |
| `build_guide_index` | 182 | Step 0 -- turn 13,880 anonymous rows into located guides. | library | — |
| `build_matrix` | 216 | Step 2 -- assemble a model-ready matrix from the base features plus blocks. | library | — |
| `curated_matrix` | 160 | Featurise the 33,567 guides of the E. coli screen (Guo et al., 2018) as crisprHAL 2 curated them, and cache the matrix every model loads. | library | — |
| `decode_v_columns` | 216 | Work out what the 5,887 `V####` columns are, so new guides can be featurised. | library | — |
| `featurise` | 139 | Generate the published feature representation for guides outside the matrix. | Finding 1 | — |
| `flank_locus` | 697 | Family A from a locus instead of from a guide: the window block becomes a table lookup. | Part 5 | `flank_locus_bench.csv` |
| `genome` | 257 | Reference genome helpers for E. coli K-12 MG1655 (NC_000913.2). | Finding 3 | — |
| `make_diagnostic_blocks` | 222 | Decompose the positional families, to find out what they are really measuring. | library | — |
| `qct` | 313 | Quantum chemical tensor (QCT) decoding and extension. | Appendix B4 | — |

### `sgrna/features/`  —  14 modules, 2,722 lines

The eleven feature families A-K (family A, the flanking-DNA composition, is the one that matters) and the shape / 3D descriptors that Appendix B4 tested against it.

| module | lines | what it does | reported in | writes |
|---|---:|---|---|---|
| `a_flank` | 239 | Family A -- sequence and quantum descriptors outside the 20 nt protospacer. | Appendix B3 | — |
| `b_energy` | 168 | Family B -- the R-loop free-energy decomposition (CRISPRoff / CRISPRspec). | Appendix B3 | — |
| `c_folding` | 149 | Family C -- sgRNA folding, done on the transcript that is actually made. | Appendix B3 | — |
| `d_mechanics` | 208 | Family D -- how hard the target duplex is to open, position by position. | Appendix B3 | — |
| `d_supercoiling` | 234 | Family K -- DNA supercoiling at the target, from GapR-seq. | Appendix B3 | — |
| `dnashape` | 203 | The DNAshapeR pentamer query table, separated into the kinds of column it lumps together. | Appendix B4 | — |
| `e_nucleoid` | 226 | Family E -- nucleoid organisation, the bacterial answer to chromatin. | Appendix B3 | — |
| `f_methylation` | 128 | Family F -- Dam and Dcm methylation at the target site. | Appendix B3 | — |
| `g_transcription` | 283 | Family G -- transcription and replication context. | Appendix B3 | — |
| `geom` | 301 | DNA shape and 3D path descriptors of the locus around a guide, by data source. | Appendix B4 | — |
| `h_offtarget` | 130 | Family H -- off-target burden and target copy number. | Appendix B3 | — |
| `i_shape` | 213 | Family I -- the physical shape of the DNA around the target, not its letters. | Appendix B3 | — |
| `j_periodicity` | 146 | Family J -- strand asymmetry and helical periodicity in the flanking DNA. | Appendix B3 | — |
| `shape_build` | 94 | Build the shape/3D blocks for the curated cohort, one file per (source, control, block). | Appendix B4 | — |

### `sgrna/harness/`  —  8 modules, 2,636 lines

The leakage-safe cross-validation harness every experiment runs through, plus the notebook front end.

| module | lines | what it does | reported in | writes |
|---|---:|---|---|---|
| `cohort_groups` | 90 | Grouped cross-validation means something different on the curated cohort: gene identity explains 29% of its label variance against 16% on the published cohort. | Appendix B | `cohort_groups.csv` |
| `curated` | 112 | The curated E. coli cohort as the experiments load it: the 6,169 base columns and the label, one feature family aligned to the guides, and the group label of each guide. | Appendix A | — |
| `evaluate` | 766 | Quantifying the two things a model is judged on: prediction and explanation. | Appendix B | `interpretability.csv`, `model_comparison.csv` |
| `folds` | 120 | Fold assignment by whole groups, and the fit-and-score step that the held-out-gene experiments share. | Appendix B | — |
| `metrics` | 18 | Small numeric helpers that several experiments need and that used to be copied into each of them. | Appendix A | — |
| `notebook` | 585 | Notebook front end -- everything the pipeline does, callable from a cell. | Appendix A | `ablation_abund_split.csv`, `ablation_curated.csv` +15 |
| `run_ablation` | 639 | Step 3 -- the ablation harness. | Appendix B | — |
| `seqnet` | 306 | A convolutional net on raw DNA does not beat gradient boosting: it reaches rho 0.525 at best, against 0.607 for boosting on the 6,580 engineered columns, on the same rows and folds. | Finding 2 | `seqnet.csv`, `seqnet_matched.csv` |

### `sgrna/tuning/`  —  8 modules, 3,050 lines

Hyperparameter search and model mixing: the joint search on development genes (`tune_ecoli`, on two gene splits), the blend of model families, and the knobs no search had touched.

| module | lines | what it does | reported in | writes |
|---|---:|---|---|---|
| `mix_ecoli` | 454 | Mixing model families barely helps: no blend beats the tuned XGBoost ensemble by more than +0.0019 rho on held-out genes, and adding weaker families at equal weight lowers it. | Part 5 | `mix_confirm.csv`, `mix_finalists.csv` +6 |
| `mlp_worker` | 77 | Neural-network member of the E. coli mix, run in its own process. | Part 5 | — |
| `selector_grid` | 440 | What the column selector is worth to the tuned model, and what it costs: two grids on the development genes, with a rule for accuracy and a rule for speed. | Appendix B | `selector_grid.csv`, `selector_model.csv` +2 |
| `tune` | 271 | The margin survives tuning: a per-fold search adds +0.0131 rho to FACER's original model, so its lead over crisprHAL 2's best known settings is +0.0161. | Appendix A | `tuning.csv`, `tuning_trace.csv` |
| `tune_cheap` | 847 | Cost-constrained retuning of the two models that ship: the cheapest FACER that still beats crisprHAL 2, and the cheapest learning rate that keeps the tuned model's accuracy. | Part 5 | `crisprhal_gene_grouped_3seeds.csv`, `gene_grouped_facer.csv` +15 |
| `tune_ecoli` | 596 | Joint hyperparameter search for the E. coli model, with the selection kept apart from the confirmation. | Finding 4 | `mix_cat_stage1.csv`, `mix_configs_cat.json` +17 |
| `tune_espcas9` | 100 | Hyperparameter search on crisprHAL 2's eSpCas9 TRAINING rows only, then one scoring on their test file. | Appendix B | `tune_esp_configs.json`, `tune_esp_confirm.csv` +3 |
| `xgb_knobs` | 265 | Of eight XGBoost knobs never tuned before, only tree size matters: depth 6 adds +0.0063 rho, while the rest add at most +0.0024 or lower it. | Appendix B | `xgb_knobs.csv`, `xgb_knobs_verify.csv` |

### `sgrna/cohorts/`  —  8 modules, 3,036 lines

Ablations on the curated cohort and the arguments about what its numbers mean (ceilings, inflation, label noise), including the shape ablations of Appendix B4.

| module | lines | what it does | reported in | writes |
|---|---:|---|---|---|
| `categorical_encoding` | 261 | Does giving CatBoost the protospacer as native categorical columns, the representation it was designed for, change anything? | Finding 5 | `categorical_encoding.csv`, `categorical_encoding_derivable.csv` +1 |
| `ceiling` | 277 | The ceiling on any predictor of a replicate-averaged label is the square root of its Spearman-Brown reliability, not the replicate agreement the field quotes: 0.946 [0.944, 0.947] for the label FACER trains on … | Part 5 | `ceiling_parametric.csv`, `curated_ceiling.json` |
| `curated_ablation` | 930 | Feature-family ablations on crisprHAL's curated cohort (one family at a time on random rows or whole genes, `--paper-folds`), and three questions asked of the same cohort: the family gains overlap heavily … | Appendix B3 | `ablation_curated.csv`, `ablation_curated_gene.csv` +11 |
| `curation` | 300 | Curation does not create the flank effect, and the larger cohort's bigger gains are a steeper flank effect in its genome-wide guides (slope 15.85 against 5.35 on shared guides), not a wider spread of the data. | Part 2 | `curation_check.csv`, `curation_variance.csv` +1 |
| `data_ablation` | 165 | Hold FACER fixed and change only the training data. | Part 5 | `data_ablation.csv` |
| `replicate_weight` | 304 | The label's reliability is per guide, and the model treats it as uniform. | Appendix B | `replicate_weight.csv`, `replicate_weight_raw.csv` |
| `shape_ablate` | 539 | Shape and 3D descriptors add nothing to family A under boosted trees (+0.0006 rho at best), although a ridge model on all columns finds +0.0097 in them, so the null belongs to the pipeline and not to the descriptors. | Appendix B4 | `esp_replicate.csv`, `geom_importance.csv` +4 |
| `tuned_ablation` | 260 | At the tuned settings family A is worth +0.1697 rho (up from +0.1563 at the champion's), and the inner +-50 nt as explicit one-hot columns add +0.0002 on top of it: the bound on any local shape predictor. | Finding 4 | `family_a_at_tuned.csv`, `family_a_at_tuned_summary.csv` +3 |

### `sgrna/controls/`  —  9 modules, 3,467 lines

The adversarial phase: nulls, shuffles, floors, selector and leakage audits, and the check that the fast featurisers equal the originals.

| module | lines | what it does | reported in | writes |
|---|---:|---|---|---|
| `diagnose` | 586 | Binding energy and duplex stability are mostly functions of the 20-mer (70% and 50% of their columns have R² above 0.9), so they add little, and no other feature family is redundant in this way. | Finding 1 | `ceiling.json`, `headroom.csv` +3 |
| `equiv_check` | 147 | Recorded equivalence of the array-based featurisers with the originals, of the predictions built on them, and of the shared fit helper with the inline fit it replaced. | Part 5 | `featuriser_equivalence.csv`, `fit_helper_equivalence.csv` +1 |
| `family_a_controls` | 719 | Family A's gain is not the row count (+0.1672 on subsamples of the curated cohort the size of the published matrix, +0.1638 on the whole cohort), not the choice of windows … | Finding 2 | `ablation_curated.csv`, `chi_sites.csv` +5 |
| `fold_distance` | 108 | Sequence distance between training and validation guides, the leakage statistic our comparators report. | Part 5 | `fold_distance.csv` |
| `genome_build` | 283 | Remaking FACER on NC_000913.3 instead of NC_000913.2 changes the flank of 69 of 33,567 curated guides and moves the cross-validated rho by -0.0003 (interval -0.0012 to +0.0005). | — | `genome_build_contexts.csv`, `genome_build_cv.csv` +3 |
| `mappability_stratum` | 321 | Family A's flank gain does not come from read depth or mappability: it is +0.157 among guides in uniquely mappable sequence and +0.160 with control read depth given to the model. | Finding 3 | `mappability_depth.csv`, `mappability_stratum.csv` +2 |
| `rederive` | 590 | Re-derive the result files whose producer was lost, and check they agree. | Appendix B | `ablation_curated.csv`, `ablation_curated_gene.csv` +5 |
| `sealed` | 417 | On genes sealed away from column selection and settings, family A's gain is 0.0087 lower than in cross-validation of the pool; holding whole genes out of the pool too leaves +0.0081, so unseen genes explain almost none of it … | Part 4 | `sealed_crossscreen.csv`, `sealed_holdout.csv` +2 |
| `selector_audit` | 296 | The pipeline selects columns with the one metric the report says never to use. | Appendix B | `selector_audit.csv`, `selector_audit_ranks.csv` +1 |

### `sgrna/interpret/`  —  12 modules, 7,867 lines

What the model uses and what the signal is made of: importance, attribution, redundancy, the mechanism work of Finding 7, and what the tuned settings say.

| module | lines | what it does | reported in | writes |
|---|---:|---|---|---|
| `additivity_gam` | 209 | A model that is additive by construction -- one spline per column, or depth-1 boosted stumps -- reaches 100.0% of depth-4 boosting's rho on the full 6,232-column published matrix … | Appendix B | `additivity_gam.csv`, `additivity_reduced.csv` |
| `compact_model` | 241 | A compact model of guide base indicators and flank composition columns keeps 88% of the full model's rho and can be read column by column, with SHAP agreeing across tree families at 0.87. | Finding 5 | `compact_model_accuracy.csv`, `compact_model_accuracy_folds.csv` +5 |
| `flank_scale` | 549 | The flank signal is a bulk GC effect over a few hundred bases: two GC columns reach +0.106 at 200 nt on each side, while purine and amino fractions add nothing. | Appendix C0 | `flank_reach_retention.csv`, `flank_scale.csv` +5 |
| `flank_signal` | 657 | The flank effect is a property of the surrounding DNA, not of the guide's own score, its target GC or transcription: the flank and the guide's own score add up rather than gate … | Finding 2 | `asymmetry_expression.csv`, `asymmetry_strand_audit.csv` +9 |
| `hal_readout` | 302 | crisprHAL 2's side of the interpretability comparison (`vs_crisprhal_interpret.py` has the design and the predictions). | Finding 5 | `guides_1500.csv`, `hal_eg_draws_control.csv` +2 |
| `importance` | 2032 | Importance is a property of the data only for blocks of columns, not for single columns: five tree families agree on columns at only 0.496 even with SHAP, but on blocks of columns at 0.800 … | Finding 5 | `attribution.csv`, `attribution_seeds.csv` +23 |
| `interp_extra` | 346 | Three interpretability probes on one fixed model: sensitivity-n of SHAP, SHAP interaction values, and counterfactual flank edits. | Finding 5 | `interp_counterfactual.csv`, `interp_interaction_blocks.csv` +3 |
| `mechanism` | 921 | What the flank effect physically is can be asked of the cohort directly, without a model: flank GC and the seed base act in synergy and not as compensation … | Finding 7 | `hypotheses_audit_gate.csv`, `hypotheses_audit_scale.csv` +24 |
| `redescription` | 782 | Re-description helps only when it means something: random linear or non-linear functions of the guide add nothing, while the guide's real self-folding energy adds +0.0117. | Appendix B | `recoverability_percolumn.csv`, `recoverability_trend.csv` +7 |
| `representation` | 970 | Seventy-four mononucleotide columns, a lossless spelling of the 20-mer, recover 96.4% of the full published matrix's rho, so the model does not need the other columns; and the published 63 hand-named summary columns … | Finding 1 | `base_enrichment.csv`, `base_enrichment_published.csv` +8 |
| `tuned_settings` | 231 | The tuned settings show a mostly additive signal: single-split stumps reach held-out rho 0.6905 against 0.7210 for shallow trees, and deeper trees do no better. | Finding 5 | `interpret_data_scaling.csv`, `interpret_depth.csv` +4 |
| `vs_crisprhal_interpret` | 627 | FACER is more faithful than crisprHAL 2 (sensitivity-n +0.081 to +0.111) but ties or splits on stability, truth and compressibility, so it is not shown to be more interpretable. | Finding 5 | `facer_compact_sensitivity_n.csv`, `facer_flank_edits.csv` +14 |

### `sgrna/compare/`  —  21 modules, 8,592 lines

Every comparison with something else (Part 5 of the report): crisprHAL 2, the inherited baseline, other organisms and the human matrix, and other assays (the dCas9 boundary experiment of Appendix B5).

| module | lines | what it does | reported in | writes |
|---|---:|---|---|---|
| `boostmec` | 774 | BoostMEC, the closest published design to FACER, scores a guide in 3.14 ms at a batch of 100 on one thread (43.4 times FACER's unsearched configuration) and, retrained on the E. coli cohort as its authors trained it … | Part 5 | `boostmec_oracle.csv`, `boostmec_released.csv` +9 |
| `crisprhal_runs` | 670 | crisprHAL 2 retrained by us with its own code reproduces its published hold-out (rho 0.694 against 0.695), and is then run on our rows and folds, searched over its own constructor's arguments … | Appendix B | `crisprhal_rerun.csv`, `crisprhal_tuned_folds.csv` +5 |
| `crispri_screens` | 328 | Three CRISPRi screens instead of one, and what that buys beyond accuracy. | Appendix B5 | `crispri_screen_agreement.csv`, `crispri_screen_family_a.csv` +1 |
| `cui_screen` | 841 | Family A adds nothing on Cui's dCas9 CRISPRi screen (−0.0093, whole genes held out) against +0.1563 on a cutting screen, although the screens differ in assay, library and laboratory. | Appendix B5 | `cui_essential_marginals.csv`, `cui_essential_position.csv` +5 |
| `eukaryote_rules` | 396 | Eukaryotes share guide rules (corrected correlation +0.59 between human tables) that are unrelated to E. coli's: G at position 20 helps in every eukaryotic table and hurts in E. coli. | Finding 7 | `eukaryote_contrast_g_minus_t.csv`, `eukaryote_flank_step.csv` +6 |
| `family_a_by_organism` | 111 | Family A raises held-out rho in every organism it was built for: +0.161 in E. coli, +0.104 for eSpCas9, +0.059 in C. rodentium and +0.023 in human, positive in every fold. | Appendix B | `ablation_paper_folds.csv`, `family_a_by_organism.csv` +6 |
| `gene_grouped3` | 133 | The gene-grouped head-to-head with crisprHAL 2 on the project's standard protocol: three seeds, 15 folds. | Part 5 | `crisprhal_gene_grouped_3seeds.csv`, `gene_grouped_facer.csv` +1 |
| `headtohead` | 222 | The like-for-like comparison against crisprHAL 2. | Part 5 | `headtohead.csv` |
| `human_baseline` | 392 | The human boosting baseline (rho 0.5076 against the harness's 0.4036) is a memorisation artefact: with repeat measurements of a guide kept in one fold it falls to 0.2515 … | Appendix B | `human_additivity.csv`, `human_additivity_twin.csv` +7 |
| `human_shape` | 439 | On the human matrix the shape and 3D-path columns add +0.0183 to family A, where E. coli gives −0.0007, a difference that is not explained. | Appendix B4 | `human_protocol_compare.csv`, `human_shape_ablation.csv` +2 |
| `lgb_vs_xgb` | 245 | Would a tuned LightGBM ship better than the tuned XGBoost? | Appendix B | `crisprhal_gene_grouped_3seeds.csv`, `gene_grouped_facer.csv` +3 |
| `library_evidence` | 287 | Four tests of the library choice, each aimed at evidence the existing comparisons cannot give. | Appendix B | `library_scopes_espcas9.csv`, `library_transfer_boot.csv` +4 |
| `lit_followups` | 226 | Two ideas taken from the published predictors and tested on our cohort (Part 5 of the report). | Part 5 | `lit_binary.csv`, `lit_merf.csv` +2 |
| `noshay_replicate` | 201 | Run Noshay et al.'s own iterative random forest, the program their paper names, on their published matrix, as their driver runs it. | Part 5 | `noshay_original.csv` |
| `panel` | 468 | Beyond rank correlation: the other things a guide-efficiency model is judged on, for FACER and crisprHAL 2 (FACER's lead is not a Spearman artefact, and the top of the ranking is where it is smallest). | Part 4 | `blend_with_hal.csv`, `metric_panel.csv` +3 |
| `rodentium_tuned` | 176 | Does each library's 200-draw search survive a change of organism and nuclease? | Appendix B | `rodentium_tuned_transfer.csv`, `tune_configs.json` |
| `sample_complexity` | 337 | crisprHAL 2 needs 1.7 to 2.5 times as many labelled guides as FACER to reach the same accuracy, at every accuracy level that both models reach. | Part 5 | `data_efficiency.csv`, `sample_complexity.csv` +1 |
| `strand` | 503 | With the strand call given to every family, flank family A adds only +0.007 on the dCas9 screen, but inside the coding strand its gain is not only gene ranking (+0.102 within genes on Cui's screen). | Appendix B5 | `cut_within_gene.csv`, `strand_families.csv` +8 |
| `topend` | 106 | No objective aimed at the top of the ranking beat plain squared error on top-decile precision (0.291 for squared error, at most 0.289 for the others), and the rank objectives lose Spearman. | Part 5 | `topend_confirm.csv`, `tune_configs.json` |
| `transfer` | 794 | A model trained on SpCas9 keeps 88% of its own accuracy on eSpCas9, a different nuclease in the same genome, and flank features supply +0.098 of its ρ. | Finding 3 | `hybrid.csv`, `transfer.csv` +7 |
| `vs_crisprhal` | 943 | FACER against crisprHAL 2 under every protocol of Part 5: the tuned model leads by +0.0226 on crisprHAL 2's SpCas9 split and +0.0286 on its eSpCas9 split … | Part 5 | `clean_vs_hal.csv`, `crisprhal_gene_grouped_fcolab_b1024.csv` +10 |

### `sgrna/cost/`  —  4 modules, 2,480 lines

What each model costs to train and to run, measured rather than estimated.

| module | lines | what it does | reported in | writes |
|---|---:|---|---|---|
| `cost` | 1195 | What one training fold costs in floating-point operations and CPU-seconds, for FACER, a cut-down FACER, crisprHAL 2 and a dense network on the reduced columns. | Part 5 | `cost_coldstart.csv`, `cost_coldstart_purged.csv` +8 |
| `cost_repeats` | 409 | Cost with its spread: every timing repeated, every repeat kept, so a ratio comes with a distribution and not a bare range. | Part 5 | `cost_repeats_featurisers.csv`, `cost_repeats_fit.csv` +2 |
| `latency` | 611 | Scoring latency of FACER against crisprHAL 2, on one thread, in the three forms it has been measured: the model alone (0.002 ms per guide for FACER's unsearched configuration against 1.32 ms for crisprHAL 2 at a batch of 100) … | Part 5 | `cost_crisprhal.csv`, `cost_facer.csv` +9 |
| `mint` | 170 | One fit per configuration on all 33,567 curated guides, saved into `models/`, so a cost row's four cells describe one object instead of three: the artefact that is timed is the artefact that is sized and the artefact a cold start loads. Published models keep their authors' protocol. | Part 5 | `models/<tag>.{ubj,txt,cbm}`, `model_size.csv` |
| `model_size` | 265 | FACER stores 113,540 leaf values against 790,533 parameters for crisprHAL 2, but its file is the larger of the two on disk. | Part 5 | `complexity.json`, `model_size.csv` |

### `sgrna/design/`  —  6 modules, 1,328 lines

The tool the project is for: give it a genome and a cut site and it returns the SpCas9 guide FACER predicts will cut best there, with the shipped models, the check that it reads the same DNA and builds the same columns as the training matrices, and a benchmark of picking by score. It also holds the generator of the family A table for any genome (FASTA in, the 348 flank columns of every NGG guide out) and its check against the released table.

| module | lines | what it does | reported in | writes |
|---|---:|---|---|---|
| `check_design` | 121 | Check the design tool against the stored feature matrices: it reads the same DNA, builds the same 6,517 columns and scores the same, and the restricted featuriser the shipped models use agrees with the full one column for column. | Part 5 | `design_check.csv` |
| `check_family_a_table` | 250 | Check `family_a_table`: it rebuilds the released family A table from the genome, and agrees with the older per-guide code on a genome it was not built for. | — | `family_a_table_check.csv` |
| `design_benchmark` | 125 | Picking the guide FACER ranks first beats a random pick: among curated guides within 250 bp its measured score sits at the 0.77 percentile, against 0.5 for chance. | — | `design_benchmark.csv`, `tune_configs.json` |
| `design_guide` | 404 | Pick the SpCas9 guide FACER predicts will cut best at a site in a genome. | — | — |
| `family_a_table` | 332 | Family A for any genome: a FASTA file in, the 348 flank columns of every NGG guide out -- or, with `--columns all`, every one of the 6,517 columns the model is fitted on. | — | — |
| `train_model` | 96 | Fit the shipped FACER model on all 33,567 curated guides and save it with everything needed to score a new guide. | — | `tune_configs.json` |

### `sgrna/paper/`  —  25 modules, 11,205 lines

The tooling the paper rests on: the audit, the figures, the import and reference guards, and the code map.

| module | lines | what it does | reported in | writes |
|---|---:|---|---|---|
| `code_map` | 483 | Generate the per-module tables of CODE_MAP.md from the code itself, so the map cannot drift from the files. | tooling | — |
| `doc_refs` | 193 | Every module, path and Colab script that a document or a docstring names still exists. | tooling | — |
| `figures` | 935 | The paper's figures, every one drawn from a stored result file. | tooling | — |
| `hooks` | 104 | The audit's whole coupling to experiment code, in one table: every module, function or constant of `sgrna/` that a check imports to recompute a number. | tooling | — |
| `import_check` | 377 | Every module in the package imports, and importing it writes nothing. | tooling | — |
| `paper_marks` | 805 | Audit of `PAPER_EDITS.md`: every number that file states about a marked (♄) or written-in (🜸) sentence of the paper, recomputed from the stored file it came from. | Appendix B | `ablation_main.csv`, `ablation_on_a_paper_folds_summary.csv` +45 |
| `paper_numbers` | 192 | Audit of every number in the paper (point form): each is recomputed from a stored result file, as `verify_numbers` does for the report. | Appendix B | `ablation_paper_folds_summary.csv`, `blend_with_hal.csv` +14 |
| `paper_numbers_A` | 444 | Audit of the numbers in the draft paper's claims [0]-[19], [35]-[45] (group A): data sets and methods, the flank effect, its mechanism and the appendix constraints. | Appendix A | `ablation_curated.csv`, `ablation_curated_gene.csv` +41 |
| `paper_numbers_B` | 319 | Audit of the numbers in the draft paper's claims [20]-[28], [32]-[34] and [49] (group B): every number is recomputed from a stored result file and compared with the value the paper prints. | Finding 3 | `ablation_curated.csv`, `ceiling_parametric.csv` +21 |
| `paper_numbers_C` | 333 | Audit of paper claims [29]-[31], [46]-[48], [50]-[55] (group C): every number is recomputed from a stored result file. | Part 5 | `ablation_curated.csv`, `ablation_label_curated.csv` +35 |
| `paper_numbers_D` | 1127 | Audit of the numbers added to the paper (point form) in the second pass of 23 Nov 2026: one protocol, the reach of the flank signal, controls, the transfer matrix, FACER against crisprHAL 2 on more metrics … | Appendix B | `ablation_curated.csv`, `ablation_on_a_paper_folds.csv` +80 |
| `provenance` | 142 | Every claim's stated model matches the model in the file it cites. | Appendix B | — |
| `report_checks_CIT` | 93 | Checks on the report's citation-related numbers (tag CIT): each `got` is computed from a stored file. | Part 5 | `noshay_original.csv` |
| `report_checks_R1` | 329 | Report checks R1: numbers of PROGRESS_REPORT.md in the Summary, 'How to read', 'What earns a place' and Finding 1 that had no line in the audit, recomputed from a stored file or from the repository's own code. | Finding 1 | `ablation_curated.csv`, `ablation_curated_gene.csv` +26 |
| `report_checks_R2` | 416 | Audit of Findings 2 to 4 of PROGRESS_REPORT.md (Finding 2 on the flank effect, Finding 3 on transfer and confound controls, Finding 4 on the model being out of material) … | Appendix B | `ablation_curated.csv`, `ablation_main.csv` +31 |
| `report_checks_R3` | 631 | Checks behind review R3 of PROGRESS_REPORT.md (Finding 5, interpretability; Finding 6, the label's ceiling). | Finding 5 | `additivity_gam.csv`, `additivity_reduced.csv` +34 |
| `report_checks_R4` | 228 | Checks for PROGRESS_REPORT.md Finding 7 (what the signal is made of) that the main audit does not read, or reads under another label. | Finding 7 | `ablation_curated.csv`, `ablation_curated_gene.csv` +12 |
| `report_checks_R5` | 385 | Checks R5: headline numbers of Parts 2 to 4 of PROGRESS_REPORT.md (Part 2 contributions, Part 3 limits, Part 4 freeze) that had no audit line. | Appendix B | `ablation_curated.csv`, `ablation_curated_gene.csv` +22 |
| `report_checks_R6` | 587 | Checks for headline numbers of PROGRESS_REPORT.md Part 5 (the head-to-head with crisprHAL 2, cost, other comparisons, what other predictors read) that had no audit line, computed against the corrected wording of the report. | Part 5 | `ablation_curated.csv`, `ablation_curated_gene.csv` +58 |
| `report_checks_R7` | 773 | Report checks R7: numbers of Appendix A and the first part of Appendix B of PROGRESS_REPORT.md (Controls and nulls; the methods and controls behind Findings 1-7, up to 'Why rho, and why R2') that had no line in the audit … | Appendix B | `ablation_curated.csv`, `ablation_curated_gene.csv` +77 |
| `report_checks_R8` | 546 | Audit of the rest of the appendices of PROGRESS_REPORT.md (Appendix B2 why the imported families failed, B2a curation, B3 the family ablations on the curated cohort, B4 shape and 3D structure … | Appendix B5 | `ablation_curated.csv`, `ablation_curated_gene.csv` +44 |
| `report_numbers` | 44 | Audit of the numbers added to the report by the line-by-line review of 23 Nov 2026 (modules R1 to R8 and CIT). | — | — |
| `reproduce` | 282 | Do the modules still write the files the audit reads? | tooling | — |
| `standalone` | 38 | Run one audit module on its own, with the same pass rule as the whole audit. | Appendix B3 | — |
| `verify_numbers` | 1399 | Audit: recompute every headline number of Appendix B4 and the Finding 3 addendum from the result files and compare with the value typed into the report. | tooling | — |

#### Old paths, for documents written before the reorganisations

<!-- docrefs:ignore:begin -->
<details><summary>71 modules have moved; documents that cite the left-hand paths (for example `Jacky/EXPERIMENT_CATALOG.md`) can be updated from this table</summary>

| was | is now |
|---|---|
| `sgrna/build_features.py` | `sgrna/build/build_features.py` |
| `sgrna/build_guide_index.py` | `sgrna/build/build_guide_index.py` |
| `sgrna/build_matrix.py` | `sgrna/build/build_matrix.py` |
| `sgrna/cohort_groups.py` | `sgrna/harness/cohort_groups.py` |
| `sgrna/cost.py` | `sgrna/cost/cost.py` |
| `sgrna/crispri_screens.py` | `sgrna/compare/crispri_screens.py` |
| `sgrna/cui_screen.py` | `sgrna/compare/cui_screen.py` |
| `sgrna/curated_ablation.py` | `sgrna/cohorts/curated_ablation.py` |
| `sgrna/data_ablation.py` | `sgrna/cohorts/data_ablation.py` |
| `sgrna/decode_v_columns.py` | `sgrna/build/decode_v_columns.py` |
| `sgrna/diagnose.py` | `sgrna/controls/diagnose.py` |
| `sgrna/evaluate.py` | `sgrna/harness/evaluate.py` |
| `sgrna/ext/a_flank_fast.py` | `sgrna/build/a_flank_fast.py` |
| `sgrna/ext/base_fast.py` | `sgrna/build/base_fast.py` |
| `sgrna/ext/common.py` | `sgrna/common.py` |
| `sgrna/ext/dnashape.py` | `sgrna/features/dnashape.py` |
| `sgrna/ext/equiv_check.py` | `sgrna/controls/equiv_check.py` |
| `sgrna/ext/geom.py` | `sgrna/features/geom.py` |
| `sgrna/ext/human_shape.py` | `sgrna/compare/human_shape.py` |
| `sgrna/ext/mix_ecoli.py` | `sgrna/tuning/mix_ecoli.py` |
| `sgrna/ext/mlp_worker.py` | `sgrna/tuning/mlp_worker.py` |
| `sgrna/ext/shape_ablate.py` | `sgrna/cohorts/shape_ablate.py` |
| `sgrna/ext/shape_build.py` | `sgrna/features/shape_build.py` |
| `sgrna/ext/topend.py` | `sgrna/compare/topend.py` |
| `sgrna/ext/tune_ecoli.py` | `sgrna/tuning/tune_ecoli.py` |
| `sgrna/ext/verify_numbers.py` | `sgrna/paper/verify_numbers.py` |
| `sgrna/ext/vs_crisprhal.py` | `sgrna/compare/vs_crisprhal.py` |
| `sgrna/featurise.py` | `sgrna/build/featurise.py` |
| `sgrna/genome.py` | `sgrna/build/genome.py` |
| `sgrna/headtohead.py` | `sgrna/compare/headtohead.py` |
| `sgrna/human_baseline.py` | `sgrna/compare/human_baseline.py` |
| `sgrna/importance.py` | `sgrna/interpret/importance.py` |
| `sgrna/interp_extra.py` | `sgrna/interpret/interp_extra.py` |
| `sgrna/j_periodicity.py` | `sgrna/features/j_periodicity.py` |
| `sgrna/make_diagnostic_blocks.py` | `sgrna/build/make_diagnostic_blocks.py` |
| `sgrna/noshay_replicate.py` | `sgrna/compare/noshay_replicate.py` |
| `sgrna/notebook.py` | `sgrna/harness/notebook.py` |
| `sgrna/panel.py` | `sgrna/compare/panel.py` |
| `sgrna/post_freeze/a_flank_fast.py` | `sgrna/build/a_flank_fast.py` |
| `sgrna/post_freeze/base_fast.py` | `sgrna/build/base_fast.py` |
| `sgrna/post_freeze/common.py` | `sgrna/common.py` |
| `sgrna/post_freeze/dnashape.py` | `sgrna/features/dnashape.py` |
| `sgrna/post_freeze/equiv_check.py` | `sgrna/controls/equiv_check.py` |
| `sgrna/post_freeze/figures.py` | `sgrna/paper/figures.py` |
| `sgrna/post_freeze/flank_locus.py` | `sgrna/build/flank_locus.py` |
| `sgrna/post_freeze/fold_distance.py` | `sgrna/controls/fold_distance.py` |
| `sgrna/post_freeze/geom.py` | `sgrna/features/geom.py` |
| `sgrna/post_freeze/human_shape.py` | `sgrna/compare/human_shape.py` |
| `sgrna/post_freeze/import_check.py` | `sgrna/paper/import_check.py` |
| `sgrna/post_freeze/lit_followups.py` | `sgrna/compare/lit_followups.py` |
| `sgrna/post_freeze/mechanism.py` | `sgrna/interpret/mechanism.py` |
| `sgrna/post_freeze/mix_ecoli.py` | `sgrna/tuning/mix_ecoli.py` |
| `sgrna/post_freeze/mlp_worker.py` | `sgrna/tuning/mlp_worker.py` |
| `sgrna/post_freeze/shape_ablate.py` | `sgrna/cohorts/shape_ablate.py` |
| `sgrna/post_freeze/shape_build.py` | `sgrna/features/shape_build.py` |
| `sgrna/post_freeze/topend.py` | `sgrna/compare/topend.py` |
| `sgrna/post_freeze/tune_ecoli.py` | `sgrna/tuning/tune_ecoli.py` |
| `sgrna/post_freeze/verify_numbers.py` | `sgrna/paper/verify_numbers.py` |
| `sgrna/post_freeze/vs_crisprhal.py` | `sgrna/compare/vs_crisprhal.py` |
| `sgrna/qct.py` | `sgrna/build/qct.py` |
| `sgrna/rederive.py` | `sgrna/controls/rederive.py` |
| `sgrna/redescription.py` | `sgrna/interpret/redescription.py` |
| `sgrna/replicate_weight.py` | `sgrna/cohorts/replicate_weight.py` |
| `sgrna/representation.py` | `sgrna/interpret/representation.py` |
| `sgrna/run_ablation.py` | `sgrna/harness/run_ablation.py` |
| `sgrna/sample_complexity.py` | `sgrna/compare/sample_complexity.py` |
| `sgrna/selector_audit.py` | `sgrna/controls/selector_audit.py` |
| `sgrna/seqnet.py` | `sgrna/harness/seqnet.py` |
| `sgrna/transfer.py` | `sgrna/compare/transfer.py` |
| `sgrna/tune.py` | `sgrna/tuning/tune.py` |
| `sgrna/xgb_knobs.py` | `sgrna/tuning/xgb_knobs.py` |

</details>
<!-- docrefs:ignore:end -->

<!-- generated:end -->
