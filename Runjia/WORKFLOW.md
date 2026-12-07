# How FACER was built

The method, start to finish: the raw inputs, the twelve stages that produced the shipped models, the leakage design that
decides which numbers are quotable, what was held fixed and what was varied to check it, and the exact order of
operations inside one fit.

What is elsewhere: the findings and their defence in [`PROGRESS_REPORT.md`](PROGRESS_REPORT.md), the commands in
[`README.md`](README.md), the code module by module in [`CODE_MAP.md`](CODE_MAP.md), and the dated narrative of how the
work actually went in [`EXTENSION_LOG.md`](EXTENSION_LOG.md).

This document quotes no number of its own. `sgrna/paper/verify_numbers.py` fails if a number here appears in none of
those documents, and it checks the configuration table in Part 5 against `models/facer_tuned.json`,
`models/facer_light.json` and the `champion` entry of `results/tune_configs.json` directly, so neither the shipped
settings nor the baseline's can drift from what is on disk.

---

## Part 1: the three raw inputs

Nothing else enters the pipeline.

| input | what it is |
|---|---|
| Noshay et al. 2023's published matrix | 13,880 guides x 6,232 columns, 198 MB; guide IDs only, no sequence |
| *E. coli* K-12 MG1655 `NC_000913.2` | the reference genome, 4,639,675 bp, with gene coordinates |
| crisprHAL's repository | the curated SpCas9 and eSpCas9 screen data, and the released model for comparison |

## Part 2: the twelve stages

### 1. Reverse-engineer the published matrix

The published matrix names each guide by an ID and holds no sequence, which caps any model trained on it at 13,880 rows.
`sgrna/build/build_guide_index.py` decodes the 20-mer out of the quantum-chemical tensor columns, locates it on the
genome (13,879 of 13,880 located, 13,877 exactly once), checks the PAM, and learns the lookup tables -- all 4/16/64/256
k-mers occur in those rows, so the recovery is exact rather than approximate. `sgrna/build/decode_v_columns.py` then
shows that 5,853 of the 5,887 anonymous `V` columns are one-hot (position, k-mer) indicators, verified by rebuilding
100.000000% of 1,170,600 values from the 20-mer alone.

The point of the stage is the consequence: `sgrna/build/featurise.py` can regenerate 6,169 of the 6,232 columns from any
20-mer, so training is no longer capped at the published rows and the same parameterisation reaches DNA the original
encoding never touched.

### 2. The cohort and the label

`sgrna/build/curated_matrix.py` takes crisprHAL's curated release of the Guo et al. 2018 screen -- training and testing
files together, duplicates removed -- giving 33,567 unique guides, 24,950 of them absent from the published matrix. The
label is the read-count-filtered cutting score: depletion of cells carrying the guide, higher meaning more cutting.

Each guide is located on the genome with 1,000 nt of flank on either side, producing `curated_guide_index.csv` (strand,
coordinates, PAM, both flanks, number of genome copies) -- the table every later step reads for positions and gene
groups. The cohort spans 4,013 genes; 30,203 guides carry a gene label, and the 3,364 that fall outside every annotated
gene are grouped by 100-kb block instead.

### 3. The representation: 6,517 columns

- **Base, 6,169 columns.** The regenerated published representation, cached as `expanded_X.npy`.
- **Family A, 348 columns** (`sgrna/features/a_flank.py`). One-hot base identity and per-position monomer and dimer
  tensors at 26 positions around the protospacer; mean and standard deviation of four deliberately spread tensor series
  over windows of 50, 250, 500 and 1,000 nt; and explicit composition (GC fraction, purine fraction, longest
  homopolymer run).

Family A's shape is the result of a failure worth recording. The first version emitted every unit-and-property
combination per window, and those turned out to be near-copies of flank GC -- a correlation of 0.998 between a window
trimer summary and window GC fraction, because averaging a per-position tensor over hundreds of bases collapses it onto
base composition. It was cut to four spread series plus explicit composition, and the reach extended from 250 nt to
1,000 nt because the effect showed no sign of saturating. Fewer columns, four times the reach.

### 4. The protocol, fixed before any tuning

The analysis was frozen on 11 October 2026: no model, feature or hyperparameter choice is made against the curated
five-fold split. Everything chosen afterwards had to be chosen on a *gene* split and judged on held-out genes.

So the genes were divided once, `SPLIT_SEED = 2026` in `sgrna/tuning/tune_ecoli.py`, into DEV (2,809 genes, 21,260
guides) and CONFIRM (1,204 genes, 8,943 guides), with an assertion that the halves share no gene. Nothing about CONFIRM
is used to choose anything.

The motivation was measured rather than assumed. An earlier one-knob-at-a-time sweep found depth 4 was about 0.006 rho
too shallow, and measured that a 25-arm sweep on one fold partition carries an adaptive component of +0.0087 -- larger
than most single-knob effects. A search judged on its own folds would therefore have reported mostly itself.

### 5. The column selector, held constant

Selection is model-independent: one fixed throw-away ranker (`make_selector` in `sgrna/harness/run_ablation.py` --
XGBoost, 300 trees, depth 4, gain importance). Per DEV fold it is fitted on that fold's training rows only, and the top
900 columns are cached; every configuration then takes its top `nf` from that one ranking. The ranking is therefore
computed five times while hundreds of candidate models are fitted against it, and no configuration can shift the
selection in its own favour.

What was varied to check that this is not quietly costing anything is in Part 4.

### 6. Search, stage 1: 200 random configurations

`tune_ecoli --stage 1 --draws 200`, scored on five gene-grouped folds inside DEV at fold seed 41.

| knob | range |
|---|---|
| `max_depth` | 3, 4, 5, 6, 7, 8, 9, 10 |
| `learning_rate` | log-uniform 0.01 to 0.2 |
| `n_estimators` | 2,000 (800 when depth is 9 or more) |
| `subsample` / `colsample_bytree` | 0.5 to 1.0 / 0.3 to 1.0 |
| `min_child_weight` | log-uniform 1 to 60 |
| `reg_lambda` / `reg_alpha` | log-uniform 0.1 to 50 / 0, 0.01, 0.1, 1, 5 |
| `gamma` / `max_bin` | 0, 0, 0.1, 0.5, 2 / 256, 64 |
| `nf` (columns kept) | 150, 300, 450, 600, 900 |
| `target` | raw, rank-gauss |

Two anchors ride along in every stage: `champion`, the frozen pre-tuning model, and `depth6`, the earlier one-knob
finding. Three details matter.

- **The tree count is a free dimension.** Each model is fitted to its cap and scored at a grid of tree counts through
  `iteration_range`; the count with the best mean rho over the DEV folds becomes part of the configuration. One fit,
  nine or twelve scores. This is a small upward bias, identical for every draw including the anchors, so it cannot
  create a difference between them -- but it is a bias, and it is disclosed rather than hidden.
- **Draw *i* depends only on its own index**, so raising the draw count later never perturbs earlier draws, and a second
  search can be given a disjoint stream by an offset.
- **Everything resumes.** A configuration already in the result file is never re-scored, and the fold rankings and
  held-out predictions are cached, so a repeat costs only what is missing.

What the draws said (`--analyze`): shallower trees with slower learning and more of them win -- mean rho 0.714 at depth
4 against 0.698 at depth 10 -- and little else matters.

### 7. Search, stage 2: shrinking the winner's curse

`--stage 2`: the best stage-1 draws plus both anchors are re-scored on three *further* gene-grouped DEV partitions (fold
seeds 42, 43, 44). Any draw whose best tree count sat at the 2,000 cap is refitted with up to 4,000 trees and kept under
a new name, so the original stays on record: `d099` becomes `d099x`.

### 8. Confirm: the one evaluation that counts

`--confirm`: the anchors, the finalists and an ensemble are trained on all 21,260 DEV guides at seeds 41, 42 and 43 and
scored **once** on the 1,204 CONFIRM genes, with differences paired and bootstrapped over genes (1,000 resamples).

This is the headline: rho 0.7215 for the tuned configuration against 0.7073 for the frozen champion, a gain of +0.0143
[+0.0111, +0.0174], with depth 6 at 0.7126 in between. It is the figure the project quotes, because whole genes are held
out *and* no search ever saw them.

The check that stage 2 did its job: the gain on unseen genes (+0.0143) is as large as on the tuning folds (+0.012 at
stage 1, +0.011 to +0.013 at stage 2), so the winner's curse that inflated the earlier sweep is not what produces it.

### 9. What was run to attack the result

| arm | command | what it tests |
|---|---|---|
| a second gene split | `--split 2` | re-runs the *procedure*, not the winner: genes re-divided with seed 7, 40 fresh draws from a disjoint stream. The split-1 winner appears there only as a row flagged `contaminated`, because 847 of the new CONFIRM genes fed split 1's selection. +0.0121 against +0.0143, so selecting on the same genes is worth about +0.0022 |
| the baseline's own search | `--cohort base` | gives the 20-mer the search its comparison arm always had, on the same sealed genes. Family A's increment *widens*, from +0.1477 to +0.1547 |
| the other nuclease | `--external` | the same configurations on the eSpCas9 screen with its own 100-kb block folds |
| the column budget | `--budget` | whether 450 columns starves the model: 450 to 2,500 columns at 1,200 to 4,000 trees |
| the full-cohort protocol | `--fullcv` | rho 0.7314, for comparison with earlier tables. The code labels it "not an unbiased gain", because the settings were chosen on 70% of those same genes |

### 10. The shipped models

`sgrna/design/train_model.py` fits on all 33,567 guides and writes, per model, the trees (`.ubj`) and everything needed
to score a new guide (`.json`: the selected column names *and* their indices, the medians that fill missing values,
`n_train`, the label's meaning, its deciles for scale, provenance, and the accuracy quoted for it). The four files come
out byte for byte the ones in the repository. Part 5 gives the exact order of operations and the two configurations.

### 11. The published interface

- `sgrna/design/design_guide.py` -- genome FASTA plus a cut site in, best spacer out. It enumerates every NGG guide on
  either strand that cuts within the window (SpCas9 cuts between positions 17 and 18), reads 1,000 nt each side exactly
  as trained, scores and ranks. Guides whose 20-mer occurs at more than one NGG site are set aside, because the screen's
  score rises with the number of cuts; a seed-site count is offered as a coarse off-target flag and is explicitly not an
  off-target model. The scope is stated in the tool: SpCas9 in bacteria.
- `sgrna/design/family_a_table.py` -- family A for any genome, same column names and order; circular by default as a
  bacterial chromosome is, `--linear` to truncate windows at record ends.
- `sgrna/design/check_design.py` -- the end-to-end guard. Given only the genome and 600 random guides' coordinates, the
  tool must return the same protospacer, PAM, both flanks, all 6,517 columns and the same predictions as the curated
  index. The largest difference is 0.0 in every check, and the cut-site query lists the right guide at distance 0 in 600
  of 600.

### 12. The standing audit

Before every commit, `./run_audit.sh` recomputes every quoted number from the file that produced it and exits non-zero
on a mismatch. `--reproduce` re-runs the resumable modules against a scratch copy of `results/` and fails if a tracked
file changes by a byte. `sgrna/paper/import_check.py` asserts that every module imports, that importing writes nothing,
that no name is unbound, that nothing is defined twice, and that every header documents every flag.
`sgrna/paper/doc_refs.py` asserts that every module, path and script any document names still exists.

---

## Part 3: how leakage was designed out

Each layer blocks a different route by which a number can be flattered. Where possible the size of the route was
measured before the defence was built, so most layers have a figure attached.

**1. Row level.** No model's weights are ever fitted on a row it is scored on. This is the only layer most published
comparisons have, and on this cohort it is the weakest.

**2. Locus level: gene-grouped folds.** Gene identity explains 29% of the curated label against 16% of the published
one, so the cohort the project switched to has *more* to leak, not less. The library puts about 7.5 guides in each gene,
so row-wise KFold puts guides from one gene on both sides of the split; anything positional then identifies the locus,
and the model is rewarded for learning "guides around here score about this much". `grouped_folds` shuffles the unique
*genes* and splits those, so a gene lies wholly inside one fold.

Two details keep this honest. The guides outside every annotated gene are dropped rather than given singleton groups --
a singleton group would put each such guide in its own fold and quietly defeat the purpose -- and every arm then runs on
the same 30,203 guides, baseline included, so the deltas stay comparable even though the levels are not comparable to
the random-row table. And the cost of the harder partition was measured separately: the guide-only families cannot
memorise a locus at all and still lose 6% of their gain under grouping, which is the grouping tax every other family is
judged against. Family A retains 96%, that is nothing beyond the tax; `g_transcription` retains 79% and `h_offtarget`
23%, which is a real locus component in those two.

**3. Preprocessing.** `_impute` takes column medians from the training fold only and applies them to both sides. A
median over the whole matrix would carry validation rows into every missing value.

**4. Column selection inside the fold.** The ranking is recomputed from each fold's training rows. No global ranking
over all 6,517 columns is ever computed and reused, so the 6,517 to 900 to `nf` funnel is re-derived per fold.

**5. The selector is not a free parameter.** It is one fixed model for every configuration. If each configuration
re-ranked columns, a search could win by finding a selector-and-model pair that happened to suit the fold.

**6. The search itself: the DEV and CONFIRM split.** The +0.0087 adaptive component measured on a 25-arm sweep is what
forced this. Not a fold, not a median, not a column ranking, not a tree count from CONFIRM enters any choice; it is
scored once, at the end.

**7. The winner's curse inside DEV.** Stage 2 re-scores the finalists on three further partitions before anything
reaches CONFIRM, and the stage-1-to-CONFIRM comparison in stage 8 above says it worked.

**8. Split-to-split variation.** The gene bootstrap resamples genes *within* one split and structurally cannot show
this, so the second split re-runs the procedure rather than the winner, and reports the +0.0022 that selecting on the
same genes is worth.

**9. Symmetry of the comparison arm.** Both ablation arms had always been scored at settings chosen *with* family A
present, so the baseline was given its own search on the same genes. The increment widened.

**10. The residual no split can fix.** Family A was *designed* on this cohort, and no re-partitioning of it repairs
that. It is tested instead on a genome nothing was chosen on -- zero-shot *C. rodentium*, +0.0172 over the frozen
champion -- and on the other nuclease with its own block folds.

**11. Cross-dataset overlap, disclosed with its size.** 6,778 of the 11,898 eSpCas9 test guides are also guides of the
WT cohort, so the settings were chosen partly on the other nuclease's labels of the same guides. No weights, but the
labels fed the choice, which is exactly why the CONFIRM row and not the eSpCas9 row is the clean check.

### The exceptions, named

Three places where something is knowingly not clean, and one gap found while writing this document.

1. **rho 0.7314 (`--fullcv`) carries selection leakage.** The settings were chosen on 70% of those genes. The gap to the
   headline, about 0.010, is therefore a measurement of what selection leakage is worth on this cohort, which is why
   both figures are quoted side by side and only 0.7215 is headlined.
2. **The best tree count is a maximum over a grid.** Disclosed in stage 6 above; shared by every draw.
3. **The shipped artefact is deliberately fitted on everything**, selector included. It is a deployment object, not an
   evaluated one, which is why none of the 33,567 rows can ever score it and why its metadata quotes figures obtained
   from the protocol runs instead.
4. **The ensemble arm standardises predictions using the test set's own scale.** `confirm` averages arms after a
   z-score whose mean and standard deviation are computed on the CONFIRM predictions themselves. It cannot touch the
   headline, which is a single model, and the effect is small, but the ensemble row at 0.7246 is not clean in the way
   the single-model rows are.

---

## Part 4: what was held fixed, and what was varied to check it

The selector is the one component held constant through every experiment, which makes it the one most worth attacking.
It has been varied along eight axes and the budget it feeds along two more -- in two rounds, and the round matters,
because the first was measured with the *champion* on random-row folds and the second through the *shipped tuned model*
on whole-gene folds. Those are different questions: with the champion, ranking is nine tenths of the cost of a fold and
the model takes the top 300 columns; with the tuned model, ranking is 6.8 s of a fold's 16.9 s and the model takes 450.

**Round one, with the champion** (`sgrna/controls/selector_audit.py`, `results/selector_comparison.csv`,
`results/selector_redundancy.csv`, `results/selector_control.csv`):

| axis | varied to | result |
|---|---|---|
| a model at all | an absolute-correlation filter, and a label-free variance filter | -0.0274 and -0.0057: the model-based ranking earns its place |
| the library | LightGBM gain against XGBoost gain | 0.7033 against 0.7025 -- a tie, at three times the speed |
| the selector's size | 100 trees against 300 | -0.0018 |
| the attribution | mean absolute TreeSHAP against split gain | 0.7103 against 0.7096, a tie -- although the two selections differ in composition and share only 239 of 300 columns, so gain's known bias toward binary columns is an interpretability problem and not an accuracy one |
| the selection rule | a redundancy penalty (gain divided by one plus the largest correlation with the columns already chosen) against plain top-k | 0.7068 against 0.7083: the penalty *costs* accuracy, though it does cut the mean largest correlation to 0.547 |
| the budget: select at all? | 300 columns against every column | 0.5443 against 0.5439 on the base, 0.6432 against 0.6432 with mechanics: free |
| the budget: how many? | 150 to 900 as a searched dimension, 450 to 2,500 in the budget check | `nf` 450 is not starving the tuned model |

**Round two, through the tuned model** (`sgrna/tuning/selector_grid.py`, `results/selector_grid.csv`,
`results/selector_model.csv`, `results/selector_model_confirm.csv`), each cell paired with the baseline selector on the
same gene-grouped development folds, under two rules fixed before the run -- +0.002 and 12 of 15 folds for accuracy, and
a non-inferiority rule for speed:

| axis | varied to | result |
|---|---|---|
| depth and trees | 36 cells | the best is +0.0021 on its own fold seed and -0.0002 on 15 fresh folds; the selector's own random seed alone moves rho by as much as 0.0015, so the grid never leaves the noise |
| the learning rate and the row subsample | 16 cells, 0.02 to 0.2 by 0.3 to 1.0 | a span of 0.0028 on one seed (+0.0011 to -0.0017), and the best of them falls to -0.0007 [-0.0015, +0.0000] on 15 fresh folds: a plateau, like depth and trees |
| **the library, measured again** | LightGBM at 300 and at 100 trees | **-0.0023** [-0.0032, -0.0014], ahead in 2 of 15 folds, and -0.0040 [-0.0049, -0.0030], ahead in 0 of 15. The tie above does not carry to the model that is shipped |
| ranking without a model, measured again | the column variance, the absolute Spearman with the label, a single decision tree, extremely randomised trees | -0.0049, -0.0229, -0.0078 and -0.0015, the last of them also slower (14.4 s against 6.8 s) |
| **no ranking at all** | a random 450 of the 6,517 columns | **-0.0917**: this is what ranking is worth, and the whole spread of every sensible ranker above is a thirteenth of it |
| a cheaper route to the same ranking | the 2,000 columns of largest variance, then the same XGBoost | **+0.0003** [-0.0006, +0.0013] over 15 folds, ahead in 9 of 15, and **-0.0001** [-0.0019, +0.0018] on the 1,204 sealed genes, at **2.8x** the ranking speed. The only cell of either grid to pass a rule, and the rule it passes is the speed one |

Two outcomes are worth naming. First, the variation that looked like a free improvement was not one: LightGBM ranks as
well as XGBoost *for the champion* at three times the speed, which is why `config.SELECTOR` carries a note offering it
for exploratory sweeps -- but through the tuned model it costs 0.0023 consistently, so the reproducibility argument for
keeping `"xgboost"` (switching moves the frozen baseline figure from R2 0.2937 / rho 0.5278 to 0.2897 / 0.5251, which is
the project's harness check) is no longer the only argument. Second, the speed that was wanted is available without a
change of library at all: the same ranker, shown only the 2,000 columns of largest variance, is 2.8 times cheaper and
indistinguishable on 15 fresh folds and on the sealed genes -- which makes sense, because only 887 of the 6,517 columns
receive any gain, so the other 4,517 were never going to be selected.

## Part 5: one training run, in order

Three nested versions. The first is the atom of the whole project.

### A. One scored fit inside the search (`score_dev`, one fold)

1. **Load the cohort once.** `load_base()` in `sgrna/harness/curated.py` memory-maps `expanded_X.npy` to float32 and
   reads the label and the 20-mer list from `expanded_meta.json`.
2. **Attach family A.** `load_block("a_flank", protos)` reindexes the family's file *by protospacer* -- alignment by
   key, never by row order -- drops the columns empty on this cohort, leaving 348, and stacks them: 6,517.
3. **Mask to grouped rows.** `load_groups("gene", protos)` keeps the 30,203 guides that have a gene.
4. **Divide the genes once.** 30% of the sorted gene list is drawn without replacement at the split seed: 1,204 CONFIRM
   genes, the rest DEV, asserted disjoint.
5. **Build the fold.** `grouped_folds(g[dev], 5, seed)` takes the unique DEV genes, shuffles them at the fold seed and
   splits them five ways; the validation rows are those whose gene is in this chunk -- about 560 genes -- and the
   training rows are the rest.
6. **Rank the columns on the training rows only.** Impute with training medians, fit the fixed selector, sort its gains
   descending, keep 900. Cached per fold and seed, so this happens five times for all the configurations of a stage.
7. **Take this configuration's columns**: the first `nf` of that ranking.
8. **Re-impute on just those columns**, training medians again.
9. **Transform the target** -- raw, or rank-gauss through the inverse normal of the ranks -- computed from the training
   labels only.
10. **Fit** one `XGBRegressor` at the draw's settings and the fold seed, histogram tree method.
11. **Score at every tree count in one pass**, through `iteration_range`, and take Spearman against the held-out labels.
12. **Append to the result file after every draw**, which is what makes the search resumable.

Then the per-fold scores are averaged per tree count and the best count is taken: that is the draw's score, and the
count is now part of the configuration.

### B. The confirm fit, which produces the headline

1. Read the finalists and their tree counts from the stage-2 file.
2. For each of seeds 41, 42, 43: fit the selector on all 21,260 DEV rows and cache the top 900.
3. Take the first `nf`, impute with DEV medians, fit at the stored tree count, predict the 8,943 CONFIRM rows, cache the
   predictions.
4. The point estimate is the mean of the three seeds' Spearman values.
5. The interval is a gene bootstrap: draw 1,204 genes with replacement, concatenate *all of their rows*, recompute the
   seed-averaged rho, 1,000 times. Differences from the champion are taken on the same resample, so they are paired.

### C. The shipped fit (`sgrna/design/train_model.py`)

The deployment artefact, and the only place where fitting on everything is the correct thing to do.

1. Read the configuration, in both cases from the search that chose it. For the tuned model: the `d099x` entry of
   `results/tune_configs.json`, with the learning rate and tree count taken from the row the learning-rate search chose
   in `results/tune_cheap_tuned_sealed.csv`. For the light one: the same file's baseline entry, with the three
   cost-bearing settings taken from the row the cost-constrained grid chose in `results/tune_cheap_sealed.csv`. Nothing
   here is retyped, so a shipped file cannot drift from its own justification.
2. Load the base columns and family A for all 33,567 guides -- no gene mask here, so the guides outside genes are
   training data.
3. Impute with medians over all rows; a column that is missing everywhere becomes zero.
4. Fit the selector at seed 41 on everything and keep the top `nf`.
5. Fit the final `XGBRegressor` at the configuration below.
6. **Recompute the medians on the raw selected columns and store them** -- these are what fill a missing value when a
   *new* guide is scored, so they have to travel with the model.
7. Save the trees, and write the metadata beside them.

Note the order of steps 3 and 4: imputation precedes selection, which is the same order `design_guide` uses when
scoring a new guide. That is why `check_design` can reproduce all 6,517 columns and every prediction from the genome
alone.

The three configurations, checked by the audit: the two shipped models against their own metadata files, and the frozen
baseline against the `champion` entry of `results/tune_configs.json`, which is where it lives now that it is not a file.

**The baseline is a record, not a release, and the two shipped models are chosen for cost.** `facer_light` replaced the
baseline in `models/` because the sealed genes cannot tell the two apart and it scores 1.51 times faster (section 67 of
the extension log); the shipped tuned model takes the tuned configuration `d099x` and moves only its learning rate, which
costs nothing to score, so the same accuracy comes from fewer trees (section 68). Neither shipped model is the frozen
baseline, and the baseline's own settings have not moved: every frozen-model number in the report is measured on them.

**What the baseline is called.** `facer_frozen` in `results/transfer_vs_crisprhal_nuclease.csv`, `frozen` in
`results/design_benchmark.csv`, and `champion` in `results/tune_configs.json` and every stored table keyed to the search
that named it (`tune_stage1.csv`, `tune_stage2.csv`, `tune_confirm.csv`, `tune_cheap_sealed.csv`). Result files written
before the rename still carry the display labels **FACER default** and **original champion** for the same configuration;
they are left alone because several of them cannot be regenerated on this machine (the Colab GPU panel, the BoostMEC
comparison under Docker) and three are quiet-machine timings whose numbers would move if re-run.

**Four things are called FACER, and only two of them are files.** Two are configurations the report measures out of
fold; two are artefacts trained on every curated guide, which therefore cannot carry a held-out number of their own
beyond the sealed comparison that chose them. In order of accuracy:

| what | what it is | settings | file | where its numbers live |
|---|---|---|---|---|
| the frozen baseline | the model as it stood before the 11 October freeze, settled by one-knob-at-a-time sweeps, not by the search -- it is "default" in that sense, not untuned | the third column below | none | `tune_confirm.csv`, `tune_cheap_sealed.csv`, and every table labelled `facer_frozen` / `frozen` / `champion` / **FACER default** / **original champion** |
| the tuned configuration | the winner of the random search (stages 1 and 2 above); the headline figure and every tuned number in the report are measured on this | `d099x` in `tune_configs.json` | none | `tune_stage2.csv`, `tune_confirm.csv`, `cost_facer.csv`, `design_benchmark.csv` |
| `facer_tuned` | the tuned configuration with its learning rate moved for cost, which the sealed genes cannot tell from it (section 68) | the first column below | `models/facer_tuned.{ubj,json}` | `tune_cheap_tuned_sealed.csv`, `tune_cheap_tuned_cost.csv`, `tune_cheap_tuned_confirm.csv`, and the model's own `accuracy_in_the_paper` field |
| `facer_light` | a cheap retune out of the *baseline's* family, not a cut of the tuned model: it lands at the baseline's accuracy, not near the tuned one's (section 67) | the second column below | `models/facer_light.{ubj,json}` | `tune_cheap_sealed.csv`, `tune_cheap_confirm.csv`, `tune_cheap_cost.csv`, and the same metadata field |

So "FACER as published" is the tuned configuration, "FACER as downloaded" is `facer_tuned`, and `facer_light` trades the
whole tuning gain for its speed rather than a little of it. Every number in that last column is audited; none is
restated here, so this table cannot drift from them.

<!-- audited:config:begin -->
| setting | `facer_tuned` (shipped) | `facer_light` (shipped) | the frozen baseline (`champion`, no file) |
|---|---|---|---|
| `max_depth` | 5 | 3 | 4 |
| `learning_rate` | 0.016 | 0.12 | 0.05 |
| `n_estimators` | 2000 | 300 | 400 |
| `subsample` | 0.5116 | 0.8 | 0.8 |
| `colsample_bytree` | 0.6491 | 0.8 | 0.8 |
| `min_child_weight` | 4.3828 | 1 | 1 |
| `reg_lambda` | 0.1263 | 1.0 | 1.0 |
| `reg_alpha` | 1.0 | 0.0 | 0.0 |
| `gamma` | 0.1 | 0.0 | 0.0 |
| `max_bin` | 64 | 256 | 256 |
| `nf` | 450 | 300 | 300 |
| `target` | raw | raw | raw |
<!-- audited:config:end -->

---

## Part 6: what the workflow refused to do

- No choice made against the curated five-fold split after the freeze.
- No weights fitted on a row that is scored.
- The selector held constant rather than co-tuned, and then attacked on its own terms (Part 4).
- The baseline given its own search before its arm was quoted against.
- The number headlined is the one from genes no step ever touched, not the better-looking figure from the folds the
  settings were chosen on.
