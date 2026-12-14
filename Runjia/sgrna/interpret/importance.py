"""Importance is a property of the data only for blocks of columns, not for single columns: five tree families agree on columns at only 0.496 even with SHAP, but on blocks of columns at 0.800; two models with different features give the same score because the matrix is redundant, and dropping a model's top columns costs nothing for the same reason -- but take away a *position* of the protospacer, every encoding of it at once, and the cost is 0.112 of 0.709 against 0.0012 for a count-matched random drop, so what the redundancy defeats is the attribution to columns and not the dependence itself.

Five parts, in the order the argument was built (all Finding 5), each its own files:

  agreement      XGBoost's two importance methods rank its own top features at rho -0.02 and LightGBM's agree at +0.44, though the models score within 0.001: aggregated to the fourteen semantic blocks, do they agree?   importance_agreement.csv, importance_blocks.csv
  models         "you only tried two boosted trees, and split gain is crude": five tree families, penalised linear models, native importance, SHAP and permutation    importance_model_pairs.csv, _methods.csv, _blocks.csv
  attribution    two models, different features, same score: are they disagreeing about biology? (low overlap, but a close correlate for every column the other picked)     attribution_shap.csv, attribution_summary_shap.csv (with `--importance native`: attribution.csv, attribution_summary.csv)
  faithfulness   dropping a model's top columns costs nothing: is that because they are interchangeable? Remove the quantity (a column and its correlates), not the columns     faithfulness_groups.csv, faithfulness_clusters.csv (+ _reduced)
  positions      the quantity taken to its limit: a protospacer position, every encoding of it at once. Force the base and re-score (exactly), and drop the position and refit, each against its own control     importance_positions_substitute.csv, _profile.csv, _ablate.csv, _compare.csv, _audit.csv, _shipped.csv

    python -m sgrna.interpret.importance --parts agreement models attribution faithfulness [--summary-only]
    python -m sgrna.interpret.importance --parts agreement --folds 3          # computes, then prints the summary
    python -m sgrna.interpret.importance --parts positions --steps audit      # the exactness checks alone, no fitting

`shap_importance`, `block_of` and `kuncheva` are the helpers that `harness/evaluate.py`, `mechanism.py`, `tuned_settings.py`, `interp_extra.py` and `vs_crisprhal_interpret.py` import.
`block_of` (which region of the guide) and `positions_of` (which positions exactly) are two readings of one decode of `v_column_mapping.json`, which `_v_decoded` holds.

------------------------------------------------------------------------------------------------------------------------------
agreement
------------------------------------------------------------------------------------------------------------------------------
The puzzle this module exists to settle. On this matrix, XGBoost's two standard
importance methods -- split gain and permutation importance -- rank its own top
features at rho -0.02, i.e. independently. LightGBM's two methods agree at
+0.44. The two models score within 0.001 of each other, and they select
substantially different features.

Three explanations are possible and they have different consequences:

  (a) one model is right and the other is wrong. Then we should use the right
      one and read mechanism off it.
  (b) importance is ill-defined for individual columns here, because the matrix
      is redundant: where two columns carry the same information a tree picks
      one essentially arbitrarily, that one accumulates all the gain, and the
      other gets none. Then *neither* per-column ranking is evidence about
      biology, and LightGBM's internal agreement is a property of how it grows
      trees rather than a sign of being correct.
  (c) importance is ill-defined per column but well-defined at some coarser
      level -- the group of columns that encode one idea. Then mechanism should
      be read at that level and nowhere finer.

(b) and (c) are not exclusive, and together they are testable. If the signal is
spread across interchangeable columns, two models should disagree about *which
column* while agreeing about *which block of columns*. That is the measurement
here: the same importances, aggregated to the fourteen semantic blocks, compared
between models and between methods.

The blocks are chosen to be the granularity at which somebody would actually
make a claim -- "the seed region matters", "flank composition matters" -- not
at the granularity of one indicator variable.

------------------------------------------------------------------------------------------------------------------------------
models
------------------------------------------------------------------------------------------------------------------------------
`importance.py` compared two models (XGBoost, LightGBM) and two methods (split
gain, permutation) and found the uncomfortable result that they agree about
*blocks* of columns (rho 0.50) while disagreeing about *individual* columns
(rho -0.14), with only 138 of 300 selected columns in common. The explanation
offered was redundancy: where many columns carry the same information, which
one a model credits is close to arbitrary.

Two objections to that, and this module exists to answer both.

**"You only tried two models, and they are both boosted trees."** Boosting
grows trees on residuals, so two boosters might fail the same way for reasons
that have nothing to do with the data. The test is to ask model families that
reach a prediction by genuinely different routes -- bagged trees, which fit
independently and average; and penalised linear models, which have no column
selection step at all and assign every column a coefficient. If the
column-level disagreement is a property of the matrix, it should survive the
change of model class. If it is a property of boosting, it should not.

**"Split gain is a crude heuristic. Use SHAP."** This is the right objection to
raise and it does not survive contact with the problem. SHAP's uniqueness
theorem is about dividing credit for *one prediction* among the inputs that
produced it; it says nothing about which input is mechanistically responsible.
Given two columns carrying identical information, Shapley values split the
credit between them -- by symmetry, roughly evenly, and exactly how evenly
depends on how the particular trees happened to use them. So the prediction
here is explicit and falsifiable: **SHAP should show the same column-level
instability as gain, and the same block-level stability.** If SHAP instead
produces a ranking all models agree on, the redundancy account is wrong and
this project has been reading its own interpretability results incorrectly.

**"You are blaming the redundancy, but you only ever ran this on the redundant
matrix."** The sharpest of the three, because the explanation names the pool as
the cause and every number above was measured with the cause present. `--pool`
takes the cause away a rung at a time:

  full      6,580 columns; most of the published ones restate each other
  lossless    712; design F's pool, lossless but *not* non-redundant -- 252 of
              its 290 dinucleotide indicators are exactly the product of two of
              its 74 mononucleotide ones, so it spends 364 columns on 74
              columns of information
  mono        422; the dinucleotides dropped, so the guide is encoded once
  compact      98; 74 indicators and 24 window-composition columns, and nothing
              restates anything -- the counterpart here of the 104-column
              representation of `compact_model.py`

The redundancy account predicts agreement rises along that ladder. It is worth
noting that "lossless" and "non-redundant" are different properties and only the
second is what this argument is about: design F's pool loses no information and
restates itself heavily, which is why it is a rung and not the answer.

Each rung is also narrower, and narrowing a pool raises rank agreement for
reasons that have nothing to do with redundancy: fewer columns to disagree
about, and a top-300 selection covering 42% of 712, or all of 98, rather than
4.6% of 6,580. So two rungs carry a width control -- `matched` for `lossless`,
`compact_matched` for `compact` -- which keeps the family-A columns of its rung
and replaces the guide indicators with the same number of base columns drawn at
random: width, selection budget and family-A columns matched, restatement left
in. **Read a rung against its control, not against `full`,** which differs in
both at once. `rho_column_shared` is reported for the same reason -- the rank
correlation over the family-A columns, which a rung and its control hold in
common -- with `n_shared` beside it, because that support is 348 columns for one
pair and 24 for the other.

Three importance methods are computed where each applies:

  native       split gain (boosters), PredictionValuesChange (CatBoost),
               impurity decrease (forests), |coefficient| on standardised
               columns (linear). What a practitioner reads off by default.
  shap         TreeSHAP mean |phi| over validation rows, for the five tree
               models. Model-agnostic in principle, tractable here only for
               trees. For a linear model SHAP is proportional to the
               standardised coefficient, so the native column already is it.
  permutation  drop in validation rho when one column is shuffled. The only
               method that is defined identically for every model, and the
               only one measured against held-out data.

------------------------------------------------------------------------------------------------------------------------------
attribution
------------------------------------------------------------------------------------------------------------------------------
The observation that prompts this: XGBoost's own two importance methods rank
its top features at rho -0.02 (i.e. independently), LightGBM's agree at +0.44,
the two models pick substantially different features, and they score the same.
That sounds like a contradiction. It is not -- but saying so is worth nothing
without a test, so this module runs one.

The hypothesis is **redundancy**: the matrix carries each underlying quantity in
many correlated columns, so there are many near-equivalent ways to reach the
same prediction. If that is right, then the two models' chosen columns should
be *different names for the same variables* -- different labels, same
information -- and three things should hold:

  1. Column overlap between the two top sets should be low.
  2. But every column one model picked and the other did not should have a
     close correlate inside the other model's set.
  3. And the *share of importance* each model gives to each kind of feature
     should agree, even though the individual columns do not.

The alternative hypothesis -- that the models have genuinely found different
biology -- predicts low overlap, *no* close correlates, and disagreeing shares.

A permuted-column control is included for scale: two selections that genuinely
share nothing still overlap a little by luck, and the matched-correlate
statistic needs a null to be read against.

------------------------------------------------------------------------------------------------------------------------------
faithfulness
------------------------------------------------------------------------------------------------------------------------------
The existing faithfulness check removes each model's top 20 **columns** and
refits: it costs +0.008 for LightGBM and +0.003 for XGBoost, barely more than
removing 20 columns at random. That was read as "the top of the ranking is not
load-bearing".

There is a competing reading, and it is the more likely one on this matrix. If
the top 20 columns are twenty spellings of the same few quantities, then removing
them removes no *information* -- the model rebuilds the same function from the
correlates left behind. On that reading the test says nothing about whether the
attribution is right; it only re-demonstrates redundancy.

The two readings separate if you remove the *quantity* rather than the columns.
So: take the top-ranked column, remove it together with everything correlated
with it above a threshold -- that whole set is one "thing" -- then the next
surviving column and its correlates, and so on. Removing the first few things
should hurt, if the ranking has found anything real.

Controls, because an arm that removes 900 columns and loses accuracy has not
proved anything on its own:

  matched random   the same number of columns, chosen at random
  matched blocks   the same number of columns, taken as whole correlation
                   clusters built around randomly chosen seeds

The second is the one that matters: it removes the same amount of *structure*,
just not the structure the ranking pointed at.

Report section: Finding 5.

------------------------------------------------------------------------------------------------------------------------------
positions
------------------------------------------------------------------------------------------------------------------------------
`faithfulness` removes a column and its correlates. A protospacer position is
the same move with nothing left over: the base at position 17 is encoded in one
monomer indicator, one dimer, one trimer and one tetramer window, plus the
quantum descriptors of each -- 355 columns at the edge of the guide, 1,287 in
the middle -- and no column outside that set is a function of it. Removing them
removes the quantity exactly, not approximately.

That matters because the argument above leaves a hole. SHAP ranks
`p20basepair.Hbond.energyraw` first and T at position 20 first in the reduced
set, and `mechanism.bases` finds its largest marginal effect at the same place.
But claim 1 says a per-column ranking on this matrix is a statement about the
selector, which is an objection to both: the first is where a fitted tree put
its splits, the second is confounded by everything that travels with the base at
position 20. Neither is a perturbation.

Two perturbations, each with the control the question needs:

  substitute   force the base and re-score. 6,169 of the 6,517 columns are a
               pure function of the 20-mer, and `base_fast.column_plan` rebuilds
               any subset of them from base codes, so forcing position *p* to
               base *b* gives the feature vector the pipeline would have built
               had the genome read that way -- bit for bit, asserted every fold
               and checked again in `audit`. This is what permutation importance
               cannot do here: permuting one of the 355 coupled columns makes a
               row that no sequence can produce, so the model is scored off its
               own support. The control is the other 19 positions, swept the
               same way.
  ablate       drop the position, re-select, refit, score. The control is a drop
               of the same *number* of columns chosen at random, because a
               position at the edge of the guide owns 355 columns and one in the
               middle 1,287, so the arms are not width-matched in columns and
               the loss means nothing on its own. Run at two depths, because a
               null at one capacity is not a null, and with a leak check: how
               well the dropped base can still be read off the survivors.

What the flank block costs in exactness: the 348 family-A columns are read from
the 1 kb either side and are not rebuilt, and of them exactly four
(`eng.flank.qct.dimer.*.u1`, whose dimer window opens at u1 and so covers
protospacer position 1) plus the up-window summaries, which average 50 to 1,000
such values, depend on the protospacer at all -- and only on position 1. Holding
the flank fixed is therefore exact for positions 2 to 20 and slightly wrong for
position 1 alone. `audit` names the four columns.

What the part cannot say. Nothing here was measured in a cell, and the cohort
holds no two guides that differ at a single position (checked: none at 20, at 18
or at 1, even allowing the PAM to differ), so the substitution is the model
extrapolating to a sequence the screen never contained. Its agreement with the
marginal map is consistency between two readings of one dataset, not evidence
that either is unconfounded. `--shipped` sweeps the shipped artifacts over their
own training rows, so it describes what the design tool does and says nothing
about generalisation.

Report section: Finding 5.

------------------------------------------------------------------------------------------------------------------------------
usage
------------------------------------------------------------------------------------------------------------------------------
The first four parts work on the published matrix with family A joined (the base columns of `data/interim/base_X.npy`, 13,880 guides, plus the columns of `a_flank`) and
impute inside each training fold. The folds are shuffled K-fold over rows (seed 41), not whole genes. **`positions` works on the curated cohort instead** -- the 33,567
guides and 6,517 columns of `cohorts.data_ablation.load`, five folds at each of seeds 41, 42 and 43 -- because it needs the protospacers to rebuild columns from, and
its numbers are therefore not comparable fold for fold with the other four parts' (its baseline is rho 0.7085 at depth 4). `--parts` names which of the five to run, in
the order given; the other flags each belong to one or two parts and are ignored by the rest.

Run:
    ./run_ext.sh sgrna.interpret.importance --parts agreement models attribution faithfulness      # all four parts, in the order of the argument
    ./run_ext.sh sgrna.interpret.importance --parts attribution --importance native --top 50      # one part, with its own flags
    ./run_ext.sh sgrna.interpret.importance --parts attribution --importance native --seed-spread   # that part at three seeds, for the spread of its shares
    ./run_ext.sh sgrna.interpret.importance --parts attribution --importance shap --seed-spread     # the same for the SHAP arm (attribution_seeds_shap.csv)
    ./run_ext.sh sgrna.interpret.importance --parts models --seed-spread [--seeds 41 42 43]         # the seven-family run at three seeds, each in its own files
    ./run_ext.sh sgrna.interpret.importance --parts agreement models faithfulness --summary-only  # print the stored summaries and fit nothing
    ./run_ext.sh sgrna.interpret.importance --parts faithfulness --reduced --fixed 5 15 30        # faithfulness on the reduced representation
    ./run_ext.sh sgrna.interpret.importance --parts models --pool lossless                        # models on design F's lossless pool
    ./run_ext.sh sgrna.interpret.importance --parts models --pool matched --pool-seed 42          # and its width control, second draw
    ./run_ext.sh sgrna.interpret.importance --parts models --pool compact                         # the rung where nothing restates anything
    ./run_ext.sh sgrna.interpret.importance --parts models --pool-ladder                          # every rung and control already run, in one table
    ./run_ext.sh sgrna.interpret.importance --parts positions                                     # the whole positions part: audit, substitute, ablate, compare
    ./run_ext.sh sgrna.interpret.importance --parts positions --steps ablate --positions 20 18 14 4 --random-controls   # four positions against their count-matched controls
    ./run_ext.sh sgrna.interpret.importance --parts positions --steps substitute --shipped        # and the shipped artifacts over their own training rows

Flags:
    --parts NAME [NAME ...]   which parts to run, in the order given (required); choices agreement, models, attribution, faithfulness, positions, each described in its section above
      agreement      XGBoost against LightGBM: each model's gain importance and the permutation importance of its top 300 columns (3 repeats), compared at the level
                     of columns and of the fourteen blocks of `block_of`, per fold. Writes results/importance_agreement.csv and results/importance_blocks.csv, then
                     prints the means over folds and the share of gain per block.
      models         seven model families (XGBoost, LightGBM, random forest, extra-trees, ridge, elastic net, and CatBoost when installed) with native importance,
                     TreeSHAP (the tree models) and permutation importance (the model's top 300 columns, 2 repeats): agreement between methods within a model and
                     between models within a method, and the share per block, on the columns `--pool` names. Writes results/importance_model_pairs.csv,
                     results/importance_model_methods.csv and results/importance_model_blocks.csv (a pool other than `full` writes the same three names suffixed
                     with the pool, and a width control with its draw seed too -- `_lossless`, `_matched41` -- so a narrow-pool arm never overwrites the numbers
                     the audit pins), then prints the summaries. Those numbers are one draw of a three-fold split at one seed, so `--seed-spread` runs the arm at
                     each of `--seeds` into `_s<seed>` files of its own and writes results/importance_model_seeds.csv, the figures the report quotes at each seed.
      attribution    one fold (the first of a five-fold shuffled split): XGBoost and LightGBM each pick their top 300 columns by `--importance`; the top `--top` of
                     each are compared (how many are shared; |correlation| of each column only XGBoost picked with its closest column in the LightGBM set, against
                     random columns as a null; share of importance by kind of column). Always fits (ignores `--summary-only`). Writes results/attribution_shap.csv
                     (one row per column only XGBoost picked) and results/attribution_summary_shap.csv (share by kind); with `--importance native` the files are
                     results/attribution.csv and results/attribution_summary.csv. Everything it writes is one draw -- one fold of one split at one seed -- so
                     `--seed-spread` runs it at seeds 41, 42 and 43 and writes results/attribution_seeds.csv instead, which is the precision to read the shares at.
      faithfulness   remove from XGBoost and from LightGBM their top SHAP-ranked "quantities" (a column together with every column correlated with it at |r| >=
                     `--tau`; 1, 2, 3 and 5 of them), refit and measure the change in held-out rho, against three controls of the same size (random columns; random
                     whole clusters; the same number of top single columns), and the original test at fixed counts of top and random columns (`--fixed`). Writes
                     results/faithfulness_groups.csv (fold, model, arm, things_removed, n_columns_removed, spearman, delta) and results/faithfulness_clusters.csv
                     (the clusters themselves), then prints the summaries.
      positions      two perturbations of a protospacer position on the curated cohort (33,567 guides, 6,517 columns; seeds 41 42 43, five folds each), in four steps
                     chosen by `--steps`: `audit` checks the rebuild is bit-exact and decomposes the column count of a position (writes
                     results/importance_positions_audit.csv); `substitute` forces every position to every base on held-out guides and records the shift in prediction
                     (results/importance_positions_substitute.csv per position and base, results/importance_positions_profile.csv per fold and position); `ablate`
                     drops every column that is a function of a position, re-selects, refits and scores, with a count-matched random-drop arm under
                     `--random-controls` and a leak check (results/importance_positions_ablate.csv); `compare` puts the counterfactual effect beside the marginal one
                     of `mechanism.bases` (results/importance_positions_compare.csv, needs results/mechanism_position_base.csv and the substitute output).
    --summary-only   agreement, models, faithfulness: print the stored summary from the result files and fit nothing (default: compute, then print)
    --folds N        agreement, models, faithfulness: number of cross-validation folds (default 3)
    --shap-rows N    models: validation rows sampled for SHAP (default 1000)
    --pool {full,lossless,mono,compact,matched,compact_matched}   models: which columns the arm sees (default full). Four rungs of one ladder, each holding less
                     restatement than the last: full, all 6,580 columns; lossless, design F's 712-column pool (the 364 non-ambiguous mono- and dinucleotide
                     indicators plus the 348 of family A), which loses no information but spends 364 columns on 74 columns of it; mono, 422, the dinucleotides
                     dropped; compact, 98, the 74 mononucleotide indicators and the 24 window-composition columns, where nothing restates anything. Then two width
                     controls -- matched for lossless and compact_matched for compact -- each keeping its rung's family-A columns and drawing the same number of base
                     columns at random, so width, selection budget and family-A columns match and the redundancy does not. Read a rung against its control, not
                     against full, which differs in both the redundancy and the width. Each pool writes its own files.
    --pool-seed N    models: which base columns a width control draws (default 41); part of the control's file names, so three draws keep three files
    --pool-ladder    models: fit nothing; collect every `--pool` arm already run into one table over the five tree families, and count how much of design F's pool
                     restates the rest of it (results/importance_restatement.csv) and why no candidate control is accuracy-matched
                     (results/importance_pool_accuracy.csv), recomputing each arm's width, block count
                     and shared support from `pool_columns` and raising if a stored one no longer matches. Three column-level statistics appear side by side because
                     they differ only in support: `rho_column` over the union of the two models' top-300 sets, `rho_column_all` over every column of the pool, and
                     `rho_column_shared` over the family-A columns a rung holds in common with its width control. Writes results/importance_pool_ladder.csv
    --top N          attribution: how many of each model's top columns are compared (default 50)
    --seed N         attribution: seed of the fold split, the models and the random control (default 41); the other parts always use 41
    --importance {native,shap}   attribution: how each model ranks its columns, native split gain or mean |SHAP| over the validation rows (default shap); also
                                 decides the file names above
    --tau R          faithfulness: |correlation| above which two columns count as the same quantity (default 0.7)
    --fixed N [N ...]   faithfulness: the column counts of the original drop-the-top-N test, each against N random columns (default 20 50 100); counts of at least
                        the matrix width are skipped, so pass counts that are matched fractions of the width when comparing representations of different widths.
                        **The stored files were produced with different counts for the two representations** -- the committed
                        results/faithfulness_groups.csv with `--fixed 170 424` (the counts that match the reduced set's top-20
                        share of SHAP, which is what the report's matched-share comparison reads) and the committed
                        results/faithfulness_groups_reduced.csv with the default 20 50 100. Re-running either part for some other
                        output, such as --top-columns, rewrites its groups file too: pass the counts above, or the arms the audit
                        pins read are silently replaced and four checks go to nan
    --reduced        faithfulness: run on the reduced representation (the 364 mono- and di-nucleotide indicators, the hand-named leftovers and family A) instead of
                     all columns; writes results/faithfulness_groups_reduced.csv and results/faithfulness_clusters_reduced.csv instead
    --top-columns N  faithfulness: how many columns of the SHAP ranking to store by name in results/faithfulness_shap_columns.csv (default 40). The cluster
                     file names only each cluster's first column, so without this the ranking SHAP actually produces is computed and thrown away
    --steps NAME [NAME ...]   positions: which of the part's four steps to run; choices audit, substitute, ablate, compare (default all four, in that order)
    --seeds N [N ...]   positions: KFold shuffle seeds, one five-fold split each (default 41 42 43, the project's three-seed standard). Not `--seed`, which is
                     attribution's single fold seed; the two are separate flags because the parts work on different matrices
    --positions N [N ...]   positions: which protospacer positions `ablate` removes, 1-based (default every position 1 to 20). `substitute` always sweeps all 20,
                     since the other 19 are its control
    --depths N [N ...]   positions: the max_depth values `ablate` fits at (default 4 8). A null at one capacity is not a null, so the default runs two
    --settings NAME  positions: whose hyperparameters the fits use, facer_default (depth 4, 400 trees, 300 columns; the frozen baseline) or facer (depth 5, 4,000
                     trees, 450 columns; the published model, about ten times the cost). Default facer_default. Transcribed in FACER_SETTINGS from models/facer*.json
    --shipped        positions: also sweep the two shipped artifacts themselves, unrefitted, over all 33,567 guides. Those are their training rows, so the sweep
                     says what the design tool's models do and nothing about generalisation. Writes results/importance_positions_shipped.csv
    --random-controls   positions: `ablate` adds, for each position it tests, an arm that drops the same number of columns drawn uniformly from all 6,517. Without
                     it the positional losses have nothing to be read against, because a position at the edge of the protospacer owns 355 columns and one in the
                     middle up to 1,287
    --append         positions: `ablate` merges its rows into results/importance_positions_ablate.csv instead of replacing it, keeping the newer row where
                     (seed, fold, depth, position, arm) repeats. The profile over all 20 positions and the three-seed reading of a few of them are two runs of very
                     different cost, and this is how they end up in one file
    --subsample N    positions: use only the first N held-out guides of each fold in `substitute` (default 0, meaning all of them)

Other modules import `block_of(name)` (the block of a column name), `shap_importance(model, X, n_rows, seed, linear_std)` (mean |SHAP| per column, or None) and `kuncheva(a, b, n_total)`
(chance-corrected overlap of two selections); the private `_models`, `_native`, `_shap`, `IS_TREE` and `_v_positions` are used by `compact_model` and `tuned_settings`. The importers are
`harness/evaluate`, `interpret/mechanism`, `interpret/tuned_settings`, `interpret/interp_extra`, `interpret/compact_model`, `interpret/vs_crisprhal_interpret` and `controls/equiv_check`
(for `_model`).

Every model this module fits is built by `_model(name, seed)`, which is `harness.evaluate._make` with `OWN_SETTINGS` on top. Those are the three settings that predate the shared factory and
that every stored number here was measured at -- the two forests at 200 trees rather than 400, the elastic net at alpha 0.001 rather than 0.05 -- declared in one place instead of written out
again. `controls/equiv_check --fit-helper` records what the seven names come out as, so an edit to either side fails the audit rather than moving `importance_model_*.csv`.

Reads:   data/interim/base_X.npy and base_meta.json (the published matrix, cached from data/raw/ecoli_feature_matrix.csv on first use),
         data/interim/features/a_flank.csv, data/interim/v_column_mapping.json (which guide position each indicator column V... stands for, through
         `build.decode_v_columns.load`), and for the summaries the result files named above; `positions` reads the curated cohort through
         `cohorts.data_ablation.load`, results/mechanism_position_base.csv (its `compare` step) and models/facer*.json (its `--shipped` step)
Writes:  results/attribution_seeds.csv and results/attribution_seeds_shap.csv, results/importance_model_seeds.csv, the sweep's own rows going into the three tables below (--seed-spread), results/importance_pool_ladder.csv, results/importance_restatement.csv, results/importance_pool_accuracy.csv, results/importance_agreement.csv, results/importance_blocks.csv, results/importance_model_pairs.csv, results/importance_model_methods.csv,
         results/importance_model_blocks.csv (one table each since 14 December, keyed by `pool`, `pool_seed` and `seed`: `--pool` and `--seeds` replace their own arm's rows and leave every other arm's alone), results/attribution_shap.csv, results/attribution_summary_shap.csv (or results/attribution.csv,
         results/attribution_summary.csv), results/faithfulness_groups.csv, results/faithfulness_clusters.csv, results/faithfulness_shap_columns.csv (the SHAP
         ranking itself, named: fold, model, rank, column, mean_abs_shap, share_of_total -- the cluster file names only each cluster's first column, so which
         columns SHAP ranks highest could not be read off it) (and the `_reduced` trio with `--reduced`), results/importance_positions_audit.csv,
         results/importance_positions_substitute.csv, results/importance_positions_profile.csv, results/importance_positions_ablate.csv,
         results/importance_positions_compare.csv and results/importance_positions_shipped.csv (`--shipped`)
"""
from __future__ import annotations

import argparse
import itertools
import pathlib
import re
import time

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from .. import config
from ..common import OUT

AGREEMENT = OUT / "importance_agreement.csv"
BLOCKS = OUT / "importance_blocks.csv"

# The protospacer, and which positions a column is a function of. One decode of
# data/interim/v_column_mapping.json serves `block_of` (which region of the guide a column belongs
# to), `positions_of` (which positions exactly, which the `positions` part needs) and
# `base_fast.column_plan` (which takes the decoded dict whole).
NP_POS = 20
POSITIONS = tuple(range(1, NP_POS + 1))
BASES = "ACGT"
CODE = {c: i for i, c in enumerate(BASES)}
N_BASE = 6169           # the columns that are a pure function of the 20-mer; the other 348 are family A
WIDTH = {"monomer": 1, "basepair": 1, "dimer": 2, "trimer": 3, "tetramer": 4}
QCT_RE = re.compile(r"^p(\d+)(monomer|basepair|dimer|trimer|tetramer)\.")
# the only family-A columns that read the protospacer: a dimer window opening at u1 covers u1 and position 1
FLANK_P1 = re.compile(r"^eng\.flank\.qct\.dimer\..*\.u1$")

_V_DECODED: dict | None = None
_V_MAP: dict | None = None


def _v_decoded() -> dict:
    """`build.decode_v_columns.load()`, cached: {"mapping": {column: {unit, position, kmer, ...}}}."""
    global _V_DECODED
    if _V_DECODED is None:
        from ..build.decode_v_columns import load as _load_v
        _V_DECODED = _load_v()
    return _V_DECODED


def _v_positions() -> dict:
    """{column name: the position its k-mer starts at}, over the 5,853 identified indicators."""
    global _V_MAP
    if _V_MAP is None:
        _V_MAP = {k: v["position"] for k, v in _v_decoded()["mapping"].items()}
    return _V_MAP


def positions_of(name: str, v_mapping: dict | None = None) -> set:
    """Which protospacer positions the column is a function of, as a set (empty for a flank column).

    A k-mer column covers `WIDTH[unit]` positions from the one its name or the mapping gives it, so a
    position at the edge of the protospacer is covered by one window of each unit and a middle position
    by several: 355 columns are a function of position 20 and 1,287 of position 11 (`positions` audit).
    `v_mapping` is `decode_v_columns.load()` whole, the form `base_fast.column_plan` also takes.
    """
    m = QCT_RE.match(name)
    if m:
        start, unit = int(m.group(1)), m.group(2)
        return set(range(start, start + WIDTH[unit]))
    v = (v_mapping or _v_decoded())["mapping"].get(name)
    if v is not None:
        return set(range(int(v["position"]), int(v["position"]) + WIDTH[v["unit"]]))
    if FLANK_P1.match(name):
        return {1}
    return set()


def block_of(name: str) -> str:
    """The semantic group a column belongs to.

    Sixteen labels, of which fourteen occur on this matrix: the protospacer's
    one-hot indicators split into three regions plus the unmapped ones, the
    quantum descriptors split by k-mer size, the published hand-named columns,
    and family A split by what kind of thing it measures. `flank: other` and
    `other engineered` are empty here -- every family-A column matches one of
    the four patterns above -- so the result files carry fourteen blocks, and
    the lossless pool of `--pool` carries seven.
    """
    # Family A, by what it measures rather than where
    if name.startswith("eng.flank."):
        if ".seq." in name:
            return "flank: bases within 10 nt"
        if ".qct." in name:
            return "flank: quantum within 10 nt"
        if ".comp." in name:
            return "flank: window composition"
        if ".win." in name:
            return "flank: window quantum"
        return "flank: other"
    if name.startswith("eng."):
        return "other engineered"

    # Quantum descriptors, by k-mer size
    m = QCT_RE.match(name)
    if m:
        return f"protospacer quantum: {m.group(2)}"

    # One-hot indicators, by region of the guide
    if re.match(r"^V\d+", name):
        pos = _v_positions().get(name)
        if pos is None:
            return "protospacer indicators: unmapped"
        if pos <= 5:
            return "protospacer indicators: pos 1-5 (PAM-distal)"
        if pos <= 15:
            return "protospacer indicators: pos 6-15 (middle)"
        return "protospacer indicators: pos 16-20 (seed)"

    return "published hand-named"


def shap_importance(model, X, n_rows: int = 1000, seed: int = 0,
                    linear_std: np.ndarray | None = None) -> np.ndarray | None:
    """Mean |SHAP value| per column: the importance this project now reports.

    Measured against gain (`importance_models.py`), SHAP agrees across seven
    model families at rho 0.50 per column and 0.80 per block where gain agrees
    at 0.05, and it removes a 26-percentage-point artefact from XGBoost's
    attribution -- gain over-credits a binary column used in many shallow
    nodes, because it counts fit improvement at split time rather than effect
    on the output. Everything in the docs that reports where importance goes is
    generated through here.

    TreeSHAP for tree ensembles, on a subsample of `n_rows` (exact SHAP is
    linear in rows, so the subsample is for cost, not approximation of the
    method). For a linear model the Shapley value of column j is
    coef_j * (x_j - mean_j), so mean |SHAP| is |coef_j| * mean|x_j - mean_j| --
    proportional to the standardised coefficient and computable without the
    `shap` package; pass the training column standard deviations as
    `linear_std`. Returns None for a model that is neither.
    """
    rng = np.random.default_rng(seed)
    if linear_std is not None and hasattr(model, "coef_"):
        coef = np.abs(np.asarray(model.coef_, dtype=float)).ravel()
        return coef * np.asarray(linear_std, dtype=float)
    try:
        import shap
    except ImportError:
        return None
    idx = rng.choice(X.shape[0], size=min(n_rows, X.shape[0]), replace=False)
    try:
        ex = shap.TreeExplainer(model)
        phi = ex.shap_values(X[idx], check_additivity=False)
    except Exception:
        return None
    return np.abs(np.asarray(phi, dtype=float)).mean(axis=0)


def kuncheva(a: set, b: set, n_total: int) -> float:
    """Overlap of two equal-size selections, corrected for chance."""
    k = len(a)
    if k == 0 or k == n_total:
        return np.nan
    expected = k * k / n_total
    return (len(a & b) - expected) / (k - expected)


def _gain(model, n_cols: int) -> np.ndarray:
    imp = np.asarray(model.feature_importances_, dtype=float)
    if imp.shape[0] != n_cols:
        raise ValueError("importance length mismatch")
    s = imp.sum()
    return imp / s if s > 0 else imp


def _permutation(model, X, y, idx, n_repeats: int = 3, seed: int = 0):
    """Drop in rank correlation when one column is shuffled."""
    rng = np.random.default_rng(seed)
    base = spearmanr(y, model.predict(X)).statistic
    out = np.zeros(len(idx))
    for j, col in enumerate(idx):
        drops = []
        for _ in range(n_repeats):
            saved = X[:, col].copy()
            X[:, col] = rng.permutation(saved)
            drops.append(base - spearmanr(y, model.predict(X)).statistic)
            X[:, col] = saved
        out[j] = float(np.mean(drops))
    return out


def agreement(families=("a_flank",), seed: int = 41, n_splits: int = 3,
        n_features: int | None = None, verbose: bool = True):
    from sklearn.model_selection import KFold

    from ..build.build_matrix import load_dataset
    from ..harness.run_ablation import _impute

    n_features = n_features or config.N_FEATURES
    X, y, names, _, _ = load_dataset(list(families), verbose=verbose)
    names = np.asarray(names)
    blocks = np.array([block_of(n) for n in names])
    if verbose:
        print(f"  {X.shape[1]:,} columns in {len(set(blocks))} blocks")

    agree_rows, block_rows = [], []
    kf = KFold(n_splits=n_splits, shuffle=True, random_state=seed)
    for fold, (tr, va) in enumerate(kf.split(X), start=1):
        X_tr, X_va = _impute(X[tr], X[va])
        y_tr, y_va = y[tr], y[va]

        models = {name: _model(name, seed) for name in ("xgboost", "lightgbm")}

        gains, tops, perms = {}, {}, {}
        for name, m in models.items():
            m.fit(X_tr, y_tr)
            g = _gain(m, X.shape[1])
            top = np.argsort(g)[::-1][:n_features]
            gains[name] = g
            tops[name] = top
            perms[name] = _permutation(m, X_va.copy(), y_va, top, seed=seed)
            if verbose:
                print(f"    fold {fold} {name}: fitted", flush=True)

        # --- how much do the two models agree about individual columns? -----
        a, b = set(tops["xgboost"].tolist()), set(tops["lightgbm"].tolist())
        union = sorted(a | b)
        agree_rows.append(dict(
            fold=fold, level="column",
            selected_overlap=len(a & b),
            selected_kuncheva=kuncheva(a, b, X.shape[1]),
            gain_vs_gain_rho=float(spearmanr(gains["xgboost"][union],
                                             gains["lightgbm"][union]).statistic),
            xgb_gain_vs_perm_rho=float(spearmanr(
                gains["xgboost"][tops["xgboost"]], perms["xgboost"]).statistic),
            lgb_gain_vs_perm_rho=float(spearmanr(
                gains["lightgbm"][tops["lightgbm"]], perms["lightgbm"]).statistic),
        ))

        # --- and about blocks of columns? -----------------------------------
        labels = sorted(set(blocks))
        agg = {}
        for name in models:
            g = pd.Series(gains[name]).groupby(blocks).sum()
            p = pd.Series(perms[name], index=blocks[tops[name]]).groupby(level=0).sum()
            agg[name] = (g.reindex(labels).fillna(0.0),
                         p.reindex(labels).fillna(0.0))
            for lab in labels:
                block_rows.append(dict(
                    fold=fold, model=name, block=lab,
                    n_cols=int((blocks == lab).sum()),
                    gain_share=float(agg[name][0][lab]),
                    perm_share=float(agg[name][1][lab]),
                ))

        agree_rows.append(dict(
            fold=fold, level="block",
            selected_overlap=np.nan, selected_kuncheva=np.nan,
            gain_vs_gain_rho=float(spearmanr(agg["xgboost"][0],
                                             agg["lightgbm"][0]).statistic),
            xgb_gain_vs_perm_rho=float(spearmanr(agg["xgboost"][0],
                                                 agg["xgboost"][1]).statistic),
            lgb_gain_vs_perm_rho=float(spearmanr(agg["lightgbm"][0],
                                                 agg["lightgbm"][1]).statistic),
        ))

    ag = pd.DataFrame(agree_rows)
    bl = pd.DataFrame(block_rows)
    OUT.mkdir(parents=True, exist_ok=True)
    ag.to_csv(AGREEMENT, index=False)
    bl.to_csv(BLOCKS, index=False)
    return ag, bl


def agreement_summary():
    ag = pd.read_csv(AGREEMENT)
    bl = pd.read_csv(BLOCKS)
    print("\n== agreement, by granularity (mean over folds) ==")
    print(ag.groupby("level")[["selected_overlap", "selected_kuncheva",
                               "gain_vs_gain_rho", "xgb_gain_vs_perm_rho",
                               "lgb_gain_vs_perm_rho"]]
          .mean().round(3).to_string())
    print("\n== share of total gain per block ==")
    piv = (bl.groupby(["block", "model"])["gain_share"].mean().unstack()
           * 100).round(1)
    piv["n_cols"] = bl.groupby("block")["n_cols"].first()
    print(piv.sort_values("lightgbm", ascending=False).to_string())
    return ag, bl


# ======================================================================================================  models
PAIRS = OUT / "importance_model_pairs.csv"
METHODS = OUT / "importance_model_methods.csv"
SHARES = OUT / "importance_model_blocks.csv"

POOLS = ("full", "lossless", "mono", "compact", "matched", "compact_matched")

# (guide indicators to keep, family-A blocks to keep or None for all, replace the guide
#  indicators with the same number of random base columns)
_POOL_SPEC = {
    "lossless":        (("monomer", "dimer"), None, False),
    "matched":         (("monomer", "dimer"), None, True),
    "mono":            (("monomer",),         None, False),
    "compact":         (("monomer",), ("flank: window composition",), False),
    "compact_matched": (("monomer",), ("flank: window composition",), True),
}


def _model_rows(frame: pd.DataFrame, pool: str = "full", pool_seed: int = 41, seed: int = 41) -> pd.DataFrame:
    """The rows of one `models` arm, out of the merged table: the arm and the seed are columns.

    Until 14 December each arm and each seed had three files of its own -- 40 in all, on two schemas, the
    published three carrying neither `pool` nor `seed` although every row of them was one pool at one seed.
    They are now three tables keyed by `pool`, `pool_seed` and `seed`, which is the same information with the
    key inside the file rather than in its name. Nothing was recomputed in the merge: the full-pool seed-41
    rows are the ones the sweep refitted, and they matched the published file on every shared column, all 156
    rows of `pairs`, to the digit.
    """
    d = frame
    for col, val in (("pool", pool), ("pool_seed", pool_seed), ("seed", seed)):
        if col in d.columns:
            d = d[d[col] == val]
    return d.reset_index(drop=True)


def _write_model_rows(frame: pd.DataFrame, path: pathlib.Path, pool: str, pool_seed: int, seed: int):
    """Replace this arm's rows in the merged table, keeping every other arm's."""
    frame = frame.assign(seed=seed)
    if path.exists():
        old = pd.read_csv(path)
        if {"pool", "pool_seed", "seed"} <= set(old.columns):
            old = old[~((old.pool == pool) & (old.pool_seed == pool_seed) & (old.seed == seed))]
        frame = pd.concat([old, frame], ignore_index=True)
        frame = frame.sort_values([c for c in ("pool", "pool_seed", "seed", "fold") if c in frame.columns])
    frame.to_csv(path, index=False)


def pool_columns(pool: str, names, family_of, pool_seed: int = 41) -> np.ndarray:
    """Which columns a `models` arm sees. The argument of this module is that per-column
    importance is ill-defined *because the matrix restates itself*, so the pool is the
    variable that argument is about, and running only on `full` leaves it untested.

    A ladder of four pools, each holding less restatement than the last:

      full      6,580 columns, the 6,232 published ones plus the 348 of family A. Most of
                the published ones restate each other.
      lossless    712 -- design F's pool: the 364 non-ambiguous mono- and dinucleotide
                indicators plus family A. The 20-mer is recoverable, so it loses nothing,
                but it is *not* non-redundant: of its 290 dinucleotide indicators, 252 are
                exactly the elementwise product of two of its 74 mononucleotide indicators
                (the other 38 have one mononucleotide column missing from the published
                matrix, so the identity cannot be checked). 364 columns, 74 of information.
      mono        422 -- the dinucleotides dropped, family A intact. The guide is now
                encoded once. Family A still summarises the same windows several ways.
      compact      98 -- 74 mononucleotide indicators and the 24 window-composition
                columns, and nothing restates anything. The counterpart on this matrix of
                the 104-column compact representation of `compact_model.py`, which has 80
                indicators where the published matrix has 74.

    Each narrow pool is also *narrower*, and narrowing a pool raises rank agreement for
    reasons that have nothing to do with redundancy: fewer columns to disagree about, and a
    top-300 selection that covers 42% of 712, or all of 98, rather than 4.6% of 6,580. So
    two of the rungs have a width control -- `matched` for `lossless` and `compact_matched`
    for `compact` -- which keeps the family-A columns of the rung it controls and replaces
    the guide indicators with the same number of base columns drawn at random, leaving the
    width, the selection budget and the family-A columns matched and the restatement in.
    **Read a rung against its control, not against `full`,** which differs in both at once.
    """
    from ..cohorts.curated_ablation import _unit_columns

    family_of = np.asarray(family_of)
    base = np.where(family_of == "base")[0]
    extra = np.where(family_of != "base")[0]
    if pool == "full":
        return np.arange(len(names))
    try:
        units, blocks, control = _POOL_SPEC[pool]
    except KeyError:
        raise ValueError(f"unknown pool {pool!r}; choose from {POOLS}") from None
    guide = np.asarray(_unit_columns([names[i] for i in base], units))
    keep = (np.random.default_rng(pool_seed).choice(base, size=int(guide.sum()),
                                                    replace=False)
            if control else base[guide])
    if blocks is not None:
        extra = np.array([i for i in extra if block_of(names[i]) in blocks], dtype=int)
    return np.sort(np.concatenate([keep, extra]))


# `harness.evaluate._make` is the one place the model settings live. Three of the names this module fits carry settings of their own,
# from before that factory existed, and every number in `importance_model_pairs.csv`, `_methods.csv` and `_blocks.csv` was measured at them: the two forests
# at 200 trees rather than 400, and the elastic net at alpha 0.001 rather than 0.05. They are declared here rather than written out
# again, so the difference stays visible and the stored figures do not move. Everything else -- XGBoost at the champion's settings,
# LightGBM, CatBoost, ridge -- is the factory's verbatim.
OWN_SETTINGS = {"random_forest": dict(n_estimators=200), "extra_trees": dict(n_estimators=200), "elastic_net": dict(alpha=0.001)}


def _model(name: str, seed: int):
    """The model this module fits under `name`: the shared factory, with this module's own settings on top where it has them."""
    from ..harness.evaluate import _make

    m = _make(name, seed)[0]
    return m.set_params(**OWN_SETTINGS[name]) if name in OWN_SETTINGS else m


def _models(seed: int):
    """Four routes to a prediction: boosting, bagging, ordered boosting, linear."""
    out = {name: _model(name, seed) for name in
           ("xgboost", "lightgbm", "random_forest", "extra_trees", "ridge", "elastic_net")}
    try:
        out["catboost"] = _model("catboost", seed)
    except ImportError:
        pass
    return out


IS_TREE = {"xgboost", "lightgbm", "catboost", "random_forest", "extra_trees"}
IS_LINEAR = {"ridge", "elastic_net"}


def _native(name, model, X_tr) -> np.ndarray:
    """Whatever this model reports when you ask it what mattered."""
    if name in IS_LINEAR:
        # |coef| on standardised columns -- the scale-free form, and what
        # SHAP reduces to for a linear model with independent inputs.
        sd = X_tr.std(axis=0)
        v = np.abs(np.asarray(model.coef_, dtype=float)) * sd
    else:
        v = np.abs(np.asarray(model.feature_importances_, dtype=float))
    s = v.sum()
    return v / s if s > 0 else v


def _shap(name, model, X_va, n_rows: int, seed: int) -> np.ndarray | None:
    """Mean |phi| per column, TreeSHAP, on a validation subsample."""
    if name not in IS_TREE:
        return None
    import shap
    rng = np.random.default_rng(seed)
    idx = rng.choice(X_va.shape[0], size=min(n_rows, X_va.shape[0]),
                     replace=False)
    ex = shap.TreeExplainer(model)
    phi = ex.shap_values(X_va[idx], check_additivity=False)
    v = np.abs(np.asarray(phi, dtype=float)).mean(axis=0)
    s = v.sum()
    return v / s if s > 0 else v


def _rho(a, b) -> float:
    r = spearmanr(a, b).statistic
    return float(r) if np.isfinite(r) else np.nan


def models(families=("a_flank",), seed: int = 41, n_splits: int = 3,
        n_features: int | None = None, shap_rows: int = 1000,
        perm_repeats: int = 2, pool: str = "full", pool_seed: int = 41,
        verbose: bool = True):
    from sklearn.model_selection import KFold

    from ..build.build_matrix import load_dataset
    from ..harness.run_ablation import _impute

    n_features = n_features or config.N_FEATURES
    X, y, names, _, family_of = load_dataset(list(families), verbose=verbose)
    keep = pool_columns(pool, list(names), family_of, pool_seed)
    X = np.ascontiguousarray(X[:, keep])
    names = np.asarray([names[i] for i in keep])
    # A rung and its width control hold the same family-A columns, so a rank correlation
    # taken over those alone compares the two on identical support -- 348 columns for
    # lossless against matched, 24 for compact against compact_matched, recorded as
    # `n_shared` because the support differs between the two pairs and a statistic whose
    # support moved is not the same statistic. `rho_column` is taken over the union of the
    # two models' top sets, which is a different set of columns in every arm, so it answers
    # the question only within one arm. Neither is meaningful for permutation importance,
    # which is zero by construction outside the top 300, so over the family-A columns it is
    # mostly ties.
    shared = np.where(np.asarray(family_of)[keep] != "base")[0]
    blocks = np.array([block_of(n) for n in names])
    labels = sorted(set(blocks))
    pairs_out, methods_out, shares_out = PAIRS, METHODS, SHARES
    if verbose:
        print(f"  pool {pool} (seed {pool_seed}): {X.shape[1]:,} columns in "
              f"{len(labels)} blocks, {len(shared)} from family A", flush=True)

    pair_rows, method_rows, share_rows = [], [], []
    kf = KFold(n_splits=n_splits, shuffle=True, random_state=seed)
    for fold, (tr, va) in enumerate(kf.split(X), start=1):
        X_tr, X_va = _impute(X[tr], X[va])
        y_tr, y_va = y[tr], y[va]

        imp = {}          # (model, method) -> full-length importance vector
        tops = {}         # model -> indices of its own top n_features
        score = {}
        for name, model in _models(seed).items():
            t0 = time.time()
            model.fit(X_tr, y_tr)
            nat = _native(name, model, X_tr)
            top = np.argsort(nat)[::-1][:n_features]
            imp[(name, "native")] = nat
            tops[name] = top
            score[name] = _rho(y_va, model.predict(X_va))

            sv = _shap(name, model, X_va, shap_rows, seed)
            if sv is not None:
                imp[(name, "shap")] = sv

            perm_full = np.zeros(X.shape[1])
            perm_full[top] = _permutation(model, X_va.copy(), y_va, top, perm_repeats, seed)
            imp[(name, "permutation")] = perm_full
            if verbose:
                print(f"    fold {fold} {name:14s} rho {score[name]:.4f}  "
                      f"({time.time() - t0:.0f}s)", flush=True)

        models = sorted(tops)

        # --- within a model: do its own methods agree? ----------------------
        for name in models:
            avail = [m for m in ("native", "shap", "permutation")
                     if (name, m) in imp]
            for m1, m2 in itertools.combinations(avail, 2):
                t = tops[name]
                method_rows.append(dict(
                    fold=fold, pool=pool, pool_seed=pool_seed, n_columns=X.shape[1],
                    model=name, method_a=m1, method_b=m2,
                    rho_column=_rho(imp[(name, m1)][t], imp[(name, m2)][t]),
                    rho_block=_rho(
                        pd.Series(imp[(name, m1)]).groupby(blocks).sum()
                        .reindex(labels).fillna(0.0),
                        pd.Series(imp[(name, m2)]).groupby(blocks).sum()
                        .reindex(labels).fillna(0.0)),
                ))

        # --- between models: same method, different model -------------------
        for method in ("native", "shap", "permutation"):
            present = [m for m in models if (m, method) in imp]
            for a, b in itertools.combinations(present, 2):
                ia, ib = imp[(a, method)], imp[(b, method)]
                sa, sb = set(tops[a].tolist()), set(tops[b].tolist())
                union = sorted(sa | sb)
                ga = pd.Series(ia).groupby(blocks).sum().reindex(labels).fillna(0.0)
                gb = pd.Series(ib).groupby(blocks).sum().reindex(labels).fillna(0.0)
                pair_rows.append(dict(
                    fold=fold, pool=pool, pool_seed=pool_seed, n_columns=X.shape[1],
                    n_blocks=len(labels), method=method, model_a=a, model_b=b,
                    rho_a=score[a], rho_b=score[b],
                    rho_column=_rho(ia[union], ib[union]),
                    # Three supports, because the support is what the statistic turns on.
                    # `rho_column` is the union of the two top-300 sets -- the top of each
                    # ranking on a wide pool, but the entire pool once the pool is narrower
                    # than the budget, which is a different question wearing the same name.
                    # `rho_column_all` always asks about the whole pool, and
                    # `rho_column_shared` about the family-A columns a rung shares with its
                    # control, so the three are comparable in different directions.
                    rho_column_all=_rho(ia, ib),
                    rho_column_shared=_rho(ia[shared], ib[shared]),
                    n_shared=len(shared), n_union=len(union),
                    rho_block=_rho(ga, gb),
                    selected_overlap=len(sa & sb),
                    selected_kuncheva=kuncheva(sa, sb, X.shape[1]),
                ))

        # --- where each model puts its weight, by block ---------------------
        for (name, method), v in imp.items():
            g = pd.Series(v).groupby(blocks).sum().reindex(labels).fillna(0.0)
            tot = g.sum()
            for lab in labels:
                share_rows.append(dict(
                    fold=fold, pool=pool, pool_seed=pool_seed,
                    model=name, method=method, block=lab,
                    n_cols=int((blocks == lab).sum()),
                    share=float(g[lab] / tot) if tot else 0.0,
                ))

        _write_model_rows(pd.DataFrame(pair_rows), pairs_out, pool, pool_seed, seed)
        _write_model_rows(pd.DataFrame(method_rows), methods_out, pool, pool_seed, seed)
        _write_model_rows(pd.DataFrame(share_rows), shares_out, pool, pool_seed, seed)

    return (pd.DataFrame(pair_rows), pd.DataFrame(method_rows),
            pd.DataFrame(share_rows))


MODEL_SEEDS_OUT = OUT / "importance_model_seeds.csv"

_BINARY_BLOCKS = ("protospacer indicators", "flank: bases within 10 nt")   # as `paper/report_checks_R3._binary` reads them


def models_seeds(families=("a_flank",), seeds=(41, 42, 43), n_splits: int = 3, shap_rows: int = 1000,
        pool: str = "full", pool_seed: int = 41, verbose: bool = True) -> pd.DataFrame:
    """The seven-family run's headline figures at each seed, and whether the stored arm reproduces.

    `models` splits the rows three ways at one seed, so everything it writes -- the agreement between two
    models' importance vectors, and the share of importance on the binary indicators -- is a single draw of
    the same kind as `attribution`'s. This runs it at each of `seeds` into its own files (`_s41`, `_s42`,
    `_s43`; the published names are never touched, so the sweep's own seed 41 is a check that the stored
    arm reproduces), then records the figures the report quotes. A seed whose files already hold all
    `n_splits` folds is not refitted, so an interrupted sweep resumes -- and a seed interrupted part way
    through, whose file `models` rewrote after each fold, is run again rather than read as finished.
    """
    for s in seeds:
        done = _model_rows(pd.read_csv(PAIRS), pool, pool_seed, s) if PAIRS.exists() else pd.DataFrame()
        if not done.empty and done.fold.nunique() == n_splits:
            if verbose:
                print(f"  seed {s}: already run", flush=True)
            continue
        if verbose:
            print(f"  seed {s}", flush=True)
        models(families, seed=s, n_splits=n_splits, shap_rows=shap_rows, pool=pool,
               pool_seed=pool_seed, verbose=verbose)

    trees = {"catboost", "extra_trees", "lightgbm", "random_forest", "xgboost"}
    rows = []
    for s in seeds:
        ip = _model_rows(pd.read_csv(PAIRS), pool, pool_seed, s)
        it = ip[ip.model_a.isin(trees) & ip.model_b.isin(trees)]
        for meth in ("native", "permutation", "shap"):
            for lab, frame in (("trees", it), ("all 21 pairs", ip)):
                g = frame[frame.method == meth]
                if g.empty:
                    continue
                rows.append(dict(seed=s, statistic=f"{lab}, {meth}: agreement per column", value=round(float(g.rho_column.mean()), 4)))
                rows.append(dict(seed=s, statistic=f"{lab}, {meth}: agreement per block", value=round(float(g.rho_block.mean()), 4)))
        bl = _model_rows(pd.read_csv(SHARES), pool, pool_seed, s)
        bl["binary"] = [str(b).startswith(_BINARY_BLOCKS[0]) or b == _BINARY_BLOCKS[1] for b in bl.block]
        share = (bl[bl.binary].groupby(["method", "model", "fold"]).share.sum()
                 .groupby(["method", "model"]).mean())
        for meth in ("native", "shap"):
            for model in ("xgboost", "lightgbm"):
                if (meth, model) in share.index:
                    rows.append(dict(seed=s, statistic=f"{model} share on binary indicators, {meth}",
                                     value=round(float(share[(meth, model)]), 4)))
    out = pd.DataFrame(rows)
    out.to_csv(MODEL_SEEDS_OUT, index=False)
    if verbose:
        g = out.groupby("statistic").value
        print()
        print(f"  the seven-family run over seeds {', '.join(str(s) for s in seeds)}:")
        print(pd.DataFrame(dict(lowest=g.min(), highest=g.max(), spread=(g.max() - g.min()).round(4))).to_string())
    return out


def models_summary(pool: str = "full", pool_seed: int = 41, seed: int = 41):
    pairs = _model_rows(pd.read_csv(PAIRS), pool, pool_seed, seed)
    meth = _model_rows(pd.read_csv(METHODS), pool, pool_seed, seed)
    sh = _model_rows(pd.read_csv(SHARES), pool, pool_seed, seed)

    # `rho_column_shared` was added with the pool arms, so the stored full-pool files do not
    # carry it; printing it only where it exists keeps `--pool full --summary-only` working
    # on the files the audit pins rather than failing on a missing column.
    cols = ["rho_column", "rho_block", "selected_overlap", "selected_kuncheva"]
    for i, c in enumerate(("rho_column_all", "rho_column_shared")):
        if c in pairs:
            cols.insert(1 + i, c)
    n_cols = int(pairs["n_columns"].iloc[0]) if "n_columns" in pairs else None
    print(f"\n== pool {pool}"
          + (f" (seed {pool_seed})" if pool == "matched" else "")
          + (f", {n_cols:,} columns" if n_cols else "") + " ==")

    print("\n== between models, same method (mean over folds and pairs) ==")
    print(pairs.groupby("method")[cols].mean().round(3).to_string())

    print("\n== between models, per pair (native importance) ==")
    nat = pairs[pairs["method"] == "native"]
    print(nat.groupby(["model_a", "model_b"])[[c for c in cols if c != "selected_kuncheva"]]
          .mean().round(3).to_string())

    print("\n== within one model, between its methods ==")
    print(meth.groupby(["model", "method_a", "method_b"])[["rho_column", "rho_block"]]
          .mean().round(3).to_string())

    print("\n== share of importance per block, native (%) ==")
    piv = (sh[sh["method"] == "native"]
           .groupby(["block", "model"])["share"].mean().unstack() * 100).round(1)
    piv["n_cols"] = sh.groupby("block")["n_cols"].first()
    print(piv.sort_values("xgboost", ascending=False).to_string())
    return pairs, meth, sh


LADDER = OUT / "importance_pool_ladder.csv"
RESTATEMENT = OUT / "importance_restatement.csv"
POOL_ACCURACY = OUT / "importance_pool_accuracy.csv"

# Which rung each width control controls. A control is only readable beside its own rung:
# same width, same selection budget, same family-A columns, restatement left in.
_CONTROLS = {"matched": "lossless", "compact_matched": "compact"}


def pool_accuracy_probe(seed: int = 41, verbose: bool = True) -> pd.DataFrame:
    """Why there is no accuracy-matched redundant control on this matrix.

    The width controls of `pool_columns` match width, budget and family A but not predictive
    power, which is the one confound the ladder cannot remove, so the obvious next control is
    a pool that is redundant *and* as informative as the lossless one. The candidate is the
    trimer indicators: they restate the monomers and each other, and they encode the guide.
    This fits one fold of XGBoost on each candidate to show they do not qualify -- a random
    subset of trimers covers each position too sparsely to encode the 20-mer, so it lands
    near the random-base control rather than near the lossless pool. One fold and one model,
    because the question is only whether the accuracies match; the ladder's `model_rho` is
    the properly measured figure for the arms that were run.
    """
    from sklearn.model_selection import KFold

    from ..build.build_matrix import load_dataset
    from ..cohorts.curated_ablation import _unit_columns
    from ..harness import folds as fh
    from ..harness.run_ablation import _impute

    X, y, names, _, family_of = load_dataset(["a_flank"], verbose=False)
    fo = np.asarray(family_of)
    base, extra = np.where(fo == "base")[0], np.where(fo != "base")[0]
    bn = [names[i] for i in base]
    md = base[np.asarray(_unit_columns(bn, ("monomer", "dimer")))]
    tri = base[np.asarray(_unit_columns(bn, ("trimer",)))]
    tr, va = next(iter(KFold(n_splits=3, shuffle=True, random_state=seed).split(X)))

    def rho(cols):
        A, B = _impute(X[np.ix_(tr, cols)], X[np.ix_(va, cols)])
        return float(spearmanr(y[va], fh.boost(A, y[tr], B, seed, n_jobs=None)).statistic)

    rows = [dict(pool="lossless", draw=0, n_columns=len(md) + len(extra),
                 spearman=rho(np.sort(np.concatenate([md, extra]))))]
    for kind, pick_from in (("matched_trimer", tri), ("matched_base", base)):
        for d in (41, 42, 43):
            pick = np.random.default_rng(d).choice(pick_from, size=len(md), replace=False)
            rows.append(dict(pool=kind, draw=d, n_columns=len(pick) + len(extra),
                             spearman=rho(np.sort(np.concatenate([pick, extra])))))
    out = pd.DataFrame(rows)
    out.to_csv(POOL_ACCURACY, index=False)
    if verbose:
        print("\n== one fold of XGBoost on each candidate control (why none is "
              "accuracy-matched) ==")
        print(out.round(4).to_string(index=False))
    return out


def restatement_audit(verbose: bool = True) -> pd.DataFrame:
    """How much of design F's "lossless" pool restates the rest of it, counted exactly.

    A dinucleotide indicator for bases (x, y) at positions (i, i+1) should be the elementwise
    product of the mononucleotide indicators for x at i and y at i+1. Where both of those
    columns exist in the published matrix, this checks that identity row by row. It is the
    measurement behind the claim that the pool loses no information and still restates
    itself: lossless and non-redundant are different properties, and only the second is what
    the importance argument turns on.
    """
    from ..build import decode_v_columns as dv
    from ..build.build_matrix import load_dataset
    from ..cohorts.curated_ablation import _unit_columns

    X, _, names, _, family_of = load_dataset(["a_flank"], verbose=False)
    base = np.where(np.asarray(family_of) == "base")[0]
    bn = [names[i] for i in base]
    Xb = X[:, base]
    mp = dv.load()["mapping"]
    at = {}
    for i in np.where(np.asarray(_unit_columns(bn, ("monomer",))))[0]:
        m = mp[bn[i]]
        at[(m["position"], m["kmer"])] = i
    di = np.where(np.asarray(_unit_columns(bn, ("dimer",))))[0]
    checkable = exact = 0
    for i in di:
        m = mp[bn[i]]
        a, b = at.get((m["position"], m["kmer"][0])), at.get((m["position"] + 1, m["kmer"][1]))
        if a is None or b is None:
            continue
        checkable += 1
        ok = (np.isfinite(Xb[:, i]) & np.isfinite(Xb[:, a]) & np.isfinite(Xb[:, b]))
        exact += int(np.array_equal(Xb[ok, i], Xb[ok, a] * Xb[ok, b]))
    out = pd.DataFrame([dict(n_monomer=len(at), n_dimer=len(di), n_checkable=checkable,
                             n_exact_product=exact, n_unverifiable=len(di) - checkable)])
    out.to_csv(RESTATEMENT, index=False)
    if verbose:
        r = out.iloc[0]
        print(f"\n== restatement inside design F's pool ==\n  {r.n_dimer} dinucleotide "
              f"indicators against {r.n_monomer} mononucleotide ones; {r.n_exact_product} of "
              f"the {r.n_checkable} whose two mononucleotide columns both exist are exactly "
              f"their product,\n  and {r.n_unverifiable} cannot be checked because one of "
              f"those columns is absent from the published matrix")
    return out


def _ladder_pairs(_cache={}):
    """`importance_model_pairs.csv`, read once for the whole ladder."""
    if "d" not in _cache:
        _cache["d"] = pd.read_csv(PAIRS)
    return _cache["d"]


def pool_ladder(verbose: bool = True) -> pd.DataFrame:
    """One table over every `--pool` arm that has been run: the redundancy ladder.

    The five tree families only (10 pairs), which is the set the report tabulates and the
    only one for which SHAP is defined. Widths and block counts are recomputed from
    `pool_columns` rather than read from the files, so an arm run before a column existed
    still gets its width, and an arm that has one is cross-checked against it.
    """
    from ..build.build_matrix import load_dataset

    _, _, names, _, family_of = load_dataset(["a_flank"], verbose=False)
    trees = {"catboost", "extra_trees", "lightgbm", "random_forest", "xgboost"}
    rows = []
    for pool in POOLS:
        for pool_seed in ((41, 42, 43) if pool in _CONTROLS else (41,)):
            d = _model_rows(_ladder_pairs(), pool, pool_seed, 41)
            if d.empty:
                continue
            keep = pool_columns(pool, list(names), family_of, pool_seed)
            n_cols = len(keep)
            n_blocks = len({block_of(names[i]) for i in keep})
            n_shared = int((np.asarray(family_of)[keep] != "base").sum())
            # Widths and supports are recomputed, never read: the arms run before a column
            # existed would otherwise show a blank where the number is perfectly knowable,
            # and an arm that does carry it gets checked against the pool as defined now.
            for col, val in (("n_columns", n_cols), ("n_shared", n_shared)):
                if col in d and int(d[col].iloc[0]) != val:
                    raise ValueError(f"{PAIRS.name}: stored {col} {int(d[col].iloc[0])} but "
                                     f"{pool}/{pool_seed} gives {val}")
            t = d[d.model_a.isin(trees) & d.model_b.isin(trees)]
            for meth in ("native", "shap", "permutation"):
                g = t[t.method == meth]
                if not len(g):
                    continue
                per_fold = g.groupby("fold")["rho_column"].mean()
                rows.append(dict(
                    pool=pool, controls=_CONTROLS.get(pool, ""), pool_seed=pool_seed,
                    n_columns=n_cols, n_blocks=n_blocks, method=meth,
                    pairs=len(g) // g.fold.nunique(), folds=int(g.fold.nunique()),
                    rho_column=g.rho_column.mean(), rho_column_sd=float(per_fold.std()),
                    rho_column_all=(g.rho_column_all.mean()
                                    if "rho_column_all" in g else np.nan),
                    rho_column_shared=(g.rho_column_shared.mean()
                                       if "rho_column_shared" in g else np.nan),
                    n_shared=n_shared,
                    n_union=(float(g.n_union.mean()) if "n_union" in g else np.nan),
                    rho_block=g.rho_block.mean(),
                    selected_kuncheva=g.selected_kuncheva.mean(),
                    model_rho=float(pd.concat([g.rho_a, g.rho_b]).mean()),
                ))
    restatement_audit(verbose=verbose)
    pool_accuracy_probe(verbose=verbose)
    out = pd.DataFrame(rows)
    out.to_csv(LADDER, index=False)
    if verbose and len(out):
        print("\n== the redundancy ladder: five tree families, 10 pairs, "
              "mean over folds and pairs ==")
        # `folds` is shown because an arm still running averages over the folds it has
        # written, and a mean over one fold must not pass for a mean over three.
        show = ["pool", "controls", "pool_seed", "folds", "n_columns", "n_blocks", "method",
                "rho_column", "n_union", "rho_column_all", "rho_column_shared", "n_shared",
                "rho_block", "selected_kuncheva", "model_rho"]
        print(out[show].round(3).to_string(index=False))
        print("\n  read a control beside its own rung only; `rho_column_shared` is over the "
              "family-A columns a rung\n  and its control hold in common (`n_shared`), and "
              "is not meaningful for permutation importance,\n  which is zero outside the "
              "top 300; `selected_kuncheva` is NaN where the pool is no wider than\n  the "
              "300-column budget, because then there is no selection to overlap")
    return out


# ======================================================================================================  attribution
ATTR_OUT = OUT / "attribution.csv"
ATTR_SUMMARY_OUT = OUT / "attribution_summary.csv"


def _paths(importance: str):
    """Keep the gain-based figures on disk beside the SHAP ones."""
    if importance == "native":
        return ATTR_OUT, ATTR_SUMMARY_OUT
    return (OUT / f"attribution_{importance}.csv",
            OUT / f"attribution_summary_{importance}.csv")


def _kind(name: str) -> str:
    """What quantity does this column describe? Coarse, hypothesis-level."""
    n = name
    if n.startswith("eng.flank.comp.") or n.startswith("eng.flank.win."):
        side = "up" if ".up" in n else ("dn" if ".dn" in n else "?")
        return f"flank window ({side}stream)"
    if n.startswith("eng.flank.seq.") or n.startswith("eng.flank.qct."):
        return "flank, nearest 10 nt"
    if n.startswith("V"):
        return "target: position/k-mer indicator"
    if "monomer" in n or "dimer" in n or "trimer" in n or "tetramer" in n:
        return "target: quantum descriptor"
    return "target: other published column"


def attribution(families=("a_flank",), seed: int = 41, n_features: int = 300,
        top: int = 50, verbose: bool = True,
        importance: str = "shap", write: bool = True) -> pd.DataFrame:
    from sklearn.model_selection import KFold

    from ..build.build_matrix import load_dataset
    from ..harness.run_ablation import _impute

    if importance not in ("native", "shap"):
        raise ValueError(f"unknown importance {importance!r}")

    X, y, names, _, _ = load_dataset(list(families), verbose=verbose)
    names = np.asarray(names)

    kf = KFold(n_splits=5, shuffle=True, random_state=seed)
    tr, va = next(iter(kf.split(X)))
    X_tr, X_va = _impute(X[tr], X[va])
    y_tr, y_va = y[tr], y[va]

    # Each model selects with its own gain, as in the interpretability run --
    # the question is what each one chooses when left to itself.
    fits = {}
    for tag in ("xgboost", "lightgbm"):
        sel = _model(tag, seed)
        sel.fit(X_tr, y_tr)
        if importance == "shap":
            imp = shap_importance(sel, X_va, seed=seed)
            if imp is None:
                raise RuntimeError("shap is not installed; pass "
                                   "importance='native' for the old figures")
        else:
            imp = np.asarray(sel.feature_importances_, dtype=float)
        order = np.argsort(imp)[::-1][:n_features]

        model = _model(tag, seed)
        model.fit(X_tr[:, order], y_tr)
        pred = np.asarray(model.predict(X_va[:, order])).ravel()
        fits[tag] = dict(order=order, imp=imp,
                         rho=float(spearmanr(y_va, pred).statistic))
        if verbose:
            print(f"  {tag:9s} held-out rho {fits[tag]['rho']:.4f}")

    a = fits["xgboost"]["order"][:top]
    b = fits["lightgbm"]["order"][:top]
    shared = np.intersect1d(a, b)

    # --- test 2: does each unshared pick have a close correlate in the other set?
    Xs = X_tr
    def _corr_matrix(idx_a, idx_b):
        A = Xs[:, idx_a]
        B = Xs[:, idx_b]
        A = (A - A.mean(0)) / np.where(A.std(0) == 0, 1, A.std(0))
        B = (B - B.mean(0)) / np.where(B.std(0) == 0, 1, B.std(0))
        return np.abs(A.T @ B) / len(Xs)

    only_a = np.setdiff1d(a, b)
    only_b = np.setdiff1d(b, a)
    M = _corr_matrix(only_a, b)
    best_a = M.max(axis=1) if M.size else np.array([])
    M2 = _corr_matrix(only_b, a)
    best_b = M2.max(axis=1) if M2.size else np.array([])

    # Null: random columns from the same matrix, matched for count.
    rng = np.random.default_rng(seed)
    rand = rng.choice(X.shape[1], size=len(only_a), replace=False)
    Mnull = _corr_matrix(rand, b)
    best_null = Mnull.max(axis=1) if Mnull.size else np.array([])

    rows = []
    for j in only_a:
        k = int(np.argmax(_corr_matrix(np.array([j]), b)[0]))
        rows.append(dict(picked_by="xgboost only", column=names[j],
                         kind=_kind(names[j]),
                         closest_in_other_set=names[b[k]],
                         abs_corr=float(_corr_matrix(np.array([j]), b)[0][k])))
    out, out_summary = _paths(importance)
    df = pd.DataFrame(rows)
    if write:
        df.to_csv(out, index=False)

    # --- test 3: importance share by kind of feature
    share = {}
    for tag in ("xgboost", "lightgbm"):
        imp = fits[tag]["imp"]
        idx = fits[tag]["order"]
        tot = imp[idx].sum()
        s = {}
        for j in idx:
            s[_kind(names[j])] = s.get(_kind(names[j]), 0.0) + imp[j] / tot
        share[tag] = s
    kinds = sorted(set(share["xgboost"]) | set(share["lightgbm"]))
    sh = pd.DataFrame({
        "kind": kinds,
        "xgboost_share": [round(share["xgboost"].get(k, 0.0), 4) for k in kinds],
        "lightgbm_share": [round(share["lightgbm"].get(k, 0.0), 4) for k in kinds],
    })
    sh["difference"] = (sh["xgboost_share"] - sh["lightgbm_share"]).round(4)
    if write:
        sh.to_csv(out_summary, index=False)
    sh.attrs["shared_in_top"] = len(shared)  # so `attribution_seeds` can read it without a file

    if verbose:
        print()
        print(f"  top-{top} columns shared between the two models: "
              f"{len(shared)} / {top}")
        print(f"  rank correlation of the two {importance} rankings, all columns: "
              f"{spearmanr(fits['xgboost']['imp'], fits['lightgbm']['imp']).statistic:+.3f}")
        print()
        print("  for columns only one model picked, |correlation| with its "
              "closest counterpart in the other model's set:")
        for lab, arr in (("xgboost-only -> lightgbm set", best_a),
                         ("lightgbm-only -> xgboost set", best_b),
                         ("random columns -> lightgbm set (null)", best_null)):
            if arr.size:
                print(f"    {lab:40s} median {np.median(arr):.3f}   "
                      f"share > 0.7: {np.mean(arr > 0.7):.0%}")
        print()
        print("  importance share by kind of feature:")
        print(sh.to_string(index=False))
    return sh


# ======================================================================================================  faithfulness
ATTR_SEEDS_OUT = OUT / "attribution_seeds.csv"              # and attribution_seeds_shap.csv for the SHAP arm, as `_paths` does


def attribution_seeds(families=("a_flank",), seeds=(41, 42, 43), n_features: int = 300,
        top: int = 50, importance: str = "native", verbose: bool = True) -> pd.DataFrame:
    """The share by kind at each seed: how much of one draw the stored figures are.

    `attribution` fits the first fold of one shuffled five-fold split, so every figure it writes is a single draw. The share is
    the fraction of the model's own gain, over its own 300 selected columns, that falls on each kind of column -- and XGBoost's
    gain is a continuous quantity whose 300th and 301st columns on this matrix sit 7e-07 apart, so which columns make the cut,
    and how the gain divides between the kinds, both move from draw to draw. This runs the same part at each of `seeds` and
    records the spread, which is the precision the figures should be read at. Writes results/attribution_seeds.csv and prints
    the range per kind.
    """
    rows = []
    for s in seeds:
        if verbose:
            print(f"  seed {s}", flush=True)
        sh = attribution(families, seed=s, n_features=n_features, top=top, verbose=False,
                         importance=importance, write=False)
        for _, r in sh.iterrows():
            rows.append(dict(seed=s, kind=r["kind"], xgboost_share=r["xgboost_share"],
                             lightgbm_share=r["lightgbm_share"], difference=r["difference"],
                             shared_in_top=sh.attrs["shared_in_top"]))
    out = pd.DataFrame(rows)
    out.to_csv(ATTR_SEEDS_OUT if importance == "native" else OUT / f"attribution_seeds_{importance}.csv", index=False)
    if verbose:
        g = out.groupby("kind").xgboost_share
        summary = pd.DataFrame(dict(lowest=g.min(), highest=g.max(), spread=(g.max() - g.min()).round(4)))
        print()
        print(f"  XGBoost's share by kind over seeds {', '.join(str(s) for s in seeds)}:")
        print(summary.to_string())
        print(f"\n  columns shared in the top {top}: "
              f"{', '.join(str(int(v)) for v in out.groupby('seed').shared_in_top.first())}")
    return out


FAITH_OUT = OUT / "faithfulness_groups.csv"
FAITH_CLUSTERS_OUT = OUT / "faithfulness_clusters.csv"
FAITH_REDUCED_OUT = OUT / "faithfulness_groups_reduced.csv"
FAITH_CLUSTERS_REDUCED_OUT = OUT / "faithfulness_clusters_reduced.csv"
FAITH_COLS_OUT = OUT / "faithfulness_shap_columns.csv"
FAITH_COLS_REDUCED_OUT = OUT / "faithfulness_shap_columns_reduced.csv"


def reduced_columns(names, family_of) -> np.ndarray:
    """The §10 reduced representation: mono + di indicators, the 63 leftovers,
    and family A. Restricting to it removes most of the restatement, so a
    faithfulness test run here is not protected by redundancy.

    Not the same set as `pool_columns("lossless")`, which `--pool` uses: this one is 775
    columns and that one 712, and the lossless pool is a strict subset -- the 63 columns
    only this one holds are the `published hand-named` and `protospacer indicators:
    unmapped` blocks. Both are kept because each belongs to a stored result (this to
    `faithfulness_groups_reduced.csv`, that to the `lossless` rows of the model tables), and neither
    should be quoted as the other. Note also that neither is non-redundant: 252 of the 290
    dinucleotide indicators both of them carry are exactly the product of two mononucleotide
    indicators. For a pool where nothing restates anything, see `--pool compact`."""
    from .representation import column_sets

    family_of = np.asarray(family_of)
    base = np.where(family_of == "base")[0]
    extra = np.where(family_of != "base")[0]
    sets = column_sets([names[i] for i in base])
    keep = np.concatenate([base[sets["mono_di_364"]],
                           base[sets["hand_named_only"]], extra])
    return np.sort(keep)


def _standardise(X: np.ndarray) -> np.ndarray:
    Z = X.astype(np.float32, copy=True)
    mu = Z.mean(axis=0)
    sd = Z.std(axis=0)
    sd[sd == 0] = 1.0
    return (Z - mu) / sd


def clusters_around(Z: np.ndarray, order: np.ndarray, tau: float = 0.7,
                    n_clusters: int = 6) -> list[np.ndarray]:
    """Greedy: the top-ranked surviving column plus everything |r| >= tau with it.

    `Z` is standardised, `order` is column indices best-first. Each returned
    array is one "thing": a quantity the matrix happens to spell several ways.
    """
    n = Z.shape[0]
    taken = np.zeros(Z.shape[1], bool)
    out = []
    for seed_col in order:
        if taken[seed_col]:
            continue
        r = np.abs(Z.T @ Z[:, seed_col]) / n
        members = np.where((r >= tau) & (~taken))[0]
        if seed_col not in members:
            members = np.append(members, seed_col)
        taken[members] = True
        out.append(np.sort(members))
        if len(out) >= n_clusters:
            break
    return out


def faithfulness(families=("a_flank",), models=("xgboost", "lightgbm"), seed: int = 41,
        n_splits: int = 3, tau: float = 0.7, depths=(1, 2, 3, 5),
        fixed=(20, 50, 100), reduced: bool = False, top_columns: int = 40,
        verbose: bool = True) -> pd.DataFrame:
    from scipy.stats import spearmanr
    from sklearn.model_selection import KFold

    from ..build.build_matrix import load_dataset
    from ..harness.run_ablation import _impute

    X, y, names, _, family_of = load_dataset(list(families), verbose=verbose)
    if reduced:
        keep = reduced_columns(list(names), family_of)
        X = np.ascontiguousarray(X[:, keep])
        names = [names[i] for i in keep]
        if verbose:
            print(f"  reduced representation: {X.shape[1]:,} columns",
                  flush=True)
    names = np.asarray(names)
    out, out_clusters = ((FAITH_REDUCED_OUT, FAITH_CLUSTERS_REDUCED_OUT) if reduced
                         else (FAITH_OUT, FAITH_CLUSTERS_OUT))
    out_cols = FAITH_COLS_REDUCED_OUT if reduced else FAITH_COLS_OUT

    rows, cluster_rows, col_rows = [], [], []
    kf = KFold(n_splits=n_splits, shuffle=True, random_state=seed)
    for fold, (tr, va) in enumerate(kf.split(X), start=1):
        X_tr, X_va = _impute(X[tr], X[va])
        y_tr, y_va = y[tr], y[va]
        Z = _standardise(X_tr)
        rng = np.random.default_rng(seed + fold)

        for kind in models:
            full = _model(kind, seed)
            full.fit(X_tr, y_tr)
            imp = shap_importance(full, X_va, seed=seed)
            if imp is None:
                continue
            order = np.argsort(imp)[::-1]
            cl = clusters_around(Z, order[:200], tau=tau,
                                 n_clusters=max(depths))
            if verbose:
                sizes = [len(c) for c in cl]
                print(f"    fold {fold} {kind}: cluster sizes {sizes}",
                      flush=True)
            for i, c in enumerate(cl, start=1):
                cluster_rows.append(dict(
                    fold=fold, model=kind, rank=i, n_columns=int(len(c)),
                    seed_column=str(names[order[0]]) if i == 1 else "",
                    shap_share=float(imp[c].sum() / imp.sum())))
            # the ranking itself, named: the cluster rows above name only their first column, so the
            # question "which columns does SHAP rank highest" could not be answered from the stored files
            for i, j in enumerate(order[:top_columns], start=1):
                col_rows.append(dict(fold=fold, model=kind, rank=i, column=str(names[j]),
                                     mean_abs_shap=float(imp[j]),
                                     share_of_total=float(imp[j] / imp.sum())))

            base_rho = float(spearmanr(
                y_va, _model(kind, seed).fit(X_tr, y_tr).predict(X_va)).statistic)

            def _refit(drop_mask, label, k, n_dropped):
                keep = np.where(~drop_mask)[0]
                m = _model(kind, seed)
                m.fit(X_tr[:, keep], y_tr)
                rho = float(spearmanr(y_va, m.predict(X_va[:, keep])).statistic)
                rows.append(dict(fold=fold, model=kind, arm=label,
                                 things_removed=k, n_columns_removed=n_dropped,
                                 spearman=rho, delta=rho - base_rho))
                if verbose:
                    print(f"      {label:22s} k={k} ({n_dropped:4d} cols) "
                          f"rho {rho:.4f}  delta {rho - base_rho:+.4f}",
                          flush=True)

            rows.append(dict(fold=fold, model=kind, arm="full model",
                             things_removed=0, n_columns_removed=0,
                             spearman=base_rho, delta=0.0))

            for k in depths:
                drop = np.concatenate(cl[:k])
                mask = np.zeros(X.shape[1], bool)
                mask[drop] = True
                _refit(mask, "top things removed", k, int(mask.sum()))

                # control 1: same count, random columns
                mask_r = np.zeros(X.shape[1], bool)
                mask_r[rng.choice(X.shape[1], size=int(mask.sum()),
                                  replace=False)] = True
                _refit(mask_r, "random columns", k, int(mask_r.sum()))

                # control 2: same count, whole clusters around random seeds
                mask_b = np.zeros(X.shape[1], bool)
                pool = rng.permutation(X.shape[1])
                for c in clusters_around(Z, pool, tau=tau, n_clusters=200):
                    mask_b[c] = True
                    if mask_b.sum() >= mask.sum():
                        break
                _refit(mask_b, "random whole clusters", k, int(mask_b.sum()))

                # for comparison with the old test: the same number of
                # individual top columns, ignoring their correlates
                mask_c = np.zeros(X.shape[1], bool)
                mask_c[order[:int(mask.sum())]] = True
                _refit(mask_c, "top columns, no clusters", k, int(mask_c.sum()))

            # The original faithfulness test, at fixed column counts, so the
            # full and reduced representations are compared on the same ask.
            for n_drop in fixed:
                if n_drop >= X.shape[1]:
                    continue
                m1 = np.zeros(X.shape[1], bool)
                m1[order[:n_drop]] = True
                _refit(m1, f"top {n_drop} columns", 0, n_drop)
                m2 = np.zeros(X.shape[1], bool)
                m2[rng.choice(X.shape[1], size=n_drop, replace=False)] = True
                _refit(m2, f"random {n_drop} columns", 0, n_drop)

            pd.DataFrame(rows).to_csv(out, index=False)
            pd.DataFrame(cluster_rows).to_csv(out_clusters, index=False)
            pd.DataFrame(col_rows).to_csv(out_cols, index=False)
    return pd.DataFrame(rows)


def faithfulness_summary(reduced: bool = False):
    out, out_clusters = ((FAITH_REDUCED_OUT, FAITH_CLUSTERS_REDUCED_OUT) if reduced
                         else (FAITH_OUT, FAITH_CLUSTERS_OUT))
    d = pd.read_csv(out)
    fixed = d[d["arm"].str.contains("columns") & (d["things_removed"] == 0)]
    if len(fixed):
        print("\n== the original test, at fixed column counts (mean delta rho) ==")
        print(fixed.pivot_table(index="model", columns="arm", values="delta")
              .round(4).to_string())
    d = d[~d["arm"].str.match(r"(top|random) \d+ columns$")]
    piv = (d[d["arm"] != "full model"]
           .pivot_table(index=["model", "things_removed"], columns="arm",
                        values="delta"))
    cols = [c for c in ("top things removed", "top columns, no clusters",
                        "random whole clusters", "random columns")
            if c in piv.columns]
    print("\n== change in held-out rho when columns are removed and the model refitted ==")
    print(piv[cols].round(4).to_string())
    n = (d[d["arm"] == "top things removed"]
         .groupby(["model", "things_removed"])["n_columns_removed"].mean())
    print("\ncolumns removed per arm:")
    print(n.round(0).to_string())
    if out_clusters.exists():
        c = pd.read_csv(out_clusters)
        print("\n== the things themselves (mean over folds) ==")
        print(c.groupby(["model", "rank"])[["n_columns", "shap_share"]]
              .mean().round(3).to_string())
    return d


# ------------------------------------------------------------------------------------------------- positions
POS_SUB = OUT / "importance_positions_substitute.csv"
POS_PROFILE = OUT / "importance_positions_profile.csv"
POS_ABLATE = OUT / "importance_positions_ablate.csv"
POS_COMPARE = OUT / "importance_positions_compare.csv"
POS_AUDIT = OUT / "importance_positions_audit.csv"
POS_SHIPPED = OUT / "importance_positions_shipped.csv"

# the two shipped configurations, transcribed from models/facer*.json so this part cannot drift from them
FACER_SETTINGS = {
    "facer_default": dict(max_depth=4, learning_rate=0.05, n_estimators=400, subsample=0.8, colsample_bytree=0.8,
                          min_child_weight=1, reg_lambda=1.0, reg_alpha=0.0, gamma=0.0, max_bin=256, nf=300),
    "facer": dict(max_depth=5, learning_rate=0.012716256741350442, n_estimators=4000, subsample=0.5116248205263654,
                  colsample_bytree=0.6491142685771397, min_child_weight=4.38276041724895, reg_lambda=0.12631913096995823,
                  reg_alpha=1.0, gamma=0.1, max_bin=64, nf=450),
}
POS_RANKER = dict(max_depth=4, n_estimators=400, learning_rate=0.05, subsample=0.8, colsample_bytree=0.8,
                  tree_method="hist", n_jobs=-1, random_state=0)


def _pos_cohort(verbose=False):
    from ..cohorts.data_ablation import load
    X, y, names, protos = load(verbose=verbose)[:4]
    codes = np.array([[CODE[c] for c in p] for p in np.asarray(protos)], dtype=np.uint8)
    return np.asarray(X), np.asarray(y), list(names), codes


def _pos_fit(Xtr, ytr, settings, depth=None):
    from xgboost import XGBRegressor
    cfg = {k: v for k, v in settings.items() if k != "nf"}
    if depth is not None:
        cfg["max_depth"] = depth
    return XGBRegressor(tree_method="hist", n_jobs=-1, random_state=0, **cfg).fit(Xtr, ytr)


def _pos_select(Xtr, ytr, nf):
    from xgboost import XGBRegressor
    r = XGBRegressor(**POS_RANKER).fit(Xtr, ytr)
    return np.sort(np.argsort(r.feature_importances_)[::-1][:nf])


def _pos_sweep(predict, X_model, codes, base_plan, sd):
    """Force every position to every base and return (per (position, base) stats, per-position range)."""
    from ..build import base_fast
    p0 = predict(X_model)
    rows, ranges = [], {}
    for pos in POSITIONS:
        preds = np.empty((len(BASES), len(codes)), np.float64)
        for bi, b in enumerate(BASES):
            c = codes.copy()
            c[:, pos - 1] = bi
            Xm = X_model.copy()
            base_fast.fill_columns(base_plan, c, out=Xm)
            preds[bi] = predict(Xm)
            moved = codes[:, pos - 1] != bi
            d = preds[bi] - p0
            rows.append(dict(position=pos, base=b, n_changed=int(moved.sum()),
                             mean_delta_sd=float(d[moved].mean() / sd),
                             mean_abs_delta_sd=float(np.abs(d[moved]).mean() / sd),
                             counterfactual_mean=float(preds[bi].mean())))
        ranges[pos] = float((preds.max(0) - preds.min(0)).mean() / sd)
        grand = preds.mean()
        for r in rows[-len(BASES):]:
            r["counterfactual_effect_sd"] = (r.pop("counterfactual_mean") - grand) / sd
        print(f"    position {pos:2d}: range {ranges[pos]:.4f} sd   " +
              "  ".join(f"{r['base']}{r['counterfactual_effect_sd']:+.3f}" for r in rows[-len(BASES):]), flush=True)
    return rows, ranges


def positions_substitute(seeds=(41, 42, 43), settings="facer_default", subsample=0):
    """Counterfactual effect of the base at each position, on held-out guides, fold by fold."""
    from sklearn.model_selection import KFold
    from ..build import base_fast
    X, y, names, codes = _pos_cohort(verbose=True)
    vm, cfg, sd = _v_decoded(), FACER_SETTINGS[settings], float(y.std())
    rows, prows = [], []
    for seed in seeds:
        for k, (itr, ite) in enumerate(KFold(5, shuffle=True, random_state=seed).split(X)):
            t0 = time.time()
            if subsample:
                ite = ite[:subsample]
            top = _pos_select(X[itr], y[itr], cfg["nf"])
            m = _pos_fit(X[itr][:, top], y[itr], cfg)
            rho = float(spearmanr(m.predict(X[ite][:, top]), y[ite]).statistic)
            base_sel = top[top < N_BASE]
            plan = base_fast.column_plan(list(base_sel), vm, slots=np.where(top < N_BASE)[0])
            Xm = X[ite][:, top].astype(np.float32).copy()
            chk = base_fast.fill_columns(plan, codes[ite], out=Xm.copy())
            exact = bool(np.array_equal(np.nan_to_num(chk), np.nan_to_num(X[ite][:, top].astype(np.float32))))
            print(f"  seed {seed} fold {k}: rho {rho:.4f}, {len(top)} columns "
                  f"({len(base_sel)} rebuildable), rebuild exact {exact}, {time.time() - t0:.0f} s", flush=True)
            if not exact:
                raise RuntimeError("the rebuilt columns do not match the stored matrix; the sweep would not be exact")
            srows, ranges = _pos_sweep(m.predict, Xm, codes[ite], plan, sd)
            for r in srows:
                rows.append(dict(seed=seed, fold=k, n_held_out=len(ite), **r))
            for pos, rg in ranges.items():
                prows.append(dict(seed=seed, fold=k, position=pos, mean_range_sd=rg, spearman=rho,
                                  n_columns=len(top), n_columns_at_position=int(sum(
                                      pos in positions_of(names[c], vm) for c in top))))
    d, p = pd.DataFrame(rows), pd.DataFrame(prows)
    d.to_csv(POS_SUB, index=False)
    p.to_csv(POS_PROFILE, index=False)
    print(f"\nwritten -> {POS_SUB}\nwritten -> {POS_PROFILE}")
    _pos_sub_summary(d, p)
    return p


def _pos_sub_summary(d, p):
    prof = (p.groupby("position").mean_range_sd.agg(["mean", "std"])
            .join(p.groupby("position").n_columns_at_position.mean().rename("columns"))
            .sort_values("mean", ascending=False))
    print("\n  positions by mean counterfactual range (SD of the label), widest first:")
    print(prof.to_string(float_format=lambda x: f"{x:.4f}"))
    piv = d.pivot_table(index="position", columns="base", values="counterfactual_effect_sd")
    print("\n  counterfactual effect of forcing each base, SD units:")
    print(piv.round(3).to_string())


def positions_shipped(subsample=0):
    """The same sweep on the shipped artifacts, over their own training rows."""
    from ..design.design_guide import Facer
    X, y, names, codes = _pos_cohort(verbose=True)
    rows = []
    # `design_guide.model_path` spells the published model "facer" and anything else "facer_<which>",
    # so the frozen baseline is asked for as "default", not by its file name
    for which in ("facer", "default"):
        f = Facer(which)
        sel = np.arange(len(X)) if not subsample else np.arange(min(subsample, len(X)))
        Xm = np.array(X[np.ix_(sel, f.index)], dtype=np.float32)
        predict = lambda A, f=f: f.model.predict(f._impute(A.copy()))
        print(f"  {which}: {len(f.index)} columns, {len(sel)} guides", flush=True)
        srows, ranges = _pos_sweep(predict, Xm, codes[sel], f.plans[0], float(y.std()))
        for r in srows:
            rows.append(dict(model="facer" if which == "facer" else "facer_default",
                             n_guides=len(sel), trained_on_these_rows=True,
                             mean_range_sd=ranges[r["position"]], **r))
    out = pd.DataFrame(rows)
    out.to_csv(POS_SHIPPED, index=False)
    print(f"\nwritten -> {POS_SHIPPED}")
    return out


def positions_ablate(seeds=(41, 42, 43), positions=POSITIONS, depths=(4, 8), settings="facer_default",
                     append=False, random_controls=0):
    """Drop every column that is a function of one position, re-select, refit, score."""
    from sklearn.model_selection import KFold
    X, y, names, codes = _pos_cohort(verbose=True)
    vm, cfg = _v_decoded(), FACER_SETTINGS[settings]
    owner = [positions_of(n, vm) for n in names]
    keep = {0: np.arange(len(names))}
    for pos in positions:
        keep[pos] = np.array([i for i, s in enumerate(owner) if pos not in s])
    # the leak check is a property of the surviving column set, not of a fit, so it is run once per position
    leak = {}
    itr0, ite0 = next(iter(KFold(5, shuffle=True, random_state=seeds[0]).split(X)))
    for pos in positions:
        cols = keep[pos]
        leak[pos] = _pos_leak(X[np.ix_(itr0[:12000], cols)], codes[itr0[:12000], pos - 1],
                              X[np.ix_(ite0, cols)], codes[ite0, pos - 1])
        print(f"  leak p{pos}: the base at {pos} is read off the {len(cols)} survivors at "
              f"{leak[pos]:.3f} (chance 0.25, majority {_pos_majority(codes[:, pos - 1]):.3f})", flush=True)
    # a position at the edge of the protospacer is covered by one window of each unit and a middle position by
    # several, so removing position 20 takes 355 columns where removing position 11 takes 1,287: the arms are not
    # width-matched in columns. `random_controls` adds, for each position, an arm that drops the same *number* of
    # columns drawn uniformly from all 6,517 -- the null cost of losing that much of a redundant matrix, which is
    # what the positional loss has to be read against. The draw is not made to avoid the position's own columns:
    # it is the cost of dropping n arbitrary columns, and a uniform draw of 355 from 6,517 takes about 19 of the
    # 355 that position 20 owns, which does not change the quantity the arm measures.
    arms = [(0, "none")] + [(p, "position") for p in positions]
    if random_controls:
        arms += [(p, "random") for p in positions]
    rows = []
    for seed in seeds:
        rng = np.random.default_rng(seed)
        for k, (itr, ite) in enumerate(KFold(5, shuffle=True, random_state=seed).split(X)):
            for pos, arm in arms:
                if arm == "random":
                    n_drop = len(names) - len(keep[pos])
                    cols = np.sort(rng.choice(len(names), len(names) - n_drop, replace=False))
                else:
                    cols = keep[pos]
                t0 = time.time()
                top = cols[_pos_select(X[itr][:, cols], y[itr], cfg["nf"])]
                sel = time.time() - t0
                for depth in depths:
                    t1 = time.time()
                    m = _pos_fit(X[itr][:, top], y[itr], cfg, depth)
                    rho = float(spearmanr(m.predict(X[ite][:, top]), y[ite]).statistic)
                    rows.append(dict(seed=seed, fold=k, depth=depth, position=pos, arm=arm,
                                     n_dropped=len(names) - len(cols), n_offered=len(cols),
                                     spearman=rho, leak_accuracy=leak.get(pos, np.nan) if arm == "position" else np.nan,
                                     seconds=sel / len(depths) + time.time() - t1))
                    label = "none" if arm == "none" else (f"p{pos}" if arm == "position" else f"r{pos}")
                    print(f"  seed {seed} fold {k} depth {depth} drop "
                          f"{label:>5}: rho {rho:.4f} "
                          f"(-{len(names) - len(cols)} cols, {rows[-1]['seconds']:.0f} s)", flush=True)
    d = pd.DataFrame(rows)
    if append and POS_ABLATE.exists():
        old = pd.read_csv(POS_ABLATE)
        was = len(old)
        if "arm" not in old:                                  # a file written before the control arms existed
            old["arm"] = np.where(old.position == 0, "none", "position")
        d = (pd.concat([old, d])
               .drop_duplicates(["seed", "fold", "depth", "position", "arm"], keep="last")
               .sort_values(["arm", "position", "depth", "seed", "fold"]))
        print(f"  appended to {was} rows already there -> {len(d)}")
    d.to_csv(POS_ABLATE, index=False)
    print(f"\nwritten -> {POS_ABLATE}")
    _pos_abl_summary(d)
    return d


def _pos_majority(b):
    return float(np.bincount(b, minlength=4).max() / len(b))


def _pos_leak(Xtr, btr, Xte, bte):
    """Can the dropped position's base still be read off what is left? Held-out 4-class accuracy."""
    from xgboost import XGBClassifier
    c = XGBClassifier(max_depth=4, n_estimators=60, learning_rate=0.2, tree_method="hist",
                      n_jobs=-1, random_state=0, num_class=4, objective="multi:softmax")
    c.fit(Xtr, btr)
    return float((c.predict(Xte) == bte).mean())


def _pos_abl_summary(d):
    if "arm" not in d:
        d = d.assign(arm=np.where(d.position == 0, "none", "position"))
    base = d[d.arm == "none"].set_index(["seed", "fold", "depth"]).spearman
    s = d[d.arm != "none"].join(base.rename("baseline"), on=["seed", "fold", "depth"])
    s["loss"] = s.baseline - s.spearman
    g = (s.groupby(["arm", "position", "depth"])
          .agg(loss=("loss", "mean"), folds_worse=("loss", lambda x: int((x > 0).sum())),
               folds=("loss", "size"), dropped=("n_dropped", "mean"),
               leak=("leak_accuracy", "mean")))
    print("\n  held-out Spearman lost by removing each position, and by removing as many random columns"
          "\n  (positive = the model needed what was taken):")
    print(g.sort_values("loss", ascending=False).to_string(float_format=lambda x: f"{x:.4f}"))


def positions_compare():
    """The counterfactual effect beside the marginal one `mechanism.bases` measured."""
    obs = pd.read_csv(OUT / "mechanism_position_base.csv")[["position", "base", "effect_sd", "clear_of_zero"]]
    sub = pd.read_csv(POS_SUB).groupby(["position", "base"]).counterfactual_effect_sd.agg(["mean", "std"])
    d = (obs.rename(columns={"effect_sd": "marginal_sd", "clear_of_zero": "marginal_clear"})
            .merge(sub.rename(columns={"mean": "counterfactual_sd", "std": "counterfactual_sd_across_folds"}),
                   on=["position", "base"], how="inner"))
    d["same_sign"] = np.sign(d.marginal_sd) == np.sign(d.counterfactual_sd)
    d["shrinkage"] = d.counterfactual_sd / d.marginal_sd
    per = (d.groupby("position")
            .apply(lambda g: pd.Series(dict(
                spearman_of_the_four=float(spearmanr(g.marginal_sd, g.counterfactual_sd).statistic),
                same_sign=int(g.same_sign.sum()),
                marginal_spread=float(g.marginal_sd.max() - g.marginal_sd.min()),
                counterfactual_spread=float(g.counterfactual_sd.max() - g.counterfactual_sd.min()))),
                include_groups=False)
            .reset_index())
    per["spread_ratio"] = per.counterfactual_spread / per.marginal_spread
    d.to_csv(POS_COMPARE, index=False)
    print(f"written -> {POS_COMPARE}")
    print("\n  per position: the marginal spread, the counterfactual spread, and whether the four bases agree:")
    print(per.sort_values("marginal_spread", ascending=False).to_string(
        index=False, float_format=lambda x: f"{x:.4f}"))
    return d


def positions_audit():
    """The exactness checks the substitution rests on, and the positional decomposition of the columns."""
    from ..build import base_fast
    X, y, names, codes = _pos_cohort(verbose=True)
    vm = _v_decoded()
    rng = np.random.default_rng(0)
    cols = np.sort(rng.choice(N_BASE, 800, replace=False))
    got = base_fast.fill_columns(base_fast.column_plan(list(cols), vm), codes[:800])
    ref = X[:800][:, cols].astype(np.float32)
    flank = names[N_BASE:]
    reaches = [n for n in flank if positions_of(n, vm)]
    unowned = [n for n in names[:N_BASE] if not positions_of(n, vm)]
    rows = [
        dict(check="base columns rebuilt bit for bit (800 random columns, 800 guides)",
             value=float(np.nanmax(np.abs(got - ref))), expected=0.0),
        dict(check="flank columns that read the protospacer", value=float(len(reaches)), expected=4.0),
        dict(check="positions those flank columns read", value=float(len(set().union(*[
            positions_of(n, vm) for n in reaches]))), expected=1.0),
        dict(check="base columns no position owns (should be none)", value=float(len(unowned)), expected=0.0),
        dict(check="columns a function of position 20", value=float(sum(
            20 in positions_of(n, vm) for n in names)), expected=338.0 + 17),
        # the decomposition, so the 355 above is self-explaining: every k-mer window that covers position 20 is
        # one tetramer (opening at 17), one trimer (18), one dimer (19) and one monomer/basepair (20), which is
        # 256 + 64 + 16 + 4 = 340 indicators -- except that two of them are among the V columns
        # `decode_v_columns` could not identify and so are not in the matrix at all, leaving 338
        dict(check="  of those, V indicators (340 possible, 2 unidentified)", value=float(sum(
            20 in positions_of(n, vm) for n in names[:N_BASE] if not QCT_RE.match(n))), expected=338.0),
        dict(check="  of those, quantum descriptors", value=float(sum(
            20 in positions_of(n, vm) for n in names if QCT_RE.match(n))), expected=17.0),
        dict(check="V indicators the mapping names", value=float(sum(
            bool(positions_of(n, vm)) for n in names[:N_BASE] if not QCT_RE.match(n))), expected=5853.0),
        dict(check="columns a function of position 1", value=float(sum(
            1 in positions_of(n, vm) for n in names)), expected=np.nan),
    ]
    d = pd.DataFrame(rows)
    d["ok"] = d.expected.isna() | (d.value == d.expected)
    d.to_csv(POS_AUDIT, index=False)
    print(f"written -> {POS_AUDIT}")
    print(d.to_string(index=False))
    print("  the four flank columns:", ", ".join(reaches))
    return d


def positions(seeds=(41, 42, 43), which=("audit", "substitute", "ablate", "compare"), positions_=POSITIONS,
              depths=(4, 8), settings="facer_default", shipped=False, append=False, random_controls=0,
              subsample=0):
    """The whole part, in the order the argument is built: audit, substitute, ablate, compare."""
    if "audit" in which:
        print("== positions audit =="); positions_audit()
    if "substitute" in which:
        print("\n== positions substitute =="); positions_substitute(seeds, settings, subsample)
    if shipped:
        print("\n== positions shipped =="); positions_shipped(subsample)
    if "ablate" in which:
        print("\n== positions ablate ==")
        positions_ablate(seeds, positions_, depths, settings, append, random_controls)
    if "compare" in which:
        print("\n== positions compare =="); positions_compare()


PARTS = ("agreement", "models", "attribution", "faithfulness", "positions")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--parts", nargs="+", choices=PARTS, required=True)
    ap.add_argument("--summary-only", action="store_true", help="agreement, models, faithfulness: print the stored summary, fit nothing")
    ap.add_argument("--folds", type=int, default=3, help="agreement, models, faithfulness")
    ap.add_argument("--shap-rows", type=int, default=1000, help="models")
    ap.add_argument("--pool", choices=POOLS, default="full",
                    help="models: which columns the arm sees -- a rung of the redundancy ladder (full, lossless, mono, compact) or a rung's width control (matched, compact_matched)")
    ap.add_argument("--pool-seed", type=int, default=41, help="models: which base columns a width control draws")
    ap.add_argument("--pool-ladder", action="store_true", help="models: fit nothing; collect every pool arm already run into one table")
    ap.add_argument("--top", type=int, default=50, help="attribution")
    ap.add_argument("--seed", type=int, default=41, help="attribution")
    ap.add_argument("--importance", choices=["native", "shap"], default="shap", help="attribution")
    ap.add_argument("--seed-spread", action="store_true",
                    help="attribution and models: run the part at --seeds (41, 42, 43 by default) and record the spread of the figures the report quotes, each seed in its own files, instead of writing the single-draw ones")
    ap.add_argument("--tau", type=float, default=0.7, help="faithfulness: correlation threshold of a 'quantity'")
    ap.add_argument("--fixed", type=int, nargs="*", default=None,
                    help="faithfulness: column counts for the original drop-top-N test; pass matched *fractions* when comparing representations of different widths")
    ap.add_argument("--reduced", action="store_true", help="faithfulness: run on the reduced representation instead")
    ap.add_argument("--top-columns", type=int, default=40,
                    help="faithfulness: how many columns of the SHAP ranking to store by name")
    ap.add_argument("--steps", nargs="+", default=["audit", "substitute", "ablate", "compare"],
                    choices=["audit", "substitute", "ablate", "compare"],
                    help="positions: which of the part's four steps to run (default all four, in this order)")
    ap.add_argument("--seeds", nargs="+", type=int, default=[41, 42, 43],
                    help="positions: KFold shuffle seeds, one five-fold split each (not --seed, which is attribution's); models: the seeds of --seed-spread")
    ap.add_argument("--positions", nargs="+", type=int, default=list(POSITIONS),
                    help="positions: which protospacer positions `ablate` removes (default all 20; `substitute` always sweeps all 20)")
    ap.add_argument("--depths", nargs="+", type=int, default=[4, 8], help="positions: max_depth values `ablate` fits at")
    ap.add_argument("--settings", choices=sorted(FACER_SETTINGS), default="facer_default",
                    help="positions: whose hyperparameters the fits use")
    ap.add_argument("--shipped", action="store_true", help="positions: also sweep the shipped artifacts, unrefitted")
    ap.add_argument("--random-controls", action="store_true",
                    help="positions: `ablate` adds a count-matched random-drop arm per position")
    ap.add_argument("--append", action="store_true", help="positions: `ablate` merges into the existing file")
    ap.add_argument("--subsample", type=int, default=0, help="positions: use only the first N held-out guides per fold")
    a = ap.parse_args(argv)
    for part in a.parts:
        if part == "agreement":
            if not a.summary_only:
                agreement(n_splits=a.folds)
            agreement_summary()
        elif part == "models":
            if a.pool_ladder:
                pool_ladder()
                continue
            if a.seed_spread:
                models_seeds(seeds=tuple(a.seeds), n_splits=a.folds, shap_rows=a.shap_rows,
                             pool=a.pool, pool_seed=a.pool_seed)
                continue
            if not a.summary_only:
                models(n_splits=a.folds, shap_rows=a.shap_rows, pool=a.pool,
                       pool_seed=a.pool_seed)
            models_summary(pool=a.pool, pool_seed=a.pool_seed)
        elif part == "attribution":
            if a.seed_spread:
                attribution_seeds(top=a.top, importance=a.importance)
            else:
                attribution(top=a.top, seed=a.seed, importance=a.importance)
        elif part == "positions":
            positions(seeds=tuple(a.seeds), which=tuple(a.steps), positions_=tuple(a.positions),
                      depths=tuple(a.depths), settings=a.settings, shipped=a.shipped, append=a.append,
                      random_controls=a.random_controls, subsample=a.subsample)
        else:
            if not a.summary_only:
                faithfulness(n_splits=a.folds, tau=a.tau, reduced=a.reduced, top_columns=a.top_columns, fixed=tuple(a.fixed) if a.fixed else (20, 50, 100))
            faithfulness_summary(reduced=a.reduced)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
