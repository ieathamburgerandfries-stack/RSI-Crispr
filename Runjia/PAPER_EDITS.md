# Edits the paper needs

The live paper is two tabs of the shared Doc, **Actual Report (Uncut)** and **Appendix**. This file lists what is still
outstanding in them and nothing else.

Two markers are used in the Doc, and nothing else is ever written there from this side:

* **♄** -- the sentence is wrong or questionable. The reason, the number that settles it and a suggested wording are below.
* **🜸** -- the words were written from this side, not by a person, so they have to be rewritten in the authors' own voice.

**Wording is never fixed from this side** (the user: "never fix the wording ones, only mark them out. the report needs to be
human written"). Numbers, cells, rows and columns are corrected in the Doc when asked for; prose is marked and left for a person.
A mark comes off only when the sentence it sits on has been corrected on instruction. The one route by which prose enters from
this side is an instruction to write a named passage, and then it goes in carrying 🜸 so that a person rewrites it rather than
inherits it: the three 🜸 in the Doc are all of that kind, and each is an entry below until it has been rewritten.

The Doc carries **ten ♄**, five in each live tab, and **three 🜸**: two in the report tab and one in the appendix. The teammate edits the Doc
between sessions, so re-read both tabs before relying on an entry: one whose sentence no longer carries ♄ is done.

Every number here is recomputed from its stored file by `paper_marks.py`, and the audit requires each to appear in
`PROGRESS_REPORT.md`, `results/RESULTS.md`, `EXTENSION_LOG.md` or `README.md`. What the paper itself says sits between `quoted`
comments and is exempt from both rules: a number the paper got wrong can satisfy neither.

## ♄ -- the ten marks that remain

### Entry 1 -- Table 12's first row, and the sentence under the table (two marks)

<!-- quoted:begin -->
> Untuned FACER
<!-- quoted:end -->

**The row is the frozen baseline, not XGBoost run at its own defaults.** It is `models/facer_default.json`: 400 trees, depth 4,
learning rate 0.05, subsample 0.8, colsample 0.8 and a 300-column budget, settled by one-knob sweeps before the 11 October
freeze. **Five** of the library's ten settings differ from that -- depth (6), learning rate (0.3), trees (100), subsample (1) and
colsample (1) -- and the column budget beside them is not a library setting at all. So *Untuned* overstates it exactly as
*Default* did, the sweeps being tuning, and the project calls this configuration the frozen baseline for that reason. The
released files are `facer` (tuned) and `facer_default` (the baseline), so the label does name a file; Tables 11 and 12 are
otherwise right, because their rows are configurations and a shipped file carries no held-out number. The row and the sentence
under the table agree with each other, which is why both carry a mark: agreeing on an inaccurate word settles nothing.

**Suggested:** *FACER (pre-tuning baseline)* in Tables 11 and 12, and one clause in the Methods saying the baseline is the
configuration this work froze on 11 October rather than library defaults.

### Entry 4 — Appendix F.5.1: a CRISPRi result stated as an *E. coli* result

<!-- quoted:begin -->
> Family A was revealed to mainly be a proxy for coding-strand / purine context for E. coli, and hence we wanted to test if this is
> the same for human.
<!-- quoted:end -->

That belongs to the CRISPRi screens, where one binary strand column beats the whole 348-column family inside essential genes
(0.6621 against 0.5265 under 100 kb blocks). On the cutting screen, which is this paper's dataset, the purine fraction adds
nothing at any of 14 windows -- which is what the paper's own Table 5 now says, so as written the sentence contradicts it.

**Suggested:** name the screen ("in the CRISPRi screens Family A behaves largely as a proxy for the targeted strand, so we checked
whether the human arm behaves the same way"), or drop the *E. coli* clause.

### Entry 11 -- Discussion: a cross-kingdom comparison the data cannot resolve

<!-- quoted:begin -->
> Family A's relatively better transfer performance suggests that certain contextual relationships may be more conserved than
> guide-derived relationships, but the low absolute correlations indicate that these relationships are insufficient for reliable
> cross-kingdom prediction.
<!-- quoted:end -->

The second half is the honest one. Half of the objection is now gone: Table 9's first row carries the teammate's bootstrap, where
both directions exclude zero (−0.048 [−0.062, −0.033] and −0.056 [−0.073, −0.038]), so the baseline is no longer an arm that cannot
be told apart from no transfer. What remains is the comparison itself. "Relatively better" sets the three Family A rows, which are
single fits with no interval of any kind, against a row that now has one; a point estimate cannot be shown to be better than an
interval it was never compared with.

**Suggested:** make the comparison explicitly unresolved, or drop the first clause and keep the conclusion.

### Entry 17 -- Appendix F.3: the provenance row for Table 9

<!-- quoted:begin -->
> Aligned-flank transfer file (used in Table 9 of report) | -0.0489 | family_a_kingdom_transfer.csv
<!-- quoted:end -->

Table 9's first row is the bootstrapped pair from the teammate's `cross_kingdom_bootstrap.json`, −0.048 [−0.062, −0.033] and
−0.056 [−0.073, −0.038], so this cell names the wrong file for it. The aligned-flank file is still where Table 9's three Family A
rows come from, and the row's own figure, −0.0489, is a correct quotation of it.

**Suggested:** keep the row and point it at the Family A rows, which are the ones it still describes.

### Entry 19 — Appendix, first line: the repository the paper sends readers to

<!-- quoted:begin -->
> Repo: https://github.com/mqj95962-max/RSI09-CRISPR
<!-- quoted:end -->

That repository exists and is public, and it holds **two things**: `FINAL_baseline_ecoli_sgRNA_model_5seeds.py` and a `Jacky/`
folder. It has **no `Runjia/` folder at all**, and it was last pushed to on 22 November. So every file the appendix cites -- the
`File:` and `Files:` lines of E.1 to F.6, and its own closing sentence, "Files are in `Runjia/results/` of the shared repository"
-- points into a tree that is not there, and the code the "Codes used" lines name is not there either.

The shared repository the appendix means is **`https://github.com/smal-boi/RSI-Crispr`** (public). It is
where `Runjia/` lives, where every cited file sits under `Runjia/results/`, and where `Runjia/results/INDEX.md` lists all 459 of
them with the module that writes each one and whether a claim, the audit or neither reads it. Jacky's folders, which the closing
sentence also points to, are in the same repository.

**Suggested:** replace the URL with the shared repository's, and, if the intention was to publish a smaller tree for readers, say
which repository holds the code and which holds the files.

### Entry 23 — Appendix B.9: family I's column count does not follow from its own factors

<!-- quoted:begin -->
> Hence we get 9 × 2 × 2 × 4 + 24 = 152 columns under the prefix eng.shape.*.
<!-- quoted:end -->

The operators are equation objects, which a Doc read returns empty, so the quote above reconstructs them from the digits that do
come back -- 9, 2, 2, 4 and then +24 = 152 -- and from what the module does. Read either way the sentence cannot reach its own
total: no arrangement of 9, 2, 2 and 4 gives the 128 that +24 would need.

The product is right and the term added to it is not. `features/i_shape.py` reads **nine** scales (ten in
`dinucleotide_shape_scales.tsv`, with `stiff_roll` excluded as that file's own header says), takes the mean and the SD of each on
**four** widths and **two** sides, which is the **144** the four factors give; it then adds the curvature proxy, one column per
side and width, `eng.shape.curv.<side><width>`, which is **8** and not 24. 144 + 8 = **152**, the count Table S3 gives for family
I, the number of feature columns the built `i_shape.csv` has, and the figure every family-I ablation in the appendix rests on. So
the total is right and one term of the sum is wrong.

**Suggested:** `+8` in place of `+24`, or drop the arithmetic and give the two parts in words.

### Entry 24 -- Table 5: the best window is left blank for two rows whose maxima the same table quotes (two marks)

<!-- quoted:begin -->
> Compositional descriptor | No. of features per window length | Best-performing window length (nt) | Maximum Δ
> Purine fraction (A + G) | 2 | - | +0.0002 [−0.0010, +0.0013]
> Amino-base fraction (A + C) | 2 | - | +0.0006 [−0.0002, +0.0014]
<!-- quoted:end -->

**The dash and the column header disagree.** The header promises the *maximum* over the window sweep and the cell beside it gives
one, so a reader is entitled to ask which window produced it. Both rows swept the same **14** windows the GC row did, and their
maxima sit at **5,000 nt** for purine and **250 nt** for amino -- neither of them GC's 200 nt, and neither named anywhere in the
paper. The two cells the dash replaces are therefore knowable, and the GC row two lines above fills the same cell in.

**The dash is defensible and the mark is not a claim that it is wrong.** Every one of the 28 arms has an interval containing zero,
so on a null the position of the maximum carries no information and naming a window would imply a peak that is not there. That is
the argument for the dash, and it is also the argument for not quoting a maximum: the table does both, and only one of them can be
the intended reading.

**Suggested:** either fill the two cells (5,000 and 250 nt) and let the intervals say the effect is null, or keep the dash and give
the two rows a bound -- *< +0.0013 at every window* and *< +0.0014 at every window* -- in place of a maximum that names no window.
Changing the header for two of five rows is the one option that does not work.

**These two marks were placed on 14 December, removed from the Doc within the hour** -- in the same edit that reflowed the purine
row's label onto one line -- **and put back on instruction the same day.** The cells themselves never changed: both still read `-`
beside a maximum. If they are removed again while the cells stand, that is worth asking about rather than re-marking a third time.

### Entry 25 -- Appendix D.2: the batch-256 clause was written from this side (one 🜸, no ♄)

<!-- quoted:begin -->
> Other tests (e.g. changing the input width) are run.
> Hyperparameters are not re-tuned for these runs: crisprHAL 2 is used as shipped, with the configuration chosen by its authors,
> who tuned learning rate, batch size, epochs, input length and read-count cutoff by five-fold cross-validation
<!-- quoted:end -->

**The sentence names batch size among the settings left to the authors, and the input-width runs are the one place that is not
true.** Those four arms were retrained at **batch 256**, not the published 1,024, because cuDNN cannot allocate the GRU workspace at
2,023 nt and batch 1,024. The batch is not free: at 378 nt, where both were run, the five-fold mean is **0.6810** at batch 256
against **0.6971** at the published batch, a cost of **−0.0161**; on the whole-gene folds the same substitution costs **−0.0131**
(**0.6796** against **0.6928**). So the claim holds for the eSpCas9 scoring, the five-fold re-run and the gene-grouped re-run, and
fails for the width sweep that the sentence immediately above it introduces.

**What this does and does not undermine.** The width comparison itself is internally paired -- every arm is at batch 256, so the
decline from 378 nt to 2,023 nt is measured at a constant batch and stands. What does not stand is reading any absolute score from
those arms, or any lead over them, as a score against crisprHAL 2 as its authors ship it.

**This was done on instruction on 14 December, so the ♄ came off the sentence and a 🜸 went on what replaced it.** D.2 now
reads, immediately after the "as shipped" sentence:

<!-- quoted:begin -->
> One exception: the input-width arms were trained at batch 256, not the published 1,024, because cuDNN cannot allocate the GRU
> workspace at 2,023 nt and batch 1,024. At 378 nt, where both batches were run, the batch alone costs ρ 0.0161 (0.6810 against
> 0.6971 on the same five folds), and 0.0131 on the whole-gene folds, so an absolute score from those arms, or a lead over them,
> is not a comparison with crisprHAL 2 as its authors ship it; the decline across widths is paired at a constant batch and stands.
<!-- quoted:end -->

Every number in it is pinned under [25] below. The sentence it qualifies was left exactly as its author wrote it: the narrowing is
done by the added sentence rather than by editing theirs, which is why the claim and its exception now sit side by side.

**Still outstanding:** the words are not a person's. **Suggested:** rewrite it in the authors' voice and drop the 🜸 -- two facts
have to survive the rewrite, the memory reason for the lower batch and the cost it carries, since without the second a reader has
no way to tell that the width arms cannot be read against crisprHAL 2's published scores.

### Entry 26 -- Table 11 gained two rows and a decimal place, and Appendix G still names two files (one ♄, two 🜸)

<!-- quoted:begin -->
> Model | Mean Spearman's ρ
> Untuned FACER | 0.7074
> Tuned FACER | 0.7236
> LightGBM (tuned) | 0.7237
> CatBoost (tuned) | 0.7243
> BoostMEC (retrained) | 0.6201
> crisprHAL 2 (retrained) | 0.6933
> Table 11, against existing predictors: gene_grouped_vs_crisprhal.csv for FACER and crisprHAL 2, boostmec_released.csv for BoostMEC.
<!-- quoted:end -->

and the two cells as they stood before this edit:

<!-- quoted:begin -->
> Tuned FACER | 0.723
> BoostMEC (retrained) | 0.619
<!-- quoted:end -->

**The two rows were added on instruction, because Table 12 already prices both models.** Its cost rows are `lgb045x` and
`cat167x` -- the arms `cost_repeats_inference.csv` and `model_size.csv` name, 5.78 MB and 1.45 MB, not the `lgb045`/`cat167` rows
beside them -- and the same two arms were run on Table 11's own 15 folds, so the accuracy pairs with the cost exactly. Their labels
carry 🜸 because a whole row added from this side is marked at its label, which is the only prose in it.

**The column went to four decimals in the same edit, on instruction, and two cells changed value doing so.** All three tuned arms
agree to three decimals (0.724), the shipped model's cell *truncated* 0.7236 to 0.723 where every other cell rounded, and
BoostMEC's was wrong outright against a stored **0.620**, which `results/RESULTS.md` and `[D16]` both give. At three decimals the two
new rows would therefore have shown a 0.001 lead over the shipped model that does not exist: the real gaps are **+0.0001** and
**+0.0007**, ahead in 8 and 9 of 15 folds, paired p 0.77 and 0.14. The four decimals are what make the table a tie rather than a
ranking, and nothing in the table yet says so.

**The ♄ is on Appendix G's provenance row**, which names two files for a table whose rows now come from three. It was left
unwritten rather than extended, because a source list is still wording.

**Suggested:** add `lgb_vs_xgb.csv` to that row for the LightGBM and CatBoost rows, and one clause under the table saying the three
tuned arms are within 0.0007 of each other and that neither library difference is significant -- otherwise a reader will take
0.7243 over 0.7236 as CatBoost beating the model that ships.

## Table 9 -- the three Family A rows still carry no interval

The first row is bootstrapped. Rows 2 to 4 are single fits, and the fork cannot give them an interval: they come from the
teammate's aligned-flank run, which builds family A on both sides and stores one ρ per arm rather than per-guide predictions, so
there is nothing to resample without re-running their pipeline. The six uncertainty sidecars they published for the human work --
fold SD and SE for the human ladder, Fisher intervals for the transfer autopsy and its GC deciles, a turning-point interval for
the GC shape -- cover none of these rows; `family_a_kingdom_transfer.csv` is four arms, five columns, one ρ per direction and no
interval of any kind.

**Either** re-run that pipeline with a test-row bootstrap and fill all four rows, **or** say in the caption that the first row's
interval is a 95% percentile interval over 2,000 resamples of the test rows and that the Family A rows are single fits. Table 5's
parenthetical cannot be copied across: in Table 9 only the first row carries intervals.

### Why the two bootstraps of the first row disagreed, as far as it can be traced

The paper now quotes the teammate's pair, on instruction. The fork's own bootstrap of what should be the same two transfers --
same 6,216 shared columns, same row counts, also 2,000 resamples -- agrees on one direction and not the other: *E. coli* → human
−0.0465 against their −0.0479, but human → *E. coli* −0.0157 [−0.0323, **+0.0009**] against their −0.0555 [−0.0730, −0.0380], one
reaching above zero and the other not.

One replication was run to find out why (seed 41, one fit per cell, not a stored result): **the direction that disagrees is the one
sensitive to the column budget.** The fork ranks the 6,216 shared columns and keeps the champion's 300. Fitting all 6,216 instead
moves human → *E. coli* from −0.0114 [−0.0283, +0.0057] to −0.0278 [−0.0448, −0.0107] -- half the distance to the teammate's figure,
and enough to flip the interval off zero -- while *E. coli* → human barely moves, −0.0474 against −0.0443. That is consistent with
their file, which reports `n_shared_features` 6216 and no selection step. It does not close the remaining half, and the script that
wrote `cross_kingdom_bootstrap.json` is not in the shared repository, so the rest cannot be read off the tree. Their own
aligned-flank base arm gives −0.0101 for that direction, nearer the fork's figure than their own bootstrap is.

**Suggested:** say in the caption or in F.3 which column budget the transfer row was fitted at, since on this evidence that is what
the figure turns on.

## Not marked in the Doc, and why

**Section C's caption was written from this side,** which no other sentence in the Doc is: *Table S10. Summary of all feature
families tested and their sources*, the user's own words, inserted because the table was the only one in the appendix without a
caption. It is listed here because it is not a person's sentence yet, not because anything in it is wrong.

**Three captions sit below their tables and twenty-three above.** Tables S1, S11 and S12 are under theirs; every other caption in
the appendix is over its table, which is also where a caption goes in the convention the numbering now follows. Moving a paragraph
is not a replacement, so the three are listed rather than moved.

**Appendix F.2 and F.5.3 still name no file.** Of the five subsections that named none, D.4 and D.5 now do, and F.5 and F.6 are
bare parent headings with nothing of their own. The two that are left have nothing in the fork to point at: Table S25's four rows
are in no file of `Runjia/results/`, which was checked value by value, and Table S20's column counts come from the human build,
whose artefacts are the teammate's. Both fall under the appendix's closing sentence about their folders.

**One figure is listed and none is cited.** The appendix's last section offers *Fig. 1: Illustration of workflow for development of
FACER*; the report tab contains no "Fig." or "Figure" anywhere, so nothing in the text points at it.

**crisprHAL 2's reproduction is quoted a digit short.** Appendix D.2 says the recreation reaches ρ 0.694 "against their published
0.695", which reads as a gap of 0.001. The measured value is **0.6945**, which `PROGRESS_REPORT.md` quotes to four places and
which the project's own sentence calls an exact reproduction of the published figure. The conclusion that follows it, "thus the
recreation is faithful", is right either way.

**Table S13 lists six families where Table S14 lists eleven,** and a reader cannot tell "not run" from "left out". The table is
faithful to its file: `ablation_main.csv` holds exactly A, B, C, D, F and H plus their permuted controls, so E, G, I, J and K were
never run on the published matrix. One clause would say so.

**Not marked, and why.** `a_flank_fast.pyw` in appendix A.1's "Codes used" line is a one-character slip for
`sgrna/build/a_flank_fast.py`, the only one of the **26** code files the appendix names that does not resolve: the other 25 all
exist, 23 in the fork and two (`run_human_boundary.py`, `run_human_strand_audit.py`) in `Jacky/human-boundary/scripts/`. A typo in
a file name is not a wrong claim, so it is listed here rather than marked in the Doc. Numbers that replaced numbers in cells that
already existed -- Tables 5, 7 and 9 and Appendix Table S17
-- are measurements put there on instruction, so they carry no authorship and are left unmarked. Whole rows and columns added from
this side are marked at their label or header, which is the only prose in them.

## One thing to decide

**Human baseline + A is quoted twice, as 0.4343 and as 0.4310.** F.5.3 measures its four stacks against "baseline + A (0.4343)",
which agrees with Table S19's 0.434 and with F.5.1's +0.0525 over the 0.382 baseline; F.6.1's bacterial-champion column gives the
same arm as 0.4310, on three seeds. The two are probably different protocols rather than a contradiction, but the appendix does not
say so, and the file behind the first of them is not named.
