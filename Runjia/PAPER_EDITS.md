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
inherits it: the five 🜸 in the Doc are all of that kind, and each is an entry below until it has been rewritten.

The Doc carries **five ♄** and **five 🜸** -- three of each in the report tab, two of each in the appendix. The teammate edits the Doc
between sessions, so re-read both tabs before relying on an entry: one whose sentence no longer carries ♄ is done. Both markers are
assigned characters with glyphs, so both render: ♄ is U+2644 and 🜸 is U+1F738. The four 🜸 written on 14 and 15 December went in
as U+1F778, which is unassigned and which no font can draw, so they were invisible on the page until they were corrected on 15
December; a marker is worth resolving to a name before it is written into the Doc.

Every number here is recomputed from its stored file by `paper_marks.py`, and the audit requires each to appear in
`PROGRESS_REPORT.md`, `results/RESULTS.md`, `EXTENSION_LOG.md` or `README.md`. What the paper itself says sits between `quoted`
comments and is exempt from both rules: a number the paper got wrong can satisfy neither.

## What is still marked in the Doc: five ♄ and five 🜸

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

### Entry 17 -- Appendix F.3: the provenance row was re-pointed from this side (one 🜸, no ♄)

<!-- quoted:begin -->
> 🜸 Aligned-flank transfer file (used for Table 9’s Family A rows) | -0.0489 | family_a_kingdom_transfer.csv
<!-- quoted:end -->

**The row read "used in Table 9 of report", and Table 9's first row is not in that file.** That row is the bootstrapped pair from
the teammate's `cross_kingdom_bootstrap.json`, −0.048 [−0.062, −0.033] and −0.056 [−0.073, −0.038]. The aligned-flank file is where
Table 9's three Family A rows come from, and the row's own figure, −0.0489, is a correct quotation of it, so the row named a real
source for part of the table and the wrong one for the rest. It could not have given the first row an interval either: four arms,
five columns, one ρ per direction, and no column of any kind that carries one.

**This was done on instruction on 15 December, so the ♄ came off and a 🜸 went on what replaced it** -- the words "for Table 9's
Family A rows" in place of "in Table 9 of report". Nothing else in the row changed, and the file name and the figure are the ones
that were already there.

**Still outstanding:** the words are not a person's. **Suggested:** rewrite the parenthetical in the authors' own voice and drop the
🜸; what has to survive the rewrite is that this file backs the three Family A rows and not the first one.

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

### Entry 24 -- Table 5: the two null rows and the caption were changed from this side (one 🜸, no ♄)

<!-- quoted:begin -->
> Table 5: Predictive value of flanking sequence composition (🜸 95% confidence intervals where a maximum is given)
> Compositional descriptor | No. of features per window length | Best-performing window length (nt) | Maximum Δ
> GC fraction (G + C) | 2 | 200 | +0.1062 [+0.1008, +0.1115]
> Purine fraction (A + G) | 2 | - | −0.0006 to +0.0002 across all 14 windows
> Amino-base fraction (A + C) | 2 | - | −0.0006 to +0.0006 across all 14 windows
> Individual nucleotide fractions (A, T, C, G) | 8 | 250 | +0.1027 [+0.0973, +0.1081]
<!-- quoted:end -->

and the two cells, and the caption, as they stood before this edit:

<!-- quoted:begin -->
> Table 5: Predictive value of flanking sequence composition (95% confidence intervals reported)
> Purine fraction (A + G) | 2 | ♄ - | +0.0002 [−0.0010, +0.0013]
> Amino-base fraction (A + C) | 2 | ♄ - | +0.0006 [−0.0002, +0.0014]
<!-- quoted:end -->

**The two cells promised a maximum and left the window blank, which was a question the table did not answer.** The header asked for
the maximum over the sweep and the cell beside the dash gave one, so a reader was entitled to ask which window produced it -- and
both answers were knowable, since those rows swept the same 14 windows the GC row did. The dash was defensible all the same: every
one of the 28 arms has an interval containing zero, so on a null the position of a maximum carries no information and naming a
window would imply a peak that is not there. The table did both, and only one of them could be the intended reading.

**What changed, on instruction on 15 December.** Both cells now give the span of the 14 window arms instead of the largest single
one of them, and both ♄ came off with the change: a dash beside a range says what a dash beside a maximum could not. The windows
the maxima sat at, 5,000 nt and 250 nt, are in `PROGRESS_REPORT.md` and stay pinned under `[24]`, as does the span itself.

**The caption was narrowed in the same batch, which is where the 🜸 is.** It promised 95% confidence intervals for a table in which
two of four rows had stopped reporting one. It now reads "where a maximum is given", which is true of the GC row and of the four
base fractions: both are 95% t-intervals over the same 15 folds as every other arm of the sweep, recomputed under `[24]`. The cells
themselves carry no mark -- numbers replacing numbers on instruction -- and the parenthetical does, because it is this side's
wording inside the authors' own sentence.

**Still outstanding:** the parenthetical is not a person's. **Suggested:** rewrite it and drop the 🜸. Two facts have to survive the
rewrite: that the intervals are 95% over the 15 folds, and that two of the rows give a range across windows in place of a maximum.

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

**Five items were settled on instruction on 15 December.** Three of them are below, because nothing in the Doc is marked for them
any more; Table 5's cells and caption are Entry 24 above, and F.3's row is Entry 17, each because what replaced the marked text
was written from this side.

**Appendix B.9's column count is right, and the defect was in the reading.** The sentence reads `9 × 2 × 2 × 4 + 2 × 4 = 152`: the
144 summary columns the four factors give, plus the 8 curvature columns, one per side and width. A Doc read returns an inline
equation's operators as nothing, so it came back here as `9224+24=152`, and no arrangement of those digits reaches the total --
which is what the mark was placed on. The mark is off. `features/i_shape.py` builds exactly 144 + 8, Table S3 gives 152 for family
I, and the pins stay under `[23]`, because the arithmetic they check is the arithmetic the paper does.

**Appendix F.5.1 names the screen now,** so the sentence that said Family A is a strand proxy "for *E. coli*" reads "in the *E.
coli* CRISPRi screen", which is what the entry asked for. Its author made that correction; the mark was left behind on a sentence
that had become right, and it was taken off on instruction.

**Human baseline + A is quoted twice because there are two protocols, and the standard one is the three-seed repeat.** The ladder
behind F.5.3's anchor and Table S19 is one seed and five folds (`human_discovery_ladder.csv`): baseline 0.3819, baseline + A
**0.4343**, increment +0.0525, which Table S19 rounds to 0.434 and which the fork's own run of that protocol reproduces to four
decimals. F.6.1's column is the same arm repeated on three seeds and fifteen folds (`human_discovery_capacity_3seed.csv`): 0.3835
and **0.4310**, an increment of **+0.0475**. On instruction the standard-protocol figure is the one the paper keeps, which is
0.4310. Two things about it are for a person rather than for the fork. F.5.3's anchor cannot simply be swapped for it: all four
rows of Table S25 are the one-seed ladder, so against a three-seed anchor three of their four verdicts would change, which is a
protocol mismatch rather than a correction -- the anchor and its rows have to move together or not at all. And Table S25's last
row, baseline + A + I + D + C on one seed, is 0.4310 as well: a different arm that agrees with F.6.1's cell to four decimals,
which a reader can take for a cross-reference when it is a coincidence.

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
