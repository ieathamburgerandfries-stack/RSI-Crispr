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
inherits it, and it is an entry below until it has been. **On 15 December the authors rewrote all five** that were outstanding then; the figure list
added to Appendix H on 20 December is the one passage now waiting for that rewrite (entry 31).

The Doc carries **ten ♄ and ten 🜸**, recounted from a full read on 20 December (report tab 36,517 characters, appendix
38,010). Eight ♄ are in the report tab -- Table 9's first row, the four sentences of entry 30, Table 12's BoostMEC row, the caption
sentence under that table and the Discussion's cross-kingdom sentence -- and two in the appendix, on its first line and on Appendix
G's file list. Of the 🜸, three are in the report tab, placed by the authors on 19 December, and seven in the appendix: five on the
*C. rodentium* and alternative-model passages and two heading the figure list of entry 31. **Three entries
closed on 19 December.** Entry 65: the authors corrected "81 times" to "80 times". Entry 66 (Table 4's gain and retained
columns, opened the same day): the columns were recomputed from `flank_reach_retention.csv` on instruction, so the table now
reconciles with its file and the mark came off. Entry 1: the authors removed the untuned row from Table 12 and renamed the
tuned one *FACER*, which takes away the word the entry was about and both of its marks. The checks of all three stay in
`paper_marks.py` as guards. The teammate had edited the report tab between the two
reads, from 36,353 characters to 36,610, which is why the counts here are not the previous ones plus a marker. The
seven 🜸 that marked the reference entries came off on 15 December, on instruction: a single word written into a list the authors
made does not need one. The teammate edits the Doc between sessions, so re-read both tabs before relying on an entry: one whose
sentence no longer carries ♄ is done. At this recount the two live tabs were byte-identical to the read taken earlier the same day,
the new mark apart, so the entries below still sit where they were written; the appendix does not reconcile with the character count
last recorded for it on 15 December, which EXTENSION_LOG.md §128 states and leaves open. Both markers are assigned characters with glyphs, so both render: ♄ is U+2644 and 🜸 is U+1F738. The four 🜸 written
on 14 and 15 December went in as U+1F778, which is unassigned and which no font can draw, so they were invisible on the page
until they were corrected on 15 December; a marker is worth resolving to a name before it is written into the Doc.

Every number here is recomputed from its stored file by `paper_marks.py`, and the audit requires each to appear in
`PROGRESS_REPORT.md`, `results/RESULTS.md`, `EXTENSION_LOG.md` or `README.md`. What the paper itself says sits between `quoted`
comments and is exempt from both rules: a number the paper got wrong can satisfy neither.

## What is still marked in the Doc: six ♄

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

### Entry 26 -- Appendix G names two files for a table whose rows come from three (one ♄)

<!-- quoted:begin -->
> Model | Mean Spearman's ρ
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
carried 🜸 until 15 December, when the authors accepted both labels and the marks came off; the rows themselves are unchanged.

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

### Entry 27 -- Table 9's first row is a different fit from the other three (one ♄)

**The provenance line was corrected on 18 December, on instruction.** Appendix G's Table 9 entry read
`family_a_kingdom_transfer.csv (F.4)` and now reads `cross_kingdom_bootstrap.json for the guide-derived baseline,
family_a_kingdom_transfer_bootstrap_ci.csv for the Family A rows (F.3)` -- the per-row form the same list already uses for
Table 11. Three things were wrong in one clause: the file named holds point estimates only, while every cell of Table 9 carries an
interval; the first row does not come from that file at all; and the section pointer named F.4, the GC autopsy, where the
bidirectional transfer is F.3. The names now match what `paper_marks.py` has pinned since 15 December. **The ♄ stays**, because
renaming the source makes the split visible without settling it, and the caption sentence that option asks for is the authors' to
write.

**Is the comparison still fair, the rows being different fits? In one direction, yes; in the other, no.** The two files
share an arm -- the guide-derived baseline -- so they can be compared directly, and they do not agree equally in the two
directions. *E. coli* → human: −0.0479 [−0.0625, −0.0326] against −0.0489 [−0.0640, −0.0341], a difference of 0.0010, so which file
that cell is read from changes nothing. Human → *E. coli*: −0.0555 [−0.0730, −0.0380] against −0.0101 [−0.0261, +0.0066] -- **the
two intervals do not overlap**, the upper end of the first falling below the lower end of the second. The supports differ too:
6,216 shared columns, 13,880 *E. coli* and 17,421 human guides for the first row, against 6,169, 13,877 and 16,490 for the rest, so
the human test set is 931 guides larger in the row that is quoted.

What that costs the table is specific. The four rows are read down a column as one experiment -- a negative baseline that
Family A turns positive -- and that reading needs the baseline and the Family A arms to be one fit. In the human → *E. coli*
direction they are not: against the baseline from the same file as the Family A rows, the starting point is −0.010 with an
interval that contains zero, not −0.056. The rescue is then from zero rather than from a negative, which is a weaker claim than the
table makes, and the Discussion sentence "both transfer directions produced negative correlations" rests on the quoted figure
alone. In the *E. coli* → human direction the mixing is harmless.

**Marked on 15 December, in the human → *E. coli* cell.** The row the paper gives is `cross_kingdom_bootstrap.json` to three
decimals in both directions. Appendix F.3 names `family_a_kingdom_transfer.csv` for Table 9's rows, and that file's base arm --
bootstrapped by the teammate on 15 December -- gives −0.0101 [−0.0261, +0.0066] for this direction against the paper's −0.056
[−0.073, −0.038]. The fork's own bootstrap agrees with theirs, and so does their own aligned-flank point estimate: three estimates
reach above zero and the one the paper quotes does not. The *E. coli* → human cell is left unmarked, because there the two fits
differ by +0.0010, which is a rounding difference.

**The decision is still the authors'**, which is why the cell is marked and not changed. Half of the second option has now been
taken -- the list names the bootstrap the row actually comes from -- and the other half, a caption saying the first row is a
different fit from the other three, is wording and was left. The remaining choice is whether to refit the row from the file the
Family A rows use, so that all four come from one pipeline, or to keep it and say so in the caption. The Discussion sentence
"both transfer directions produced negative correlations" rests on this cell and does not survive the first option.

The evidence, as far as it can be traced. The fork's own bootstrap of what should be the same two transfers --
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

### Entry 28 -- Table 12's BoostMEC row: three cells, three different measurements (one ♄)

<!-- quoted:begin -->
> BoostMEC — 3.07 — 13.2 — 11.46
<!-- quoted:end -->

**Marked on 18 December, on instruction**, after the row was read as low-cost and low-accuracy and the question was put whether
BoostMEC should be dropped from the paper altogether. It stays, for reasons recorded in EXTENSION_LOG.md §128, and the row is
marked instead. **Every cell in it is a correct quotation of its file. That is the trouble:** the three are measurements of three
different things, and nothing in the caption says so, so read across the row BoostMEC trains in half the time the table
gives FACER and is therefore cheap. It is not. At the batch the table is measured at it is the slowest of the five to predict,
2.2 times the CNN and 33 times FACER, and the largest of the five on disk.

**The cells do not describe one model.** The size is the *released* artifact -- 1,582 trees fitted on the authors' own 23,902
guides (`model_size.csv`, row `BoostMEC (released)`). The training time is a refit on this paper's 26,853 training guides, which
settles at about 908 trees (`cost_repeats_fit.csv`). A boosted ensemble's file size *is* its tree count, so the model that trains
in the quoted time carries **57%** of the trees the quoted file holds; the two cells cannot both be the same model. Every other
row of the table is one configuration throughout. crisprHAL 2's size is also its shipped file, but a CNN's parameter count is
fixed by its architecture, so there shipped and refitted agree; for a boosted ensemble they do not.

**The training cell is the smaller of two figures in its own file, and the larger is the one BoostMEC's own pipeline needs.**
`cost_repeats_fit.csv` holds `BoostMEC, final fit` at 13.2 s and `BoostMEC, with its tree count` at **29.2 s** -- the same fit plus
the ten-fold cross-validation that *fixes* the tree count, which is where the 908 comes from. The quoted figure is the refit alone,
so it prices a model whose one free parameter has already been chosen. At 13.2 s BoostMEC trains faster than tuned FACER, LightGBM
and CatBoost; at 29.2 s it is the slowest tree model in the table. The ranking the row supports turns on which of two figures in
one file is read, and the table does not say which.

**The column excludes featurisation for every row, which is even-handed in form and not in effect.** Featurising the 26,853
training guides costs 2.13 s on FACER's path and **83.5 s** on BoostMEC's, both at the per-guide rate the inference column itself
measures at a batch of 10,000. So the column leaves out a tenth of FACER's real cost and six times BoostMEC's.
Fitting from raw sequence the two are 27.9 s and 112.7 s, **4.0 times apart in FACER's favour**, where the row as printed makes
BoostMEC **1.92 times** the faster. The
inference cell, by contrast, is end-to-end on both paths, featurisation included, which is why that cell is the honest one.

**Suggested:** no number in the row needs changing. What is missing is a caption clause saying which BoostMEC each column
describes and that the training column is fit-only for every model. Which of the two training figures belongs in the cell is the
authors' to decide, and so is whether to say in the text that the slowest predictor and the largest file in the table are this row:
left as it stands, the table invites exactly the reading that prompted the mark.

### Entry 29 -- Table 12 has a cold-start column and the caption does not mention it (one ♄)

<!-- quoted:begin -->
> Inference times were measured using a single CPU thread at a batch size of 100 guides, while training times were measured on a
> 10-core Apple M5 processor.
<!-- quoted:end -->

**A fourth column, `Cold start (s)`, was added on 18 December on instruction**, and the sentence that states the table's
instrument now covers two of its four measured columns. The column holds the wait between a fresh interpreter and the first
scored guide, one thread, each model in its own process, median of three: **4.231 s** for crisprHAL 2 against FACER's
**0.689 s**, with BoostMEC at 1.035 s, LightGBM 0.676 and CatBoost 0.218. Importing the library is
57-89% of every one of them. Nothing in the numbers is in doubt; what is missing is the clause that says what they are.

**What the clause has to say, because the column cannot be read without it.** Featurisation is *outside* this measure -- the
first prediction is made on a zero row of the model's own width -- so these seconds and the inference column's milliseconds
describe different things and must not be added. The artifact loaded is the released one where there is one (`facer.ubj`,
BoostMEC's `model.txt`, crisprHAL 2's `WT-SPCAS9.keras`); LightGBM and CatBoost release nothing for this comparison,
so a model of the finalist's width and tree count stands in, at **0.84x and 1.01x** the real file's size.

**The two pre-filter rows repeat their parent's figure**, which is the convention that table already uses for its inference
column. Here it is justified rather than assumed: the artifact those rows would load is larger by 0.002 MB and 0.140 MB, and at
the load rate the two FACER models measure between them (**1.586 ms per MB**) that moves the total by 0.003 ms and 0.222 ms --
inside the third decimal the cell prints either way. `report_checks_R6` pins both, with the rest of this entry's figures: the column is now the paper's own, so it is audited where the paper's numbers are.

**Why the column earns its place**, which the clause may or may not choose to say: at the batch of 100 the table is measured at,
starting up costs **31 times** what crisprHAL 2's scoring costs and **92 times** what the baseline's does, and startup only
equals scoring at **3,461 guides** for crisprHAL 2 and **8,367** for the baseline. Below those counts the inference column is not
what a user waits for. On startup the lead is **6.4x** against 19.1x on inference, so the column narrows the reported gap rather
than widening it.

**Suggested:** one clause in the caption naming the instrument for the new column and saying featurisation is outside it. The
wording is the authors'.

### Entry 30 -- the untuned model is gone from the table but still in four sentences (four ♄)

The comparison table's `Untuned FACER | 0.7074 ± 0.0088` row was deleted on 20 December on instruction: the paper presents the
published model and the variance pre-filter, and an intermediate configuration that loses to the one that ships is not a result
a reader needs. Four sentences still rest on the row that is gone, and each is marked.

<!-- quoted:begin -->
> Both the default and tuned FACER outperformed crisprHAL 2 and BoostMEC across all 15 validation folds (ρ 0.7074 ± 0.0088 and
> 0.7236 ± 0.0079 against crisprHAL 2's 0.6933 ± 0.0114 …)
>
> On genes withheld from hyperparameter selection, tuning improved Spearman's ρ from 0.7073 to 0.7215.
>
> Despite extended genomic input, untuned FACER achieved 80 times faster model fitting and 19 times faster end-to-end inference
> than crisprHAL 2 under the tested CPU conditions …
>
> The tuned configuration of FACER allowed for even greater predictive performance at the expense of additional computational
> costs, allowing for users to balance performance and resource availability.
<!-- quoted:end -->

**The first names a model the table no longer lists.** The claim it makes is true of the model that remains: FACER reads
**0.7236** against crisprHAL 2's **0.6933** and is ahead on all 15 folds.

**The second is a statement about the tuning step, and both its numbers are the before and after of it.** It is marked rather
than cut because the tuning gain is a real result (0.7073 to **0.7215** on genes withheld from selection); what is for the
authors to decide is whether a paper that presents one model still wants to name where it started.

**The third quotes the untuned model's cost ratios, and both figures move.** Fitting is **41×** for the published model, not 80×,
and end-to-end scoring is **13× to 21×** over 10,000 to 1 guides, not 19×. Nothing about the direction changes; the numbers do,
because they were the 400-tree model's.

**The fourth frames the tuned model as an increment over the untuned one** -- "even greater", "at the expense of additional
computational costs" -- and that comparison no longer has its other half in the paper.

**Suggested:** restate the four for one model. The wording is the authors'.

## Table 9 -- the Family A rows now carry intervals

Closed on 15 December. The teammate published `family_a_kingdom_transfer_bootstrap_ci.csv`, a percentile bootstrap of 2,000
resamples of frozen predictions over every arm of the file Appendix F.3 names for these rows, and the three Family A rows were
filled in from it on instruction. All the numbers are in EXTENSION_LOG.md §117. Two notes a reader of the table may need:

* The cells are quoted to three decimals, as the table already did. At that precision baseline + A's lower bound in the human →
  *E. coli* direction prints as **−0.000**; the value is −0.0003, so the interval does contain zero.
* The caption still says nothing about what the intervals are. If one is wanted, they are 95% percentile intervals over 2,000
  resamples of the test rows -- the same construction in every row, which was not true before 15 December.

## The seven reference entries written on 15 December

Appendix C cited eight works in text and only one of them, the NCBI genome record, had a full entry in the report's reference
list. The other seven were written in on instruction and merged alphabetically, which took the list from ten entries to
seventeen. Every one was resolved to a PMID through NCBI E-utilities and its authors, journal, volume, issue and pages taken
from that record; the table of PMIDs is in EXTENSION_LOG.md §118, which is where to check them against the sources.

They went in carrying 🜸, as text from this side does, and the marks were taken off the same day: a reference entry is a
single word in a list the authors already wrote, not a passage to be rewritten, so marking it only asked a person to redo
work that was already in their own style. **What a human needs to do with them is check them, not rewrite them**: the entries
follow the list's existing style (sentence-case titles, `&` before the last author, volume and issue, DOI as a link), and the
one judgement call is `IIT Madras Bioinformatics`, which is spelled as Appendix C's parenthetical spells it rather than as the
institution's full name, so that the in-text citation resolves to the entry. They are listed here, unmarked, so that the check
is not forgotten.

Appendix C keeps its parenthetical citations: Table S10 has no reference list of its own, and removing the parentheticals would
leave its datasets unattributed.

## Not marked in the Doc, and why

**The authors rewrote all five written-from-here passages on 15 December, and each rewrite was checked.** Table 5's caption now
reads "95% CI, where reported" and its two cells "Between −0.0006 to +0.0002" and "Between −0.0006 to +0.0006"; Table 11's two row
labels were accepted as they stood; Appendix F.3's row dropped the parenthetical altogether, which answers the entry by removing the
claim rather than re-pointing it; and D.2's clause was rewritten in their own voice. The two facts that entry required of the D.2
rewrite both survived -- the memory reason for the lower batch, and the cost it carries -- though it quoted the whole-gene figure
(Δρ = -0.0131) alone and not the five-fold one. Nothing is outstanding in any of the five.

**Table 12 gained rows for the variance pre-filter, and two of their cells are empty on purpose (18 December).**
`Tuned FACER, variance pre-filter` carries a measured training time of 17.5 s, paired in one session against the 25.3 s of
the row it is the pre-filter of; the second such row left the table with the rest of the untuned arm (entry 30 and
`EXTENSION_LOG.md` sections 147 and 148). Its inference-time and
storage cells hold an em-dash because neither was re-measured. The pre-filter changes only the selection step, which
happens during training, and the fitted model keeps the same column budget and tree count, so both are expected to be
unchanged -- but expected is not measured, and the table states measurements. Either re-measure that row or write
a sentence saying why the cells are blank; the sentence is the authors' to write, and this side has not written one. The
same session's refreshed controls moved crisprHAL 2's fit ratio from 81x to 80x against the untuned arm; since 20 December
the report quotes 41x, the ratio against the shipped model.

**That D.2 paragraph has since been deleted, on instruction (16 December).** The width arms were re-run at the published batch of
1,024, reached by four accumulated micro-batches of 256, so there is no longer a lower batch to disclose: the whole paragraph
beginning "The input-width arms were trained at batch 256" is gone from the appendix, 383 characters, which is the only place the
live paper made the disclaimer. Nothing was written in its place and nothing needed to be -- the sentence above it already says
crisprHAL 2 "is used as shipped, with the configuration chosen by its authors", which the re-run makes true of the width arms too.
The appendix went from 36,435 characters to 36,052 and the report tab did not change. A reader is now told which batch was used
only by that sentence; whether the appendix should also state the accumulation is the authors' call, and it would be new prose.

**The report tab and Draft 2 were brought into agreement on 15 December, on instruction,** the full-length report being the one and
Draft 2 the cut version to be made from it. Draft 2 held none of the corrections: Table 5's old caption and cells, Table 11 at three
decimals and without the LightGBM and CatBoost rows, and BoostMEC's old cell, which is wrong against a stored 0.620. Nothing in it was
newer than the report, so the merge ran the other way and the two tabs are now paragraph-for-paragraph identical, three ♄ in each.
The cut itself is the authors' to make.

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

### Entry 31 -- the figure list in Appendix H was written from this side (two 🜸)

The figure list under *Figures* in Appendix H -- five main figures and six supplementary, each caption naming the file that
draws it -- was written from this side on 20 December on instruction (`EXTENSION_LOG.md` sections 146 and 148), and carries a
🜸 at the head of each of its two blocks. **Nothing in it is wrong**; it is in the wrong voice. The captions state what each
figure shows in this project's words, and the paper's own captions are the authors' to write.

**Suggested:** rewrite both blocks in the authors' voice and take the two marks off. The numbering is the one the manuscript
assembles from `figures.py` (`ARC` then `SUPPLEMENT`), not the file names, which keep the numbers they had before the figure
review of 18 December; if the captions are renumbered, that order is where the numbering comes from. The memory figure's
line was removed on 20 December with the rest of the memory claims (section 148), so the supplementary block now ends at
Fig. S6.
