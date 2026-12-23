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

## Everything outstanding, in one list

*Rebuilt 22 December, after the Table 12 rewrite. The earlier version of this list was written on 21 December and most
of it has since been resolved; it is replaced rather than appended to. This list is grounded in what is actually still
wrong in the Doc: the **three marks** it carries at the read of 23 December, 20:35 -- two ♄ in the report (Table 12's BoostMEC
row label, entry 28, and the note under Table 12, entries 29 and 53) and one in the appendix (the repository line, entry 19) --
plus the items that are wrong but unmarked because they are structural rather than prose. **No 🜸 remains in either live tab**:
the authors have rewritten every passage written from this side, the three on the published-matrix ablation included. The ♄
count has moved four times today, eleven to three to five to three, as marks came off and two went on; the count here is
re-read, never carried forward. The authors edited the Doc between the two reads and closed two of the entries below
themselves, which is why those are struck from the list rather than resolved from this side.*

### Wrong as printed, and not marked -- fix these first

* **The note under Table 12 still does not say how much was measured, or what was measured together.** As of the
  evening read it does state the convention, the thread and the batch -- "Timing measurements are reported as mean with
  95% confidence intervals. Inference times were measured using a single CPU thread at a batch size of 100 guides" --
  which is new since 12:35 and closes the worst of this entry. What it still lacks: n = 60 inference, 5 training (3 for
  the GPU fit), 20 cold start; that the page cache was dropped before every cold-start repetition; and which rows were
  timed together, which matters because between-session variation is larger than the interval printed (section 168c).
  As re-timed on 23 December the five FACER and library rows share one session, BoostMEC's two rows have one each
  earlier the same day, and crisprHAL 2's is of 22 December. (Entries 29, 53)

### Framing -- claims the evidence does not carry (all marked)

* ~~**"a significantly faster fitting and inference"** (note under Table 12), with no test reported anywhere for
  "significantly".~~ **Closed by the authors between the two reads of 23 December:** it now reads "substantially faster
  fitting and inference than crisprHAL 2 under tested conditions", which claims what was measured. (Entry 54a)
* ~~**"The transfer experiments demonstrated a relatively high retention of predictive performance"**~~ is gone from
  the Doc. **"A high percentage of predictive performance was retained across bacterial systems"** remains, and Table 7
  still has no "performance retained (%)" column for it to point at -- but the same paragraph now names both
  correlations and the figure derived from them (0.6664 against 0.7843, an 85.0% [84.7, 85.2] retention), so the
  sentence is a summary of its own paragraph rather than of nothing. Lowest priority of the framing entries.
  (Entries 42, 54g)
* **"The three tuned gradient-boosting implementations achieved comparable predictive performances"** (Table 11
  paragraph) and **"The comparable performance of alternative gradient boosting implementations suggests that the
  effectiveness of FACER's feature representation is not restricted to XGBoost"** (Discussion) and **"Under the same
  protocol, tuning two other GBDT models yields similar accuracy to XGBoost"** (D.5). True on Table 11's folds; the
  generalisation past that cohort is what fails -- CatBoost is 0.0026 [0.0010, 0.0043] behind on eSpCas9 and 0.0104
  [0.0085, 0.0122] behind on TevSaCas9. -> name the two libraries separately, or restrict to Table 11's folds.
  (Entry 48)
* **"tuning improved Spearman's rho from 0.7073 to 0.7215"**. Kept deliberately -- a before-and-after of tuning needs
  its untuned figure -- but the mark stands because the sentence does not say which arm 0.7073 is. (Entry 30)
* **"The tuned configuration of FACER allowed for even greater predictive performance at the expense of additional
  computational costs"** and **"Despite extended genomic input, the tuned FACER achieved 42 times faster model
  fitting..."**. Both now name the right model and carry the right figures; the marks remain because they are the
  authors' sentences to approve, not because a number is wrong. (Entries 30, 54b)

### Structure -- wrong, unmarked, and not fixable from this side without a collision

* **One appendix table of twenty-four still has no caption** -- the descriptor table in A.2, between S1 and S2. The
  numbering itself is now contiguous, S1-S23, and sections A.1 and E.1 both exist, so the two references that pointed
  at a missing E.1 resolve. -> caption that table, or say why it has none. (Entries 54e, 55)
* **Nine headings run straight into the text that follows** -- F.4, F.5.1, F.5.2, F.5.3, F.6.1, F.6.2, F.6.3, G and H:
  "H: FiguresFig. 1: Illustration of workflow...". Formatting only. (Entry 54f)

### Omission -- measured, and not shown

* **The within-VM GPU result is in no part of the paper.** On one VM, 20 repeats each, crisprHAL 2 starts in 8.602 s
  [7.656, 9.067] with the card hidden and 10.674 s [9.652, 13.604] on the T4 -- the card *costs* 2.07 s of startup. It
  answers the obvious objection that a GPU would close the startup gap. -> one sentence in the cost appendix.
  (Entries 46, 49)
* **The strictest human protocol** (locus-grouped, +0.0182, 14 of 15 folds positive) is in no table. (Entry 37)
* **Table 3 omits the four largest family gains after A** (E +0.0651, G +0.0455, I +0.1174, K +0.1363) and does not say
  it is a selection; the two largest are named in the two sentences after it, which the authors have since rewritten in
  their own voice. (Entries 34, 35)
* **LIMITATIONS does not say that no untouched data remains.** The caveat exists, but in Results. (Entry 41)

### Housekeeping

* **Done, 23 December (section 168).** Both rows are measured on one standard and the iRF ♄ is withdrawn. Table 10 now
  runs on Noshay's own protocol at seeds 41 to 45, the support every other arm on that matrix already had, so no stored
  estimate was weakened. Table 12's pre-filter row has its own scoring cell and its own artefact, fitted on all the
  curated guides like the rows above it, and since the purged re-run of the evening its cold start is its own too, so
  **its ♄ is withdrawn** -- every cell of that row now describes one object. (Entries 56, 57, 58)
* **The ♄ on Table 12's BoostMEC row label** and **the ♄ on the repository line of the appendix** are both still there.
  (Entries 19, 28)
* **The retrained BoostMEC row is measured and unused.** Every cell it needs is on disk -- 919 trees, 88,570 leaves,
  7,614,933 bytes, inference 3.0465 [3.0412, 3.0519] at load 2.44, training 29.2 [27.7, 30.8] s, and a purged cold
  start of 1.110 [1.099, 1.120] over 20 repetitions -- while Table 12 still prints the released model, which is what
  its ♄ marks. Swapping it in as it stands reopens the storage mix one row over: that artefact is a fold fit on
  26,853 guides where `lgb045x`, `cat167x` and `d099x-pf2000` are minted on all 33,567. (Entry 59)
* **The ♄ on Table 9's first row came off** (entry 27), and so did every 🜸 in both live tabs.
* **Fig. 1 is inserted** at the end of Appendix H, as an inline image that a text read of the tab does not
  show. (Entry 54, corrected)
* **The training interval rests on n = 5** and no estimator repairs that; two more crisprHAL 2 fits are about 35
  minutes. (Entry 53)

### Not defects -- recorded so they are not raised again

* The report's `coefficient ()` and the appendix's `9224+24=152` and similar are **rendered equation objects** (14 in
  the report, 72 in the appendix), not dropped glyphs.
* The `0.7074` in Tables 3 and 4 is the ablation rho for baseline + Family A, which equals the unsearched model's score
  because Methodology fixes that configuration for every ablation. Not a stale reference.
* `model_size.csv`'s 10.23 MB is a fit on 26,853 guides and is correct for what it is; Table 12's 10.45 MB is the
  released artifact on 33,567. Both are right, and both are pinned. (Entry 45)

## What is still marked in the Doc (the entries below were written when there were six ♄; there are now fourteen marks, listed above)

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
> BoostMEC — 3.1422 [3.1255, 3.1589] — 13.0 [12.3, 13.7] — 11.46 — 1.445 [1.426, 1.465]
<!-- quoted:end -->

**Figures updated 23 December**, when BoostMEC's three scoring cells and its two fit rows were re-timed under the protocol the
rest of the table already used (EXTENSION_LOG.md section 166); the mark stays, because re-timing does not change what the row's
cells are measurements *of*, which is what it marks. The FACER featurisation figure in the last paragraph read 2.13 s, which was
its default model's rate, against totals built from its tuned one; it is now the tuned model's 2.6 s throughout.

**Marked on 18 December, on instruction**, after the row was read as low-cost and low-accuracy and the question was put whether
BoostMEC should be dropped from the paper altogether. It stays, for reasons recorded in EXTENSION_LOG.md §128, and the row is
marked instead. **Every cell in it is a correct quotation of its file. That is the trouble:** the three are measurements of three
different things, and nothing in the caption says so, so read across the row BoostMEC trains in half the time the table
gives FACER and is therefore cheap. It is not. At the batch the table is measured at it is the slowest of the five to predict,
2.3 times the CNN and 34 times FACER, and the largest of the five on disk.

**The cells do not describe one model.** The size is the *released* artifact -- 1,582 trees fitted on the authors' own 23,902
guides (`model_size.csv`, row `BoostMEC (released)`). The training time is a refit on this paper's 26,853 training guides, which
settles at about 898 trees (`cost_repeats_fit.csv`). A boosted ensemble's file size *is* its tree count, so the model that trains
in the quoted time carries **57%** of the trees the quoted file holds; the two cells cannot both be the same model. Every other
row of the table is one configuration throughout. crisprHAL 2's size is also its shipped file, but a CNN's parameter count is
fixed by its architecture, so there shipped and refitted agree; for a boosted ensemble they do not.

**The training cell is the smaller of two figures in its own file, and the larger is the one BoostMEC's own pipeline needs.**
`cost_repeats_fit.csv` holds `BoostMEC, final fit` at 13.1 s and `BoostMEC, with its tree count` at **29.3 s** -- the same fit plus
the ten-fold cross-validation that *fixes* the tree count, which is where the 898 comes from. The quoted figure is the refit alone,
so it prices a model whose one free parameter has already been chosen. At 13.1 s BoostMEC trains faster than tuned FACER, LightGBM
and CatBoost; at 29.3 s it is the slowest tree model in the table. The ranking the row supports turns on which of two figures in
one file is read, and the table does not say which.

**The column excludes featurisation for every row, which is even-handed in form and not in effect.** Featurising the 26,853
training guides costs 2.6 s on FACER's tuned path and **86.1 s** on BoostMEC's, both at the per-guide rate the inference column
itself measures at a batch of 10,000. So the column leaves out a tenth of FACER's real cost and six times BoostMEC's.
Fitting from raw sequence the two are 27.9 s and 115.5 s, **4.1 times apart in FACER's favour**, where the row as printed makes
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

**Settled, 22 December.** Both of the third sentence's cost figures were re-measured and then changed by the authors: the fit
ratio to **42** and the inference span to **13 to 19**. Both are correct for the table they are read from, because Table 12 now
reports mean [95% CI] -- the fit cells are 1,063.5 s and 25.27 s, which divide to 42.087, and the span across batches is 12.55 to
18.99. The project's own documents report medians instead and so carry 41.5x; the two conventions are deliberate and are
described in EXTENSION_LOG.md sections 159a (equal repeats) and 161. Nothing here is outstanding: the figure has now been 81,
then 80, then 41, then 42, and only the first two were ever wrong for their own convention. The remaining three sentences of
this entry are untouched by the re-run.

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

## Read of 21 December: rigour review of both tabs

A full read of **Actual Report (Uncut)** and **Appendix** against the stored files, asked for as a pass over what is not
rigorous. The marker count above is superseded: the Doc now carries **ten ♄ and no 🜸** -- eight ♄ in the report tab
and two in the appendix, as before, but every 🜸 has been rewritten away by the authors, entry 31's figure list included.
**Entry 31 is therefore closed**: Appendix H now holds one line, *Fig. 1: Illustration of workflow for development of FACER*,
and the five-plus-six list it was written about is gone.

Entries below are new. Four earlier findings are not repeated here because this file already carries them: the two human
baseline + A figures, Table S13's six families against Table S14's eleven, Table 12's pre-filter row, and the withdrawn fit
ratio. The empty operators in Appendix A.2, B.2 and B.9 were checked and are the inline-equation read artefact this file
already documents, not a defect in the paper.

### Entry 32 -- Appendix C is no longer in the Doc, and the report still sends readers to it

The appendix's section headings now run **A, B, D, E, F, G, H**. Its table numbering skips **S3** and **S10**, which is
exactly the pair this file records as belonging to Appendix C -- Table S3 giving 152 columns for family I, Table S10 the
summary of feature families and their sources whose caption was written from this side. Neither string appears anywhere in
either tab. Three places still assume C is live: this file's note that "Appendix C keeps its parenthetical citations", the
reference entry spelled "as Appendix C's parenthetical spells it", and the Methodology sentence below.

<!-- quoted:begin -->
> Details of all experimental datasets and supplementary genomic resources used in this study are provided in Appendix B.
<!-- quoted:end -->

Appendix B is *Other feature families*. The datasets and genomic resources were Appendix C's.

**Suggested:** decide whether C was removed deliberately. If it was, renumber S4-S26 and repoint this sentence; if it was
not, restore it. Either way the family-I column count and the dataset citations currently have no home.

### Entry 33 -- Table 3 and Table 4 give two different increments for the same arm

<!-- quoted:begin -->
> Table 3: | Genomic context (Family A) | 0.7074 | +0.1612
> Table 4: | 0 bp | 0.7074 | +0.1608 | 100.00
<!-- quoted:end -->

**Both cells are right, and that is the problem.** `ablation_paper_folds_summary.csv` carries two gain columns for the one arm:
`gain_same_selection` **0.16125**, measured against the baseline refitted under the same 300-column selection every family arm
gets (`base_selected_rho` 0.54615), and `gain_vs_no_selection` **0.16077**, measured against the baseline with no selection
step (`base_no_selection_rho` 0.54662). Table 3 quotes the first, Table 4's ladder the second, and `flank_scale_summary.csv`
confirms the ladder's convention by carrying the same value as its own `base_rho`. Nothing a reader can see says the two tables
measure from different baselines, so the same arm appears to have two increments.

**Suggested:** one clause saying which baseline each table is measured against. This is the paper's cleanest example of a
difference that looks like an inconsistency and is not.

### Entry 34 -- Table 3 omits the four largest family gains after A, and does not say so

<!-- quoted:begin -->
> Selected families are presented in Table 3, the rest are detailed in Appendix E.
<!-- quoted:end -->

Table 3 shows B, C, D, F, H and J. The families it leaves out are E, G, I and K -- which are, after A, the four largest
increments in Table S14 (+0.0651, +0.0455, +0.1174, +0.1363). A reader of the main text alone sees the small gains and the one
large one that survives scrutiny, and cannot know that four larger ones were measured. There are good reasons for each
omission and this file and `PROGRESS_REPORT.md` hold them; none is in the paper at the point of selection.

**Suggested:** state the criterion in that sentence -- that the families shown are the ones whose gain is not explained by
another family or by a technical confound -- so the selection is a result rather than a choice the reader cannot audit.

### Entry 35 -- Family K's increment is presented without the finding that overturned it

Table S14's largest increment after A is **+0.1363**, for the family the appendix heads *B.11 Family K (d_supercoiling)*. The
sentence that qualifies it sits in B.11's feature definition, far from the number, and is the only warning in either tab:

<!-- quoted:begin -->
> Ablation dissection showed that most of this family's predictive content tracks read density or copy number, not torsion,
> hence columns are named after what they measure.
<!-- quoted:end -->

A reader meeting +0.1363 in S14 is not pointed at it. The same holds for family I at **+0.1174**, whose B.9 rationale explains
why shape should be redundant with A but never gives the measured result.

**Suggested:** a footnote on both rows of S14, or a column saying what each family adds on top of A.

### Entry 36 -- Table S15 cannot be read, because it has no A-alone row

S15's rows are joint arms -- A + I, A + K, A + I + K, all eleven -- whose point is what a second family adds once A is present.
The table carries no **Baseline + A** row, and its baseline (0.5445) is not S14's (0.5461), so the reader cannot borrow S14's A
row to make the subtraction either. Every increment in the table is against the bare baseline, which is not the comparison the
rows exist to support. The stored `curated_joint.csv` has the same gap, so this is a measurement to add, not a transcription
to fix.

**Suggested:** run the A-alone arm into that file and add the row, or re-caption the table so it claims only increments over
the baseline.

### Entry 37 -- the strictest human protocol is in no table of the paper

The Doc reports three human protocols: Table 8's random-row (+0.0475) and guide-grouped (+0.0226), and Appendix F.6.3's
gene-grouped (+0.0441). A fourth exists in `family_a_by_organism.csv` -- locus-grouped folds at 10 kb, which hold a guide's
near neighbours out with it -- giving **+0.0182**, and it is the only human protocol in which a fold comes out negative. It
appears in neither tab. The four span +0.018 to +0.048 and the paper does not say which is the headline.

**Suggested:** add the locus-grouped row to Table 8, or say in one clause why it is excluded. As it stands the three protocols
shown are the three kindest.

### Entry 38 -- Table 11's caption does not say that three of its five rows were tuned on its own folds

<!-- quoted:begin -->
> Model | Mean Spearman's rho +/- sd over the 15 folds
<!-- quoted:end -->

Tuned FACER, LightGBM and CatBoost had their settings chosen on development genes that these fifteen folds contain; BoostMEC
and crisprHAL 2 did not. The paper measures the premium two sentences later -- 0.7236 on these folds against 0.7215 on the
withheld genes -- without connecting it to the table. A reader comparing rows is comparing arms on unequal footing.

**Suggested:** one clause in the caption. The number to cite is already in the text.

### Entry 39 -- Table 12 states measurements with no spread, at a batch neither model ships with

<!-- quoted:begin -->
> Inference times were measured using a single CPU thread at a batch size of 100 guides, while training times were measured
> on a 10-core Apple M5 processor.
<!-- quoted:end -->

Every cell is one number. Inference and training were taken under different conditions, which the note says; the GPU row's
device is named only in D.2; and batch 100 is neither crisprHAL 2's shipped batch nor a size a user would pick. D.2 records
that inference is a median of 60 repeats, so a spread exists for at least that column and is not shown. **The storage column
was checked cell by cell against `model_size.csv` and every figure is right**, in decimal MB -- including the pre-filter row's
10.59, which this file still describes as an em-dash; those cells have been filled since that note was written.

**Suggested:** give the repeat count and spread for the cells that have them, and say in the caption that the rest are single
runs.

### Entry 40 -- the Discussion's storage claim contradicts a cell of Table 12 (within entry 30)

<!-- quoted:begin -->
> while requiring approximately 93% less model storage
> Table 12: | FACER (tuned) | ... | 10.23 | ... and | crisprHAL 2 | ... | 9.63 |
<!-- quoted:end -->

The 93% belongs to the untuned arm, which left Table 12 with the rest of that arm. Against the only storage figures the table
still shows, FACER is the larger file. Entry 30 already covers these four sentences; this is the one of them a reader can
falsify from a cell on the same page.

**Suggested:** handle with entry 30, and give that sentence priority in the rewrite.

### Entry 41 -- LIMITATIONS does not say that no untouched data remains

The three limitations are the depletion label, the number of systems, and the unknown mechanism. Missing is the one this
project's own record treats as permanent: the confirmation genes have now been scored for hyperparameter selection, for the
three-library comparison and for the BoostMEC comparison, so no partition of this cohort is still unseen, and further
external validation needs new data rather than a new split.

**Suggested:** a fourth paragraph. This is the limitation a referee is most likely to raise unprompted, and the paper is
stronger for naming it first.

### Entry 42 -- "performance retained (%)" is a ratio of two correlations

<!-- quoted:begin -->
> | E. coli SpCas9 -> E. coli eSpCas9 | 0.6936 | 0.7888 | 87.9 [87.8, 88.0] | +0.0950 [+0.0918, +0.0983]
<!-- quoted:end -->

Spearman's rho is not on a ratio scale, so the quotient of two of them is not a percentage of anything; the project's own
guidance on reading ratios of rho says as much. The interval is also far tighter than those of the two numbers it is built
from, which is what a quotient of correlated estimates does and not a sign of precision.

**Suggested:** keep the two rho and the paired difference, which Table 7 already carries, and drop the quotient -- or state
plainly that it is a descriptive ratio and not an efficiency.

### Entry 43 -- smaller items, none of them marked

* **Appendix D.5, an unclosed bracket.** "+0.0013 [-0.0009, +0.0037 and +0.0005 [-0.0009, +0.0021]" -- the first interval
  never closes.
* **Table 10 calls a different object FACER.** Its third row is the published matrix augmented with Family A; FACER is defined
  in the Methodology as the curated 6,169 guide-derived columns plus the 348. Two builds, one name, and Table S13 gives the
  same row its other name.
* **Appendix B.1 and B.4 carry the same NC_000913.2 paragraph twice,** word for word.
* **A point estimate quoted past its interval.** "Delta = 0.00003 [-0.0029, +0.0030]" -- five decimals against four.
* **The report tab cites no figure.** It contains neither "Fig." nor "Figure", while Appendix H lists one and the project
  builds eleven.
* **Appendix G ends on an internal reference.** "the human, orientation-control and recA files are in the Jacky folders" is
  not a location a reader outside the team can resolve.

### Entry 44 -- Table 5's GC row takes its window from one sweep and its gain from another

<!-- quoted:begin -->
> | GC fraction (G + C) | 2 | 200 | +0.1062 [+0.1008, +0.1115] |
<!-- quoted:end -->

`flank_window_tune_summary.csv`, which Appendix G names for this table, holds both figures and they belong to different arms.
The 200 nt window is the best of the single-seed symmetric sweep, where it gains **+0.1063** over five folds and beats the
250 nt arm in 5 of 5; the Doc's **+0.1062** and its interval match `gain_rep` for the **250 nt** arm, the only
row in that file repeated over ten folds. So the cell pairs one window's label with another window's gain, and the interval
with it. The main text's neighbouring sentence -- gain within 0.01 of the maximum across 150-500 nt -- is right either way.

**Suggested:** decide which arm the row is. If it is the best window, the cell is 200 nt at +0.1063 with the one-seed spread;
if it is the replicated measurement, the cell is 250 nt at +0.1062 with the interval it already carries. This is the one
finding in this read that is a number rather than a framing, and it is not a substitution, which is why it is not fixed here.

### Numbers in this section that are not yet pinned

`paper_marks.py` recomputes every number this file states outside a quoted block. Of the new ones, the family increments
(+0.0651, +0.0455, +0.1174, +0.1363), the human protocols (+0.0475, +0.0226, +0.0441, +0.0182) and the two S15 baselines are
all in stored files and in `PROGRESS_REPORT.md` or `EXTENSION_LOG.md`, but none has a pin under these entry numbers yet.
Entry 37's +0.0182 is the one worth pinning first, because it is the only figure here that is in no table of the paper.

## Read of 21 December, second pass: the library comparison was measured four more ways

Between the read above and this one the authors closed **entry 26**: Appendix G's Table 11 provenance row now names
`lgb_vs_xgb.csv` for the LightGBM and CatBoost rows, so the file list matches the table's three sources and the ♄ came off.
The Doc now carries **ten ♄ and no 🜸** -- eight in the report tab (36,199 characters) and two in the appendix (34,299):
its first line, and the sentence of entry 45 below, marked on this pass.

### Entry 45 -- Appendix D.5 calls the eSpCas9 split "unseen", and the part of it that is unseen resolves nothing (one ♄)

<!-- quoted:begin -->
> The only clear resolution is with the unseen crisprHAL 2 eSpCas9 split, which has LightGBM at −0.0017 [−0.0028, −0.0006]
> and CatBoost at −0.0026 [−0.0043, −0.0010], as both intervals exclude zero.
<!-- quoted:end -->

**The two intervals are right and the table is right.** What the sentence adds to them is the word *unseen* and the claim
that this is the only clear resolution, and both are now measured rather than assumed (§150, `library_scopes_espcas9.csv`,
`library_transfer_boot.csv`).

* **The split is 57% guides the search cohort already holds.** 6,778 of its 11,898 test guides are in the 33,567-guide
  WT-SpCas9 cohort that every hyperparameter search here was scored on, under that screen's own labels. The paper says so
  two sections earlier in the report tab, for the headline comparison; D.5 does not, and "unseen" without the qualification
  reads as a split neither side has seen.
* **On the 5,120 that are not in it, neither interval excludes zero**: LightGBM −0.0009 [−0.0025, +0.0007] and CatBoost
  −0.0023 [−0.0047, +0.0002]. The ordering does not change -- CatBoost's point estimate moves from −0.0026 to −0.0023 -- so
  this is not a reversal; it is the resolution going away with the sample size, the interval widening to 0.99 of what the
  row count predicts. A paper may fairly rest the claim on the whole split, but not on the word *unseen*.
* **It is no longer the only resolution.** On crisprHAL's *C. rodentium* **TevSaCas9** screen -- a different nuclease, PAM
  and spacer length, 20,250 guides, and the only screen here that no search of any library has been scored on -- CatBoost is
  **−0.0104** [−0.0122, −0.0085] behind the shipped fit and LightGBM is level at −0.0007 [−0.0019, +0.0006]. That is a
  stronger instance of the same finding than the sentence's own, and the direction agrees.

**Suggested:** drop *unseen*, or qualify it ("whose labels no search was scored against, though 57% of its guides are in the
search cohort under the WT screen's labels"), and if the TevSaCas9 screen is taken into the paper, say that the resolution
appears on two screens rather than one. Neither change touches Table S11.

**Why it is marked rather than fixed:** it is a sentence, not a cell.

### 45. Table 12's storage column and its cold-start column describe different artifacts (21 December)

**What is wrong.** The storage column prints **10.23 MB** for FACER tuned, which is `model_size.csv`'s `FACER tuned`
(10.229 MB). The cold-start column is measured by loading `models/facer.ubj`, which is **10.455 MB**. These are not the
same file, and they differ by 0.226 MB. One row of the table therefore prices the startup of one artifact and the disk
footprint of another, with no note that they differ.

**Why it matters.** The two columns are read together -- the discussion sentence already pairs them ("its model file is 6%
larger") -- so a reader takes them to be the same model. It also leaves open which artifact is the published one: the
paper's claim about storage is a claim about what a user downloads.

**Corrected on 22 December: the size file is not stale, and the first diagnosis here was wrong.** `model_size.py` refits
FACER "on the training part of the first fold of a five-fold split with seed 41" -- its own docstring -- and records
`n_train = 26853`, which is exactly 0.8000 of the cohort. The shipped `models/facer.ubj` carries `n_train = 33567` in its
sidecar `facer.json`: the whole curated cohort, base columns + 348 flank columns. So the two objects are

| | n_train | nodes | bytes |
|---|---|---|---|
| `model_size.csv`, FACER tuned | 26,853 (one fold) | 223,080 | 10,229,364 |
| shipped `facer.ubj` | 33,567 (whole cohort) | 229,716 | 10,454,987 |

the same configuration on different amounts of data, which is why the node counts differ and differ in the direction they
should. Nothing needs regenerating: a re-run with seed 41 reproduces 10,229,364 exactly. The `sha256` and `commit` fields
being empty is untidy but not the cause.

**The real defect is narrower, and it is a mixed convention inside one row.** Table 12's storage cell for FACER tuned is
the fold-fitted model (10.23 MB) while its cold-start cell is measured by loading the *released* model (10.455 MB). A
reader takes "Model storage size" to mean the file they download, which is 10.46 MB, not 10.23.

**Done (22 December): option 1.** Table 12's storage cell is **10.45 MB**, the released artifact, and the discussion's
"6% larger" is now "8.5% larger"; the cold-start column already loaded that same file, so the row describes one object.
`report_checks_R6` pins the released size, the 8.5% and the 0.226 MB it exceeds the fold fit by; `report_checks_R7` keeps
its 10.23 MB pin against `model_size.csv`, which is still right for the fold-fitted model. Note 10,454,987 bytes is
10.454987 MB, which prints as 10.45 and not 10.46.

**What is left.** The pre-filter row's 10.59 MB is still a fold figure, so the like-for-like comparison (10.229 ->
10.595, +0.366 MB) has to be read in the appendix rather than off the table, where 10.45 against 10.59 understates it by
nearly threefold. The caption should say that storage and cold start describe the release while training time prices one
fold.

### Entry 48 -- the Discussion generalises the library result past the cohort it was measured on (one ♄, 21 December)

*Written on 21 December as entry 46 and lost when this file was overwritten from a stale copy on 22 December; restored
here under a free number, because the other session's section 152a already refers to an entry 46 of its own.*

<!-- quoted:begin -->
> The comparable performance of alternative gradient boosting implementations suggests that the effectiveness of FACER's
> feature representation is not restricted to XGBoost.
<!-- quoted:end -->

**On the folds of Table 11 the sentence is right** -- 0.7236, 0.7237 and 0.7243 for the three tuned arms, intervals
overlapping -- and nothing here touches that table. The objection is to the generalisation.

* **For LightGBM it holds everywhere it was measured**: +0.0006 on our own folds, -0.0017 on the full eSpCas9 split,
  -0.0007 on the TevSaCas9 screen.
* **For CatBoost it holds on this cohort and fails off it**: 0.0026 [0.0010, 0.0043] behind on eSpCas9 and 0.0104
  [0.0085, 0.0122] behind on TevSaCas9 with family A -- the two screens no search was scored against -- while the one
  protocol where it leads, at +0.0015, is the fold set its own search was scored on.
* **The conclusion drawn from it does not need it**: family A is worth +0.0700 on a screen in a different nuclease, an
  order above every library gap here.

**Suggested:** name the two libraries separately, or restrict the sentence to Table 11's folds.

**Why it is marked rather than fixed:** it is a sentence, not a cell.

### Entry 49 -- Table 12's GPU cold start: measured, and now contested (22 December)

*Written on 21 December as entry 47 and lost in the same overwrite.*

The cell held 9.9, one repetition from a Colab session of 8 November whose script no longer exists. It has been measured
on the same protocol as the rest of the column (`results/cost_gpu_coldstart.csv`, 20 repetitions): **10.674**
[9.652, 13.604]. **Done since:** the cell was set to that on the user's instruction, and Appendix G's provenance line for
Table 12 now names `cost_gpu_coldstart.csv` beside `cost_coldstart_purged.csv`.

**Two things are still open.**

* **Whether the cell should hold a number at all.** The other session's section 152a argues it should be an em dash:
  Colab refuses the page-cache drop, so this one cell is a warm-cache median in a column whose other four cells are
  purged, and a GPU is a configuration nobody adopts to pay a cold start. The counter-argument is that the row exists and
  a reader will otherwise assume the GPU figure is unknown rather than measured. **This is the authors' call and the two
  sessions have edited the cell in opposite directions; it currently holds the number.**
* **The counterexample is in no part of the paper.** Hiding the card on the same VM gives 8.602 [7.656, 9.067], so the T4
  *costs* 2.073 s of startup rather than saving any. If a GPU is offered anywhere as the remedy for crisprHAL 2's cost,
  this is the measured answer for the startup half of it.

**Marked:** the note under Table 12 carries two ♄ since 22 December, one per defective sentence -- the first for the
conditions sentence, which says nothing about the cold-start column or about this cell being warm while the others are
purged, and the second before the frozen-baseline sentence, which previously shared the paragraph-leading mark.

**Settled, 22 December** (the user: "i think it is a good enough argument that people don't do coldstart on gpu"). The
cell is an **em dash**. The measured median stays in `results/cost_gpu_coldstart.csv` and in the extension log, and the
within-VM comparison -- the card costing 2.073 s rather than saving any -- is the part worth placing, in the cost
appendix rather than in this column. **One consequence to tidy with that move:** Appendix G's provenance line for
Table 12 now names `cost_gpu_coldstart.csv`, added before the cell was blanked, and no cell of Table 12 comes from that
file any more. It should follow the number to wherever the within-VM result is written up.

**Provenance settled, 22 December** (the user: "move the provenance line to the cost appendix"). `cost_gpu_coldstart.csv`
is off Appendix G's Table 12 line and on **D.2's `File:` line**, beside `gene_grouped_vs_crisprhal.csv`,
`crisprhal_rerun.csv` and `vs_crisprhal_wt.csv` -- the section that already says the GPU measurements were taken on
Tesla T4s through Colab. Nothing in entry 49 is outstanding now except the within-VM counterexample, which is a sentence
for the authors: the card costs 2.073 s of startup rather than saving any.

### Entry 50 -- intervals in the appendix E and F tables (22 December, the user: "add in CI's to the tables of appendices E and F")

**Done: E.2.** All eleven Δρ cells now carry a 95% interval and the column header reads `Δρ [95% CI]`. The values come
from `results/ablation_paper_folds_summary.csv` and were checked twice: against the stored `gain_same_selection_lo/hi`,
and by recomputing the paired t over each family's own 15 fold differences from `results/ablation_paper_folds.csv`
(ten families agree to under 5e-5; `a_flank`'s arm is not in the fold file, so its interval rests on the summary, which
is also what PROGRESS_REPORT.md quotes). Each interval was matched to its row by the Δρ value, not by position.

**For the authors:** the section does not yet say *what kind* of interval these are. The report's wording is "the
interval is the paired t over that family's own 15 folds" -- one sentence in E.2, written by a human, would make the
column mean something. Not added from this side.

**Not done, and not a formatting job.** E.1, E.3, E.4, E.5 and every table in F quote point estimates whose spread was
never stored. `ablation_main.csv` (E.1) and `curated_joint.csv` (E.3) keep only a mean and a fold sd, with no per-fold
file, so no paired interval on Δρ can be formed from what exists; E.4 and E.5 have no fold-level file at all; and F's
numbers are the human-boundary results, whose files live in the teammate's folder, with only five folds at one seed on
our side -- below the three-seed standard. Adding intervals there means re-running those experiments with the fold
values retained, which is a few minutes of compute for E.1 but also a risk worth stating: those runs write the files
that the report quotes and `report_checks_R1` pins, so a re-run can move numbers that are already in print.

**Updated 22 December** (the user: "re-run E.1 with per-fold output. calculate all of the CI's whenever they are
necessary"). The paragraph above is superseded: **E.1, E.3, E.4 and E.5 now carry intervals too**, and no experiment
was re-run to get them. The harness had checkpointed every fold, so the spread was already on disk; section 157 has the
sources, the conventions and the audit. E.4's intervals are on ρ rather than Δρ, because that table has no Δρ column.
What remains without intervals is F.1, F.5.3 and F.6.1, which have no fold file on this machine.

**Still for the authors:** each of these tables now has a `[95% CI]` column header and no sentence saying what the
interval is. E.1, E.3 and E.5 are a paired t over the folds of that comparison; E.4 is a t over the folds of that one
arm. Those sentences are prose and are not written from this side.



### 51. crisprHAL 2 was measured fewer times than every other model, by design (22 December)

**What is wrong.** `cost_repeats.hal()` hardcoded its own repeat counts, `{1: 200, 100: 40, 10_000: 8}` -- exactly two
thirds of the `REPS = {1: 300, 100: 60, 10_000: 15}` every other model uses. The sessions show this was not a stale run:
the tree models were timed at 20:03 on 19 December and crisprHAL 2 at 20:05, the same campaign. Fits are worse:
`hal_fit` fitted 3 times against 5 for FACER tuned, LightGBM and CatBoost.

**Why it matters.** The observed range grows with the number of draws. Resampling FACER tuned at batch 100 gives a mean
observed width of 0.0049 ms at 8 draws, 0.0061 at 15, 0.0076 at 40 and 0.0079 at 60 -- so a model measured less looks
*less* variable for no reason but having been measured less. At batch 100 the effect is about 4% and cosmetic; at batch
10,000 (8 against 15) it is a third of the width, and those ratios are quoted in `RESULTS.md`.

**What it can be changed to.** Done in code: `hal()` now uses `REPS`, and `hal_fit` defaults to 5. Equalising inference
costs under two minutes of compute (1.6 s, 2.8 s and 85 s of extra repeats); the five fits are about 87 minutes. Both
parts replace that model's rows rather than appending, so the counts come out clean. **Awaiting the re-run** -- until it
lands, Table 12's inference and training cells are still the 19 November / 19 December numbers.

**Done (22 December).** The re-run landed: all six models at 300/60/15 at every batch, crisprHAL 2 timed 15:07 on
22 December, and `hal_fit` at 5. Two figures moved: inference at batch 100 from 1.3772 to **1.3525** mean (1.3414
median) and the fit from 1037.3 to **1063.5** mean (1049.6 median). The discussion's "41 times faster model fitting"
is now 42 and its "13 to 21 times faster end-to-end inference" is 13 to 19, the span across batches having narrowed
from 12.6-21.6 to 12.6-19.0. BoostMEC is the one model still timed in its own session (24 November, Docker being
down), which is recorded in `RESULTS.md` rather than hidden.

### 52. Table 12's inference and training brackets are interpolated percentiles (22 December)

**What is wrong.** They print values that never occurred: FACER tuned's inference cell reads [0.0917, 0.0983] where the
observed range over 60 repeats is [0.0915, 0.0994]. For crisprHAL 2's training at n = 3, a 2.5th percentile is close to
meaningless.

**What it will be changed to.** Mean with a 95% confidence interval, which at n = 60 is well founded and which the
cold-start column can be converted to as well so the table carries one convention. **Deferred until entry 51's re-run
lands**, because the underlying repeats change. A separate thing surfaced while counting: CatBoost at batch 1 has a single
measurement of 16.0808 ms against a median of 0.8385, twenty times the median and almost certainly a scheduling stall. It
does not touch Table 12, which prices batch 100, but it will dominate any mean at batch 1 and it affects the batch-1
ratios in `RESULTS.md`.

**Done (22 December): mean with 95% CI** (the user, choosing it over the observed range). All three measured columns
carry it, cold start included, so the table holds one convention rather than two. The intervals are Student-t on the
mean at each cell's own repeat count.

**One thing this leaves open, and it is a coordination problem rather than a defect.** `report_checks_R6`,
`paper_numbers_D` and `RESULTS.md` are all maintained on **medians** -- correctly, since they document the files --
while the table now prints means. Rather than convert another session's pins underneath it, Table 12's cells are pinned
in a separate, clearly-marked block of `report_checks_R6` (23 checks, 0 mismatches) that says in its own comment which
convention it guards and that it is the block to delete if the table ever moves back. **The column headers still read
"Inference time per guide (ms)" and the rest; they do not say the cells are means with a 95% interval.** That is a
caption or header sentence for the authors, and until it exists a reader cannot tell what the brackets are.

### 53. The mean is Table 12's convention, and three things follow from that (22 December)

**Settled** (the user, after the case for each was argued): the three measured columns carry **mean with a 95% Student-t
interval**, cold start included, so the table holds one convention.

**Why the mean rather than the median, in one line.** A cost table is read additively -- scoring N guides costs N x mean,
and the break-even figures in this file are additive reasoning -- so the mean is the statistic that supports the
arithmetic a reader will do with it. The usual objection, contamination, is empirically absent in every cell the table
prints: removing the single worst observation moves no printed mean by more than 0.64%, and for every cell the mean and
median agree to within 1.4% (the published ratios to 0.08% at batch 100). Nothing in the paper turns on the choice.

**Three consequences, in descending order of how much they matter.**

1. **The column headers do not say the cells are means, or what the brackets are.** This is now the most load-bearing
   omission in the table. With medians a reader who assumed the wrong statistic would be harmlessly wrong; with means,
   a reader who assumes a median will misread the tail. The header or caption needs to say: mean with a 95%
   confidence interval; the page cache dropped before every cold-start repetition; n = 60 for inference, 5 for training
   (3 for the GPU fit), 20 for cold start; and that BoostMEC's row was timed in its own session of 24 November, Docker
   having been down, while every other model was timed on 19 and 22 December. **A sentence for the authors.**

2. **The batch-1 figures stay on the median, and should not be tidied to match.** That is where contamination actually
   bites: CatBoost at batch 1 has skew +17.19, a largest observation 19 times the median, and a mean that moves 5.65%
   when one observation is removed -- its t-interval is +-11.13%, which is meaningless for a measurement whose true
   spread is a fraction of a percent. `RESULTS.md` already quotes these as medians. Propagating the mean there for
   consistency's sake would be the one place the choice does damage.

3. **The training interval rests on five points and no statistic repairs that.** At n = 5 neither a t-interval on the
   mean nor a bootstrap interval on the median has trustworthy coverage on skewed data; the bootstrap median interval
   for crisprHAL 2 comes out [1041.0, 1111.8], asymmetric and coarse because the median of five resampled points takes
   only a handful of values. The fix is more fits, not another estimator. Until there are more, n should be stated
   beside the column and the interval read as indicative. Two more crisprHAL 2 fits are about 35 minutes.

**Where the conventions sit side by side, deliberately.** `report_checks_R6`'s older pins, `paper_numbers_D`'s `[D15]`
block and `RESULTS.md` are all on medians, which is correct for documenting the files; Table 12's own cells are pinned
in a separate marked block of `report_checks_R6` (23 checks, 0 mismatches). Both are kept and labelled. If the table is
ever moved back to medians, that block is what goes, not the ones above it.

### 54. Read of 22 December: both tabs after the Table 12 rewrite

Checked mechanically first: **no superseded number survives in either tab** -- no 4.231, 0.689, 1.3772, 1037.3, 10.23,
"6% larger", "41 times", "13 to 21", or a bare 9.9. Report 5,092 words and 12 tables (1-12, contiguous), appendix 4,791
words and 23 tables, 8 marks and 2 pending rewrites in the report, 2 marks in the appendix. The counts are every
whitespace-separated token of the tab, table cells included; prose alone is 4,537 and 3,736 (EXTENSION_LOG.md section 162). Two things that looked like
missing symbols are not: the report's `coefficient ()` and the appendix's `9224+24=152` and similar hold **rendered
equation objects** (14 in the report, 72 in the appendix), so the glyphs are present in the document and only absent
from a text extraction. Not defects; recorded so the next reader does not re-raise them.

**54a. The note under Table 12 describes a row the table no longer has.** It reads "FACER is observed to have a
significantly faster fitting and inference than crisprHAL 2 under tested conditions, while **the frozen baseline** also
occupied a smaller storage size." That is true of FACER *default*, whose artifact is 0.68 MB against crisprHAL 2's
9.63 MB -- but Table 12 has no default row, and the only FACER storage cell in it reads 10.45 MB, which is *larger*.
Read against the table as printed, the sentence is false, and it contradicts the Discussion's "its model file is 8.5%
larger" three paragraphs later. **Suggested:** drop the storage clause, or say the tuned model's file is larger while
the unsearched one was smaller and name where that figure now lives. Marked, not fixed: it is a sentence. The word
"significantly" is also doing statistical work the paper does not support with a test.

**Done (22 December)** (the user: "delete all references to the frozen baseline, or update them to compare against the
published facer model instead"). The storage clause is **deleted**; updating it would only have restated what the
Discussion already says correctly three paragraphs later. The sentence now ends "...than crisprHAL 2 under tested
conditions." **"significantly" is untouched and still unsupported** -- no test is reported anywhere for it, and it is a
word the authors should either drop or back.

**54b. The same substitution is in the Discussion.** "♄ Despite extended genomic input, **the frozen FACER** achieved
42 times faster model fitting and 13 to 19 times faster end-to-end inference ... while its model file is 8.5% larger
(10.45 MB...)." All three figures are the **tuned** model's -- 1063.5 / 25.3 = 42, and 10.45 MB is `facer.ubj`. Against
the unsearched model the fitting ratio would be 82x and the file would be smaller. So the subject names one model and
every number describes another. **Suggested:** "tuned FACER". Marked, not fixed.

**Done (22 December): "the tuned FACER".** One word, and the sentence's three figures now match their subject.

**And one more reference the earlier read missed.** The Table 11 paragraph said "Both the default and tuned FACER
outperformed crisprHAL 2 and BoostMEC across all 15 validation folds (rho 0.7074 +- 0.0088 and 0.7236 +- 0.0079 ...)",
citing a model Table 11 no longer lists and a figure that appears in no table of the main text. It now reads "Tuned
FACER outperformed ... (rho 0.7236 +- 0.0079 ...)", which is exactly Table 11's own row. The edit is subtractive -- the
default arm removed, the authors' own words kept -- so it carries no marker.

**Deliberately left, with reasons.**
  * **"tuning improved Spearman's rho from 0.7073 to 0.7215"** (CONFIRM genes) keeps the unsearched figure, because a
    before-and-after of tuning is meaningless without it. This is not a comparison *against* a baseline arm; it is the
    measurement of what tuning bought. Already carries a mark.
  * **The 0.7074 in Tables 3 and 4 stays.** It is the ablation rho for baseline + Family A, which happens to equal the
    default model's score because they are the same configuration -- Methodology fixes that configuration for every
    feature-family investigation, which is the right design: you do not re-tune per ablation. Removing it would delete
    the ablation result, not a stale reference.
  * **Appendix:** no occurrence of "frozen" and no occurrence of 0.7074 anywhere in it; its one "default" is
    D.1's `node_size` default, unrelated.

**54c. Appendix D.2 states the wrong statistic for the whole column.** "Inference time is the median of 60 timed repeats
at the same batch of 100." Table 12 prints the **mean** with a 95% interval as of 22 December. The repeat count is right
now and was not before -- crisprHAL 2 had 40 until the re-run of 22 December. **Suggested:** "the mean of 60 timed
repeats, with a 95% confidence interval". This is the only place in either tab that states the convention at all, which
makes it the highest-value sentence to correct. Marked rather than fixed because it is a sentence, though the
substitution is one word.

**54d. The GPU row's two measured cells have no stated source.** Appendix G names
`cost_repeats_inference.csv`, `cost_repeats_fit.csv`, `model_size.csv` and `cost_coldstart_purged.csv` for Table 12, and
D.2 names `cost_gpu_coldstart.csv`. But the GPU row's 1.0650 ms and 328.6 s come from **`cost_gpu.csv`**, which is named
nowhere in either tab. **Done, 22 December, on instruction:** `cost_gpu.csv` is now on D.2's `File:` line beside
`cost_gpu_coldstart.csv`, and both cells were recomputed from it first -- 1.0650 ms is the mean of `score`, T4,
`raw contexts on host`, batch 100, n = 60, and 328.6 s the mean of `fit`, T4, `synthetic contexts`, n = 3
(EXTENSION_LOG.md section 162). **Still for the authors:** the GPU fit rests on n = 3 against n = 5 for every other
training cell, and dates from 1 December rather than the 19/22 December sessions.

**54e. Numbering gaps, in the appendix only.** The supplementary tables run **S2-S10 and S12-S24: S1 and S11 are
absent**, and one appendix table has no caption at all -- the descriptor table in A.3, which is almost certainly the
orphaned S1. Separately, **section A has no A.1 and section E has no E.1**, while Appendix G cites "(D.1, E.1)" and the
main text says of the other families that "the rest are detailed in Appendix E", pointing at a section whose first
subsection does not exist. (Appendix C is absent by intent, its content having moved into B.) **Not renumbered from
this side:** the S-tables were already renumbered once this week and another session is editing the same tabs, so a
second pass risks a collision; and giving the uncaptioned table a caption is writing a sentence. **Suggested:** caption
the A.3 table as S1, close the S11 gap, and either restore A.1 and E.1 or repoint the two references.

**54f. Nine headings run into the text that follows them**, with no break: F.4, F.5.1, F.5.2, F.5.3, F.6.1, F.6.2,
F.6.3, G and H -- "H: FiguresFig. 1: Illustration of workflow...", "G: Source files for the main tablesTable 1, the
reconstruction counts...". Formatting, not content, and trivially fixable, but it reads as unfinished.

**54g. Still open from earlier reads.** Table 7 no longer has a "performance retained (%)" column, yet two sentences
still speak of it -- "A high percentage of predictive performance was retained across bacterial systems" and "retaining
85.0% [84.7, 85.2] of the locally trained correlation". The 85.0% is at least recomputable from the columns that remain
(0.6664 / 0.7843 = 84.97%), so the number is sound; the first sentence has nothing in the table to point at. And
Table 12's caption remains the bare "Comparisons of computational efficiency of sgRNA activity predictors", which is
entry 53's first condition and now the most load-bearing omission in the paper.


### 55. Appendix E.1 is restored as the published-matrix ablation (23 December; the user: "wait, what used to be in E1 was never in the report? oh dear, then we should put it back. undo the renumbering, and write a new E1 which is the ablations on published matrix")

**What happened.** Earlier in the day E.2 to E.6 were pulled down to E.1 to E.5 to close the gap left by the missing
E.1, and the two references reading "(D.1, E.1)" and "ablation_paper_folds_summary.csv (E.1)" moved with them. That
closed the gap at the cost of pointing Table 10, which is the **published** matrix, at a section about the **curated**
cohort. The renumbering is undone: E.2 to E.6 carry their old numbers again, the `ablation_paper_folds_summary.csv`
reference reads E.2, and "(D.1, E.1)" now resolves to a section about the matrix Table 10 actually uses.

**What the new E.1 holds.** Table S10, eight rows: the six families added one at a time to the 6,232-column published
matrix on Noshay et al.'s own protocol of random-row five-fold CV over five seeds.

<!-- quoted:begin -->
| Family | ncols | rho | d-rho [95% CI] |
| --- | --- | --- | --- |
| Baseline (6,232 published columns) | 6232 | 0.5273 | 0 |
| Baseline + A | 6580 | 0.6068 | +0.0795 [+0.0742, +0.0848] |
| Baseline + B | 6242 | 0.5347 | +0.0074 [+0.0058, +0.0091] |
| Baseline + C | 6241 | 0.5347 | +0.0074 [+0.0060, +0.0089] |
| Baseline + D | 6262 | 0.5474 | +0.0201 [+0.0174, +0.0229] |
| Baseline + F | 6249 | 0.5307 | +0.0034 [+0.0016, +0.0053] |
| Baseline + H | 6245 | 0.5276 | +0.0003 [-0.0011, +0.0018] |
<!-- quoted:end -->

*(Wrapped in the quotation markers from the other session, 23 December: the table is a copy of what the Doc now shows, so
the derivative check was asking its six interval ends to resolve to a project document and failing on all six. Every row was
recomputed first and every one is right -- `ablation_main.csv` for the rho and d-rho, the paired t over the 25 fold
differences of `folds_main.csv` for the intervals, and H positive in 14 of 25. Nothing in the table was changed.)*

**Nothing was re-run and nothing moved.** Every rho and every delta reproduces `results/ablation_main.csv` to within
5e-7, and the intervals are the paired t over the 25 fold differences in `results/folds_main.csv` -- the same file and
the same convention section 157 used when E.1 last carried intervals, so the restored table is the one that was there.
Family A's +0.0795 is the "+0.080" that Table 10's own text already quotes.

**Two things worth the authors' eyes.** Family H's interval **includes zero** (+0.0003 [-0.0011, +0.0018], positive in
14 of 25 folds). That is the honest reading and it agrees with E.2, where H is -0.0003 and positive in 7 of 15. And the
three sentences of prose carry the written-in marker: they say what the table is, that A is the largest increment here
too and H the one interval spanning zero, and that permuting Family A across guides takes its increment from +0.0795 to
-0.0009, which is the negative control. **Never fix the wording ones** -- those three want rewriting in the authors'
voice, after which the markers come out.

**One cosmetic thing that could not be done.** A blank line sits between the Table S10 caption and its table, which the
other sections do not have. The Docs API refuses to delete a paragraph mark directly before a table, so it wants one
backspace in the editor.

### 56. Table 12's pre-filter row shows two cells it never measured (one ♄, added 23 December)

<!-- quoted:begin -->
> Tuned FACER, variance pre-filter | 0.0918 [0.0916, 0.0919] | 17.5 [17.3, 17.7] | 10.68 | 1.113 [1.085, 1.140]
<!-- quoted:end -->

**Its training cell and its size cell are its own. Its inference and cold-start cells are the parent model's**, copied from
the `FACER (tuned)` row -- `cost_repeats_inference.csv` and `cost_coldstart_purged.csv` hold no row for this configuration at
all, because `--prefilter` is a fit-only flag. The caption says "Timing measurements are reported as mean with 95% confidence
intervals", so those two cells assert repeats that were never run on this model.

**The cold-start cell is the arguable one and it is already quantified.** Its artifact is 0.140 MB larger than the one whose
cold start was timed, and loading that much more costs less than a twentieth of the run-to-run spread, which `report_checks_R6`
pins. So the number is defensible; what is missing is anywhere in the paper saying it was borrowed.

**The inference cell has no such argument.** The pre-filter changes which columns the ranker keeps, and the two models are not
the same object: 118,916 leaves against the parent's 113,540, 4.7% more. Scoring cost need not be identical, and it was not
measured.

**Suggested:** either "—" in both cells, as the `crisprHAL 2 (GPU)` row already does for cold start, or a caption clause saying
the two are the parent model's. **Fixed already:** the training interval read [17.4, 17.7] against a computed [17.3475,
17.7317] -- 17.3475 rounded twice, through 17.35 -- and now reads [17.3, 17.7]. Every interval in the table is pinned as of
23 December, ends included, not just the means.

### 57. Table 10's three rows are not measured on one support (one ♄, added 23 December)

<!-- quoted:begin -->
> Iterative random forest (iRF) | Original published features | 0.4814
> XGBoost | Original published features | 0.5273
> XGBoost + Family A | Published features augmented with Family A | 0.6068
<!-- quoted:end -->

**The iRF row is five folds of seed 41; the two XGBoost rows are five seeds by five folds.** Each cell quotes its own file
correctly -- `noshay_original.csv` has only seed 41, which is what their driver's example runs -- but the column header reads
"Mean Spearman's ρ" for all three, and the text below subtracts across them: "+0.045" for the pipeline and "+0.080" for
Family A.

**Paired on the five folds all three share, the conclusion holds and gains intervals** (same matrix, same splits, same seed):

| comparison | paired Δρ [95% CI] | folds |
|---|---|---|
| XGBoost over iRF (model class) | **+0.0470** [+0.0322, +0.0618] | 5 of 5 |
| Family A over the published features | **+0.0774** [+0.0609, +0.0939] | 5 of 5 |
| both together | **+0.1244** [+0.1171, +0.1317] | 5 of 5 |

So the sentence's ordering is right -- Family A is worth more than the change of pipeline -- and the two intervals barely
overlap, which is a stronger statement than the two bare differences.

**Suggested:** quote the paired figures, which are like for like and carry intervals, or say in the caption that the iRF row
is a single seed. Changing the two XGBoost cells to their seed-41 values (0.5289 and 0.6063) would make the table internally
consistent but would disagree with Table S10, which quotes the 25-fold 0.5273 and 0.6068 for the same arms; that is the worse
fix. All figures audited in `report_checks_R6`.


### 58. One figure in entry 56 compares unlike objects (23 December)

Entry 56 calls the pre-filter's artifact "0.140 MB larger than the one whose cold start was timed" -- 10.59 against
Table 12's 10.45. Those two are not the same kind of object. **10.45 is the released `models/facer.ubj`, fitted on all
33,567 guides.** **10.59 is a fold fit on 26,853**, out of `model_size.csv`, as is every other tree-model size cell in
the table. Like for like the pair is **10.23 against 10.59**, FACER tuned's own fold fit being 10,229,364 bytes, so the
difference between the two configurations is 0.37 MB and not 0.14.

This does not overturn entry 56. A third of a megabyte more to read still costs far less than the run-to-run spread, so
the borrowed cold-start cell stays defensible on the same reasoning, with more room to spare than the entry claims. What
it does touch is the storage column itself: read down that column the pre-filter looks 0.14 MB larger than the full
model, while the measured difference between comparable fits is nearly three times that, and no released pre-filter
artifact was ever built. -> say which storage figures are fold fits, or print FACER tuned's fold fit beside its release.


### 59. The retrained BoostMEC row is measured and unused, and the afternoon's "slower" reading was load (23 December, 21:25)

**Table 12 verifies whole against the minted artefacts.** Every storage cell is now the byte count of a file in
`models/`: `facer.ubj` 10,454,987 (10.45), `lgb045x.txt` 6,349,426 (6.35), `cat167x.cbm` 1,448,168 (1.45),
`d099x-pf2000.ubj` 10,683,739 (10.68). The discussion's three ratios hold on the re-timed cells: fitting
1063.5 / 25.3 = 42.1 for "42 times", storage 10.4550 / 9.6333 = 8.5%, and the inference span across batches is
12.7 to 19.4, which is the printed "13 to 19". Every timing in the table was taken at a load average between 1.50
and 2.44.

**What is left undone is a row that has already been paid for.** `BoostMEC (retrained)` has every cell it needs on
disk and appears in none of them:

| cell | measured | where |
|---|---|---|
| Inference, batch 100 | 3.0465 [3.0412, 3.0519] ms/guide, n = 60, load 2.44 | `cost_repeats_inference.csv` |
| Training, their own rule | 29.2 [27.7, 30.8] s, n = 5 | `cost_repeats_fit.csv`, "with its tree count" |
| Storage | 7,614,933 B = 7.61 MB, 919 trees, 88,570 leaves | `model_size.csv` |
| Cold start, purged | 1.110 [1.099, 1.120] s, n = 20 | `cost_coldstart_purged.csv` |

Table 12 still prints the released model in that row -- 3.1422, 13.0, 11.46, 1.445 -- which is what its ♄ marks. The
retrained model is the one Table 11 scores at rho 0.6201, so putting it in the cost table is what pairs the two tables
on one object.

**The reading that the refit scores slower is withdrawn.** Measured at load 2.44 it is **3.0465** against the released
model's 3.1422, about 3% faster, which is the direction a third fewer leaves predicts. The afternoon's figure of
3.6174 came out of a run whose load average was 11.80 after `settle` had waited its full 900 s; its own fingerprint
said so, skew +1.64 with one repetition at twice the median. The explanation floated for it -- that LightGBM's native
categorical splits cost more to evaluate than the released model's integer-coded columns -- is **not needed and not
supported**, and should not be carried into the paper. The purged cold start agrees: 1.110 against 1.445, faster, as
a model with fewer leaves and no `rules.rds` to read should be.

**One mix survives the framework, one row over.** That artefact is a fold fit on 26,853 guides, while `lgb045x`,
`cat167x` and `d099x-pf2000` are minted on all 33,567. So swapping the row in as it stands reopens, for BoostMEC
alone, exactly the inconsistency minting closed for everything else. Either mint it on the full cohort like the
others, or state in the note that this one row is a fold fit and why.

**Still open and unchanged:** the note under Table 12 gives no n for any column and does not say the page cache was
dropped before each cold-start repetition, which is the second of the report's two remaining ♄.
