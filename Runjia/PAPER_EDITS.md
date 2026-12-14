# Edits the paper needs

The live paper is two tabs of the shared Doc, **Actual Report (Uncut)** and **Appendix**. This file lists what is still
outstanding in them and nothing else. What has already been changed, and when, is in `EXTENSION_LOG.md` sections 70 and 72 to
105. An entry that closes keeps its number and the figures it rested on in the table at the end, because `EXTENSION_LOG.md`,
`PROGRESS_REPORT.md` and `sgrna/paper/paper_marks.py` all cite entries by number.

Two markers are used in the Doc, and nothing else is ever written there from this side:

* **♄** -- the sentence is wrong or questionable. The reason, the number that settles it and a suggested wording are below.
* **🜸** -- the words were written from this side, not by a person, so they have to be rewritten in the authors' own voice; the
  measurement each one states has been recomputed from its stored file and can stay.

**Wording is never fixed from this side** (the user, 7 December: "never fix the wording ones, only mark them out. the report needs
to be human written"). Numbers, cells, rows and columns are corrected in the Doc when asked for; prose is marked and left for a
person. A mark comes off only when the sentence it sits on has been corrected on instruction.

Counted on 14 December: **twelve ♄**, five in the report tab and seven in the appendix, and **no 🜸**. The teammate edits
the Doc between sessions, so re-read both tabs before relying on an entry: one whose sentence no longer carries ♄ is done.

Every number here is recomputed from its stored file by `paper_marks.py`, and the audit requires each to appear in
`PROGRESS_REPORT.md`, `results/RESULTS.md`, `EXTENSION_LOG.md` or `README.md`. What the paper itself says sits between `quoted`
comments and is exempt from both rules: a number the paper got wrong can satisfy neither.

## ♄ — the twelve marks that remain

### Part 1, entry 1 — Table 12's first row, and the sentence under the table (two marks)

<!-- quoted:begin -->
> Untuned FACER
<!-- quoted:end -->

Table 12's row said *Default FACER* until 12 December, when the user asked for it to match Table 11; the cell now reads *Untuned
FACER* and keeps its ♄, because the objection is the same for either word. These settings are not the library's defaults: 400
trees, depth 4, learning rate 0.05 and 300 columns were settled by one-knob sweeps before the 11 October freeze, where XGBoost's
own defaults are 100 trees, depth 6 and learning rate 0.3 -- so *Default* overstated it and *Untuned* still does, the sweeps
being tuning. The project calls this configuration the frozen baseline for that reason. The released files are `facer` (tuned)
and `facer_default` (the baseline), so the label does name a file; Tables 11 and 12 are otherwise right, because their rows are
configurations and a shipped file carries no held-out number. The sentence under Table 12 was changed to *Untuned FACER* in the
same session, so the row and its sentence agree again; both keep their mark, because agreeing on an inaccurate word settles
nothing.

**Suggested:** *FACER (pre-tuning baseline)* in Tables 11 and 12, and one clause in the Methods saying the baseline is the
configuration this work froze on 11 October rather than library defaults.

### Part 1, entry 4 — Appendix F.5.1: a CRISPRi result stated as an *E. coli* result

<!-- quoted:begin -->
> Family A was revealed to mainly be a proxy for coding-strand / purine context for E. coli, and hence we wanted to test if this is
> the same for human.
<!-- quoted:end -->

That belongs to the CRISPRi screens, where one binary strand column beats the whole 348-column family inside essential genes
(0.6621 against 0.5265 under 100 kb blocks). On the cutting screen, which is this paper's dataset, the purine fraction adds
nothing at any of 14 windows -- which is what the paper's own Table 5 now says, so as written the sentence contradicts it.

**Suggested:** name the screen ("in the CRISPRi screens Family A behaves largely as a proxy for the targeted strand, so we checked
whether the human arm behaves the same way"), or drop the *E. coli* clause.

### Part 2, entry 11 — Discussion: a cross-kingdom comparison the data cannot resolve

<!-- quoted:begin -->
> Family A's relatively better transfer performance suggests that certain contextual relationships may be more conserved than
> guide-derived relationships, but the low absolute correlations indicate that these relationships are insufficient for reliable
> cross-kingdom prediction.
<!-- quoted:end -->

The second half is the honest one. "Relatively better" compares Table 9's Family A rows, which are single fits with no interval,
against a baseline row whose human → *E. coli* interval runs from −0.016 to +0.001 and therefore contains zero: an arm that cannot
be separated from no transfer at all is not a baseline a difference can be measured against.

**Suggested:** make the comparison explicitly unresolved, or drop the first clause and keep the conclusion.

### Part 2, entry 12 — Appendix E.4: the sentence describes the other control

<!-- quoted:begin -->
> Family A was rebuilt at a genomic coordinate shifted by [equation] bp from the true cut site.
<!-- quoted:end -->

Table S15 under it is not a rebuild: that arm re-pairs the *stored* family A rows to a circularly shifted position, which is why
its smallest offset is 1 kb and it has no row below that. The rebuild-from-genome arm is the main text's Table 4. The offset itself is
there, in an equation element, so only the description is wrong.

**Suggested:** "Each guide was given the Family A row of a position shifted 1 kb or more along the chromosome, so that the column
distributions and the autocorrelation are preserved and only the correspondence to the guide is broken."

### Part 2, entry 14 — Appendix E.6: correct, and unreferenced

<!-- quoted:begin -->
> Table S17. Controls
<!-- quoted:end -->

Every number checks out against the teammates' files. Two things remain. The main text never mentions TSS orientation, recA, the
replichores or mappability, so five controls sit in the appendix with nothing pointing at them; and the two TSS rows belong
together, because the table already gives

<!-- quoted:begin -->
> TSS orientation: Δ = +0.0507, [0.0202, 0.0822]; P(Δ≤0) = 0 — TSS matched: Δ = +0.0247, [-0.0027, 0.0531]; one-sided P = 0.0405
<!-- quoted:end -->

so the matched version's interval contains zero while the unmatched one's does not.

**Suggested:** one sentence in the Results pointing at the table, and quote both TSS rows wherever the direction result is used.

### Part 2, entry 15 — Results: the 412-column claim, quoted without its interval (marked 7 December, on request)

<!-- quoted:begin -->
> Reducing the published feature representation from 6,232 to 412 candidate features ... resulted in a negligible difference in
> predictive performance of Δρ = 0.00003 under an identical 300-feature selection.
<!-- quoted:end -->

The figure is right. Two things are missing. The difference of 0.00003 carries a paired interval of [−0.0029, +0.0030], and
without it "negligible" is an assertion rather than a result; and it is a result about the published matrix under a 300-column
budget, which does not carry to the curated cohort -- on 4,000 training rows of the same folds the 412 columns are *ahead* by
+0.0076 [+0.0052, +0.0099].

**Suggested:** quote the interval with the difference, and say which matrix and which column budget the comparison was run under.

### Part 2, entry 16 — Appendix F.3: a bootstrap interval that is in no file (new, 8 December)

<!-- quoted:begin -->
> Bootstrap CI (shared-column transfer, 17,421 human guides, 2,000 resamples): E. coli → Human: −0.048 with CI [−0.062, −0.033]
> Human → E. coli: −0.056 with CI [−0.073, −0.038]
<!-- quoted:end -->

The run this describes is `kingdom_transfer_boot.csv`, and it does not say this. At the champion's settings it gives *E. coli* →
human −0.046 [−0.061, −0.031] and human → *E. coli* −0.016 [−0.032, +0.001]; no arm of the file, under either setting, is as
negative as the appendix's second figure, and the human → *E. coli* interval contains zero where the appendix has it excluding
zero by a wide margin. Both committed versions of the file, 16 October and 23 November, hold the same four arms, so the sentence is
not quoting an earlier version of it either. The conclusion is unaffected -- no transfer, in either direction -- but this is the
project's only significance claim about the cross-kingdom result, and as printed one half of it is wrong.

**Suggested:** the pair above, which is what `PROGRESS_REPORT.md` quotes and what Table 9's first row now carries, with "champion
settings both sides" and the fact that the human → *E. coli* interval includes zero.

### Part 2, entry 17 — Appendix F.3: the provenance row for Table 9 (new, 8 December)

<!-- quoted:begin -->
> Aligned-flank transfer file (used in Table 9 of report) | -0.0489 | family_a_kingdom_transfer.csv
<!-- quoted:end -->

True until 8 December, when Table 9's first row was replaced, on request, by the bootstrapped pair from
`kingdom_transfer_boot.csv` so that the row could carry an interval at all (see below). That row now reads −0.046 [−0.061, −0.031]
and −0.016 [−0.032, +0.001], and this cell names the wrong file for it. The aligned-flank file is still where Table 9's three
Family A rows come from.

**Suggested:** keep the row and say it is the first row's earlier figure, or point it at the Family A rows, which are the ones it
still describes.

### Part 2, entry 18 — Table 5's caption against its purine and amino rows (new, 8 December)

<!-- quoted:begin -->
> Table 5: Predictive value of flanking sequence composition (95% confidence intervals reported)
<!-- quoted:end -->

The GC and four-base rows do carry 95% intervals. The purine and amino rows do not: their cells

<!-- quoted:begin -->
> 0 [−0.0006, +0.0002)   0 [−0.0006, +0.0006)
<!-- quoted:end -->

give the **span of the fourteen window estimates** of each family, smallest to largest, which is why they are so much narrower
than the intervals two rows up. Each of those 28 arms has its own 95% interval and every one of them contains zero
(`flank_scale_summary.csv`, partition arms, three seeds); the widest single arm is purine at 400 nt, −0.0006 [−0.0017, +0.0004].
The two cells said "all arms −0.0006 to +0.0002" before they were put into brackets, and it is the bracket shape plus the new
caption that makes them read as intervals.

**Suggested:** say in the caption which column carries the intervals ("95% confidence intervals where a window length was
selected; the purine and amino rows give the span of the fourteen window estimates"), or put the two cells back into words.

### Part 2, entry 19 — Appendix, first line: the repository the paper sends readers to (new, 9 December)

<!-- quoted:begin -->
> Repo: https://github.com/mqj95962-max/RSI09-CRISPR
<!-- quoted:end -->

That repository exists and is public, and it holds **two things**: `FINAL_baseline_ecoli_sgRNA_model_5seeds.py` and a `Jacky/`
folder. It has **no `Runjia/` folder at all**, and it was last pushed to on 22 November. So every file the appendix cites -- the
`File:` and `Files:` lines of E.1 to F.6, and its own closing sentence, "Files are in `Runjia/results/` of the shared repository"
-- points into a tree that is not there, and the code the "Codes used" lines name is not there either.

The shared repository the appendix means is **`https://github.com/smal-boi/RSI-Crispr`** (public, pushed to on 9 December). It is
where `Runjia/` lives, where every cited file sits under `Runjia/results/`, and where `Runjia/results/INDEX.md` lists all 459 of
them with the module that writes each one and whether a claim, the audit or neither reads it. Jacky's folders, which the closing
sentence also points to, are in the same repository.

**Suggested:** replace the URL with the shared repository's, and, if the intention was to publish a smaller tree for readers, say
which repository holds the code and which holds the files.

### Part 2, entry 23 — Appendix B.9: family I's column count does not follow from its own factors (new, 14 December)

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

## Table 9 — the three rows that still carry no interval

The first row is bootstrapped; rows 2 to 4 are single fits, and the fork cannot give them an interval. The bootstrap resamples the
test rows of a transfer the fork runs itself, on the 6,216 columns the two published matrices share -- and on the human side those
shared columns carry no family A, which is why that arm is the only one the fork can resample. The three Family A rows come from
the teammate's aligned-flank run, which builds family A on both sides and stores one ρ per arm rather than per-guide predictions,
so there is nothing to resample without re-running their pipeline.

**Either** re-run that pipeline with a test-row bootstrap and fill all four rows, **or** leave the three rows as point estimates
and say so in the caption.

*Checked again on 9 December,* when the teammate published six uncertainty sidecars for the human work (fold SD and SE for the
human ladder, Fisher intervals for the transfer autopsy and its GC deciles, a turning-point interval for the GC shape). **None of
them covers these rows.** `family_a_kingdom_transfer.csv`, the aligned-flank run Table 9's three Family A rows come from, is
unchanged: four arms, five columns, one ρ per direction and no interval of any kind. The blocker is where it was.

As it stands the caption says neither. Table 5's new parenthetical cannot simply be copied across: in Table 9 only the first row
carries intervals, so "(95% confidence intervals reported)" there would claim three rows have what they do not. What the caption
needs, in the authors' words, is that the first row's interval is a 95% percentile interval over 2,000 resamples of the test rows
and that the Family A rows are single fits.

## Two bootstrapped pairs for Table 9's first row, and they disagree (new, 9 December)

Table 9's first row carries the fork's bootstrap of the shared-column transfer, put there on 8 December (entry 17). On 9 December
the teammate published a **second** bootstrap of the same two transfers -- same 6,216 shared columns, same row counts, also 2,000
resamples -- in `Jacky/human-boundary/results/cross_kingdom_bootstrap.json`, and their `README.md` states it as item B1, DONE.
The two agree in one direction and not in the other:

| direction | the fork (`kingdom_transfer_boot.csv`, champion settings) | the teammate (`cross_kingdom_bootstrap.json`) | their aligned-flank run (`family_a_kingdom_transfer.csv`, base arm) |
|---|---|---|---|
| *E. coli* → human | **−0.0465** [−0.0612, −0.0311] | **−0.0479** [−0.0625, −0.0326] | −0.0489 (no interval) |
| human → *E. coli* | **−0.0157** [−0.0323, **+0.0009**] | **−0.0555** [−0.0730, **−0.0380**] | −0.0101 (no interval) |

*E. coli* → human agrees to **0.0014** and both intervals exclude zero. human → *E. coli* differs by **0.0398**, and that is the
direction the paper's reading rests on: the fork's interval **reaches above zero**, the teammate's **excludes zero**. One says the
reverse transfer cannot be distinguished from no relationship; the other says it is reliably negative. Entry 11's defect -- a
cross-kingdom comparison stated more strongly than the data allow -- is argued from the fork's pair.

Two things narrow it. Their own aligned-flank base arm gives **−0.0101** for the same direction, which is **nearer the fork's
figure than their own bootstrap is**, so their two files disagree with each other as well. And the script that writes
`cross_kingdom_bootstrap.json` **is not in the shared repository** -- the file is named only by their documents and other result
files -- so what it fitted cannot be read off the tree.

**Nothing is marked in the Doc for this.** The cell is a correct quotation of the file it names, the row was put there on
instruction the day before, and which of two teammates' runs the paper should quote is not a wording defect: it is a question for
the authors, and the answer needs the protocol behind the teammate's file. **Suggested:** ask which fit produced it before Table 9
is finalised; if it is the champion settings on the same rows, one of the two runs has a bug, and if it is a different fit, the
table should say which configuration each row is.

All ten figures above are pinned by `paper_marks.py` and recomputed on every audit, so the disagreement cannot drift unnoticed;
they skip when the teammates' clone is absent.

## Not marked in the Doc, and why

**Two more typos, listed for the same reason.** Appendix D.5's second table gives the partial-least-squares row as **PLSt**,
where the class is `pls` in `curated_models_protocol.csv` and PLS everywhere else. Appendix A.2 names the lookup table
`Qct_lookup_tables.json`; the file is `qct_lookup_tables.json`, lower case, in both `models/resources/` and `sgrna/build/`. Neither
is a wrong claim, and the code-file check behind entry 19 covers only the `.py` names, so neither would be caught by it.

**Three captions sit below their tables and twenty-two above.** Tables S1, S10 and S11 are under theirs; every other caption in
the appendix is over its table, which is also where a caption goes in the convention the numbering now follows. Moving a paragraph
is not a replacement, so the three are listed rather than moved.

**The appendix's reference list sits in the middle of it,** between section C and section D, while D, F and the rest cite works in
it -- Browne et al. (2026) in D.2, Zarate et al. (2022) in D.3, UCSC in F.1, ENCODE in F.5.2. Nothing is missing from the list;
it is where it sits that reads oddly.

**Appendix D.5 and F.5.3 name no file,** where D.1 to D.3 and every other subsection of E and F name theirs. D.5's two tables come
from `lgb_vs_xgb_confirm.csv`, `vs_crisprhal_espcas9.csv` and `curated_models_protocol.csv`, all three in `results/` and all pinned
here, so that gap is one line away from closing. Table S24's four rows are harder: none of them is in any file of
`Runjia/results/`, which was checked value by value, so a reader has nothing to go on but the appendix's closing sentence about the
teammate's folders.

**One figure is listed and none is cited.** The appendix's last section offers *Fig. 1: Illustration of workflow for development of
FACER*; the report tab contains no "Fig." or "Figure" anywhere, so nothing in the text points at it.

**crisprHAL 2's reproduction is quoted a digit short.** Appendix D.2 says the recreation reaches ρ 0.694 "against their published
0.695", which reads as a gap of 0.001. The measured value is **0.6945**, which `PROGRESS_REPORT.md` quotes to four places and
which the project's own sentence calls an exact reproduction of the published figure. The conclusion that follows it, "thus the
recreation is faithful", is right either way.

**Table S12 lists six families where Table S13 lists eleven,** and a reader cannot tell "not run" from "left out". The table is
faithful to its file: `ablation_main.csv` holds exactly A, B, C, D, F and H plus their permuted controls, so E, G, I, J and K were
never run on the published matrix. One clause would say so.

**Not marked, and why.** `a_flank_fast.pyw` in appendix A.1's "Codes used" line (A.2's until A.1 was deleted on 13 December,
and the line that absorbed the old A.1's filenames) is a one-character slip for
`sgrna/build/a_flank_fast.py`, the only one of the **26** code files the appendix names that does not resolve: the other 25 all
exist, 23 in the fork and two (`run_human_boundary.py`, `run_human_strand_audit.py`) in `Jacky/human-boundary/scripts/`. A typo in
a file name is not a wrong claim, so it is listed here rather than marked in the Doc. Numbers that replaced numbers in cells that
already existed -- Tables 5, 7 and 9 and Appendix Table S16
-- are measurements put there on instruction, so they carry no authorship and are left unmarked. Whole rows and columns added from
this side are marked at their label or header, which is the only prose in them.

## Three things to decide

The lowest flank-GC decile is computed twice, with different answers. The paper quotes a mean activity of -3.154 and a gap of about
3.16 units, which is `signal_decile.csv` exactly; `PROGRESS_REPORT.md` quotes -3.09 and a gap of 3.10 [-3.37, -2.78] from a second
module. Both are audited against their own file, so neither is stale -- the same quantity comes out slightly differently from two
code paths, and the paper's figure is the one tied to the decile table it describes. Worth deciding which the project quotes, once.

**Section C's table has no caption, and it is the only one in the appendix without one.** The numbering now runs S1 to S25 with no
gap, so a caption added there takes S10 and moves the sixteen after it along by one -- one batch, and the kind of renumbering this
file now records as routine. The caption itself is a sentence, so it is a person's to write.

**Human baseline + A is quoted twice, as 0.4343 and as 0.4310.** F.5.3 measures its four stacks against "baseline + A (0.4343)",
which agrees with Table S18's 0.434 and with F.5.1's +0.0525 over the 0.382 baseline; F.6.1's bacterial-champion column gives the
same arm as 0.4310, on three seeds. The two are probably different protocols rather than a contradiction, but the appendix does not
say so, and the file behind the first of them is not named.

## Closed

An entry leaves the list above when the sentence it is about is corrected or gone. Its checks stay in `paper_marks.py` so its
figures remain audited, and its row here is what those labels refer to.

| Entry | What it was | How it closed |
|---|---|---|
| 2, 3, 5 to 10, 13 | closed on or before 7 December, before this file took its present shape | the ones that rested on figures keep them pinned under labels `[5]` to `[7]`, `[9]`, `[10]` and `[13]`; what changed is in `EXTENSION_LOG.md` |
| 20 | Appendix D.5's closing sentence said a gain-based reading of the model "has not been measured ... and so is not claimed". It had been measured the same day, in `importance_model_pairs_lossless.csv` | corrected on instruction, 11 December. The clause now gives the three libraries agreeing at 0.64 over the pool, 0.62 over blocks and 0.31 column by column, plus a width-matched control that agrees more still. Checks under `[D.5]` |
| 21 | Appendix D.5's "unseen by every draw of every search" was true of crisprHAL 2's eSpCas9 **labels** and false of its **guides**: 6,778 of its 11,898 test guides, 57.0%, are curated-cohort guides that every draw scored under their WT-SpCas9 labels | the sentence is no longer in the appendix. Its conclusion was never in doubt: no protocol leaks across its own split, and the three finalists had near-equal exposure, 202, 200 and 200 draws |
| 22 | Appendix D.5's cost sentence gave CatBoost's three ratios against three different things -- 0.61× from a fold fit of another session, 0.06× from the model-only timer, 0.14× from the tuned model | fixed 13 December by replacing two numbers with the end-to-end harness's, 0.79× and 0.86×, so all three are now CatBoost over the tuned model. The ♄ came off with it. Checks under `[D.5 entry 22]`, which keeps the old 0.06× pinned so the sentence cannot drift back to it |
| D.5's note, its roster and categorical-encoding paragraphs, and the whole of appendix D.6 (four marks) | written from this side on instruction, 10 and 11 December, and marked 🜸 so a person would rewrite them | the teammate rewrote them in their own words and the user removed D.6; no 🜸 remains anywhere in the Doc. Their figures stay pinned under `[D.5]`, `[S10]` and `[S11]` |
| Draft 2's Conclusion: *default FACER*, and a double space in both tabs | the label its own Tables 11 and 12 use, and one space, 13 December. Its cost figures were checked first and were right: 81×, 19× and 92.92% less stored. Checks under `[draft 2]` |
| Appendix A.1 *Extraction of genomic sequence* | deleted into the Methods, 13 December; A.2 to A.4 became A.1 to A.3 and the provenance was folded into the new A.1 |
