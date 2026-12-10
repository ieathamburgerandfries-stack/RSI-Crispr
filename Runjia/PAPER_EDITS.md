# Edits the paper needs

The live paper is two tabs of the shared Doc, **Actual Report (Uncut)** and **Appendix**. This file lists what is still
outstanding in them, and nothing else: the record of what has already been changed, and when, is in `EXTENSION_LOG.md` sections
70 and 72 to 80.

Two markers are used in the Doc, and nothing else is ever written there from this side:

* **♄** -- the sentence is wrong or questionable. The reason, the number that settles it and a suggested wording are below.
* **🜸** -- the words were written from this side, not by a person. The report has to read as human-written, so each of
  these has to be rewritten in the authors' own voice; the measurement each one states has been recomputed from its stored file
  and can stay.

**Wording is never fixed from this side** (the user, 7 December: "never fix the wording ones, only mark them out. the report needs
to be human written"). Numbers, cells, rows and columns have been corrected in the Doc when asked for; prose is marked and left
for a person.

Counted in the Doc at 12:10 on 8 December: **ten ♄**, five in the report tab and five in the appendix, and **no 🜸**. One more
was placed at 12:24 on 9 December, on the appendix's own first line (entry 19), which makes **eleven**: both live tabs were read
again that morning to confirm what the paper carries, and were byte-identical to the 8 December read apart from that mark. The
marker has now done its work twice: the teammate rewrote all thirteen 🜸 passages of 7 December in their own words and took the
marks off, and the one placed on Table 8's caption the next morning is gone too -- deleted rather than rewritten, with an interval
statement of their own put on Table 5's caption instead, which is what entry 18 is about. Entry numbers below are the original
ones, because `EXTENSION_LOG.md`, `PROGRESS_REPORT.md` and `sgrna/paper/paper_marks.py` all cite them; 15 to 18 are new. The
teammate edits the Doc between sessions, so every count here holds for the time it was taken.

Read again at 09:20 on 10 December: still **eleven ♄**, five in the report tab and six in the appendix, and **two 🜸**,
both placed that morning on one insertion made on instruction. A third 🜸 was added to the appendix that evening, also on
instruction, when the out-of-sample test of the same comparison came back; the section below covers all three.

Every number here is recomputed from its stored file by `paper_marks.py`, and the audit requires each to appear in
`PROGRESS_REPORT.md`, `results/RESULTS.md`, `EXTENSION_LOG.md` or `README.md`. What the paper itself says sits between `quoted`
comments and is exempt from both rules: a number the paper got wrong can satisfy neither.

## ♄ — the eleven marks

### Part 1, entry 1 — Table 11's first row, and the sentence under the table (two marks)

<!-- quoted:begin -->
> Default FACER
<!-- quoted:end -->

*Default* reads as "at the library's defaults", and these settings are not: 400 trees, depth 4, learning rate 0.05 and 300 columns
were settled by one-knob sweeps before the 11 October freeze, where XGBoost's own defaults are 100 trees, depth 6 and learning
rate 0.3. The project calls this configuration the frozen baseline for that reason. Table 10's row was renamed *Untuned FACER* in
the Doc and its mark removed, which is wrong the same way. The released files are `facer` (tuned) and `facer_default` (the
baseline), so the label does name a file; Tables 10 and 11 are otherwise right, because their rows are configurations and a
shipped file carries no held-out number.

**Suggested:** *FACER (pre-tuning baseline)* in Tables 10 and 11, and one clause in the Methods saying the baseline is the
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

The second half is the honest one. "Relatively better" compares Table 8's Family A rows, which are single fits with no interval,
against a baseline row whose human → *E. coli* interval runs from −0.016 to +0.001 and therefore contains zero: an arm that cannot
be separated from no transfer at all is not a baseline a difference can be measured against.

**Suggested:** make the comparison explicitly unresolved, or drop the first clause and keep the conclusion.

### Part 2, entry 12 — Appendix E.4: the sentence describes the other control

<!-- quoted:begin -->
> Family A was rebuilt at a genomic coordinate shifted by [equation] bp from the true cut site.
<!-- quoted:end -->

Table 3.3 under it is not a rebuild: that arm re-pairs the *stored* family A rows to a circularly shifted position, which is why
its smallest offset is 1 kb and it has no row below that. The rebuild-from-genome arm is the main text's Table 4. The offset itself is
there, in an equation element, so only the description is wrong.

**Suggested:** "Each guide was given the Family A row of a position shifted 1 kb or more along the chromosome, so that the column
distributions and the autocorrelation are preserved and only the correspondence to the guide is broken."

### Part 2, entry 14 — Appendix E.7: correct, and unreferenced

<!-- quoted:begin -->
> Table 3.6. Controls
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

**Suggested:** the pair above, which is what `PROGRESS_REPORT.md` quotes and what Table 8's first row now carries, with "champion
settings both sides" and the fact that the human → *E. coli* interval includes zero.

### Part 2, entry 17 — Appendix F.3: the provenance row for Table 8 (new, 8 December)

<!-- quoted:begin -->
> Aligned-flank transfer file (used in Table 8 of report) | -0.0489 | family_a_kingdom_transfer.csv
<!-- quoted:end -->

True until 8 December, when Table 8's first row was replaced, on request, by the bootstrapped pair from
`kingdom_transfer_boot.csv` so that the row could carry an interval at all (see below). That row now reads −0.046 [−0.061, −0.031]
and −0.016 [−0.032, +0.001], and this cell names the wrong file for it. The aligned-flank file is still where Table 8's three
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

*Not audited by `paper_marks.py`:* this entry rests on what two GitHub repositories contain, which was checked with the GitHub API
on 9 December. The audit makes no network calls, so the check cannot live there; the local half of it -- that the code names the
appendix gives resolve to files that exist -- is audited, and is what found the `.pyw` below.

## 🜸 — the library note, its table and the nuclease test, written in on 10 December

Three marks, two insertions, all in the appendix. The user asked for the equal-budget result to be stated where the appendix compares
the models -- "keep d099x, but mention in the part of the appendix where the model comparisons are that it ties with other gradient
boosting methods ... just update the numbers to be LightGBM (tuned) against XGBoost (tuned)" -- so the note and the table below were
written into the end of appendix D.4, ahead of the page break that starts section E. Both carry 🜸 because the prose is written
from this side: **the note, the caption and the nuclease paragraph have to be rewritten in the authors' own voice.** The
measurements in the table and in that paragraph are recomputed on every audit and can stay.

<!-- quoted:begin -->
> 🜸 The library is not load-bearing. Searched to equal depth — 200 random draws for LightGBM against XGBoost’s 202, each scored
> on development folds with its best configurations re-scored on three further seeds — LightGBM ties the shipped XGBoost model:
> nominally ahead by 0.0001 over the 15 matched folds, ahead in 8 of them, with a paired p of 0.77, and ahead by 0.0005 on the
> withheld genes, where the bootstrap interval [-0.0009, +0.0021] contains zero. CatBoost, searched to the same depth at 200
> draws, is nominally ahead by 0.0007 over those folds — ahead in 9 of the 15, with a paired p of 0.14 — and ahead by 0.0013 on
> the withheld genes, where the bootstrap interval [-0.0009, +0.0037] also contains zero; at 30 draws it had looked 0.0006
> behind, so that deficit was an artifact of the shorter search. FACER is kept as an XGBoost model because its interpretability, cost and transfer results were all measured
> on that fit, not because the library was found to be better.
>
> 🜸 Table D.1. The three gradient-boosting libraries, each tuned by the same two-stage procedure. Left column, the 15 matched
> gene-grouped folds of Table 10; right column, the genes withheld from hyperparameter selection.
>
> | Model | Mean Spearman’s ρ, 15 matched folds | Mean Spearman’s ρ, withheld genes |
> |---|---|---|
> | XGBoost (tuned, 202 draws) — FACER as shipped | 0.7236 | 0.7215 |
> | LightGBM (tuned, 200 draws) | 0.7237 | 0.7221 |
> | CatBoost (tuned, 200 draws) | 0.7243 | 0.7229 |
>
> 🜸 That lead does not survive a change of nuclease. Trained and scored on crisprHAL 2’s own eSpCas9 split, which no draw of any
> search has seen, the 200-draw CatBoost finalist reaches 0.8081 against the shipped model’s 0.8107 — the ordering reverses by
> 0.0026, about four times the +0.0007 it shows on the E. coli folds its own search was run on. The split does resolve models that
> differ: the frozen baseline scores 0.7842 on it, 0.026 behind the tuned fit. The shipped model is therefore an XGBoost fit on
> evidence here, and not only by inheritance.
<!-- quoted:end -->

*Where each column comes from, and why the note says what it says.* The left column is `lgb_vs_xgb.csv`: five whole-gene folds on
each of seeds 41 to 43, and its XGBoost cell is the figure the report tab already quotes in the paragraph under Table 10, which is
why the caption points there rather than restating the protocol. The right column is `lgb_vs_xgb_confirm.csv`: one fit per seed on
every development row, scored on the genes held out of every search, and its XGBoost cell is that same paragraph's withheld-gene
figure. The draw counts are the distinct draws in `tune_stage1.csv`, `mix_lgb_stage1.csv` and `mix_cat_stage1.csv`, and all three now
have a second stage, so the three rows do claim parity of search effort. The CatBoost row was 30 draws until 10 December; running
it to 200 moved it from 0.7230 / 0.7207 to 0.7243 / 0.7229 and turned a 0.0006 deficit into a 0.0007 lead, which is why the note
now reports what the shorter search had looked like rather than simply stating the depth. The finalist in each row is the draw
with the highest mean ρ across seeds 42 to 44 at its own best tree count: `d099x`, `lgb045x` and `cat167x` (2,400 trees).

*Where the nuclease paragraph's numbers come from.* All four are rows of `vs_crisprhal_espcas9.csv`, written by
`compare/vs_crisprhal.py --condition espcas9`: each arm trains on crisprHAL 2's eSpCas9 training rows with its column selection
fitted inside them, and is scored on their eSpCas9 test file. No draw of any search saw that cohort, which is the whole point of
quoting it. The CatBoost arm was added with the `--arm "CatBoost (cat167x)=cat167x"` flag so that it sits beside the nine-model
blend instead of evicting it; the blend's row reproduced to six decimals in the same run, which is the evidence that adding the arm
disturbed nothing. The reversal is a point estimate: the condition stores each arm's paired interval against crisprHAL 2, not a
paired bootstrap of the two FACER arms against each other.

**Table D.1 is a label, not a number in the appendix's own series.** The appendix numbers its tables by section, and section D has
none, so there is no free number in that series to take. The label was chosen so that it cannot collide with an existing one;
renumbering it belongs with rewriting the passage.

**Not marked, and why.** `a_flank_fast.pyw` in appendix A.2's "Codes used" line is a one-character slip for
`sgrna/build/a_flank_fast.py`, the only one of the **26** code files the appendix names that does not resolve: the other 25 all
exist, 23 in the fork and two (`run_human_boundary.py`, `run_human_strand_audit.py`) in `Jacky/human-boundary/scripts/`. A typo in
a file name is not a wrong claim, so it is listed here rather than marked in the Doc. Numbers that replaced numbers in cells that
already existed -- Tables 5, 6 and 8 and Appendix Table 3.5
-- are measurements put there on instruction, so they carry no authorship and are left unmarked. Whole rows and columns added from
this side are marked at their label or header, which is the only prose in them.

## Table 8 — the three rows that still carry no interval

The first row is bootstrapped; rows 2 to 4 are single fits, and the fork cannot give them an interval. The bootstrap resamples the
test rows of a transfer the fork runs itself, on the 6,216 columns the two published matrices share -- and on the human side those
shared columns carry no family A, which is why that arm is the only one the fork can resample. The three Family A rows come from
the teammate's aligned-flank run, which builds family A on both sides and stores one ρ per arm rather than per-guide predictions,
so there is nothing to resample without re-running their pipeline.

**Either** re-run that pipeline with a test-row bootstrap and fill all four rows, **or** leave the three rows as point estimates
and say so in the caption.

*Checked again on 9 December,* when the teammate published six uncertainty sidecars for the human work (fold SD and SE for the
human ladder, Fisher intervals for the transfer autopsy and its GC deciles, a turning-point interval for the GC shape). **None of
them covers these rows.** `family_a_kingdom_transfer.csv`, the aligned-flank run Table 8's three Family A rows come from, is
unchanged: four arms, five columns, one ρ per direction and no interval of any kind. The blocker is where it was.

As it stands the caption says neither. Table 5's new parenthetical cannot simply be copied across: in Table 8 only the first row
carries intervals, so "(95% confidence intervals reported)" there would claim three rows have what they do not. What the caption
needs, in the authors' words, is that the first row's interval is a 95% percentile interval over 2,000 resamples of the test rows
and that the Family A rows are single fits.

## Two bootstrapped pairs for Table 8's first row, and they disagree (new, 9 December)

Table 8's first row carries the fork's bootstrap of the shared-column transfer, put there on 8 December (entry 17). On 9 December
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
the authors, and the answer needs the protocol behind the teammate's file. **Suggested:** ask which fit produced it before Table 8
is finalised; if it is the champion settings on the same rows, one of the two runs has a bug, and if it is a different fit, the
table should say which configuration each row is.

All ten figures above are pinned by `paper_marks.py` and recomputed on every audit, so the disagreement cannot drift unnoticed;
they skip when the teammates' clone is absent.

## One thing to decide

The lowest flank-GC decile is computed twice, with different answers. The paper quotes a mean activity of -3.154 and a gap of about
3.16 units, which is `signal_decile.csv` exactly; `PROGRESS_REPORT.md` quotes -3.09 and a gap of 3.10 [-3.37, -2.78] from a second
module. Both are audited against their own file, so neither is stale -- the same quantity comes out slightly differently from two
code paths, and the paper's figure is the one tied to the decile table it describes. Worth deciding which the project quotes, once.
