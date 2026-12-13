# Edits the paper needs

The live paper is two tabs of the shared Doc, **Actual Report (Uncut)** and **Appendix**. This file lists what is still
outstanding in them, and nothing else: the record of what has already been changed, and when, is in `EXTENSION_LOG.md` sections
70 and 72 to 80. Since 13 December a third tab is tracked at the end of this file: **Draft 2**, the cut-down draft, which now
carries every change the Actual Report has accumulated and keeps its own Discussion. The Actual Report is deliberately the
superset -- "we have Actual Report to list everything before cutting in the drafts" (the user, 13 December) -- so nothing is
rolled back out of it.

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
instruction, when the out-of-sample test of the same comparison came back.

Read a third time late on 10 December, after the appendix D.5 restructure: **eleven ♄** again, five in the report tab and six in
the appendix, and **one 🜸**. The marker has now done its work a third time -- the teammate rewrote all three passages of that
morning in their own words, took the marks off, and cut the table down to the withheld-genes column -- so the single 🜸 left is
the D.5 note put in that evening, below.

Read a fourth time at 19:30 on 11 December, after appendix D.6 was added: **eleven ♄**, five in the report tab and six in
the appendix, unchanged, and **five 🜸** -- the D.5 note, and the four marks that cover the whole of D.6 (its heading, its
table caption and both of its paragraphs). The user asked for that section to be marked in full, so the caption carries a
mark as well although captions elsewhere do not: the table is this side's work too, and an unmarked caption would read as
the authors'.

Read again at 20:05 on 11 December, after D.5's closing sentence was corrected on instruction: **twelve ♄**, five in the report
tab and seven in the appendix, and **five 🜸**. That twelfth mark is the one case so far where the wording was changed from this
side rather than only marked -- the user asked for the fix and said the appendix will be rewritten later -- so it is recorded
below as done, not as suggested.

Read once more at 21:10 on 11 December, after the leakage check: **thirteen ♄**, five in the report tab and eight in the
appendix, and **six 🜸** -- a mark on D.5's "unseen by every draw of every search", and a sixth 🜸 on the roster paragraph
added to D.5 on instruction. This thirteenth mark is only marked, not fixed: the rule stands unless the fix is asked for.

Read again at 22:35 on 11 December, after the categorical-encoding work: **eleven ♄**, four in the report tab and seven in
the appendix, and **seven 🜸**, all in the appendix. Both counts moved since 21:10 and neither moved from this side: the
teammate has resolved two ♄ between sessions, one in the report tab (five to four) and one in the appendix (eight to
seven). The two they closed are no longer identifiable from this side, because the marker is removed along with the
sentence it sat on, so the entries below are the thirteen as written and two of them are already settled in the live
document. Re-read both tabs before relying on any entry: an entry whose sentence no longer carries ♄ is done. The seventh
🜸 is the paragraph added to D.5 below.

Read again at 09:30 on 13 December, after the cost rows were added: **twelve ♄**, five in the report tab and seven in the
appendix, and **no 🜸**. Both counts moved and only one move was from this side. The 🜸 are all gone: four of the seven went with
appendix D.6, which the user removed, and the teammate rewrote the rest, so the marker has now done its work a fourth time. The
report tab went from four ♄ to five because the sentence under Table 11 was marked when it was changed to match the row (entry 1).
The appendix stayed at seven although a mark was added to D.5's cost sentence this session (entry 22), so one appendix mark was
resolved between sessions; which one is not identifiable from this side, because the marker goes when the sentence does.

Read again at 15:10 on 13 December, after entry 22 was fixed: **eleven ♄**, five in the report tab and **six** in the appendix,
and **no 🜸**. The appendix lost one because entry 22's sentence is now right and its mark was taken off with it, which is the
only mark this side has ever removed. The six that remain are entries 19, 12, 14, 17, 16 and 4, in that order down the tab.

Every number here is recomputed from its stored file by `paper_marks.py`, and the audit requires each to appear in
`PROGRESS_REPORT.md`, `results/RESULTS.md`, `EXTENSION_LOG.md` or `README.md`. What the paper itself says sits between `quoted`
comments and is exempt from both rules: a number the paper got wrong can satisfy neither.

## ♄ — the eleven marks that remain

### Part 1, entry 1 — Table 11's first row, and the sentence under the table (two marks)

<!-- quoted:begin -->
> Untuned FACER
<!-- quoted:end -->

Table 11's row said *Default FACER* until 12 December, when the user asked for it to match Table 10; the cell now reads *Untuned
FACER* and keeps its ♄, because the objection is the same for either word. These settings are not the library's defaults: 400
trees, depth 4, learning rate 0.05 and 300 columns were settled by one-knob sweeps before the 11 October freeze, where XGBoost's
own defaults are 100 trees, depth 6 and learning rate 0.3 -- so *Default* overstated it and *Untuned* still does, the sweeps
being tuning. The project calls this configuration the frozen baseline for that reason. The released files are `facer` (tuned)
and `facer_default` (the baseline), so the label does name a file; Tables 10 and 11 are otherwise right, because their rows are
configurations and a shipped file carries no held-out number. The sentence under Table 11 was changed to *Untuned FACER* in the
same session, so the row and its sentence agree again; both keep their mark, because agreeing on an inaccurate word settles
nothing.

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

Table E4 under it is not a rebuild: that arm re-pairs the *stored* family A rows to a circularly shifted position, which is why
its smallest offset is 1 kb and it has no row below that. The rebuild-from-genome arm is the main text's Table 4. The offset itself is
there, in an equation element, so only the description is wrong.

**Suggested:** "Each guide was given the Family A row of a position shifted 1 kb or more along the chromosome, so that the column
distributions and the autocorrelation are preserved and only the correspondence to the guide is broken."

### Part 2, entry 14 — Appendix E.6: correct, and unreferenced

<!-- quoted:begin -->
> Table E6. Controls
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

### Part 2, entry 20 — Appendix D.5, last sentence: a measurement declared absent that exists (new, 11 December; **fixed**)

What it said, inside the 🜸 paragraph of D.5:

<!-- quoted:begin -->
> ... whether a gain-based reading of the model survives the change has not been measured on the lossless representation, and so
> is not claimed.
<!-- quoted:end -->

It had been measured, the day the sentence was still standing. The 11 December pool ladder ran gain, SHAP and permutation
importance across model pairs on the lossless 712-column pool, so the one thing this sentence said was absent is in
`importance_model_pairs_lossless.csv`. A disclaimer is as much a claim as a number, and this one was false.

"The change" in that sentence is a **change of library**, since the clause before it is about what keeps FACER an XGBoost model.
So the subset that answers it is the three libraries -- three pairs -- not the five tree families the report's own ladder table
quotes, and not all seven classes the file holds. Those three disagree with each other more than the tree families do by column
(0.31 against 0.18) and less over the pool (0.64 against 0.59), which is why the subset had to be chosen before the numbers were
written rather than after.

**Fixed, on instruction:** the clause now reads that a gain-based reading only partly survives the change -- agreeing at 0.64
over the pool, 0.62 over blocks and 0.31 column by column -- and that a width-matched control which leaves the restatement in
agrees more still, so the agreement is not owed to the representation. All five figures are pinned, the last as a count: every
one of the three control draws has to beat the rung, or "agrees more still" is wrong. **The words are this side's and the
paragraph's 🜸 still stands over them.**

*Not audited by `paper_marks.py`:* this entry rests on what two GitHub repositories contain, which was checked with the GitHub API
on 9 December. The audit makes no network calls, so the check cannot live there; the local half of it -- that the code names the
appendix gives resolve to files that exist -- is audited, and is what found the `.pyw` below.

## 🜸 — the D.5 note, and the whole of appendix D.6

### D.5, one mark

One mark, in the appendix. The user asked for the section to stop reciting the table -- "just do 1 table with a CONFIRM genes
column and a transfer column, with error estimates. and the paragraph should be more interpretation, less re-presenting the same
information" -- and, separately, that nothing be claimed that has not been measured. So Table D.1 gained a transfer column with a
paired interval in every cell (cells and a header, which are corrected on instruction and carry no authorship), and the paragraph
under it was replaced. **Only the paragraph carries 🜸: it has to be rewritten in the authors' own voice.** Its measurements are
recomputed on every audit and can stay.

### Part 2, entry 22 — Appendix D.5: CatBoost's cost, measured on the wrong instrument (new, 13 December; **fixed**)

<!-- quoted:begin -->
> As a cost comparison, CatBoost fits in 0.79×, scores a guide in 0.86× and stores in 0.14× the shipped model's cost.
<!-- quoted:end -->

As first written the sentence read *0.61×*, *0.06×* and *0.14×*, and the three ratios were against three different things. The
0.14× storage ratio identifies *the shipped model* as the tuned one, and on that baseline it was right. The other two were not.
Scoring a guide was quoted from `cost_facer.csv`, which times **model prediction only**; Table 11 and the rest of the cost work
are measured end to end, featurisation included, and featurisation dominates — the two harnesses disagree by about fifteenfold
(15.3), and the sentence quoted the one that flatters CatBoost. The fit ratio was a fold-fit figure of a different session.

Fixed on 13 December by replacing the two numbers, so all three ratios are now CatBoost over the tuned model on the instrument
every other cost figure in the paper uses: **0.79×** to fit, re-timed beside the rest of Table 11, and **0.86×** to score a
guide end to end at the batch of 100 Table 11 is measured at (0.88× at 10,000). Nothing was reworded, and the ♄ on the sentence
was taken off, which leaves **six** in the appendix. The old 0.06× stays pinned in `paper_marks` as the figure the model-only
timer gives, because that is the ratio the sentence must not drift back to.

### Part 2, entry 21 — Appendix D.5: "unseen by every draw of every search" (new, 11 December)

<!-- quoted:begin -->
> Where nothing could be tuned for — a different nuclease, unseen by every draw of every search — the difference is
> resolved rather than merely reversed: both intervals exclude zero.
<!-- quoted:end -->

True of the eSpCas9 **labels**, false of its **guides**. **6,778 of the 11,898 guides in crisprHAL 2's eSpCas9 test file
(57.0%) are curated-cohort guides**, and every draw of every search scored them under their WT-SpCas9 labels; 26,789 more
are in its training file. The report has carried those two counts since the eSpCas9 tuning section was written, so the
appendix states something the report already contradicts.

It does not overturn the sentence's conclusion, and the mark should not be read as doing so. No protocol leaks across its
own train/test boundary (0 shared protospacers in the eSpCas9 split, the WT split and all five of our folds, checked 11
December); the three finalists had near-equal exposure to the overlap (202, 200 and 200 draws on one cohort), so neither
alternative is differentially leaked; and a deeper search over overlapping guides should make CatBoost *better* on that
file, not worse, so the −0.0026 is not an artifact of it.

**Suggested:** say that the split's *labels* were never optimised against, rather than that its guides were never seen --
and, if the phrase "nothing could be tuned for" is kept, qualify it the way the report's own leakage paragraph does.

### D.5, a second mark: the roster paragraph (new, 11 December)

Asked for on 11 December: "could you also include in D5 the other model types we tried but didn't tune?" The paragraph
names all eleven classes that were run and never searched, and makes the point the roster is for: the gap is not a tuning
gap. The three classes that *did* get a search of their own (extra trees, a neural network, ridge) did not close theirs.
**It carries 🜸 and is to be rewritten in the authors' voice.** Its sixteen figures and both counts are pinned, including
two claims that are not single numbers -- that eleven classes were never searched, and that the three searched libraries
were already the top three untuned classes.

### D.5, a third mark: the categorical-encoding paragraph (new, 11 December)

The paragraph added at the end of D.5, beginning "A last arm tests the library on its own ground", is written from this
side and needs rewriting in the teammate's own words. It reports `cohorts/categorical_encoding.py`: seven arms, four
depths, fifteen folds (three seeds' five), paired, with a 2,000-sample bootstrap. Every figure in it is pinned in
`paper/verify_numbers.py` under section 5 and resolves to `results/categorical_encoding.csv`, `_sweep.csv` or
`_derivable.csv`.

Three things in it are worth keeping whatever the wording:

1. **It answers a question that had never been asked of the project.** Every CatBoost arm anywhere else was fitted on
   the one-hot indicator matrix, where ordered target statistics and automatic feature combinations do nothing, so no
   measurement in the paper had exercised the mechanism CatBoost exists for. It loses to plain one-hot of the same
   columns at every depth tried, 15 of 15 folds at each.
2. **It qualifies a claim the paper makes elsewhere.** "The library is not load-bearing" is true of the shipped
   representation and is not general: CatBoost's lead over XGBoost changes sign between depth 4 and depth 8 on *both*
   representations, so a figure quoted at one matched depth is a figure about that depth. If the paper keeps the general
   phrasing anywhere, that sentence needs the qualifier.
3. **It is the one place the appendix says what matched settings cannot do.** The project's matched-settings convention
   is right for comparing classes on one representation and wrong across representations, because a representation that
   must compose what another precomputes needs more depth. The paragraph is where that is stated.

A first pass at this measurement credited CatBoost's mechanism with +0.0251 against XGBoost on integer-coded positions.
That control was a straw man -- integer coding costs 0.0242 to 0.0305 against one-hot in the same library -- and the
figure is not in the paper or the report. It is recorded in `EXTENSION_LOG.md` §99 only.

### D.6, four marks: the whole section

Asked for on 11 December: "write our results that led to the decision of which model to use, succinctly and without
repetition, into an appropriate appendix. be sure to mark that entire appendix as ai written so we can rephrase it later."
Section D is *Models*, and the gap it had was not the library -- D.5 settles that -- but the **class**: the report tab
states that gradient-boosted trees were used and never says why that class, and no appendix section argued it. So D.6
gives the class, measured by removing each of its properties in turn, and the two explanations that are refused. Nothing in
it repeats D.5's table, D.4's pipeline description or the report tab: the library comparison is referred to, not restated,
and the tuned-against-default figures the report tab already quotes are left out.

**Every part of D.6 carries 🜸 and all of it is to be rewritten in the authors' own voice** -- heading, caption, table and
both paragraphs. The table's seven rows are measurements and can stay as numbers; the wording around them cannot.

The numbers in it, each pinned by `paper_marks.py`: the six removal effects (−0.1087 for a robust loss, −0.0273 and
−0.0207 for averaged trees against ridge where boosting is +0.0316 and +0.0605, −0.0403 for tree dropout, −0.0456 for
dropping curvature within a column, −0.0197 for forcing interaction order to one, −0.0917 for a random column ranking);
+0.0162 for the hyperparameter search over matched baseline settings; the lossless-pool refusal (0.0426 to 0.0870 still
trailing, −0.0336 and −0.0311 against −0.0150 and −0.0154); and the blend figures (+0.0019 [+0.0007, +0.0033], LightGBM
weighted to exactly zero, two CatBoost models matching five XGBoost ones).

The paragraph it replaced opened "FACER is kept as an XGBoost model because its interpretability, cost and transfer results were
all measured on that fit". **That was false**, and it is the reason `sgrna/paper/provenance.py` now exists: two of the files behind
those words are LightGBM, and no cost table had ever held a CatBoost or LightGBM arm. Both have since been settled by measurement
rather than by rewording -- see §94 and §95 of `EXTENSION_LOG.md` -- and the sentence is gone from the Doc.

<!-- quoted:begin -->
> Table D.1. The three gradient-boosting models, each tuned by the same two-stage procedure.
>
> | Model | Withheld CONFIRM genes: ρ (paired Δ vs shipped, 95%) | crisprHAL 2 eSpCas9 split: ρ (paired Δ vs shipped, 95%) |
> |---|---|---|
> | XGBoost (tuned, 202 draws) — FACER as shipped | 0.7215 (reference) | 0.8107 (reference) |
> | LightGBM (tuned, 200 draws) | 0.7221 (+0.0005 [−0.0009, +0.0021]) | 0.8090 (−0.0017 [−0.0028, −0.0006]) |
> | CatBoost (tuned, 200 draws) | 0.7229 (+0.0013 [−0.0009, +0.0037]) | 0.8081 (−0.0026 [−0.0043, −0.0010]) |
>
> 🜸 Where the three searches were run, the libraries are indistinguishable: both alternatives sit inside the shipped fit's
> interval on the withheld genes, and CatBoost's nominal +0.0013 lead is smaller than the width of its own interval. Where nothing
> could be tuned for — a different nuclease, unseen by every draw of every search — the difference is resolved rather than merely
> reversed: both intervals exclude zero. CatBoost's deeper search bought +0.0021 on the development folds it optimises and −0.0026
> out of condition, which is this project's clearest measurement of selection pressure from search budget. Cost does not decide
> it, and does not favour the shipped fit: CatBoost fits in 0.61×, scores a guide in 0.06× and stores in 0.14× the shipped model's
> cost. What keeps FACER an XGBoost model is the one axis on which the libraries differ at all, generalisation to a new nuclease;
> whether a gain-based reading of the model survives the change has not been measured on the lossless representation, and so is
> not claimed.
<!-- quoted:end -->

*Where each column comes from.* The withheld-genes column is `lgb_vs_xgb_confirm.csv`: one fit per seed on every development row,
scored on the genes held out of every search, with the shipped fit as the reference arm so each Δ is paired on the same guides.
The transfer column is `vs_crisprhal_espcas9.csv`, written by `compare/vs_crisprhal.py --condition espcas9`: each arm trains on
crisprHAL 2's eSpCas9 training rows with its column selection fitted inside them and is scored on their eSpCas9 test file, which
no draw of any search saw. Both alternative arms were added with `--arm`, so they sit beside the nine-model blend instead of
evicting it. The Δ column there is new: `_rows` was given a reference arm on 10 December, which is what turned the reversal from a
point estimate into two intervals that exclude zero. The draw counts in the row labels are the distinct draws of
`tune_stage1.csv`, `mix_lgb_stage1.csv` and `mix_cat_stage1.csv`, all three of which now have a second stage, so the rows do claim
parity of search effort; the finalist in each is the draw with the highest mean ρ across seeds 42 to 44 at its own best tree
count: `d099x`, `lgb045x` and `cat167x` (2,400 trees).

*What the paragraph's other numbers are.* The +0.0021 is CatBoost's own stage-1 best, at each draw's best tree count, over the
best of its first 30 draws -- the gain the extra 170 draws bought on the folds the search optimises. The three cost ratios are
measured, not estimated: fit seconds per fold from `lgb_vs_xgb_folds.csv`, time to score a guide at batches of 10,000 from
`cost_facer.csv`, and bytes on disk from `model_size.csv`, each as a share of the shipped fit's. The matched-folds column, the
statistics that belonged to it and the `cat015` row are gone from the Doc, so `paper_marks.py` no longer pins them.

**Table D.1 is a label, not a number in the appendix's own series.** The appendix numbers its tables by section, and section D has
none, so there is no free number in that series to take. The label was chosen so that it cannot collide with an existing one;
renumbering it belongs with rewriting the passage.

**Not marked, and why.** `a_flank_fast.pyw` in appendix A.2's "Codes used" line is a one-character slip for
`sgrna/build/a_flank_fast.py`, the only one of the **26** code files the appendix names that does not resolve: the other 25 all
exist, 23 in the fork and two (`run_human_boundary.py`, `run_human_strand_audit.py`) in `Jacky/human-boundary/scripts/`. A typo in
a file name is not a wrong claim, so it is listed here rather than marked in the Doc. Numbers that replaced numbers in cells that
already existed -- Tables 5, 6 and 8 and Appendix Table E5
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

## Two things to decide

The lowest flank-GC decile is computed twice, with different answers. The paper quotes a mean activity of -3.154 and a gap of about
3.16 units, which is `signal_decile.csv` exactly; `PROGRESS_REPORT.md` quotes -3.09 and a gap of 3.10 [-3.37, -2.78] from a second
module. Both are audited against their own file, so neither is stale -- the same quantity comes out slightly differently from two
code paths, and the paper's figure is the one tied to the decile table it describes. Worth deciding which the project quotes, once.

**Where appendix A.1 belongs** (asked 13 December: "do you think A1 should be merged into D1, or into the methodology
section?"). Neither, as it stands. A.1 is four sentences, and three of them are already in the main text: the locate-by-NGG
step is the Methods paragraph on reconstruction, the window lengths 50, 250, 500 and 1000 nt are now stated under Table 5.1,
and the organism and accession are in the NCBI reference entry. Only the fourth is not anywhere in the paper -- unlocated or
incompletely decoded guides enter as NaN and are median-imputed -- and that is a modelling decision, so its home is one clause
in the Methods, not an appendix section. Merging what is left into D.1 would be a category error: D holds one section per
model, D.1 is specifically the reproduction of Noshay et al.'s iRF, and genome extraction is not a model. The "Codes used" and
"Runtime artefacts" lines should stay in the appendix, where every other section keeps them. So: move the imputation clause up
into the Methods, delete the rest of A.1's prose, and keep its two provenance lines where they are.


## Draft 2 — the cut-down draft, after the 13 December merge

Draft 2 now equals the Actual Report line for line, all twelve tables included, except its four Discussion and Conclusion
paragraphs, which are its own and exist nowhere else in the Doc. Counted at 14:05 on 13 December: **five ♄ in Draft 2**, the
same five sentences as the report tab, and **no 🜸**. Four of them are there because the merge copied the text they sit in; the
fifth was placed during the merge, on the transfer paragraph, because the claim entry 11 is about is in Draft 2's own version of
that paragraph too.

**Nothing in Draft 2 is outstanding.** It was reviewed again on 13 December and two defects were found and replaced the same
afternoon, both in text the Actual Report does not share, so no later merge could have reached them:

* its Conclusion said *default FACER* where its own Tables 10 and 11 say *Untuned FACER*; the label its tables use was put in
  its place. The three cost figures in that sentence were checked and are right for that model -- **81×** faster to fit,
  **19×** faster to score end to end at a batch of 100 guides, and **92.92%** less stored (682,427 bytes against crisprHAL 2's
  9,633,304) -- so only the name was wrong. The replacement leaves *Untuned* capitalised mid-sentence, as the tables have it.
* "25,922 eSpCas9 guides outside the  SpCas9 library" had two spaces where *original* was deleted, in both tabs. Fixed in both
  at once, 2 occurrences.

**One reported defect was withdrawn, and it is worth recording why.** Draft 2's Discussion says GC composition was the most
informative descriptor "across windows of approximately 150–500 nt", and that looked wrong against a stricter reading of the
window sweep. It is not: 150 to 500 nt is the paper's own audited range, stated in the Results as the windows "within 0.01 of
the maximum" and pinned twice in `paper_numbers_D` ([D5] and [D24], "windows within 0.01 of the highest are exactly 150, 200,
250, 300, 400 and 500 nt"). The Discussion restates that range without repeating the tolerance. Narrowing the number would have
contradicted the Results and broken two passing checks.
