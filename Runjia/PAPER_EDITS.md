# Edits the paper needs

The live paper is two tabs of the shared Doc, **Actual Report (Uncut)** and **Appendix**. This file lists what is still
outstanding in them, and nothing else: the record of what has already been changed, and when, is in `EXTENSION_LOG.md` sections
70 and 72 to 79.

Two markers are used in the Doc, and nothing else is ever written there from this side:

* **♄** -- the sentence is wrong or questionable. The reason, the number that settles it and a suggested wording are below.
* **🜸** -- the words were written from this side, not by a person. The report has to read as human-written, so each of
  these has to be rewritten in the authors' own voice; the measurement each one states has been recomputed from its stored file
  and can stay.

**Wording is never fixed from this side** (the user, 7 December: "never fix the wording ones, only mark them out. the report needs
to be human written"). Numbers, cells, rows and columns have been corrected in the Doc when asked for; prose is marked and left
for a person.

Counted in the Doc at 22:35 on 7 December: **six ♄**, three in the report tab and three in the appendix, and **thirteen
🜸**, twelve in the report tab and one in the appendix. The entry numbers below are the original ones, because
`EXTENSION_LOG.md`, `PROGRESS_REPORT.md` and `sgrna/paper/paper_marks.py` all cite them. The teammate edits the Doc between
sessions, so both counts hold for the time they were taken.

Every number here is recomputed from its stored file by `paper_marks.py`, and the audit requires each to appear in
`PROGRESS_REPORT.md`, `results/RESULTS.md`, `EXTENSION_LOG.md` or `README.md`. What the paper itself says sits between `quoted`
comments and is exempt from both rules: a number the paper got wrong can satisfy neither.

## ♄ — the six marked sentences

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

The second half is the honest one. "Relatively better" rests on Table 8's point estimates, and the note under that table now says
itself that the direction is not robust and that the table carries no intervals, which leaves this sentence the odd one out.

**Suggested:** make the comparison explicitly unresolved, or drop the first clause and keep the conclusion.

### Part 2, entry 12 — Appendix E.4: the sentence describes the other control

<!-- quoted:begin -->
> Family A was rebuilt at a genomic coordinate shifted by  bp from the true cut site.
<!-- quoted:end -->

Table 3.3 under it is not a rebuild: that arm re-pairs the *stored* family A rows to a circularly shifted position, which is why
its smallest offset is 1 kb and it has no row below that. The rebuild-from-genome arm is the main text's Table 4. The offset is
also missing from the sentence, which reads "shifted by  bp".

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

## 🜸 — the thirteen marks, in twelve places

Each needs re-writing by a person, not re-measuring (Table 5's two cells carry a mark each and share one row below). The number inside each one is audited and correct; what is wrong is the
authorship. They are listed in the order they appear.

| where | what it says now, in short | what it needs |
|---|---|---|
| Methods, after the protocol sentence | the one deliberate departure: the published feature matrix keeps that matrix's own shuffled five-fold protocol over five seeds | the same exception in the authors' words; it is the disclaimer they asked for, so the content stands |
| Results, Table 3 note | the four families not shown are larger than every family that is shown except Family A and DNA thermodynamics, two of them larger than DNA thermodynamics too | a human sentence saying the same, or the four families moved into Table 3 instead |
| Results, Table 5, the purine and amino rows | "≈ 0 (all arms −0.0006 to +0.0002)" and "≈ 0 (all arms −0.0006 to +0.0006)" | the cell wording; the spans themselves are measured over the 14 windows of each family |
| Results, the protospacer-GC paragraph | the gain is concentrated in AT-rich protospacers, +0.1277 in the lowest stratum against +0.0460 at 0.55-0.60 | a human sentence; it is the main-text pointer Appendix E.6 was missing |
| Results, Table 6, the second row's label | "E. coli SpCas9 → E. coli eSpCas9, guides absent from the SpCas9 library" | a label in the authors' style; the row itself was asked for |
| Results, the paragraph under Table 6, first clause | "in every row above" (it replaced "in all three transfer experiments", which would have mis-counted the four rows) | four words of theirs instead |
| Results, the paragraph under Table 6, last sentence | "and retaining 85.0% [84.7, 85.2] of the locally trained correlation" | a human clause, or drop it: the fourth row of Table 6 now carries the same figure |
| Results, Table 8, the fourth row's label | "Guide-derived baseline + Family A (settings fitted on human)" | a label in the authors' style; the row itself is the arm the table was missing |
| Results, the Table 8 note | "and the change is not robust: when the model's settings are fitted on the human data ... every value in the table is a point estimate without an interval" | a human sentence; the point it makes is what entry 7 asked for and should survive the rewrite |
| Discussion, the mechanism paragraph | "although sequence-derived descriptors of flexibility and shape add almost nothing once composition is in the model (Δρ = +0.0018 ...) ... measured supercoiling (Δρ = +0.0253)" | a human sentence; this is what entry 10 asked for |
| Discussion, the architecture paragraph | the two sentences from "FACER's competitiveness against crisprHAL 2 demonstrates" to "the one behind FACER's own settings" | a human rewrite of both sentences. The claim is right and rests on the paper's own Appendix D.2, but the whole passage was written from this side |
| Appendix, Table 3.5 | the "Δρ" column header | the header in the authors' style; the five increments under it are measured |

**Not marked, and why.** The numbers that replaced numbers -- every cell of Tables 5 and 6, the two figures the paragraph under
Table 6 repeats from the table, and the five increments of Appendix Table 3.5 -- are measurements put into cells that already
existed, on instruction, so they carry no authorship and are left unmarked. The two whole rows and the one whole column added
from this side are marked at their label or header, which is the only prose in them. If the authors want those cells marked too,
that is one pass with the same marker.

## Unmarked, and still wrong

Two sentences lost their mark on 7 December without losing their defect; the teammate removed them, and putting a ♄ back on a
sentence someone has just cleared is not this file's job. Both are wording, so neither is fixed from this side -- say the word and
they get a ♄ again.

| sentence | what is left |
|---|---|
| Methodology, reconstruction paragraph: <!-- quoted:begin -->"records the electron count of the nucleotide at each position, which can be used to reconstruct corresponds uniquely to each possible nucleotide"<!-- quoted:end --> | two sentences spliced together, still word for word. Intended: the electron count corresponds uniquely to each nucleotide, so the sequence can be reconstructed from it |
| Results: <!-- quoted:begin -->"Reducing the published feature representation from 6,232 to 412 candidate features ... resulted in a negligible difference in predictive performance of Δρ = 0.00003"<!-- quoted:end --> | the duplicated wording is fixed and the figure is right, but it is quoted without its interval, 0.00003 [−0.0029, +0.0030], and it is a result about the published matrix under a 300-column budget that does not transfer to the curated cohort, which the sentence does not say |

## One thing to decide

The lowest flank-GC decile is computed twice, with different answers. The paper quotes a mean activity of -3.154 and a gap of about
3.16 units, which is `signal_decile.csv` exactly; `PROGRESS_REPORT.md` quotes -3.09 and a gap of 3.10 [-3.37, -2.78] from a second
module. Both are audited against their own file, so neither is stale -- the same quantity comes out slightly differently from two
code paths, and the paper's figure is the one tied to the decile table it describes. Worth deciding which the project quotes, once.
