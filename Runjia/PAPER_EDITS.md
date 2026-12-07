# Edits the paper needs

The live paper is two tabs of the shared Doc, **Actual Report (Uncut)** and **Appendix**. A sentence there that is wrong or
questionable carries a **♄** and nothing else -- the paper's own text is never rewritten from this side -- and this file says what
is wrong, with the number that settles it and a suggested wording.

Read in the Doc at 22:05 on 7 December: **nine marks, five in the report tab and four in the appendix**, and each has an entry
below. Entries whose defect is gone are deleted rather than kept; the Closed table at the end says what became of each, and
`EXTENSION_LOG.md` sections 70 and 72 to 76 hold the record of what was changed when. The entry numbers are the original ones,
because that log, `PROGRESS_REPORT.md` and `sgrna/paper/paper_marks.py` all cite them, so the gaps in the numbering are closed
entries. The teammate edits the Doc between sessions, so the count holds for the time it was taken.

Three things were edited in the Doc rather than marked, each on the user's instruction: the Discussion's architecture claim, all of
Tables 5 and 6 with the paragraph under Table 6, and the Methods protocol sentence.

Every number here is recomputed from its stored file by `paper_marks.py`, and the audit requires each to appear in
`PROGRESS_REPORT.md`, `results/RESULTS.md`, `EXTENSION_LOG.md` or `README.md`. What the paper itself says sits between `quoted`
comments and is exempt from both rules: a number the paper got wrong can satisfy neither.

## The nine marks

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

### Part 2, entry 4 — Table 3 note: true of the table, false of the measurement

<!-- quoted:begin -->
> Most of the feature families in Table 3 produced improvements of less than 0.02 in Spearman's ρ, whereas DNA thermodynamics and
> Family A produced substantially larger improvements.
<!-- quoted:end -->

The same file and protocol hold four families the table omits: supercoiling **+0.1363** [+0.1311, +0.1416], DNA shape **+0.1174**
[+0.1115, +0.1232], nucleoid **+0.0651** [+0.0605, +0.0698] and transcription **+0.0455** [+0.0420, +0.0490]. Each beats every
family Table 3 keeps except A and D (the largest kept is binding energetics, **+0.0181** [+0.0153, +0.0209]), and two beat DNA
thermodynamics itself (**+0.0972** [+0.0920, +0.1023]). A reader of the main text is left believing genomic context and DNA
thermodynamics are the only large families. The mark was removed by the teammate; the defect was not.

**Suggested:** put K, I, E and G in Table 3, or say in the note that the four largest omitted families run +0.045 to +0.136 and
are in Appendix E.2.

### Part 2, entry 7 — Table 8 note: a sign change with no interval anywhere near it

<!-- quoted:begin -->
> However, including Family A changed the direction of the observed correlation, though ρ values remained very low, showing that
> genomic-context relationships might show greater transferability.
<!-- quoted:end -->

No row of Table 8 has an interval. The only bootstrapped cross-kingdom intervals are on the shared-column arm: *E. coli* to human
**-0.0465** [-0.0612, -0.0311] and back **-0.0157** [-0.0323, +0.0009], the second already containing zero before family A is
added to anything. The table's own file carries a fourth arm it leaves out -- base + A at human-fitted settings, human to
*E. coli* **-0.0091** -- so the sign change does not survive refitting on human.

**Suggested:** report the fourth arm, or soften to "the correlation is no longer negative, within a resolution the data cannot
separate from zero". The paragraph's next sentence already says the evidence is insufficient.

### Part 2, entry 10 — Discussion: the mechanism named is the one that was measured and found redundant

<!-- quoted:begin -->
> Local genomic composition may affect DNA flexibility, stability and structural properties, potentially influencing the
> accessibility of target sites to Cas9.
<!-- quoted:end -->

Sequence-derived DNA shape is exactly flexibility and structure, and it is worth **+0.0018** on top of family A (0.7074 to
0.7092). The structural family that does add is the one built from measured data: supercoiling, **+0.0253** on top of family A.

**Suggested:** keep the hypothesis but say what was tested -- "sequence-derived descriptors of flexibility and shape add nothing
once composition is in the model (+0.002), so composition and structure cannot be separated here; measured supercoiling does add
(+0.025)".

### Part 2, entry 11 — Discussion: same evidence as entry 7

<!-- quoted:begin -->
> Family A's relatively better transfer performance suggests that certain contextual relationships may be more conserved than
> guide-derived relationships, but the low absolute correlations indicate that these relationships are insufficient for reliable
> cross-kingdom prediction.
<!-- quoted:end -->

The second half is the honest one. "Relatively better" rests on the point estimates of entry 7, where the baseline's own interval
contains zero in one direction and the family A arms have no intervals at all.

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

### Part 2, entry 13 — Appendix E.6: the table hides the thing it measures

<!-- quoted:begin -->
> Table 3.5. GC strata of protospacer
<!-- quoted:end -->

The table carries baseline and baseline + A but no increment column, and the increment is what varies across the strata: family A
is worth **+0.1277** in the lowest protospacer-GC stratum and **+0.0460** in the 0.55-0.60 stratum, a factor of nearly three.
That bears directly on the main text's "flank GC was not merely acting as a proxy for protospacer GC", and is stated nowhere.

**Suggested:** add a Δρ column, and one sentence in the main text saying the gain is concentrated in low-GC protospacers.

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

## Unmarked, and still wrong

Three sentences lost their mark on 7 December without losing their defect (the teammate removed two of them; putting a ♄ back on a
sentence someone has just cleared is not this file's job).

| sentence | what is left |
|---|---|
| Methodology, reconstruction paragraph: <!-- quoted:begin -->"records the electron count of the nucleotide at each position, which can be used to reconstruct corresponds uniquely to each possible nucleotide"<!-- quoted:end --> | two sentences spliced together, still word for word. Intended: the electron count corresponds uniquely to each nucleotide, so the sequence can be reconstructed from it |
| Results: <!-- quoted:begin -->"Reducing the published feature representation from 6,232 to 412 candidate features ... resulted in a negligible difference in predictive performance of Δρ = 0.00003"<!-- quoted:end --> | the duplicated wording is fixed and the figure is right, but it is quoted without its interval, 0.00003 [−0.0029, +0.0030], and it is a result about the published matrix under a 300-column budget that does not transfer to the curated cohort, which the sentence does not say |
| Results, Table 3 note | the whole of Part 2 entry 4 above, now unmarked |

## One thing to decide

The lowest flank-GC decile is computed twice, with different answers. The paper quotes a mean activity of -3.154 and a gap of about
3.16 units, which is `signal_decile.csv` exactly; `PROGRESS_REPORT.md` quotes -3.09 and a gap of 3.10 [-3.37, -2.78] from a second
module. Both are audited against their own file, so neither is stale -- the same quantity comes out slightly differently from two
code paths, and the paper's figure is the one tied to the decile table it describes. Worth deciding which the project quotes, once.

## Still worth adding

* **Table 7 could carry the third human design.** All three of this fork's human estimates now run on one protocol, so only the
  partition differs: random rows **+0.0480** [+0.0417, +0.0544], identical 20-mers kept together **+0.0226** [+0.0187, +0.0266],
  locus-grouped at 10 kb **+0.0182** [+0.0108, +0.0255], ahead in 15, 15 and 14 of 15 folds. The table has the first two; the
  third is the analogue of the whole-gene design and sits *below* the marked sentence's +0.0226 rather than twice it.
* **The appendix's Figures heading is empty.** The figure this project would put there -- the offset ladder beside the window
  ladder, every point a 15-fold mean -- is `results/figures/p_fig1_reach.pdf`.

## Closed

| entry | what became of it, and anything still worth adding |
|---|---|
| Part 1, entry 2 — the Discussion's "trade-off" sentence | void once `facer_light` was dropped and the frozen baseline shipped again as `facer_default`; mark off, nothing reworded. One clause calling the default the pre-tuning baseline would still help (entry 1) |
| Part 1, entry 3 — the Discussion's architecture claim | rewritten in the Doc, resting on the paper's own Appendix D.2; mark gone. Open as research, not wording: nothing has been searched on crisprHAL 2's own train/test partitions |
| Part 1, entry 5 — the copy-editing splice | still in the Doc, now unmarked: the first row of "Unmarked, and still wrong" above |
| Part 2, entry 1 — the Methods protocol sentence | three of its four exceptions were re-measured onto the standard protocol and the fourth is now stated in the Doc as one disclaimer naming Tables 2 and 9 and Appendix Table 3; mark off. "Unless otherwise stated" was kept in front of it, because the crisprHAL 2 head-to-heads behind Tables 10 and 11 are one seed by design |
| Part 2, entry 2 — the displacement sentence | accurate for the arm it describes; a wording note, not a defect. A table note for Table 4 would still help: the two smallest offsets re-cut windows that overlap the true ones by more than 99%, so the decay worth reading starts at 100 bp |
| Part 2, entry 3 — "the rest are detailed in Appendix E" | Appendix E exists and its Table 3.1 lists all eleven families; mark cleared. What the sentence still does not say is the basis of the selection, which is entry 4 |
| Part 2, entry 5 — the Table 6 retention sentence | re-measured paired, and the row it asked for is now in Table 6: 85.0% [84.7, 85.2] on the guides the arriving model never saw against 87.9% [87.8, 88.0] on all of them; mark off. One clause saying the first row shares its library with the training screen while the *C. rodentium* rows are sequence-disjoint would still help |
| Part 2, entry 6 — the Table 7 +0.0226 sentence | all three human designs re-measured on one protocol: +0.0226 is the larger of the two strict estimates this fork can make, not the smallest of three, so the sentence is defensible and the suggestion was withdrawn; mark off. Add its interval and fold count, and the third design above |
| Part 2, entry 8 — "deterministic transformations ... when training data is limited" | run: the 412 portable columns beat all 6,232 by **+0.0076** [+0.0052, +0.0099] at 4,000 training rows, +0.0007 at 8,000 and -0.0022 on the whole pool, so the instinct holds and only "could be" was unsupported; mark off. Giving the sentence that number would still help |
| Part 2, entry 9 — "GC ... most informative descriptor ... 150-500 nt" | the 14-window sweep on three seeds: GC beats the purine and amino partitions (28 arms, every interval containing zero) and the four base fractions (eight of their nine shared windows), and the plateau is exactly 150 to 500 nt; mark off. Not resolved: which cell inside the plateau is best -- 200 nt leads 250 nt by **+0.0005** [-0.0004, +0.0013] in 10 of 15 folds, so the Results sentence's "at a window length of 200 nt" is the highest cell rather than an optimum |
| the cell-level replacement list (old Part 5) | Tables 5 and 6 rewritten in the Doc cell for cell, each number with its interval, and the paragraph under Table 6 brought into line with its rows; Tables 2 and 9 need no re-measurement and their protocol is now stated. What is left of it is "Still worth adding" above |
| the records of which marks came off and which cells changed (old Parts 6 and 7) | `EXTENSION_LOG.md` sections 73, 74 and 75 |
