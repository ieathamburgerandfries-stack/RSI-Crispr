# Edits the paper needs

The live paper is two tabs of the shared Doc: **Actual Report (Uncut)** and **Appendix**. A sentence in them that is wrong or
questionable carries a **♄** and nothing else, so that the paper's own text is never rewritten from this side; this file is where
the reason, the evidence and a suggested wording live. Every ♄ in the paper has an entry or a row here. Counted in the Doc at
21:19 on 7 December there are **five in the report tab and four in the appendix** -- down from 16 and four earlier the same day.

**An entry whose defect is gone is taken out of this file**, so what is below is what the paper still needs: an entry for each
live mark, the defects that lost their mark but not their defect (Part 4), and the consistency question nobody has marked
(Part 3). The table immediately below says what became of each entry that has gone and what, if anything, is still worth adding
on its account; the record of which marks came off when, and which cells of the Doc changed, is in `EXTENSION_LOG.md` sections
70, 72, 73, 74 and 75. The entry numbers of the parts below are the original ones, because the log, `PROGRESS_REPORT.md` and
`sgrna/paper/paper_marks.py` all cite them, so the gaps in the numbering are the closed entries.

Three exceptions to mark-only, all on the user's instruction: the Discussion's architecture sentence was rewritten in the Doc
(Part 1, entry 3, closed), two marks were removed from this side (Part 2, entries 2 and 3, closed), and Tables 5 and 6, the two
numbers the paragraph under Table 6 repeats from them, and the Methods protocol sentence were rewritten there too. The teammate
is editing the Doc between and during these sessions -- they fixed two marked sentences, renamed one label and removed three
marks -- so the counts above hold only for the time they were taken, and what they did is recorded in place below.

Quoted paper text sits between `quoted` comments. The audit requires every number written in this file to appear in
`PROGRESS_REPORT.md`, `results/RESULTS.md`, `EXTENSION_LOG.md` or `README.md`, and recomputes each of them from its stored file
(`sgrna/paper/paper_marks.py` for the numbers behind a mark, the modules the source document already relies on for the rest); a
number the paper got wrong cannot satisfy either rule, so quoted blocks are exempt. `paper_marks.py` still recomputes the numbers
behind the closed entries, so the rows below are audited like the rest.

## Closed — what became of the entries that have gone

| entry | what it was about | what happened | still worth adding |
|---|---|---|---|
| Part 1, entry 2 | the Discussion's "default and tuned configurations show a trade-off" sentence | void once `facer_light` was dropped and the frozen baseline shipped again as `facer_default`; the mark came off at 19:53 and nothing needed rewording | one clause calling the default configuration the pre-tuning baseline, if that paragraph is revisited -- the misreading of Part 1 entry 1 is still open |
| Part 1, entry 3 | the Discussion's architecture claim against crisprHAL 2 | rewritten in the Doc, resting on the paper's own Appendix D.2 (the search that lifted crisprHAL 2 by +0.0014); the mark is gone | nothing in the wording; what stays open is research -- nothing has been searched on crisprHAL 2's own train/test partitions, the split the head-to-head uses |
| Part 2, entry 1 | the Methods protocol sentence, which covered three of the tables | three of its four exceptions were re-measured onto the standard protocol, and the fourth is now stated in the Doc as one disclaimer naming Tables 2 and 9 and Appendix Table 3; the mark came off at 20:58 | "unless otherwise stated" was kept in front of the disclaimer, because the crisprHAL 2 head-to-heads behind Tables 10 and 11 are still one seed by design |
| Part 2, entry 2 | the displacement sentence in Methods | accurate for the arm it describes -- a wording note, not a defect; the mark was cleared from this side | a table note for Table 4: the two smallest offsets re-cut windows that overlap the true ones by more than 99%, so the decay worth reading starts at 100 bp |
| Part 2, entry 3 | "the rest are detailed in Appendix E" | Appendix E exists and its Table 3.1 lists all eleven families; the mark was cleared from this side | on what basis the selection into Table 3 was made, which is Part 2 entry 4 below |
| Part 2, entry 5 | the Table 6 retention sentence, whose percentage counted the training guides | re-measured paired on the same held-out rows, and the row it asked for is now in Table 6 of the Doc: 85.0% [84.7, 85.2] on the guides the arriving model never saw, against 87.9% [87.8, 88.0] on all of them; the mark came off at 19:53 | one clause saying the first row shares its library with the training screen while the *C. rodentium* rows are sequence-disjoint |
| Part 2, entry 6 | the Table 7 sentence that gave +0.0226 as the strict human estimate | all three human designs re-measured on one protocol: +0.0226 is the larger of the two strict estimates this fork can make, not the smallest of three, so the sentence is defensible and the suggestion was withdrawn; the mark came off at 19:53 | the interval and the fold count (+0.0226 [+0.0187, +0.0266], 15 of 15 folds), and, if Appendix F.6.3 keeps its +0.0441, a line there saying it is one seed of a different pipeline rather than the same measurement under a stricter grouping; the third design is Part 5 below |
| Part 2, entry 8 | the Discussion's "deterministic transformations ... when training data is limited" | the experiment was run: the 412 portable columns beat all 6,232 by **+0.0076** [+0.0052, +0.0099] at 4,000 training rows, +0.0007 at 8,000 and -0.0022 on the whole pool, so the instinct holds and only "could be" was unsupported; the mark came off at 19:53 | the number in the sentence, or a citation of the experiment if the Discussion is to stay free of new results |
| Part 2, entry 9 | the Discussion's "GC ... most informative descriptor ... across 150-500 nt" | the 14-window sweep on three seeds: GC beats the purine and amino partitions (28 arms, every interval containing zero) and the four base fractions (eight of their nine shared windows), and the plateau is exactly 150, 200, 250, 300, 400 and 500 nt; the mark came off at 19:53. **Not resolved:** which cell inside the plateau is best -- 200 nt leads 250 nt by **+0.0005** [-0.0004, +0.0013], in 10 of 15 folds | the Results sentence's "at a window length of 200 nt" is the highest cell rather than a resolved optimum, which the plateau's own wording would carry |
| Part 5, the cell-level replacement list | the numbers to swap into Tables 5, 6 and 7 | Tables 5 and 6 rewritten in the Doc cell for cell, each number with its interval, and the paragraph under Table 6 brought into line with its rows; Tables 2 and 9 need no re-measurement and their protocol is now stated | the two items that are left are Part 5 below |
| Parts 6 and 7, the records | which marks came off at 19:53, and which cells changed at 20:58 and 21:17 | kept in `EXTENSION_LOG.md` sections 73, 74 and 75, where the rest of the session's record lives, rather than twice | -- |

## Part 1 — placed 7 December 2026, with the reason

Entries 2 and 3 are closed (the table above).

### 1. "Default FACER" is neither default nor a file anyone can download — Table 11 and the Table 11 caption

<!-- quoted:begin -->
> Default FACER
<!-- quoted:end -->

Two separate problems behind one label.

- **It reads as "FACER at the library's default settings", and it is not.** Those settings -- 400 trees, depth 4, learning rate
  0.05, 300 columns -- were settled by one-knob-at-a-time sweeps before the 11 October freeze. XGBoost's own defaults are 100
  trees, depth 6, learning rate 0.3. The project calls this configuration the **frozen baseline** for exactly this reason.
- **A file has those settings again, and it is called `facer_default`.** This was the second half of the defect when the entry
  was written on 7 December: between 6 and 7 December the cheap download was `facer_light` (300 trees, depth 3, learning rate
  0.12; 351,942 bytes) and no released file carried the baseline's settings. That configuration was dropped the same day and the
  baseline ships again as `models/facer_default.{ubj,json}` (683,106 bytes), so the half of this entry that said the label named
  nothing downloadable is **void** -- the label now matches a file name exactly. What stands is the first half: *default* still
  reads as library defaults, and the settings were chosen. Tables 10 and 11 are unaffected either way, because they are
  out-of-fold measurements of a configuration and a shipped file is fitted on every curated guide, so it can carry no held-out
  number.

**Done in the Doc, and not a fix:** Table 10's row now reads *Untuned FACER* and its mark was removed. "Untuned" is wrong for the
same reason "default" was: the settings were chosen, by sweeps, before the freeze.

**Suggested:** rename the row *FACER (pre-tuning baseline)* in Table 11 and in Table 10, and add one clause in the Methods saying
the baseline is the configuration this work froze on 11 October rather than library defaults. If the caption is to name what a
reader downloads, the two released files are `facer` (the tuned configuration, 10,454,987 bytes) and `facer_default` (the frozen
baseline, 683,106 bytes).

**Not an error:** Table 11's rows are configurations, and its three source files (`cost_repeats_inference.csv`,
`cost_repeats_fit.csv`, `model_size.csv`) measure configurations, so the table is consistent with the accuracy rows beside it.
Since 7 December the tuned row is also exactly what ships, settings and all.

### 4. A CRISPRi result stated as an E. coli result, against the paper's own Table 5 — Appendix F.5.1

<!-- quoted:begin -->
> Family A was revealed to mainly be a proxy for coding-strand / purine context for E. coli, and hence we wanted to test if this is
> the same for human.
<!-- quoted:end -->

That finding belongs to the **CRISPRi** screens (Cui and Rousset), where which strand a guide targets is the dominant covariate:
inside essential genes one binary strand column beats the whole 348-column family (0.6621 against 0.5265 under 100 kb blocks).
On the **cutting** screen, which is this paper's dataset, Family A is not a strand proxy, and the purine fraction adds about
nothing -- which is what the paper's own Table 5 reports. As written the sentence contradicts Table 5.

**Suggested:** name the screen -- "In the CRISPRi screens Family A behaves largely as a proxy for the targeted strand, so we
checked whether the human arm behaves the same way" -- or drop the E. coli clause.

### 5. One copy-editing error left

| where | what it says | what it should say |
|---|---|---|
| Methodology, reconstruction paragraph | <!-- quoted:begin -->"records the electron count of the nucleotide at each position, which can be used to reconstruct corresponds uniquely to each possible nucleotide"<!-- quoted:end --> | two sentences spliced together; intended: the electron count corresponds uniquely to each nucleotide, so the sequence can be reconstructed from it |

Fixed in the Doc since this file was written: "One such sourcesource of additional information" (mark removed) and the duplicated
"in predictive performance" in the 6,232-to-412 sentence (mark kept, because the claim itself is the question).

## Part 2 — the fourteen marks from earlier sessions: what is wrong with each

Their reasons were never written down, so each sentence was re-derived from the file behind it on 7 December. Every number below is
recomputed by `sgrna/paper/paper_marks.py`. One earlier mark had already been cleared before this pass: Table 10's lead sentence
was marked for saying "five matched gene-grouped validation folds using the same seed", and now states the 15-fold protocol
(section 60 of `EXTENSION_LOG.md`). Seven of the fourteen are closed (the table at the top of this file); these are the seven that
remain.

### 4. Report, Results (Table 3 note) — true of the table, false of the measurement

<!-- quoted:begin -->
> Most of the feature families in Table 3 produced improvements of less than 0.02 in Spearman's ρ, whereas DNA thermodynamics and
> Family A produced substantially larger improvements.
<!-- quoted:end -->

Table 3 shows A, B, C, D, F, H and J. The same file and protocol (`ablation_paper_folds_summary.csv`, whole-gene folds, 3 seeds x 5)
also hold four families the table omits: supercoiling **+0.1363** [+0.1311, +0.1416], DNA shape **+0.1174** [+0.1115, +0.1232],
nucleoid **+0.0651** [+0.0605, +0.0698] and transcription **+0.0455** [+0.0420, +0.0490]. Every one of them beats every family
Table 3 keeps except A and D (the largest kept is binding energetics, **+0.0181** [+0.0153, +0.0209]), and two of them beat DNA
thermodynamics itself (**+0.0972** [+0.0920, +0.1023]); the intervals are the paired t over each family's own 15 folds. A reader of the main text is left believing that genomic context and
DNA thermodynamics are the only large families.

**Suggested:** either put K, I, E and G in Table 3, or say in the note that the four largest omitted families are between +0.045 and
+0.136 and are in Appendix E.2.

### 7. Report, Results (Table 8 note) — a sign change with no interval anywhere near it

<!-- quoted:begin -->
> However, including Family A changed the direction of the observed correlation, though ρ values remained very low, showing that
> genomic-context relationships might show greater transferability.
<!-- quoted:end -->

No row of Table 8 has an interval. The project's only bootstrapped cross-kingdom intervals are on the shared-column arm
(`kingdom_transfer_boot.csv`, test rows resampled 2,000 times): E. coli to human **-0.0465 [-0.0612, -0.0311]**, and back
**-0.0157 [-0.0323, +0.0009]** -- the second already contains zero, before family A is added to anything. And
`family_a_kingdom_transfer.csv`, the file the table comes from, carries a fourth arm the table leaves out: base + A at
human-fitted settings, where human to E. coli is **-0.0091**. The sign change does not survive refitting the model on human.

**Suggested:** report the fourth arm, or soften to "the correlation is no longer negative, within a resolution the data cannot
separate from zero". The paragraph's own next sentence already says there is insufficient evidence, which makes the marked sentence
the odd one out.

### 10. Report, Discussion — the mechanism named is the one that was measured and found redundant

<!-- quoted:begin -->
> Local genomic composition may affect DNA flexibility, stability and structural properties, potentially influencing the
> accessibility of target sites to Cas9.
<!-- quoted:end -->

Sequence-derived DNA shape -- family I, which is exactly flexibility and structure -- is worth +0.1174 on its own and **+0.0018** on
top of family A (0.7074 to 0.7092, `curated_joint.csv`). So in this data the structural reading is not separable from composition:
the structure features carry the same information the GC windows already carry. The structural family that *does* add is the one
built from measured data rather than from sequence: supercoiling, **+0.0253** on top of family A.

**Suggested:** keep the mechanism as a hypothesis but say what was tested -- "sequence-derived descriptors of flexibility and shape
add nothing once composition is in the model (+0.002), so composition and structure cannot be separated here; measured supercoiling
does add (+0.025)".

### 11. Report, Discussion — same evidence as entry 7

<!-- quoted:begin -->
> Family A's relatively better transfer performance suggests that certain contextual relationships may be more conserved than
> guide-derived relationships, but the low absolute correlations indicate that these relationships are insufficient for reliable
> cross-kingdom prediction.
<!-- quoted:end -->

The second half is the honest one. "Relatively better" rests on the same point estimates as entry 7, where the baseline's own
interval contains zero in one direction and the family A arms have no intervals at all. **Suggested:** make the comparison explicitly
unresolved, or drop the first clause and keep the conclusion.

### 12. Appendix E.4 — the sentence describes the other control

<!-- quoted:begin -->
> Family A was rebuilt at a genomic coordinate shifted by X bp from the true cut site.
<!-- quoted:end -->

Table 3.3 under it is not a rebuild. `shift_null.csv` re-pairs the *stored* family A rows to a circularly shifted position
(`controls/family_a_controls.py`), which is why its smallest offset is 1 kb and it has no row below that; a 1 bp version does not
exist for that arm. The rebuild-from-genome arm is the main text's Table 4 (`interpret/flank_scale`, part `reach`).

**Suggested:** "Each guide was given the Family A row of a position shifted X bp along the chromosome, so that the column
distributions and the autocorrelation are preserved and only the correspondence to the guide is broken."

### 13. Appendix E.6 — the table hides the thing it measures

<!-- quoted:begin -->
> Table 3.5. GC strata of protospacer
<!-- quoted:end -->

An earlier version of this file said the appendix mixes table-numbering schemes. **That was wrong**: the numbering is systematic
(Table N for a section's main table, Table N.x for its sub-tables). The real point is that the table carries baseline and
baseline + A but no increment column, and the increment is what varies across the strata: family A is worth **+0.1277** in the
lowest protospacer-GC stratum and **+0.0460** in the 0.55-0.60 stratum, a factor of nearly three. That bears directly on the main
text's "flank GC was not merely acting as a proxy for protospacer GC", and it is stated nowhere.

**Suggested:** add a Δρ column, and one sentence in the main text saying the gain is concentrated in low-GC protospacers.

### 14. Appendix E.7 — correct, and unreferenced

<!-- quoted:begin -->
> Table 3.6. Controls
<!-- quoted:end -->

Every number in the table checks out against the teammates' files (`intergenic_orientation_controls_delta_ci.csv`,
`reca_flank_summary.csv`, `asymmetry_replichore_summary.csv`, `flank_high_uniqueness_stratum.csv`). Two things remain. The main text
never mentions TSS orientation, recA, the replichores or mappability, so five controls sit in the appendix with nothing pointing at
them. And the two TSS rows belong together: the table already gives

<!-- quoted:begin -->
> TSS orientation: Δ = +0.0507, [0.0202, 0.0822]; P(Δ≤0) = 0 — TSS matched: Δ = +0.0247, [-0.0027, 0.0531]; one-sided P = 0.0405
<!-- quoted:end -->

so the matched version's interval contains zero while the unmatched one's does not. **Suggested:** one sentence in the Results
pointing at the table, and quote both TSS rows wherever the direction result is used.

## Part 3 — consistency to settle, not marked

- **The lowest flank-GC decile is computed twice, with different answers.** The paper quotes a mean activity of -3.154 and a gap
  of about 3.16 units, which is `signal_decile.csv` exactly. `PROGRESS_REPORT.md` quotes -3.09 and a gap of 3.10 [-3.37, -2.78]
  from a second module (`hypotheses_followup_concentration.csv`). Both are audited against their own file, so neither is stale;
  the same quantity simply comes out slightly differently from two code paths. The paper's figure is the one tied to the decile
  table it describes. Worth deciding which number the project quotes, and saying so once.

## Part 4 — three marks removed on 7 December while the sentence stayed as it was

Counted at 12:30 the report tab had sixteen marks; at 13:48 it had eleven. Two of the five came off from this side (Part 2,
entries 2 and 3, on the user's instruction). The other three the teammate removed, and in two of them the text the mark was
pointing at has not changed. Recorded here rather than re-marked: putting a ♄ back on a sentence someone has just cleared is not
this file's job.

| sentence | what changed in the Doc | what is left |
|---|---|---|
| Methodology, reconstruction paragraph: <!-- quoted:begin -->"records the electron count of the nucleotide at each position, which can be used to reconstruct corresponds uniquely to each possible nucleotide"<!-- quoted:end --> | the mark, nothing else — the splice is still there, word for word | the copy-editing error of Part 1 entry 5, now unmarked |
| Results: <!-- quoted:begin -->"Reducing the published feature representation from 6,232 to 412 candidate features ... resulted in a negligible difference in predictive performance of Δρ = 0.00003 under an identical 300-feature selection"<!-- quoted:end --> | the duplicated "in predictive performance" is **fixed**, and the mark is off | the figure is right (`portability.csv`, random-row 5 × 5 CV on the published matrix) but quoted without its interval, 0.00003 [−0.0029, +0.0030]; and "412 ≈ all 6,232" is a result about the published matrix under a 300-column budget that does not transfer to the curated cohort, which the sentence does not say |
| Results, Table 3 note: <!-- quoted:begin -->"Most of the feature families in Table 3 produced improvements of less than 0.02 in Spearman's ρ, whereas DNA thermodynamics and Family A produced substantially larger improvements"<!-- quoted:end --> | the mark, nothing else | the whole of Part 2 entry 4, now unmarked: the sentence is true of the seven families Table 3 shows (A, B, C, D, F, H and J) and silent about four more measured on the same file and protocol, which run +0.0455 to +0.1363 and beat every kept family except A and D |

## Part 5 — still worth swapping in

Tables 5 and 6 have been rewritten in the Doc, cell for cell, and the published-matrix exception is stated once in the Methods
(`EXTENSION_LOG.md` sections 74 and 75). Two items of that list are still open.

* **Table 7 could carry the third human design.** All three of this fork's human estimates run on one protocol -- same columns,
  same selector, same frozen champion, three seeds x five folds each, so only the partition differs
  (`compare/human_shape.py --protocols`, `human_protocol_compare.csv`): random rows **+0.0480** [+0.0417, +0.0544], identical
  20-mers kept together **+0.0226** [+0.0187, +0.0266], and locus-grouped at 10 kb **+0.0182** [+0.0108, +0.0255], ahead in 15,
  15 and 14 of 15 folds. The table has the first two. The third is the analogue of the whole-gene design of the *E. coli* work and
  the strictest partition this fork can build, and it sits *below* the marked sentence's +0.0226 rather than twice it.
* **Appendix G is an empty heading.** The figure this project would put there as Figure 1 -- the offset ladder beside the window
  ladder -- is regenerated from the three-seed files (`results/figures/p_fig1_reach.pdf`), with every point a 15-fold mean and no
  seed-41 cells left in panel b.
