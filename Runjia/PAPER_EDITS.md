# Edits the paper needs

The live paper is two tabs of the shared Doc: **Actual Report (Uncut)** and **Appendix**. A sentence in them that is wrong or
questionable carries a **♄** and nothing else, so that the paper's own text is never rewritten from this side; this file is where
the reason, the evidence and a suggested wording live. Every ♄ in the paper has an entry or a row here. Counted in the Doc at
13:48 on 7 December there are **11 in the report tab and four in the appendix** -- down from 16 and four earlier the same day:
two were cleared from this side on the user's instruction (Part 2, entries 2 and 3) and three more came off while their sentences
stayed as they were (Part 4).

Two exceptions to mark-only, both on the user's instruction: the Discussion's architecture sentence was edited in the Doc itself
(Part 1, entry 3), and the two marks of Part 2 entries 2 and 3 were removed. The teammate is editing the Doc between and during
these sessions -- they fixed two marked sentences, renamed one label and removed three marks -- so the counts above hold only for
the time they were taken, and what they did is recorded in place below.

Quoted paper text sits between `quoted` comments. The audit requires every number written in this file to appear in
`PROGRESS_REPORT.md`, `results/RESULTS.md`, `EXTENSION_LOG.md` or `README.md`, and recomputes each of them from its stored file
(`sgrna/paper/paper_marks.py` for the numbers behind a mark, the modules the source document already relies on for the rest); a number the paper got wrong cannot satisfy either rule, so quoted blocks are exempt.

## Part 1 — placed 7 December 2026, with the reason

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

### 2. True again since 7 December — Discussion, last paragraph; the mark should come off

<!-- quoted:begin -->
> The default and tuned configurations show a trade-off between predictive performance and computational costs, allowing users to
> prioritise either according to their computational resources and requirements.
<!-- quoted:end -->

Marked earlier on 7 December because the pair a user could download had become `facer` and `facer_light`, not the baseline and the
tuned configuration. The user then dropped `facer_light` and reinstated the baseline as `facer_default` (section 71 of
`EXTENSION_LOG.md`), so the sentence describes the release again: the two files are the default and tuned configurations, and the
trade-off is real in both directions -- the default is behind by 0.0143 [0.0111, 0.0174] rho on the 1,204 sealed genes and cheaper
to score (0.002 against 0.018 ms per guide at a batch of 100; 0.0048 against 0.0221 ms per guide on the design path at 100 kb).

**The mark is void and should be removed.** The Doc edit that removes it was refused by this session's permission classifier, so it
is the one change still outstanding from this side. Nothing in the sentence needs rewording.

**Worth one clause if the paragraph is revisited:** the default configuration is not library defaults (entry 1), so naming it
"the pre-tuning baseline" here would carry the trade-off without the misreading.
### 3. An architecture claim, rewritten in the Doc on 7 December — Discussion, fourth paragraph

The sentence read:

<!-- quoted:begin -->
> FACER's competitiveness against crisprHAL 2 demonstrates that carefully engineered genomic-context representations combined with
> gradient-boosted trees can achieve performance comparable or surpassing the deep-learning configurations evaluated.
<!-- quoted:end -->

As written it was a claim about architectures, where the project's own position is that the lead is a **product-level** claim: both
models at settings their own authors chose. It is not that crisprHAL 2 is untuned -- Browne et al. chose its learning rate, batch
size, epochs, input length and read-count cutoff by five-fold cross-validation, and its convolutional and recurrent sizes and
dropout come from the original crisprHAL -- nor that no counter-search was tried: three nested searches of crisprHAL 2 on our folds,
which also varied its architecture and regularisation, lifted it by **at most +0.0014** (the largest, 56 draws in 5.1 GPU-hours,
reached 0.6985 against the published 0.6971 and left tuned FACER ahead by +0.0227 in five folds of five). "comparable or
surpassing" also needed repair grammatically.

**Applied, at the user's instruction** (the only sentence of the paper edited from this side). It now reads:

<!-- quoted:begin -->
> FACER's competitiveness against crisprHAL 2 demonstrates that carefully engineered genomic-context representations combined with
> gradient-boosted trees can match or exceed the deep-learning configuration its authors chose. A nested search of crisprHAL 2's own
> hyperparameters on our folds, varying its architecture and regularisation as well as its learning rate, raised it by +0.0014
> (Appendix D.2), leaving FACER ahead, though no search of crisprHAL 2 reached the scale of the one behind FACER's own settings.
<!-- quoted:end -->

Appendix D.2 already carries that search and both its numbers, so the new sentence rests on the paper's own appendix. The mark is
gone. What remains open is scale and one split: FACER's search was 200 draws plus a five-family mix at 97-157 draws per fold, and
nothing has been searched on crisprHAL 2's *own* train/test partitions, the split the +0.0226 and +0.0286 head-to-head uses.

**If anyone asks what the most generous reading of a searched crisprHAL 2 would be:** the best configuration any of our searches
found scores 0.7051 against 0.6971 per fold (**+0.0080**; pooled +0.0072), and it was selected on a split that overlaps the folds it
is scored on, so it is an optimistic bound rather than a nested estimate. Even against it the *frozen* baseline leads by +0.0043
pooled.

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
(section 60 of `EXTENSION_LOG.md`).

### 1. Report, Methodology — the protocol sentence covers three of the tables

<!-- quoted:begin -->
> Five-fold cross-validation was performed with guides within the same gene assigned to the same fold, while intergenic guides were
> grouped into 100 kb genomic blocks. This was repeated across three random seeds unless otherwise stated.
<!-- quoted:end -->

True of Tables 3, 4 and 10. Nothing in the main text states the exceptions, and there are four:

| table | what its file holds |
|---|---|
| 2 and 9 | the published matrix on **five random-row folds over five seeds** (25 folds in `ablation_main.csv`; `interpret/representation.py`: "shuffled five-fold over rows, seeds 41 to 45") |
| 5 | **one seed** -- the `seeds` column of `flank_scale_summary.csv` is 1 for every window arm, against 3 for Table 4's reach ladder |
| 6 | **LightGBM**, not the XGBoost configuration described two sentences earlier, one fit per seed on the whole source screen (`transfer_model.csv`) |
| 7 | row 1 is five folds on one seed, row 2 is fifteen folds on three |

**Suggested:** keep the sentence for the protocol it describes, and add one clause naming the tables measured otherwise (the
published-matrix tables on random rows, the composition sweep on one seed, the transfer table under LightGBM).

### 2. Report, Methodology — the displacement sentence is right; one qualification

<!-- quoted:begin -->
> Family A features were recalculated from genomic sequences displaced by several specified distances from the original target
> sites, keeping guide-derived features and activity labels unchanged.
<!-- quoted:end -->

Accurate for the arm it describes (`interpret/flank_scale`, part `reach`: the protospacer, PAM and 1 kb of flank are cut from the
genome at the shifted position; the guide-derived columns and the labels are untouched). The one qualification is that at the two
smallest offsets the re-cut windows overlap the true ones by more than 99%, so Table 4's first two retention figures
(<!-- quoted:begin -->87.67% and 79.92%<!-- quoted:end -->) are near-arithmetic and the decay worth reading starts at 100 bp. This was a wording note, not a defect.
**Cleared in the Doc on 7 December, on the user's instruction.** The qualification above is left here for whoever writes the table
note; the sentence itself is accurate as it stands.

### 3. Report, Results (Table 3 note) — the pointer is now correct

<!-- quoted:begin -->
> Selected families are presented in Table 3, the rest are detailed in Appendix E.
<!-- quoted:end -->

Marked when the paper cited an Appendix E that did not exist. It exists now, and its Table 3.1 lists all eleven families.
**Cleared in the Doc on 7 December, on the user's instruction.** What the sentence still does not say is on what basis the
selection was made -- see the next entry, whose own mark the teammate has since removed (Part 4).

### 4. Report, Results (Table 3 note) — true of the table, false of the measurement

<!-- quoted:begin -->
> Most of the feature families in Table 3 produced improvements of less than 0.02 in Spearman's ρ, whereas DNA thermodynamics and
> Family A produced substantially larger improvements.
<!-- quoted:end -->

Table 3 shows A, B, C, D, F, H and J. The same file and protocol (`ablation_paper_folds_summary.csv`, whole-gene folds, 3 seeds x 5)
also hold four families the table omits: supercoiling **+0.1363**, DNA shape **+0.1174**, nucleoid **+0.0651** and transcription
**+0.0455**. Every one of them beats every family Table 3 keeps except A and D (the largest kept is binding energetics, **+0.0181**),
and two of them beat DNA thermodynamics itself (**+0.0972**). A reader of the main text is left believing that genomic context and
DNA thermodynamics are the only large families.

**Suggested:** either put K, I, E and G in Table 3, or say in the note that the four largest omitted families are between +0.045 and
+0.136 and are in Appendix E.2.

### 5. Report, Results (Table 6 note) — the retention percentage counts the training guides

<!-- quoted:begin -->
> A high percentage of predictive performance was retained across bacterial systems, suggesting that the predictive relationships
> learned by the models may not be restricted to a particular nuclease or bacterial species.
<!-- quoted:end -->

The eSpCas9 row's 87.9% divides the arriving rho on *all* target guides (**0.6891**) by the locally trained **0.7837** -- and the
eSpCas9 screen contains all 33,567 guides the model trained on. On the **25,922** guides absent from the SpCas9 screen the arriving
rho is **0.6615**, which is **84.4%** of the same denominator. The paragraph already quotes family A's increment on those guides
(+0.1030); it is the retention figure that is not computed there. Separately, the denominator is five random-row folds *inside* the
target screen while the numerator is one fit scored on the whole screen, so the ratio is not like-for-like.

**Suggested:** give the eSpCas9 row's retention on the absent guides (84.4%) beside the 87.9%, or add one clause saying the first
row shares its guides with the training set and the C. rodentium rows do not.

### 6. Report, Results (Table 7 note) — the smallest of three human estimates, and not the stated protocol

<!-- quoted:begin -->
> The grouped cross-validation, which prevented identical protospacer sequences from appearing in both training and test folds, gave
> a Δρ of +0.0226, indicating that genomic-context features also provide some predictive value in human sgRNA activity data, though
> the magnitude of improvement is considerably smaller than that observed in E. coli.
<!-- quoted:end -->

The grouping is the right instinct: 49% of the human rows have a twin (the matrix has 16,490 rows and 13,138 distinct 20-mers), so
the random-row row of Table 7 leaks. But three estimates exist and the sentence takes the smallest:

| protocol | base | base + A | Δρ |
|---|---|---|---|
| random rows, five folds on seed 41 | 0.3819 | 0.4343 | **+0.0525** (leaks: twins) |
| identical protospacer grouped, 3 seeds x 5 folds | 0.3063 | 0.3289 | **+0.0226** (the sentence) |
| whole genes held out -- the protocol the Methods state | <!-- quoted:begin -->0.2972<!-- quoted:end --> | <!-- quoted:begin -->0.3413<!-- quoted:end --> | <!-- quoted:begin -->+0.0441<!-- quoted:end --> (the paper's own Appendix F.6.3) |

Whole genes hold out the twins too (a twin sits at the same locus), so the third row is at least as strict as the second and nearly
twice the gain. Under human-fitted capacity the paper's Appendix F.6.1 has 0.4742 against 0.5011 again.

**Suggested:** quote the gene-grouped +0.0441 as the headline human figure, since it is the protocol the Methods describe, and keep
+0.0226 beside it as the identical-guide floor. "Considerably smaller than in E. coli" survives either way (+0.1612 there).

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

### 8. Report, Discussion — a hypothesis in a paragraph of results

<!-- quoted:begin -->
> However, deterministic transformations can still assist models in breaking down complex relationships, which could be particularly
> useful when training data is limited.
<!-- quoted:end -->

Nothing in this project measures it. The matched comparison -- 412 candidate columns against the published 6,232 -- was only ever
run at full size, where it is worth +0.00003. `sample_complexity.csv` does vary the training rows (4,000 to 26,853), but what
changes between its arms is the *model*, not the representation, so it cannot speak to this.

**Suggested:** mark it as a conjecture ("transformations of this kind may still help where training data is scarce, which this work
did not test"), or run the one experiment that would settle it: the 412-column and 6,232-column representations on the same folds at
4,000 and 8,000 training rows.

### 9. Report, Discussion — "most informative" is a ranking the data does not support

<!-- quoted:begin -->
> GC composition was observed to be the most informative descriptor of genomic composition across windows of approximately 150-500
> nt, while sgRNA activity dropped in AT-rich environments.
<!-- quoted:end -->

Against the purine and amino partitions, yes -- both are about -0.001 at every window. Against the four base fractions, no. The GC
row's 200 nt cell is the best of a 33-cell search on seed 41 (**+0.1063**, spread **0.0113** across its five folds) and was never
replicated; the only cell re-run on seeds 42 and 43 is 250 nt (**+0.1062**). On the one grid where both descriptors were scored, GC
is **+0.1048** and the four fractions **+0.1029** -- a gap of **+0.0019**, with per-fold spreads of **0.0108** and **0.0115**. The
Results sentence is careful ("GC fraction gave the largest predictive improvement at a window length of 200 nt"); the Discussion's
reads as a ranking over every descriptor, including the eight-column one it is tied with.

**Suggested:** "GC fraction accounts for the composition signal: the four individual base fractions do no better (+0.103 against
+0.106), and the purine and amino partitions do nothing."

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
