# Edits the paper needs

The live paper is two tabs of the shared Doc: **Actual Report (Uncut)** and **Appendix**. A sentence in them that is wrong or
questionable carries a **♄** and nothing else, so that the paper's own text is never rewritten from this side; this file is where
the reason, the evidence and a suggested wording live. Every ♄ in the paper has an entry or a row here. Counted in the Doc at 20:58 on 7 December there are **five in the report tab and
four in the appendix** -- down from 16 and four earlier the same day. Five came off at 13:48 (two cleared from this side on the
user's instruction, Part 2 entries 2 and 3; three the teammate removed, Part 4), five more at 19:53, after the
re-measurements of Part 5 answered what they were pointing at (Part 6), and the sixth at 20:58, when the edit of Part 7 stated
the exception it was pointing at.

Three exceptions to mark-only, all on the user's instruction: the Discussion's architecture sentence was edited in the Doc itself
(Part 1, entry 3), the two marks of Part 2 entries 2 and 3 were removed, and Tables 5 and 6, the two numbers the paragraph under
Table 6 repeats from it, and the Methods protocol sentence were rewritten in the Doc (Part 7). The teammate is editing the Doc between and during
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

**The mark is void, and was removed from the Doc at 19:53 on 7 December** (the earlier attempt was refused by this session's
permission classifier). Nothing in the sentence needed rewording.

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

True of Tables 3, 4 and 10. Nothing in the main text stated the exceptions, and there were four. **Three of them were re-measured
on 7 December so that the sentence covers them too**; what is left is one deliberate departure, and it is about the partition
rather than the repeat count:

| table | what its file held | what it holds since 7 December |
|---|---|---|
| 2 and 9 | the published matrix on **five random-row folds over five seeds** (25 folds in `ablation_main.csv`; `interpret/representation.py`: "shuffled five-fold over rows, seeds 41 to 45") | unchanged, and this one is deliberate: five seeds is more replication than the sentence promises, and the random-row partition is the design of the matrix's own paper and of the program Table 9 compares against, so re-partitioning by gene would make the comparison incomparable rather than stricter |
| 5 | **one seed** -- the `seeds` column of `flank_scale_summary.csv` was 1 for every window arm, against 3 for Table 4's reach ladder | **three seeds, 15 folds, every arm of parts `window` and `partition`**, each gain paired fold by fold against the 20-mer with a 95% interval; the five finer GC windows (75 to 400 nt), which existed only as seed-41 cells of the asymmetric search, were added so the ranking among windows rests on three partitions |
| 6 | **LightGBM**, not the XGBoost configuration described two sentences earlier, and a ratio of two numbers from different fits (`transfer_model.csv`) | **the XGBoost champion, three seeds, local and arriving scored on the same held-out rows** (`transfer.py --retention`, `transfer_retention.csv`), so each retention percentage is a paired quantity with an interval |
| 7 | row 1 is five folds on one seed, row 2 is fifteen folds on three | **all three human designs on three seeds x five folds** (`human_protocol_compare.csv`), so the three Delta-rho values differ by partition alone -- see entry 6 |

**Suggested:** keep the sentence, and replace "unless otherwise stated" with the one real exception: that the published-matrix
tables (2 and 9) use the random-row five-fold partition of the matrix's own paper, over five seeds.

**Done in the Doc at 20:58 on 7 December** (Part 7), with one change to the suggestion: "unless otherwise stated" was kept rather
than replaced, because the crisprHAL 2 head-to-heads behind Tables 10 and 11 are still one seed by design, so the sentence would
over-claim without it. The mark is off.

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
also hold four families the table omits: supercoiling **+0.1363** [+0.1311, +0.1416], DNA shape **+0.1174** [+0.1115, +0.1232],
nucleoid **+0.0651** [+0.0605, +0.0698] and transcription **+0.0455** [+0.0420, +0.0490]. Every one of them beats every family
Table 3 keeps except A and D (the largest kept is binding energetics, **+0.0181** [+0.0153, +0.0209]), and two of them beat DNA
thermodynamics itself (**+0.0972** [+0.0920, +0.1023]); the intervals are the paired t over each family's own 15 folds. A reader of the main text is left believing that genomic context and
DNA thermodynamics are the only large families.

**Suggested:** either put K, I, E and G in Table 3, or say in the note that the four largest omitted families are between +0.045 and
+0.136 and are in Appendix E.2.

### 5. Report, Results (Table 6 note) — the retention percentage counts the training guides

**Mark removed at 19:53 on 7 December**: the paired measurement below answers the sentence, which claims only that a high
percentage is retained across bacterial systems -- true on the strictest reading (85.0% on the guides the arriving model never
saw, 91.5% and 89.2% in the two sequence-disjoint directions). The suggestion at the end still stands as an improvement to the
*table*, not as a defect in the sentence.

<!-- quoted:begin -->
> A high percentage of predictive performance was retained across bacterial systems, suggesting that the predictive relationships
> learned by the models may not be restricted to a particular nuclease or bacterial species.
<!-- quoted:end -->

**Re-measured on 7 December; the defect is real and now has an interval.** As written, the eSpCas9 row's 87.9% divided the
arriving rho on *all* target guides (**0.6891**) by the locally trained **0.7837** -- and the eSpCas9 screen contains all 33,567
guides the model trained on. Two things were wrong with that ratio: the numerator counted guides the arriving model had seen, and
the denominator came from five random-row folds *inside* the target screen while the numerator was one fit scored on the whole
screen, so the two sides never saw the same rows.

Both are fixed by measuring local and arriving on the same held-out rows of the target's own grouped folds, three seeds x five
folds, the XGBoost champion on both sides (`transfer.py --retention`, `results/transfer_retention.csv`):

| eSpCas9 rows scored | local rho | arriving rho | retained |
|---|---:|---:|---|
| all held out (11,898 per fold) | 0.7888 | 0.6936 | **87.9%** [87.8, 88.0] |
| only the guides absent from the SpCas9 screen (5,184 per fold) | 0.7843 | 0.6664 | **85.0%** [84.7, 85.2] |

The paper's figure survives as the all-rows number (87.9% both ways), and the shared library is worth **2.96 points** [2.67,
3.24] of it, ahead in 15 of 15 folds. Family A's increment on the guides the source never saw is **+0.1031** [+0.1009, +0.1053],
against +0.0950 [+0.0918, +0.0983] on all of them, so the share does not rest on the shared guides -- and on those unseen guides
the flank features raise retention from 82.1% to 85.0%, a paired **+2.8 points** [+2.5, +3.2]. The *C. rodentium* rows need no
such split: 25,209 of 25,210 of their guides are absent from the source library, so the two measurements coincide to four
decimals (91.5% [90.9, 92.2]).

**Suggested:** give the eSpCas9 row's retention on the absent guides (85.0%) beside the 87.9%, and one clause saying the first row
shares its guides with the training set while the C. rodentium rows do not.

### 6. Report, Results (Table 7 note) — the smallest of three human estimates, and not the stated protocol

**Mark removed at 19:53 on 7 December**: re-measured on one protocol, +0.0226 is the larger of the two strict estimates this
fork can make, not the smallest of three, so the sentence is defensible as written.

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

**Re-measured on 7 December, and the suggestion below is withdrawn.** All three of this fork's human estimates now run on one
protocol -- same columns, same selector, same frozen champion, three seeds x five folds each, so only the partition differs
(`compare/human_shape.py --protocols`):

| the partition | base | base + A | increment | folds ahead |
|---|---:|---:|---:|---:|
| random rows | 0.3807 | 0.4287 | **+0.0480** [+0.0417, +0.0544] | 15 of 15 |
| identical 20-mers kept together | 0.3063 | 0.3289 | **+0.0226** [+0.0187, +0.0266] | 15 of 15 |
| locus-grouped, 10 kb (the analogue of the whole-gene design) | 0.2987 | 0.3169 | **+0.0182** [+0.0108, +0.0255] | 14 of 15 |

The locus clusters are gene-scale and hold the twins as well: 1,324 clusters over the 16,490 located guides, median 10 guides
each, and none of the 4,201 repeated 20-mers is split across two of them. So the strictest partition this fork can build gives
**+0.0182**, *below* the marked sentence's +0.0226 rather than twice it, and the two agree inside their intervals.

**What the +0.0441 is.** It is one seed and five folds of a teammate's own pipeline (`folds_hdisc_grp_base{,A}_gene.csv`,
0.2972 -> 0.3413, +0.0441 [+0.0247, +0.0636]), with its own cohort, its own family A build and its own selection, in which 46
to 58 of the selected columns are family A's. Its random-row companion is +0.0525 [+0.0475, +0.0574], level with the
random-row row above, so the two pipelines agree where the partition agrees. Which of gene labels, row set, column count or
the single seed produces the rest is not settled, and this fork cannot settle it: it has no human gene annotation.

**Suggested:** the marked sentence is defensible as written -- +0.0226 is not the smallest of three strict estimates, it is the
larger of the two that this fork measures on one protocol. Add the interval and the fold count ("+0.0226 [+0.0187, +0.0266],
15 of 15 folds") and, if the paper keeps its Appendix F.6.3 figure, say there that it is one seed of a different pipeline
rather than the same measurement under a stricter grouping. "Considerably smaller than in E. coli" stands either way
(+0.1612 [+0.1556, +0.1669] there).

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

**Mark removed at 19:53 on 7 December**: the experiment was run and the sentence holds -- a reduced deterministic
representation is worth +0.0076 rho at 4,000 training rows and nothing at full size.

<!-- quoted:begin -->
> However, deterministic transformations can still assist models in breaking down complex relationships, which could be particularly
> useful when training data is limited.
<!-- quoted:end -->

Nothing in this project measures it. The matched comparison -- 412 candidate columns against the published 6,232 -- was only ever
run at full size, where it is worth +0.00003. `sample_complexity.csv` does vary the training rows (4,000 to 26,853), but what
changes between its arms is the *model*, not the representation, so it cannot speak to this.

**Run on 7 December, and the sentence is right where it matters.** The experiment this entry asked for -- the two
representations on the same folds at 4,000 and 8,000 training rows -- is `interpret/representation.py --scarce`: nested subsets
of each fold's own training pool, 300 columns selected inside each subset, champion XGBoost, the 25 random-row folds of the
published matrix, paired fold by fold.

| training rows | 412 portable columns | all 6,232 | difference | folds ahead |
|---:|---:|---:|---:|---:|
| 4,000 | 0.4906 | 0.4831 | **+0.0076** [+0.0052, +0.0099] | 21 of 25 |
| 8,000 | 0.5164 | 0.5156 | +0.0007 [-0.0021, +0.0035] | 15 of 25 |
| 11,104 (the whole pool) | 0.5255 | 0.5277 | **-0.0022** [-0.0044, +0.0001] | 8 of 25 |

So the smaller representation **is** worth something when rows are scarce, and the advantage is gone by 8,000 rows and
reversed on the full pool. The Discussion's instinct holds; what was wrong was presenting it as established when the only
measurement was at full size, where the difference is +0.00003.

**Suggested:** keep the sentence and give it the number -- "a reduced deterministic representation of 412 columns is worth
+0.008 rho over the full 6,232 at 4,000 training rows, and nothing at full size" -- or, if the Discussion is to stay free of
new results, cite the experiment and drop "could be".

### 9. Report, Discussion — "most informative" is a ranking the data does not support

**Mark removed at 19:53 on 7 December**: on three seeds GC does beat the other partitions and the four base fractions, and the
150-500 nt range is exactly right; what the data does not resolve is which cell inside that plateau is best, which the sentence
does not claim.

<!-- quoted:begin -->
> GC composition was observed to be the most informative descriptor of genomic composition across windows of approximately 150-500
> nt, while sgRNA activity dropped in AT-rich environments.
<!-- quoted:end -->

**Re-measured on 7 December, and the sentence now has the evidence it needed -- with one qualification left.** When this entry was
written the GC row's 200 nt cell was the best of a 33-cell search on seed 41 (**+0.1063**, margin over the 250 nt cell **+0.0015**
on those five folds) and had never been replicated, and the four base fractions had been scored only on the coarse grid. Both halves
of the ranking are now on the standard protocol -- every window arm has three seeds, 15 folds, paired fold by fold (the five finer
windows, 75 to 400 nt, were added to part `window` of `flank_scale.py` for exactly this reason):

| the ranking the sentence asserts | measured on 15 folds |
|---|---|
| GC over the purine and amino partitions | holds, emphatically: the 28 partition arms span **-0.0006 to +0.0006** and every one of their intervals contains zero |
| GC over the four base fractions | holds, narrowly: GC leads at eight of the nine windows they share, by **+0.0024 to +0.0041** with intervals clear of zero (**+0.0008** [-0.0008, +0.0025] at 1,000 nt, the ninth) |
| "approximately 150-500 nt" | holds: six windows lie within 0.01 of the top, and they are exactly 150, 200, 250, 300, 400 and 500 nt |
| the maximum is at 200 nt | **not resolved**: 200 nt is the highest (**+0.1062**) but beats 250 nt (**+0.1057**) by only **+0.0005** [-0.0004, +0.0013], in 10 of 15 folds |

So "most informative descriptor" is defensible as a statement about *which variable* (GC, not purine, amino or the four fractions
separately), and the window range is right. What the data still does not support is a best cell inside the plateau; the Results
sentence's "at a window length of 200 nt" is the highest cell rather than a resolved optimum.

**Suggested:** keep the sentence and add the plateau's own wording -- "GC fraction accounts for the composition signal: the four
individual base fractions do no better (+0.103 against +0.106) and the purine and amino partitions do nothing, with the gain flat
to within 0.01 from 150 to 500 nt."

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

## Part 5 — the numbers to swap in, table by table (7 December)

Four of the paper's tables were measured on a protocol the Methods sentence does not describe (Part 2, entry 1). Three have now
been re-measured on the standard one, so this is the cell-level replacement list, read against the Doc as it stood at 17:16 on
7 December. Most cells do not move: the re-measurement mostly confirms the paper and supplies the interval it lacked.

**Table 5 — every cell survives; only the protocol line changes.** On three seeds and 15 folds each (`flank_scale.csv`, parts
`window` and `partition`):

| the Doc's cell | measured on 15 folds | verdict |
|---|---|---|
| GC fraction, best window **200** nt, max Δ **+0.106** | best of 14 windows is 200 nt, **+0.1062** [+0.1008, +0.1115] | unchanged; add the interval |
| Purine fraction, best window "-", max Δ "≈ 0" | 14 windows spanning -0.0006 to +0.0002, every interval containing zero | unchanged |
| Amino-base fraction, "-", "≈ 0" | 14 windows spanning -0.0006 to +0.0006, every interval containing zero | unchanged |
| Individual nucleotide fractions, best window **250** nt, max Δ **+0.103** | best of nine windows is 250 nt, **+0.1027** | unchanged |
| the text's "within 0.01 of the maximum across window lengths of 150-500 nt" | the six windows within 0.01 of the top are exactly 150, 200, 250, 300, 400 and 500 nt | unchanged |
| the text's "declining to +0.042 at 5,000 nt" | **+0.0423** [+0.0365, +0.0481] | unchanged |
| the text's "around two-thirds of the predictive gain achieved by the full Family A representation" | 66% of +0.1608 | unchanged |

What to add rather than change: the sweep is now three seeds, and the four-fraction row is behind GC at eight of the nine windows
they share with intervals clear of zero, so "individual nucleotide fractions do no better" is now measured rather than assumed
(entry 9). The one claim that does not survive is the one the table does not make: *which* cell inside the 150-500 nt plateau is
best (200 over 250 nt is +0.0005 [-0.0004, +0.0013]).

**Table 6 — the four values per row change by less than half a point, and each gains an interval.** Paired on the same held-out
rows, three seeds, the XGBoost champion on both sides (`transfer_retention.csv`):

| transfer | the Doc's row | measured, paired |
|---|---|---|
| *E. coli* SpCas9 → eSpCas9 | 0.689 / 0.784 / 87.9 / +0.098 | **0.6936** / **0.7888** / **87.9%** [87.8, 88.0] / **+0.0950** [+0.0918, +0.0983] |
| *E. coli* SpCas9 → *C. rodentium* | 0.698 / 0.766 / 91.1 / +0.072 | **0.6984** / **0.7630** / **91.5%** [90.9, 92.2] / **+0.0725** [+0.0646, +0.0804] |
| *C. rodentium* → *E. coli* | 0.628 / 0.708 / 88.7 / +0.149 | **0.6289** / **0.7051** / **89.2%** [88.8, 89.6] / **+0.1423** [+0.1327, +0.1520] |
| a row the table does not have | — | eSpCas9, only the guides absent from the SpCas9 library: **0.6664** / **0.7843** / **85.0%** [84.7, 85.2] / **+0.1031** [+0.1009, +0.1053] |

The paragraph's own figure for the overlapping guides ("25,922 eSpCas9 guides that were absent from the original SpCas9 dataset
were also evaluated, obtaining a Δρ of +0.103") is confirmed exactly: +0.1031 [+0.1009, +0.1053]. What the marked sentence still
needs is the fourth row above, which is entry 5.

**Table 7 — the two rows stand and a third is available.** Entry 6 has the ladder: random rows +0.0480 [+0.0417, +0.0544],
identical 20-mers kept together +0.0226 [+0.0187, +0.0266], locus-grouped +0.0182 [+0.0108, +0.0255], all on three seeds × five
folds of one pipeline.

**Tables 2 and 9 need no re-measurement.** They run five seeds, which is more replication than the Methods sentence promises; the
random-row partition is the design of the matrix's own paper and of the program Table 9 compares against (entry 1).

**Figures.** Appendix section G ("G. Figures") is an empty heading in the Doc. The figure this project would put there as
Figure 1 — the offset ladder beside the window ladder — is regenerated from the three-seed files
(`results/figures/p_fig1_reach.pdf`), with every point now a 15-fold mean and no seed-41 cells left in panel b.

## Part 6 — five marks cleared at 19:53 on 7 December, because the runs answered them

The user: "remove markers from the docs where appropriate, if they've been addressed by this set of runs." Each sentence below was
re-read against the measurement that now exists, and the ♄ (and nothing else) was deleted from the Doc; the entries above keep the
reasoning and whatever improvement is still worth making. Six marks remained in the report tab and four in the appendix at that
count -- five and four after Part 7.

| sentence (report tab) | the entry | what answered it |
|---|---|---|
| "A high percentage of predictive performance was retained across bacterial systems…" | Part 2, entry 5 | the paired retention in all three directions, including 85.0% [84.7, 85.2] on the eSpCas9 guides the arriving model never saw |
| "The grouped cross-validation… gave a Δρ of +0.0226…" | Part 2, entry 6 | the three human designs on one protocol: +0.0226 is the larger of the two strict estimates, not the smallest of three |
| "However, deterministic transformations can still assist models… when training data is limited." | Part 2, entry 8 | the scarce-data test: +0.0076 [+0.0052, +0.0099] at 4,000 training rows, nothing at full size |
| "GC composition was observed to be the most informative descriptor… across windows of approximately 150–500 nt…" | Part 2, entry 9 | the 14-window sweep on three seeds: GC beats purine, amino and the four base fractions, and the plateau is exactly 150–500 nt |
| "The default and tuned configurations show a trade-off between predictive performance and computational costs…" | Part 1, entry 2 | `facer_light` was dropped on 7 December, so the released pair is again the default and tuned configurations (this one was already void; the Doc edit had been refused earlier in the session) |

**Not cleared at 19:53, and what became of it.** The Methodology protocol sentence (Part 2, entry 1) kept its mark at that count:
three of its four exceptions were gone, but the published-matrix tables still used a partition the main text did not name. The
disclaimer of Part 7 named it at 20:58 and the mark came off then. The Table 8 sign change (entry 7), the
cross-kingdom sentence (entry 11), the structural mechanism (entry 10), the two Table 11 marks (Part 1, entry 1) and the four
appendix marks are untouched by these runs. The appendix's "proxy for coding-strand / purine context" sentence is if anything
better supported as a defect now: purine partitions carry nothing at any of 14 windows.

## Part 7 — Tables 5 and 6 and the protocol sentence, rewritten in the Doc at 20:58 on 7 December

The user: "update the paper doc's table 5 and 6 with the new numbers. make 1 disclaimer for the published-matrix tables." The
third and fourth exceptions to mark-only. The replacement list of Part 5 was applied cell by cell to the live report tab; a
block-level diff of the Doc before and after shows exactly five changed blocks and nothing else moved, in either live tab.

**Table 5 — the measured cells.** The window lengths were already right and were not touched.

| cell | was | is |
|---|---|---|
| GC fraction, maximum Δρ | `+0.106` | `+0.1062 [+0.1008, +0.1115]` |
| Purine fraction, maximum Δρ | `≈ 0` | `≈ 0 (all arms −0.0006 to +0.0002)` |
| Amino-base fraction, maximum Δρ | `≈ 0` | `≈ 0 (all arms −0.0006 to +0.0006)` |
| Individual nucleotide fractions, maximum Δρ | `+0.103` | `+0.1027 [+0.0973, +0.1081]` |

The two `≈ 0` cells carry the span of their own fourteen arms, recomputed from `flank_scale_summary.csv` for the cell; the report
quotes the span over both families at once (−0.0006 to +0.0006 over 28 arms), which would have overstated the purine row's upper
end.

**Table 6 — all twelve cells, and the two numbers the paragraph repeats from them.**

| transfer | was | is |
|---|---|---|
| *E. coli* SpCas9 → eSpCas9 | 0.689 / 0.784 / 87.9 / +0.098 | 0.6936 / 0.7888 / 87.9 [87.8, 88.0] / +0.0950 [+0.0918, +0.0983] |
| *E. coli* SpCas9 → *C. rodentium* | 0.698 / 0.766 / 91.1 / +0.072 | 0.6984 / 0.7630 / 91.5 [90.9, 92.2] / +0.0725 [+0.0646, +0.0804] |
| *C. rodentium* → *E. coli* | 0.628 / 0.708 / 88.7 / +0.149 | 0.6289 / 0.7051 / 89.2 [88.8, 89.6] / +0.1423 [+0.1327, +0.1520] |

In the paragraph below the table, "(Δρ = +0.149)" became "(Δρ = +0.1423)" to match the row it quotes, and the absent-guide
sentence's "a Δρ of +0.103" became "a Δρ of +0.1031 [+0.1009, +0.1053] and retaining 85.0% [84.7, 85.2] of the locally trained
correlation" -- the fourth row of Part 5's table, which is what entry 5 asked for.

**The fourth row, added at 21:17 on the user's instruction** ("add it as a row"). `insertTableRow` below the eSpCas9 row, then
the five cells filled and set to Times New Roman 12 to match the rest (an inserted row's cells start on the document's default
style, not the table's):

| the new row | arriving ρ | local ρ | retained | of which family A |
|---|---|---|---|---|
| *E. coli* SpCas9 → *E. coli* eSpCas9, guides absent from the SpCas9 library | 0.6664 | 0.7843 | 85.0 [84.7, 85.2] | +0.1031 [+0.1009, +0.1053] |

With four rows under it, the paragraph's "Family A contributed positively in all three transfer experiments" would have counted
the rows wrongly -- the new row is the first row's transfer scored on a subset of its test rows, not a fourth transfer -- so it
now reads "in every row above". The sentence that quotes the same figures stays, because it carries what the row label cannot:
that the subset is the 25,922 eSpCas9 guides absent from the SpCas9 screen. This is what entry 5 asked for, in the table rather
than only in the prose; the shared-library inflation (2.96 points [2.67, 3.24] of retention) is now visible as the gap between
rows 1 and 2.

**The one disclaimer.** Added to the Methods protocol sentence:

<!-- quoted:begin -->
> The one deliberate departure is every analysis of the published feature matrix of Noshay et al. (2023) (Tables 2 and 9, and
> Appendix Table 3), which keeps that matrix's own protocol of shuffled five-fold cross-validation over rows repeated across five
> random seeds, since re-partitioning those folds by gene would make the comparison with the published model incomparable rather
> than stricter.
<!-- quoted:end -->

Appendix Table 3 is named with the two main-text tables because it is the same runs (`ablation_main.csv`, which the appendix's own
note calls "also the FACER row of Table 9"). "Unless otherwise stated" was kept in front of it, against entry 1's suggested
wording, because Tables 10 and 11 are still one seed by design. With the exception stated, that sentence's ♄ came off.

**Still open after this edit.** The ranking inside the 150-500 nt plateau (entry 9's remaining half: 200 over 250 nt is
+0.0005 [-0.0004, +0.0013]) is a claim the table does not make and the paper's text does not either, so nothing in the Doc needs
it. Tables 2 and 9 keep their five-seed random-row folds, now stated. The Table 8 sign change (entry 7), the cross-kingdom
sentence (entry 11), the structural mechanism (entry 10), the two Table 11 marks (Part 1, entry 1) and the four appendix marks are
untouched by this edit.
