# Edits the paper needs

The live paper is two tabs of the shared Doc: **Actual Report (Uncut)** and **Appendix**. A sentence in them that is wrong or
questionable carries a **♄** and nothing else, so that the paper's own text is never rewritten from this side; this file is where
the reason, the evidence and a suggested wording live. Every ♄ in the paper has an entry or a table row here, newest
first; there are nine in the report tab and four in the appendix.

Quoted paper text sits between `quoted` comments. The audit requires every number written in this file to appear in
`PROGRESS_REPORT.md`, `results/RESULTS.md`, `EXTENSION_LOG.md` or `README.md`; a number the paper got wrong cannot satisfy that,
so quoted blocks are exempt and everything outside them is checked.

## Part 1 — placed 7 December 2026, with the reason

### 1. "Default FACER" is neither default nor a file anyone can download — Table 10, Table 11 and the Table 11 caption

<!-- quoted:begin -->
> Default FACER
<!-- quoted:end -->

Two separate problems behind one label.

- **It reads as "FACER at the library's default settings", and it is not.** Those settings -- 400 trees, depth 4, learning rate
  0.05, 300 columns -- were settled by one-knob-at-a-time sweeps before the 11 October freeze. XGBoost's own defaults are 100
  trees, depth 6, learning rate 0.3. The project calls this configuration the **frozen baseline** for exactly this reason.
- **No file has those settings any more.** Since 6 December the cheap model a reader can download is `facer_light` (300 trees,
  depth 3, learning rate 0.12, 300 columns; 351,942 bytes), which the 1,204 sealed genes cannot separate from the baseline
  (-0.0010 [-0.0029, +0.0010] rho) at 1.51 times less scoring cost. The baseline survives as a configuration on record, which is
  the right thing for Tables 10 and 11 to measure -- they are out-of-fold measurements, and a shipped file is trained on every
  curated guide and so can carry no held-out number -- but the name should not imply a download.

**Suggested:** rename the row *FACER (pre-tuning baseline)* in both tables, and add one clause in the Methods saying the baseline
is the configuration this work froze on 11 October rather than library defaults. If the caption is to name what a reader
downloads, the two released files are `facer` (the tuned configuration, 10,454,987 bytes) and `facer_light` (351,942 bytes).

**Not an error:** Table 11's rows are configurations, and its three source files (`cost_repeats_inference.csv`,
`cost_repeats_fit.csv`, `model_size.csv`) measure configurations, so the table is consistent with the accuracy rows beside it.
Since 7 December the tuned row is also exactly what ships, settings and all.

### 2. The two released models are no longer the two the Discussion offers — Discussion, last paragraph

<!-- quoted:begin -->
> The default and tuned configurations show a trade-off between predictive performance and computational costs, allowing users to
> prioritise either according to their computational resources and requirements.
<!-- quoted:end -->

The pair a user chooses between is `facer` and `facer_light`, not the baseline and the tuned configuration. The trade-off also has
a different shape than the sentence implies: `facer_light`'s settings were chosen *under a cost constraint*, so it is 1.51 times
cheaper than the baseline at a sealed-gene difference whose interval contains zero, while sitting 0.0138 rho below the tuned
configuration on the 15 standard folds.

**Suggested:** "FACER is released in two forms: the tuned model, and a cheaper model whose settings were chosen under a cost
constraint (300 trees at depth 3), which scores 1.51 times faster than the pre-tuning baseline for a sealed-gene difference of
-0.0010 [-0.0029, +0.0010] rho and sits 0.0138 rho below the tuned model on the 15 standard folds."

### 3. An architecture claim the project has not tested — Discussion, fourth paragraph

<!-- quoted:begin -->
> FACER's competitiveness against crisprHAL 2 demonstrates that carefully engineered genomic-context representations combined with
> gradient-boosted trees can achieve performance comparable or surpassing the deep-learning configurations evaluated.
<!-- quoted:end -->

As written this reads as a claim about architectures, and the project's own position is that the lead is a **product-level**
claim: both models at settings their own authors chose. It is not that crisprHAL 2 is untuned -- Browne et al. chose its learning
rate, batch size, epochs, input length and read-count cutoff by five-fold cross-validation (its convolutional and recurrent sizes
and dropout come from the original crisprHAL) -- nor that no counter-search was tried: three nested searches of crisprHAL 2 on
these folds, which also varied its architecture and regularisation, lifted it by **at most +0.0014** (the largest, 56 draws in
5.1 GPU-hours, reached 0.6985 against the published 0.6971 and left tuned FACER ahead by +0.0227 in five folds of five). What is
missing is only scale and one split: FACER's own search was 200 draws plus a five-family mix at 97-157 draws per fold, and a
search on crisprHAL 2's *own* train/test partitions -- the split the +0.0226 and +0.0286 head-to-head uses -- has not been run.
"comparable or surpassing" also needs repair grammatically.

**Suggested:** "... can match or exceed crisprHAL 2 at the settings its authors chose. Searches of crisprHAL 2 on these folds,
which also varied its architecture and regularisation, lifted it by at most +0.0014, though none reached the scale of the search
behind FACER's own settings."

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

### 5. Three copy-editing errors

| where | what it says | what it should say |
|---|---|---|
| Introduction, third paragraph | <!-- quoted:begin -->"One such sourcesource of additional information"<!-- quoted:end --> | "One such source of additional information" |
| Methodology, reconstruction paragraph | <!-- quoted:begin -->"records the electron count of the nucleotide at each position, which can be used to reconstruct corresponds uniquely to each possible nucleotide"<!-- quoted:end --> | two sentences spliced together; intended: the electron count corresponds uniquely to each nucleotide, so the sequence can be reconstructed from it |
| Results, information-content section | <!-- quoted:begin -->"resulted in a negligible difference in predictive performance of Δρ = 0.00003 in predictive performance"<!-- quoted:end --> | "in predictive performance" appears twice; keep one |

## Part 2 — marks placed in earlier sessions, reason not recorded

The log does not record why each of these was marked, so the entry is **the check to run**, not a verdict. One earlier mark has
already been cleared: Table 10's lead sentence was marked for saying "five matched gene-grouped validation folds using the same
seed", and the sentence now states the 15-fold protocol (section 60 of `EXTENSION_LOG.md`).

| # | tab, location | the marked sentence, in short | what to check it against |
|---|---|---|---|
| 1 | Report, Methodology | "Five-fold cross-validation was performed with guides within the same gene assigned to the same fold..." | the standard protocol: whole genes held out, three seeds x five folds, column selection refitted inside each training fold, intergenic guides in 100 kb blocks (`harness/grouped_folds.py`) |
| 2 | Report, Methodology | "Family A features were recalculated from genomic sequences displaced by several specified distances..." | the shift null as run: the flank anchor moves, the guide-derived columns and the labels do not (`flank_scale.csv`, Appendix E.4) |
| 3 | Report, Results (Table 3 note) | "Selected families are presented in Table 3, the rest are detailed in Appendix E." | which families the Doc actually keeps, and whether the appendix letter is right |
| 4 | Report, Results (Table 3 note) | "Most of the feature families in Table 3 produced improvements of less than 0.02..." | the family increments in `results/RESULTS.md` and Appendix E.1 (two families exceed it; the wording should say which) |
| 5 | Report, Results (Table 6 note) | "A high percentage of predictive performance was retained across bacterial systems..." | the transfer table's own retention figures, and whether "high percentage" is the right summary for a row that keeps 87.9% |
| 6 | Report, Results (Table 7 note) | "The grouped cross-validation, which prevented identical protospacer sequences from appearing in both training and test folds..." | the human arm's duplicate structure: the matrix has repeated guides, the grouping is by identical protospacer, and the project's own note is that these figures rest on a non-deduplicated matrix |
| 7 | Report, Results (Table 8 note) | "However, including Family A changed the direction of the observed correlation..." | the cross-kingdom numbers have no intervals; a sign change on correlations this small may not be a finding |
| 8 | Report, Discussion | "However, deterministic transformations can still assist models in breaking down complex relationships..." | this is a hypothesis, not a result of this work; it should read as one |
| 9 | Report, Discussion | "GC composition was observed to be the most informative descriptor of genomic composition across windows of approximately 150-500 nt..." | the window sweep: the maximum is at 200 nt, with everything from 150 to 500 nt within 0.01 of it |
| 10 | Report, Discussion | "Local genomic composition may affect DNA flexibility, stability and structural properties..." | mechanism, offered as speculation; check it is framed as such and that the paper's shape and stiffness nulls are not contradicted |
| 11 | Report, Discussion | "Family A's relatively better transfer performance suggests that certain contextual relationships may be more conserved..." | same as #7: the absolute correlations are too low to carry it |
| 12 | Appendix E.4 | "Family A was rebuilt at a genomic coordinate shifted by X bp from the true cut site." | same as #2 |
| 13 | Appendix E.6, E.7 | "Table 3.5. GC strata of protospacer", "Table 3.6. Controls" | table numbering: the appendix numbers tables 1, 3, 4.4, 3.5, 3.6 in different schemes |

## Part 3 — consistency to settle, not marked

- **The lowest flank-GC decile is computed twice, with different answers.** The paper quotes a mean activity of -3.154 and a gap
  of about 3.16 units, which is `signal_decile.csv` exactly. `PROGRESS_REPORT.md` quotes -3.09 and a gap of 3.10 [-3.37, -2.78]
  from a second module (`hypotheses_followup_concentration.csv`). Both are audited against their own file, so neither is stale;
  the same quantity simply comes out slightly differently from two code paths. The paper's figure is the one tied to the decile
  table it describes. Worth deciding which number the project quotes, and saying so once.
