# Extension work: 3D structure and nuclease information (private-fork experiments)

> `REMOVED.md`, which several sections below cite, was deleted on 1 December 2026: it is in git history (`git log --diff-filter=D -- Runjia/REMOVED.md`; its last version is `git show <that commit>^:Runjia/REMOVED.md`), what it said about files that stay although they look removable is now the table "What looks removable and is kept" in `CODE_MAP.md`, and doc_refs reads deleted paths from `git log --diff-filter=D`.

> **Finding numbers in this log are those of 20 November 2026 and are not rewritten, because the log is a record of what was
> believed when.** On 22 November the report was reorganised: the old **Finding 7** (the comparison with crisprHAL 2) is the first
> section of **Part 5**; the old **Finding 8** (shape and 3D) is **Appendix B4**; the old **Finding 9** (nuclease) was removed
> (`REMOVED.md`); the old **Finding 10** is now **Finding 7**. Findings 1–6 are unchanged.

Everything here lives in the fork, outside the frozen pipeline. The code is organised by function across `Runjia/sgrna/` (it lived in `sgrna/post_freeze/` until 22 Nov);
results are `Runjia/results/`. The frozen modules are imported, never edited. The shared
repository (smal-boi/RSI-Crispr) is untouched.

This file is the running record: what was run, what it showed, and the inference drawn, with each
inference marked **verified**, **partly verified** or **open**, and the check that decided it.
The report (`PROGRESS_REPORT.md`) carries only what survived.

## 0. Provenance of the data used

| data | source | how obtained | what it is |
|---|---|---|---|
| Cas9-variant activity, 40,128 targets x 9 nucleases | Kim et al. 2020, Nat Biotechnol 38:1328, Supplementary Table 6 (`41587_2020_537_MOESM10_ESM.xlsx`) | publisher static content, 6.4 MB | the sheet lumps four kinds of column: the 30-mer input, a library covariate (tRNA-N20 vs (G/g)N19 sgRNA), the authors' train/test flag, nine outcome columns |
| PAM profiles of the nine nucleases | same paper, Supplementary Table 7 (`MOESM7`) | same | mean indel frequency for each of 256 four-nucleotide PAMs per nuclease |
| pentamer DNA-shape table | DNAshapeR (Chiu et al. 2016) `src/TableCompiler.cpp`, GitHub TsuPeiChiu/DNAshapeR | read as text, parsed with a regex; no code from the repository was run | 512 pentamers x 90 numbers; lumps MC, X-ray and MD sources and means, sds and counts (see `ext/dnashape.py`) |
| R-loop complex structure | PDB 5F9R (Jiang et al. 2016), RCSB | `files.rcsb.org/download/5F9R.pdb` | Cas9 (chain B), sgRNA (A), target strand (C), non-target strand (D) |
| curated E. coli cutting cohort | crisprHAL curated 33,567 guides, already in the project | -- | the cohort every cutting-side number in the report uses |

Deep DNAshape (JinsenLi/deepDNAshape) was cloned to `external_data/deepDNAshape_src` and **not run**:
the sandbox refused to execute third-party model code. The pentamer table is the data route, and 22.3 closes the
question a different way -- by bounding what *any* local shape predictor could add, which does not require running one.

### 0b. The search: what was found, what was used, what was not

| candidate | what it offers | outcome |
|---|---|---|
| Kim et al. 2020 (Nat Biotechnol) Supplementary Tables | 40,128 targets x 9 Cas9 variants with the authors' split; 256-PAM profiles | **used** (Finding 9); the only public sheet found that gives >= 9 nucleases on the same targets with processed activities |
| DNAshapeR pentamer table (Rohs lab) | 512 pentamers x 90 numbers: MC, X-ray and MD shape parameters, step parameters included | **used** (Finding 8); the "several kinds of column in one table" case |
| PDB 5F9R (Jiang et al. 2016) | Cas9 - sgRNA - target / non-target DNA R-loop | **used** for nuclease structure descriptors |
| Deep DNAshape (Li, Chiu, Rohs; GitHub JinsenLi/deepDNAshape) | neural predictor, 14 shape features with up to 7 bp of context | cloned, **not run**: the sandbox refused to execute third-party model code, and running a downloaded model is not prudent in any case. The DNAshapeR table gives the 5-mer-context version. **Closed by a bound instead of by running it** (22.3): its output over the inner flank is a deterministic function of the local sequence, and giving the model that sequence explicitly adds nothing |
| ABC / muABC tetranucleotide MD stiffness (Pasi et al. 2014) | 6x6 stiffness per tetranucleotide | **not obtained**: no direct download page found; this is the data that a true stiffness-tensor encoding would need, and its absence is the main limit of Finding 8 |
| E. coli Hi-C / 3D chromosome (Lioy et al. 2018, GSE107301) | contact maps, 3D coordinates | already family E (`eng.nuc`), a null; not repeated |
| E. coli NAP ChIP-seq (GSE24991 H-NS/Fis; SRP008538 IHF/HU) and IPOD-HR protein occupancy (GSE164796) | protein-bound DNA tracks | **not used**: no processed track was fetched. Registered as open with a bound (report Part 4, open-questions register, row 2): Hi-C-derived family E was already null; 21.4 shows the flank effect has no structure below ~250 nt, so a track can only enter through its coarse average; and the coarse average of H-NS/Fis/IHF occupancy is AT-driven, which family A's composition columns already carry. That is an argument, not a measurement, and what would settle it is one processed track mapped to the 33,567 loci plus a single ablation arm |
| DeepSpCas9variants (GitHub NahyeKim) | trained models only, no training data; published accuracies are in the paywalled article | weights **not run**; published per-variant Spearman (Fig. 4b of the article, supplied by the user on 9 Nov, `lit_review/`) compared with ours in `results/kim2020_published_vs_ours.csv`: mean 0.896 against 0.881, ahead on 5 of 9 variants, evoCas9 0.683 against 0.81 |
| Schmid-Burgk et al. 2020 (Mol Cell), others | specificity profiling with 59 guides | too small to condition a model on |
| human flank sequences for the project's human matrix | would let Finding 8 be run on human | not available locally (the matrix carries computed columns, not sequence); needs hg38 coordinates |

## 1. Prerequisite: the within-gene effect of family A on the cutting screen

**Run.** `ext/cut_within_gene.py` -- the same decomposition used on Cui and on its E75 arm
(`strand_within_gene.py`): gene-grouped CV, ten seeds (41-50), genes with at least five guides;
30,203 genic guides in 4,013 genes.

| | base | + family A | gain | seed sd of gain | 95% bootstrap over genes |
|---|---:|---:|---:|---:|---:|
| overall rho | 0.561 | 0.717 | +0.155 | 0.0008 | |
| between genes | 0.438 | 0.713 | +0.275 | 0.0029 | |
| **within genes** | 0.618 | 0.703 | **+0.085** | 0.0007 | [+0.078, +0.090] |

**Inference (the earlier dCas9 claim, re-examined).** Finding 3 said family A adds nothing to the
dCas9 screens beyond the strand rule. The within-gene decomposition already showed +0.102 (Cui,
coding strand) and +0.114 (E75 arm, one experiment with Cui) there. The cutting screen's within-gene gain is +0.085, so in
raw rho the dCas9 coding-strand gains are *not smaller*. That comparison is not valid as it stands,
because the three screens start from very different bases (within-gene rho 0.62 on the cutting
screen, 0.17 and 0.08 on the dCas9 coding strands) and a gain of 0.1 from 0.08 is not a gain of 0.1
from 0.62. Two scale-free comparisons:

* *Fraction of the attainable gain closed.* Cutting: ceiling 0.946 (the label's replicate ceiling,
  Finding 6), (0.7035 - 0.6181) / (0.946 - 0.6181) = **26%**. Cui coding strand: the screen's two
  dCas9 arms (strains LC-E18 and LC-E75, `fit18` and `fit75`; two expression levels of one experiment,
  not a time course and not true replicates) agree within genes at rho 0.768 on exactly these 2,289
  guides, which by Spearman-Brown puts the reliability of their mean at 0.869 and the ceiling near 0.93;
  (0.274 - 0.172) / (0.93 - 0.172) = **13%**. The E75 arm ("Rousset": the `fit75` column of Cui's own
  `screen_data.csv`, the same experiment) has one readout, but the same 1,759 coding-strand guides carry
  the E18 arm and agree within genes at rho 0.805, which with Cui's reliability puts its ceiling at
  0.864 or above (r^2 / rel_C = 0.746); (0.196 - 0.083) / (0.864 - 0.083) = **at most 15%**.
* *Variance explained* (rho squared): +0.113 (cutting) against +0.046 (Cui) and +0.032 (E75 arm).

Both say the same thing: the dCas9 within-gene effect is **real and between a quarter and a half the size of
the cutting one** (half by share of the attainable gain, 28-40% by variance explained), not absent and not equal. **Status: verified** for "not absent" (ten seeds, bootstrap
interval clear of zero, two arms of one screen, survives conditioning on transcription context); **open** for
"a quarter to a half the size" (rests on a reliability ceiling estimated from two dCas9 expression arms that are not
true replicates, and on an E75-arm ceiling that is only a lower bound; the two dCas9 rows are one experiment, not two screens).

## 2. Verification of the building blocks (done before any result below was trusted)

| check | result |
|---|---|
| Kim 2020: authors' split leaks no protospacer | 0 of 5,415 test rows share a 20-mer with a training row |
| Kim 2020: column-to-nuclease mapping | mean activity by PAM class reproduces the known PAM preferences (NG: broad; VRQR: NGA; evoCas9: lowest overall; high-fidelity variants: NGG only) |
| 5F9R numbering matches UniProt for all 32 substituted residues | every wild-type residue found at its number (e.g. R1335, T1337, K848, Q695) |
| 5F9R distances are physically sensible | PAM-expanding substitutions (NG, VRQR) sit 3.1-4.6 A from the non-target strand; REC3 substitutions (HF1, Hypa, evo) sit 3.1-3.5 A from the target strand |
| pentamer table parsed correctly | A-tract MGW 3.42 A against GCGCG 5.45 A; legacy and MC columns agree to <=0.46; mean rise 3.2-3.3 A, mean twist 32.5-34.3 deg |
| reverse-complement handling | step parameters read from the other strand equal the table's, with Shift/Tilt sign flips, to 0.0; end-to-end distance and radius of gyration of a 3D chain are identical (correlation 1.0, max relative difference 0.0) whichever strand it is read on, for all three sources. This requires the mid-step convention for the translation, so it also tests the chain composition |
| vectorised features match an independent loop | 100 values (both arms, bp and step features, window means) agree to 3e-6 (float32) |
| ideal B-DNA and phased roll | straight (radius 0.000) for ideal parameters; 10.5-bp-phased roll bends end-to-end/contour to 0.095, constant roll leaves 0.978 |

## 3. Nuclease information (Kim et al. 2020, nine nucleases, 40,128 targets)

All arms: XGBoost on the same 596-column featurisation of the 30-mer (one-hot, dinucleotide one-hot,
7 composition columns, the tRNA library covariate); scores are Spearman on the authors' test split
(5,415 targets, none sharing a 20-mer with training), per nuclease then averaged over the nine.
"rho" is over all targets (so it includes the PAM compatibility of each enzyme); "NGG" is over the
targets with an NGG PAM only, i.e. sequence-dependent efficiency under the canonical PAM.

### 3.1 Column kinds of the sheet, removed one at a time (per-nuclease models)
`results/nuclease_indist.csv`. Mean over nine nucleases (rho / NGG):

| columns | rho | NGG |
|---|---:|---:|
| all | 0.881 | 0.793 |
| - library covariate (tRNA flag) | 0.875 | 0.759 |
| - PAM one-hot (3 nt) | 0.876 | 0.790 |
| - flank one-hot (4 nt left, 3 nt right) | 0.880 | 0.789 |
| - dinucleotide one-hot | 0.869 | 0.774 |
| - composition | 0.879 | 0.785 |
| spacer one-hot only | 0.341 | 0.613 |
| spacer + PAM one-hot only | 0.842 | 0.700 |

Findings. (i) The **library covariate matters on the canonical-PAM subset** (-0.034 NGG; -0.095 for
eSpCas9, -0.089 for HF1): sgRNA type changes activity more than most sequence columns, and a model
that ignores it is partly fitting library design. It is a property of how the library was built, not
of the target, and it must be a column or an adjustment in any analysis of this sheet. (ii) Removing
the PAM one-hot costs almost nothing in rho (-0.005) *because the PAM is also present in the dinucleotide
columns*: the columns are redundant, and a one-column-at-a-time ablation understates their importance
(spacer alone 0.34 overall, spacer + PAM 0.84). (iii) The flank (4 + 3 nt) adds +0.004 NGG.

### 3.2 Pooling nine nucleases: first reading was a capacity artefact
First run (500 trees, depth 6, everywhere): per-nuclease 0.881 / 0.793; pooled with a one-hot
nuclease label 0.866 / 0.736; a deficit of 0.015 / 0.057. Read at face value this says pooling hurts.
**It does not.** At matched and larger capacity (`nuclease_capacity.csv`), mean rho / NGG:

| trees x depth | pooled, one-hot | per-nuclease |
|---|---:|---:|
| 500 x 6 | 0.866 / 0.736 | 0.881 / 0.793 |
| 1500 x 6 | 0.879 / 0.776 | 0.886 / 0.808 |
| 500 x 10 | 0.878 / 0.778 | 0.881 / 0.796 |
| 1500 x 10 | 0.881 / 0.796 | 0.882 / 0.797 |
| 3000 x 8 | 0.886 / 0.798 | not run |

The pooled model needs more trees to cover nine tasks. At sufficient capacity it ties with the
best per-nuclease fit (0.886 against 0.886). **Pooling neither helps nor hurts in distribution.**
The conclusion "pooled is worse" in the first run would have been reported as a finding if the
capacity had not been varied.

### 3.3 Descriptors in distribution carry no information beyond the label
Replacing the one-hot with descriptors gave 0.868-0.872 / 0.747-0.753 against 0.866 / 0.736 for the
one-hot (500 x 6): apparently +0.002-0.006 / +0.011-0.017. The control: the **same descriptors with
the nuclease rows permuted** (`nuclease_indist_null.csv`, 8 permutations each) give 0.866-0.870 /
0.731-0.750, indistinguishable. The gain over one-hot is the gain of a dense continuous code over a
sparse one at fixed capacity, not information about the enzymes. In distribution every injective code
of the nuclease is equivalent, as it must be when the nuclease was seen in training.

### 3.4 Leave one nuclease out: where descriptors do help, and where they cannot
`results/nuclease_lono_rep.csv`, saved predictions in `lono_preds/`; 3 replicates (different 15k-row
training subsamples and seeds); 4 shuffled-descriptor controls per replicate; the unit of analysis is the
held-out nuclease (n = 9) and intervals are a bootstrap over nuclease. Reference U = a pooled model with
no nuclease information, trained on the same rows.

| arm | rho | NGG | PAM-class ordering | within-PAM-class rho |
|---|---:|---:|---:|---:|
| U (no nuclease information) | 0.795 | 0.613 | 0.855 | 0.410 |
| descriptors, label-free (mutations + 5F9R structure) | 0.809 | 0.635 | 0.908 | 0.408 |
| descriptors, all (adds PAM profile + activity scale) | 0.813 | 0.634 | 0.910 | 0.427 |
| the same descriptors, shuffled across nucleases | 0.757-0.761 | 0.594-0.597 | | |
| mean of per-source models (no descriptors) | 0.798 | 0.614 | 0.869 | 0.423 |
| own model (reference; not held out) | 0.881 | 0.793 | 0.972 | 0.545 |

Differences from U (bootstrap over nuclease, 95%): overall rho +0.014 [-0.001, +0.039] (label-free) and
+0.018 [+0.000, +0.042] (all); NGG +0.022 [-0.015, +0.065]; **PAM-class ordering +0.053 [+0.007, +0.103]**
(label-free); **within-PAM-class rho -0.002 [-0.039, +0.040]**. Shuffled descriptors are *worse* than
no descriptors (-0.034 to -0.039 rho, intervals clear of zero, 0-1 of 9 nucleases ahead).

**Inference.** Nuclease descriptors tell a model for an enzyme it has not seen *which PAM classes the
enzyme can use*: the ordering of PAM classes improves (0.855 -> 0.908) and this is what raises overall
rho. They do not tell it the enzyme's own sequence-dependent efficiency rules: within a PAM class
the held-out score is unchanged (0.410 -> 0.408) and sits 0.135 below the enzyme's own model. The
label-free descriptors do this as well as the ones built from a PAM screen of the new enzyme (class
ordering 0.908 against 0.900 for the PAM profile alone), so the information about PAM usage can be
read from the substitutions and their position in the PI domain without measuring the enzyme. Largest
single gain: SpCas9-NG, where U fails (rho 0.703) and descriptors recover 0.80.
**What cannot be concluded:** which property of the enzyme carries the information. With nine enzymes
the mutations, the structure-derived distances and the PAM profile are collinear (each group alone
gives the same class-ordering gain, 0.045-0.060), so this is a statement about descriptors as a set.
**Status: verified** for the PAM-ordering effect (three replicates, shuffled control, bootstrap),
**verified** that within-class efficiency is not transferred by descriptors, **open** for attribution
to a particular descriptor.

## 4. Shape and 3D path descriptors of the flank (DNAshapeR pentamer table; E. coli curated cutting cohort)

**Setup.** Base representation (6,169 columns regenerable from the 20-mer) plus blocks built from the
locus (500 nt each side of the guide, read on the guide's strand). Pentamer table split by source (mc,
xrc, md; the 27 `legacy` and 3 `ep` numbers are not used) and each source turned into three blocks:
`mean` (104 columns: arm x 4 windows x 13 per-bp and per-step features), `vec` (208: the same features
for the first 8 bp of each arm, kept position by position), `geom` (201: rigid-body reconstruction of
the helical path in the frame of the base pair 5' of the cut -- path positions, axis tangents,
gyration-tensor components and eigen-structure, straightness, excess twist). Gene-grouped CV, three
seeds x five folds, 30,203 genic guides, top-300 selection inside each training fold, identical folds
for every arm so differences are paired. `analyze.py` prints fold-paired differences.

### 4.1 Alone, on top of the base representation (rho 0.5588)
| block | md | xrc | mc |
|---|---:|---:|---:|
| mean (104) | +0.0991 | +0.1018 | +0.1026 |
| vec (208) | +0.0523 | +0.0557 | +0.0534 |
| geom (201) | **+0.0308** | +0.0779 | +0.0799 |
| mean + vec + geom (513) | +0.1376 | +0.1399 | +0.1405 |
| all three sources (1,539) | | | +0.1446 |
| family A (348) for reference | | | +0.1563 |

Every cell is ahead of the base in 15 of 15 folds.

### 4.2 On top of family A (rho 0.7151): nothing, in the boosted pipeline
Paired difference from A (15 folds, 3 seeds): A + mc mean +0.0001; + mc vec -0.0005; + mc geom -0.0008;
+ mc all -0.0007; + md geom -0.0006; + md all -0.0007; + xrc geom -0.0004; + xrc all **+0.0006** (11 of 15
folds); + all three sources (1,887 columns) -0.0006. The **shuffled-flank controls** (same pipeline,
flank bases shuffled inside 25-nt blocks, or shuffled across the whole arm) on top of A: -0.0012 and
-0.0009. Real columns sit 0.0002-0.0020 above their own noise floor, which is the cost of adding 500
columns that cannot help. **Tensor-valued 3D descriptors of the flank add nothing to family A in the
champion pipeline.**

### 4.3 Why the standalone gains exist, with the explanations tested rather than assumed
1. *The three sources agree on `mean` and `vec` to within 0.004* although their parameter values differ
   (mean twist 34.3 / 33.1 / 32.5 deg; sd of twist across pentamers 1.5 / 3.8 / 4.1 deg). The `mean`
   block is not reading source-specific physics.
2. *Plain letters do as well.* Base composition in the same windows (40 columns: A/C/G/T fractions + GC,
   arm x 4 windows) gives **+0.1046**, against +0.1026 for the 104 shape-mean columns; adding the shape
   means to the letters gives **-0.0002**. Dinucleotide fractions (128 columns) give +0.0970 alone (more columns dilute the 300-slot selection); with the shape means 0.6639, i.e. +0.0025 over the shape means alone. The shape window mean is a re-expression of composition.
3. *The geometry's standalone gain is composition too, and the shuffle shows it directly.* `mc_geom` on a
   flank shuffled within 25-nt blocks: +0.0800 (real: +0.0799). Shuffled across the whole arm (only the
   arm's composition kept): +0.0772. Shuffling destroys all local order and loses 3% of the gain.
4. *Which geometry columns are used:* of 27 geometry columns surviving selection (6.1% of model
   importance), the five largest are excess twist over 100-499 nt (the summed step twist minus 10.5 bp per
   turn), predictable from letter composition with out-of-fold R2 0.43-0.67 and from **dinucleotide
   composition with R2 0.86-0.97 by ridge (0.85-0.94 by boosting)**, 0.968 for the downstream 499-nt window:
   a sum of step twists is, to that accuracy, a weighted dinucleotide count. The others are path coordinates
   at +12 and +25 bp (R2 ~0 from letters, at most 0.15 from dinucleotides: they encode the identity of the
   first 12-25 nt after the PAM, which family A holds as position-specific columns).
   *Correction, 22 Nov:* this item originally read "R2 0.963". That figure came from a session whose code was not
   kept; re-running the analysis from `geom_importance.py` (now extended to compute it) gives 0.968 by ridge and
   0.937 by boosting for the same column, so the old figure is retired. The letter-composition values reproduced
   to three decimals, which is the check that the re-run is the same analysis.
5. *Why MD geometry is weaker alone (+0.031 against +0.078 / +0.080).* First hypothesis: the MD table's
   mean twist (32.5 deg) puts roll and twist out of phase. **Rejected**: recentring each source's mean twist
   to 34.3 deg changes nothing (md 0.5914 against 0.5897; xrc 0.6377 against 0.6367; mc unchanged). What
   does differ: the three sources disagree on each guide's excess twist (cross-source correlations 0.27 to
   0.66), and the MD value correlates with the label half as strongly as the others (rho -0.056 against
   -0.112 and -0.122). The excess twist is the carrier of dinucleotide composition, and the MD table
   assigns twist to dinucleotides in a way that tracks the label less. Cause beyond that not identified.
6. *Order matters in one place.* `mc_all` loses 0.043 when the flank is block-shuffled (0.6994 -> 0.6558)
   while `mean` and `geom` lose ~0.004 and 0.000; by elimination the loss is in `vec` (the first 8 bp of each arm;
   a block-shuffled `vec` alone was not run -- see 4.5), the region where family A also holds per-position columns.

### 4.4 The same question, asked of a different model class
Ridge regression on all columns (no selector, no trees; `ridge_check.py`, one seed, five gene-grouped
folds, alpha 30,000): base 0.5440; + A 0.6581; + mc_all 0.6547 (alone nearly as good as A);
**A + mc_all 0.6678 (+0.0097 over A, 5 of 5 folds)**, A + md_all +0.0078 (5 of 5), A + arm-shuffled
mc_all **+0.0002**. By block over A: mean +0.0054 (block-shuffled control +0.0018), vec +0.0048
(control -0.0004), geom +0.0020 (control +0.0004).

**So "shape adds nothing to family A" is not a property of the data; it is a property of the pipeline.**
A linear model can use real-order shape information beyond A (about +0.01, mostly from the
near-junction positions and the window means); the boosted trees already extract it from A and the base,
and gain +0.0006 at best. The claim that survives is: *for the model this project uses, shape and 3D
path descriptors are redundant given family A*; the claim that does not survive is that the pentamer
table carries no information beyond A. Whether the 300-column budget hides a small gain is tested in 4.5.

### 3.5 What a nuclease-conditioned pool is worth for a new enzyme: data efficiency
`nuclease_model.py --stage 6`, two replicates. The held-out nuclease contributes k labelled targets
(its training split) to the pooled fit, given 10% of the total sample weight whatever k is; the
alternative is a model trained on those k targets alone (200 trees, depth 4, not tuned). Mean test
rho over the nine enzymes:

| k labelled targets of the new enzyme | own model on k only | pooled + one-hot | pooled + label-free descriptors |
|---:|---:|---:|---:|
| 0 | -- | 0.792 | 0.808 |
| 100 | 0.713 | 0.820 | 0.828 |
| 500 | 0.807 | 0.843 | 0.851 |
| 2,000 | 0.843 | 0.859 | 0.865 |
| all (about 30,000) | 0.881 | | |

On the canonical-PAM subset (NGG): own-only 0.358 / 0.561 / 0.666 at k = 100 / 500 / 2,000; pooled with
descriptors 0.622 / 0.686 / 0.722 (k = 0: 0.634).

**Inference.** Pooling with the other eight enzymes is worth a lot when the new one has few labels: 500
labelled targets plus the pool (0.851) beat 2,000 targets alone (0.843), at least a 4x saving in
labelled data at that operating point; at k = 100 the pool is +0.115 over the enzyme alone. The
descriptors' own contribution, once labelled targets exist, is small but consistent: descriptors minus one-hot
+0.017 [-0.002, +0.046] at k = 0, +0.008 [-0.003, +0.021] at 100, **+0.008 [+0.003, +0.014] at 500 (8 of 9
enzymes ahead)**, +0.005 [-0.000, +0.010] at 2,000 (8 of 9). So the descriptor's contribution is a head start
that fades as the enzyme's own labels accumulate; the pooling is what carries the benefit.
**Limits:** the 10% weighting and the untuned k-only model are choices, not findings; the k-only baseline
could be stronger with tuning (it is the weaker, simpler arm here). **Status: verified** that pooling
beats the k-only fit at every k; **verified** for the sign and size of the descriptor gain at k = 500;
the k-only comparison's size is **partly verified** (untuned baseline).

## 5. Family A taken apart by its own column kinds (E. coli curated cohort, gene-grouped, 3 seeds)

Family A is four kinds of column lumped under one name: 104 position-specific one-hot columns near the
cut (`seq`), 156 per-position quantum-chemical tensor values at the same positions (`qct`), 64 windowed
means and sds of four tensor series at 50-1,000 nt (`win`), 24 composition summaries (`comp`: GC fraction,
purine fraction, longest run, each at four windows on each side). Base alone 0.5588; A 0.7151.

| columns | alone, over base | A minus this kind, versus A |
|---|---:|---:|
| `seq` (104) | +0.0552 | +0.0004 |
| `qct` (156) | +0.0701 | **-0.0054** |
| `win` (64) | +0.1088 | -0.0020 |
| `comp` (24) | **+0.1072** | -0.0003 |
| `seq` + `qct` (local, 260) | +0.0710 | |
| `win` + `comp` (windowed, 88) | +0.1088 | |
| letters in the same windows (40) | +0.1046 | |
| all of A (348) | +0.1563 | |

**Inference.** The flank effect has two parts. A **window-scale composition gradient** is worth +0.105 to
+0.109 and is carried by as few as 24 columns (8 of them selected): GC and purine fraction in windows of
50-1,000 nt are the whole of it, and plain A/C/G/T fractions in four windows do as well (40 columns). A
**local component** within about 10-15 nt of the cut is worth +0.05 to +0.07 alone, and the two overlap:
together they give +0.156, less than the sum. Removing any one kind from A costs at most 0.005, so A is
redundant within itself; the `qct` columns are the one kind whose removal registers. Nothing in the
shape/3D blocks of section 4 is outside these two parts: the window means reproduce the first (4.3.2), the
`vec` block reproduces the second (block-shuffling it loses 85% of its gain), and the 3D geometry is
excess twist (a dinucleotide count) plus the identity of the first 12-25 bp.

### 4.5 Checks on the null "shape / 3D adds nothing to A"

| check | result | what it rules out |
|---|---|---|
| vec block, flank shuffled (`mc_blockshuf_vec`, `mc_armshuf_vec`) | real vec +0.0534; block-shuffled +0.0076; arm-shuffled +0.0034 (13/15 folds) | vec's gain is local order, not composition: it loses 86-94% when order is destroyed |
| 600-column budget instead of 300 | A@600 0.7158; A + mc_all @600 0.7150 (-0.0008 against A@600); A + mc_geom @600 0.7141 (-0.0017) | displacement inside the 300-slot budget hiding a small gain (the budget itself is worth +0.0007 to A) |
| independent cohort: crisprHAL's *E. coli* eSpCas9 screen, 59,489 guides, 100-kb-block CV | base 0.6802, A 0.7836 (+0.1034), mc_all alone +0.0969 (94% of A), letters in windows alone +0.0784; A + mc_all **+0.0022** (14/15 folds), A + mc_geom +0.0008, **A + arm-shuffled mc_all +0.0016** (13/15) | the null being specific to one cohort or one nuclease; the real columns exceed their shuffled control by 0.0006 |
| fresh seeds 44-46 (folds never used) | A +0.1570 over base; mc all alone +0.1411; A + mc all -0.0006 (5/15 folds); A + arm-shuffled mc all -0.0010 | the null being specific to the seeds/folds used while the analysis was built |
| deeper trees: depth 6, 800 trees (the champion is depth 4, 400) | A@d6 0.7225 (+0.0073 over A: the champion is under-capacity for A); A + mc all -0.0012; A + arm-shuffled mc all -0.0023 | the null being the shallow trees' inability to use the extra columns |
| ridge instead of boosted trees | A + mc_all +0.0097 over A (5/5 folds); arm-shuffled +0.0002 (see 4.4) | the null being a property of the data rather than of the pipeline: it is not |

**Inference (Finding 8 in the report).** Everything cheap and sequence-derived that describes the flank's
shape or 3D path is a function of (a) its window composition and (b) the identity of its first ~10 bp;
family A holds both. The boosted pipeline gains at most +0.002 (eSpCas9) and at worst loses 0.001 (curated)
from adding them, and a shuffled-flank control with the same number of columns lands within 0.001 of the real
columns in both cohorts. A linear model sees about +0.01 of real, order-dependent information in the same
columns, which the trees extract from A and the base. **Status: verified** (two cohorts, three sources,
shuffled controls, two model classes, two budgets) that tensor-valued 3D flank descriptors do not improve the
champion; **verified** that the standalone gain is composition; **open**: whether a *measured* (not tabulated)
shape or a stiffness matrix would differ, and the human case.

### 3.6 Correction to 3.4: the within-PAM-class result depends on model capacity

Section 3.4 concluded that descriptors "do not tell the model the enzyme's own sequence-dependent
efficiency rules" (within-class rho 0.410 -> 0.408). That was measured at 500 trees x depth 6, the same
setting that had just produced the false "pooling hurts" result of 3.2. Repeating the leave-one-nuclease-out
run at 1,500 x 8 (three replicates, `nuclease_lono_bigcap*.csv`, `lono_preds_bigcap/`):

| (differences from U, label-free descriptors) | 500 x 6 | 1,500 x 8 |
|---|---:|---:|
| overall rho | +0.014 [-0.001, +0.039] | **+0.023 [+0.004, +0.055]**, 8/9 ahead |
| NGG only | +0.022 [-0.015, +0.065] | **+0.056 [+0.004, +0.117]**, 6/9 |
| PAM-class ordering | **+0.053 [+0.007, +0.103]** | **+0.047 [+0.007, +0.090]**, 5/9 |
| within PAM class | -0.002 [-0.039, +0.040] | +0.035 [-0.021, +0.100], 5/9 |

**Inference, revised.** The effect on PAM-class ordering is robust to capacity (+0.05 both times, intervals
clear of zero). The effect on ranking inside a PAM class is not: nil at the smaller model, +0.035 at the
larger with an interval that still includes zero; NGG-only ranking, which is the same thing restricted to
the canonical PAM, crosses zero at the larger model. A pooled model with enough capacity can learn
nuclease x sequence interactions, and that is the only reading that explains both this and the capacity
dependence of 3.2. **The report therefore says "PAM usage and little else", not "PAM usage, not sequence
rules".** Status: PAM ordering **verified** (two capacities x three replicates, shuffled control);
within-class transfer **open** (sign depends on capacity, nine enzymes cannot settle it).
This is the second time in this work that a capacity change reversed a reading; the first (3.2) would
have been reported as a finding had capacity not been varied.

### 3.7 The few-shot baseline is not a tuning artefact
`nuclease_fewshot_tuned.csv`: the k-only model with hyperparameters chosen by 4-fold CV on the k targets
(24-point grid over trees, depth, learning rate, column fraction) scores 0.712 / 0.804 / 0.847 at
k = 100 / 500 / 2,000, against 0.713 / 0.807 / 0.843 for the fixed setting. Pooled with descriptors (500 x 6):
0.828 / 0.851 / 0.865. So 500 labels plus the pool (0.851) match 2,000 labels alone (0.847): about a fourfold saving.
The pooled arms used the lower-capacity setting, so the saving is if anything conservative.

## 6. Audit

`ext/verify_numbers.py` recomputes 98 of the numbers quoted in Findings 8-9 and the Finding 3 addendum from
the result files and compares them with the report's text. First run: 3 mismatches, all rounding (A + mc geom
at 600 columns -0.0018 not -0.0017; the cutting screen's within-gene rho with A 0.7035 -> 0.703 not 0.704;
tuned k-only at k = 500 0.804 not 0.805). Corrected; second run 98 / 98.

*Current state of the audit (27 Nov):* it has grown with each section and now prints its own total on its last line (no document quotes it any more, section 41),
covering sections 7-22. Run it with `./run_audit.sh` from `Runjia/` -- it sets the three environment variables the
modules need and exits non-zero if any quoted number no longer matches its file. Since 22.4 it also checks three things
about itself: that every module in the package imports and that importing one writes nothing; that four claims which
later work made false have not come back; and that the check count quoted in this sentence, in the report, in
`results/README.md` and in `PAPER_FLOW.md` is the count it actually ran. The four had drifted to 682, 784, 799 and 682.

Errors made and caught on the way, because they bear on how much to trust the rest:
* a splice that duplicated 350 lines of the report (the end marker preceded the start marker after an earlier
  reordering); caught by a line count, restored from the saved copy and redone with order assertions;
* "pooling hurts" (3.2) and "descriptors do not transfer sequence rules" (3.4): both capacity artefacts;
* a hypothesis that the MD geometry deficit came from its mean twist (4.3.5): tested and rejected;
* a dinucleotide-composition result first written as "+0.0005" that was +0.0025 over the shape means
  alone (corrected before use).

### 3.8 Sensitivity of the PAM-class-ordering metric to the class-size threshold
Label-free descriptors minus U, 500 x 6, bootstrap over nuclease: classes with >= 300 test targets: ordering +0.111 [+0.015, +0.178],
within class +0.006 [-0.011, +0.025]; >= 100 (the threshold used throughout): +0.053 [+0.009, +0.106], -0.002 [-0.038, +0.037]; >= 30: +0.014
[-0.004, +0.032], -0.011 [-0.036, +0.020]. The ordering gain is real for the well-populated classes and not detectable once rare
classes with noisy means are included. The report quotes the >= 100 figure and states this dependence.


## 7. Giving the model more of the enzyme: composition and structure, learned from many variants (added 9 Nov)

*Why this section exists.* In section 3 the enzyme enters the model as a handful of numbers per nuclease and there are
only nine nucleases, so nothing richer than a few columns can be learned. A richer description of the enzyme (its residues,
their chemistry, where they sit in the structure) only makes sense where there are enough enzymes to learn from. The one
public set found with a few hundred variants is Silverstein et al. 2025 (Nature 643): 770 SpCas9 variants that differ at six
PI-domain positions (D1135 S1136 G1218 E1219 R1335 T1337), each with the HT-PAMDA log10 rate constant for 64 PAMs (N + 3 nt).
Data: `training_data/220924_6pos_selected_random_only.csv` of github.com/RachelSilverstein/PAMmla (BSD-3), 729 KB, read as
text, no code from the repository run. Code: `pam_variants.py` (loader, descriptors, metrics), `pam_learn.py`,
`pam_analyze.py`. Results: `results/pam_variants/`.

**Column kinds of the sheet** (separated; only the six residues are inputs): identifiers (sample, prep, name); provenance
(selected/rational, variant source, source library, PAM selected on, shuffled?, extra mutations); a derived flag
(`Active variant?`, computed from the outcome columns: using it as an input would be leakage; used only to define an
evaluation subset); the six residues; the 64 outcomes. The `variant source` column is the selection campaign (7 of them:
five selected on different PAM sets, two unselected random libraries expRAS11/expRAS25); it defines the held-out unit.

**Descriptor groups** (per position, so added and removed independently): `id` one-hot residue identity (what PAMmla uses);
`comp` composition (hydropathy, side-chain volume, charge, H-bond donors, acceptors, aromatic, Gly and Pro flags: 8 per
position); `reach` structure x composition (the longest C-alpha to side-chain-atom distance of the residue, taken from the
structure itself, set against the C-alpha distance to the nearest atom of each of the four PAM base pairs in 5F9R; varies with
both residue and site); `env` structure only (the site's distances to the PAM base pairs; a constant per site, hence constant
over variants when the sites are fixed).
Structure helper checked against the biology: with antiparallel pairing (template residue 31 - r for non-target residue r) the
C1'-C1' distances are 10.3-10.6 A for the four PAM pairs; R1333 contacts non-target residue 22 (PAM G2) and R1335 residue 23
(PAM G3), as known for NGG readout. (A first version paired by nearest C1' and mispaired two of the four; caught by the
distances, replaced.)

**Design.** Leave one selection campaign out (7 folds; the analogue of leave-one-nuclease-out) and, for reference, random
10-fold. Three model classes (ridge, extra-trees, a 128-64 MLP) because two earlier readings in this project reversed with
capacity. Metrics are computed *inside* each held-out fold and averaged: pooling predictions across folds makes the
training-mean baseline score -0.38 (the held-out campaign is missing from its own training mean) and would hand every model
a spurious +0.4. `rho_pam` = mean over PAMs of the Spearman correlation across held-out variants (does the model order the
variants correctly for a given PAM); `skill` = 1 - SSE / SSE of the training-mean model. Nulls: identity columns shuffled
across training variants (`id_perm`), and the structure-only group.

| leave-one-campaign-out, rho_pam | ridge | extra-trees | MLP |
|---|---:|---:|---:|
| residue identity (one-hot, 120 cols) | 0.306 | 0.277 | 0.277 |
| composition only (48 cols) | 0.313 | 0.298 | 0.312 |
| identity + composition | 0.318 | 0.292 | 0.292 |
| identity + composition + structure x composition | 0.316 | 0.303 | 0.290 |
| structure x composition only | 0.213 | 0.288 | 0.243 |
| structure only (site distances) | 0.000 | 0.000 | 0.000 |
| identity, shuffled across variants | 0.001 | 0.010 | 0.002 |

Paired differences to identity, with a bootstrap over variants (200 resamples) and the number of the 7 held-out campaigns on
which the arm is ahead: identity + composition + structure x composition: ridge +0.010 [+0.006, +0.014] (7/7), extra-trees
+0.026 [+0.007, +0.040] (7/7), MLP +0.013 [+0.005, +0.022] (5/7). Composition alone vs identity: ridge +0.007
[-0.008, +0.021], extra-trees +0.021 [-0.001, +0.036], MLP +0.036 [+0.023, +0.050]. Random 10-fold gives the same ordering
at slightly higher levels (identity 0.349-0.373, identity + composition + structure x composition 0.366-0.383).

**Inferences, with their status.**
1. *A description of the residue's chemistry does as well as its identity, with fewer columns* (48 against 120) and better
   for the nonlinear models. **Verified** for three model classes and both splits; the size of the gain is small (+0.01 to
   +0.04) and the ridge difference is within noise.
2. *Adding the structure x composition feature gives a small, consistent further gain* (+0.01 to +0.03, ahead on 7/7 campaigns
   for ridge and extra-trees, 5/7 for the MLP). **Verified as a small effect**; whether it is the structure or the extra
   engineered residue-length feature that does it was not separated (`reach` alone is worse than `comp` for ridge and MLP).
3. *Structure that is fixed per site cannot help when the sites are fixed.* The structure-only group scores exactly the mean
   model in every model class, by construction (constant columns). This is not a finding about structure; it is the
   statement that structure can enter a learned model only through (a) the interaction with a variable residue, as `reach`
   does, or (b) sharing parameters across sites, which this dataset cannot test because the six sites never change.
4. *Which composition property matters.* Single-property ablations (extra-trees / MLP / ridge, rho_pam; full composition
   0.298 / 0.312 / 0.313): keeping only side-chain volume 0.284 / 0.193 / 0.154, only charge 0.256 / 0.272 / 0.250, only
   hydropathy 0.253 / 0.174 / 0.148, only H-bond donors 0.213 / 0.251 / 0.235, acceptors 0.135 / 0.136 / 0.124, aromatic
   0.103 / 0.103 / 0.120, Gly flag 0.051 / 0.064 / 0.066, Pro flag 0.027 / 0.022 / 0.025; dropping any single property leaves
   0.292-0.307 / 0.300-0.314 / 0.302-0.314. Size and charge carry most of it and no single property is necessary. The
   ranking of volume and hydropathy differs between model classes (a linear model cannot use a U-shaped dependence), so only
   the coarse statement "size, charge and H-bonding, not aromaticity or backbone flags" is supported. **Partly verified.**
5. *The ceiling is unknown.* The sheet has one measurement per variant, so there is no replicate-based reliability estimate;
   the three model classes agree with each other (0.28-0.32), which says the learners are saturated, not that the data are.

**What the bootstrap does not cover.** It resamples variants, not campaigns; with 7 campaigns the campaign counts above are
the more honest unit and they are reported next to the intervals.

**Whole-protein composition is not informative for these enzymes (computed).** Applying the mutation lists to the 1,368-residue
SEQRES of 5F9R chain B (every wild-type residue matches, which also verifies the lists' numbering) gives 20-amino-acid
composition vectors that differ from SpCas9's by L1 distance 0.004-0.010 (largest single-amino-acid change 0.003). A
whole-protein composition or sequence embedding of the nine Kim enzymes is therefore SpCas9's plus a perturbation of at most
1%; only the environment of the substituted residues distinguishes them.

## 8. A sequence-only PAM descriptor in the guide-efficiency model (stage 10; 9 Nov)

The PAM profile was the descriptor that carried the nuclease effect in section 3.4, but it was measured on each enzyme. Here it
is predicted from the six PI residues alone by models trained on the 770 Silverstein variants (ridge on identity + composition
and extra-trees on identity + composition + structure x composition, equal weight; variants with the identical six-residue
string removed from training; `pam_predict.py`) and handed to the same leave-one-nuclease-out experiment in place of the
measured profile. The nine Kim enzymes reduce to four six-residue strings (SpCas9, Sniper, eSp, HF1, Hypa, evo are wild type
at all six; NG V-S-R-F-V-R; VRQR V-S-R-E-Q-R; xCas9 D-S-G-V-R-T), so this descriptor takes four distinct values; it
cannot tell the high-fidelity enzymes apart from SpCas9, which is right for PAM usage and says nothing about their activity.
NG also carries L1111R and A1322R, outside the six positions, which this descriptor cannot see.

Check of the descriptor against the measured profile (class shares over the ten NxxN classes): Spearman over the 90
(nuclease x class) entries 0.886; per nuclease 0.67 (evoCas9) to 0.98 (SpCas9); the top class matches for 8 of 9 (NG: GT
predicted, GG measured). The predicted shares are sharper (GG share 0.98 for SpCas9 against 0.45 measured: HT-PAMDA rate
constants span far more orders of magnitude than library indel frequencies); the descriptor is z-scored over the enzymes, so
only the ordering enters.

Training rows were replayed from the stage-4 random stream, so the new arms are paired with U, D_label-free, D_pam and D_all
on identical rows; the first fit reproduces the stored stage-4 U prediction exactly (max difference 0.0). Nine nuclease,
3 replicates, bootstrap over nuclease (4,000):

| arm | rho | vs U | PAM-class ordering | vs U | within PAM class | vs U |
|---|---:|---:|---:|---:|---:|---:|
| U (no information) | 0.795 | | 0.855 | | | |
| measured PAM profile | 0.806 | +0.011 [-0.016, +0.037] | 0.900 | +0.045 [+0.007, +0.085] | 0.435 | +0.024 [-0.023, +0.068] |
| mutations + structure (no measurement) | 0.809 | +0.014 [-0.001, +0.039] | 0.908 | +0.053 [+0.008, +0.104] | 0.408 | -0.003 [-0.039, +0.036] |
| **sequence-predicted PAM profile** | **0.820** | **+0.025 [+0.002, +0.057] (7/9)** | **0.899** | **+0.044 [+0.0004, +0.091]** | 0.410 | -0.0005 [-0.056, +0.057] |
| sequence-predicted PAM + mutations + structure | 0.811 | +0.016 [+0.001, +0.039] (7/9) | 0.908 | +0.053 | 0.418 | +0.008 |
| same descriptors, shuffled across enzymes (nulls) | 0.752-0.777 | -0.018 to -0.043 | | | | |

Sequence-predicted minus measured PAM profile: rho +0.014 [-0.008, +0.038], PAM-class ordering -0.001 [-0.010, +0.008],
within class -0.025 [-0.076, +0.018] (4/9). **Inference: for PAM-class ordering, a descriptor computed from the enzyme's six
PI residues is as good as the measured PAM profile (difference -0.001, interval 0.02 wide), so the PAM screen need not be
run to get that part of the benefit.** Status: verified on nine enzymes of one protein, four distinct descriptor values;
what it does not show is that this transfers to enzymes whose changes lie outside the six positions (NG's two extra
substitutions, xCas9's six others), or to any other protein. Within a PAM class, neither measured nor predicted PAM
information helps (+0.024 and -0.0005, both intervals include zero), the same answer as sections 3.4 and 3.6. The largest
single beneficiary is VRQR (0.803 against 0.693 for U), whose six-residue string is not in the training set (nearest
variant at Hamming distance 2).

## 9. The enzyme as a position-resolved object: where its substitutions sit along the target (9 Nov)

A global enzyme descriptor treats every position of the target alike. Mapping each substituted residue through 5F9R onto the
target positions it neighbours (weight exp(-d/4 A), d the nearest heavy-atom distance to template-strand residue 10 + i for
protospacer position i counted from the PAM, and to the four PAM base pairs) gives each enzyme a 24-entry contact profile
(`enzyme_contacts.py`). The profiles are structurally sensible (HF1: positions 8-12 and 18-20; HypaCas9: 17-20; evoCas9: 7-11
and 18-19; Sniper: 11-14; NG and VRQR: the PAM and the first protospacer position). Test of whether the profile carries
enzyme-specific information: each enzyme's sequence dependence at a position (spread of the one-hot ridge coefficients,
fitted on its own training targets, scaled to sum to one over the positions so a global change in activity spread cannot
mimic a local one) minus SpCas9's, correlated across positions with the enzyme's contact profile; null by all 8! (or 5!)
pairings of profiles to enzymes (exact).

| enzymes | statistic (mean Spearman) | null mean (sd) | exact p |
|---|---:|---:|---:|
| all eight, protospacer positions | 0.264 | 0.081 (0.107) | 0.056 |
| all eight, with PAM positions | 0.368 | 0.083 (0.122) | 0.013 |
| **five high-fidelity only** (protospacer / with PAM) | 0.417 / 0.565 | 0.404 (0.035) / 0.551 (0.025) | 0.34 / 0.28 |
| three PAM variants only | 0.009 / 0.039 | 0.123 / 0.100 | 1.0 / 1.0 |

Charge, volume and H-bond-capacity weighted profiles: no pairing better than shuffled (p 0.12-0.86).

**Inference: the position-resolved enzyme profile is not supported as an enzyme-specific predictor.** The all-eight p-values
come from the contrast between the high-fidelity group and the PAM variants (shuffling across the two groups breaks it);
inside the high-fidelity group the correct pairing is no better than a shuffled one (0.417 against a null mean of 0.404), i.e.
the profile does not say which positions a *given* enzyme changed, only which kind of enzyme it is. A test run on the raw
(un-normalised) change gave p = 0.027 / 0.013 and was not used because it mixes in the enzymes' overall activity scale.
Eight tests were run (four profile types x two site sets, plus the group splits), so even the group-level p values would not
survive a multiplicity correction. **Verified as a null at this sample size; power is limited to eight enzymes.**

## 10. Human cohort: a side result on the human matrix, stopped on request (9 Nov)

*Scope note.* This was started as a replication of Finding 8 on human (the "human flank sequences" open item). The user then
said the aim is to improve predictive power on the *bacterial* datasets, so the human runs were stopped; nothing below
changes any bacterial result. They are recorded because one of them touches the correctness of numbers already in the report.

*What was built.* The 17,421 human protospacers were decoded from the monomer electron-count columns and located on hg38 as
single-copy NGG-flanked 20-mers (UCSC `hg38.fa.gz`, 983,659,424 bytes, gzip test passed; numpy 2-bit scan; `human_flank.py`):
16,490 located, 906 with more than one NGG copy dropped, 25 not found. The count equals the teammate's earlier located set,
which is an independent reproduction. Flanks of 1,000 nt per side in the guide's orientation (`curated_guide_index.csv` layout).
A first run of the "on top of A" arms had no family A at all, because `a_flank.build` skips rows without a `located` flag and
returned empty columns; caught because `n_ext` was 0 and the arm equalled the base to 16 digits; those arms were discarded and
re-run, the one valid result among them (shape without A) relabelled `h_base+mc`.

**Finding that matters: the human matrix has repeated guides, and random folds leak them.** Of 17,421 rows 13,138 are distinct
20-mers; 4,216 sequences occur more than once (4,149 twice, 67 three times), so 8,499 rows (49%) have a twin. Twins sit at the
same genomic position and their labels agree at Spearman 0.80 (59% exactly equal). With row-wise random folds a test guide's
twin is usually in training.

| human, 3 seeds x 5 folds | random folds | twin-grouped folds | locus-grouped (10 kb) |
|---|---:|---:|---:|
| base (guide sequence only), 300 cols | 0.3807 | 0.3063 | 0.2987 |
| + family A | 0.4287 | | 0.3169 |
| + A + shape/3D (mc) | 0.4470 | | 0.3319 |
| project's human baseline, champion, 300 cols (17,421 rows) | 0.4036 | **0.3356** | |
| project's human baseline, "library defaults, 1,000 trees, 400 cols" | 0.5076 | **0.2515** | |

Keeping identical protospacers together removes 0.074 of the 0.082 that locus grouping removes from the base, so the leak
is the twins, not locus structure. The high-capacity configuration that reached 0.5076 (and that the report reads as "depth
and learning rate are worth +0.10 on human") falls to 0.2515, *below* the champion's 0.3356: its gain was memorisation of
repeated sequences. **Status: verified for the two baseline arms; the other human statements in the report that rest on
row-wise folds (family A +0.052, "a linear model reproduces 64% of boosting on human", the cross-kingdom transfer
comparisons) were not re-run.**

**Partial and unexplained (not for the report body).** (i) Under locus-grouped folds the shape/3D blocks are +0.015 over A
(0.3169 -> 0.3319; at a 900-column budget 0.3193 -> 0.3311, +0.012), but plain composition columns added to A are +0.007 and
+0.005 there, and under random folds they were -0.035 and -0.025 (A+comp 0.3942, A+dcomp 0.4039 against A 0.4287). (ii) Adding
861 columns of pure N(0,1) noise to the base lowers random-fold rho from 0.3807 to 0.3372, and the shuffled-flank shape controls
(0.378, 0.373) sit at that level, so on the human matrix with random folds extra columns cost rho by displacing useful ones
in the 300-column selection; the comparison "shape vs composition" there is confounded by that, and I have not found the
mechanism. The grouped runs were stopped before the shuffled and noise controls could be repeated, so (i) is a hint, not a
result. (iii) Under random folds shape without A (0.4402) beat A (0.4287) and composition (0.3888-0.3953) by far; this is
the opposite of the bacterial cohort and may be the same twin effect (shape columns fingerprint a guide's locus).

**The bacterial cohort does not have this problem (checked).** `curated_guide_index.csv`: 33,567 rows, 33,567 distinct
protospacers; 87 guides have 2-8 genomic copies; 29% of guides have another within 19 bp (overlapping tiling), which the
gene-grouped folds used throughout keep together.

## 11. Tuning the E. coli model, outside the freeze (9 Nov)

*Aim (from the user): improve the E. coli model's rho; improvements may later carry to human data.* A joint search replaces the
earlier one-knob-at-a-time sweep, judged on genes it never saw. Code: `tune_ecoli.py`, `tune_analyze.py`; results
`results/tune_*.csv`, `tune_configs.json`.

**Design.** Curated cutting cohort, base + family A (6,517 columns), 30,203 guides with a gene label. Genes split once into DEV
(70%: 2,809 genes, 21,260 guides) and CONFIRM (30%: 1,204 genes, 8,943 guides); the split was asserted to share no gene.
Stage 1: 200 random draws + the champion + the old depth-6 setting, 5 gene-grouped folds of DEV (seed 41). Stage 2: the best 12
re-scored on three further gene-grouped partitions of DEV (seeds 42-44). Confirmation: train on all of DEV, score CONFIRM genes,
three seeds, paired bootstrap over genes. External: the same configurations on crisprHAL's eSpCas9 screen (59,489 guides, a
different nuclease, 5 folds grouped by 100-kb block, two seeds), nothing tuned on it. Search space: max_depth 3-10, learning rate
0.01-0.2 (log), subsample 0.5-1, colsample_bytree 0.3-1, min_child_weight 1-60, lambda 0.1-50, alpha {0..5}, gamma {0..2},
max_bin {64, 256}, column budget {150, 300, 450, 600, 900} (top of the fixed selector's ranking, computed once per fold), target
raw or rank-normalised, and the number of trees as a free dimension (each model fitted with up to 2,000 trees, scored at a grid
through `iteration_range`; finalists whose best count sat at the cap were re-run with up to 4,000, kept under a new name `...x`).
Column selection stays the project's fixed selector (XGBoost, 300 trees, depth 4); the champion is depth 4, lr 0.05, 400 trees,
subsample 0.8, colsample 0.8, 300 columns.

**What 200 draws say about each knob** (marginal means; `results/tune_stage1_effects.txt`). Shallower and slower is better:
mean rho by depth 3/4/5/6/7/8/9/10 = 0.712/0.714/0.713/0.707/0.706/0.704/0.700/0.698; by learning-rate quartile (low to high)
0.713/0.713/0.707/0.696; by column budget 150/300/450/600/900 = 0.698/0.709/0.711/0.711/0.708. Holding the others fixed (ridge on
the standardised settings), +1 sd of tree count is +0.006, of depth -0.003, of budget +0.002, of learning rate -0.002, rank-normalised
target -0.0015; subsample, colsample, min_child_weight, lambda, alpha, gamma and max_bin are within +-0.001. The optimum is a broad
plateau (depth 4-5, learning rate 0.013-0.04, 1,600-4,000 trees, 450-900 columns, raw target), not a point: the ten best draws
differ widely in every other knob and score within 0.003 of each other.

**Result on genes the search never saw** (CONFIRM, trained on DEV only, rho; difference to the champion with a 95% bootstrap
over genes; three seeds):

| model | rho | vs champion |
|---|---:|---:|
| champion (depth 4, 400 trees, lr 0.05) | 0.7073 | |
| depth 6 (the earlier finding) | 0.7126 | +0.0053 [+0.0027, +0.0083] |
| best tuned draw d099x (depth 5, lr 0.013, 4,000 trees, 450 columns, subsample 0.51) | 0.7215 | **+0.0143 [+0.0111, +0.0174]** |
| d077x / d021x / d000x | 0.7215 / 0.7216 / 0.7210 | +0.0143 / +0.0143 / +0.0138 |
| average of the five best (z-scored predictions) | **0.7246** | **+0.0174 [+0.0144, +0.0204]** |

The gain on unseen genes (+0.014) is as large as on the tuning folds (+0.012 at stage 1, +0.011-0.013 at stage 2), so the winner's
curse that inflated the earlier sweep is not what produces it; the interval resamples genes of one split and does not include
split-to-split variation.

**Carry-over to a different nuclease** (eSpCas9 screen, 10 paired folds; champion 0.7840): d021x +0.0227 [+0.0221, +0.0233],
d077x +0.0257 [+0.0247, +0.0266], d099x +0.0255 [+0.0246, +0.0262], depth 6 +0.0174 [+0.0165, +0.0183]; ahead on 10 of 10 folds
for every configuration. The intervals are over folds of one partition. The cohort is larger (59,489 guides), which is the
likeliest reason the gain is bigger there; it is not the screen the earlier final evaluation used as untouched, and nothing was
selected on it.

**The column budget is not a lever at the tuned setting** (one fold, config d077x): the selector gives nonzero gain to only 878
of 6,517 columns, and rho at 450 / 900 / 1,500 / 2,500 columns is 0.7208 / 0.7205 / 0.7202 / 0.7199 (best tree count each).

**The project's standard protocol on the whole cohort** (gene-grouped 5 folds x 3 seeds, selection inside folds, 15 paired
folds; `tune_fullcv.csv`): champion 0.7151 (identical to the earlier family-A figure, which checks that this code reproduces
the pipeline), depth 6 0.7223 (+0.0072 [+0.0062, +0.0082]), tuned d099x 0.7314 (+0.0162 [+0.0152, +0.0173]), average of the
five best 0.7334 (+0.0183 [+0.0175, +0.0191]); every tuned arm ahead on 15 of 15 folds. The tuned settings were chosen on 70%
of these genes, so this is the number to compare with earlier tables; the unbiased gain is the held-out-gene one above
(+0.014 single, +0.017 average), and the difference (about +0.002) is the size of what selecting on the same genes adds.

## 12. Mixing model families (9 Nov; `mix_ecoli.py`, `mlp_worker.py`)

*Why.* The five tuned XGBoost models are alike, so averaging them adds only +0.003 over the best; averaging helps in proportion
to how differently members err. Same DEV / CONFIRM genes as §11; each family gets its own random search on the same DEV folds
(seed 41) and cached column rankings: LightGBM 40 draws (leaves 7-63, lr 0.01-0.1, up to 3,000 trees), CatBoost 30 draws (depth
4-8, lr 0.03-0.15, up to 2,000 trees), extra-trees 3, a neural network 8, ridge 1 (all 6,517 columns). Finalists (2 LightGBM, 2 CatBoost, 1 of each other, the 5
XGBoost from §11) get out-of-fold predictions on DEV (seed-42 partition, for blend weights) and are trained on all of DEV for CONFIRM
(three seeds). **Process note:** the first smoke test stalled silently at 0% CPU for ten minutes at the neural-network step: PyTorch next
to XGBoost and LightGBM in one process (each ships an OpenMP runtime) hangs on macOS. The user noticed before I did. The network now runs in its own process
(`mlp_worker.py`), and later runs were confirmed busy before waiting.

Stage-1 bests on DEV (seed 41; max over the tree grid): LightGBM 0.7233, CatBoost 0.7237, XGBoost 0.7248, neural network 0.6988,
extra-trees 0.6642, ridge 0.6458. LightGBM and several XGBoost finalists sat at the tree-count cap (3,000), as in §11; not extended.

| CONFIRM genes (rho; difference to the XGBoost average of five, 95% bootstrap over genes) | rho | vs XGBoost average |
|---|---:|---:|
| champion | 0.7073 | -0.0174 |
| XGBoost average of 5 | 0.7246 | |
| LightGBM best / average of 2 | 0.7206 / 0.7235 | -0.0041 / -0.0011 |
| CatBoost best / average of 2 | 0.7207 / 0.7242 | -0.0039 / -0.0004 |
| extra-trees / neural network / ridge | 0.6657 / 0.6920 / 0.6470 | -0.059 / -0.033 / -0.078 |
| equal blend XGBoost + LightGBM | 0.7250 | +0.0004 [-0.0003, +0.0010] |
| equal blend XGBoost + CatBoost | 0.7262 | **+0.0016 [+0.0006, +0.0026]** |
| equal blend XGBoost + LightGBM + CatBoost | 0.7261 | +0.0014 [+0.0005, +0.0025] |
| ... + extra-trees / + neural network / + ridge (all equal weight) | 0.7224 / 0.7234 / 0.7226 | -0.0022 / -0.0012 / -0.0020 |
| weights fitted on DEV out-of-fold predictions (XGBoost .42, CatBoost .21, network .18, LightGBM .15, extra-trees .02, ridge .02) | 0.7264 | +0.0017 [+0.0005, +0.0030] |

Prediction correlations with XGBoost (Spearman, DEV out-of-fold): LightGBM 0.985, CatBoost 0.977, neural network 0.934, extra-trees 0.903, ridge 0.860; residual
correlations 0.973 / 0.959 / 0.882 / 0.836 / 0.767. **Inference:** the gradient-boosted families agree closely, so mixing them adds +0.0015;
families that do differ are too weak to help at equal weight. **Status: verified on one gene split;** the blend weights come from one OOF partition. (The *tuning* result was replicated on a second split in section 16.3; the **mixing** result was not, and mixing is the part the cost verdict rejects anyway.)

## 13. Against crisprHAL 2 again, and the cost of the extra accuracy (9 Nov; `vs_crisprhal.py`, `vs_crisprhal_wt_hal.py`, `cost_bench.py`)

Three conditions of the original comparison with four FACER arms (champion, tuned XGBoost d099x, XGBoost average of 5, mixed ensemble =
the mean of the XGBoost, LightGBM and CatBoost group averages). crisprHAL 2's shipped WT-SpCas9 weights were run on their own WT test file (6,737 guides,
Spearman 0.6945 against their published 0.695) to get paired predictions; the eSpCas9 and five-fold predictions were the stored ones. Results, rho
and the paired difference to crisprHAL 2 (95% bootstrap over guides, 4,000 resamples) are tabulated in the report ("After retuning") and in
`results/vs_crisprhal_{espcas9,wt,folds}.csv`. The champion arm reproduces the earlier figures (0.7842 and +0.0021 [-0.0031, +0.0072] on their eSpCas9
split; +0.0115 [+0.0076, +0.0156] and +0.0044 [+0.0005, +0.0082] on our folds), which checks the pipeline; on the WT split it gives 0.6985
against the 0.6997 of the earlier `their_split_facer` run, a 0.001 difference between two fits of the same configuration. **Result:** tuned XGBoost leads by
+0.0286 [+0.0239, +0.0331] (eSpCas9) and +0.0226 [+0.0139, +0.0314] (WT-SpCas9); the average of five and the mixed ensemble are within 0.003 of it
(0.8104, 0.8095 on eSpCas9).

*Cost* (one thread, same laptop; fits on 47,591 guides): original champion 400 trees, 0.04 / 0.21 / 16.2 ms for 1 / 100 / 10,000 guides, 2 s to fit; tuned 4,000 trees, 0.13 / 1.81 / 149 ms, 30 s;
average of 5 (16,000 trees) 0.54 / 6.28 / 535 ms, 132 s; mixed (9 models, 24,800 trees) 1.56 / 16.7 / 1,399 ms, 202 s; crisprHAL 2 (TensorFlow, one thread) 15.6 / 132 / 11,705 ms
(1.17-1.32 ms per guide in batches). **The model-only ratios of the inference section overstate the end-to-end case:** computing the 6,517 columns costs 1.41 ms
per guide on one thread (base 0.08, family A 1.33: warm, 300 guides), so end to end FACER is about 10x faster for one guide and 7-22% slower per guide in
large batches (champion and tuned model; the mix 20-32% slower). A first, cold measurement gave 1.69 ms because the quantum tables were reloaded on each call; the warm figure is the one used.
**Verdict:** one tuned model is worth it (ten times the trees, 0.02 ms per guide, 30 s); averaging and mixing are not.

## 14. What the tuned settings say about the signal (9 Nov; `interpret.py`)

Seven readings, each tested rather than assumed (numbers in the report's Appendix B subsection and `results/interpret_*.csv`): the interaction-order curve (stumps 0.6905, depth 2
0.7177, depth 3 0.7206, depth 4 0.7210 on CONFIRM, ridge 0.647: 59% of what trees add to a linear model is per-column nonlinearity, 37% pairs, 4% third and
fourth order); the gain by column kind (indicators 35% -> 51%, quantum 37% -> 27%, flank 27% -> 22%; 131 -> 223 indicator columns in the top
300 / 450); the gain by position (eight PAM-proximal positions 63% / 62%; position 18 alone 14%; 3 nt after the PAM 6% / 5%); within-gene against
between-gene gain (+0.018 each); data scaling (+0.0095, +0.0061, +0.0143 at 25%, 50%, 100% of the tuning genes). Limits: gain shares are model-dependent importances over correlated columns, positions
are k-mer start positions (positions 19 and 20 have few columns), the data-scaling points use 3 random gene subsets and the 50% point is out of order.

## 15. Overnight: where crisprHAL 2 could still lead, and what was done about it (9 Nov; the user asked for further tests aimed at beating crisprHAL 2 on any earlier metric)

Selection of tests (each argued before it was run): the original panel had crisprHAL 2 ahead on Pearson, R², top-decile precision and pick percentile; speed had just
turned out to be a tie once featurisation was counted; data efficiency had not been re-run with the tuned model. So: (1) the full six-metric panel for the tuned and mixed
models on both of crisprHAL 2's splits, with raw predictions kept (`panel_vs_hal.py`; R² and calibration need unscaled predictions, which the earlier z-scored blends did not
give); (2) smoother top-end metrics and five-seed stability (`topk_panel.py`); (3) top-end objectives (`topend.py`: weighted regression, pairwise, NDCG), with a capacity-fair
rerun of the ranking objective before calling it a null (`topend_rank_capacity.csv`: best over three learning rates, two depths, four tree counts 0.6017, against 0.7215 for squared error);
(4) the data-efficiency curve with the tuned model against the stored crisprHAL 2 curve (`data_efficiency.py`); (5) array-based featurisers (`a_flank_fast.py`, `base_fast.py`,
`e2e_bench.py`, `equiv_check.py`); (6) blending with crisprHAL 2 (`blend_with_hal.py`); (7) a comparison on genes untouched by any search (`clean_vs_hal.py`).

**A correction made on the way.** In §13 and the report I wrote that nothing was selected on crisprHAL's splits. That is true of the eSpCas9 split only. crisprHAL's WT-SpCas9
data are the same 33,567 guides as the curated cohort whose genes were split into tuning and confirmation parts in §11, so the tuned *settings* (not any model's weights) were selected using
labels of guides that appear in the WT-SpCas9 test split and in the five-fold comparison. The report now says so, and (7) gives the comparison that excludes them: on the 8,943 CONFIRM guides,
tuned XGBoost trained on the tuning genes only leads crisprHAL 2's out-of-fold predictions by +0.0324 [+0.0248, +0.0403] (published configuration) and +0.0240 [+0.0162, +0.0318] (best-found
configuration), a conservative design because crisprHAL 2's models were trained on guides from the same genes.

**Results** are tabulated in the report subsection "Metric by metric, seeds, data efficiency, an untouched-genes check, and a faster featuriser". In short: four of six metrics clearly ahead on both splits
(ρ, τ, Pearson, R²), top-decile precision and pick percentile tied (intervals include zero; precision of the top 5% +0.048 [+0.003, +0.074] on WT-SpCas9); no objective change improves the top end; the lead is
stable across five seeds (+0.0284 eSpCas9, +0.0221 WT-SpCas9 on average); the tuned model is ahead on every fold at every training size and matches crisprHAL 2's 26,853-guide accuracy at about 9,100 guides; the array-based
featurisers reproduce the stored columns exactly (0.0 difference on 33,567 guides; predictions identical) and make end-to-end scoring 21× / 15× / 13× faster than crisprHAL 2 for 1 / 100 / 10,000 guides
(0.72 / 0.089 / 0.093 ms per guide against 15.29 / 1.365 / 1.214); averaging with crisprHAL 2 adds +0.0085 [+0.0040, +0.0127] on WT-SpCas9 and nothing on eSpCas9.

**Not done / limits.** crisprHAL 2 was not retuned or seed-ensembled on its own splits (GPU time), so the lead is against its shipped model. The panel intervals resample guides of one split. The end-to-end timing
excludes retrieving the flanking sequence from a genome (the same for both models) and the first timing run shared the machine with a finishing job (rerun on an idle machine gave the figures quoted). GPU timings were not repeated.

## 16. Three gaps closed after a review of the whole project (19 Nov; the user asked for all items of a critique to be done)

*Why these three.* A full read of the report against its own result files found three things worth compute, each one a
claim that was either resting on the wrong model, resting on leaked folds, or resting on a single split.

### 16.1 Family A's increment at the tuned settings — the headline biology number against the headline model

*The gap.* Every version of the +0.164 flank increment was measured with the **champion**, and the fork's search then
found +0.016 from hyperparameters alone, so the report's headline accuracy figure and its headline biology figure
belonged to two different models. `tune_fullcv.csv` had four arms and **all of them included family A**; no base-only
arm existed at the tuned settings. Two outcomes were possible: if the tuned model extracts more from the 6,169 base
columns, the flank increment shrinks and part of what family A was credited with was unexploited capacity; if the extra
capacity goes into the flank columns, it grows.

*Design* (`family_a_at_tuned.py`). Standard protocol so the numbers line up with `tune_fullcv.csv`: gene-grouped 5 folds
x 3 seeds on the 30,203 gene-labelled guides, selection fitted inside each training fold, four configurations
(champion, depth6, d099x, d077x) on two matrices. The matrices differ only in what the selector is offered -- base-only
ranks the 6,169 base columns and an assertion rejects any ranking that reaches a family A column. Resumable per fit.

| 15 folds, paired, bootstrap over folds | base only | base + family A | family A's increment |
|---|---:|---:|---:|
| champion | 0.5588 | 0.7151 | **+0.1563** [+0.1515, +0.1616], 15/15 |
| depth6 | 0.5569 | 0.7223 | +0.1655 |
| **tuned d099x** | 0.5617 | **0.7314** | **+0.1697** [+0.1659, +0.1738], 15/15 |
| tuned d077x | 0.5631 | 0.7310 | +0.1680 |
| best-of-four (d099x over d077x) | 0.5631 | 0.7314 | +0.1683 [+0.1642, +0.1728] |
| **tuning gain (d099x - champion)** | **+0.0028** [+0.0009, +0.0050], **9/15** | **+0.0162** [+0.0152, +0.0173], **15/15** | |

**Result, and it is the cleanest thing the fork has produced.** Family A's increment **grows** with tuning, +0.156 ->
+0.170. The mirror image is sharper: the same hyperparameter change is worth **+0.003 on the base representation alone**
(positive in only 9 of 15 folds) and **+0.016 with family A present** (15 of 15). The tuned settings are not buying
generic capacity the champion left on the table; they are buying the ability to *use the flanking columns*. That turns
the apparent refutation of Finding 4 ("the model is at its material limit") into the sharpest evidence for it, and the
finding's heading was changed from "at its material limit" to "out of *material*" to say so.

*Harness check:* champion base+A = 0.7151 and d099x = 0.7314, both identical to `tune_fullcv.csv`, so this is the
established protocol and not a third one.

*Caveat, with the size of it computed.* The tuned configurations were chosen on DEV genes **with family A present**, so
the base-only column may be slightly pessimistic; four configurations per side and the best-of-four bound guard against
it, but a matched search over base-only columns has not been run. For the reading to be overturned -- family A's tuned
increment falling back to the champion's +0.1563 -- a base-only search would have to reach rho **0.5751**: **+0.0120
beyond the best of the four tried** (d077x, 0.5631) and about **2.9x the largest base-only gain any of them produced**
(+0.0042). Worth one night if this conclusion ever has to stand alone, but the margin is not marginal.

### 16.2 The human additivity claim under twin-grouped folds

*The gap.* Section 10 found that 8,499 of the human matrix's 17,421 rows (49%) are a repeat measurement of a guide that
appears elsewhere, and that the teammate's configuration falls from 0.5076 to 0.2515 under twin-grouped folds. The
correction was recorded in Appendix B.4 with an honest list of what had not been re-run -- but three statements resting
on those folds were still in the **main text** without a caveat, one of them a contribution-level biology claim ("the two
kingdoms differ in interaction order, and two unrelated instruments agree on it").

*The logical problem, which is worse than the missing caveat.* Every knob that "helped" on human is a memorisation
knob: depth 4->6 (+0.0585), learning rate 0.05->0.3 (+0.0416), trees 400->1,000 (+0.0361), while turning subsampling
*off* cost -0.0075. Memorising a sequence whose twin is in the training fold is exactly what deep, fast-learning trees
do, so the "second, independent instrument" is the first artefact's signature rather than separate evidence -- and the
63.7% ratio has the leaked 0.5076 in its denominator.

*Design* (`human_additivity_twin.py`). Ridge and the whole knob sweep, under **both** fold schemes in one run with the
same columns and seeds, so the only thing that differs is the folds and the row-wise arms act as a positive control for
the harness. Twin-grouped folds are asserted to share no protospacer across the split.

*Expectation recorded before the run:* the ratio should *rise* under grouped folds, because ridge has no mechanism for
memorising a twin and boosting does; if it rises far enough the claim inverts and should be withdrawn rather than
rescoped.

| 400 columns, 3 seeds x 5 folds | row-wise rho | twin-grouped rho |
|---|---:|---:|
| champion (depth 4, lr 0.05, 400 trees) | 0.4074 | **0.3377** <- now the best boosting arm |
| `max_depth` 4 -> 6 | 0.4659 | 0.3315 |
| `learning_rate` 0.05 -> 0.3 | 0.4490 | 0.2560 |
| `n_estimators` 400 -> 1,000 | 0.4435 | 0.3226 |
| no row/column subsampling | 0.3999 | 0.3333 |
| all three ("library defaults"; the 0.5076 configuration) | 0.5076 | **0.2515** |
| ridge | 0.3232 | 0.3001 |
| **ridge / best boosting** | **63.7%** | **88.8%** |
| **`max_depth` 4 -> 6** | **+0.0585** | **-0.0062** [-0.0093, -0.0034] |

**The positive control is exact.** Every row-wise figure reproduces the published one to four decimals (0.40741 against
0.4074, 0.50761 against 0.5076, 0.46588 against 0.4659, 0.44896 against 0.4490, 0.44354 against 0.4435, 0.39990 against
0.3999, 0.32315 against 0.3232; ratio 63.66% against 63.7%; depth +0.05847 against +0.0585). So the difference between
the columns is the folds and nothing else.

**Result: the claim is withdrawn, and the expectation was right about the direction and wrong about how far.**
(i) Every knob that helped now hurts, and the **champion is the best of the six arms** -- so "the champion is
mis-specified by 0.10 rho on the human matrix" is withdrawn too; that was the leak, not a shape mismatch.
(ii) The ridge/boosting gap between kingdoms falls from 31.9 points to **6.8** (95.6% against 88.8%), on column sets
that were never comparable (427 decorrelated for *E. coli*, 400 selected for human) -- not enough to carry a biology
claim. (iii) The second instrument **changes sign**: depth is +0.0063 in *E. coli* and -0.0062 in human, interval clear
of zero. The claim's whole force was that two independent instruments agreed; they now disagree, and the one that looked
decisive was measuring memorisation.

*Withdrawn, not rescoped:* Part 2 biology claim 4, the additivity half of the two cross-kingdom observations, the
champion-mis-specification reading in Part 3, and Part 4's item 4 as it stood. Nothing replaces them; establishing a
kingdom-level interaction-order difference would need a deduplicated human matrix and a search run under grouped folds.
*Still standing:* the GC inversion (a marginal association, no model to fit), the *E. coli* additivity result on its own,
and the plain observation that the human matrix is much harder (0.3377 against 0.7314).
*Not re-run and still on row-wise folds:* the +0.052 human flank gain and the cross-kingdom transfer figures, including
the family-A-on-both-sides result that reverses the sign. Those are flagged in Part 2 and Part 3.

*An uncomfortable corollary worth stating.* Appendix B argued that hyperparameters are a hundredth-scale knob on this
problem, with the human matrix as the one exception where they were worth +0.10. The exception is gone, so the
generalisation is **stronger** than it was: tuning is a hundredth-scale knob on both matrices. That, together with 16.1
(the tuning gain collapsing to +0.003 without family A), is two independent routes to the same conclusion -- the
learner was never the binding constraint.

### 16.3 A second gene split, with its own search

*The gap.* The whole tuning result rests on one partition (`tune_ecoli.SPLIT_SEED = 2026`): the +0.0143 on held-out
genes, the configurations, the blend weights, the untouched-genes comparison. The bootstrap intervals resample genes
*within* that split, so they cannot show split-to-split variation.

*What would be wrong.* Re-scoring d099x on a different CONFIRM set is contaminated -- d099x was chosen using split 1's
DEV genes, and a new split reshuffles them into both halves. The claim at risk is not "d099x is good" but "a search on
70% of the genes yields a configuration that beats the champion on the other 30%", so the replication has to re-run the
**procedure**: a fresh search on the new DEV, a fresh winner, confirmed on genes that search never saw. A different
winner is the expected outcome, not a problem.

*Design* (`tune_split2.py`). Genes re-split 70/30 with seed 7 (asserted to share no gene, and the overlap with split 1's
CONFIRM set is printed); 40 fresh configurations from a different stream of the same search space; the best 3 re-scored
on one further partition with the extended tree grid; champion, the new winner and the top-3 average confirmed on the
new CONFIRM over three seeds with a gene bootstrap. d099x is also scored there as a secondary row, labelled
`contaminated`. Resumable draw by draw, so a partial run is still an answer.

Split 2 gives DEV 21,222 / CONFIRM 8,981 guides (2,809 / 1,204 genes), and **357 of the 1,204 new CONFIRM genes were
also CONFIRM in split 1** -- so 847 of them fed split 1's selection, which is exactly why d099x's row here is labelled
contaminated and why a fresh search was necessary.

| split-2 CONFIRM genes (rho; difference to the champion, 95% bootstrap over genes, three seeds) | rho | vs champion |
|---|---:|---:|
| champion | 0.7329 | |
| depth6 | 0.7374 | +0.0045 [+0.0013, +0.0077] |
| **split-2 winner s2d017** (depth 6, lr 0.020, 2,000 trees, 450 columns) | **0.7450** | **+0.0121 [+0.0092, +0.0152]** |
| s2d002x / s2d000x | 0.7446 / 0.7435 | +0.0117 / +0.0105 |
| **average of the top 3** | **0.7488** | **+0.0159 [+0.0132, +0.0186]** |
| *d099x, split 1's winner (contaminated: 847 of these genes fed its selection)* | *0.7472* | *+0.0143 [+0.0112, +0.0176]* |

**Result: the tuning payoff replicates.** A fresh 40-draw search on a different 70% of the genes yields
**+0.0121 [+0.0092, +0.0152]** on genes it never saw, against **+0.0143 [+0.0111, +0.0174]** from the 200-draw search on
split 1. The intervals overlap substantially, and the ensemble figures agree too (+0.0159 against +0.0174). The split-2
estimate is a little smaller, which is consistent both with less winner's curse and with less search power at 40 draws
instead of 200; this design cannot separate those two.

**A different winner, the same region of the space.** s2d017 is depth 6, lr 0.020, 2,000 trees; d099x is depth 5,
lr 0.013, 4,000 trees. Both sit at 450 columns on the raw target with slow learning, and the split-2 top three span
depth 3 to 6, min_child_weight 2 to 51 and lambda 0.76 to 15.3 while scoring within 0.0015 of each other. That is
section 11's "broad plateau, not a point" reading, confirmed on an independent partition.

**A bonus that was not the point of the run: an independent estimate of the selection effect.** d099x scored on these
genes reads +0.0143, but 847 of the 1,204 contributed labels to choosing it; the honest fresh-search figure is +0.0121.
The difference, **+0.0022**, is a direct measurement of what selecting on the same genes adds. Section 11 had estimated
"about +0.002" for the same quantity by a completely different route (whole-cohort CV gain minus held-out-gene gain).
Two unrelated routes to the same number is the sort of agreement this project has learned to want before believing
something -- and, unlike section 16.2's case, these two really are independent.

**The thing a single split could not have shown, and it is the most useful part.** The champion scores **0.7073** on
split 1's held-out genes and **0.7329** on split 2's. That is a **0.026** swing in absolute difficulty between two
random 30% gene partitions of the same cohort -- about **twice the size of the entire tuning gain**. So absolute rho on
one gene partition should not be read to three decimals as though it were a property of the model, while the
*difference between arms* reproduces across partitions to within 0.002. Every held-out-gene figure in sections 11-16
is a difference for this reason; where a level is quoted, it belongs to its split.

## 17. Literature pass: how this work compares with other published predictors (19 Nov; the user asked for a comparison, starting from a paper they found)

*Why.* The project had never written down how it sits against the field beyond crisprHAL 2, and the paper the user
supplied turned out to land in a gap Part 3 names explicitly. Written up as **Part 5 of the report**, in the main text
rather than an appendix, because it is the comparison a paper's discussion has to make. Nothing here is a new
measurement; it is a reading of other people's.

**The paper the user supplied, and how it was obtained.** The URL they gave
(`.../s41598-026-79920-1_reference.pdf`) is in fact the official gold-OA PDF -- OpenAlex lists it as the `oa_url` -- but
Nature's identity provider blocks automated fetches of it (303 to `idp.nature.com`), so it was not read there. The DOI
resolves through CrossRef: **Orro et al. (2026), "Machine learning-based prediction of base editor sgRNA fitness score",
*Scientific Reports*, [10.1038/s41598-026-79920-1](https://doi.org/10.1038/s41598-026-79920-1)**, published
10 November 2026, CC-BY, not yet in PubMed or PMC. OpenAlex gave a second open location, the **Research Square
preprint** of the same work ([10.21203/rs.3.rs-9224117/v1](https://doi.org/10.21203/rs.3.rs-9224117/v1)), whose PDF was
readable; the detail below is from it, with the published abstract used where the two differ. Treated as data, not
instructions.

*What it is.* Hanna et al.'s cytosine-base-editor screen -- about **11,000 sgRNAs over 47 genes**, 10 pan-lethal
essential -- in five cell lines (A375, MELJUSO, OVCAR8, HAP1, HA1E). Label binarised at proliferation z < -2, so it is
classification and the AUCs are not commensurable with our rho. Features: dinucleotide one-hot sequence over a context
swept at U and D of **0, 5, 10, 15 nt** (total 20-50 nt), sgRNA and gene strand, Rule Set 2 score, melting temperature,
PFAM, mutation type, three external editing-efficiency predictors (BE-Hive, DeepBE, BE-DICT) and DepMap essentiality.
Six classifiers, **all at library default hyperparameters**; LightGBM / XGBoost / CatBoost best, AUC 83.8-94.8%.

Four points of contact, in order of how much they matter to us:

1. *It fills a gap we named.* Part 3 says "nothing here speaks to nickase editors; base and prime editors bind and nick
   rather than cut". This is exactly that assay.
2. *Their position profile is ours, measured a completely different way -- the strongest independent corroboration this
   project has had.* Aggregating SHAP along the 20-mer they report importance rising toward the 3' end, peaking at
   **position 19 (0.237) and position 20 (0.328)**, positions 13-16 substantial (0.139-0.304), positions 1-5 minimal
   (0.065-0.068). Section 14, on a different organism, nuclease and label, using split gain rather than SHAP, found the
   eight PAM-proximal positions carrying **63% / 62%** of the gain and positions 1-12 only 10% / 17%.
3. *Strand dominates their non-sequence features, as it dominated our dCas9 screen.* Their largest non-sequence feature
   is **gene strand (0.493)**, ahead of DepMap essentiality (0.179) and mutation type (0.101). Finding 3's hardest
   correction was that the +0.268 family-A gain inside essential genes was *the screen's own strand rule*, worth
   +0.007 to +0.025 once a strand indicator was supplied. Two assays, two kingdoms, same trap: control strand before
   reading any subgroup result off a pooled screen.
4. *An apparent contradiction that resolves into a mechanism.* They find essentiality predictive (0.179, and it "drives
   the global difference between BE3.9 and Cas9 activity"); we find it a flat null (+0.00004, reproducing Guo et al. to
   four decimals). Both are right, because the labels differ: a **fitness** effect in human cells depends on whether the
   edited gene matters, while survival after a double-strand break in *E. coli* is lethal more or less regardless of
   which gene was cut. Essentiality should predict one and not the other. This is the report's own "two screens' numbers
   are comparable only when the measured quantity is" rule, applied to someone else's paper.

*One concern worth recording, stated as a question rather than a criticism.* With 47 genes, gene-level features among
the inputs (DepMap essentiality is constant within a gene), and a preprint whose methods describe plain 5-fold
cross-validation repeated over ten seeds, sgRNAs from the same gene would sit on both sides of most splits. The
**published abstract specifies "gene-held out validation"**, so the final version appears to have addressed precisely
this; the preprint's methods do not say it. If the published scheme is gene-held-out the concern is answered -- and that
it needed answering is the lesson this project learned twice, once by gene and once, expensively, by duplicate guide
(section 16.2).

**The closest methodological neighbour, which we had not cited at all: Yu et al. (2024), *Genome Biology*,
[10.1186/s13059-023-03153-y](https://doi.org/10.1186/s13059-023-03153-y)** (Barquist lab), bacterial CRISPRi guide
efficiency. Found via PubMed/Europe PMC; full text read. It matters for three reasons:

- *It reaches our decomposition independently.* Their headline is "the surprising discovery that gene-specific features
  substantially impact prediction", and their answer is a **mixed-effect random forest** — 129 guide features as fixed
  effects, 9 gene features as random effects, 301 genes as clusters — separating guide efficiency from the targeted
  gene. That is the same guide/gene split as our within-gene versus between-gene analysis and as Finding 3's "+0.085
  asked entirely inside genes".
- *It validates the way we evaluate.* They abandon guide-wise cross-validation for a **gene-wise** scheme for our
  reason, and additionally report train/test Hamming distances (minimum 7, median 21). Orro et al. also hold out genes.
  So gene-grouped evaluation is what a reviewer will expect, which is what this report quotes.
- *It is ahead of us in one respect.* They *model* the gene effect as a random term; we group folds and decompose
  afterwards. Logged here as an open item and **run the same day** -- see 18.1: a back-fitted mixed-effect version of
  the tuned model moves accuracy from between-gene to within-gene exactly as predicted (-0.0080 and +0.0016) and leaves
  pooled rho unchanged at -0.0003, because on a *cutting* screen the gene term is signal rather than nuisance.

Their numbers, which are not comparable to ours (CRISPRi depletion, different label) but are informative about the
assay: guide sequence plus PAM plus 4 nt upstream and 3 nt after the PAM gives rho ~0.21; adding thermodynamics and
distance to the start codon gives ~0.25; adding gene-level covariates (expression, transcription-unit structure, gene
GC, gene length, distance to operon start) gives **~0.66**. Their dominant feature is maximal RNA expression. This is
consistent with our Finding 3 reading that in a dCas9 screen the gene context dominates the ranking and the flank
effect is weak and strand-confounded.

**The novelty question, asked properly.** Of everything read in this pass, the longest input any predictor takes is
crisprHAL 2's 378 nt (SpCas9) / 406 nt (eSpCas9), which its authors reached by their own length search. Everyone else who
reads flanking sequence reads very little of it: Orro et al. sweep +-15 nt, crisprHAL 37 nt in total, Yu et al. 4 nt
upstream and 3 beyond the PAM, CRISPOR 50 bp each side for scoring. The other routes outside the protospacer are an
*experimental* track (CRISPRon's chromatin accessibility; Xiang et al. 2021) or *gene-level* covariates (Yu et al.'s
expression and operon structure; Orro et al.'s essentiality). **Nothing found builds compositional descriptors of
flanking DNA in windows of hundreds to a thousand nucleotides and measures their increment.** Caveat stated rather than
buried: a literature search failing to find something is weak evidence that it does not exist, and this was a handful of
searches plus citation chasing, not a systematic review.

**The claim we should stop making, found by looking.** "A boosted tree over engineered features matches a tuned deep
model" has a published precedent on human data: **BoostMEC** (Zarate et al. 2022, *BMC Bioinformatics*,
[10.1186/s12859-022-04998-z](https://doi.org/10.1186/s12859-022-04998-z)) is LightGBM over direct and derived sgRNA
sequence features, benchmarked against **10 models on 13 external datasets**, and its authors argue for it on exactly
our grounds (competitive accuracy, better interpretability). They have far more external validation than we do. So the
architecture is not the contribution; the *reach* of the representation is, and section 16.1's result -- the tuning gain
falling from +0.016 to +0.003 without the flank columns -- is the sharpest internal evidence that the features and not
the learner are doing the work.

**A calibration against our own headline.** Recent independent benchmarks of the human predictors put CRISPRon first
with Rule Set 3 (DeWeirdt et al. 2022) and DeepSpCas9 close behind, and the ordering **changes between datasets and
organisms** - one plant evaluation found older, simpler scores tracking in-planta efficiency better than either deep
model. Differences of that size are the size of our lead over crisprHAL 2 (+0.023 to +0.029 rho on two splits of one
organism's screens). So the lead is worth stating as measured, audited and confirmed on untouched genes, against
crisprHAL 2 **as shipped** - and not as a claim that one architecture beats another. The sentence this report has always
defended, that the advantage is about *reach*, is the one that survives the comparison.

**Also noted, not pursued.** The same group's 2025 SaCas9 preprint reports that dinucleotides at +1/+2 beyond the
NNGRRN PAM and PAM adenine methylation affect activity in bacteria - independent evidence that flanking sequence
matters in bacteria, at a range (1-2 nt) three orders of magnitude shorter than ours, and through a mechanism
(methylation) we have no feature for. A possible addition to family A if the project ever returns to feature building.

## 18. Importing two published design choices, and both are nulls with a mechanism (20 Nov; `lit_followups.py`)

*Why.* Section 17 found two things other people do that we never had. Importing them is the cheap way to find out
whether our choices were right or merely ours. Both run on `tune_ecoli`'s DEV/CONFIRM gene split with the tuned
configuration, so the regression baseline reproduces the 0.7215 already on record.

### 18.1 Yu et al.'s mixed-effect model: the gain is assay-specific, and it is not ours to have

Yu et al. (2024) fit bacterial CRISPRi guide efficiency with a mixed-effect random forest -- guide features fixed, the
targeted gene random -- and report the gene term as their main methodological contribution. We only ever *grouped
folds* by gene, which removes gene leakage but not gene-level noise from the training signal. Hypothesis recorded before
running: a random intercept absorbs the between-gene level differences that cannot transfer to an unseen gene, so the
fixed part should become a cleaner estimate of *within-gene* efficiency even if pooled rho does not move.

Implementation is back-fitting: alternate a boosted fixed part with shrunk per-gene intercepts,
`b_g = n_g/(n_g+lam) * mean(residual in g)` and `lam = sigma2_eps/sigma2_b` re-estimated each round, six rounds.
Held-out genes get `b = 0` by construction, which is the point -- the fixed part has to carry everything that transfers.

| CONFIRM genes, 3 seeds | pooled rho | between-gene | within-gene |
|---|---:|---:|---:|
| tuned regression (d099x) | 0.7215 | 0.7293 | 0.7124 |
| mixed effects, gene intercept | 0.7213 | 0.7213 | **0.7140** |
| difference | -0.0003 | **-0.0080** | **+0.0016** |

**The hypothesis was right about the direction and small about the size, and the reason is the assay.** The random
intercept does what it is supposed to: it moves accuracy from between-gene to within-gene, trading -0.008 for +0.0016.
But on a *cutting* screen the gene-level component is not nuisance -- our between-gene rho is **0.729**, i.e. gene-level
prediction is good, and much of it is carried by family A, because neighbouring loci share flank composition. In Yu et
al.'s CRISPRi setting the gene term *is* mostly nuisance: guide-only features reach rho ~0.21 and it takes gene-level
covariates (expression, operon structure) to reach ~0.66, so there the gene effect dominates and removing it is worth a
lot. **The mixed-effect gain is therefore a property of depletion-screen labels, not of bacterial guide prediction**, and
our fold-grouping had already collected the part that transfers. That is a cleaner answer than "we should have done it
too", and it is only available because the two assays sit side by side in this project.

### 18.2 Orro et al.'s binarised classifier: discretising the label loses more than the top end gains

Orro et al. (2026) binarise their fitness label and fit classifiers. Section 15 had tried weighting high-activity
guides, pairwise ranking and NDCG -- none helped -- but never the plain thing: train on "is this guide in the top X%".
Top-decile precision and the pick percentile of the ten best-scoring guides are the two metrics where we only tie
crisprHAL 2, and the two a designer actually uses, so this was aimed at the known weakness. A regression+classifier
blend is included because a classifier can be better at the top while worse overall.

| CONFIRM genes, 3 seeds | rho | top-decile precision | pick percentile of top 10 |
|---|---:|---:|---:|
| tuned regression | **0.7215** | **0.2912** | 85.10 |
| classifier, top 10% | 0.6135 | 0.2509 | 79.97 |
| classifier, top 20% | 0.6679 | 0.2744 | 83.47 |
| classifier, top 30% | 0.6913 | 0.2867 | **86.18** |
| regression + classifier, top 10% | 0.7019 | 0.2651 | 81.73 |
| regression + classifier, top 20% | 0.7099 | 0.2785 | 84.43 |
| regression + classifier, top 30% | 0.7156 | **0.2938** | 83.32 |

**Null.** Every classifier arm is worse on rho, by 0.03 to 0.11, and the best top-end numbers (+0.0026 precision for the
top-30% blend, +1.1 percentile points for the top-30% classifier) are inside the seed-to-seed spread. The coarser the
threshold the less is lost, which is the signature of information thrown away by discretising rather than of a better
objective. **So four separate ways of targeting the top end -- activity weighting, pairwise ranking, NDCG and now
binarised classification -- all fail**, which makes a stronger statement than any one of them: the top end is hard here
because the label is noisiest where activity is highest, not because squared error is the wrong objective. Worth noting
that Orro et al.'s own task *is* classification (their label is a binary fitness call), so this is not a criticism of
their design -- it is a finding about ours.

## 19. The field's performance ceiling is mis-derived, and correcting it triples the apparent headroom (20 Nov)

This is the most consequential thing the literature pass produced, and it is a contribution rather than an import.

**What the field uses.** Konstantakos et al. (2022, *Nucleic Acids Research* 50:3616-3637), a widely-cited review that
sets up the benchmarking frame for this field, writes: *"The upper bound is based on a previous study (8), which showed
that the measured efficiencies are not perfectly correlated even for data from the same assay and cell line.
Specifically, they showed that for datasets where replicates are available, the Spearman correlation is in the range of
0.71-0.77. This illustrates the quality of the data and suggests that a correlation of ~0.7 constitutes an upper limit
of any prediction."* Reference (8) is Haeussler et al. (2016). They then set 0.4 as the threshold for calling a tool
successful. Verified in the full text, not from a snippet.

**Why that is wrong, by two steps, both in the same direction.** A replicate-to-replicate correlation *r* is a
reliability, not a ceiling. The largest correlation any predictor can have with a noisy observed target is the square
root of that target's reliability -- the standard attenuation relation -- and when the target is an *average* of
replicates, as essentially every released activity score is, its reliability is raised by Spearman-Brown to
`k*r/(1+(k-1)*r)`. Taking *r* itself as the ceiling drops the square root and ignores the averaging.

| replicate agreement *r* | ceiling vs a single replicate, sqrt(r) | reliability of a 2-replicate mean | **ceiling vs that mean** |
|---:|---:|---:|---:|
| 0.71 | 0.843 | 0.830 | **0.911** |
| 0.77 | 0.877 | 0.870 | **0.933** |
| 0.8097 *(ours, measured)* | 0.900 | 0.895 | **0.946** |

On the review's own numbers the attainable ceiling is **0.91-0.93, not ~0.7** -- an understatement of **0.21-0.23**, and
**+0.14-0.18 from the missing square root alone**, before any averaging correction. Our Finding 6 is the worked example
of the corrected route: replicate agreement 0.8097 on crisprHAL's own per-replicate counts, Spearman-Brown 0.8948,
square root **0.946**.

**What it changes, and this is the point.** Under the field's ceiling a bacterial model at rho 0.695-0.782 or a human one
at 0.6-0.8 looks saturated, and the rational conclusion is that the remaining error is irreducible noise. Under the
corrected ceiling:

* models at rho ~0.70 sit at **75-77%** of what is attainable;
* our own tuned model at 0.7314 sits at **77.3%** of 0.946, with **0.215 rho** of real, repeatable signal unexplained;
* so *everyone*, us included, is at about three-quarters of the ceiling while the frame says they are at the top of it.

That reframes this project's "0.21 rho unexplained" from a modest caveat into a claim about the field: there is roughly
three times more headroom than the standard benchmarking frame implies, and the reason nobody is looking for it is a
missing square root. It also means the 0.4 success threshold is far too lenient. **This is a self-contained result that
needs no new data and would stand as a short methodological comment on its own.**

*What would make it stronger, and is not done:* recomputing corrected ceilings for the specific benchmark datasets the
review tabulates, which needs their per-replicate counts rather than the published aggregate scores. We did it for one
label (crisprHAL's curated score) because their replicate counts are released; most are not.

## 20. Two of our own questions, not imported ones (20 Nov; `novel_followups.py`, `fold_distance.py`)

### 20.1 Species-relative composition: the report's "cheapest portability lever" is a null, and the null is mechanistic

Part 3's limits table named this as *"the single cheapest thing that could make the representation species-portable"*:
family A's strongest column is a **raw** GC fraction, K-12 is 50.79% GC and *C. rodentium* 54.72% (both reproduced here
from the fastas), so a flank at 52% GC is above background in one genome and below it in the other -- the feature
carries the opposite sign of local enrichment across the two. Expressing each window as a percentile of its **own**
genome's distribution of that statistic should fix the sign.

A design note that decided the experiment: **within one genome this cannot change anything**, because a percentile map
of a single column is monotone and boosted trees are invariant to monotone transforms of individual features. So the
home cohort is only a check that it is exactly a no-op, and the real test is transfer.

| 16 raw composition columns, tuned configuration | *C. rodentium* rho (25,210 guides) | home gene-grouped CV |
|---|---:|---:|
| absolute, as shipped | **0.7142** | 0.7342 |
| species-relative percentile | 0.7105 | 0.7340 |
| difference | **-0.0037** | -0.0003 |

**Null, and slightly the wrong way.** The home difference is -0.0003, which confirms the monotone-invariance prediction
and so validates the setup. On transfer the absolute fraction is **better** by 0.0037.

*The reading, which is worth more than the portability gain would have been.* If the flank effect were about being
GC-rich *for this genome* -- local enrichment against background -- the percentile should have won. It loses, so the
effect tracks **absolute base composition**, not composition relative to genomic context. That points at a physical
property of the DNA itself (duplex stability, bendability, protein affinity at a given composition) rather than at
anything the cell reads relative to its own background, and it is consistent with Finding 8's result that shape
descriptors are a reparameterisation of composition. The limits-table item is retired: absolute is the right
parameterisation, and the 9-12% lost on cross-organism transfer is not recoverable this way.

### 20.2 The train/test sequence-distance statistic our comparators report, and ours

Browne et al. check Hamming distance between training and held-out guides; Yu et al. report minimum and median (7 and
21). We checked exact duplicates and grouped folds, but never published a distance. Adopting it (`fold_distance.py`):
for every validation guide, the minimum Hamming distance to any training guide.

| cohort / fold scheme | min | 1st pct | median | fraction with an identical training guide |
|---|---:|---:|---:|---:|
| curated *E. coli* / gene-grouped | **3** | 4 | 6 | **0.000** |
| curated *E. coli* / random rows | 3 | 4 | 6 | 0.000 |
| human / twin-grouped | **3** | 4 | 6 | **0.000** |
| human / random rows | **0** | 0 | 6 | **0.391** |

**Two things, and the second is the better one.** First, the bacterial cohort is clean: no validation guide has a
training guide closer than 3 substitutions, under either scheme, so the report's claim that grouping covers
near-duplicate leakage is now shown rather than asserted. (The gene and 100 kb grouping still matter, but for the
*positional* features, which is a different axis of leakage from sequence similarity.)

Second, **the statistic recovers section 16.2's leak from an entirely different measurement, and the two agree
numerically.** Under row-wise human folds 39.1% of validation rows have an *identical* guide in training; under
twin-grouped folds, none. And 39.1% is what the twin count predicts independently: 49% of rows have a twin somewhere,
and 5-fold CV puts 80% of the matrix in training, so 0.49 x 0.8 = 39.2% of validation rows should find their twin
across the split. A performance collapse (0.5076 -> 0.2515) and a distance statistic computed from sequence alone,
arriving at the same number from opposite directions.

## 21. Biology out of the model, by routes redundancy does not disqualify (20 Nov; `mechanism.py`)

*Why this was overdue.* The user's criticism was fair: most of what this project contributes beyond the model is a
warning. Finding 5 is partly to blame -- it says that on a matrix where 99% of columns regenerate from the 20-mer,
column-level importance is a statement about the selector -- so the project had been cautious about reading mechanism
off the model at all. The way out is to use routes where there is no model to be confounded: the label against the
sequence directly, and partial associations.

### 21.1 The flank effect is GC, it is symmetric, and it peaks at 250-500 nt

Partial Spearman of each flank window's composition with the label, holding **target** GC fixed (33,567 guides, no
model involved; `mechanism_distance_profile.csv`). Sign convention checked twice against the report: flank GC is
positively associated with activity and target GC negatively, and both reproduce here (+0.14 to +0.16 marginal for
flank GC, -0.147 for target GC), so a positive number means more cutting.

| statistic | side | 50 nt | 250 nt | 500 nt | 1,000 nt |
|---|---|---:|---:|---:|---:|
| GC | upstream | +0.172 | **+0.203** | +0.196 | +0.173 |
| GC | downstream | +0.146 | **+0.197** | +0.194 | +0.181 |
| purine | upstream | -0.000 | +0.001 | -0.005 | -0.005 |
| purine | downstream | -0.007 | -0.018 | -0.014 | -0.000 |

**Three statements, each a constraint on mechanism rather than a feature importance.**

1. **It is GC, not base composition in general.** Purine fraction is flat at every distance and on both sides, within
   +-0.018 of zero, while GC runs +0.15 to +0.20. So this is not a generic composition or strand-chemistry effect. It
   rules out anything keyed to purine/pyrimidine asymmetry and points at GC-specific physics -- duplex stability,
   stacking, melting -- which is the same direction as 20.1's finding that the effect tracks *absolute* composition
   rather than enrichment against genomic background, and as Finding 8's result that shape descriptors are a
   reparameterisation of composition.
2. **It is symmetric.** Upstream and downstream profiles agree to within 0.026 at every window. A directional process
   -- replication fork direction, transcription direction, one-sided resection -- would not produce that. Worth putting
   beside the orientation result (Jacky's, delta 0.051 against a curated TSS): orientation matters, but it cannot be
   acting through flank *composition*, because composition is side-blind. Those are two separate effects.
3. **There is a length scale, and it is 250-500 nt.** The association rises from 50 nt to 250 nt and falls again by
   1,000 nt, on both sides. That is far longer than anything Cas9 contacts (~20-30 nt) and far shorter than nucleoid
   macrodomains (hundreds of kb). It is one to three persistence lengths of duplex DNA (~150 bp). *Hypothesis, not a
   result:* the effect tracks the local mechanical or topological environment over a few persistence lengths. It is
   stated as a hypothesis because the measurement is a length scale and nothing here tests the physics.

### 21.2 Position x base design rules, and one of them inverts between kingdoms

Effect of each base at each guide position on the label, in SD units, computed straight from the 33,567 protospacers
and their labels -- no model, no selector (`mechanism_position_base.csv`; 95% intervals from the normal approximation
to the SE of a mean over thousands of guides). Position 1 is PAM-distal, 20 is PAM-proximal.

| | A | C | G | T |
|---|---:|---:|---:|---:|
| positions 1-7 | all within +-0.04 | | | |
| 14 | -0.008 | **-0.147** | +0.012 | **+0.141** |
| 15 | -0.033 | -0.133 | +0.103 | +0.088 |
| 17 | -0.022 | +0.125 | -0.086 | -0.015 |
| 18 | +0.075 | -0.060 | **-0.266** | **+0.210** |
| 19 | -0.115 | -0.161 | +0.138 | +0.152 |
| 20 | +0.193 | -0.142 | **-0.322** | **+0.348** |

**The seed region carries all of it.** Positions 1-7 are flat -- every base within 0.04 SD of zero -- and the strongest
twelve effects are all at positions 14-20. That agrees with two independent measurements: our own gain-by-position
profile (eight PAM-proximal positions carry 63% / 62% of split gain, section 14) and Orro et al.'s SHAP profile on a
human base-editing screen, which peaks at positions 19 and 20. Three routes, two organisms, two assays, one answer
about where along the guide the signal lives.

**It is mostly the GC rule, but not entirely.** Positions 18 and 20 follow it -- G and C depressed, A and T raised --
which is the target-GC effect resolved by position. Position 19 breaks it: G is *favoured* there (+0.138) while C is
disfavoured (-0.161). So there is position-specific base chemistry on top of composition.

**And the largest single effect appears to invert between kingdoms.** G at position 20, immediately 5' of the PAM, is
the most disfavoured base-position combination we measure, at **-0.322 SD** [-0.343, -0.300]. The eukaryotic literature
consistently reports the opposite: G at position 20 is a *favoured* base and one of the main drivers of the Doench
score. If that holds, it joins the GC inversion already in the report (target GC against activity: -0.20 here, +0.02 in
human) to make a coherent statement -- **the guide-intrinsic design rules invert between *E. coli* and human** -- which
would also explain, mechanistically rather than by appeal to "different organism", the field's repeated observation
that mammalian-trained predictors transfer poorly to bacteria.

*Status: our measurement is firm, the comparison is not yet.* The human side comes from reviews and a third-party
calculator, not from primary weights, and positional numbering conventions differ between papers (some number from the
PAM, some from the 5' end), which is exactly the kind of detail that can flip a sign. Confirming it needs Doench et
al.'s 2016 supplementary weights read directly. **Do not put the inversion in a draft until that is done**; the
*E. coli* matrix itself can go in now.

### 21.3 The design rules do not transfer between kingdoms, and the strongest one inverts

The right way to settle 21.2's open question was not to read Doench et al.'s fitted weights -- those come from a
regularised regression over many correlated features and are not per-position marginals, so comparing them with our
statistic would be apples to oranges. Instead: **run our estimator on their data.** Same code, same units, both
organisms. The human matrix is deduplicated first (17,421 rows decode to 13,138 distinct 20-mers, and a repeat is a
repeat *measurement*, so labels are averaged within a guide), which also sidesteps section 16.2's problem.

*Sign convention checked before reading anything*, because it is the one thing that could manufacture this result.
Target GC against the label: **-0.147 in *E. coli*** (report: -0.20) and **+0.018 in human** (report: +0.02). Both
reproduce the report's independently established signs, so in both cohorts a higher label means more activity.

| position 20 (PAM-proximal) | *E. coli* | human |
|---|---:|---:|
| G | **-0.322** | **+0.131** |
| T | **+0.348** | **-0.170** |
| A | +0.193 | +0.060 |
| C | -0.142 | -0.121 |

| | value |
|---|---|
| rank correlation of the two full position x base matrices (80 cells) | **-0.052** |
| cells clear of zero in *both* organisms that have **opposite** signs | **15 of 27** |

**Result: the position-specific base preferences of the guide are essentially unrelated between the two kingdoms**
(rho = -0.05, i.e. no relationship rather than an attenuated one), **and the strongest preference in each inverts.** G
immediately 5' of the PAM is the most *disfavoured* base-position combination in *E. coli* and a *favoured* one in
human -- which is what the eukaryotic literature reports independently, where G at position 20 is described as a main
driver of the Doench score. T inverts with it.

This is the finding 21.2 flagged and would not claim, now settled by matched measurement rather than by cross-reading
someone else's weights. Three things follow:

1. **It is a positive biological result, not a warning.** Together with the GC inversion already in the report it says
   the *guide-intrinsic* design rules are kingdom-specific, while the *flanking-context* effect is the half that
   crosses (Part 3).
2. **It explains an observation the bacterial literature keeps making without an explanation** -- that
   mammalian-trained predictors predict poorly in bacteria. The reason is not "different organism" in the abstract: the
   position weights they encode point the wrong way.
3. **It is a design rule a bench scientist can use today.** Avoid G and prefer T immediately 5' of the PAM in
   *E. coli*; the opposite of what a human-derived tool will tell you.

*Limits.* Two different assays (survival after cutting against an indel/knockout score), so the comparison is of
design rules rather than of mechanisms, and nothing here says *why* they invert. The human matrix is a single cohort.
The 15-of-27 figure is about sign agreement among jointly-significant cells, not a formal test of the matrices'
independence.

### 21.4 The flank signal has no structure finer than about 250 nt

Browne et al. searched input *length* and found the gains level off. The orthogonal question is *resolution*: how
finely does the flank have to be described? If Finding 2 is right that the effect is a smooth gradient with no motif
and no dependence on window edges, there should be a resolution floor. Equal-width bins of the 1,000 nt each side, GC
and purine per bin, gene-grouped 5 folds x 3 seeds, tuned configuration (`novel_resolution.csv`):

| description | columns added | rho | share of the composition signal |
|---|---:|---:|---:|
| base only | 0 | 0.5617 | |
| one bin per side (1,000 nt) | 4 | 0.6462 | **75.7%** |
| two bins (500 nt) | 8 | 0.6616 | 89.6% |
| four bins (250 nt) | 16 | 0.6679 | **95.2%** |
| eight bins (125 nt) | 32 | 0.6701 | 97.2% |
| twenty bins (50 nt) | 80 | 0.6718 | 98.7% |
| fifty bins (20 nt) | 200 | 0.6687 | 96.0% -- *it turns over* |
| family A's four nested windows | 24 | **0.6732** | 100% (reference) |
| all of family A | 348 | 0.7314 | |

**There is a floor and it is coarse.** Four numbers -- GC and purine over the whole kilobase on each side -- carry
three quarters of the composition signal. Sixteen carry 95%. Doubling the resolution past 250 nt bins buys +0.0022 and
redoubling buys +0.0017. And at 20 nt bins it **turns over** -- 200 columns score below 80 and below 32 -- because fine bins are noisier
individually and crowd the base columns out of a fixed selector budget. So **the flank effect has essentially no
spatial structure below ~250 nt, and describing it more finely actively costs**, which is the same
length scale 21.1's distance profile peaks at, reached by a completely different construction. (Family A's 24 nested
columns beat 80 equal bins, which is what one would expect: nested windows at four scales are a better basis for a
signal with one characteristic scale than fine bins at a single scale.)

Two consequences. *Mechanistically*, a process that produced fine structure -- a motif, a positioned protein, a
periodic feature -- would not give this curve; a bulk property averaged over a few hundred bases would. *Practically*,
the flank featuriser could be about four columns per side rather than 174, which is most of the remaining end-to-end
cost (section 13) and would make the representation trivially portable.

### 21.5 Which pairs carry the interaction: the flank meets the seed

Section 14 found 37% of what trees add over a linear model is pairwise but never said *which* pairs. A depth-2 model
can express exactly pairs, so its (root, child) splits **are** the interactions, with none of SHAP's additivity
assumptions. Gain share by block pair and by specific column pair (`mechanism_pairs_*.csv`):

| block pair | share of interaction gain |
|---|---:|
| flank window composition x flank window quantum | 0.058 |
| **protospacer indicators, positions 16-20 (seed) x protospacer dimer quantum** | 0.048 |
| **flank window composition x protospacer basepair quantum** | 0.048 |
| flank window quantum x protospacer basepair quantum | 0.047 |
| flank window composition x protospacer dimer quantum | 0.043 |
| seed indicators x seed indicators | 0.039 |

| strongest specific pairs | share |
|---|---:|
| `eng.flank.comp.up250.gc` x `p20basepair.Hlgap.eVEraw` | 0.0186 |
| `p18dimer.Hbond.energyraw` x `p19dimer.Hbond.stackingraw` | 0.0163 |
| `eng.flank.win.dn500.trimer.Hbondenergy.mean` x `p20basepair.Hlgap.eVEraw` | 0.0159 |
| `eng.flank.comp.up250.gc` x `eng.flank.win.dn500.trimer.Hbondenergy.mean` | 0.0137 |

**The dominant interaction is between the flanking kilobase and the seed region**, and the single strongest pair is
250 nt upstream GC against a property of **position 20** -- the same window that 21.1 finds the distance profile peaks
at and the same position that 21.2 finds carries the strongest base preference and the cross-kingdom inversion. Three
analyses built on different principles (partial correlation, marginal base effects, depth-2 split gain) converge on
the same two objects. So the flank effect and the seed effect are **not additive**: how much the surrounding
composition matters depends on what the PAM-proximal bases are.

*And the interaction is diffuse.* No block pair exceeds 5.8% of interaction gain and no specific pair exceeds 1.9%, so
this is not a handful of special pairs but a broad coupling between two regions -- which is what Finding 2's "smooth
gradient, no motif" predicts, and the reason the pairwise term is 37% of a small total rather than a discrete rule.

### 21.6 The human flank gain, re-run honestly: it survives at half the size

Section 16.2 left three statements resting on row-wise human folds. The additivity ratio was withdrawn there. This is
the second: the **+0.052** (measured here as +0.048) family-A increment on the human matrix, which Part 2 uses for the
claim that flanking context is the half of the representation that crosses kingdoms. Re-run with folds that keep
identical protospacers together (`human_shape --stage 7 --twin`, 3 seeds x 5 folds, 16,490 located guides):

| arm | row-wise folds | twin-grouped folds |
|---|---:|---:|
| `h_base` | 0.3807 | 0.3063 |
| `h_base+A` | 0.4287 | **0.3289** |
| `h_base+A+mc` (shape on top) | 0.4470 | 0.3466 |
| **family A increment** | **+0.0480** | **+0.0226** (sd 0.003 over 15 fits) |

**The claim survives at half the size.** Family A is still worth +0.0226 on the human matrix with honest folds, clear
of zero, so "flanking context is the part of the representation that crosses kingdoms" stands -- it is simply a +0.023
effect rather than a +0.05 one. Both levels drop under grouped folds (0.38 -> 0.31 for the base), which is the leak
being removed from the baseline as well as from the arm, and the *increment* is what the claim rests on.

*An observation not developed here.* Shape on top of family A adds **+0.0177** in human under twin-grouped folds and
+0.0183 under row-wise ones -- stable across fold schemes, so not a leak artefact -- against essentially zero in
*E. coli* (Finding 8). That is a kingdom difference in whether DNA-shape descriptors are a second channel or a
reparameterisation, and it is the kind of thing Finding 8's limits section anticipated. The human family A is a
teammate's hg38 build rather than ours, so the two are not strictly comparable, and the human arm is otherwise stopped;
flagged for whoever picks it up.

## 22. The per-locus precompute, and a sweep for loose ends (20 Nov; the user asked for the precompute, then for the whole project to be checked for open questions and each closed rigorously)

### 22.1 Family A from a locus instead of from a guide (`flank_locus.py`)

Section 13 made the featuriser fast; it did not make it *cheap*. `a_flank_fast` still gives every guide its own two
1,000-nt flanks and re-indexes four k-mer series over each of them, so at 0.068 ms per guide it was **three quarters of
the 0.093 ms end-to-end bill**. That is work paid per guide for information that is shared: *E. coli* carries an
NGG-flanked site about every 8.6 nt, so under the old path each base of the chromosome is scanned roughly 150 times.

**What replaces it.** Scan a stretch of chromosome once, store cumulative tracks along it, and answer every guide inside
that stretch by differencing them:

| column group | how a window is answered |
|---|---|
| `comp.*.gc`, `comp.*.purine` | cumulative base counts; one subtraction (purine is complemented for a minus-strand guide, GC is not) |
| `win.*.mean`, `win.*.sd` | cumulative sum and sum of squares of the tensor series, centred on the lookup table's own mean so the variance does not cancel; two subtractions |
| `comp.*.maxrun` | the one column that is **not** a sum of anything -- the longest homopolymer run inside a window. Still O(1): list the maximal runs of the stretch once, and the answer is the better of the two truncated boundary runs and the longest run strictly between them, which a sparse table over run lengths gives in two lookups. A window of *w* nt spans at most *w* runs, so the table needs `ceil(log2(w)) + 1` levels |
| one-hot, per-position tensors | direct gathers at the 26 labelled offsets around the cut, complemented and reversed for a minus-strand guide |

Nothing reads a stored flanking string: a guide is a plus-strand coordinate and a strand, which is what a design tool
actually has. `base_fast.matrix_fast` gained a `codes=` argument for the same reason -- a design run holds its 20-mers as
genome array slices, and turning them into Python strings only to turn them back into the same codes is pure overhead.

**Verified against the path it replaces**, on all 33,567 curated guides: same column names in the same order, same
missing-value pattern, **largest relative difference 4.6e-12** (floating-point reassociation, nothing else), zero columns
above 1e-9. Two checks come free with it and both pass: the stored flanking strings in the guide index agree with the
genome exactly, and the protospacers regathered from the chromosome by coordinate match the screen's own to the base.

**Cost, at the density a design tool meets** (every NGG site in a stretch, one per ~8.6 nt):

| stretch | sites | `a_flank_fast` | `flank_locus` | of which precompute | speed-up |
|---|---:|---:|---:|---:|---:|
| 1 kb (about one gene) | 123 | 0.0614 | 0.0113 | 0.0051 | 5.4x |
| 10 kb | 1,153 | 0.0604 | 0.0044 | 0.0009 | 13.6x |
| 100 kb | 11,671 | 0.0632 | **0.0039** | 0.0005 | **16.1x** |
| 1 Mb | 113,201 | 0.1383 | 0.0042 | 0.0005 | 33.1x |

(ms per guide, one thread.) End to end -- featurise, select, impute, predict -- on the same stretches:

| ms per guide, one thread | 1 kb | 100 kb | 1 Mb |
|---|---:|---:|---:|
| original champion | 0.0234 | **0.0223** | 0.0300 |
| **tuned XGBoost (d099x)** | 0.0392 | **0.0361** | 0.0477 |
| average of 5 XGBoost | 0.0890 | 0.0835 | 0.1003 |

**The tuned model goes from 0.093 to 0.036 ms per guide, and from 13x to 34x faster than crisprHAL 2** (54x for the
champion). Three honest qualifications, because each is a real limit of the measurement:

1. *The precompute is paid per nucleotide, not per guide*, so the gain depends on guide density. At the **curated
   cohort's** density -- one guide every 138 nt, because that screen samples genes rather than tiling -- the same code
   gives only 3-5x. The 16x is a statement about designing guides, not about re-scoring a screen.
2. *At 1 Mb the bottleneck moves.* 113,201 guides x 6,517 float32 columns is a 2.95 GB feature matrix, and per-guide cost
   rises again (0.0039 -> 0.0042 for the flank block, 0.036 -> 0.048 end to end). A design run should chunk at tens of
   kilobases; nothing is gained by going wider.
3. *No number in the report moves.* The columns are identical to 4.6e-12, so accuracy, every ablation and every finding
   are untouched. This is an engineering result and is reported as one.

**It also retires an open item.** Section 21.4 ended with "the flank featuriser could be about four columns per side
rather than 174, which is most of the remaining end-to-end cost". The cost half of that argument is now gone: the flank
block is 0.0039 of a 0.0361 ms bill, so the four-column version would save about 0.003 ms per guide -- and 21.4's own
ladder prices it at **0.6462 against 0.7314 rho**, a loss of 0.085. It was only ever attractive because featurisation
was expensive. It is not, so it should not be done.

### 22.2 The ceiling correction, parametrically, so it no longer needs anyone's replicate counts (`ceiling_table.py`)

Section 19 corrected the field's ceiling and had to end *"Not done: corrected ceilings for the specific datasets the
review tabulates, which needs their per-replicate counts. Most are not released."* That is the wrong shape of gap to
leave open, because the correction needs only two numbers a dataset's own paper states -- the replicate agreement *r*
and how many replicates *k* the released label averages -- and both steps are arithmetic. So it is tabulated over the
whole plausible range of both (`ceiling_parametric.csv`), which lets anyone apply it to any row of that review, or to a
dataset published tomorrow, without re-deriving it. The three rows the report already quotes are reproduced exactly
(0.9113, 0.9328, 0.9460).

The useful consequence is that **the conclusion does not depend on pinning down anyone's *r* and *k* at all**:

| | *r* = 0.50 | 0.60 | 0.70 | 0.71 | 0.77 | 0.80 | 0.90 |
|---|---:|---:|---:|---:|---:|---:|---:|
| ceiling, *k* = 1 (no averaging at all) | 0.707 | 0.775 | 0.837 | 0.843 | 0.877 | 0.894 | 0.949 |
| ceiling, *k* = 2 | 0.817 | 0.866 | 0.908 | 0.911 | 0.933 | 0.943 | 0.973 |
| where rho 0.70 sits, *k* = 2 | 86% | 81% | 77% | 77% | 75% | 74% | 72% |

Read along the review's **own** replicate range, *r* = 0.71-0.77: a model at rho 0.70 is at **80-83%** of attainable
even under the most conservative possible assumption, that the released label is a *single* measurement with no
averaging at all, and at **75-77%** if it averages two. It is never at the ceiling, for any *k*. So the correction does
not depend on recovering anyone's replicate count -- the only way "~0.7 is an upper limit" comes out right is if
replicate agreement were near 0.5 *and* labels were unaveraged, and the review itself states that agreement is 0.71-0.77.

*What the table is not.* Exact for Pearson correlations with independent additive replicate noise; Spearman's rho is a
rank correlation, so these are close approximations. And both steps assume replicate noise is independent -- shared batch
effects inflate *r* and so inflate the ceiling, a real systematic difference between replicates deflates it. That is
an assumption here as in the field's own derivation, and nothing in this section tests it. (An earlier attempt
compared the WT and eSpCas9 screens and found 30% of their disagreement predictable from sequence; since those are two
different enzymes that is expected biology, not evidence about replicate independence -- see REMOVED.md. Finding 6 avoids
the question by using crisprHAL's released per-replicate counts.)

### 22.3 An upper bound on every local shape predictor, including the one we could not run (`local_sequence_bound.py`)

Finding 8 tested tabulated DNA shape -- DNAshapeR's pentamer table, 5 bp of context -- and found nothing on top of family
A. **Deep DNAshape**, which reads up to **7 bp** of context, was cloned and never run: the sandbox refuses to execute
third-party model code, and running a downloaded model is not prudent in any case. So the finding has had to carry the
caveat *"the wider context is what was not tested"*, which leaves it open to the obvious objection that the next shape
predictor along might work.

That objection can be closed without running anyone's model, because of what a shape predictor **is**. Its output at a
position is a deterministic function of the handful of nucleotides around it. Over the inner flank, therefore, its entire
output is a function of the local sequence -- so hand the model that sequence explicitly and see what it buys. Family A
already one-hot encodes u10..u1, the PAM's N and d1..d15; this adds the 75 positions it does not reach, out to +-50 nt
(u50..u11 and d16..d50; 300 columns), which makes every 7 bp-context feature from u47 to d47 a function of columns the
model now holds. Protocol is the project's standard and identical to 16.1's, so the numbers line up with it: gene-grouped
5 folds x 3 seeds on the 30,203 guides with a gene label, top-900 ranking fitted inside each training fold, and a
**shuffled control** carrying the same 300 columns permuted across guides, because 300 new candidates could dilute a
fixed selector budget whatever they contain.

| configuration | arm | rho | difference from base+A | 95% CI | folds up | local columns picked, of the budget |
|---|---|---:|---:|---|---:|---:|
| **tuned (d099x)** | base+A | **0.7314** | -- | | | 0 of 450 |
| | + the inner +-50 nt | 0.7316 | **+0.0002** | [-0.0004, +0.0008] | 8/15 | 8.7 |
| | + the same, shuffled | 0.7309 | -0.0004 | [-0.0012, +0.0003] | 6/15 | 5.3 |
| champion | base+A | 0.7151 | -- | | | 0 of 300 |
| | + the inner +-50 nt | 0.7144 | -0.0008 | [-0.0015, -0.0001] | 6/15 | 2.1 |
| | + the same, shuffled | 0.7152 | +0.0001 | [-0.0006, +0.0008] | 8/15 | 0.9 |

**Nothing is there.** At the capacity that *can* use flank columns -- Finding 4's point, and the reason the bound is
measured at the tuned settings rather than only the champion -- the explicit local sequence is worth **+0.0002 rho, with
an upper confidence bound of +0.0008**. It is indistinguishable from the same columns shuffled; the selector does not
reject it, it picks 8.7 of them out of 450 and picks 5.3 of the noise ones, which is the clearest form of the result: the
ranking cannot tell the real local sequence from noise. At the champion's smaller budget the real block is very slightly
negative and the shuffle is not, which is dilution noise at a 300-column budget rather than anything about the columns.

**What this bounds, stated exactly, because it would be easy to overclaim.** Two measurements sit side by side: the
pipeline gains at most +0.0008 rho from holding the inner +-50 nt explicitly, and Finding 8 separately measured the
5 bp-context *reparameterisation* of exactly that sequence and got nothing. What remains logically possible is that a
7 bp-context predictor is a better-*shaped* feature for the same information -- a learnability claim, not an information
one. That is the smallest residue this question reduces to without executing the model, and the prize is capped at
+0.0008 rho either way. The report's Finding 8 limits section now says that instead of "not tested".

*Two checks that came free.* `base+A` at the tuned configuration gives **0.7314**, reproducing the report's headline rho
to four decimals through a separately written cohort builder; and the register's row 3 is narrowed to what it should have
been all along -- not "shape", but specifically a *measured*, non-sequence-derived quantity such as a stiffness matrix,
which no local predictor supplies.

### 22.4 Two modules did their work at import, and one of them overwrote its own result file (`import_check.py`)

Found by accident, while writing a script that only meant to check that every module in the package loads. Importing
`sgrna.controls.equiv_check` refitted two models and **rewrote `featuriser_equivalence.csv`** with timings measured on
a machine that happened to be running an experiment, which then made the audit fail on two numbers that had nothing wrong
with them. Importing `sgrna.paper.verify_numbers` ran the whole audit and raised `SystemExit` **in the importing
process**, which is why the sweep never finished and the cause took a moment to find. `strand/strand_recoverable.py` has
the same shape and writes a results file at import too.

All three were written as scripts with their body at the top level, which is convenient to run and quietly unsafe to
import. Their bodies now live in `main()` behind a `__main__` guard; the audit still reports the identical 806 checks and
0 mismatches afterwards, which is the evidence that the move changed nothing.

**The guard against it coming back** is `import_check.py`, which asserts two things and is run by the audit:

* every module under `sgrna/` imports without raising -- 150 modules when this was written (146 after the 22 Nov
  reorganisations, which removed modules, added package markers, a reference checker and a map generator, and merged `screens` into `compare`), 2 excluded by name with the reason recorded
  (`vs_crisprhal_wt_hal` reads `sys.argv[1]` at the top level and needs the TensorFlow venv; the second was `controls/numcheck`, a
  document-coverage script pinned to the shared repo's absolute paths, removed on 22 Nov -- see REMOVED.md). This is also the only check in the project that
  the code *loads*, as distinct from the audit's check that the numbers match their files;
* the sweep leaves `results/` byte-identical -- all 675 files hashed before and after, 0 changed.

The sweep runs in a subprocess, because the entire point is that an unsafe module may exit or write and neither should be
able to reach the caller.

*Worth saying plainly:* this is a mistake of mine that cost two wrong audit lines and a confusing half hour, and the only
reason it did not quietly corrupt a reported number is that the two rows it overwrote were timings the audit checks.

### 22.5 The sweep itself: what was found, and where the answer now lives

The user asked for the whole project to be checked for loose ends and open questions, and for each found to be closed
rigorously. What the sweep turned up, in the order it was found:

| found | kind | what was done |
|---|---|---|
| Three places said the mixed-effect formulation was **untried**; 18.1 had run it the day before | stale claim | all three rewritten with the result; the audit now fails if any of the four stale phrases returns |
| The audit's check count was quoted as **682, 784, 799 and 682** in four documents | drift | all four set to the real count, and the audit now checks its own quoted count in all four, so they cannot separate again |
| `PAPER_FLOW.md` planned four figures and listed seven built ones in a second table | internal contradiction | one table, with the section each figure belongs to |
| `fig7_pipeline` had "799 checks" drawn into it | a volatile number inside a vector figure | replaced with "every number recomputed". A figure should not need regenerating when a check is added; `figures.py --fig 7` also no longer truncates the manifest to one row |
| `PROGRESS_REPORT.md` cited a file called final_eval, which does not exist | dangling reference | the file is `final_eval_espcas9.csv`; the numbers it supports (0.7842 against 0.7821) check out |
| Importing the package ran the audit, exited the process, and overwrote a result file | hazard, and it had already caused two wrong audit lines | 22.4 |
| "Not done: corrected ceilings for the review's datasets" | an open item that did not need to be | 22.2 |
| "Deep DNAshape: not run" | an open item that could be bounded instead | 22.3 |
| "the flank featuriser could be four columns per side" | an open item whose premise had changed | 22.1 |
| Open questions scattered across two documents in four phrasings | no single list, so staleness was invisible | **the open-questions register**, report Part 4. Nine genuinely open, six closed with where |

**Ten questions remain open and the register says why each one is** (nine when this section was first written; the tenth, on 22 Nov, is in section 23). None of them is open through oversight: four need
data this project does not have (a retuned crisprHAL 2, a processed occupancy track, a measured stiffness matrix, an
untouched cutting screen), two need an experiment no pooled screen can provide, one was stopped by the user, one needs
per-guide read counts, and one needs a document I cannot read. That is the honest end state, and it is now in one place
where the next person can see it without reading 5,700 lines.

## 23. Consolidation: what the code is, what was removed, and what the sweep found in the evidence (22 Nov)

The user asked for the code to be explained, overlapping or outdated modules combined, results nobody agreed were worth keeping
removed (with a file listing them), and for the repository to be made readable. Where each part is recorded:
`CODE_MAP.md` (what everything is, generated from the code), `REMOVED.md` (what went and what was brought in), the report's Part 4
register (what is still open).

### 23.1 The finding about the size: it is not padded

The test applied to every module and result file: kept if the report names it, the audit reads it, a kept module uses it (including
through file names built at run time), or a teammate's document cites it. Only three modules and one directory of tracked debris
failed every test. Across the package only one 8-line function is duplicated. The code is roughly a hundred one-question scripts,
each the provenance of a sentence in the report; the lever for a smaller repository is the report's scope, not tidying. The
by-section table in `CODE_MAP.md` is the price list.

### 23.2 What was done

* **Removed** `catboost_info/` (tracked training-log debris), `interpret/decision_scale.py` (never run), `cohorts/ceiling2.py`
  (superseded by Finding 6; its result -- 30% of the WT-vs-eSp disagreement is predictable -- is recorded in `REMOVED.md`),
  `controls/numcheck.py` (superseded by the audit), and two superseded Colab drafts folded into `crisprhal_wide_window.py`.
* **Reorganised** `post_freeze/`'s 52 flat modules into eight themed subpackages (`tuning`, `vs_crisprhal`, `speed`, `shape`,
  `nuclease`, `human`, `signal`, `paper`) by `git mv`, so history follows. The themes were not imposed: they follow the clusters
  of the import graph (the shape modules import each other, the nuclease modules import each other, and so on). Verified by import of all 157 modules, by the audit, and by re-running `clean_vs_hal` (three model
  fits through the `tuning -> vs_crisprhal` chain) into a scratch copy of the results: every cell identical.
* **Did not merge modules line by line.** There is nothing to deduplicate, every module has its own `main`/`run`, and merging them would
  make the one-module-one-claim provenance harder to follow. The one real merge was the Colab script.

### 23.3 What the sweep found, in the order it found it

| found | what it was | what was done |
|---|---|---|
| the report's **R2 0.963** (excess twist from dinucleotides) had no producer | a number from a session whose code was not kept | `geom_importance` now computes it; it does not reproduce (0.968 ridge, 0.937 boosting; 0.86-0.97 across the five); report and log corrected, audited |
| **221 stale references in 77 files**, all from my own earlier reorganisation | every frozen module's "how to run" line, `RESULTS.md`, the README | repaired mechanically where a name maps to exactly one module; `paper/doc_refs.py` now fails the audit if one goes stale |
| `vs_crisprhal`, `data_efficiency` and four modules built on them **could not be re-run as documented** | `ROOT.parent / "results"` assumes a checkout layout that `run_ext.sh` does not produce | one resolver in `common.py` that tries both layouts, does not raise at import, and fails clearly on use |
| Finding 5's table **cited seven families but is five** | SHAP is undefined for the two linear models | caption corrected; the linear models make the default agreement worse (-0.057), which strengthens the claim |
| Finding 4's headroom table **cited the wrong file** | `headroom.csv` is a later 6,769-column run (strongest held-back 0.155), not the table's source | cited `representation_headroom.csv`, which reproduces all three rows; row 1 also re-derived from code |
| four report tables **had their data only outside the repository** | importance (3 files), k-mer order, crisprHAL re-run, representation headroom | each checked against the report, copied in, audited |
| `RESULTS.md` cited **`human_ladder.csv`, which never existed** | the aggregate was never saved | its figures are the means of two fold files that were already in the repo; now cited and audited |
| ~30 further small summary files **still exist only outside the repository** | written by frozen-phase modules whose conclusions the report states | **not copied** -- unchecked copies would look like evidence. Listed in `CODE_MAP.md`; open-questions register row 10 |

Two mistakes of mine, corrected on the way: a sentence in 22.2 and in `ceiling_table.py` said `ceiling2` "tests directly" the
replicate-independence assumption, when comparing two *different enzymes* cannot; and the first draft of `REMOVED.md` said the human fold
files' means matched the report beyond chance, which held for only about half of them.

### 23.4 Later on 22 November (recorded here because they were done after 23.2 and 23.3 were written)

* **The dCas9 / CRISPRi experiment was demoted** from the second half of Finding 3 to **Appendix B5**. Its reading changed over four
  rounds and ended weakly identified, and the screens differ in assay, library, laboratory and phenotype at once, so no mechanism
  follows from it. The strand lesson stays as a method note; Figure 2 lost its cut-versus-bind panel.
* **`sgrna/` was reorganised by function**: `post_freeze/` and `strand/` were dissolved into `tuning`, `build`, `features`, `cohorts`,
  `controls`, `interpret`, `compare`, `cost` and `paper` (46 modules, `git mv`, imports rewritten from the AST).
* **`NOTE_human_twin_leak.md` was removed** at the user's word that the hand-off was done; `results/INDEX.md` was added (generated and
  audited), the top-level `README.md` was brought up to date, and the speed block of `CODE_OVERVIEW.md` was merged into the head-to-head.
* **`colab/crisprhal_retune_own_splits.py`** was written for the missing arm of the head-to-head (not yet run on a GPU).
* Two errors of mine found on the way: Figure 2's baseline averaged three repeated fold rows from the frozen file (so it read "1 kb
  retains 6%" where the report says 8%), and two shift-table cells had been rounded from rounded values.

## 24. What the response curve says: three predictions, one failure, and the hypotheses that follow (22 Nov; the user asked to expand the interpretation, "to extract more insight or at least make some hypotheses that they support")

**Why these three.** Finding 7 says what the flank signal is made of and leaves "why" open. Three of the open readings could be turned
into statistics the cohort can answer without a model, so I wrote each prediction and its decision rule into the docstring of
`sgrna/interpret/hypotheses.py` *before running anything*, with a stated probability where I had one.

| | prediction (written first) | outcome |
|---|---|---|
| H1 the form of the flank x position-20 coupling | synergy: steeper flank slope where the seed base is favourable | **held**: T minus G +0.066 [+0.029, +0.102] at position 20, +0.087 at 18 |
| H2 the shape of the dependence on flank GC | roughly linear (probability ~0.6) | **failed**: a step at the AT-rich end pooled, graded within genes |
| H3 PAM density rather than GC | composition only (probability ~0.8) | **held**: PAM density at the 52nd percentile of a GC-matched null |

**What H2 led to.** The failure was the useful result. Pooled, Spearman of the label with flank GC is +0.485 inside the lowest 10% of
guides and +0.021 in the rest; the lowest decile sits 3.10 label units lower (0.95 SD) and spans 857 genes. I then ran follow-ups that
were designed after seeing it, so they are exploratory and the report calls them descriptions: robustness to dropping the ten biggest
contributing genes (a gap of −2.97 remains), replication with another enzyme at the same loci (−2.15, replicates) and in another
genome (not established), the effect by expression tertile (present in all three, larger in the lowest), and a within-gene check that
shows a second, graded component (+0.066 once the tail is set aside).

**What I got wrong along the way.** The first version of the hinge check clipped flank GC at a threshold and took the Spearman of the
clipped variable. Clipping ties most of the sample, so it overstated the tail's share (it gave 0.268 against a full-range 0.158);
the table in the report is Spearman *inside* each part of the range, which is the right statistic.

**What it changes in the report.** "A smooth compositional gradient" is true in space (the shift null) and not in composition, so Finding 2's
subsection, Part 2 and the Finding 7 claim now say so. The "duplex stability, melting" reading of the GC specificity is weakened,
because the sign and the shape are wrong for it, and a hypothesis about access (nucleoid proteins on AT-rich, horizontally acquired
DNA) is stated with the test that would settle it, which needs a published H-NS occupancy track that is not on disk (register item 2).

**A correction to the first draft of this section (same day).** The first draft listed four "hypotheses" and presented H-NS as the leading one.
Challenged on whether they followed from the findings or were unfalsifiable, I graded them and cut two. The H-NS reading came from outside the data:
the findings support a pattern (an AT-rich penalty, between regions, not expression, not outlier genes) and say nothing about which factor causes it,
and my by-name reading of the lowest-decile genes was recollection and not annotation. The tree-versus-CNN idea had no support at all. The gate
reading had a plausible alternative (a compressed label) that I had listed and not checked; I checked it (equal label spread, ordering survives
dropping the lowest quartile). I also ran the one check that bears on the protein reading, the scale of the step, which peaks at 250 nt and
softens toward a kilobase, so it argues against the domain-scale version. What is left is sorted into established results, inferences with what
would falsify each, and one candidate explanation, with its three falsifiers.

## 25. Eukaryotes: the guide's rules and the flank step across human, mouse and zebrafish (22 Nov; the user asked to compare different eukaryotes, "since we essentially have the whole pipeline down")

**What the pipeline did and did not make easy.** The guide-intrinsic part is organism-agnostic by construction (any 20-mer goes through the base
representation), so the maps, the contrast and the transfer matrix were cheap. The flank part is not: it needs a genome and coordinates, and the public
tables carry only 77 nt of context (30 before the guide, 47 after the PAM), so the flank check is at that scale and not at 250 nt. The hard part was
the data, not the code: 23 plain-text tables from the CRISPOR benchmark collection (github.com/maximilianh/crisporPaper, `effData/`), about 7 MB, into
`external_data/crispor_effdata/`, read as data and never executed.

**Predictions, written into `sgrna/compare/eukaryote_rules.py` before the run, and what happened.**

| | prediction | outcome |
|---|---|---|
| P1 | mammalian maps agree, corrected correlation at least 0.4 for every pair; mouse-human no lower than human-human by more than 0.2 | **median held** (human-human +0.59, human-mouse +0.56) **tails failed**: human-human ranges from −0.05 to +0.71 raw, the weak pairs involve Wang 2015, Doench 2016 and zebrafish |
| P2 | E. coli unrelated to every eukaryote (|rho| at most 0.2) and opposite in the position-20 contrast | **held**: median −0.14, two pairs beyond 0.2 (Doench 2016 −0.28, zebrafish −0.21); contrast opposite in all eleven |
| P3 | zebrafish agrees with mammals less than they agree with each other (0.2 to 0.5) | **held, more strongly**: human-zebrafish +0.28 corrected, mouse-zebrafish +0.07 |
| P4 | mammal-to-mammal transfer keeps 60% of the target's own cross-validated rho; E. coli to eukaryote within 0.05 of zero | **held for mammals** (70-73%); **E. coli median −0.04 but down to −0.24** (zebrafish), so not within 0.05 everywhere |
| P5 | no AT-rich step in mammals (probability 0.7) | **partly failed**: a weaker step in five of eleven datasets (−0.16 to −0.45 SD against −0.70 in E. coli at the same scale), none in the other six |

**What I had to be careful about.** Scores run in opposite directions, so each dataset was oriented by a consensus of six published predictors used
for the sign only; the weakest anchor (Wang 2015, −0.10) is printed. The two Hart libraries contain no T at position 20, so G minus T is undefined
there and the contrast was changed to G minus the mean of A and C, which is defined everywhere. A first summary of the transfer matrix pooled both models
and printed identical rows for each; I caught it because they were identical to three decimals, and the numbers in the report are per model.

## 26. A representation on which the model can be read column by column (22 Nov; the user asked whether FACER is interpretable at all and to run the compact-model test)

**Why.** Finding 5 attributes the instability of per-column importance to redundancy, which predicts that it disappears on a non-redundant representation. `sgrna/interpret/compact_model.py` tests that on 80 position x base indicators plus 24 flank composition
columns, with predictions written into the docstring first.

| | prediction | outcome |
|---|---|---|
| P1 | the 104-column model keeps at least 90% of the full model's rho (probability about 0.6) | **failed**: 88% (91% with the 304 adjacent-pair indicators) |
| P2 | SHAP agrees between the five tree families at rho >= 0.8 per column (probability about 0.7) | **held**: 0.872 against 0.496 on the full matrix |
| P3 | default importance improves but stays below SHAP | **held**: 0.698 |
| P4 | the SHAP-implied position x base effects reproduce the model-free map at rho >= 0.8 | **held**: 0.851 (Pearson 0.963) |
| P5 | the flank contribution is a step at the AT-rich end | **held**: -0.78 SD in the lowest decile, -0.04 in the second, +0.07 to +0.17 above |

**What it settles.** The redundancy account of Finding 5 holds: with no restated columns the per-column ranking survives a change of model family. The cost is about an eighth of rho, so the readable model is a counterpart and not a replacement.

## 27. Is FACER more interpretable than crisprHAL 2? (22 Nov; the user: interpretability is a valid claim, the issue is whether FACER is *more* interpretable)

**Why.** "Interpretable" is not one quantity, so it was split into four questions that either model can be put through unchanged: faithful (sensitivity-n at block level), stable (agreement between independently refitted models), true (agreement with the model-free position x base map of Finding 7) and compressible (how much of the model's output a 104-column readable surrogate reproduces). Both models as released, on crisprHAL 2's own WT-SpCas9 split: its shipped weights, and FACER (tuned, d099x) fitted on the same training rows, plus FACER-104 where the question is about positions. Predictions and the decision rule are in the docstring of `sgrna/interpret/vs_crisprhal_interpret.py`, written before any crisprHAL 2 number existed; the decision rule for stability was tightened from "bootstrap over refit pairs" to "the ranges of the five pairs do not overlap" before the run, since five dependent pairs are too few for a bootstrap. One reading needs no attribution method (the substitution map: the model's mean response to setting a guide base to each base) and is the unit common to all three models; the shipped FACER's edited 20-mer is re-featurised with `base_fast.matrix_fast`, and an assertion checks that re-featurising an unedited 20-mer reproduces the stored matrix exactly.

**Cost.** crisprHAL 2: six refits by their own code and 48 epochs (about 17 minutes on all 26,994 rows, 9 to 11 on halves, on this machine's CPU) plus four to seven minutes of expected-gradient attribution each; FACER: about 35 seconds per fit.

| | prediction | outcome |
|---|---|---|
| P1 | FACER's block-level sensitivity-n at least 0.9; crisprHAL 2's lower by at least 0.03 (probability about 0.5) | **held**: 0.961-0.971 against 0.860-0.881; 0.896-0.906 for the network at 800 estimator draws, so about a quarter of the gap is Monte Carlo noise |
| P2 | crisprHAL 2 at 0.8 or more per channel across refits (about 0.7); lower on FACER's own selected columns (about 0.8) | **held**: 0.986 over seeds and 0.957 over halves; FACER's columns 0.578 and 0.278. So there is no stability claim at the position x base level, and across data halves the network is steadier |
| P3 | both read-outs at 0.8 or more against the model-free map, within 0.1 of each other (about 0.7) | **held except one cell**: the network's substitution map 0.783 (its attribution-implied map 0.862); FACER shipped 0.810, FACER-104 0.853 |
| P4 | compressibility within 0.03; crisprHAL 2 the better described (about 0.3) | **did not hold as stated**: fidelity favours FACER by 0.020 (additive) and 0.041 (boosted); the share of accuracy kept favours crisprHAL 2 by 0.015-0.023. The two disagree because FACER is the more accurate model |
| P5 | crisprHAL 2 moves the same way under flank-GC edits, by less than FACER's -0.88 at GC -5 (about 0.8, 0.7) | **held**: -0.57, and +0.31 against +0.50; the fall is 1.8 times the rise in both |

**What it settles.** FACER is interpretable and is not more interpretable than crisprHAL 2 by these measures; its attributions are the more faithful and nothing else separates them. Two by-products: the two models' substitution maps agree at rho 0.97, and an independently built network with a 189 and 169 nt window reproduces the asymmetric flank-GC response, which supports Finding 7 and says the effect is not an artefact of FACER's features.

**What I had to be careful about.** The attribution estimators differ (exact TreeSHAP; expected gradients sampled 50 times), so a control raised the draws to 200 and 800 on the same 100 guides; the block sets differ (12, 28 and 25 blocks), so FACER-104 (28) is reported beside the shipped model (12). The network's refits on halves use its 48 epochs on half the steps (rho 0.662-0.671 against 0.691-0.692 on all rows). The shipped FACER's per-column stability is measured over the union of the columns the two fits selected, with zeros for the columns one did not use. Nothing was tuned on these guides in this test, but the tuned settings were chosen on curated folds that contain many of them, which does not affect a comparison of readings. Intermediate readings are tracked in `results/interp_hal_cache/` (the refitted weights are not kept) so the comparison tables rebuild without the 90 minutes of refitting: `./run_ext.sh sgrna.interpret.vs_crisprhal_interpret --step assemble`.

## 28. A line-by-line review of the report, and what it corrected (23 Nov; the user: "make sure it is ALL correct")

**Why.** The report was about to be condensed into the paper (the Google Doc) and then committed in two places, so every statement of `PROGRESS_REPORT.md` was checked against its stored file, its protocol and its source. Nine reviewers each took a slice of the report and every correction was applied as a patch whose `old` text had to occur exactly once. Each number a reviewer could recompute became a check in `sgrna/paper/report_checks_*.py` (1,298 checks, run by `sgrna/paper/report_numbers.py` from `./run_audit.sh`); R3's refits (about two minutes) run every time, R2's SpCas9 to eSpCas9 refit is stored in `results/transfer_esp_unseen_guides.csv` and redone only with `RSI_AUDIT_HEAVY=1`.

**What was wrong, by kind** (about sixty real errors; none moved a headline, several moved how a headline is worded):

| kind | examples |
|---|---|
| a number quoted without its protocol, or with the wrong one | the +0.164 flank gain is random-row five-by-five CV on the curated cohort, +0.157 gene-grouped, +0.156 on sealed genes; 0.7215 is the 1,204 CONFIRM genes and 0.7314 gene-grouped CV; FACER's tuned mean over its own five folds is 0.7212 and the old 0.7218 is in no file |
| a number with no source | unsourced Part 5 claims were removed or replaced by one that a file backs; the hand-entered 10,000 CPU-s for crisprHAL 2 is labelled an estimate |
| a source misdescribed | Cui's two readouts are two dCas9 strains (LC-E18, LC-E75), not time points, and "Rousset" is Cui's E75 arm, one experiment and not a second screen (Wang is the one independent screen, and the within-gene null does not replicate there); Alkan 2022 was Corsi et al. 2022 (CRISPRoff itself is Alkan et al. 2018); Noshay's table lists 40,468 sgRNAs, the released matrix 13,880 rows in a 1,222-gene panel; eleven sources cited in text had no entry in Appendix D and now have one, Crossref-checked |
| a bound that is not one | the label's ceiling 0.946 is not a lower bound: a Dirichlet-CLR re-implementation of ALDEx2 gives replicate agreement 0.798 and ceiling 0.942, so it is 0.942 to 0.946 by estimator |
| a transfer row that shares its library | SpCas9 to eSpCas9 is one guide library; on the 25,922 eSpCas9 guides absent from the SpCas9 screen the transferred ρ is 0.662 and family A's share +0.103 (all rows 0.689 and +0.098) |
| an assumption the label never checked | higher label values are more cutting: the 118 multi-copy guides have median 2.11 against 0.27 (`label_orientation.csv`) |
| a scale-free comparison that was not | the dCas9 within-gene gain is 13% (Cui) and at most 15% (E75 arm) of the attainable gain against 26% on cutting, a quarter to a half by variance explained (§1) |
| the eukaryote claim stated too strongly | all eleven datasets carry the eukaryotic sign as point estimates, ten of eleven intervals exclude zero (Wang 2015 does not), the four whose direction the orientation rule set are not independent of it, and a second bacterial genome has the bacterial sign (*C. rodentium* −0.42 [−0.45, −0.39]) |
| the sealed-gene drop called adaptive overfitting | see below |

**The sealed-gene drop (`sgrna/controls/sealed_holdout_gene.py`).** Sealing whole genes lowers family A's gain by +0.0087 [+0.0020, +0.0153] (15 sealings), measured as a difference of differences between random-row CV inside the development pool and the sealed genes. A random-row pool fold can reward recognising a guide's neighbourhood, so the control repeats the pool CV with whole genes held out (guides outside genes grouped by 100 kb block). On the first eight sealings (the compute allowed; their random-row figure is +0.0088 against +0.0087 over all fifteen) the drop is +0.0081 [-0.0037, +0.0199] with whole-gene pool folds, so random-row folds account for only +0.0007. The hypothesis that most of the figure was the cost of unseen genes to a locus-reading feature was therefore wrong. What the figure is not: the frozen arm re-derives no hyperparameter and an eight-draw search adds nothing, so the drop is not shown to be adaptive overfitting, and the design cannot reach the human choices (the cohort, family A's design and its window set). The wording changed from "adaptive overfitting is measured, and it is small" to "the sealed-gene drop is small, and not shown to be adaptive overfitting".

**The width experiment on all five folds (`colab/crisprhal_wide_window.py`, `sgrna/compare/crisprhal_wide_window_folds.py assemble`).** Finding 2's width result had been one fold. crisprHAL 2 at its published configuration (batch 256, no re-tuning) now has every arm on all five folds. Fourteen of the twenty arms ran on a T4 (the Colab csv files were not downloaded, so ten are transcribed from the console: `results/crisprhal_wide_window_fcolab.csv` and `_fcolab2.csv`, seven to four decimals and fold 5's three to six) and six on this machine's CPU (the 23 nt arms of folds 2 to 5 and the 378 nt arms of folds 2 and 3: 76 to 82 minutes for a 378 nt arm against about 6 on a T4, which is why the wider arms went to Colab only). What changed from one fold: crisprHAL 2 leads FACER by +0.012 on the guide and PAM alone (5 of 5 folds; fold 1 had read as a tie), by only +0.009 at 378 nt (4 of 5 folds, sd 0.014, reversed on fold 3; +0.025 at its published batch), falls below its own 378 nt score at both wider inputs in every fold (-0.020 at 1,023 nt, -0.039 at 2,023 nt, from -0.003 to -0.058), and FACER's full flank leads it at 2,023 nt by +0.066 (5 of 5 folds, +0.055 to +0.079). The direction is consistent and the size is not tightly measured: fold 3 is nearly flat, and its 378 nt arm, a CPU run, is the lowest (0.6602; the other CPU arm, fold 2, is the highest, so the hardware is not the explanation). A T4 re-run of the two CPU 378 nt arms (about 12 minutes) would show whether fold 3's is noise in the fit.

**What stays open.** crisprHAL 2 was not re-tuned on its own splits with the search FACER got (`colab/crisprhal_retune_own_splits.py` is the script); Orro et al.'s SHAP details were read from a preprint; the hand-entered crisprHAL 2 fitting time; whether the flank effect is a physical property of the DNA or a position effect that relative position does not capture.

## 29. The second review round: one protocol, the reach of the flank signal, controls, transfer to every dataset, and the cost with its spread (23 Nov; the user's list of fourteen questions and requests on the Doc)

**Why.** After §28 the user asked, in one message, that the Doc be re-checked claim by claim and that thirteen further things be done: justify or drop each dataset; a full transfer table and a comparison with crisprHAL 2's transfer; an explanation of curation and ALDEx2; whether the counts of A, C, G and T beat GC and purine; why Spearman and not Pearson; how genes are assigned and what NC_000913.2 is; the other metrics a model is judged on and how FACER compares; drop the vague "Analyses" section; why confidence intervals and not ± sd; report every figure under the one protocol with the least leakage; what "displacement" means and a plot of ρ against window size; redraw Figures 2 and 4 as data; make the cost section concrete with repetitions and compare it with BoostMEC.

**One protocol.** Every figure in the Doc's Results is now the default model under five-fold cross-validation with whole genes held out, three seeds, selection inside each training fold, the 20-mer alone (all 6,169 columns, no selection) as the baseline; ± is the sd over the 15 folds and differences carry bootstrap intervals. The selected-300 baseline (0.559) survives only in Appendix A3 with its label. The headline flank gain under it is +0.161 (ρ 0.547 to 0.707; sd 0.010 over 15 folds, positive in all; `flank_scale.csv`, arm `family A shifted 0` against `base`).

**New analyses, each a module with its own result file in `results/` (all recomputed by `paper_numbers_D.py`).**

| question | module | result |
|---|---|---|
| how far does the flank reach, and is it GC or composition | `sgrna/interpret/flank_scale.py` → `flank_scale.csv`, `flank_scale_summary.csv` | two GC columns peak at W = 250 nt (+0.105, sd 0.011) and fall to +0.042 at 5 kb; the four base fractions are never better (+0.103 at 250 nt); at the four family windows (3 seeds) GC +0.113, GC and purine +0.113, A/C/G/T +0.108; reading the family from the guide 100 bp, 300 bp, 1 kb, 3 kb away keeps 68%, 57%, 32%, 6% of the gain and from 10 kb or more none (−0.0001 to −0.0008) |
| what the signal looks like | `sgrna/interpret/signal_profile.py` | lowest decile of flank GC −3.154 [−3.359, −2.944]; deciles 3 to 10 within 0.15 of zero; slope by base at guide position 20 (A 0.219, C 0.169, G 0.119, T 0.184); the gain is positive in all five target-GC quintiles (+0.349 GC-poor to +0.072 GC-rich) |
| is it a gate | `sgrna/interpret/gate_test.py` | interaction over additive: R² +0.0035 (15 of 15 folds), ρ +0.0007 (14 of 15) |
| repeats, mappability, read depth | `sgrna/controls/mappability_stratum.py` | all +0.1606 [+0.1493, +0.1715]; strict 26,146 guides +0.1569; larger in repeated sequence (+0.2607 over 852 guides); given control depth +0.1600 |
| second screen as the sealed set | `sgrna/controls/sealed_crossscreen.py` | eSpCas9 labels in sealed genes +0.1033 [+0.0997, +0.1070], 15 of 15 (prediction written before the run: at least +0.08, 14 of 15) |
| curation | `sgrna/cohorts/curation_check.py` | inclusion by flank-GC decile 0.531 to 0.574; the 18,733 single-site guides with 30 to 72 unselected counts show the same flank association (ρ 0.159, deficit 0.94 SD) as those kept (0.175 to 0.188; 0.97 to 1.02 SD) |
| FACER against crisprHAL 2 on more metrics | `sgrna/compare/metrics_panel.py` | AUROC for efficient guides +0.011 / +0.016 (SpCas9 / eSpCas9 split), for duds +0.008 / +0.011; top-decile precision and NDCG not detected; calibration slopes 1.01 against 1.08 and 1.05 against 1.05 |
| transfer, nuclease and kingdom, against crisprHAL 2 | `sgrna/compare/transfer_vs_crisprhal.py` | on the 25,922 eSpCas9 guides absent from the SpCas9 screen: FACER default 0.659, tuned 0.678, crisprHAL 2 0.633; E. coli to the eleven eukaryotic tables: median −0.041 (FACER) against −0.015 (crisprHAL 2's architecture on 23 nt) |
| the full transfer table | `sgrna/compare/transfer_to_ecoli.py` (the E. coli column; the other 12 x 11 cells were `eukaryote_transfer.csv`) | every eukaryotic model scored on E. coli is negative (median −0.058, −0.120 to −0.012) |
| cost with its spread | `sgrna/cost/cost_repeats.py`, `sgrna/cost/model_size.py` | see §29 results below |
| BoostMEC rebuilt as its authors built it | `sgrna/compare/boostmec_replica.py` → `boostmec_released.csv`, `boostmec_searched.csv`, `boostmec_search_trace.csv`, `boostmec_vs_facer_confirm.csv` | released hyperparameters on FACER's default protocol: ρ 0.620 ± 0.009 (−0.087 against FACER default, 15 of 15 folds); its own search on the development genes, scored on the 8,943 guides of the held-out genes: 0.624 against 0.707 (default) and 0.722 (tuned) |
| why the diagonal of the transfer table is low | `sgrna/compare/transfer_diagonal.py` → `transfer_diagonal.csv` | the 20-mer pipeline's own cross-validation (0.18 to 0.55 on tables of 881 to 4,293 guides) beats the median of the six published predictors on all 11 tables (their medians 0.10 to 0.42) and their best on 3 |

**BoostMEC (rebuilt as its authors built it; the user: "do what they did or else it wouldn't be fair").** A first attempt (a feature set reconstructed from the paper's description, melting temperatures and energies approximated, a fixed LightGBM setting) was replaced after the user objected. The paper's Methods (Zarate et al., 2022, BMC Bioinformatics 23:446) and, more usefully, its repository (github.com/oazarate/BoostMEC, read in the browser pane, nothing downloaded) specify everything but the search ranges: the 149 features line by line (`model/featurize-dataset.R`, `boostmec-pipeline.py`: counts and not frequencies of every 1-, 2- and 3-mer; the 81-nt scaffold; TmCalculator 1.0.1's Tm_NN with table DNA_NN4 and 50 mM Na on the 21-mer and its positions 1-4, 5-12, 16-20; RNAfold energies of the guide alone and with the scaffold; poly-T runs; 28 + 28 categorical position features with the PAM's GG removed), the hyperparameters of the released model (`model/model.txt`, whose 'parameters' block gives learning rate 0.0099, 701 leaves, depth 12, 203 rows per leaf, 48% of columns, L2 1.48, 343 bins, row subsampling off) and its size (1,582 trees, 136,142 leaves, 11,455,146 bytes, counted from that file; these figures are in the repository and not in the article, and had briefly been removed from the Doc as unverified before this check), and the paper gives the tree-count rule (ten-fold cross-validation, early stopping after 10 rounds, limit 7,000, mean best iteration) and the search (Bayesian optimisation, 10 initial points and 100 rounds scored by that cross-validation). As a spot check (not a validation: the released model was not run), the values of a test 30-mer for the two energies and the four melting temperatures fall inside the `feature_infos` ranges stored in `model.txt`. Two arms: the released hyperparameters with the tree count by their rule on FACER's default protocol (ρ 0.620 ± 0.009 over 15 folds, +0.073 over the 20-mer alone, −0.087 against FACER's default model in 15 of 15 folds; 904 trees and 86,762 leaves on average), and their search run on the development genes (110 evaluations of ten-fold cross-validation, 16 minutes on ten cores; the ranges are mine because the authors' are not published, Supplementary Table S4 giving only the optimum), the model refitted on all development genes and scored on the 8,943 guides of the held-out genes: ρ 0.624 against 0.707 for FACER's default model (−0.084 [−0.102, −0.065]) and 0.722 for its tuned model (−0.098 [−0.117, −0.080]). Searching moves BoostMEC by about +0.004, so the gap is the features: they stop 3 nt past the PAM. Not done: the released model was not downloaded and scored (it needs a 11.5 MB download, which was left to the user), and Supplementary Table S4 was not read. The first attempt's file (`boostmec_style.py`) and numbers (0.616) were removed.

**Transferability moved to its own appendix (A5).** The user judged the transfer results "pretty meh across the board" and asked for them out of the main Results; the main text now has two figures. The user also asked why the diagonal of the table is low: the 20-mer pipeline's own cross-validation on each eukaryotic table is 0.18 to 0.55, but the six published predictors read from the same CRISPOR files reach a median ρ of only 0.10 to 0.42 on those tables (their best 0.17 to 0.70; some were trained on them), so the pipeline is above the median predictor on 11 of 11 tables and above the best on 3: the tables are small (881 to 4,293 guides) and noisy and the model sees only the 20-mer.

**Two independent checks of the final text and what they corrected.** Two fact-checkers, one for the main text and one for the appendix, each recomputed the claims from the stored files (read-only). Corrected: the label's sign (it is unselected minus Cas9-selected, so it is high for a guide depleted by cutting, and the replicate-agreement caption now says minus the log ratio); curation described as keeping guides found in the genome with an unselected count of at least 73 (33,871 pass, 33,567 located; the earlier 'single-site' wording described the repo's own subset used for the check); 'does not depend on flank GC' became 'depends only weakly' and 'as strong' became 'about 10 to 15% weaker'; the 20-to-80 range of the cutoff (not in the source) was dropped; 'only ranks are used' became 'compared by rank'; 'which is why' the Noshay block gives a smaller gain became 'part of why'; the 0.559 against 0.547 baseline; the near-cut ablation (+0.055 and +0.070 alone, +0.0004 and −0.0054 on dropping a block from family A); the fine-structure percentages (95.2, 97.6, 98.6 and 96.0%); the width figure's y-axis (random-row folds, not gene-blind) and caption (FACER has no 1,023-nt arm); the stability readout (FACER's substitution map 0.998 against 0.989; attribution blocks tie at 0.995 and 0.997); the transfer caption (E. coli to eukaryote cells are near zero, 2 of 11 positive, not all negative); the displacement protocol (seed 41, five folds, the guide nearest to the offset); the sealing wording (20% of guides sealed by whole gene, intervals mean ± 1.96 se over overlapping sealings); the tuning sentence (settings searched with the flank present add +0.0028 on the 20-mer alone; no 20-mer-only search was run); the reach decomposition (explains the default model's lead, not the tuned model's); the C. rodentium interval (about four blocks); the 0.7215 held-out-gene figure beside 0.7314; and several protocol labels.

**Datasets pruned from the Doc.** Dropped: the human Noshay matrix (as a transfer table) and the CRISPRi screens (Appendix B5 of the report keeps them, the Doc does not). Kept, each with a stated purpose in the Methods: the curated cohort, crisprHAL 2's two splits, the eSpCas9 screen, C. rodentium, the eleven eukaryotic tables, the published matrix (only for the re-description finding and the importance instability), and the per-replicate counts (the ceiling and the read-depth and mappability controls).

**Corrections made on the way.** The width figure's axis said "gene-blind folds" for what are random-row folds (fixed); the replicate-agreement figure first gave ρ 0.804 because counts per million were computed after filtering (now over the whole library: 0.8097); a depth control used the numerator of the label (ρ 0.998) and was redone with the control counts only; flank windows were off by one and were validated exactly against the index flanks.

**Still open.** The head-to-head on crisprHAL 2's own splits is on random rows; the gene-grouped version needs `colab/crisprhal_gene_grouped.py` on a GPU (five folds of about six minutes), then `python -m sgrna.compare.vs_crisprhal --condition gene-assemble`.


## 30. The cost split by hardware, BoostMEC run as its authors ship it, and the gene-grouped head-to-head (24 Nov; the user: "download boostMEC and check its cost ... split into quiet CPU and colab GPU times ... compared against boostmec ... does that mean our computational cost is lowest in this niche? ... check the rounding again"; then "surely the github repo is usable as-shipped")

**What was done, in order.**
(1) BoostMEC was cloned (`external_data/BoostMEC/repo`, commit cdf190c; read only). Its released `model/model.txt` (1,582 trees, 136,142 leaves, 11,455,146 bytes) is run through LightGBM with the category codes of `model/rules.rds`, which a small read-only parser (`sgrna/cost/rds_read.py`) extracts: the dinucleotide at positions 25-26 saw four categories in training and so is coded 1 to 4, not 1 to 16, and a first version that coded every dinucleotide 1 to 16 was off by 0.8 on the paper's worked examples until this was fixed.
(2) A Python version of its 149 features (`boostmec_replica.features`, from `featurize-dataset.R`) reproduces the paper's two worked predictions (Supplementary Tables S2 and S3: 49.53 and 28.42) as 49.19 and 28.41.
(3) The user asked why it was reimplemented when the repository is usable as shipped. The repository has no training code and needs R and RNAfold, which are not installed here; the authors' Docker image (`oazarate/boostmec:latest`, 1.2 GB, linux/amd64 only) was pulled with the user's approval and the pipeline (`model/boostmec-pipeline.py`: Python, RNAfold twice, two R scripts) run unmodified (`sgrna/cost/cost_boostmec_shipped.py`). The image's `model.txt` and `rules.rds` are byte-identical to the repository's. On an Apple M5 it runs under x86 emulation; RNAfold, the one compiled program, takes 1.1 times its native time on the 101-nt folds that dominate, and the R and Python parts could not be calibrated.
(4) Shipped against the Python version on 100 guides: identical energies, G and C counts, poly-T features, all 84 k-mer counts and all 56 categorical columns; only the four melting temperatures differ (R's TmCalculator against Biopython, 1.95, 0.91, 1.46, 1.10 degrees on average; no setting of Biopython's `Tm_NN` reproduces it), and predictions differ by 0.34 on average (3.19 at most; Spearman 0.9990). The released model in Python on the shipped features reproduces the shipped predictions exactly on all 33,567 guides (Spearman 1, largest difference 7e-15).
(5) The authors' pipeline was run on every guide of the cohort (171 s) and its features now feed the retraining arms of `boostmec_replica.py` (`BOOSTMEC_FEATURES=shipped`, the default; `--features python` keeps the reimplementation). Released hyperparameters: ρ 0.620 ± 0.009 over 15 folds, −0.087 against FACER's default model, behind in 15 of 15 folds; the Python features had given 0.620 as well (paired difference +0.0002 ± 0.0009), so the melting-temperature discrepancy did not matter. Its own search, scored on the 8,943 guides of the genes held out of the search: ρ 0.623 against 0.707 (FACER default) and 0.722 (tuned): −0.084 [−0.103, −0.066] and −0.099 [−0.117, −0.080]. The released model, trained on human cells, scores ρ −0.066 on the E. coli cohort, as the other eukaryote-trained models do (Appendix A5 of the paper).

**A finding about the shipped pipeline.** It cannot score a single guide: when a position-specific nucleotide column is the same T in every sequence, R's CSV reader makes it logical and `lgb.convert_with_rules` stops with a recycling error (eight such columns for one guide, one for two; a batch of 10 is safe). Nothing was changed to get round it; 10 guides is the smallest batch timed.

**Quiet CPU, one thread, from the raw sequence** (`cost_chain.sh` ran every timing one after another; the load average, 1.8 to 2.4 on ten cores while scoring, is stored with every configuration; `cost_repeats_machine.json` has the processor and library versions). Median ms per guide at 1 / 100 / 10,000: FACER default 0.629 / 0.0726 / 0.0795, tuned 0.716 / 0.0885 / 0.0935, BoostMEC (Python features, released model) 2.94 / 3.07 / 3.11, crisprHAL 2 15.4 / 1.37 / 1.22; coefficient of variation at most 4%. crisprHAL 2 over FACER default: 24.5 [24.4, 24.5], 18.8 [18.8, 18.9], 15.4 [15.3, 15.4]; BoostMEC over FACER default at 100: 42.3 [42.2, 42.5]. The shipped pipeline: 3.74 s for 10 guides, 4.17 s for 100, 53.5 s for 10,000 (5.35 ms per guide, 67.3 times FACER default; 1.72 times the Python version); at 10,000 guides RNAfold on the guide with its scaffold takes 31.6 s (60% of 52.5 s), the R feature script 16.8 s, the R prediction script 2.18 s.

**The two other libraries, timed on the same instruments** (13 Dec; `cost_repeats.py inference lgb045x cat167x` and `fit lgb045x cat167x`,
a session of their own; `cost_repeats_inference.csv`, `_fit.csv`, `model_size.csv`; audit claims [D15], Table 11 rows pinned in `report_checks_R6`).
Adding a model to a cost table means timing that model, not re-timing the ones already in it, so every November row is untouched and the two
libraries sit in their own session -- which is how BoostMEC and crisprHAL 2 already entered these files, from their own commands. Median ms per
guide at 1 / 100 / 10,000: LightGBM `lgb045x` 0.760 / 0.1204 / 0.1289, CatBoost `cat167x` 0.834 / 0.0763 / 0.0820; wall-clock to fit a fold
**21.4 s** and **19.4 s** against FACER default's 12.8 s and tuned's 24.5 s; stored **5.78 MB** and **1.45 MB** against 0.68 and 10.23. On all
three measures both libraries cost more than the frozen model and less than the tuned one, with one exception: LightGBM scores a guide more
slowly than either (0.1204 against 0.0885 and 0.0726). Load average 2.84 to 3.04, above November's 1.77 to 2.38, so the spread is summarised
against its own session: coefficient of variation at most **6.8%**, and that largest value is LightGBM at a batch of one -- 300 sub-millisecond
calls, the most interference-sensitive measurement in the file. It came back at 5.8% in a first run discarded for two interrupted repeats, so it
is a property of the single-guide path in these two libraries and not of the session; at batches of 100 and 10,000 the spread is 0.67% to 2.15%.
Against the tuned model, which is what appendix D.5 means by the shipped model, CatBoost fits in **0.79x**, scores a guide in **0.86x** at a batch
of 100 and **0.88x** at 10,000, and stores in **0.14x** -- so of the three ratios that sentence gives, only the storage one holds.

**Two cost runs were discarded before this one, and the second says something worth keeping.** The first re-timed all four models with other
work of mine running alongside, against this module's own rule that quiet means nothing of ours runs at the same time. The second ran `inference`
and `fit` back to back as one six-hour task; its FACER fits came back at 181 CPU-seconds against November's 81.5, at *lower* parallelism (5.13
cores against 6.33), while LightGBM's and CatBoost's fits in that same session stayed flat to 1.1x. Contention lowers parallelism; it does not
invent CPU work. The explanation is OpenMP busy-waiting: `fit` is the one part that does not pin the thread count (the module sets it to 1 for
`inference`, `hal` and `featurisers` only), so under competing load its threads spin at barriers and burn CPU seconds without doing work. The
run's own floor shows it -- two of the ten fits hit 70.2 and 77.8 CPU-seconds, and a two-fit probe on a quiet machine gave 73.8 and 73.1 against
12.39 and 12.02 s wall, reproducing the published figure. So the November numbers stand, and the lesson is that the multi-threaded part has to be
timed in a short session of its own, as `cost_chain.sh` does, not chained behind hours of scoring.

**Colab T4** (`colab/cost_gpu.py`, which replaces four older Colab benchmarks, see `REMOVED.md`; synthetic inputs; every repeat stored in `results/cost_gpu.csv`). crisprHAL 2 from raw contexts: 74.5 ms for one guide, 1.07 per guide at 100, 0.311 at 10,000; with the encoded batch already on the card 40.7, 0.529 and 0.0837 (batch size 2,048); that last figure is 1.05 [1.04, 1.07] times FACER default's whole one-thread CPU path. **So the 18-fold CPU scoring advantage does not carry to a GPU at large batches**; the paper now says so. FACER-shaped trees gain little from the card (forward pass at 10,000 on one CPU thread 0.00636 ms per guide, 0.000617 on the card), because the features, built on the host, are the cost. Fits on the T4: crisprHAL 2 326 s (3 fits), FACER-shaped XGBoost 3.20 s against 23.8 s on Colab's CPU (default) and 29.0 s against 479 s (tuned).

**Fits on the laptop** (wall-clock, all ten cores): FACER default 12.8 s, tuned 24.5 s, BoostMEC 13.2 s (29.2 s with its ten-fold tree count; its search took 17 min), crisprHAL 2 17.3 min (three fits, 17.0 to 17.3). That is 81 times FACER default on the same machine and 25 times on the T4. CPU seconds are given in the paper's appendix with a caveat: XGBoost's threads spin while waiting, so they overstate the work. **The earlier "about 150x less CPU time to fit" was an estimate (crisprHAL 2's CPU time had been entered by hand); measured, it is 118x in CPU-seconds (9,617 against 81.5), 81x in wall-clock and 25x against a T4. The Abstract tab still says 150.**

**Sizes** (`model_size.csv`, now with gzip): FACER default 6,338 leaves, 0.68 MB (0.15 MB compressed); tuned 113,540, 10.2 MB (2.71); BoostMEC 136,142 leaves in 1,582 trees, 11.5 MB as LightGBM text (4.14 compressed); crisprHAL 2 790,533 parameters, 9.6 MB. The tuned FACER model is not smaller than BoostMEC's: only the default is.

**Is FACER's cost lowest "in this niche"?** Among the three models costed, the default model is cheapest to fit and store and, on a CPU, to score, and it is the most accurate; BoostMEC costs more on every measure and scores lower. That does not extend to the niche: no other bacterial predictor was costed (most publish nothing), a linear model on the 20-mer costs less and was not run, and crisprHAL 2's scoring cost equals FACER's for large batches on a GPU. The paper says this in its Discussion.

**The gene-grouped head-to-head** (`colab/crisprhal_gene_grouped.py`, whole genes held out, the folds of every other FACER number; crisprHAL 2's published configuration, 378 nt, batch 1,024, one seed, a Colab T4). crisprHAL 2 scores 0.6928 (sd 0.0137 over the five folds) against FACER default 0.7070 (lead +0.0143, sd 0.0059, ahead in 5 of 5 folds) and tuned 0.7234 (+0.0306, sd 0.0077, 5 of 5). On random-row folds crisprHAL 2 scores 0.6971, so removing locus leakage cost it only 0.004: leakage did not favour it. A first run at batch 256 (the batch of the width experiment) scored 0.6796, a handicap of 0.013, and made the leads look twice as large (+0.0274, +0.0438); it is kept as `crisprhal_gene_grouped_fcolab_b256.csv` and described in Appendix A2 as not the comparison. The published-batch result is in the paper (Results, head-to-head), as fold means with no per-guide interval (crisprHAL 2's predictions were not stored).

**Is there an optimal window?** No definitive one. The two GC columns were tested at nine windows (10, 25, 50, 100, 250, 500, 1,000, 2,000, 5,000 nt, seed 41, five folds): +0.023, +0.051, +0.076, +0.095, +0.105, +0.097, +0.081, +0.061, +0.042. 250 nt is the best of the grid and beats both neighbours in 5 of 5 folds (by +0.0095 over 100 nt and +0.0080 over 500 nt), but the curve is flat to within 0.01 from 100 to 500 nt, the grid is coarse (a factor of two or more between neighbours), and a quadratic through the points peaks near 240 nt. The paper now says 'highest at 250 nt of the windows tried'. A finer grid (150, 200, 300, 400 nt) was then run (section 31): the highest of 14 symmetric windows is 200 nt (+0.106), the plateau runs 150 to 500 nt, and tuning the two sides separately finds nothing that replicates; the paper now says 'highest at 200 nt of the 14 windows tried'.

**What the rounding check found.** Every number the audit recomputes was re-tested against its full-precision value (`AUDIT_RAW`): of 3,244 claims, none is an exact tie, and at the precision it is printed only seven are not the nearest rounding: three internal reproduction checks, two intentional 'about' figures, and two real errors in the Doc's Appendix A1, which had said that 32 columns of 125-nt bins carry 97.6% and 80 columns of 50-nt bins 98.6% of the composition signal; the stored table gives 97.2% and 98.7% (`novel_resolution.csv`). They had never been audited (the section 29 fact-check listed them as verified). Corrected in the Doc, and checked in `paper_numbers_A.py`. A scan of every number in the final text against the audit's claims (911 numbers) left 50 unmatched, almost all settings, seeds, published constants and version numbers; the computed ones among them (the 25,198 guides, 0.559, the dataset totals, BoostMEC's hyperparameters from `model.txt`, the pick-100 interval ends, the image size) were given checks or corrected: **25,198 'guides in one 236 kb region' had no source in any stored file and was replaced by the traceable 25,210 located guides of 25,244 in the files.**

**Housekeeping.** The page estimator did not let paragraphs split across pages and demanded that a whole figure caption fit beside its figure; both fixed (the earlier "6.8 pages" was 6.25). The main tab is 7.5 pages without references after this round. The four superseded Colab benchmarks are removed (`REMOVED.md`). The shared repository's checkout has no `data`/`external_data` links, so the audit is run from the fork.

**Still open.** The Abstract's "150 times" (the user's tab); the 88-91% of the Abstract against 89 and 91 in Appendix A5 (the audit's [20] checks give 91 and 89); a linear 20-mer baseline to put a floor under the cost-accuracy plot.

**The Methods were rewritten (24 Nov, the user: "talk more about what it DOES instead of what it IS").** Each Methods bullet now says what a dataset or step does for the study; the counts, column numbers, split sizes and model settings moved to new bullets of Appendix A4 ("Data, features, models, label and metrics in detail"), and curation is one clause with its mechanics in A4. The reference genome is no longer named in the main text. It is NCBI's NC_000913.2 (4,639,675 bp), the build released with the screen of Cui et al. (2018) and used by the GapR-seq tracks; NCBI lists it as replaced by NC_000913.3 (4,641,652 bp), recorded with its lookup date in `results/reference_genome_versions.csv` and checked against the fasta's length in `paper_numbers_D.py` [D20]. The project's notes give no download year, so none is stated. The Results bullets keep their numbers: they are the findings.


## 31. The flank windows tuned upstream and downstream separately, one protocol for every Δρ, and the models merged into the comparison (24 Nov; the user: "could you tune the window size, both up- and down-stream, some more? ... for completeness"; "i thought we agreed on one protocol for Δρ?"; "the section on features and models can be merged with ... facer vs crisprhal2 ... 1. accuracy ... 2. cost"; "we don't really need all those different metrics")

**Window tuning** (`python -m sgrna.interpret.flank_scale --parts asymmetric`, which replaced the module `flank_window_tune` on 25 Nov; `flank_window_tune.csv`, `flank_window_tune_summary.csv`). Same protocol as the first sweep (`flank_scale.py`): two GC columns, the GC fraction of the U nt before the protospacer and of the D nt after the PAM, added to the 20-mer; five-fold cross-validation with whole genes held out; the default model with nothing searched; seed 41, so every arm is paired by fold with the earlier arms (the symmetric arms and the base of seed 41 are read from `flank_scale.csv`, not rerun). (A) Five symmetric windows were added to the nine of the first sweep (75, 150, 200, 300, 400 nt: 14 in all). (B) Each side was varied alone over 50, 75, 100, 150, 200, 250, 300, 400, 500, 750, 1,000 nt with the other held at 250 nt. (C) The best cell and its neighbours were refined (3 more cells). That is 33 combinations. (D) The selected cell, 250/250 and the base were rerun on seeds 42 and 43 (new fold assignments of the same genes), because a cell picked as the best of 33 on the folds it is scored on overstates its lead.
- **Symmetric windows:** the highest is now **200 nt (+0.106)**, not 250 nt (+0.105); every window from 150 to 500 nt is within 0.01 of it (100 nt is 0.011 below). So the earlier "250 nt is the best of the nine windows" was true of that grid only; the Doc and Appendix now say "the highest of the 14 windows tried", and no window length is singled out.
- **Separate sides:** the best of 33 is **200 nt upstream, 250 nt downstream**: +0.0021 over 250/250 on the folds it was chosen on (5 of 5 folds) and **+0.0001 on seeds 42 and 43 (5 of 10 folds)**, the gain being 0.106 for both. The 13 combinations with both windows from 150 to 300 nt lie within 0.004 of the best. Changing one side alone to 100, 50, 750 or 1,000 nt costs −0.0031, −0.0107, −0.0097, −0.0114 (upstream) and −0.0028, −0.0121, −0.0056, −0.0085 (downstream); the two sides never differ by more than 0.004 at any window. **Tuning the windows buys nothing that replicates.**
- Figure 1b now plots the 14 symmetric windows for GC (the four-base curve keeps its nine). Audit: 24 checks, `[D24]`; the audit now has 3,287 checks.
- The Abstract's "length scale of 250–500 nucleotides" is not what the finer grid shows (the peak is at 200 and the plateau runs 150 to 500); it was changed to "a few hundred nucleotides".

**One protocol.** The Abstract's Δρ was the sealed-gene +0.156 while the Results quoted the five-fold +0.161. The Abstract now says +0.161 and, at first mention, what the protocol is (five-fold cross-validation that holds out whole genes, so no tested locus was seen in training); the Results label the sealed-gene +0.156 as the optimism check of that figure. Not yet on the single protocol: the Abstract's "Δρ < 0.02" for the guide-derived families (random-row folds of the published matrix and of the curated cohort); a whole-gene rerun of the family ablation (about 25 minutes) would put it there.

**Models merged into the comparison, metrics dropped.** The Methods "Features and models" subsection is gone. The Results section on the crisprHAL 2 comparison now opens with what FACER and BoostMEC are, then "Accuracy" (a slight edge in ρ: +0.0286 and +0.0226 as released; +0.014 default and +0.031 tuned on whole-gene folds at the published batch) and "Cost" (scoring 18.8 times faster than crisprHAL 2 and 42.3 times faster than BoostMEC at 100 guides on one CPU thread; smaller than both). The other accuracy measures (Pearson r, R², Kendall τ, the metrics of choosing from the top of a list) are in Appendix A2 only. BoostMEC's paper does not claim to be light, so the Doc calls it a boosted-tree model like FACER. FACER's default model fits in the same time as BoostMEC (12.8 and 13.2 s), so "lower cost" holds for scoring and storage, not fitting.

**Compute.** The window sweep ran locally (about 40 minutes, ten cores). It was not sent to cloud compute: its input matrix (`data/interim/expanded_X.npy`, 828 MB) is outside the repository, the remaining arms were about nine minutes of work, and the arms must be paired fold by fold with those already run on the same library build.


## 32. The family ablation on the paper's own folds, the protocols compared, and which controls ran on which folds (24 Nov; the user: "rerun the family ablation on whole-gene folds. actually, what are the different protocols we've used ... i don't want to be using a different protocol from the rest of the team"; then "do the appendix bullet, and rerun the ablation on the exact folds. do the various protocols in the table mirror the control experiments performed?")

**What existed.** `curated_ablation.py` had two fold designs: random rows (the team's shared harness: `KFold(5, shuffle)`, seeds 41 to 45, 300 columns chosen inside each training fold, 400 trees; `ablation_curated.csv`) and `--grouping gene` (whole genes, but only the 30,203 genic guides, five seeds; `ablation_curated_gene.csv`). Neither is the fold design of the paper's other numbers (`controls/sealed_holdout_gene._fold_ids` over all 33,567 guides, intergenic guides in 100 kb blocks, seeds 41 to 43). The Abstract's "Δρ < 0.02" and the first Results bullet (thermodynamics +0.0991, 98%) rested on random rows.

**New: `python -m sgrna.cohorts.curated_ablation --paper-folds`** (written as the module `ablation_paper_folds`, merged into `curated_ablation` as the design `paper_folds` on 25 Nov; the merged module resumes from the stored rows and reproduces the summary byte for byte) (`ablation_paper_folds.csv`, `ablation_paper_folds_summary.csv`; about 55 s per arm and seed, 36 arms). Each family block added to the 6,169 base columns, 300 columns selected inside each training split, on exactly the folds of `flank_scale.csv`; the aligned family A arm and the 20-mer with no selection are read from `flank_scale.csv`. Gains are reported against the like-for-like baseline (the 20-mer with the same 300-column selection) and against the paper's (no selection).
- **Guide-derived families (paper folds, same selection):** energy +0.0181, folding +0.0143, methylation +0.0077, periodicity +0.0081 (each positive in 15 of 15 folds), off-target −0.0003 (7 of 15). None reaches 0.02, so the Abstract's claim now stands on the single protocol. On random rows: +0.0187, +0.0144, +0.0078, +0.0108, +0.0011.
- **Thermodynamics (`d_mechanics`)** +0.0972; split by `.flank.` in the column name: the 22 guide columns +0.0103, the 8 flank columns +0.0963, **99% of the whole** (98% on random rows). The first Results bullet now quotes these.
- **Fold design barely matters for the headline and for most families** (same model, same cohort): the paper's folds keep 98% of the random-row flank gain (+0.1612 against +0.1638), energy 97%, folding 99%, methylation 99%, thermodynamics, shape and supercoiling 98%. Only the families that track the locus lose more: nucleoid 90%, transcription 78%, periodicity 75%. (The earlier "retained %" table in `grouped_retention.csv` compares random rows on 33,567 guides with whole genes on 30,203, so its levels are not on one cohort.)
- **A correction found on the way.** Appendix A3 said the 20-mer "scores 0.559 and not 0.547" under the same selection, which reads as an effect of the selection. On the paper's folds the selected 20-mer scores 0.5461 and the unselected 0.5466: selection changes nothing. The 0.559 is the 30,203-guide genic subset (an easier set), where `family_a_at_tuned*.csv` was run. The bullet and the audit label of check [51] now say so. The same-selection flank gain on the paper's folds is +0.1612 (+0.1608 against no selection).

**The protocols and the controls (the user's question).** Protocols: (1) team harness, random rows; (2a) whole genes on the 30,203 genic guides, five seeds; (2b) the paper's folds; (3) sealed genes, 15 draws; (4) DEV/CONFIRM genes for the tuned settings; (5) crisprHAL 2's own train/test files, models as released; (6) external genomes and transfer. Checked in code (fold construction in each module): on the paper's folds, `flank_scale` (displacement, windows, resolution), `flank_window_tune`, `mappability_stratum` (read depth, mappability), `gate_test`, `boostmec_replica`; sealed genes, `sealed_holdout_gene` and `sealed_crossscreen`; random rows, `no_information` (the thermodynamics split, now also rerun on the paper's folds), `window_robustness`, `curated_joint`, `redescription` (the random position-weight and random-function nulls: `KFold`, seeds 41 to 43); 100 kb blocks, `shiftnull` (the spatial null, a design missing from the first table); whole genes on genic guides only, `curated_ablation --grouping gene`, `shape_ablate`, `family_a_at_tuned`. So the controls that defend the flank claim mirror the headline protocol; the claim that guide-derived families add little, and its random nulls, sat on random rows. The family gains and the thermodynamics split are now on the paper's folds; the random nulls stay on random rows and are labelled so in Appendix A1.

**Doc changes.** First Results bullet (the guide-derived numbers on the paper's folds, thermodynamics +0.0972 and 99%); Appendix A1 (same numbers, nulls labelled random-row); Appendix A3 (the same-selection bullet corrected; a new last bullet, Fold design, with the random-row, genic and paper-fold numbers side by side); Abstract (the fold-design clause moved to the first Δρ, so the justification comes at first mention). Applied in place with tab-scoped `replaceAllText` and one `insertText`; both tabs re-read and equal to the local text. Audit: 35 checks `[D25]`; the audit now has 3,322 checks.


## 33. Other base-pair classes, the paper's Results rewritten as numbers, the cost comparison made fair, the report brought into line, and code consolidation started (25 Nov; the user's long list of 24-25 Nov)

**Other pairs of bases (Figure 1b).** The four-base curve added nothing to GC, so the user asked about the other ways to split four bases into two classes. `flank_scale.py --parts partition` runs the two columns of the purine fraction (A+G against C+T) and of the amino fraction (A+C against G+T) at the same 14 windows as GC (seed 41, five folds): **neither gains anything at any window** (−0.0014 to 0.0000; positive in at most 2 of 5 folds), and the four bases separately (eight columns, which contain C and G) peak at +0.103 at 250 nt against GC's +0.106 at 200 nt. GC is the only class that works, so the main text keeps GC alone (Figure 1b is the GC curve and the dashed full family); the alternatives, the purine partial correlations and the resolution of the composition are Appendix Figure A1 (a: gain by class; b: partial ρ for GC and purine, upstream and downstream, in one panel; c: ρ against the number of equal-width columns, which are the GC and purine fraction of bins that tile the kilobase on each side) and Appendix A1. Figure 2 lost its panel c (the resolution) to A1 for the same reason. Old Figure A1d (the largest pairwise interaction shares) was deleted: no search over all interactions was ever claimed, so showing the top of one was misleading. Window tuning (upstream and downstream separately) is no longer mentioned in the paper, since Figure 1b shows the windows; the stored results and the code stay (`flank_scale.py --parts asymmetric`).

**Highest ρ achieved, and under what conditions** (stored files). A single model on held-out data: 0.8107, tuned FACER on crisprHAL 2's eSpCas9 test split (11,898 test guides, 47,591 training guides, random rows as released; averaging with crisprHAL 2 at weight 0.25 gives 0.8140, a weight chosen on the test set). On the E. coli SpCas9 cohort: 0.7314 (tuned, whole-gene folds, 30,203 genic guides, five folds); 0.7215 on the 1,204 genes the search never touched; 0.745 to 0.749 on a second 70/30 gene split's CONFIRM genes (easier genes; three tuned models averaged 0.7488); 0.7475 with all eleven families jointly on random rows (the team harness; includes locus-tracking families). The 0.827 in `blend_with_hal.csv` is the correlation of the two models' residuals, not a ρ.

**Tuning effort: compute, not draws** (`tuning.csv`, `crisprhal_matched_folds.csv`, `crisprhal_tuning.csv`, `cost_gpu.csv`; audit `[D26]`). FACER's original version: 627 draws in 2.4 hours on the laptop. crisprHAL 2: 28 draws (33 fits with the five final refits) at 326 s per fit on a T4 = about 3.0 GPU-hours, after an earlier 10-draw search of 7.3 CPU-hours; its published configuration won four of five folds of its own search. The same 627 draws would cost it about 57 GPU-hours. So the fair statement is comparable compute, not equal draws; the paper's Discussion says so.

**The GPU comparison was not like for like, and is rewritten.** The earlier "1.05 times FACER's whole path" compared crisprHAL 2's forward pass with the batch already on the card (no input encoding) on a Colab T4 with FACER's whole path on the laptop: two machines and two different paths. The T4 session is one VM that is not quiet (repeat variation 2.7% for the forward pass on the card but 30% for the VM's CPU timings of the trees). The paper now gives the two comparisons that exist: crisprHAL 2 from raw contexts on the T4 is 3.9 times FACER's laptop path (two machines, said so), and its forward pass is 13 times the forward pass of FACER's trees on the same VM. No whole-path FACER timing exists on the VM; measuring it needs the featuriser inside `colab/cost_gpu.py`. Figure 4 is now bars (median, 95% bootstrap interval over repeats, log scales); panel b shows the three same-session quantities. The Abstract's "25 times faster on a GPU" compares FACER on the laptop with crisprHAL 2 on the T4; on the same T4 FACER's shape fits in 3.2 s against 326 s (about 100 times).

**Figure 3b** is a bar graph of ρ (mean ± sd over the five whole-gene folds of seed 41, the folds crisprHAL 2 was run on) for crisprHAL 2, BoostMEC, FACER default and tuned, with two dotted lines: the field's ceiling (0.7) and the attainable ceiling (0.946). **Results are numbers; interpretation is in the Discussion**: every interpretive clause was moved out of the Results bullets (controls, the step, reach, the ceiling, prior work), the Discussion has nine bullets, and the main tab estimates at 7.6 pages. **BoostMEC** is a cost reference only in the main text (one clause in the cost bullet, its accuracy in one bullet and in Figure 3b; the retraining and shipped-pipeline detail are in Appendix A6). The batch-256 handicap run and the "published batch" parentheticals are gone; the input-width experiment (Figure A2) is stated to have used batch 256, because it did.

**Figure A2 into Figure 1b: not merged.** crisprHAL 2's ρ against input width exists only on random rows, batch 256, one seed, with FACER's original LightGBM version; Figure 1b is the default model on whole genes. One axis would mix three protocols. A merge needs crisprHAL 2 at 23, 378, 1,023 and 2,023 nt on the paper's folds (a Colab T4 job; the batch would then be whatever fits).

**The SHAP reading of the 104-column model** (`compact_model_*.csv`, audit `[D26]`): 83% of the attribution is on the 80 guide indicators and 17% on the 24 flank columns (79% of it GC); positions 15 to 20 hold 61% of the guide attribution and position 20 alone 20%; G at 20 and 18 lower the score by 0.33 and 0.28 SD and T at 20 raises it by 0.36 SD (the 80 SHAP-implied base effects agree with the model-free map at ρ 0.85); the lowest decile of flank GC contributes −0.78 SD, 2.4 times the largest single-base effect, against −0.04 to +0.17 SD for the other nine deciles. It is in the paper's Results (one bullet), Discussion and Appendix A2.

**The report against the paper.** A read-only audit (14 differences of number or conclusion, 24 stale statements, 18 results the report never stated, 8 protocol-label differences, 9 imprecisions in the paper) found the report was not in step. Done on 25 Nov: the Summary rewritten in the paper's order with one protocol key; the mappability objection, the one-length-scale reading, "statistically indistinguishable", the 150 times CPU claim, the 13 to 34 times scoring claim, the GPU 1.05 times claim, the leaf count, the ceiling gap and the search-effort numbers corrected; README and PAPER_FLOW rewritten; and Appendix E added, which repeats the paper's bullets in the paper's own wording so that every number the paper states is in the report with its protocol label. The nine imprecisions in the paper were fixed (cross-references, "its authors' folds" that were the team harness, the located-guide counts, the tuned settings of the fine-structure experiment, the released BoostMEC model, the dead-Cas9 control name, the two meanings of "lowest decile", the batch of the width runs). Not done: rewriting Findings 2, 3 and 7 and Part 2 in place around the paper's order (they are patched where they contradicted Appendix E, not restructured), and the Finding-level re-basing of the Appendix B3 retention table (the paper's folds are in `ablation_paper_folds_summary.csv` and Appendix A3).

**Code consolidation** (analysis: `scratchpad/code_analysis.md` of this session, summarised here). 174 modules in 11 folders; 26 clusters of 72 modules that run the same pipeline with a different arm table, fold scheme, split seed or model, and 102 modules that each ask a different question. What makes them duplicates is the call pattern (23 modules call `run_ablation.cross_validate`, 56 import `curated_ablation`, 7 call `_fold_ids`) more than copied text. The plan is one module per engine with one `--design` per question, and every result file keeps its name and its fold-checkpoint tags (a merged module is correct when the same command reproduces the stored csv; `cross_validate` resumes from `folds_{tag}.csv`). Clusters: (1) the family ablations `curated_ablation`, `curated_joint`, `txn_interactions`, `no_information`, `window_robustness`, `why_inflation`, `ablation_paper_folds` into `curated_ablation --design` (**`ablation_paper_folds` done**, as `--paper-folds`; the other five remain); (2) `family_a_at_tuned`, `local_sequence_bound`, `novel_followups.resolution`; (3) `xgb_knobs`, `curated_models`, `replicate_weight`, `data_ablation`; **(4) `flank_scale` and `flank_window_tune` — done**; (5) `shape_ablate`, `shape_analyze`, `ridge_check`; (6) `representation`, `curated_ladder`; (7) `portability`, `handnamed_split`; (8) `sealed_holdout`, `sealed_holdout_gene`, `sealed_crossscreen`; (9) `tune_ecoli`, `tune_split2`; (10) `topend`, `lit_followups`; (11) `importance`, `importance_models`; (12) `build_features`, `build_curated_features`; (13) seven comparisons with crisprHAL 2 (`vs_crisprhal`, `panel_vs_hal`, `topk_panel`, `metrics_panel`, `blend_with_hal`, `clean_vs_hal`, `gene_grouped_vs_crisprhal`); (14) `panel`, `heldout_compare`; (15) `sample_complexity`, `data_efficiency`; (16) `crisprhal_rerun`, `crisprhal_tune`; (17) `cui_screen`, `crispri_screens`; (18) five strand modules; (19) `human_additivity_twin`, `human_twin_check`; (20) `cost`, `bench`; (21) `cost_bench`, `e2e_bench`, `inference_cost`; (22) `geom_importance`, `redundancy`; (23) `curated_ceiling`, `ceiling_table`; (24) `eukaryote_rules`, `transfer_diagonal`, `transfer_to_ecoli`; (25) `model_size`, `complexity`; (26) `cost_boostmec`, `cost_boostmec_shipped`. Thirteen helper families are copied between modules (the eSpCas9 split rebuild five times, ranking metrics seven, z-score six, bootstraps eight). Nothing is safe to delete outright: nine modules write files nothing reads, but six are cited in documents. Layout proposal: ten packages as now (the audit asserts ten), `cohorts` renamed `ablations`, and `compare` (43 modules) split into five nested sub-packages. Done on 25 Nov: cluster 4 and the paper-folds part of cluster 1 (verified: each merged module reproduces its stored summary byte for byte), the generator defect that listed `cost_boostmec_shipped` as the writer of nearly every result file (a Docker `--format '{{.Id}}'` literal gave an empty prefix), and a safety tag `pre-merge-2026-11-25`. Remaining: the other 25 clusters, in the order the analysis gives (merge with the stored results as oracle, then the package moves), run one cluster at a time with `import_check`, `doc_refs` and the audit after each.

## 34. The paper cut to seven pages, the appendix de-duplicated, and every protocol folded into the appendix on controls (25 Nov; the user: "the appendix seems quite long, check through it again to make sure you aren't repeating content in both places ... report itself should be 7 pages max, not 9 ... the various protocols [can] be folded into the appendix on controls")

**Page limit.** The paper is 7 pages at most (it was 9), references not counted. The introduction is another tab and is taken as one page, so the "Paper (point form)" tab is cut to about 6 pages (page estimate 7.59 to 5.93 without references; `pages2.py` of the scratchpad lays the Doc's own fonts and spacing out; the true count is the Doc's).

**Protocols.** Methods keep two data bullets and one protocol sentence (whole-gene five-fold cross-validation, three seeds, default model, 20-mer baseline, mean ± sd over 15 folds, 95% bootstrap intervals, Spearman ρ); the other protocols and the controls run on each are in Appendix A3, now "Controls, robustness checks and protocols": (1) the paper's folds, (2) the team's random-row harness (seeds 41 to 45), (3) whole genes of the genic guides only, (4) sealed genes (20%, 15 draws), (5) development and confirmation genes (70/30), (6) crisprHAL 2's own splits (search overlap, 57% of eSpCas9 test guides are cohort guides, interval over test guides only), (7) an unseen genome (C. rodentium); the metric and interval rationale that sat in A4 "Metrics" moved there. A4 lost its Sealing and Metrics bullets, A3 lost its Fold design bullet (the percentages it held are in "which control ran on which folds").

**Repetition removed.** Main text and appendix no longer state the same number twice: the SHAP bullet of A2 keeps only what Results do not (positions 15 to 20, the 88% and 83/17/79 are in Results); the composition-class bullet of A1 keeps only what the Results bullet does not; the strata of the flank gain moved from Results into the one "Strata" bullet of A3 (Discussion states the conclusion); the "settings searched with the flank features" bullet moved to A3 (Discussion keeps +0.0028 with a pointer); the sealed-drop bullet (0.0087) and C. rodentium +0.0172 are in A3 only; the melting-limited bullet of A1 was deleted; BoostMEC arm 1 in A6 no longer repeats the Results numbers; cross-references repaired (metrics now point to A3). Results bullets for the GC correlation and the step were merged; Figure 1 to 4 captions shortened.

**Appendix A3 sealing bullet** now carries the pre-registered eSpCas9 prediction (at least +0.08, positive in at least 14 of 15 sealings; observed +0.103, positive in 15 of 15).

`PROGRESS_REPORT.md` Appendix E is regenerated from the Doc text (`mk_appendix_e.py` of the scratchpad), `PAPER_FLOW.md` updated. Nothing in the audit changed: 3359 checks, the new text's numbers are all matched to an audit claim or are settings, seeds or published constants.

## 35. The build code merged and the fast featurisers adopted, the featuriser rewrite disclosed, the code descriptions rewritten as answers, Table A2, and the interpretability probes collated (26 Nov; the user: "do all four, and keep flank_locus"; "rephrase the code descriptions as answers instead of questions"; "run the stuff described in `interp_extra`, and collate this with other interpretability measures"; curation mentions out of the report; "the first 4 points of A2 are really just a list of metrics ... condensed into a single table")

**Build code.** `build_curated_features.py` and `build_features.py` ran one loop over the same families, differing in the index, the `_curated` suffix and one guard (a block with no populated column is a failure). They are one module, `build_features.py --cohort published|curated`; the guard now applies to both, `load_curated_index` and `augment` moved with it (23 modules re-pointed), and family A is built by `a_flank_fast.build_fast`. Checked against the stored blocks: curated 33,567 and published 13,880 rows, same columns, same ids, same missing values, equal after the float32 cast every model reads; the float64 difference is 1.4e-14 (curated) and 7.1e-15 (published), so a regenerated CSV would differ from the stored one in the fourteenth digit (the stored blocks were not rewritten). `expand.py` is renamed `curated_matrix.py` and builds the matrix with `base_fast.matrix_fast` (identical to the cache on all 33,567 guides, 0.0); its learning curve and `learning_curve.csv` were removed (nothing in the paper, report or audit reads them). Recorded in `REMOVED.md`. `flank_locus.py` stays: it gives the same 348 columns to a relative difference of 4.6e-12, takes coordinates and the E. coli genome array instead of stored flank strings, and is 3 to 5 times faster than `a_flank_fast` at the cohort's density and 5 to 33 times in a dense design run (`flank_locus_bench.csv`); it cannot replace `a_flank_fast` (which it imports, and compares itself against) because anything held as flank strings (C. rodentium, the eukaryotic tables, crisprHAL 2's contexts) has no coordinates on that genome.

**The featuriser rewrite, measured and disclosed.** The paper's cost numbers come from the array featurisers, and the original per-guide code costs about as much per guide as crisprHAL 2 does in total. `cost_repeats.py featurisers` alternates the two paths in one laptop session (load average 2.3 to 2.6, one thread, raw sequence to score, the default model): 6.05 against 0.617 ms per guide for one guide, 1.41 against 0.0718 at a batch of 100 (19.6 [19.5, 19.7] times) and 1.40 against 0.0811 at 10,000 (17.3 [16.9, 17.8]); crisprHAL 2 is 1.37 ms at 100 in the earlier session of the same laptop. The Discussion's cost bullet and a new bullet of Appendix A6 say so; `results/cost_repeats_featurisers.csv`, audit claims [D15b].

**Code descriptions.** 57 of the 171 one-line descriptions in `CODE_MAP.md` were questions or headings ("Does ...?", "What the ... says"); each is now a declarative sentence stating the module's finding, written from its stored result by four read-only agents (one per package group) and checked against the report and the paper text; two answers were corrected by hand (a leaf count that two files give as 6,348 and 6,338 is now "about 6,300"; a per-column importance figure resting on two folds was dropped). The package-root files are now listed as `config.py`, `io_utils.py` and `common.py` and the section says they are files and not folders. `interp_extra.py` no longer says its tests were "not yet run".

**Interpretability probes.** The three tests of `interp_extra.py` (sensitivity-n of SHAP, SHAP interaction values, counterfactual flank edits) were already run on 8 November, are stored (`interp_*.csv`), audited (`report_checks_R3.py`) and written up in Finding 5 of the report; they were not in the paper. They are now three bullets of Appendix A2 beside the other interpretability measures, with the fold design stated (one default model fitted on a random 80% of the guides, not whole genes) and in Appendix A3's list of which analysis ran on which folds. They were not rerun: the module is deterministic and its stored files are audited; claims [D17] add the ranges over all subset sizes.

**Table A2.** The four metric bullets of A2 (default and tuned ρ against crisprHAL 2, the top of the list, the other accuracy measures, the average of the two models) are one table, SpCas9 and eSpCas9 side by side, each cell giving the two models' values and the difference with its interval; the rows added to the earlier text are top-5% precision on eSpCas9 (+0.019 [−0.017, +0.049]) and both models' raw values (claims [D16b]).

**Curation.** The paper keeps the citation (Browne et al., 2026) and one sentence saying what it is for; the Limits item, the "pass curation" wording, the "curation shifts every score" aside and the appendix bullet on the cutoff are gone, and "curated cohort" is "full cohort". One piece of our own analysis stays, reworded without the curation detail, as a line of A3: the flank association is present among the guides the read-count cutoff discards, and the chance of being kept hardly depends on flank GC.

**Size.** Main tab 5.86 estimated pages without references (was 5.93); the appendix grew by about half a page (the table, three interpretability bullets, the A6 bullet).

**Audit.** 3392 checks (33 added: the featuriser timings [D15b], the top-5% precision rows [D16b], the sensitivity-n ranges [D17]); the two mismatches the first run found (the code-map and results-index listings, after the package-root files were renamed `.py` and the new timing file was added) are fixed in `code_map.py` and `verify_numbers.py`.

## 36. The interpretability probes rerun on whole genes, "curated" restored, Figure A1 reduced to two panels, and family A written up as a dataset (26 Nov; the user: "yes, do that" to the whole-gene rerun; "keep the word curated, after all, that is what browne et al calls it"; "yes, drop b"; "what is family A? ... 1) where? and more importantly 2) how does it look like now? ... that's a contribution too, we could have an entire appendix where it's just the dataset")

**Interpretability probes on the paper's folds.** `interp_extra.py` now fits the production recipe (default model) on four of the five whole-gene folds of the paper's design (`controls.sealed_holdout_gene._fold_ids`, seed 41, guides outside genes grouped by 100 kb block; 26,853 guides) and probes the guides of the fifth (6,714; the genes were never seen) instead of a random 80%. Held-out ρ 0.7224 (0.712 before). SHAP sensitivity-n 0.922 to 0.977 over the ten subset sizes (0.928 to 0.969), ridge surrogate 0.127 to 0.316, permuted columns −0.023 to +0.047; interaction values: single-column terms 69.8% of the variance (70.2%), pairwise 13.9% (14.7%), 52.6% of the absolute mass off the diagonal (52.7%), the second strongest pair is now the GC fraction of the 250 nt windows on the two sides (0.035); flank edits: GC +5 points +0.41 [+0.37, +0.46] (+0.46), −5 points −0.81 [−0.86, −0.77] (−0.88), swaps at fixed GC 0.004 and 0.021, order shuffled +0.19 (+0.23). Every reading of the first version holds. Audit claims moved to the new numbers (`report_checks_R3.py`, `report_checks_R7.py`, [D17]); `PROGRESS_REPORT.md` Finding 5 and Appendix A2 of the paper carry them. **Trap:** the module writes its CSVs to `config.RESULTS` (the main project's results folder), not to the fork; the five `interp_*.csv` files were copied into `Runjia/results/` by hand.

**"Curated".** Browne et al.'s own word, so the paper says "the curated cohort" again (five places); the other curation rules of 26 Nov stand (citation plus one sentence, no cutoff mechanics, one A3 line on our own check).

**Figure A1** has two panels: (a) the gain from two columns of each composition class by window, (b) how finely the flank must be described. The partial-correlation panel (GC and purine against activity with target GC fixed, upstream and downstream) showed the same GC-not-purine finding as (a) from a model-free angle; its numbers stay in the text of A1. The image is re-inserted from `figures/p_figA1_signal.png?v=2` (the query string defeats GitHub's five-minute cache).

**Family A and Appendix A7.** Family A (`features/a_flank.py`, 348 columns) is the project's own design, first committed on 3 October. Its origin: Browne et al. found that widening the input window raised ρ by 0.143, with the strongest contribution from the first 11 nt after the PAM and a broad AT-richness effect; the quantum-chemical values Noshay et al. gave for positions 1 to 20 are exact functions of the k-mer (monomer to tetramer and base pair), so `qct.learn_lookup_tables` recovered them as lookup tables (`qct_lookup_tables.json`, 27 KB) and they could be applied to the PAM, the bases after it and the flanking DNA, which Noshay et al.'s matrix never reached. The first version summarised every tensor property in windows to 250 nt; the first ablation showed those means are copies of flank GC (Spearman 0.999 at 250 nt, 0.9998 at 1,000 nt on the full cohort), so it was cut to four spread tensor series plus explicit GC, purine fraction and longest run, with windows to 1 kb. Now: 104 one-hot bases at 26 positions (10 before the protospacer, the PAM's N, 15 after), 156 monomer and dimer quantum values at those positions, 64 tensor-window summaries (4 windows x 2 sides x 4 series x mean and sd) and 24 composition summaries (4 x 2 x GC, purine, longest run). Appendix A7 describes the whole processed dataset: for each of the 33,567 guides the guide, its coordinates and 1,000 nt of flank on each side, the 6,169 base columns, the 348 family A columns and the 320 columns of ten other blocks (Table A7: B 10, C 9, D1 30, D2 26, E 20, F 17, G 19, H 13, I 152, J 24), with sources, file sizes (guide index 70 MB, base matrix 828 MB, family A 85 MB, lookup tables 27 KB), the speed (0.019 ms per guide for the base, 0.068 for family A, the whole cohort in 2.9 s) and the regeneration commands; the files live in `data/interim/`, not in the repository (a release would need a decision: size, Noshay et al.'s licence for anything derived from their matrix). Audit claims [D19] (block counts, correlations, speeds, file sizes).

**Audit.** 3423 checks (30 added since §35: the dataset appendix [D19], whose claims include the block column counts, the window-mean against GC correlations, the speeds, the file sizes, no missing value in family A and no flank shorter than 1,000 nt); the whole-gene probe numbers replaced the random-fold ones in `report_checks_R3.py`, `report_checks_R7.py` and [D17].

## 37. Appendix A7 removed, the other feature families out of the paper, family A released, and the guide-design tool (26 Nov; the user: "remove A7, zip all parts of family A that we use, and upload to github"; "remove all mentions of the various other feature families altogether, i'd say these aren't interesting nulls"; "write a piece of code that takes in the genome and cut site, and outputs the optimal guide sequence to use for cutting. that is the whole point of the project")

**Paper.** Appendix A7 is deleted (the dataset description moved into the release's README), and so is every mention of the ten other feature families (B to J): the Results bullet with their gains (energy, folding, methylation, periodicity, off-target, thermodynamics) and its heading, which now reads "The 20-mer regenerates 99% of the published matrix"; the A1 bullets on helical phasing, DNA shape, supercoiling and essentiality/expression; the random position-weight and random-function null (it existed to explain the families' small gains); the family clauses of the fold-design bullet in A3; the sentence in Results that lists them as tested accounts of the flank effect; and the GapR reference. PAM density stays (an account of the flank effect, not a family). "Family A" is now "the flank features" throughout, and a stale "(Figure A1b)" reference to the dropped partial-correlation panel is gone. Main tab 5.86 estimated pages, appendix 10.5 plus Table A2. The code, results and the long parts of `PROGRESS_REPORT.md` still hold the other families; only the paper and its Appendix E mirror dropped them.
What the removal costs: three results that were not null-and-boring. Thermodynamics adds +0.0972, 99% of it from eight columns that read flanking DNA (the families' strongest support for the flank story, as a confound); GapR supercoiling gives +0.139 alone and is explained by sequencing read density (a trap for anyone using ChIP-like tracks); DNA shape gives +0.120 alone and +0.0009 on top of composition. All three are in the report and can be restored from the Doc's history or `text18_*.txt` of the session scratchpad.

**Release.** `family_A_v1.zip` (43.7 MB; SHA-256 d720a358...) is a GitHub release of the fork, https://github.com/ieathamburgerandfries-stack/RSI-Crispr/releases/tag/family-A-v1: `family_A_columns.csv` (33,567 x 348, no missing values, identical to the stored block), `guide_flanks.csv` (protospacer, PAM, strand, coordinates, copies and 1,000 nt of flank each side; no scores), `qct_lookup_tables.json`, `column_dictionary.csv` and a README with provenance, citations and limits. The repository is public, so the release is public; no licence has been chosen; the lookup tables are derived from Noshay et al.'s matrix.

**Design tool** (`sgrna/design/`, eleventh package; `models/` holds the shipped models and the two resource files). `design_guide.py` takes a FASTA (plain or gz, circular or linear, one record chosen by `--contig`) and a cut site (the base before the cut on the plus strand), lists every NGG guide on either strand that cuts within `--window` bp (widening when none cuts exactly there unless `--exact`), reads the 1,000 nt on each side of each as the model was trained, scores them with FACER and prints the best 20-nt spacer; guides whose 20-mer has several NGG sites are set aside or flagged, and `seed_sites` counts sites sharing the 12 PAM-proximal nt. `train_model.py` fits the tuned (`d099x`: 450 columns, 4,000 trees, depth 5; 10.5 MB) and default (`champion`; 0.7 MB) models on all 33,567 curated guides (28 s and 16 s). `check_design.py`: from the genome and coordinates alone, 600 curated guides (294 on the minus strand) give the same protospacer, PAM and flanks as the curated index in 600 of 600, the same 6,517 columns (maximum difference 0.0) and predictions, and each guide's own cut site lists it at distance 0. `design_benchmark.py`: with out-of-fold predictions on the paper's whole-gene folds, in the 3,044 windows of 250 bp that hold at least four curated guides the model's pick is at the 0.771 percentile of the measured scores [0.760, 0.782] against 0.5 for a random pick and is the best guide of the window in 48.7% (chance 20.9%); at 1,000 bp 0.784 and 35.5% (13.0%). Audit claims [D20]. The tool needs numpy, pandas, scipy and xgboost; with no `RSI09_ROOT` it creates an empty `.facer_root/` (gitignored) for `sgrna.config`.

## 38. The family A table for any genome, and what the release now is (27 Nov; the user, after being told the release alone cannot design a guide: "no need to release anything else - just family a as lookup table + the code necessary to generate this lookup table for an arbitrary genome is alright")

**What the release is.** `family_A_v1.zip` as it stands (data only: the 348 columns, the guide and flank sequences, the quantum lookup tables, the column dictionary, README, LICENSE.md), plus the code that makes that table for any genome. No design-kit zip, no models, no base matrix were added to the release. The design tool and the shipped models are still in the repository (public on the fork, mirrored to the shared repo) as they were; whether they should stay public is the user's call, not changed here.

**Why a new module.** The code that computes the columns from coordinates existed (`build/flank_locus.py`, equal to `a_flank_fast` to 4.6e-12) but there was no command from a FASTA to a table: `flank_locus` read the genome and the lookup tables from the project's `data/` folder, enumerated sites only inside its benchmark, and its `main` was a check against the curated cohort. `sgrna/design/family_a_table.py` is that command: every record of a FASTA (plain or `.gz`, records under 2,023 nt skipped), every NGG guide on either strand (protospacer and the PAM's N must be A/C/G/T), the 348 columns in the release's order after seven identifying columns (`contig`, `left`, `right`, `strand`, `protospacer`, `pam`, `n_genome_copies`; `protospacer` is the release's `sgRNAID`), written in chunks of 100,000 to `.csv` or `.csv.gz`. `--contig`, `--start/--end` (one stretch), `--guides` (given coordinates), `--linear`, `--tables`. It uses `flank_locus.build_matrix` for every guide with a full margin of DNA (all of them when circular, which is the default) and the per-guide `a_flank_fast` path for the 223 *E. coli* guides within the margin of an end when linear, whose windows are then cut to the DNA that exists. `n_genome_copies` counts NGG sites with the same 20-mer over all records (two bits per base into a uint64, `np.unique`). It reads the lookup tables from `models/resources/qct_lookup_tables.json` (byte-identical to the release's file), needs only numpy and pandas (the import time list shows neither scipy, scikit-learn nor xgboost), and runs on a clean export of the tracked files with no `data/` folder (the same test that caught the 27 Nov design-tool failure; run before claiming it). `design_guide.read_fasta` was split into `read_records` (all records) and `read_fasta` (one), behaviour unchanged.

**Check** (`design/check_family_a_table.py`, `family_a_table_check.csv`, audit [D21]). (A) The 33,567 curated guides, given as coordinates only, come back with the stored protospacer, PAM, copy count (33,567 of 33,567) and the same missing-value pattern; 3 of 11,681,316 cells differ, each by one float32 step (at most 1.2e-7) because the two builders add the same numbers in a different order. The released CSV is the stored block (compared once by hand, not stored: 0 of 11,681,316 cells differ). The path a release user would take also works (once by hand, not stored): on a clean export with no project folder, the release's own `guide_flanks.csv` coordinates as `--guides`, its `qct_lookup_tables.json` as `--tables` and the genome FASTA rebuild `family_A_columns.csv` with the same protospacer, PAM and copy count in all 33,567 rows and 3 of 11,681,316 cells differing by one float32 step. (B) *E. coli*: 541,810 sites (270,137 plus, 271,673 minus; one per 8.6 nt), all 33,567 curated guides among them, 17,221 sites (3.2%) with a repeated 20-mer, 58 s and 0.11 ms per guide including the write, 246 MB `.csv.gz`, 1.25 GB plain (355 columns). (C) *Citrobacter rodentium* NC_013716.1 (5,346,659 bp, 707,896 sites, 76 s): 400 sites (first 40, last 40, 320 random) agree with the per-guide path in all 348 columns (0 cells differ) and the copy counts with `design_guide._count_sites`. (D) Linear: 541,809 sites (one wraps the origin); guides with a full margin agree with circular to 2.6e-11; the 33 flanks with 50 to 249 nt of DNA have equal 250 and 1,000 nt windows.

**Found on the way.** `flank_locus.ngg_sites` claimed one site every 11 nt in *E. coli*; the genome has one every 8.6 nt (the benchmark file always said 8.6 to 8.8): docstring corrected. A shell wait loop that grepped the output of zsh's `time` for `real` never ended (zsh prints a different format); wait on the process, not on a line of its output.

**Audit.** 3497 checks (39 added, [D21]), 0 mismatches after the four quoted counts were updated (PROGRESS_REPORT, results/README, EXTENSION_LOG, PAPER_FLOW). `CODE_MAP.md` and `results/INDEX.md` regenerated (177 modules).

## 39. The table builder on mammalian chromosomes (human, cat), two bugs they exposed, and family A by organism (27 Nov; the user: "verify that the code works on some other species, maybe domesticated cat. also, does have family A improve accuracy for every species we've tested?")

**The cat.** The download was asked about first (a question with the options chromosome E3, a 5 Mb stretch, the whole assembly, or none; the user chose chromosome E3). NCBI RefSeq GCF_018350175.1 (*Felis catus*, F.catus_Fca126_mat1.0, 19 chromosomes, 2.43 Gb): chromosome E3 (NC_058383.1, the smallest, 41,437,797 bp, 100 of them N, upper case), fetched once with E-utilities efetch (42,029,867 bytes) into `external_data/cat/NC_058383.1.fasta`, outside both repositories and published nowhere. The project holds no cat guide-activity data, so this tests that the code reads the DNA correctly, not that family A helps cats. The human chromosome 21 of the local hg38 (soft-masked, 6.6 Mb of N) was run first and the same way.

**Scale.** The first version read every record of the FASTA into memory and scanned all of them for copy counts (about 15 GB for hg38). Now `design_guide.read_records(path, only=)` skips the records not named, `family_a_table.scan` finds sites 4 Mb at a time, a chromosome of hundreds of Mb needs a few GB, `n_genome_copies` counts within the records read, and a circular record over 20 Mb gets a note to pass `--linear`. `normalise` turns every character other than A, C, G, T into N before anything else, so the array reader and the per-guide string reader see the same alphabet (ambiguity codes next to N runs would otherwise count as different homopolymers).

**Two bugs that only a eukaryote shows,** found by sampling human chr21 sites near assembly gaps against the per-guide code (331 cells in 122 of 399 guides differed): (1) `flank_locus.Locus` counted an N as an A in the purine fraction (it mapped unknown bases to code 0) and, on the minus strand, as a pyrimidine (`w - purines`); it now keeps purine and pyrimidine counts from the real codes, which equals the old formula for A/C/G/T-only sequence, so every *E. coli* number is unchanged. (2) The standard deviation of a window with one finite k-mer, or with all k-mer values equal (poly-A, poly-T), came out 3e-7 to 4e-5 instead of 0, from cancellation in the cumulative sums; constant windows are now set to 0 (a cumulative count of value changes finds them exactly). One harness mistake on the way: normalising a soft-masked string without upper-casing it made the reference read every lower-case base as N; the tool upper-cases when it reads.

**Check** (sections E, G and F of `check_family_a_table.py`; audit [D21]). Human chr21 (46,709,983 bp, 4,106,000 sites) and cat E3 (5,969,487 sites): 399 and 400 sites (first 40, last 40, up to 120 within a kb of a gap, 200 random; 200 and 120 with N within reach), protospacer, PAM and copy counts equal, 348 columns equal, 0 cells differ. Stress genome (*E. coli* with 410 planted poly-A, poly-T, (AC)n, N-gap and ambiguity-code tracts, 40 stray N/Y, a third of the sequence soft-masked): 400 sites within 200 nt of a tract, 21 cells differ by at most 9.3e-10, which is the per-guide reference's own `np.nanstd` rounding on constant windows. A and C are unchanged by the fixes (3 cells at one float32 step; 0). Timings moved by noise (59 s, 78 s). A 50 kb stretch of the cat chromosome takes 2 s from the command line.

**Does family A help in every organism?** (`compare/family_a_by_organism.py`, `family_a_by_organism.csv`, [D22], from stored results; nothing re-fitted.) Gain in held-out rho over the base columns, positive in every fold: *E. coli* SpCas9 +0.161 (whole-gene folds, 15 of 15; 0.546 to 0.707), *E. coli* eSpCas9 +0.104 (five contiguous arcs, 15 of 15), *C. rodentium* TevSpCas9 +0.059 (10 kb bins, 15 of 15, smallest +0.025), human +0.023 (folds keeping identical 20-mers together, 15 of 15, smallest +0.011), and zero-shot between the two bacteria +0.072 (3 of 3 seeds) and +0.149 (3 of 3). Caveats written into the README: sizes are not comparable across rows (enzyme, assay, model and folds differ); the human matrix has no gene identifier and its family A is a teammate's hg38 build; mouse and zebrafish tables (77 nt window), the dCas9 screens, other bacteria and cat were not tested.

**Audit.** 3574 checks (77 added: [D21] sections E, F, G and two timings, [D22]), 0 mismatches after the four quoted counts were updated.

## 40. Four modules merged into flags and a table row (27 Nov; the user: "do we really need these to be separate? ... one file for training the model and a for loop"; then "yes, do the three merges. if something is superseded/irrelevant you can delete them. is there a way to write audits such that they're less heavily affected by what seems to be simple merges?")

**What was merged.** `tuning/tune_split2.py` into `tune_ecoli.py --split 2`; `tuning/tune_analyze.py` into `tune_ecoli.py --analyze` (the audit imports `stage1_table`); `tuning/family_a_at_tuned.py` and `cohorts/local_sequence_bound.py` into `cohorts/tuned_ablation.py --design family_a|local_sequence` (the first never belonged in `tuning/`: it tunes nothing). All four are deleted (nothing was kept as dead weight; REMOVED.md has the entry and the tag `pre-merge-2026-11-27` restores them). Not merged, on the merits: `tune.py` (the original LightGBM search), `mix_ecoli.py` (other model families), `mlp_worker.py` (a separate process is a technical requirement: three OpenMP runtimes in one process stall on macOS), and `xgb_knobs.py` (a candidate for a later pass).

**What the user's "one file and a loop" gets right, and what it leaves out.** The fit itself is ten lines. What the files carry is the protocol around it: the DEV/CONFIRM gene split that keeps the winner's curse out of the reported gain, one column ranking per fold reused by every configuration, one fit scored at a whole grid of tree counts, a bootstrap over genes, resumability. `tune_split2` re-implemented six of `tune_ecoli`'s functions with a different seed, so that part was exactly a loop with a different setting. In the merged module a `Plan` (seed, result files, cache folder, search size, labels) is the only thing that differs between the two splits; `tuned_ablation` has a table of designs (matrices, arms, result files) the same way.

**Oracle.** A merge is correct when the same command reproduces what is stored. Byte for byte (`git status` clean under `results/`): `tune_stage1_effects.txt` (`--analyze`), `tune_confirm.csv`, `tune_split2_confirm.csv` (including split 1's duplicate winner row and split 2's `contaminated` row), `family_a_at_tuned_summary.csv`, `local_sequence_bound_summary.csv`. Fresh fits into a scratch folder, compared with the stored rows (largest difference 0.0 in rho and in every count): both ablation designs (seed 41, fold 0; 8 and 6 rows), stage 1 on split 1 (champion, depth6, d000, d001: 140 rows), stage 1 on split 2 (champion, depth6, s2d000, s2d001: 125 rows), stage 2 on split 2 (champion, depth6 and the best finalist, s2d017: 95 rows). Stage 2 on split 1 shares the code and differs only in the seeds and the number of finalists, and was not re-fitted.

**What the merge broke, which is the answer to the audit question.** (1) One import in the audit (`verify_numbers` imported `table` from `tune_analyze`): repointed. (2) Four hand-kept entries of `code_map.STATED_UNNAMED`: removed. (3) A silent loss: the first draft built result-file names at run time (`f"{plan.prefix}_confirm.csv"`), and the code map and `results/INDEX.md`, which find the writer of a file from string literals, dropped the links from `tune_confirm.csv`, `tune_stage2.csv` and the ablation CSVs to their modules and filed the new module under the wrong report section. It was found by diffing the regenerated index. Fixed by writing the file names out in full in the `Plan` and `DESIGNS` tables (which is also how a reader greps for them). (4) Prose: two lines of the report, two of the code overview, the launcher's examples; the pointer checker `paper/doc_refs.py` found nothing else stale. None of the 3,574 number checks changed, because they read result files by name and the outputs are byte-identical. Measured for the answer: 22 audit files, of which 10 hold about 35 import sites into experiment code (mostly private helpers such as `_base`, `_seal`, `_shifted_block`); those, not the number checks, are what a merge can break.

**Audit.** 3574 checks, unchanged (no claim was added or changed).

## 41. The audit made less fragile to merges, and a second review of the whole repository (27 Nov; the user: "yes, do all items. look through the whole repository again to see if there are any more of such unnecessary complicated organisation")

**Item 1, the code's counterpart of the audit: `./run_audit.sh --reproduce`** (`sgrna/paper/reproduce.py`). Twelve commands (the confirm tables and analysis of `tune_ecoli`, both `tuned_ablation` summaries, the paper-folds, flank-scale and human-twin summaries, `family_a_by_organism`, `check_design`, `design_benchmark`) are re-run against a scratch copy of `results/`, never the tracked files, in about a minute. A case passes when it exits 0, when every file it is listed to write was really rewritten (so a command that quietly does nothing cannot pass), and when no file of the scratch tree differs from the tracked one by a byte. Tested that it can fail: the wrong stdout target, a listed output that is not rewritten, a failing command, and a stored result that no longer matches the code (a tampered row in a temporary copy) are each caught. Cases were admitted only if they reproduce bytes; modules that time something or refit from scratch cannot and are not in it. It is the check that proved the 27 Nov merges, done by hand until now; a merge should add its case.

**Item 2, one coupling table: `sgrna/paper/hooks.py`.** The audit's number checks read result files by name, which survives merges; what broke was 38 import statements in 10 of the 22 audit files that reached into experiment code (private helpers such as `_base`, `_seal`, `_shifted_block`). They now read `from .hooks import _seal`, and `HOOKS` (32 entries, name -> module and attribute) says where each lives; imports stay lazy. The audit's last check is `hooks.check()`, which names every entry that no longer resolves (tested with a missing module and a missing attribute) instead of failing in the middle of a run. A merge now edits one table.

**Item 3, no hand-kept numbers or lists.** The audit total is no longer quoted as the current state in `PROGRESS_REPORT.md`, `results/README.md`, `PAPER_FLOW.md` or the "current state" line of this log (the earlier sections keep the counts of their day), and the four checks that enforced the quote are gone (a quoted count had to be edited every time a claim was added: four times in the previous session); the audit prints its own total on its last line. The 47 hand-kept `code_map.STATED_UNNAMED` entries became a line `Report section: Part 5.` in each module's own docstring (read only when the automatic lookup finds nothing), so the tag moves with the file; the regenerated `CODE_MAP.md` is identical except for line counts (two docstring lines per tagged module). Two more literals found on the way: the audit asserted "179 modules swept", "2 excluded" and "675 files" against a stored receipt (`import_check.json`) that nobody had re-run since modules were added, so "every module imports" was being checked against an old snapshot, and README said the audit runs the sweep when it did not. The audit now runs the sweep itself (in memory; the receipt is only written by `import_check` on its own) and checks the modules found against the `.py` files on disk, the excluded names against `import_check.EXCLUDE`, no import failure, no result file changed (188 modules now); and "11 packages" is now "the package folders equal `code_map.PACKAGES`". Audit: 3570 checks (-4 quoted counts, -1 literal-count check, +1 hooks), 0 mismatches.

**The second review.** Method: the 26 clusters of the 25 Nov analysis updated for what was merged since; an AST search for functions with identical bodies (6 left, down from 22 copies in 8 groups); counts of idioms re-implemented per module; the audit's own layout; the documents, results folder and root files; a search for unreferenced functions (14, 215 lines, in 8 modules: not worth a pass of its own).
1. *Open clusters.* About 22 clusters of about 62 modules still run one pipeline with a different arm table, fold scheme or model (the six curated-cohort ablations `curated_ablation`, `curated_joint`, `txn_interactions`, `no_information`, `window_robustness`, `why_inflation`; `xgb_knobs`/`curated_models`/`replicate_weight`/`data_ablation`; the three sealed holdouts; the shape trio; seven comparisons with crisprHAL 2; five `strand_*` modules; three cost benches that are three generations of one measurement; and a dozen pairs). Merging them would remove roughly 40 modules. The binding constraint is no longer the audit but verification: each merge should add a `reproduce` case, and most of these modules have none yet.
2. *Idioms copied instead of imported.* 21 of 154 non-audit modules write their own bootstrap of a mean (8 as a named function), 43 write their own select-impute-fit loop around `make_selector`, 53 load data through `_base`/`_block`/`_groups`, which are underscore-private helpers of `curated_ablation` used as a public API, and the z-score, the append-a-row helper, the ranking metrics and the eSpCas9 split rebuild each exist in 4 to 7 copies. Three small library modules (`harness/curated.py`, `harness/metrics.py`, `harness/folds.py`) would hold them; numbers must not move, so each bootstrap's random-draw order has to be preserved and each extraction verified.
3. *The audit's own layout.* The 15 audit modules are organised by review pass and by line range of the report (`report_checks_R1` is "PROGRESS_REPORT.md lines 1-120", R7 "lines 1095-1341", `paper_numbers_A` "claims [0]-[19], [35]-[45]"), line ranges that drift as the report is edited, and `chk` is defined 14 times with one signature. By report section (Finding 1 to 7, the Parts, the appendices, the paper) with one shared `chk` it would be findable; since every check prints its label and values, the audit's whole output (diffed line for line) is the oracle for moving them.
4. *Results folders named for when.* `results/` (187 files) and its `post_freeze/` subfolder (177 files) differed only by a freeze date (flattened in section 42), and a generated index exists to compensate; no file name occurs in both, so flattening is mechanical, but 68 references name `post_freeze` and 40 use `OUT.parent`. 98 of 440 indexed result files (11.9 of 20.4 MB) are receipts that nothing reads or cites (two `mappability_stratum_*` files are 5.2 MB) and could be untracked.
5. *Documents.* Nine competing for the reader: two indexes of the results (the generated `results/INDEX.md` and the hand-kept `results/RESULTS.md`, which has 3 dangling references and two links to a `../docs/` folder that does not exist), a 2,145-line snapshot of what was believed at the freeze (`results/RESULTS_archive_2026-10-10.md`, in git history anyway), and `results/README.md` of 26 lines. The archive is the clear deletion; `RESULTS.md` could become a column of the generated index.
6. *Leftovers from earlier ways of working.* `sync_to_shared.sh` (its stated premise, the shared repository nested inside the working folder, ended long ago, and it never deletes and writes stale mirrors); the procedure actually used to mirror the fork into the shared repository (a blob-checked script) exists only in a session scratchpad and in memory, not in the repository; `baseline_ecoli_sgRNA_model_swappable.py` at the root (22 KB, named only in README and REMOVED.md, imported by nothing); `harness/notebook.py` (531 lines of forwarding, imported by no module); `cost/cost_chain.sh` (a shell script inside a Python package).
Nothing in this list was changed beyond items 1 to 3.

## 42. The deletions, the results folder flattened, the loaders and the audit driver given one home, and what was not done (27 Nov; the user: "yes, do those deletes first. continue on with the other stuff too.")

**Corrections to the review of section 41, found by checking each proposed deletion against the recorded reasons and the whole working tree before deleting it.** Three of the six proposed deletions were wrong and were not made: `baseline_ecoli_sgRNA_model_swappable.py` (the report names it as where `N_FEATURES = 300` and the champion settings were inherited from; REMOVED.md had said so), `results/RESULTS_archive_2026-10-10.md` (the report cites it, and the audit's i_shape +0.0356 is recorded only there) and `harness/notebook.py` (the front end of `notebooks/RSI09_pipeline.ipynb` and `RSI09_quickstart.ipynb` in the working copy; "imported by no module" was true only inside the repository). Five of the 14 "unreferenced" functions are used outside `Runjia/` (three `evaluate` functions and `build_mapgc` by `Jacky/agent-notes/scripts/workplan.py`, `notebook.feature_block` by the pipeline notebook) and stay.

**Deleted:** `sync_to_shared.sh` and nine functions nothing mentions (109 lines). **Added:** `mirror_to_shared.py`, the checked mirror procedure (it reads the last mirrored commit from the shared repository's history, refuses to run unless every file the fork changed is still at the fork's previous version in the shared repository, applies the change, compares the two trees, lists the teammates' files it never touches, stages and does not commit); it was tested in dry run against the true base (nothing to do) and against a stale one (refused).

**`results/post_freeze/` is gone.** Its 179 entries moved to `results/` with `git mv` (no file name occurred in both folders), 41 modules, one script and 9 documents were rewritten by script: `common.OUT` defaults to `results/`, `OUT.parent` became `OUT`, `Path(OUT).parent.parent` became `Path(OUT).parent`, `OUT.parents[3]` became `OUT.parents[2]`, `/ "post_freeze" /` path pieces were dropped. Not touched: `data/interim/post_freeze/` (caches in the project's data folder, outside the repository), REMOVED.md and the results archive (history), and the code-map's notes on the old `sgrna/post_freeze/` module folder. The reasons the generated index had given for not doing this ("about 500 references in 98 modules", the same names in the untracked main project) turned out not to bind: the main project's `results/post_freeze/` is an empty folder, no teammate document cites the path, and the rewrite is mechanical. Checked three ways: the audit's output is identical before and after (all 3570 checks, one label edited), `./run_audit.sh --reproduce` passes 12 of 12 from the new layout, and 93 `results/...` paths cited in the documents were tested for existence (ten do not exist; none existed before the move: untracked project files and teammates' files). The 98 never-read receipt files were **not** untracked: they are evidence of runs that took hours, 11.9 MB is small, and the saving does not justify losing them from a clone.

**Loaders and one helper.** `cohorts/curated_ablation._base/_block/_groups`, imported by their underscore-private names by 53 modules and the audit, are `harness/curated.load_base/load_block/load_groups` (bodies unchanged; rewritten with the AST so strings and comments were never touched, only the names each module actually imports, since `mappability_stratum` has an unrelated `_groups` of its own; the audit's `HOOKS` entries renamed). Five identical copies of the z-score are `harness/metrics.zscore` (the sixth, in `blend_with_hal`, has no epsilon and could change bytes, so it stays). `_append` was not extracted: it writes to a module-level global path. **The audit's fifteen copies of its standalone `__main__` driver** (they differed only in print width and wording) are `paper/standalone.run_alone`; the real audit always used the one `chk` of `verify_numbers`. The docstrings of five report-check modules that described their scope by line numbers of the report (which drift) now name sections.

**Not done, and why.** (1) *The cluster merges of section 41, item 1.* Reading two of the "arm table" modules (`no_information`, `curated_joint`) showed the earlier estimate was optimistic: they share about 15 lines of boilerplate and differ in result-file schema, in the checkpoint tag that `cross_validate` resumes from (an interface that must never be renamed) and in how the columns are built, so merging them would bundle rather than remove duplicates; a shared `run_arms` helper in `harness/run_ablation` is the better fix, and the clusters with a real duplicated pipeline (the five `strand_*` modules, the cost benches, the comparisons with crisprHAL 2) need a reproduction case each before they can be merged safely. The estimate of roughly 40 removable modules should be read as an upper bound. (2) *Regrouping the audit modules by report section.* Renaming `report_checks_R1`..`R8` and `paper_numbers_A`..`D` means rewriting 286 hand-written lines in four documents that cite them by name (and 256 generated index entries); the docstrings were fixed instead. (3) *The idioms* (21 own bootstraps, 43 own fit loops): each bootstrap's random-draw order has to be preserved, and most of those modules have no reproduction case.

**Audit.** 3570 checks, 0 mismatches, output identical to before the changes of this section except one edited label.

## 43. The strand modules and the cost benchmarks merged, each with its verification, and a hazard the strand merge exposed (27 Nov; the user: "yes, do the strand and cost-bench merges")

**Strand: five modules into `compare/strand.py`** (`--parts build|families|families-within|recoverable|rousset|flip|within-cui|within-joint|within-rousset|cutting`). The five asked one question in pieces and repeated the loading of Cui's essential-gene frame seven times and the between/within-genes split twice; now each is defined once. All result files keep their names and are written under `results/` (the old modules wrote most of them to the main project's untracked `results/`; the tracked copies had been made by hand).
Verification had to be worked out part by part, because a first baseline of the *old* code showed that "rerun and compare bytes" was not available: (1) `families`, `families-within`, `recoverable` and `flip` resume from the fold checkpoints in the main project's `results/` and reproduce their stored tables (to 3e-14, 3e-14, exactly, exactly; the stored files were deleted from the scratch copy first so the run had to rewrite them); they are four new `reproduce` cases, which needed two additions to `reproduce.py`, a scratch copy of the whole project root (so the checkpoints can never be touched) and an explicit numeric tolerance for results that are re-summarised from stored folds and so agree to rounding, not to the byte (the stored November tables differ from a fresh summary in the 16th digit); byte-exact stays the default and the case `strand-flip` is byte-exact. (2) The within-gene routine cannot be resumed at all, which is the hazard below, so it was checked by an A/B test of the old and the new code on one real refit (Rousset coding-strand guides, two seeds, 100 bootstrap draws): identical per-seed and summary files; the decomposition is identical on random data. `rousset`, `within-*` and `cutting` therefore rest on that test and on logic that was moved, not changed; `cutting` (a refit of 30,000 guides, hours) was not run.
**The hazard.** `cross_validate(return_oof=True)` fills the out-of-fold predictions only for folds it computes in that call. Resuming from complete checkpoints gives NaN predictions, and the old `strand_within_gene`, `strand_strata --rousset` and `cut_within_gene` then wrote NaN rows over their good result files: a rerun of `strand_within_gene --cui` from the stored checkpoints did that in a scratch copy of the project. `strand.py` raises instead, naming the checkpoints to delete if a refit is wanted. One more false lead recorded: the code map credited the new module with 22 `folds_*` files because an error message contained a `folds_{tag}` template (the same kind of false match as the earlier Docker literal); rephrased.

**Cost: three modules into `cost/latency.py`** (`--parts model|featurise|e2e|locus|inference|hal-model|hal-e2e`), three generations of one measurement (FACER's scoring latency against crisprHAL 2's, one thread), each with its own `_time`, random-data model builder and crisprHAL side. Kept on purpose: the one-thread BLAS variables set before numpy loads (for every part but the single-fit `inference`, and whenever another module imports `_make_models`, which `cost_repeats` does and has always depended on through `e2e_bench`); the two TensorFlow parts run as a script under the other interpreter with only numpy, pandas and TensorFlow imported (the script-mode start was checked); `cost_repeats` imports `_make_models` from the new module. Timings cannot be reproduced to the byte, so there is no `reproduce` case; a `--quick` switch (one repeat, batches 1 and 100, narrower loci) was added and every non-TensorFlow part was run with it into a scratch folder: `featurise` 1 s, `model` 136 s, `e2e` 111 s, `inference` 18 s, `locus` 113 s, each writing exactly the stored file's columns and a subset of its row labels. The `hal-*` parts were not run (they need the TensorFlow interpreter); their code is the old code, moved.

**What this adds up to.** Eight modules became two (about 1,100 lines to about 850), `reproduce` has 16 cases, and the 25 Nov estimate of the strand and cost clusters (13 modules) holds; the estimate for the other clusters stays an upper bound (section 42). Not merged from this group: `cost.py`/`bench.py`, `cost_boostmec`/`cost_boostmec_shipped` and `model_size`/`complexity`, which measure different things.

## 44. The sealed-holdout trio and the shape trio merged (27 Nov; the user: "do the sealed-holdout and shape trio merges. perform all merges necessary. I will likely end up spending a lot of time looking through them in order to understand, so it would be good if they are cut down so that it's easier to fully comprehend, and also easier to explain")

**Sealed: three modules into `controls/sealed.py --parts holdout|gene|crossscreen`.** The three are one argument in three steps (is there adaptive overfitting; is that gap only the cost of unseen genes; does the gain survive a change of screen), and the module now reads in that order, with the question, the design and the result of each step in its docstring. What nine other modules imported from `sealed_holdout_gene` as `sg` (`_fold_ids`, `_fit_predict`, and a module-level `N_JOBS` five of them set) is now `harness/folds.py` (`fold_ids`, `fit_predict`, `N_JOBS`); the two copies of the fit step differed only in the thread count and are one (`n_jobs=None` keeps the library default `holdout` always used). All three result files are now read and written under `results/` (`sealed_holdout.csv` used to live in the main project's untracked folder and be read from there by the other two). The audit's two hooks (`_seal`, `SEAL_FRACTION`) point at the new module.
*Verified against history, not only against the old code:* one stored sealing draw (20261016) was recomputed with the new code in a scratch copy of the project and compared with the repository's stored rows. `holdout` (base-only arm): pool CV 0.5425550797 and sealed 0.5416284870, both identical to the stored values to ten digits; `gene` (base-only): gene-grouped CV 0.5390625549, identical; `crossscreen`: rho 0.5569566066 for base and 0.6724095205 with family A, identical. The helpers return identical folds and identical predictions to both old copies on random data. Not repeated: the full 15 draws and the tuned arm (about 7 minutes per sealing for the gene-grouped part alone). These parts append or replace rows rather than rewriting a file, so they cannot be `reproduce` cases.

**Shape: `shape_analyze` and `ridge_check` absorbed into `cohorts/shape_ablate.py`** (`--paired`, `--ridge [--ridge-arms ...]`, next to the existing `--stage N`). `--paired` reproduces `shape_ablation_paired.csv` byte for byte and is a new `reproduce` case (17 cases now). The ridge part could not be re-run: the geometry arrays it needs (`data/interim/post_freeze/shape/*.npy`, the Monte Carlo, MD and X-ray descriptors of the 33,567 guides) no longer exist in the project and take hours to rebuild, so it was checked at AST level instead: its body is identical to the old `ridge_check.run` apart from two imports moved inside the function and the new `--ridge-arms` filter, and the paired-summary helpers are identical to the old ones apart from renamed callees and the path constant. That is weaker than a recomputation and is recorded as such. A finding worth knowing before anyone tries to rerun Appendix B4: the shape ablation (`--stage N`) is likewise not re-runnable without rebuilding `shape_build`.

## 45. Twenty-one more modules merged into nine (28 Nov; the user: "perform all merges necessary")

Where the sealed and shape merges of section 44 had one verification story, these are eight merges with the same oracle: **run each part from nothing in a scratch copy of the project and compare with the tracked file** (`scratchpad/oracle.py`: a scratch project root with the results folder copied, the part's output deleted or the rows to refit
dropped, the part run, the output compared byte by byte, then numerically with timing columns ignored). When the old code could have been the one that did not reproduce, it was run first (human baseline, human twin check, to-ecoli, the panel's `folds`, `knobs`); in every case it reproduced the stored file, so the new code is held to the same bar.

| merge | into | what the reader gets |
|---|---|---|
| `human_baseline`, `human_twin_check`, `human_additivity_twin` | `compare/human_baseline.py --parts arms knobs additivity twin twin-additivity` | one story: the teammate's 0.5076 is a memorisation artefact (0.2515 with twin-grouped folds), and the "less additive in human" claim goes with it. Five copies of the fit loop became one `_fold` |
| `panel`, `panel_vs_hal`, `topk_panel`, `metrics_panel`, `blend_with_hal` | `compare/panel.py --parts folds splits raw topk seeds blend` | one table of the six panels with the file and metrics of each, and one `vs_crisprhal.hal_split` instead of four copies of "load crisprHAL 2's two test splits" |
| `sample_complexity`, `data_efficiency` | `compare/sample_complexity.py --model facer crisprhal tuned` | the data-efficiency curve of the tuned model next to the curve it is compared with |
| `eukaryote_rules`, `transfer_diagonal`, `transfer_to_ecoli` | `compare/eukaryote_rules.py --parts maps transfer diagonal to-ecoli` | the transfer matrix and its two missing pieces |
| `sealed_organism` | `controls/sealed.py --parts organism` | the fourth step of the sealing argument (a change of organism) |
| `curated_ceiling`, `ceiling_table` | `cohorts/ceiling.py --parts measured table` | Finding 6 in one file: the measured ceiling (0.946) and the arithmetic for any agreement and replicate count |
| `curated_joint`, `curated_ladder`, `curated_models` | `cohorts/curated_ablation.py --joint --ladder --model-classes` | the questions asked of the curated cohort in one place |
| `curation_check`, `curation_variance` | `cohorts/curation.py --parts check variance` | "does curation create the flank effect, and why did the gains rise" |
| `why_inflation`, `window_robustness`, `shiftnull`, `chi_sites` | `controls/family_a_controls.py --parts rows windows shift chi` | the four objections to family A's +0.164 and their tests |

**Verified, byte for byte:** 22 result files (listed in `REMOVED.md`), including `metrics_panel.csv` with FACER retrained on both of crisprHAL 2's splits and `metric_panel.csv` with LightGBM cross-validated twice. **Equal to rounding:** `human_baseline_knobs.csv`, `vs_crisprhal_wt.csv`, `vs_crisprhal_espcas9.csv`, `curated_models.csv` (relative difference 0; only a timing column or the last
printed digit differs, in the old code too) and `shift_null.csv` (6e-16). **Partly:** `human_additivity_twin.csv` (two folds refitted; summary and claim files byte-identical), `data_efficiency.csv` (six of 75 rows refitted, equal). **One bug of my own** was caught by the oracle on the first try: `curated_ablation --joint` read `OUT / "ablation_curated.csv"` where `OUT` was already that file.
New `reproduce` cases: `eukaryote-diagonal`, `ceiling`, `curation`, `curated-joint`, `curated-ladder`, `panel-saved-predictions`, `family-a-controls`; `human-additivity-twin` now calls the merged module. Not merged, on purpose: `mappability_stratum` (six modules import its helpers), the TensorFlow modules (`crisprhal_rerun`, `crisprhal_tune`, `crisprhal_wide_window_folds`, `cui_final_exam`,
`vs_crisprhal_wt_hal`, which run under another interpreter and cannot be tested here), the dCas9 group (`cui_screen`, `crispri_screens`, `strand`: large, and their data are partly downloads) and `interpret/` (24 modules, one analysis each).

## 46. The comparisons with crisprHAL 2 in one module (28 Nov)

`heldout_compare`, `clean_vs_hal` and `gene_grouped_vs_crisprhal` are conditions of `compare/vs_crisprhal.py` (`paired`, `confirm`, `gene-folds`, `gene-assemble`), so "FACER against crisprHAL 2" has seven conditions, one table at the top of one file and one result file each. Verified with the same oracle as section 45: all four result files byte-identical when
regenerated from nothing, including the retraining of the default and tuned models on five whole-gene folds. Not merged with them: `headtohead` (tuning imports it), `final_eval` and the `crisprhal_*` modules (TensorFlow interpreter), `transfer_vs_crisprhal`, `sample_complexity`'s crisprHAL arm (also TensorFlow).

## 47. The `interpret/` package from 24 modules to 12, and four more cohort modules folded in (28 Nov, night; the user: "continue with the small interpret modules. you have the rest of the night to consolidate the codebase as much as is necessary")

| merged | into | what the reader gets |
|---|---|---|
| `gate_test`, `signal_profile`, `gcstrata`, `asymmetry` | `interpret/flank_signal.py --parts profile gate gc-corr gc-ablation asym-audit asym-run` | the alternatives to "the flank effect is local composition" (the guide's own score, target GC, transcription) read from one signal |
| `hypotheses`, `novel_followups` | `interpret/mechanism.py --test ...` (twelve tests in three groups) | what the flank effect physically is, in one module |
| `importance_models`, `attribution`, `faithfulness` | `interpret/importance.py --parts agreement models attribution faithfulness` | Finding 5 in the order it was argued |
| `base_enrichment`, `portability`, `handnamed_split` | `interpret/representation.py --base-enrichment --portability --handnamed` | the reduced-representation ladder and its follow-ups |
| `redundancy`, `geom_importance`, `esp_replicate` | `cohorts/shape_ablate.py --redundancy --geom-importance --esp-replicate` | Appendix B4 in one module (they were built on its `Cohort`) |
| `txn_interactions` | `cohorts/curated_ablation.py --interactions` | the transcription family's interaction test beside the other questions of the curated cohort |
| `label_orientation` | `cohorts/curation.py --parts label` | which way the curated label runs, next to what curation does and does not change |
| `complexity` | `cost/model_size.py complexity` | the leaf count of the default model, measured two ways, in one place |
| `kingdom_transfer` | `compare/human_baseline.py --parts kingdom kingdom-bootstrap` | the cross-kingdom boundary claim next to the human settings it was re-run with |

**Same oracle as section 45** (scratch copy of the project, rerun, compare with the tracked file), now with two extra tools kept in the session scratchpad: `oracle.py --auto` (no file list: every file the command wrote is compared with its original) and `astcheck.py` (function-by-function AST equality of the old modules against the merged file under a rename map, for parts whose data are gone).
**Byte-identical to the stored file:** `signal_corr/decile/slope/target_gc`, `gate_test`, `gc_strata_corr_curated`, `asymmetry_strand_audit`, `label_orientation`, `complexity.json`, `base_enrichment`, `base_enrichment_published`, `handnamed_split`, `portability_audit`, `txn_interactions`, `kingdom_transfer`, `kingdom_transfer_boot`, `attribution_shap` and `attribution_summary_shap`, and the 17 `hypotheses_*` files, `mechanism_distance_profile`, `mechanism_position_base*` (3) and `mechanism_pairs_*` (2). **Equal to rounding:** `gc_strata_ablation` (1.2e-14), `asymmetry_expression` (4.2e-16), `portability` (3.9e-16), `model_size.csv` (every number identical; the row order follows the old code's append rule).
**Not reproducible even with the old code, so the check is "new equals old":** `importance_agreement.csv` and `importance_blocks.csv` (the stored files are from an older run, 4 and 56 rows; the old module now writes 6 and 84, and the merged one writes the same bytes as the old one) and `gc_strata_corr.csv` (the stored published-cohort file lacks the `cohort` column the code adds).
**AST only** (the data are gone, or a run takes hours; `--esp-replicate` was later also rerun in full, see the addendum): `redundancy` and `geom_importance` (the shape cache is empty), `importance --parts models faithfulness` (hours under load; the five `importance` functions differ from the four old modules only by the renames, the output folder and two removed self-imports), `mechanism --test asymmetry` (it has no stored result file to compare with; a rerun took hours and wrote one) and `mechanism --test resolution relative` (stored files exist, but the rerun had not finished after ten hours under load and was stopped; the bodies of both are AST-identical to the old `novel_followups`, as are `hypotheses` and the five original tests, apart from the `main` that dispatches them). `esp_replicate` is AST-identical and was being re-run from nothing when this section was written.
**One fix beyond the merge:** attribution used to write its SHAP files into the project's untracked `results/`; it writes into the tracked folder now.
New `reproduce` cases: `flank-signal`, `flank-signal-ablations`, `model-size-complexity`, `mechanism-local`, `mechanism-hypotheses`, `base-enrichment`, `importance-attribution`, `representation-portability`, `representation-handnamed`, and `curation` now includes `label`. The audit's source-reading checks follow the code (`report_checks_R1` reads the `portability` function out of `representation.py`; `paper_numbers_A` reads the prediction record from `mechanism.py`), `hooks.py` points at `flank_signal` and `importance`.
Left alone on purpose: `tuned_settings`, `compact_model`, `interp_extra`, `vs_crisprhal_interpret`, `hal_readout`, `redescription`, `flank_scale` (one analysis each, or imported as libraries); the BoostMEC cost modules (Docker and an external repository, timings); `paper/` (the audit's own structure, two documents, two families).

**Addendum to section 47 (same night).** `txn_interactions` (byte-identical from nothing), `esp_replicate` (AST-identical to the old module, and its from-scratch rerun, 7 arms on 59,489 guides with no fold checkpoints, 81 minutes each, gives the stored `esp_replicate.csv` byte for byte from the old module and from `shape_ablate.py --esp-replicate`) and `human_flank` (folded into `compare/human_shape.py --locate`; `decode` and `locate` are AST-identical apart from the folder constant; the cached `--locate` prints the stored audit, and `--stage 7 --twin` reproduces `human_shape_ablation_twin.csv` to 3e-14, the same as the old module did) were merged after the table above was written. New `reproduce` case `human-shape-twin` (it needed a new case option, `fresh=[...]`, because the module resumes from its own result file and would otherwise skip every arm; the suite is 37 cases, all passing). The package counts at the end of the night: 131 modules, down from 171 when the sealed and shape trios were merged (`compare` 40 to 23, `cohorts` 14 to 7, `controls` 13 to 10, `interpret` 24 to 11, `cost` 8 to 8, `paper` 24 to 24 untouched).

## 48. `floors` and `no_information` merged; BoostMEC, the TensorFlow side and the retraining modules merged after being run; one part dropped; three bugs found by running (28 Nov, evening; the user: "do the floors and no_information merges ... why can't you test them? ... just try to copy everything BoostMEC authors did")

**The user's three questions, answered by doing them.** (1) *Are the old, unreplicable and slow parts vital?* Checked against `results/INDEX.md` (role of each file the part writes) and the importers: every one writes files that the audit recomputes (*audited*) or that a document names (*cited*) or that carry a stated conclusion (*receipt*): `redundancy` and `geom_importance` of the shape cohort (receipt, audited), `importance --parts models faithfulness agreement` (audited, cited), `mechanism --test resolution relative` (audited, plus a figure), `sample_complexity --model tuned` (audited), `tuned_settings`, `compact_model` (audited), `gc_strata_corr.csv` (audited by six checks). Their code is not needed to *run* the audit, but it is the only record of how those numbers were made, which is the gap `controls/rederive.py` exists to close, so none is dropped. **One was**: `mechanism --test asymmetry` never wrote a file (no commit holds `mechanism_asymmetry.csv`), no document cites it, and the report's "side-symmetric to within 0.026" comes from the `distance` test. A scan for functions whose name appears nowhere in the code, scripts, notebooks or documents found none. (2) *BoostMEC:* it had already been replicated end to end on 24 Nov (the authors' repository at commit cdf190c, their Docker image run unmodified on the 33,567 guides, their model retrained as they trained it); what had not been done was running those modules again after any change, which is why they had been left unmerged. They are one module now and every part was rerun (below). (3) *Why could the untouched modules not be tested?* They could: `.venv-crisprhal` (TensorFlow 2.19, CPU) runs the shipped-weights arms in seconds and the BoostMEC image is on the machine. The earlier "cannot" was a decision not to try, and running them found three bugs (below).

**Merges.** `floors`, `no_information` into `controls/diagnose.py --what floors | no-information` (five questions now: redundancy, headroom, ceiling, floors, no-information; `--what all` runs all five); `boostmec_replica`, `cost_boostmec`, `cost_boostmec_shipped`, `rds_read` into `compare/boostmec.py <part>`; `final_eval`, `vs_crisprhal_wt_hal`, `transfer_vs_crisprhal` into `compare/vs_crisprhal.py` (conditions `final-facer`, `hal-espcas9`, `final-compare`, `hal-wt`, `transfer-prepare`, `transfer-tf`, `transfer-report`; the tuning modules are imported lazily so that the TensorFlow environment can import the module); `cui_final_exam` into `compare/cui_screen.py --final-exam`; `crisprhal_rerun`, `crisprhal_tune`, `crisprhal_wide_window_folds` into `compare/crisprhal_runs.py --run rerun | tune | width` (the three had paths from the old `src/sgrna/` layout and pointed at folders that do not exist here). 131 modules to 120 (`controls` 10 to 8, `cost` 8 to 5, `compare` 23 to 17; the other packages are unchanged, see `CODE_MAP.md`). Not merged, with the reason this time: `hal_readout` (a script that runs on import and changes directory for good; its seven caches took about two hours of CPU to make, and restructuring it for one module fewer is not worth an unverifiable edit), and the modules that are each one analysis with no pipeline in common (`tuned_settings`, `compact_model`, `interp_extra`, `vs_crisprhal_interpret`, `redescription`, `flank_scale`, `strand`, `transfer`, `cui_screen` apart from the above, `crispri_screens`, `mappability_stratum`, `equiv_check`, `fold_distance`, `selector_audit`, `rederive`, `topend`, `lit_followups`, `noshay_replicate`, `headtohead`, `family_a_by_organism`, the `paper/` audit modules).

**What was run, against the stored file, and what came of it** (scratch copy of the project, `scratchpad/oracle.py`, which now takes `--py` for the TensorFlow interpreter; every part from nothing unless stated):

| part | how it was run | against the stored file |
|---|---|---|
| `diagnose --what floors` | from nothing, old code and new | equal to 6.5e-15 (the old code does the same: the stored file is a re-summary) |
| `diagnose --what no-information` | from nothing (resumes from `folds_noinfo_*`) | byte-identical |
| `diagnose --what redundancy` | from nothing | byte-identical **after** `i_shape` and `j_periodicity` were added to the default family list: the old default gave 492 rows against the stored 668 (the stored file was written by this code with those two families), so an old rerun would have overwritten it with a shorter one |
| `diagnose --what ceiling` | from nothing | byte-identical |
| `diagnose --what headroom` | not rerun (a model fit, 606 KB file) | AST: only the output folder and the `mkdir` changed |
| `boostmec oracle`, `size`, `compare` | from nothing | byte-identical |
| `boostmec check` | the authors' image, fresh, 100 guides | all 15 non-timing rows equal (0.0) |
| `boostmec cohort` | the authors' image, fresh, all 33,567 guides | their features file and predictions byte-identical; rho of the released model on E. coli -0.066078 equal; 207.8 s against the stored 171.0 s (emulation, machine under load) |
| `boostmec released` | seed 41, 5 folds | rho, trees, leaves equal (0.0) (the `features_ms_per_guide` column is NaN now: the file it was copied from, `boostmec_zeroshot.csv`, no longer exists) |
| `boostmec search` | from nothing, 110 evaluations, 1,504 s | the whole trace (24 columns) and the three final rows equal (0.0); the held-out-gene predictions it writes (`conf_boostmec_searched_s*.npy`) byte-identical to the stored ones |
| `boostmec inspect, inference, fit, time, stages, rnafold` | smoke runs at reduced repeats while the machine was at load 30 | run and write; their numbers (5.2 ms against 3.07 per guide) are not measurements and were not kept; the stored timings are untouched. The `time` run reproduced "a batch of one fails as shipped" |
| `vs_crisprhal --condition hal-espcas9`, `hal-wt` | TensorFlow environment, from nothing | predictions byte-identical |
| `final-facer` | from nothing | predictions byte-identical; table equal but the seconds |
| `final-compare` | from nothing | table byte-identical |
| `espcas9`, `wt` | from nothing, the mixed ensemble included (506 s and 718 s) | every rho, difference and interval equal (0.0) |
| `transfer-prepare` | from nothing, a scratch data folder | the five work files byte-identical |
| `transfer-tf`, `transfer-report` | from nothing, twice | the WT weights on the eSpCas9 contexts agree to 1.6e-6 and the nuclease table is equal (0.0). **The 23-nt retraining does not reproduce the stored `euk_crisprhal.csv`**: two runs of the current code are identical to each other (0.0), and differ from the stored file by up to 0.022 per table (median rho of crisprHAL 2 -0.0216 against the stored -0.0148; FACER's -0.0408 equal). The stored file is dated 22:31 on 23 Nov, five minutes before the `ecoli_23.csv` it should have been trained on was last written, so it was most likely trained on an earlier version of that input. The stored file and the report are unchanged; the order of the two models does not change |
| `cui_screen --final-exam crisprhal, facer, compare` | from nothing | predictions byte-identical for both arms; table equal but the seconds; comparison byte-identical |
| `crisprhal_runs --run width --assemble` | from nothing | both outputs byte-identical |
| `crisprhal_runs --run width --fold 2 --arms core_23 --threads 3` | refit, TensorFlow environment (16.6 minutes under load, 3.3 stored) | rho 0.5517383226042889 and r2 0.3105490684405239: equal to the last digit |
| `crisprhal_runs --run rerun --arm their_split` | refit | rho 0.693990468603732 and r2 0.5108300783260032: equal to the last digit (42 minutes under load, 19 stored) |
| `crisprhal_runs --run tune --stage search --draws 1` | refit of draw 0 | rho 0.6924443804820535 and r2 0.508054721783689: equal to the last digit (39 minutes under load, 17 stored) |
| `curated_ablation --paper-folds` | the five folds of `b_energy`, seed 41, refit | every rho equal (0.0), after the repair below |

**Three bugs, found by running the parts that had not run since the consolidations of 27 and 28 Nov** (no audit check and no `reproduce` case reaches them): (1) the loader consolidation (a928a42) renamed `mappability_stratum._groups(protos)` to `load_groups(protos)` in two places; `load_groups` takes `(kind, protos)`, so `boostmec.released` and `curated_ablation --paper-folds` raised an error; (2) the merge of `heldout_compare` into `vs_crisprhal.py` left two functions called `paired`, the second hiding the bootstrap helper the `espcas9`, `wt` and `folds` conditions call; the helper is `paired_boot` now; (3) `redundancy` and the two `crisprhal_*` result paths pointed at folders that do not exist in this layout (the stored `redundancy.csv` could not have been regenerated by the old default). **A guard so that this class of bug cannot return unseen:** `paper/import_check.py` now also runs three stdlib static scans (names bound nowhere, calls whose arguments do not fit the callee in the same or an imported module, functions defined twice) and the audit checks them (3 new checks, 3,573 in all, 0 mismatches). The undefined-name scan found the first bug, and the signature scan the second place it occurred, in seconds; the duplicate-definition scan was written after the second bug had been found by reading and would have found it.

**Also changed.** `cost_repeats.RESULTS` follows `EXT_OUT` as `model_size` does (a scratch run of the timing parts would otherwise have overwritten the tracked timings); `inspect` leaves the stored image record alone when the digest is the same (Docker 29 reports the unpacked 4.13 GB for the image, the record holds the 1.2 GB the report quotes). New `reproduce` cases: `diagnose-floors`, `diagnose-no-information`, `diagnose-redundancy-ceiling`, `boostmec-oracle`, `boostmec-size`, `boostmec-compare`, `vs-crisprhal-final-compare`, `vs-crisprhal-transfer-report`, `cui-final-exam-compare`, `crisprhal-width-assemble`.

**Reading the TensorFlow results.** Full 48-epoch fits of crisprHAL 2 on this CPU are bit-reproducible (the `their_split` fit, the tuning draw and the 23 nt width arm equal their stored rows to the last digit, and two runs of `transfer-tf` equal each other), so a stored crisprHAL 2 number that a rerun does not reproduce means a different input, not noise. That is the one open point of this section: `euk_crisprhal.csv` (the 23-nt model on the eleven eukaryotic tables) came from an earlier version of `ecoli_23.csv`, and the median in the report (-0.015 for crisprHAL 2 against -0.041 for FACER's base) is -0.022 when recomputed from the present inputs. It is the user's call whether the stored file, and the sentence of the report that quotes it, are kept or replaced; nothing was changed. **Resolved on 29 Nov (section 49): the user chose to replace it; the stored file, `transfer_vs_crisprhal_kingdom.csv`, the figure and the report sentence now carry the rerun.**


## 49. The crisprHAL 2 cross-kingdom file replaced by its rerun; every module header documents its flags; `PAPER_FLOW.md` deleted, `CODE_OVERVIEW.md` merged into `CODE_MAP.md`, the README rewritten as a step-by-step guide (29 Nov; the user: "replace the euk_crisprhal.csv with the rerun and update the report. also, try to write a bit of documentation for all code blocks--maybe a list of flags and what they do at the start of each file or something", then "delete paper_flow. merge code_map and code_overview. also, change the readme to be like, proper documentation for a step-by-step guide on how to run the model", then "update the merged file too")

**`euk_crisprhal.csv` replaced.** `data/interim/post_freeze/transfer_vs_crisprhal/euk_crisprhal.csv` (outside the repository; the 23-nt crisprHAL 2 scored on the eleven eukaryotic tables) is now the file written by `vs_crisprhal --condition transfer-tf` from the present inputs (`ecoli_23.csv`, `euk_23.csv`, `esp_contexts.csv`, all byte-equal to the ones the rerun read; two independent runs equal each other to the last digit). `--condition transfer-report` then rewrote `transfer_vs_crisprhal_kingdom.csv` (only the two crisprHAL columns changed: `crisprhal_core23` by up to 0.0225, `crisprhal_retained` by up to 0.0435; the nuclease file is byte-equal) and <!-- docrefs:ignore:begin -->`./run_ext.sh sgrna.paper.figures_paper --fig transfer`<!-- docrefs:ignore:end --> redrew `p_fig3_transfer` (that module was merged into `sgrna.paper.figures` on 9 December and the figure renamed `extra_transfer`; section 83) (panel b; the squares moved by at most 0.02).

| number quoted | before | after |
|---|---|---|
| median rho of crisprHAL 2 (23 nt) on the eleven eukaryotic datasets | -0.0148 (-0.015) | -0.0216 (-0.022) |
| datasets with a positive rho | 5 of 11 | 4 of 11 (Wang 2015 moves from +0.002 to -0.0005) |
| largest rho | +0.137 | +0.138 |
| FACER's 20-mer features, same datasets | -0.0408, 2 of 11, +0.108 | unchanged |
| crisprHAL 2 above FACER on a dataset | 11 of 11 | 11 of 11 |

The reading does not change: nothing transfers across kingdom for either model and crisprHAL 2's architecture is the less negative of the two on every dataset. Updated: `PROGRESS_REPORT.md` (the cross-kingdom bullet), `results/RESULTS.md` (the summary table), the three checks in `paper/paper_numbers_D.py`, `results/INDEX.md` (regenerated). Not touched: the Google Doc (the tabs are the teammate's; a search of its text as read on 24 Nov found neither -0.015, 0.137 nor "23 nt", so it did not quote this median then; it was not read again). The old file is not kept in the repository because it lives under `data/`; its eleven values are the `crisprhal_core23` column of `transfer_vs_crisprhal_kingdom.csv` at fork commit 4b42267.

**Header documentation.** Every module under `sgrna/` (120 of them) now ends its docstring with `Run:` (the command lines), `Flags:` (every option, positional argument and environment variable, with what it changes and its default; parts, conditions and
arms one per line with the file each writes), `Reads:` and `Writes:`, or `Library:` and `Provides:` for a module that is only imported. Five delegated passes wrote them, one per group of packages, each reading the code that uses every flag; I
checked them mechanically: only module docstrings changed (the syntax tree without docstrings equals the one at the previous commit for every file, and the first paragraph, which is the module's line in `CODE_MAP.md`, is unchanged), the 74 flags that have
a non-trivial default all state it in their entry, `doc_refs` finds no stale pointer. **The audit now keeps it true**: `import_check.static_scan` has a fourth scan, `undocumented`, which fails (check 22.4 of `verify_numbers`) when an `add_argument` option or positional,
an environment variable read, or the run line of a runnable module is not named in the docstring. 140 gaps when it was added, 0 after the passes. Where the old header contradicted the code the agents corrected it and said so in their reports (examples:
`rederive`'s "everything cheap" runs eleven re-derivations of which six fit models; `strand`'s "reruns in seconds" is false for five parts whose checkpoints hold no out-of-fold predictions; `mechanism` has eleven tests, not twelve;
`mix_ecoli`'s draw counts were 14, 4, 4 and are 30, 3, 8; `vs_crisprhal_interpret` named a `--step` that argparse rejects).

**Things the headers made visible, not changed** (they are written as the code behaves): many modules write to `config.RESULTS`, the project's `results/`, not to the fork's `Runjia/results` that `run_ext.sh` sets (`headtohead`, `transfer`, `cui_screen`, `crispri_screens`,
`noshay_replicate`, `sample_complexity`, `tune`, `xgb_knobs`, `interp_extra`, `redescription`, every `folds_*.csv` checkpoint, and the `preds_*` files of the crisprHAL 2 modules); `run_ablation --force` does not refit folds already in `folds_<tag>.csv`;
`crispri_screens --family-a` overwrites its result file for each screen, so the default (Rousset, Wang) leaves only Wang's rows, which is what the stored file holds; `headtohead` resumes on arm, seed and fold only, so a second `--model` on a finished arm is skipped;
`selector_audit.redundancy()` is defined after the `__main__` guard and cannot be reached from the command line; `tuned_ablation --arms` with fewer than the four arms of the design fits and then fails in the summary; `build/make_diagnostic_blocks.py` prints a
`run_ablation --families z_abundance_all` command that argparse rejects; the docstring of `notebook.interpretability()` names a result file the function does not write.

**Documents.** `PAPER_FLOW.md` deleted and `CODE_OVERVIEW.md` merged into `CODE_MAP.md` (`REMOVED.md`, section 29 November): the hand-written part of `CODE_MAP.md` is now the project in a paragraph, the terms, the pipeline diagram, the layers, the ten blocks (module names corrected to the
merged ones), how to read a module, how to run one, and the settings and caveats for anyone changing code that were in the README; the generated tables are unchanged. The audit check that every number of the overview appears in the project's documents reads that
hand-written part. `README.md` is rewritten as a step-by-step guide (design a guide, the family A table, rebuild the features and models from the raw data, reproduce the headline numbers, the comparisons, the checks, troubleshooting); `requirements.txt` and
`requirements-crisprhal.txt` pin the two environments.

**Running the guide from nothing** (a clean export of the tracked files, an empty `data/interim/`, symbolic links to the three raw inputs; each output compared with the stored file):

| step | command | time | result |
|---|---|---|---|
| 3.2 | `build.build_guide_index` | 20 s | `guide_index.csv`, `qct_lookup_tables.json`, `qct_columns.csv`: same bytes |
| 3.3 | `build.decode_v_columns` | 4 s | `v_column_mapping.json`: same bytes |
| 3.4 | `build.curated_matrix` | 1 s | `expanded_X.npy`, `expanded_meta.json`: same bytes (the curated guide index: see below) |
| 3.5 | `build.build_features --cohort curated --families a_flank` | 5 s | `a_flank_curated.csv`: every value equal (max difference 0.0; the text differs in float formatting) |
| 3.6 | `design.train_model` | 29 s + 17 s | `models/facer_{tuned,default}.{ubj,json}`: same bytes, so the shipped models are exactly what the command makes |
| 3.7 | `design.check_design` | a few seconds | 600 of 600 guides identical, maximum difference 0.0; `design_check.csv` equals the stored file |
| 4.1 | `build.build_matrix --cache`, `harness.run_ablation --baseline-only` | 1 min, 2.5 min | cache: same bytes; R² 0.2934, rho 0.5272 (stored baseline 0.2937, 0.5273) |
| 4.2 | `cohorts.tuned_ablation --design family_a --seeds 41 --folds 1` | 3 min | all 8 rows equal the stored rows (maximum difference 0.0) |
| 1, 2 | `design.design_guide`, `design.family_a_table` from a clean export with no `RSI09_ROOT` | under 1 s | work; `design_guide` leaves an empty `.facer_root/` (ignored by git) |

**Two defects of the from-nothing path, found by running it.** (1) No module wrote `data/interim/curated_guide_index.csv`, which every curated-cohort step reads; `build_features` named the missing file and said to build it "from `curated_matrix.load_crisprhal()` and
`genome.locate()`", which no command did. `curated_matrix` now builds it when it is missing (the same calls `build_guide_index` uses for the published guides); rebuilt from nothing, every column equals the stored file when read back (largest difference in `score` 0.0); only the text of 57 of the 33,567
scores differs, in the last printed digit (the stored text has 16 significant digits, the new 17). (2) `features/i_shape.py` looked for its scales table at `<repository root>/data/reference/`, a folder that exists in the author's working copy (a link to the project's `data/`) and not in a clone, so a
clone could not import it, and `build_features` imports every family; it now reads `data/reference/` of the project, as `j_periodicity` does, and falls back to the copy that ships beside the module (byte-equal to the project's).

**An accident, and what was checked.** One of the delegated passes ran `./run_ext.sh sgrna.build.make_diagnostic_blocks --help` to confirm a flag list. The module had no argument parser, so `main()` ran and rewrote five files in the real `data/interim/features/`
(`z_signal_only`, `z_control_only`, `z_abundance_all`, `z_sc_enrichment`, `z_dosage`, at 12:29 on 29 Nov); their previous bytes are gone and there was no backup. What is known: each is a pure function of `d_supercoiling.csv` (last written 12 Sep) and `guide_index.csv` (byte-equal
to a rebuild from nothing, step 3.2 above); the functions that build them (`BLOCKS`, `build_dosage`, `build_all`) are syntax-tree identical between the first commit that held them (3 Oct) and now; their widths (4, 4, 16, 10, 4 columns) equal the widths recorded in
`dissection_supercoiling.csv`; and nothing audited reads them (the audit reads `dissection_supercoiling.csv`, which `controls/rederive.py` re-derives from `d_supercoiling.csv` directly, not through these files). As a test of their effect I re-ran the dissection with the
regenerated blocks in a scratch project (`run_ablation`, `bin100k` blocks, seeds 41 to 43, five folds): R² 0.3048, 0.3028, 0.3014, 0.2955 and 0.3405 for the five arms against 0.3051, 0.3034, 0.3015, 0.2964 and 0.3377 stored (baseline 0.2922 against 0.2924), and rho within 0.002 of the stored
(baseline 0.5291 against 0.5281, so the same size as the drift of the baseline alone). That is agreement in size and order, not equality: the stored run's fold assignment evidently differs in detail from the current code's, so it cannot show that the regenerated files are
byte-equal to the lost ones. **The consequence is nil for the report** (no stored number depends on those files) **and unproven for the files themselves**; they are regenerable at any time with the same command. The cause was a probe, not the module: five modules took any
argument as "run" (`make_diagnostic_blocks`, `check_design`, `check_family_a_table`, `design_benchmark`, and `cost/model_size`, which ran its default part for an unknown word; `cost/cost_repeats` already printed its header); the first four now parse their (empty) argument list, so `--help` prints the first
line of the header and any other argument is an error, and `model_size` prints its header for an unknown word. Tested: `--help` on each, in a scratch project, writes nothing.


**The retention table at every decade from 1 bp to 1 Mb (user: "help fill in the retention table at offsets of 1b, 10b, etc. up to 1mb. it will be plotted logarithmically").** The `displacement` arms of `flank_scale` already held 100 bp to 1 Mb, but they read the family A row of the guide *nearest* to the offset, and
at 1 and 10 bp that is the guide itself for 97% and 83% of the guides (the median gap between neighbouring guides is 72 bp), so those two offsets could not be filled that way, and 100 bp is only approximate (median actual distance of the guide picked: 90 bp). The new part `reach` of `flank_scale` cuts the flank
from the genome at the exact offset instead: every guide is moved by S bp along the plus strand (circular), keeps its strand, and its protospacer, PAM and 1,000 nt of flank on each side are read at the new place and featurised by `a_flank_fast`; the same code at S = 0 equals the stored family A (to float32). Same model,
folds and column selection as `displacement`; three seeds, 15 folds. `retention()` writes `results/flank_reach_retention.csv` (offset, method, gain, aligned gain on the same folds, retention, an interval from resampling the folds); `fig_retention` draws it on a logarithmic axis (`results/figures/p_fig_retention`).

| offset | 1 bp | 10 bp | 100 bp | 1 kb | 10 kb | 100 kb | 1 Mb |
|---|---:|---:|---:|---:|---:|---:|---:|
| gain in rho over the 20-mer | +0.141 | +0.128 | +0.107 | +0.050 | +0.0001 | +0.0001 | -0.0012 |
| share of the aligned gain (+0.161) kept | 88% | 80% | 66% | 31% | 0% | 0% | -1% |
| nearest-guide arm, seed 41 only | not defined | not defined | 68% | 32% | 0% | 0% | -1% |

The two methods agree at 100 bp and 1 kb to within 2 points. The reading does not change: the gain needs the guide's own flank and halves between 100 bp and 1 kb. Two additions to what was known: moving the flank by a single base keeps 88% (the identity of the nearest bases and the short windows are lost, the 250 to 1,000 nt windows are not), and 10 bp keeps 80%.
Checks: one arm (10 bp, seed 41) re-fitted from nothing in a scratch copy equals the stored folds exactly (maximum difference 0.0), the retention table is reproduced to 2e-16, and `paper_numbers_D` has eight new checks ([D6 reach]). The intervals resample folds only, three seeds of the same genes, so they understate the uncertainty; the aligned gain they divide by is the mean over the same folds. Not added to `reproduce.py`: one seed of the ladder is eight minutes of fits.

**Figure 1a now carries the ladder (user: "add it to the figure 1 plot ... just the blue line is enough").** `figures_paper.fig_reach` panel a draws the exact-offset arms of part `reach` (seed 41, five folds, error bars sd over folds, so the points are like for like with panel b) at 1 bp, 10 bp, 100 bp, 1 kb, 10 kb, 100 kb and 1 Mb on the logarithmic axis, the aligned family at the left, and a second axis on the right giving the same gain as a
share of the aligned gain (the retention). The nearest-guide arms (`displacement`, 300 bp and 3 kb among them) are no longer drawn; they remain in `flank_scale.csv`, in `flank_reach_retention.csv` and in `p_fig_retention`. **The Doc's Figure 1 caption (tab "Paper (point form)", one replacement of the (a) clause, the rest of the paragraph and its 10 pt formatting unchanged, no other paragraph of any tab changed; the same words in `PROGRESS_REPORT.md` Appendix E) was updated at the user's word. The image embedded above the caption in the Doc is still the old Figure 1 and has to be replaced by hand with `results/figures/p_fig1_reach.png` (the API cannot insert a local file), and the sentence that quotes 68%, 57%, 32% and 6% (Appendix E, `Reading the flank features from the guide nearest to an offset ...`) described the nearest-guide arms; **it was then updated at the user's word (three phrases replaced in the same tab, one paragraph changed, nothing else), first to the seed-41 values the figure plots and then, at the user's word, to the 15 folds: it now reads 1 bp, 10 bp, 100 bp and 1 kb away, seeds 41 to 43 on 15 folds, 88%, 80%, 66% and 31% kept, and gains +0.0001, +0.0001 and -0.0012 at 10 kb, 100 kb and 1 Mb. At the user's word panel a of Figure 1 was then redrawn on the same 15 folds (seeds 41 to 43; error bars sd over those folds; the right axis is the gain over the aligned gain of the same 15 folds, +0.1608), so the figure, the sentence and `flank_reach_retention.csv` agree; panel b stays seed 41 on five folds, and the Doc's caption now says so for each panel ("(a) ... (seeds 41 to 43, 15 folds)", "(b) Gain (seed 41, five folds)"; one paragraph changed, 10 pt kept; the same words in Appendix E). `paper_numbers_D` checks the sentence and the plotted points from `flank_reach_retention.csv` ([D6 reach, text]); the seven seed-41 checks added for the earlier version of the panel were removed.** The points of the figure are seed 41 on five folds: 87.5%, 80.0%, 66.7% and 30.7% of the aligned gain kept at 1 bp, 10 bp, 100 bp and 1 kb, and 0.6%, 0.7% and -0.4% at 10 kb, 100 kb and 1 Mb; the table on 15 folds (88%, 80%, 66%, 31%, 0%, 0%, -1%) is in `flank_reach_retention.csv`. Also on 29 Nov, at the user's word, the orphaned Python process 94665 (19 days old, parent 1, not from this session) was killed.

## 50. The report no longer mentions or mirrors the paper (30 Nov; the user: "take out all mentions of the paper from Progress_report.md. the .md is supposed to be for reference while writing the paper, it shouldn't updaet with the paper's writing")

**Seven phrases in the body of `PROGRESS_REPORT.md`** that named the paper were reworded: "in the order of the paper" (Summary) and "the paper's Appendix A2" (Summary, claim 4) dropped; "on the paper's folds" (Summary twice) became "on these whole-gene folds" and "on the whole-gene folds of the one protocol"; "the paper's design" (Finding 5, the faithfulness test) became "the one protocol"; "locus mode, not in the paper" (Part 5 cost table) became "locus mode"; "so a paper quoting only the Noshay margin" became "so quoting only the Noshay margin"; and "The paper this work supports is about ..." (What is new) became "This work is about ...". No number changed. What is left that contains the word is other people's papers (Noshay et al., crisprHAL 2, Orro et al., Guo et al.) and the package name `sgrna/paper/` in file paths, which is the code directory and was not renamed.

**Appendix E deleted** (159 lines, the last section of the report: "The paper's Results, Discussion and appendices, bullet by bullet", regenerated from the Doc text of 25 November and patched by hand since, most recently for the Figure 1 caption and the retention bullet, section 49). By the user's choice among two options (delete; or keep the content and drop the framing). 111 numeric tokens on 35 lines of it appear nowhere else in the report (the metric table A2, cost timings, BoostMEC retraining details, strata and gene counts); they remain in the files of `results/` and the audit's `paper_numbers_*` checks still recompute them, but they are no longer stated in the report. Restore: `git show 1cef59f:Runjia/PROGRESS_REPORT.md`. Nothing in the code read Appendix E; `CODE_MAP.md` and `results/INDEX.md` list report sections, so both were regenerated. The Doc is untouched. A correction to section 49: its last sentence says the points of Figure 1 are seed 41 on five folds; that was true before the last redraw, panel a is now the 15 folds (seeds 41 to 43) and only panel b is seed 41.

**Requirements files removed; the README installs by itself (30 Nov; the user: "take out all the random requirement txt files, that's not what i meant. i meant that you should update readme to be a step-by-step guide on how someone would install and run the model by themselves").** `requirements.txt` and `requirements-crisprhal.txt` (added 29 Nov, section 49) and `requirements-design.txt` (27 Nov, with the design tool) are deleted. `README.md` Part 0 is now numbered steps 0.1 to 0.6 with the `pip install` commands and their versions written in it: clone, make `.venv`, install the five packages the design tool and the family A table need (numpy, pandas, scipy, scikit-learn, xgboost), fetch a genome, run Part 1 (the first command), then, for Parts 3 to 6, the other eight packages; Part 5 now holds the TensorFlow environment's own `pip install` and says which modules use it (the list that was the header of `requirements-crisprhal.txt`). Checked without installing anything: the versions written equal those installed in `.venv` and `.venv-crisprhal` (`pip list`); an AST scan of every import under `sgrna/` finds no third-party package outside those lists except Colab's `IPython` and `google` (`harness/notebook.py`) and crisprHAL's own `models` and `processing`; and, from a clean export of the tracked files with `RSI09_ROOT` unset, `sgrna.design.design_guide` gives the README's output (guide GGCAAAGGCATCGGCGTGAT, score -2.52) and `sgrna.design.family_a_table` writes its 114 x 355 locus table with every other third-party package made unimportable (numpy and pandas only for the table). Not checked: `pip install` itself (nothing was downloaded), the NCBI download command of step 0.4, any platform but macOS on Apple silicon.

## 51. The iRF of Noshay et al. run from their own code; our reimplementation of it removed (30 Nov; the user: "find noshay et al's original code and run it, our re-implementation may not be perfectly faithful", then "update the report with the original-code numbers. remove all mention of our re-implementation from the repo, it has been superseded by something closer to the original")

**Their code.** The Data Availability section of Noshay et al. (PMC10602897) names github.com/nosha003/sgRNA_iRF (the feature-matrix R script, the k-mer encoders and the iRF driver `iRF_LOOP_SetUp_CrossLayer.py`) and github.com/jailGroup/RangerBasediRF (the Ranger-based C++ iRF; 15 commits, the last on 14 Sep 2021). Both were cloned into `external_data/` (rows added to `external_data/README.md`) and read before anything was run. The driver's command is `ranger --treetype 3 --mtryType 1 --ntree 1000 --targetpartitionsize N --write --impmeasure 1 --useMPI 1 --numIterations N` for training and `--useMPI 0 --predict <forest>` for the test fold; its `--targetNodeSize` defaults to 5 and the example in `run_iRF.sh` uses 50; the paper's Methods give neither a node size nor an `mtry`. The iterations exist only in the `useMPI == 1` branch of `main.cpp`, which includes `mpi.h` unconditionally, and this machine had no MPI, cmake or R: at the user's choice (asked, three options) `brew install open-mpi` was run (Open MPI 5.0.11 with gcc 16.2.0, hwloc, isl, openssl@4, pmix and prrte; Homebrew's automatic cleanup then also removed superseded versions and download caches of unrelated packages) and the sources were compiled with `mpicxx`, which is what their CMakeLists.txt does (cmake was not needed).

**Results** (published matrix, 13,880 guides x 6,232 columns, five random folds of seed 41, 1,000 trees, 10 iterations, training-fold median imputation because Ranger cannot read missing values, Ranger seed 41 plus the fold). Node size 5: Pearson 0.4847, rho 0.4753, R2 0.2310. Node size 50: Pearson 0.4919, rho 0.4819, R2 0.2389, higher than node size 5 in all five folds and 3.2 times faster (their Table 1: Pearson 0.5019, R2 0.2491, on 40,468 guides). FACER's lead over their program is +0.1249 at node size 50 and +0.1315 at 5; the report quotes the first, the stronger iRF, and both. Their program is deterministic given its seed: the module's node-5 run equals an earlier scratch run in every fold (largest difference 0.0). Its `mtry` falls across the iterations (78 78 71 41 25 19 16 15 15 14 at node size 5, fold 1; 78 78 67 40 23 17 15 15 14 14 at 50). All ten training runs exit with code 134 (signal 6, inside `MPI_Finalize`) after the forest and importances are written; the exit code is recorded and the fold accepted only if the log reached that point. Not checked: whether the abort has any effect beyond the exit code (the forests predict and no output is missing), any MPI but Open MPI 5, Linux.

**Our reimplementation removed.** The earlier arm of `noshay_replicate.py` (scikit-learn trees, candidates drawn once per tree, nodes grown until pure; five-fold Pearson 0.4881, rho 0.4785, R2 0.2345) had scored 0.0032 above their program at node size 5 and 0.0034 below it at node size 50 (rho; all five folds each way). Deleted: its code (`_grow`, `_irf_fit`, `_irf_predict`, `run`, `summary`, `--run` as a fit of it, `--jobs`), `results/noshay_replication.csv`, its two blocks of checks in `report_checks_CIT` and `report_checks_R6` (now reading `results/noshay_original.csv`: 9 and 11 checks), and its mentions in the report, `results/RESULTS.md` and the module docstring (including the `mtry` sweep, `irf_mtry_sweep.csv`, never tracked). The module keeps its name and now runs only their program (`--build`, `--run --node-size ...`). The report's lead over the iRF changes from +0.128 to +0.125 and the model-class share from +0.049 to +0.045; `results/RESULTS.md` had said FACER 0.6060 for that row and now says the audited 0.6068. Not removed: this log and `REMOVED.md` (history), and, outside this repository, the main project's own `results/noshay_replication.csv` and `src/sgrna/noshay_replicate.py`.

**Another session's files.** Two untracked files appeared in the fork at 15:14 and 15:19, an eSpCas9 tuning module with its launcher script (and, later, its log and stage-1 results), not made by this session. They were left alone and not committed; the generated tables (`CODE_MAP.md`, `results/INDEX.md`, `results/import_check.json`) and the audit of this change were produced on a scratch clone without them, with the shared repository's `Jacky/` files linked in so that the checks that read them ran.

## 52. The selector's own depth and tree count searched, and nothing beat the inherited pair (1 Dec; the user: "have we done any work on tuning the initial selector?", then "run the selector depth and trees grid ... search more finely, just in case")

**What had and had not been done.** The throw-away XGBoost that ranks the 6,517 columns (depth 4, 300 trees, learning rate 0.05, subsample and colsample 0.8) comes from the baseline script. Around it, the budget (300 columns against every column, 150 to 900 in the tuning search, up to 2,500 in its budget check), the library, the ranking rule (gain, SHAP, redundancy penalty, correlation and variance filters) and 100 trees against 300 had been audited. Its own depth and tree count never had.

**A rough grid first** (scratch script, depth 2, 4, 6, 8 by 100, 300, 1,000 trees, five folds of seed 41, the tuned winner d099x scored at its stored 4,000 trees): the baseline's 0.7233 was the top of a plateau (best cell +0.0008, noise floor +-0.0004), so the user asked for a finer search, run after the decision rule below was written into the module header.

**The module** `sgrna/tuning/selector_grid.py`, three steps as in `tune_ecoli`, all on the development genes: stage 1, 6 depths (2, 3, 4, 5, 6, 8) by 6 tree counts (100 to 2,000), five gene-grouped folds of seed 41, plus the baseline selector refitted with three other random seeds; stage 2, the three best cells and the baseline on seeds 42, 43 and 44 (15 paired folds); the CONFIRM genes only for a cell that passes the rule. **Rule, fixed before the first fit:** a mean gain of at least +0.002 rho and ahead in 12 of the 15 folds. The grid reproduces the stored stage-1 d099 score at fold 0 exactly (0.7227 at 2,000 trees) and the baseline's score on the CONFIRM genes (0.7215, the stored d099x figure).

**Result** (`results/selector_grid.csv`, `report_checks_R7`). Stage 1: gains from -0.0359 (depth 2, 100 trees, which gives 75 columns any gain for the 450 the model takes) to +0.0021 (depth 3, 1,000 trees, ahead in 5 of 5 folds); the noise floor is +-0.0004 with a per-fold spread of 0.0014 to 0.0022. Too weak a selector starves the budget (the loss shrinks as the number of columns with gain passes 450), too strong a one costs more (depth 8, 2,000 trees: -0.0140, 5,403 columns with gain). Stage 2: depth 3 with 1,000 trees falls from +0.0021 to **-0.0002** [-0.0014, +0.0009]; depth 2 with 2,000 trees -0.0003, depth 5 with 200 trees -0.0005; ahead in 7, 7 and 6 of 15 folds. No candidate, so the CONFIRM genes were not scored. The stage-1 winner is the usual winner's curse: +0.0021 is the best of 36 noisy cells.

**Limits.** The tuned model's own settings were chosen with the baseline selector, which favours it slightly; a selector tuned jointly with a retuned model was not tried. Learning rate, subsample, colsample and regularisation of the selector, and the 450-column budget, were not varied. The report's row "not searched on either cohort" became "searched afterwards on the development genes (36 settings)"; `PROGRESS_REPORT.md` (the limits table and the table of what was tried), `results/RESULTS.md` and `report_checks_R7` carry the numbers.

**The run.** About two hours on the laptop's ten cores; the session that started it ended after eight of the 39 stage-1 cells, and the module's resume (by stage, cell and seed) picked up from the file.

## 53. The redundancy pass (1 Dec; the user: "look through the repository again to see if it's possible to merge files together ... we don't want redundancy in the repo, especially when it's presented", then "merge the remaining code duplicates too")

**How it was found.** Two read-only agents surveyed `sgrna/` (AST hashes of every function body of eight lines or more: one identical pair; structural copies read by hand) and `colab/`, the scripts, `models/` and `results/` (md5 of all 452 files: no duplicates; no module whose result nothing cites). Each of their claims was checked against the code and the repository's own records before anything was changed; one (merging `cost.py` and `bench.py`) contradicted a recorded decision (section 48: "not merged") and was done because the user's second instruction asked for the remaining duplicates.

**Documents.** Top-level `README.md` rewritten as an install-and-run guide; `Runjia/README.md` is now the guide to reproducing the research (its Parts 0 to 4; old Parts 3 to 6 renumbered); `sgrna/README.md` and `results/README.md` deleted (their content was in `CODE_MAP.md`, `results/INDEX.md` and `README.md`); `results/RESULTS_archive_2026-10-10.md` deleted (2,145 lines; `REMOVED.md`); a citation of a figure that never existed removed from the report and `RESULTS.md`; two stale lines of `CODE_MAP.md` corrected. `colab/sample_complexity_crisprhal.py`, named by nothing, deleted. In `colab/crisprhal_tune_matched.py` the constructor banner of crisprHAL 2 ("INITIALIZATION OF MODELS", "<model> model loaded.", blank lines) is captured instead of printed (kept when it holds an error: the constructor reports its own exceptions only by printing), and the resume file goes to Drive so that a session ended by Colab's time limit loses nothing; a CPU smoke test on 400 guides showed the quiet output and the resume.

**Code merged, and how each was checked.**
- *Ten `main()` functions of `features/` removed* (`build_features --families <name>` is the same call plus the empty-block refusal; `j_periodicity` had already done it). Checked by `import_check` (131 modules, 0 headers missing a flag).
- *`cost/bench.py` merged into `cost/cost.py`* (`--what memory|netcost`): one preamble, runner, loader and column-reduction snippet. The children of both modules put `<project root>/src` first on their path, which has no `compare` package, so every case but "imports only" failed ("child produced no result"); they now put this package first. `--what flops` and `--what panel` write files byte for byte the stored `cost_flops.csv` and `cost_panel.csv`; one `memory` child (all columns, XGBoost selector) ran: peak 2.96 GB, rho 0.6939 (recorded 0.694).
- *`headtohead --index` and `--flank` removed*: the same two files are written by `build.curated_matrix` and `build_features --cohort curated --families a_flank`; the notebook steps call those.
- *Build core of `cui_screen.build` and `crispri_screens.build` shared* (`locate_unique`, `cut_and_featurise`): the rebuilt caches (`cui_crispri`, `Rousset`) are byte for byte the stored `X.npy` and `meta.json`; for `Wang` only `meta.json` is stored, and it is identical.
- *`_final_append` shared* between `vs_crisprhal` and `cui_screen` (same function, other path).
- *`folds.run_arm` and `folds.append_arms`* replace `run_arm` and `append` of `shape_ablate` and `human_shape` and `_merge` of `human_baseline`: the `base` arm of the shape ablation re-fitted through the new function (15 folds, empty results folder) gives the stored row exactly, per-fold rho included.
- *`interp_extra.EDITS`, `prediction_lost`, `row_correlations`* shared with `vs_crisprhal_interpret`: equal to the old inline code on synthetic data (`np.array_equal`).
- *`ceiling.read_counts` and `log_ratio`* shared with `replicate_weight`; `ceiling.COUNTS` with `curation` and `mappability_stratum`: equal to the old expressions on the counts file.
- *`latency.e2e_runner` and `raw_times`* shared with `cost_repeats`: the same scores on 100 guides. Timings were not repeated.

**Not merged, with the reason.** `family_a_by_organism` into `transfer`, `shape_build` and `dnashape` into `geom`, `equiv_check` with `check_design`, `report_numbers` with `standalone`, `topend` into `panel` (its `topmetrics` and `panel.topk_metrics` write different columns and use a different k, and both files are audited): no duplicated code, only small separate analyses, and each merge would rename a command the README, the reproduce table or the audit uses. `cost_repeats` into `latency` as files: both pin the thread libraries at import time from `sys.argv`, which cannot be checked without repeating the timings. `hal_readout._edit`: a deliberate copy, the script runs in the TensorFlow environment without the package (its header says so). `essentiality_split` against `crispri_screens.family_a`, and `cui_screen.final_*` against `vs_crisprhal`: different subsets, arms and models, and the tags are the keys of the resumable fold files. Adopting `folds.rank_columns` and `fit_predict` at the 44 places that rank columns by hand, and the loader of the base matrix and family A at 46: each site differs in seeds, `n_jobs` or draw order, and most have no reproduce case, so a wrong adoption would move audited numbers without a check to catch it. The bootstrap-interval copies draw in different ways, so one function would move the fourth decimal of audited intervals.

**Another session's files** (`tune_espcas9.py`, `gene_grouped3.py`, `crisprhal_gene_grouped_3seeds.py`, `run_esp_tune.sh`, `tune_esp*` results) were left alone; the generated tables and the audit ran on a scratch clone without them.

**Addendum to section 53 (1 Dec, later; the user: "apply the banner fix to the other colab scripts", then "make the other fixes too ... point me to the line number where the loop over folds is written").** The constructor-banner capture is now in every Colab script that builds a crisprHAL 2 model (`crisprhal_gene_grouped`, `_wide_window`, `_tune_by_width`, `_retune_own_splits`, `cost_gpu`, as an inline copy because each file is pasted whole into one cell) and in the four modules that run it from the command line, which share `crisprhal_runs.build_hal` (`sample_complexity`, `vs_crisprhal`, `cost_repeats`, and `crisprhal_runs` itself); tested against the real constructor in `.venv-crisprhal` (quiet on success, the error text raised). The other session's untracked three-seed Colab script got the same inline copy and was left unstaged. `colab/crisprhal_tune_matched.py` gained `FOLDS` (default all five): a subset runs only those outer folds and writes its own resume file (`..._v2_folds3.csv`), because the Drive resume file introduced above would be overwritten, row by row, by a second session working on other folds (each session rewrites the whole file from its own memory); the files are concatenated afterwards. A CPU smoke test with `FOLDS = (2,)` ran only fold 2 and reproduced its numbers from the full smoke run.

## 54. SLICER renamed FACER (1 Dec; the user: "we've changed to FACER instead of SLICER, as the model isn't really that simple or that interpretable. do you think this change is justified? if so, update the repo to reflect it")

**Justified by the report's own results.** SLICER stood for Simple Lightweight Interpretable CRISPR Efficiency Ranker. *Simple*: the shipped tuned model is 4,000 trees of depth 5 on 450 of 6,517 columns (10.5 MB), the default 400 trees on 300 columns; "lightweight" is what the cost comparison supports and survives as *Cost-Efficient*. *Interpretable*: Part 5 found it faithful but not more interpretable than crisprHAL 2 (a tie or a split on stability, truth and compressibility), with per-column attributions that do not survive a refit (0.578 across seeds, 0.278 across halves) and a compact 104-column counterpart that costs 12% of ρ. What the work found is the flank (+0.161 ρ), which the new name states. "Slicer" is also the standard name of Argonaute's RNA-cleaving activity. The name FACER is the one the team's write-up already used; one web search found no CRISPR tool of that name (weak evidence, not a clearance).

**What was changed: a token swap, nothing else.** `SLICER`, `Slicer` and `slicer` became `FACER`, `Facer` and `facer` in the content of 99 tracked text files, and 29 files with the token in their names were renamed with `git mv` (the four files of `models/`, seven result files and eighteen cache files under `results/interp_hal_cache/`; `results/INDEX.md` and `CODE_MAP.md` were regenerated). Checked: swapping the three tokens back in every changed file reproduces its blob at the previous commit exactly (121 files, 0 differences; the 56 binary files are byte-identical), and the repository had no `facer` before. No number moved; the audit and `--reproduce` results are in the commit message. The Python class `Slicer` of `sgrna/design/design_guide.py` is `Facer`; the model files are `models/facer_tuned.ubj` and `models/facer_default.ubj`.

**Outside git (a checkout on another machine needs the same).** Code reads some git-ignored inputs by name, and `--reproduce` failed in three of its 47 cases until they were renamed: `results/preds_cui_slicer.csv` and `results/preds_final_espcas9_slicer.csv` of the project folder (renamed, content unchanged), and `data/interim/post_freeze/transfer_vs_crisprhal/esp_slicer.csv` and `euk_slicer.csv` (renamed, and the header's `slicer_*` column names swapped; the rows hold no token). `results/preds_facer_{tuned,untuned}_oof.csv` are regenerated by the first cases of `--reproduce` and were byte-identical to the old `preds_slicer_*` files. The audit alone passed without any of this, so run `--reproduce` after a rename.

**The public release, changed afterwards (1 Dec, later; the user: "change the public release too").** Only two things said SLICER: the release notes, and one sentence of the zip's `README.md` (line 5; the other six members have no token). The notes now say FACER with its expansion, and `family_A_v1.zip` was rebuilt with that one sentence changed (the other six members byte-identical, checked member by member) and uploaded over the old asset at the same name, so the link is unchanged: 44,796,547 bytes, SHA-256 d3ea4459... (it was 43,731,113 bytes, b9a1ef31...; the zip is recompressed, so the size differs). The notes carry the new hash. The staged copy in `release_staging/` still holds the old zip.

**Not changed.** `Jacky/` and `Joshua/` in the shared repository (teammates' own records), and the git history. The untracked files of the other session (`gene_grouped3.py`, `tune_espcas9.py`, `run_esp_tune.sh`) read `gene_grouped_slicer.csv`, so the same swap was applied to those three files to keep them runnable.

## 55. Does the reference build matter? FACER remade on NC_000913.3, as an audited module (2 Dec; the user: "if facer was re-made using NC_00913.3, would it be any different?", then "turn those scripts into an audited module ... it does not need to go into the report")

**Why it came up.** The Appendix said NC_000913.2 was used "for a fair comparison with Noshay et al.". The sources do not say that: Noshay et al. (paper and repository) name no build; Guo et al. 2018, the screen they used, names NC_000913.3; crisprHAL 2's released contexts are on .3 (2,500 of 2,500 sampled occur in .3, 2,498 in .2). The project uses .2 because the GapR-seq tracks and the Bikard screen's gene table do (`config.py`), and the Appendix note now says so (the Doc only; nothing in `PROGRESS_REPORT.md` changed).

**Answer: no measurable difference.** NC_000913.3 is 1,977 bp longer than .2, from a few dozen insertions. Located again on .3 beside their .2 position (the chromosome is circular, so contexts near the origin wrap), the +-1,000 nt flank is unchanged for 13,845 of 13,879 published guides and 33,498 of 33,567 curated guides (99.8%); the rest differ in flank only, and none lacks its protospacer and PAM. Family A rebuilt for the 69 curated guides that differ changes 1,013 of 24,012 cells (92 of 348 columns, almost all window means and GC fractions; 2 cells of the one-hot columns). The whole-gene cross-validation on identical folds (3 seeds x 5 folds, default model): 20-mer 0.5461, family A on .2 0.7074 (Table 3's value), family A on .3 0.7071; gain +0.1612 against +0.1609; paired difference -0.0003 [-0.0012, +0.0005], .3 ahead in 6 of 15 folds, per seed -0.0008, +0.0008, -0.0009 (seed noise); the predictions of the two arms rank-correlate 0.971 to 0.986 on the 69 guides.

**The module** `sgrna/controls/genome_build.py` (`--parts contexts` about a minute, `--parts cv` about ten minutes, resumable by seed, `--summarise-only`), five result files (`genome_build_contexts.csv`, `_family_a.csv`, `_cv.csv`, `_cv_seeds.csv`, `_cv_summary.csv`), 30 audit checks `[D28]` in `paper_numbers_D` (the audit now has 3,631 checks, 0 mismatches), two `--reproduce` cases (`genome-build-contexts`, `genome-build-summary`), and the generated `CODE_MAP.md` (121 modules) and `results/INDEX.md`. It replaces three scratch scripts. The NC_000913.3 sequence is PRECISE-1K's `external_data/precise1k/data/sequence_files/genome.fasta` (header NC_000913.3, 4,641,652 bp, the length NCBI gives in `reference_genome_versions.csv`): no download, but it is an input the module needs.

**A correction.** The first scratch count treated the chromosome as linear and called the 13 curated guides within 1 kb of the origin different (82 in all); the module treats it as circular: 69. The published count (34) did not change.

**Limits.** The tuned model was not run (it reads the same 69 rows). The folds were kept: a full remake on .3 coordinates would move 67 of the 3,364 curated guides outside genes into another 100 kb block, and `fold_ids` reshuffles every fold when a group label changes, so that would not be a paired comparison. The coordinate-based families (supercoiling, nucleoid, transcription) are not part of FACER and were not rebuilt on .3.

**Colab (the crisprHAL 2 matched search, patience 8; the user pasted the log).** Fold 5 stopped after nine draws with draw 0, the published configuration, still best (inner rho 0.6914; next 0.6869); folds 1 to 4 finished earlier with outer rho 0.6895, 0.7028, 0.7052 and 0.6969. The fold-5 final fit and the results file (`crisprhal_matched_folds_v2_folds5.csv`, on the user's Drive) are not in the repository yet, so `crisprhal_matched_folds.csv` and the report still hold the 16 October search (28 draws, 33 fits).

## 56. crisprHAL 2's matched search with patience 8 has finished (2 Dec; the user pasted the Colab log, then "fold 5 FINAL: outer rho 0.6983")

**What ran.** `colab/crisprhal_tune_matched.py` with the ceiling raised to 60 draws and patience to 8 (30 Nov), on a Colab T4, in two sessions: folds 1 to 4 (the session ran out of time during fold 5, and its resume file, which then lived in `/content`, was lost), then fold 5 alone with `FOLDS = (5,)`. Every fold stopped exactly eight draws after its best inner draw.

**Provenance, stated plainly.** The run's own csv exists only for fold 5 (on the user's Drive, not here). Folds 1 to 4 are known only from the pasted log, so `results/crisprhal_matched_search_v2_log.csv` is a **transcription of the log** (stage, fold, draw, inner or outer rho, minutes, and whether the draw is the published configuration), not a file the Colab wrote; the name says so. The audit checks `[D29]` compare the report's numbers with that transcription. If the Drive file for fold 5 arrives, its rows should replace the fold-5 rows here.

**Result.** 56 draws and 61 fits (five final refits), about 5.1 GPU hours (the 16 October search: 28 draws, 33 fits, about 3.0). The published configuration (draw 0) won the inner search in three folds (1, 4, 5); folds 2 and 3 chose draws 8 and 3. Outer rho of the refitted models: 0.6895, 0.7028, 0.7052, 0.6969, 0.6983, mean 0.6985, against 0.6971 for the published configuration on the same folds (+0.0014; per fold +0.0040, +0.0040, +0.0074, -0.0053, -0.0029) and 0.6987 for the 16 October search. The published configuration's own outer rho moves by about 0.003 between runs of the same fold (fold 4: 0.6993, 0.7022, 0.6969), so a gain of 0.0014 is inside run-to-run noise. FACER's tuned model is ahead of the searched crisprHAL 2 by +0.0227 and its default model by +0.0096, in all five folds each. So the longer search finds nothing that changes the comparison; Browne et al. tuned learning rate, batch size, epochs, input length and the read-count cutoff and left the architecture alone, and this search also varies the architecture and regularisation.

**Put into the report (3 Dec; the user: "update the report on github with new work on tuning crisprhal2").** `PROGRESS_REPORT.md` now describes all three searches in five places: headline claim 6, the Part 4 product-level-claim table row, "What the comparison claims", the Part 5 search-effort paragraph and the "Search effort in the head-to-head" section, which carries the full account (patience and ceiling, 56 draws as 9/17/12/9/9, 61 fits, 5.1 GPU hours, every fold stopping exactly eight draws after its best, the three folds the published configuration won, the per-fold gains and the run-to-run noise that makes +0.0014 a bound rather than an effect). The open method-level arm is restated rather than closed: 56 draws is about a ninth of the 627-draw equivalent, and the retune on crisprHAL 2's own splits (`colab/crisprhal_retune_own_splits.py`) is still not run. No number moved: all of them are the ones `[D29]` already asserts. `results/crisprhal_matched_folds.csv` and the Doc are untouched.

## 57. Family letters, citations and the as-shipped comparison in the Doc (3 Dec; the user: "do all the citations", "make D1 and D2 into D and E", then "don't push everything down, just have supercoiling as K", "add Jinek and Fernandes, skip Ham and Basu", "we can just compare as shipped")

**Letters.** The Doc's Appendix had lettered the duplex-thermodynamics family D1 and the supercoiling family D2. First pass (D, E for supercoiling, everything after moved down one letter) was applied and then reverted at the user's second message. Final: A flank, B energy, C folding, **D** duplex thermodynamics (`d_mechanics`, was D1), E nucleoid, F methylation, G transcription, H off-target, I shape, J periodicity, **K** supercoiling (`d_supercoiling`, was D2). In the Doc this is the Appendix (B.1 and B.4 to B.10, Table 2 and the Appendix C table, the "Baseline + ..." rows and the F.3 stack row of the new Appendices E and F, "B - K") and Table 3 of the paper; the Appendix's check was paragraph by paragraph (1,040 paragraphs, 0 differences from the planned token changes). In the repo only D1 and D2 changed: the docstrings of `features/d_mechanics.py` and `d_supercoiling.py`, the table in `features/__init__.py` (with a note on the old letters), the block labels of audit check `[D19]`, the package blurb of `code_map.py` ("A-K") and one hand-written line of `CODE_MAP.md`. Module, file and column names are untouched, so the supercoiling family is letter K but file `d_supercoiling`.

**Citations (paper tab, APA author-year; the paper's References now hold Browne, Chen, Fernandes, Guo, Jinek, NCBI, Noshay, UCSC hg38 and Zarate).** Models: XGBoost (Chen & Guestrin, 2016), the iRF of Noshay et al. (2023), crisprHAL 2 (Browne et al., 2026), BoostMEC (Zarate et al., 2022). Data: the Noshay matrix, the Guo et al. (2018) screen, the Browne et al. curated, eSpCas9 and TevSpCas9 data, the NCBI genome record and the UCSC hg38 entry (both already in the Appendix list). The five `[]` placeholders became citations: Cas9 cleavage (Jinek et al., 2012, a new source, approved), activity varies by guide (Guo et al., 2018; Browne et al., 2026), prediction before testing (Noshay et al., 2023; Browne et al., 2026), and two that followed named authors. ALDEx2 cites Fernandes et al. (2014) (approved). Ham et al. (2023) and Basu et al. (2018) were proposed and declined. The Appendix's reference list gained Browne et al. (2026).

**The comparison with crisprHAL 2 is as shipped.** The user first asked for all comparisons to use a further-tuned crisprHAL 2 and then withdrew it ("we can just compare as shipped": FACER as shipped, its settings tuned to a plateau by us, against crisprHAL 2 as shipped, tuned by its authors). The one sentence added for the further-tuned search was removed from the paper (it was on random-row folds, not Table 10's whole-gene folds). Table 10 still shows crisprHAL 2 retrained at its published configuration (0.693) on the whole-gene folds. Appendix D.2 said "Hyperparameters are tuned for these other runs as well", which was not true (the re-tune at each input width was never run, `colab/crisprhal_tune_by_width.py`); it now says crisprHAL 2 is used as shipped, that its authors tuned learning rate, batch size, epochs, input length and read-count cutoff by five-fold cross-validation (Browne et al., 2026), and that our nested search found 0.6985 against 0.6971 for the published configuration (section 56) and was not used further. The audit has no check for Doc text; the numbers are those of `[D29]`.

## 58. The eSpCas9 retune in the report, where its leakage is, the 20-mer's own search, and a tidy-up (3 Dec; the user: "add the espcas9 retune to the report too. this tuning seems far above the field ceiling, is there any leakage? also, is there anymore tuning left for slicer? do them if there are. ... tidy up the repo, making sure all files have been merged and minimise duplication and bloat")

**The retune is merged and audited.** The parallel session's nine finished files were added by name (`sgrna/tuning/tune_espcas9.py`, `sgrna/compare/gene_grouped3.py`, `colab/crisprhal_gene_grouped_3seeds.py`, `run_esp_tune.sh`, the four `results/tune_esp_*` files and `results/vs_crisprhal_espcas9_retuned.csv`) and written into Appendix B as its own subsection, with cross-references from claim 6 and from the "Matching: is the comparison fair?" paragraph. `paper_numbers_D.py` gained a 26-check `[D30]` block that recomputes every figure in it from the two CSVs, including the locus-grouped-against-random-row difference. Merging the two untracked modules also cleared the audit's one standing mismatch ("CODE_MAP.md: modules on disk that the map does not list = 2"): **3,670 checks, 0 mismatches**.

**"Far above the field ceiling" is a comparison with the wrong ceiling.** The ~0.7 figure is Haeussler et al.'s eukaryotic *single-replicate* reliability, quoted in Finding 6 as a field-wide reliability note, not as this label's limit. This label's own ceiling is 0.942 to 0.946 (replicate agreement 0.8097, Spearman-Brown 0.8948), and crisprHAL 2's *published* eSpCas9 score is 0.782, itself above 0.7. The eSpCas9 split also carries 47,591 training rows against the WT split's 26,830 and scores higher for both models (0.78 against 0.70). So 0.8124 is not anomalous for this screen.

**There is real leakage, and it is inherited, not introduced.** The tuning itself is clean: test protospacers are removed from the cohort with `np.setdiff1d`, DEV and CONFIRM are disjoint by 100-kb block with an assert, and the test file is read once at `--final`. The leakage is in **crisprHAL 2's own split**, which divides rows at random rather than by locus, and family A's +/-1,000 nt window exploits that far more than crisprHAL 2's 406 nt does. The same model reads **0.7923 on locus-disjoint blocks against 0.8124 on their test file**, so about 0.020 of the absolute figure is locus proximity - stated as indicative, since the two are different row sets of different size, not a paired decomposition. The inflation is asymmetric, so part of the +0.0303 margin is reach rather than tuning; two residuals no split removes are that 6,778 of their 11,898 test guides are curated WT cohort guides and that family A was designed on WT cutting data. Recorded readings: locus-clean **+0.0233** for what screen-specific tuning buys, as-shipped **+0.0286** for the product-level claim. Claim 6 is unchanged.

**One tuning arm was genuinely missing: the baseline's own search.** `tune_ecoli.py` had no 20-mer-only cohort, and the report itself said no 20-mer-only search had been run, so every flank gain - the headline +0.161 included - had been read with both arms at settings chosen *with* family A present. That makes part of the gain potentially a tuning artefact rather than information. `--cohort base` was added (a `BASE_PLAN` on plan 1's genes, the 6,169 base columns alone, same stage-1/stage-2/confirm procedure and the same CONFIRM genes), with the flag named in the docstring as the static scan requires.

**It ran, and the artefact is not there: the matched search widens the gain.** 40 draws plus the champion and depth-6 anchors, 21.5 minutes of stage 1, then stage 2 on the best three (3.3 min) and confirm on the same 1,204 sealed genes (8,943 guides, three seeds; 2.6 min) - 27 minutes in all, 21:03:04 to 21:30:27. The 20-mer's own winner **b024** (depth 8, lr 0.014, 2,000 trees, 1,200 selected columns) reaches **0.5669** against **0.5596** at the champion's settings: **+0.0073** [+0.0030, +0.0118]; the top-3 average 0.5700, +0.0105. The depth-6 anchor is *worse* than the champion on the base arm (0.5575, -0.0021). On the same genes the flank arm's own search is worth twice as much (0.7215 against 0.7073, +0.0143 [+0.0111, +0.0174]), so family A's increment **grows from +0.1477** (both arms at the champion's settings) **to +0.1547** (each at its own best), +0.1546 by the two searches' aggregates. The missing search was therefore worth about **+0.007 in the opposite direction** to the concern: the shared settings had been slightly *favourable* to the baseline, and the published gain is if anything understated. Two consequences in the report: the *Limits* paragraph of Part 4, which had said "a matched base-only search has not been run", now reports it; and the "+0.016 with family A against +0.003 without" asymmetry is about two to one with a matched search, not five to one. A second observation worth keeping: the baseline's own search asks for *more* capacity than the champion (depth 8 against 4, 2,000 trees against 400, 1,200 selected columns against 300; runner-up b006x takes 4,000 of the 6,169) and still finds only +0.007, which is the Part 4 argument in its own right - extra capacity is not what the base representation lacks. Audited as **`[D31]`** (19 checks, including the two cross-arm differences) with a reproduce case, `tune-confirm-base-cohort`.

**Tidy-up.** All ten untracked files were resolved: nine merged, and `results/tune_esp.log` gitignored instead (`results/*.log`, with a note that no `.log` has ever been tracked there and that the searches rewrite them on resume). Two dangling paths were found and fixed: `docs/FINDINGS_LOG.md` and `docs/qna_archive.md` live in `/Users/runjia/Claude/Projects/RSI09/docs/`, which is not a git repository, so both resolved to nothing in the fork and in shared; the report now says they are kept outside this repository. The static scan is clean on all four checks (0 names bound nowhere, 0 calls that do not fit, 0 defined twice, 0 undocumented flags) across the 123 modules of 12 packages that `code_map` reports (the package root and its 11 subpackages; `import_check.json` counts 134 files, `__init__` modules and the top-level scripts included, and skips `interpret/hal_readout.py`, which needs the TensorFlow venv). No `reproduce.py` case was added: that convention covers *merges*, where a case checks the merged module against the file it replaced, and nothing was merged this round - two modules were added. **Nothing was deleted.** The six `crisprhal_wide_window_f*.csv` fragments looked like bloat and are not: `results/INDEX.md` records them as *receipts*, their columns differ (`r2` against `fit_minutes`/`note`), and INDEX is generated under the rule that no two files have identical bytes. `baseline_ecoli_sgRNA_model_swappable.py` was likewise left alone - CODE_MAP's kept-items table already records it as the provenance of `N_FEATURES = 300` and the champion settings, a deletion that was proposed and rejected once before (section 41).

## 59. The crisprHAL 2 retune on its own splits: validated, costed and ready to run (3 Dec; the user: "run the crisprhal retune on their own splits and justify why", then "you can just write a script for this or edit and existing script to have this option. i can run it on colab later")

**Why this arm is worth a Colab session.** It is the one open arm that can change what claim 6 *means*. Claim 6 is a product-level statement - FACER as shipped against crisprHAL 2 as released, on their own splits - and the report already bounds the architecture question from our side: three nested searches of crisprHAL 2's own on *our* folds lifted it by at most +0.0014 (the largest, 56 draws in 5.1 GPU-hours, reached 0.6985 against the published 0.6971, inside its own run-to-run noise of about 0.003). What those searches cannot settle is the same question on *their* splits, which is where the +0.0226 and +0.0286 are measured; a lead of 0.023 is small enough that an untried configuration of their architecture could plausibly absorb it, and until that is tested the honest wording stays "as shipped". The WT arm is the stronger test and the cheaper one, so it goes first: its lead is the smaller of the two (+0.0226 against +0.0286) and its split has 26,994 training rows against 47,591, a 378 nt input against 406 and 48 default epochs against 74. The script's reading rule was fixed in advance, before any of it ran: a gain of at most about 0.005 over the published ensemble means the lead stands and holds against their architecture tuned; a gain that lands between means the lead narrows by that amount and should be quoted that way; a gain that reaches FACER's 0.7193 means the lead was a tuning-effort artefact and the result on their splits is parity.

**What was checked here, so that no GPU time is spent finding a bug.** The whole script was run locally in the TensorFlow environment (`.venv-crisprhal`, TF 2.19.1 / Keras 3.15.1) against the `external_data/crisprHAL` checkout, with `SMOKE=1`: all three stages completed - 3 draws, 6 stage-2 fits, 4 final fits, the summary JSON and the three prediction CSVs - so the search, the resume, the early-stopping callback, the batch-size fallback and the stage-3 bookkeeping all execute. Separately, **positive control 1 was run on the full test files and reproduces their published figures to four decimals: ρ 0.6945 on the 6,737 WT protospacers and 0.7821 on the 11,898 eSpCas9 ones** (`scratchpad` check, shipped `WT-SPCAS9.keras` and `ESPCAS9.keras`, the same dedupe-by-protospacer that `vs_crisprhal.py` uses). That is the control the script says must hold or the data handling is wrong, and it holds exactly.

**The GPU assert was wrong, and now there is a CPU route.** The assert claimed their GRU is "many times slower on CPU". Measured: **18.4 s an epoch** on an Apple M5 (10 cores, CPU-only TF - no Metal in that venv), so a 48-epoch WT fit takes **14.7 minutes** against the 5.5 minutes the script records for a Colab T4: **2.7x**, not "many times". `ALLOW_CPU=1` now allows a CPU run and the header carries the measured rate, which makes a whole WT run about a day, unattended and resumable, against 2-3 supervised Colab sessions. The flag is an environment variable in a `colab/` script, not an argparse flag in `sgrna/`, so the static scan's flag rule does not reach it (`import_check` walks `sgrna/` only); it is documented in the header anyway.

**Not run.** The user's instruction, after seeing the cost, was to leave the running to them ("i can run it on colab later"), so no search was launched. The report's two places that name the script now say "not run, but validated and ready", with the positive-control figures, rather than only "not run".

## 60. 0.7215 as the headline, and the whole-gene head-to-head on all three seeds (3 Dec; the user: "use 0.7215 as the headline everywhere", and "the 3 seeds run is in, in the results folder. update all relevant numbers with that")

**Why 0.7215 and not 0.7314.** The six FACER figures in circulation differ along four knobs - which screen, which guides, default against tuned, and where the model is scored - and only the last is about leakage. 0.7215 is the tuned model on the 1,204 CONFIRM genes: whole genes held out, and no search ever saw them, so it carries neither locus leakage nor selection leakage. 0.7314 is the same model scored on the gene-grouped folds its settings were chosen on; 0.7074 is the frozen champion under the one protocol, clean but untuned; 0.7172 and 0.8107 sit on crisprHAL 2's random-row splits. Switched in five places in `PROGRESS_REPORT.md` (claim 5, the Finding 6 ceiling paragraph, the ninth summary claim, the Part 5 comparison table row and the attainable-fraction consequence) and in the root `README.md`; the derived figures move with it - the gap to the ceiling is **0.2245** against 0.946 (0.2205 against 0.942) and the headline sits at **76.3% of attainable**, against 0.215 and 77.3% for the CV figure, all three now audited in `verify_numbers` block 19 from `tune_confirm.csv` rather than from a literal. Two audit labels that called 0.7314 "the headline rho" were reworded. **Not changed:** the protocol-matched comparisons (the human champion's 0.3377 against 0.7314 on the same fold scheme, the published-matrix contrast) - flipping one side of a matched pair would break the match - and `EXTENSION_LOG.md`, which is a record of what was done when. In the Doc the paper tab already headlined 0.7215 and the abstract quotes no absolute rho, so only the draft-material tab's "The best model reaches 0.7314 ... 77% of the ceiling" line needed flipping.

**The three-seed head-to-head.** `colab/crisprhal_gene_grouped_3seeds.py` ran in Colab (15 fits, about 80 minutes); the user saved the output to the project-root `results/`, from where it was copied to `results/crisprhal_gene_grouped_3seeds.csv` and assembled with `compare/gene_grouped3.py --run assemble`. **Its positive control holds:** seed 41 comes back at 0.7081, 0.6733, 0.6904, 0.7001, 0.6935 against the stored one-seed run's 0.7080, 0.6715, 0.6893, 0.6997, 0.6954 - a mean difference of **0.0003** and a largest per-fold difference of **0.0019**, inside GPU non-determinism. On all 15 folds: crisprHAL 2 at its published settings **0.6933** +- 0.0114, FACER default **0.7074** +- 0.0088 (lead **+0.0140** +- 0.0078, ahead in **15 of 15**), FACER tuned **0.7236** +- 0.0079 (lead **+0.0303** +- 0.0074, 15 of 15). Every arm moved by at most 0.0006 from its one-seed value, so the one-seed figures were already right; what changes is that the last number in the head-to-head that was *not* on the project's standard protocol now is. Audited as **`[D32]`** (15 checks, the positive control included); `[D22]`'s one-seed figures stay, now as this run's control. Claim 6 of the report carries the three-seed figures, and paper figure 5b (`p_fig5_ceiling`) was regenerated with **all four arms on 15 folds** - crisprHAL 2, BoostMEC (which already had three seeds), FACER default and tuned - instead of seed 41 alone.

**In the Doc.** Table 10's lead sentence had carried a **♄** because it said "five matched gene-grouped validation folds using the same seed", which was the one comparison off the standard protocol. That is what this run fixes, so the sentence now reads "15 matched gene-grouped validation folds (three seeds x five folds)" with the three means in the following sentence, and **the marker was removed** - the first ♄ retired rather than left for the team, because the thing it flagged was resolved rather than reworded. The paper tab is down to 11 markers.

## 61. `WORKFLOW.md`: the method as one document, and the selector's model class (6 Dec; the user: "describe in a very detailed manner the workflow that was used to build FACER, in its tuned and published form", then "tell me abit more about the training process - how it was design to minimise leakage, and a chronological order of how the model is trained once", then "write WORKFLOW.md. also, did we ever vary the model for the selector?")

**What was missing.** The four documents of this folder answer different questions - `PROGRESS_REPORT.md` what was found, `README.md` which command to run, `CODE_MAP.md` what each module is, this log how the work went - and none of them answers "how was the model built, and why is its evaluation arranged the way it is" in one place. A reader who wanted the method had to assemble it from the `tune_ecoli` docstring, the freeze section of Part 4, `grouped_folds`'s docstring and the `Run:` lines of five modules. `WORKFLOW.md` is that assembly: the three raw inputs, the twelve stages from reverse-engineering the published matrix to the shipped `.ubj` files, the eleven layers of the leakage design with the measurement that motivated each, what was held fixed and what was varied to check it, the order of operations inside one fit at three scales (one scored fold, the confirm fit, the shipped fit), and what the workflow refused to do.

**It quotes no number of its own,** which is the point of writing it this way. Two checks in `verify_numbers.py` enforce that: the cross-document rule that already governed `CODE_MAP.md`'s hand-written tour now covers `WORKFLOW.md` too (every decimal of two or more places and every comma-grouped integer must appear in `PROGRESS_REPORT.md`, `results/RESULTS.md`, `EXTENSION_LOG.md` or `README.md`; 70 tokens, all resolving), and the two configuration tables, which are the one thing in the document that no other document states in full, are parsed and compared setting by setting with `models/facer_tuned.json` and `models/facer_default.json` - the shipped artefacts' own metadata, to four decimal places. A table block marked `audited:config` is exempt from the first rule because the second is stronger. Audit **3,710 checks, 0 mismatches** (3,707 before: the token rule became two checks, one per document, and the two configuration checks are new).

**Did we ever vary the model for the selector?** Yes, along six axes, and the budget it feeds along two more; all of it is already stored, so nothing new was run. The library (LightGBM gain 0.7033 against XGBoost gain 0.7025, a tie at three times the speed), a model at all (an absolute-correlation filter -0.0274, a label-free variance filter -0.0057), the selector's size (100 trees against 300, -0.0018), the attribution (TreeSHAP 0.7103 against gain 0.7096, a tie, though the two selections share only 239 of 300 columns), the selection rule (a redundancy penalty 0.7068 against plain top-k 0.7083, that is the penalty costs accuracy), depth and trees (36 cells; best +0.0021 on its own seed, -0.0002 on 15 fresh folds, against a selector-seed noise floor of 0.0015), whether to select at all (0.5443 against 0.5439 on the base) and how many to keep (150 to 900 searched, 450 to 2,500 in the budget check). The outcome worth naming is the variation that *was* an improvement and was declined: LightGBM ranks as well three times faster, and `config.SELECTOR` stays `"xgboost"` because switching moves the frozen baseline anchor from R2 0.2937 / rho 0.5278 to 0.2897 / 0.5251, and that anchor is the harness check. The trade is written at the constant itself.

**One gap found while writing the leakage part.** The `confirm` ensemble arm averages its members after a z-score whose mean and standard deviation are computed on the CONFIRM predictions themselves, so that arm's standardisation uses the test set's own scale. It cannot touch the headline, which is a single model, and the effect is small, but the report describes the arm only as "the average of the five best configurations". `WORKFLOW.md` lists it as the fourth named exception; the report has not been changed.

## 62. The selector's learning rate, row subsample and model class, measured through the shipped model (6 Dec; the user: "vary the selector's learning rate and subsample too. also, try other model other than lightgbm. with the current tuned facer model, would switching the column selector to lightgbm/an even lighter model have significant effects on its accuracy? if not, any speed optimisation is worth trying as well.")

**Why the question is not already answered.** The selector audit of `controls/selector_audit.py` and `results/selector_comparison.csv` had varied the library, the attribution, the selection rule and the tree count -- but all of it with the **champion** on random-row folds, where ranking is nine tenths of the cost of a fold and the model takes the top 300 columns. The model that is shipped takes 450 columns and 4,000 trees, and through it ranking is 6.8 s of a fold's 16.9 s. Whether a cheaper selector is free is therefore a different measurement, and so is whether the learning rate and row subsample -- the two settings `selector_grid` had never touched -- matter.

**The module.** `tuning/selector_grid.py` gained a second grid, `--grid model`, sharing the three-stage design, the fold seeds and the pre-registered rule of the depth grid: 16 cells of learning rate (0.02 to 0.2) by row subsample (0.3 to 1.0), then nine other ways to rank a column -- LightGBM at 300 and 100 trees, extremely randomised trees, a single decision tree, the absolute Spearman of each column with the label, the column variance (label-free), a **random** ranking, and two hybrids that keep the 2,000 columns of largest variance and rank those with XGBoost or LightGBM. Results in `results/selector_model.csv` and `results/selector_model_confirm.csv`. A **second rule, fixed before the run**, judges speed rather than accuracy: a cell is a speed candidate if ranking with it costs at most half the baseline's seconds, its 15-fold mean difference is at least -0.001, and the lower end of that difference's interval is above -0.003 (twice the selector's own seed noise, a quarter of the whole tuning gain). Two new flags, `--grid` and `--fast` (how many of the cheapest stage-1 cells inside the band to re-score, which the accuracy ranking would never reach). The generalisation is byte-safe: re-scoring two depth-grid cells into a scratch `results/` reproduced the stored rows with a largest difference of 0.0 in rho and no change in `n_nonzero`.

**The settings are a plateau, as depth and trees were.** The 16 cells span 0.0028 on seed 41, from +0.0011 (lr 0.05, no row subsampling, ahead in 5 of 5 folds) to -0.0017 (lr 0.02, no subsampling). Stage 2 then took the stage-1 leader from +0.0011 to **-0.0007** [-0.0015, +0.0000], ahead in 4 of 15 -- the winner's curse the two-stage design exists to catch, and the reason the +0.0011 was not reported as a finding. lr 0.02 is simply too slow for a 300-tree selector: it concentrates gain onto 626 columns when 450 are wanted.

**Ranking is worth 0.092; the choice of ranker is worth 0.002.** A random 450 of the 6,517 columns costs **-0.0917** (0 of 5 folds). Against that, the whole spread of every sensible ranker is a thirteenth: variance alone -0.0049, a single tree -0.0078, absolute Spearman -0.0229 (four times worse than variance, because the most individually correlated columns are the most redundant -- the mRMR result in reverse), extremely randomised trees -0.0015 and slower. The representation is extremely redundant: LightGBM at 100 trees gives any gain to only **311** columns, so 139 of the 450 handed to the model are columns it scored at exactly zero, and it still finishes within 0.0040.

**The library swap is not free for the shipped model.** LightGBM at 300 trees, a tie for the champion (+0.0008), costs the tuned model **-0.0023** [-0.0032, -0.0014], ahead in 2 of 15 folds; at 100 trees -0.0040 [-0.0049, -0.0030], 0 of 15. The report's two summary cells and `WORKFLOW.md` Part 4 now carry both measurements with the setting that distinguishes them, because the earlier figure alone reads as an invitation to switch.

**The speed is available without changing the library.** The one cell to pass either rule passes the speed one: keep the **2,000 columns of largest variance** (training rows only, no label) and rank those with the same XGBoost -- **+0.0003** [-0.0006, +0.0013] over 15 folds, ahead in 9 of 15, and **-0.0001** [-0.0019, +0.0018] on the 1,204 sealed genes, at **2.8x** the ranking speed. That is the same ranker, not shown the 4,517 columns that were never going to earn gain, since only 887 of 6,517 receive any. Because a candidate passed, `--confirm` ran, as the design says it must.

**Positive controls.** The model grid's baseline cell reproduces the depth grid's stored `d4t300` at seed 41 exactly (rho 0.7233), and its CONFIRM arm reproduces the stored headline through a different code path to all fifteen digits (0.721523346273116 against `tune_confirm.csv`'s d099x).

**What was not changed, and why.** `config.SELECTOR` stays `"xgboost"`: the pre-filter is a procedure rather than a library, and switching the default would move every stored number. The shipped models keep the baseline ranking, whose cost is a one-off few seconds and whose columns are part of the released artefact. The saving is for the sweeps that re-rank columns inside every fold; adopting it there is the user's call. Audited as **`[D33]`** (36 checks, including both positive controls and the share of a champion fold spent ranking).

## 63. The featuriser builds only the columns the model kept: the design path 2 to 7 times faster, bit for bit identical (6 Dec; the user: "wait, test some blends for accuracy ... as for cost, since that is the biggest improvement from crisprhal2 to facer, it's worth optimising for as well. is there anything we can do to the default, untuned facer to make it faster?", then "implement the restricted featuriser for family A too")

**Where the design path's time actually went.** Profiled at 100 kb (11,671 NGG sites, one thread) for `facer_default`: the base featuriser **about two thirds**, family A a fifth, the column subset and imputation a twentieth, and **the model's own prediction under a tenth** (`e2e_facer_design_parts.csv`; 0.6490 / 0.1983 / 0.0571 / 0.0658 in the stored run, but these shares move two to three points between runs, so the documents state bands and `[D20]` audits both). The default model builds **6,517 columns to use 300** — 222 base and 78 family A — so almost all of its cost was work thrown away. Two dead ends were measured and closed first: `booster.inplace_predict` is 1.01x, and the champion is already at its tree knee (400 trees 0.7121, 300 0.7061, 200 0.6934 on the 15 whole-gene folds), so neither the predictor nor the tree count was the lever.

**Both featurisers already carried the map that makes a subset cheap.** `base_fast._plan` groups every column by the (unit, position) k-mer it reads, and each group entry carries its own output index, so dropping the entries whose index is not wanted leaves a plan that writes only the rest from the same `_window_index` passes (`column_plan`, `fill_columns`): 229.8 ms to **8.5 ms** for the default's 222 columns, 20.4x for the tuned model's 340 (a scratch profile at 11,671 guides; no stored file). `Locus.matrix` has no such table, but its three loops are regular, so the column index is a closed form of the loop indices — 104 one-hot columns at `4*label + base`, 156 per-position tensors at `104 + 26*series + label`, 88 window summaries at `260 + 44*side + 11*window + item`. `_layout` inverts it and `Locus.subset` runs the same loops over only the needed labels, series and windows. Family A pays twice over: a skipped series never builds its cumulative tracks, which is why only **2.3 ms of about 52 ms** is `Locus.__init__` and 96% of the cost was reachable.

**The design path, both restrictions, shipped models, scores identical at every width** (`e2e_facer_design.csv`, `cost.latency --parts design`):

| model | 1 kb (123 sites) | 100 kb (11,671) | 1 Mb (113,201) |
|---|---|---|---|
| `facer_default`, full 6,517 | 0.0253 ms/guide | 0.0235 | 0.0493 |
| `facer_default`, its own 280 live of 300 | **0.0125** (2.02x) | **0.0048** (4.88x) | **0.0059** (8.39x) |
| `facer_tuned`, full 6,517 | 0.0448 | 0.0408 | 0.0674 |
| `facer_tuned`, its own 450 (340 base, 110 family A) | 0.0336 (1.33x) | 0.0222 (1.84x) | 0.0244 (2.76x) |

The default gains more because its prediction was under a tenth of its cost where the tuned model's 4,000 trees are over two fifths, which no featuriser change touches. Against crisprHAL 2's 1.214 ms per guide at a batch of 10,000 (`e2e_crisprhal.csv`), the tuned model is 13.0x cheaper on the per-guide path (`e2e_facer.csv`), the frozen model 54.4x on the locus path (`e2e_facer_locus.csv`), and **about 250x** on the locus path with its own columns only (252.7 in the stored run). The tuned model's own columns give **55x**, which is the figure to compare on equal terms: the 250x is a claim about featurisation, not about the ensemble. The documents round it to two significant figures because the restricted cost moves a percent or two between runs.

**Why the ratio is audited as a floor and not a value.** The restricted cost is stable across runs; the full path's 1 Mb cost is not, because it allocates a 2.8 GB intermediate against the restricted path's 0.14 GB -- the default model's 1 Mb speed-up came out 6.67x, 8.07x and 8.97x in three runs, on a restricted cost that moved only in the fourth decimal. `[D20]` therefore pins the restricted ms per guide and asserts the speed-up exceeds a stated floor.

**Correctness, four layers.** `base_fast.check_columns` and `flank_locus.check_columns` compare the restricted build with the full one on real guides; asking the family-A builder for all 348 columns reproduces `build_matrix` exactly, which also certifies the derived layout against the released column names. `check_design` now runs both shipped models over the same 600 curated guides (294 on the minus strand) and reports **0.0** for the restricted build from a context table, **0.0** from genome coordinates, and **0.0** between all three routes to a score. `cost.latency --parts design` asserts the two routes agree before timing either. Audited as **`[D20]`** (20 new checks).

**A false positive fixed in the code map.** `code_map._results` walks the AST for string literals that name a result file, and `ast.walk` descends into an f-string's own pieces: `f"facer_{which}: columns kept"` presents the bare constant `'facer_'`, which ends in an underscore and prefix-matched every result file whose name begins `facer_`, so three `interp_hal_cache/facer_*.csv` files were credited to `latency`, `check_design` and `paper_numbers_D`. The JoinedStr branch already reads the whole template, so its pieces are now skipped. `design_guide.model_path` builds its name as `"facer" + "_" + which + ext` to dodge the same heuristic, which is how the fragility was already known.

**What was left alone.** `design()` still scores a single cut site through the per-guide flank builder: it handles linear sequences, and at about a dozen candidates the call is dominated by loading the model, so routing it through the locus path would add the circular-and-linear edge handling of `family_a_table.flank_matrix` for no gain a user could see. `features()` still returns all 6,517 columns, so the comparison against the stored matrices is unchanged. `locus_side` keeps measuring what it measured (models fitted on random data with a random column set, full block); the new `design` part measures the shipped models and their real column sets, because a random 300 of 6,517 touches nearly every unit and series and so understates the restriction.

**Blends, for the record and not for the repository.** The same session asked how much more accuracy a blend could buy. Eight combination rules over the twelve stored finalists -- equal weight, family NNLS, member NNLS, NNLS on ranks, a ridge-regularised non-negative stack, the best equal-weight subset, greedy forward selection and rank-averaging, all with weights taken from DEV out-of-fold predictions only -- span **0.00028** rho (0.72626 to 0.72654): the weighting rule is exhausted. The pool is the constraint, since xgb, lgb and cat residuals correlate 0.96-0.97. crisprHAL 2 trained on DEV genes only is 0.033 rho *worse* alone (0.6885 as the average of three seeds, 0.6783 single) yet correlates 0.798 with xgb and takes the largest weight of any of thirteen members when greedy selection picks weights on DEV (15 of 60 slots), for **+0.0067** [+0.0041, +0.0092] over the shipped model and **+0.0019** [-0.0000, +0.0038] over the best FACER-only blend. None of it reaches the top end: gene bootstrap, 1,000 resamples, paired against the shipped model gives top-5% precision **-0.0045** [-0.0200, +0.0087], top-10% **+0.0060** [-0.0043, +0.0168] and the per-gene pick percentile **-0.0062** [-0.0105, +0.0003] -- the shipped single model has the best top-5% precision and the best pick percentile of every arm tried. The user's call: "drop the blends altogether--knowing that they don't add much is enough." No module, result file or report section was added for them. One by-product is worth keeping: the `confirm` ensemble arm's z-scoring on test-set statistics, a disclosed exception, costs **0.00004** (0.72632 against 0.72636 when each member is scaled by its DEV statistics instead).

## 64. The columns no tree splits on are not built either: provably free, and worth 1% (6 Dec; the user: "drop the 20 columns that are never split on, as they are entirely redundant")

**The set, and what it costs to skip.** `Facer` now derives the live columns from the booster itself (`get_score(importance_type="weight")`) and restricts both plans to them, so a column the fit kept but no tree reads is never computed. `facer_default` has **20 dead of 300** -- 16 base (all `V*sgRNA.raw` single-position lookups) and 4 family A (one-hot at labelled positions 11, 12, 13 and one `monomer/HLgap.eVraw` per-position tensor) -- and `facer_tuned` **none of 450**. The measured gain for the default model is **1.011x at 100 kb and 1.024x at 1 Mb** (in-process A/B, best of three, same process and same sites; no stored file, because the effect is at or below the stored benchmark's own run-to-run spread). It is small for a structural reason worth recording: dropping the 20 removes no shared work at all. The base plan keeps all four `v` groups, all 13 `q` groups and all four window spans; the family-A plan keeps all three one-hot groups, all five `pp` groups and all eight window-summary groups. The dead columns are scattered across groups that stay, so the only saving is their own 20 stores out of 300.

**Why it is safe, as a positive control rather than an argument.** A column no tree splits on cannot reach a prediction whatever its value, so the check is to put a value there and look: random normals with sd 1,000 in the 20 dead slots leave **every** score exactly where it was -- max |d| 0.0 on `check_design`'s 600 curated guides and on 113,201 sites of a 1 Mb stretch. `design_check.csv` carries that control and the dead count per model, and `[D20]` audits both (9 new checks; the audit is 3,785 checks, 0 mismatches).

**One thing it changes for a caller.** `features_used` and `features_at_sites` now return zeros in the dead slots, so they are matrices to score with that model, not feature matrices. `features()` still builds all 6,517 columns with their real values and is the route for anything else; both docstrings say so.

**A small finding, from the two models disagreeing.** The dead set is a property of capacity, not of the column pre-filter: at 400 trees and depth 4 the frozen model leaves 20 of its 300 columns unused, while 4,000 trees at depth 5 split on all 450. So the selector's 450 is not oversized for the tuned model -- the shipped configuration uses every column it asked for -- which is the same picture as the selector plateau in sections 52 and 62, seen from the model's side.

**What the re-run forced.** Re-running `cost.latency --parts design` moved the component shares two to three points (the default model's prediction share 0.0614 then 0.0658, the base featuriser 0.6741 then 0.6490) and the crisprHAL ratio from 255x to 252.7x. Numbers that move that much do not belong in a document to three significant figures, so the shares are now stated as bands ("under a tenth", "about two thirds", "over two fifths") and the ratio to two significant figures ("about 250x"), with `[D20]` pinning the stored values *and* asserting the bands the prose actually claims.

## 65. With the features published, the model is the only cost left: a compiled backend is a null and the tree count is the one lever (6 Dec; the user: "we will end up publishing our entire feature set. anyone seeking to make their own model will use that, which is pre-computed for them. so speeding up featurisation seems to not be of much value. is it possible to optimise the speed of the model, then?")

**The reframing is right and it changes which row of the cost table matters.** Sections 63 and 64 cut the design path's featurisation, but a user of the released feature matrix never runs a featuriser: their cost is the forward pass alone, which the cost table already reports as 0.002 ms per guide frozen and 0.018 ms tuned against crisprHAL 2's 1.32 ms. That row is now labelled as the published-matrix case.

**A compiled tree backend is a null for throughput.** ONNX Runtime 1.32 (via `onnxmltools`, both shipped models converted, one thread, in a throwaway virtual environment -- nothing added to the project) against XGBoost's own `predict`:

| batch | `facer_default` (400 trees) | `facer_tuned` (4,000 trees) |
|---|---|---|
| 1 | **9.9x** faster | **3.5x** faster |
| 100 | 1.11x | 1.01x |
| 10,000 | **0.69x** (slower) | **0.75x** (slower) |

Agreement is 1e-6 to 3e-5, so it is the same model. The win is single-guide latency, where XGBoost's per-call overhead dominates (0.042 ms for one guide against 0.0014 ms per guide at a batch of 10,000); for any batch it is a loss. Scoring a published feature matrix is a batch job, so this avenue is closed. `booster.inplace_predict` was already measured at 1.01x (section 63).

**The one real lever is the tree count, and it is linear.** The shipped tuned model's predict cost at a batch of 10,000, one thread: 4,000 trees 0.01875 ms per guide, 3,500 0.01643, 3,000 0.01410, 2,400 0.01129, 2,000 0.00938, 1,600 0.00754 -- exactly proportional (and 0.01875 reproduces `cost_facer.csv`'s 0.018). Against that, the shipped configuration's own truncation curve on the stage-2 whole-gene folds (`tune_stage2.csv`, draw `d099x`, the only draws evaluated at every tree count):

| trees | rho | vs 4,000 | predict cost |
|---|---|---|---|
| 4,000 (shipped) | 0.7248 | — | 1.00 |
| 3,000 | 0.7247 | **-0.0001** | **0.75** |
| 2,400 | 0.7241 | -0.0007 | 0.60 |
| 2,000 | 0.7229 | -0.0019 | 0.50 |
| 1,600 | 0.7207 | -0.0041 | 0.40 |

So a quarter of the tuned model's scoring cost is available for 0.0001 of rho, and 40% for 0.0007. Two caveats before anyone acts on it: these are the stage-2 tuning folds, not the 1,204 sealed genes, so the levels are selection-influenced even though the differences within one curve are not; and truncation is not retraining -- the same curve at 400 trees reads 0.6798 against 0.7121 for a model actually tuned for 400 trees, a gap of 0.032. Whether to re-release the tuned model with 3,000 trees is the user's call; nothing was changed.

**A trap worth recording: the shipped models cannot be used for any held-out claim.** Scoring the 1,204 CONFIRM genes with `models/facer_tuned.ubj` gives rho **0.8856**, not the headline 0.7215, because the released artefact is trained on the whole cohort -- `check_design` already says as much for its own 0.8920. The truncation curve was first attempted that way and the result discarded. Any truncation number on sealed genes needs a refit on DEV only.

**What is already available, and is the real speed axis.** `facer_default` is the same architecture at 400 trees and depth 4: 0.0014 ms per guide against 0.0188 at a batch of 10,000, **13x** cheaper, for -0.0127 rho on the sealed genes. That is the accuracy-for-speed trade the two shipped configurations already expose, and with featurisation off the critical path it is a bigger ratio than anything the featuriser work bought.

**Conclusion.** For batch scoring of published features the model's cost is within a factor of about 1.3 of its floor (ONNX is slower, `inplace_predict` is a wash, threading and batching are already documented and are the user's to choose). The only remaining lever is capacity, and it is already a shipped choice rather than an optimisation.

**The report, same session** (the user: "add the memory use statistic to the part of the progress report which compares us against crisprhal2", then "reduce excessive prose and delete numbers that aren't on the standard protocol"). Peak RAM to fit is now a row of the cost table: **3.76 GB frozen against 4.55 GB** (`cost_panel.csv`), a ratio of **1.2x**. Memory is the one axis where FACER is at parity, so the lead sentence no longer says "cheaper on every axis measured on a CPU" without qualification. Trimmed: the three readings of the cost table from 572 words to 265, the search-effort paragraph of Part 5 from 459 to 202, and six incidental or superseded figures deleted (an older fit's 6,348 leaf values; the Colab vCPU's 175x-344x; a second Colab session's unstored 0.6989; the withdrawn 150x CPU-seconds estimate, restated in three places; a superseded random-80% level of 0.712; and two alternative-harness flank gains that Appendix B3 already tabulates). The forward-pass row now also carries the tuned model's own ratio, **73x**, since that is the figure a user of the published matrix gets for the accurate model. Twelve checks were added to `report_checks_R6` for the new numbers (the three peak-RAM figures and their ratio, the 0.65 GB reduced-storage peak, the four quiet-session fit times and their ratio, and the two forward-pass ratios), because none of them was audited when written.

**Two errors of mine, both caught by the audit or by re-reading the file.** The fit-time row was first rewritten from `cost_panel.csv` (13.8 s against 1,266 s, a ratio of 91.7x) while the lead quotes 81x, which comes from the quiet-session `cost_repeats_fit.csv` (12.8 s against 1,037 s); the row now cites that file. And the frozen model's forward-pass ratio at a batch of 100 was written as 660x, derived from the rounded 1.32 and 0.002 ms in the row itself; the stored files give 1.3213 and 0.0020881, so it is **633x**. The new check failed on the first run and is the reason the number is right.

## 66. The cost frontier of `facer_default`: a free 1.5x, 2.9x if accuracy is spent down to crisprHAL 2, and a cap near 7x (6 Dec; the user: "try to tune `facer_default` with the goal of lowering cost, and the restriction of not falling below crisprhal2 in accuracy")

**The restriction is the interesting part: the champion's lead over crisprHAL 2 is +0.01405 rho, and that lead is headroom that can be spent on cost.** `sgrna/tuning/tune_cheap.py` does it in four steps, and the folds the answer is judged on are never searched. Step 0 measures what a guide costs. Step 1 runs a 480-configuration grid over trees, depth, learning rate and column count on gene-grouped folds of the DEV genes alone, keeping a configuration if its DEV rho is at least the champion's DEV rho less 0.01405 -- the champion's own measured lead, which is how a floor reaches a fold set crisprHAL 2 was never run on -- then re-scores the frontier on seeds 41, 42 and 43. Step 2 scores the survivors on the 15 standard whole-gene folds, paired per fold against the stored crisprHAL 2 scores, and step 2b on the 1,204 CONFIRM genes no grid ever saw, paired against the champion scored by the same code on the same columns. Step 3 times the finalists.

**Step 0 found that my first cost axis was wrong, which changed the answer.** The comparison count `n_estimators x max_depth` is the obvious measure -- a boosted ensemble walks root to leaf once per tree -- and it overstates what a smaller model saves. Timing a (trees, depth) grid at a batch of 10,000 on one thread and fitting it (`tune_cheap_costpoints.csv`, `tune_cheap_costmodel.csv`):

```
ms per guide = 205e-6 + 0.710e-6 x trees + 0.646e-6 x trees x depth      max error 4.5% of the mean
ms per guide = 0.98e-6 x comparisons                                     max error 23.5%
```

Two things follow. A tree's own fixed cost is about **1.1 extra levels**, so neither trees nor depth is free -- an intermediate two-term fit with no intercept said depth was nearly free, and that reading was an artefact of the missing term. And the 205e-6 ms a guide costs whatever the model is -- the batch, the column reads, the call -- is **14% of the champion's 0.00144 ms per guide**, so no choice of model size beats about **7x** at this batch. Re-ranking the grid by fitted ms instead of comparisons moved the frontier from 7 points to 14 and surfaced strictly better trades, for instance 200 trees at depth 3 at 2.27x against 300 at depth 2 at 1.90x for the same DEV rho.

**The frontier.** Measured ms per guide (batch 10,000, one thread), sealed CONFIRM rho with the gene-bootstrap paired difference against the champion, and the paired verdict against crisprHAL 2 on the standard protocol (`tune_cheap_cost.csv`, `tune_cheap_sealed.csv`, `tune_cheap_confirm.csv`):

| trees / depth / lr / columns | ms per guide | faster | leaves | sealed rho | vs the champion | vs crisprHAL 2 |
|---|---|---|---|---:|---|---|
| 100 / 4 / 0.2 / 300 | 0.00049 | **2.90x** | 1,585 | 0.6947 | -0.0125 [-0.0147, -0.0102] | +0.0053 [+0.0010, +0.0096] ahead 12/15 |
| 200 / 2 / 0.3 / 300 | 0.00056 | 2.56x | 800 | 0.6961 | -0.0112 [-0.0145, -0.0079] | +0.0034 [-0.0016, +0.0084] **fails** |
| 100 / 5 / 0.12 / 300 | 0.00056 | 2.56x | 3,126 | 0.6960 | -0.0112 [-0.0133, -0.0090] | +0.0034 [-0.0010, +0.0078] **fails** |
| 150 / 3 / 0.2 / 300 | 0.00056 | 2.55x | 1,199 | 0.6999 | -0.0074 [-0.0095, -0.0052] | +0.0078 [+0.0035, +0.0120] ahead 13/15 |
| 200 / 3 / 0.2 / 200 | 0.00063 | 2.27x | 1,596 | 0.7003 | -0.0070 [-0.0096, -0.0045] | +0.0093 [+0.0045, +0.0141] ahead 13/15 |
| 150 / 4 / 0.12 / 300 | 0.00065 | 2.23x | 2,379 | 0.6992 | -0.0080 [-0.0098, -0.0062] | +0.0069 [+0.0029, +0.0109] ahead 12/15 |
| 300 / 2 / 0.3 / 300 | 0.00076 | 1.90x | 1,200 | 0.7022 | -0.0051 [-0.0083, -0.0016] | +0.0101 [+0.0057, +0.0146] ahead 14/15 |
| 200 / 4 / 0.12 / 300 | 0.00080 | 1.79x | 3,169 | 0.7047 | -0.0026 [-0.0042, -0.0008] | +0.0124 [+0.0085, +0.0163] ahead 15/15 |
| **300 / 3 / 0.12 / 300** | **0.00095** | **1.51x** | 2,395 | **0.7062** | **-0.0010 [-0.0029, +0.0010]** | **+0.0140 [+0.0097, +0.0184] ahead 15/15** |
| 200 / 5 / 0.08 / 300 | 0.00096 | 1.51x | 6,176 | 0.7045 | -0.0027 [-0.0045, -0.0011] | +0.0125 [+0.0079, +0.0171] ahead 14/15 |
| 300 / 4 / 0.08 / 300 | 0.00112 | 1.28x | 4,754 | 0.7072 | -0.0001 [-0.0015, +0.0014] | +0.0160 [+0.0118, +0.0201] ahead 15/15 |
| 400 / 4 / 0.08 / 300 | 0.00144 | 1.00x | 6,331 | 0.7107 | **+0.0035 [+0.0018, +0.0052]** | +0.0201 [+0.0159, +0.0242] ahead 15/15 |
| the champion, 400 / 4 / 0.05 / 300 | 0.00144 | 1.00x | 6,349 | 0.7073 | — | +0.0140 ahead 15/15 |

**Three answers, and they are different questions.** (1) **A free 1.51x.** 300 trees at depth 3 with lr 0.12 is indistinguishable from the champion on the sealed genes (-0.0010 [-0.0029, +0.0010]), reads 0.707367 against the champion's 0.707398 on the standard protocol -- a difference of 0.00003 -- and keeps the full lead over crisprHAL 2, +0.0140 against +0.01405, ahead in 15 of 15 folds. (2) **2.90x is the limit of the restriction as asked**, with 100 trees at depth 4 and lr 0.2: it still leads crisprHAL 2 by +0.0053 [+0.0010, +0.0096] but gives up -0.0125 rho against the champion, so it is a trade and not a saving. 150 trees at depth 3 is the better buy at nearly the same price, 2.55x for -0.0074 and a lead of +0.0078. Below that the restriction bites: two configurations at 2.56x fail, their lower bounds crossing zero. (3) **Accuracy, not cost, is what the champion leaves on the table at its own price:** 400 trees at depth 4 with lr 0.08 instead of 0.05 is +0.0035 [+0.0018, +0.0052] better on genes no search saw, for 0.00144 ms per guide against 0.00144.

**What the method caught, and what it still cannot.** The cheapest configuration to clear the floor on seed 41 (150 trees at depth 2, +0.0004 over it) fell below on three seeds, which is why the frontier is re-scored before anything is confirmed. Step 2's *levels* carry selection -- a DEV gene sits in the held-out part of one of the five standard folds, so part of a standard-protocol score is a score on genes the choice had seen -- which is why step 2b exists and why the champion is re-scored there rather than quoted from file. Two limits remain. Ordering inside about 0.003 rho is noise: 200 trees at depth 5 costs the same 1.51x as the free configuration and reads 0.0017 lower on the sealed genes, so the DEV frontier does not transfer point for point. And the +0.0035 at equal cost was the best of 480 on DEV before CONFIRM scored it; CONFIRM is an unbiased estimate for that configuration but not for the act of choosing it, so a winner's-curse correction would shrink it. Nothing was shipped in this session and no model file changed: whether to release 300/3/0.12, or to re-cut the champion's learning rate, was left to the user. Section 67 ships 300/3/0.12.

## 67. `facer_light` replaces `facer_default` as the shipped cheap model (6 Dec; the user: "ship 300/3/0.12 as a second configuration, replacing facer_default. call it facer_light or something")

**What ships.** `models/facer_light.{ubj,json}`, fitted on all 33,567 curated guides at 300 trees, depth 3, learning rate 0.12 over 300 columns, seed 41 -- the configuration section 66 found to be 1.51x cheaper than the default-settings model with a sealed-gene difference of -0.0010 [-0.0029, +0.0010], an interval that contains zero. `models/facer_default.{ubj,json}` is deleted. The two shipped models are now `facer_tuned` and `facer_light`.

**Its provenance is read from the search, not retyped.** `train_model.settings("light")` takes the three cost-bearing settings from the row the search chose in `tune_cheap_sealed.csv` and every other setting from the default-settings entry of `tune_configs.json`, so the shipped file cannot drift from the search that justified it; `report_checks_R6` checks all four against that row and the remainder against that entry, and checks that the replaced files are gone. The fit is **byte for byte reproducible** -- two runs of `train_model --model light` give identical sha256 for both files -- which is the claim `README.md` already makes for the shipped models.

**Only the trees changed.** The selector, its seed and the cohort are the same, so the 300 columns `facer_light` keeps and the 300 medians it stores are **identical** to the ones `facer_default` kept: the only difference in the artefact is 300 trees of depth 3 in place of 400 of depth 4, which is 352 KB of trees against 683 KB. That makes the substitution a change of capacity alone, with no change to the representation a user is scored on.

**The design path got cheaper as well as the model.** A shallower ensemble splits on fewer of its own columns, so the restricted featuriser has less to build: **37 of the 300 columns no tree splits on, against 20 before** (29 base, 8 family A). `check_design` re-ran clean on both shipped models -- every protospacer, PAM and flank equal to the index, maximum absolute difference 0.0 in a column, in a prediction and between the three routes to a score, and the positive control holds, random normals with sd 1,000 in the 37 dead slots leaving every one of the 600 scores exactly where it was. Re-timed (`e2e_facer_design.csv`, `e2e_facer_design_parts.csv`):

| at 100 kb, own columns only | `facer_default` before | `facer_light` now |
|---|---|---|
| ms per guide | 0.0048 | **0.0043** |
| the full 6,517-column block | 0.0235 | 0.0225 |
| speed-up from restricting | 4.9x | **5.2x** |
| against crisprHAL 2's 1.214 ms | 253x | **283x** |
| the model's own share of the path | 6.6% | **4.4%** |

**What was not changed, and why.** The `champion` configuration is still the frozen model every number in the report is measured on, so `facer_default` stays the name of the *default-settings configuration* in the result tables (`transfer_vs_crisprhal_nuclease.csv`) -- it just is not a file any more. Renaming the label would have invalidated audited numbers across the report for no gain in accuracy, and the label reads correctly as "FACER at default settings". **Two corrections from section 68**, which did the rename: `design_benchmark.csv` was named here as carrying the `facer_default` label and does not -- its arm is `default` -- and renaming turned out to invalidate nothing, because both published tables were regenerated by their own modules with every digit unchanged. The second decision section 66 left open, re-cutting the champion's learning rate from 0.05 to 0.08 for a free +0.0035, was not taken: it is a change to the frozen model the whole report rests on, not to a deployment artefact, and nobody asked for it.

**Audit.** `paper_numbers_D` [D20] was re-pinned to the light model at every width (the tuned model's own design-path timings moved 2-3% on the same re-run, which is why those pins moved too), seven checks were added to `report_checks_R6` for the shipped settings and the deletion, and `verify_numbers` now reads `models/facer_light.json` for the `WORKFLOW.md` configuration table. The audit is 3,847 checks, 0 mismatches.

## 68. The baseline gets a name of its own, and the deployed tuned model gets a learning rate chosen for speed (6 Dec; the user: "do the rename properly. i guess it's still worth recording what the frozen baseline is, but for deployment specifically, change the learning rate to optimise for speed")

**The rename, and the one thing that made it safe.** The label `facer_default` survived the deletion of the file it was named after, so a reader of a result table went looking for `models/facer_default.ubj`. It is now `facer_frozen` in `transfer_vs_crisprhal_nuclease.csv` and `frozen` in `design_benchmark.csv`, and the point is that **neither table was edited**: both were regenerated by the module that publishes them, and `git diff` shows three changed lines in each file, the label and nothing else, every digit of every number identical. For the transfer table that meant renaming the header of the cached prediction file the report step reads (`data/interim/post_freeze/transfer_vs_crisprhal/esp_facer.csv`), which is a column name in a working file and not a published number; for the design benchmark, the key of the cached out-of-fold predictions (`design_oof.npz`), which avoided a refit that could have moved the audited percentiles for the sake of a word.

**What the rename could not reach, and why that is a deliberate stop.** The same configuration is called `champion` in `tune_configs.json` and in every stored table keyed to the search that named it, and **FACER default** or **original champion** in twenty-odd older result files. Those are left alone: three of them are quiet-machine timings whose numbers would move if re-run (`cost_repeats_*.csv`), one came off a Colab T4 (`cost_gpu.csv`) and one out of Docker (`boostmec_vs_facer_confirm.csv`), so "properly" there would mean either hand-editing result files or re-running measurements to change a word. The mapping between the three names is written down in `WORKFLOW.md` instead, next to the baseline's settings.

**What the frozen baseline is, on record.** `WORKFLOW.md`'s configuration table now has three columns rather than two, and the third is the baseline -- depth 4, 400 trees, learning rate 0.05, 300 columns -- read by the audit out of the `champion` entry of `tune_configs.json`, since there is no file to read it from. The baseline's settings have not moved and will not: every frozen-model number in the report is measured on them.

**A learning rate costs nothing to score, and the tuned model was paying for one it did not need.** Steps 0 to 3 of `tune_cheap` could not touch the baseline's 0.05, because the report measures against it. The deployed tuned model is under no such constraint, and its 0.0127 came from a search that was spending accuracy with the tree count free to reach a 4,000 cap. Scoring cost depends on trees and depth and not at all on the learning rate, so a higher rate is a free variable whose only effect is to let fewer trees do the same work. Step 4 (`--lr-sweep`) sweeps it: seven learning rates, everything else `d099x`'s, each fitted once to a cap chosen so its total step `lr x trees` is at least the anchor's, and scored at every tree-count prefix of that one fit through `iteration_range` -- a prefix of a boosted ensemble *is* the model trained with that many trees, which is the trick stage 2 used to choose 4,000 in the first place. **The control is the anchor's own learning rate, swept on stage 2's seeds: its curve has to be the one already in `tune_stage2.csv`, and it is, at all twelve shared tree counts with a maximum absolute difference of exactly zero.**

**The surface** (15 DEV folds, seeds 42-44; `tune_cheap_tuned_lr.csv`). At each tree count, the best of the seven learning rates, beside what truncating `d099x` to that count gives instead:

| trees | best lr | rho | vs the configuration | truncating it instead | retuning gains |
|---|---|---:|---|---:|---:|
| 100 | 0.08 | 0.6884 | -0.0364 | 0.5964 | **+0.0919** |
| 200 | 0.08 | 0.7049 | -0.0199 | 0.6398 | +0.0652 |
| 300 | 0.08 | 0.7092 | -0.0156 | 0.6648 | +0.0444 |
| 400 | 0.05 | 0.7128 | -0.0120 | 0.6798 | +0.0330 |
| 600 | 0.03 | 0.7158 | -0.0090 | 0.6971 | +0.0186 |
| 800 | 0.03 | 0.7191 | -0.0057 | 0.7066 | +0.0125 |
| 1,000 | 0.025 | 0.7206 | -0.0042 | 0.7122 | +0.0084 |
| 1,200 | 0.025 | 0.7216 | -0.0032 | 0.7160 | +0.0056 |
| 1,600 | 0.02 | 0.7228 | -0.0020 | 0.7207 | +0.0021 |
| **2,000** | **0.016** | **0.7236** | **-0.0012** | 0.7229 | +0.0007 |
| 2,400 | 0.016 | 0.7241 | -0.0007 | 0.7241 | +0.0000 |
| 4,000 | 0.0127 | 0.7248 | — | 0.7248 | — |

**Section 65 said retuning beats truncating; this is the size of it, and it is a function of where you are on the curve.** At 400 trees the gap is +0.0330 and at 2,000 it is +0.0007: the learning rate matters exactly where the ensemble is starved of trees, and not at all once it is near its plateau. That also means the free saving is bounded -- the plateau is the plateau, whatever the step size.

**The sealed genes, and the rule declared before they were read.** The four cheapest shortlisted points were trained on all of DEV and scored on the 1,204 CONFIRM genes no search of any kind has seen, three seeds, differences bootstrapped over genes -- the protocol the headline rho is quoted on. The rule was the light model's, written into the module before the run: **ship the cheapest arm whose paired difference from the tuned configuration has a 95% interval containing zero.** The anchor is scored here too rather than quoted, and its control holds: it reads 0.7215, the number in `tune_confirm.csv` (`tune_cheap_tuned_sealed.csv`):

| arm | trees | sealed rho | vs the configuration | vs the baseline | verdict |
|---|---:|---:|---|---:|---|
| the frozen baseline | 400 | 0.7073 | -0.0143 [-0.0174, -0.0111] | — | the baseline |
| lr 0.025 / 1,000 | 1,000 | 0.7169 | -0.0047 [-0.0065, -0.0028] | +0.0096 | worse |
| lr 0.025 / 1,200 | 1,200 | 0.7182 | -0.0034 [-0.0050, -0.0018] | +0.0109 | worse |
| lr 0.02 / 1,600 | 1,600 | 0.7192 | -0.0023 [-0.0038, -0.0010] | +0.0119 | worse |
| **lr 0.016 / 2,000** | **2,000** | **0.7205** | **-0.0010 [-0.0023, +0.0003]** | **+0.0133** | **same as the configuration** |
| `d099x` | 4,000 | 0.7215 | — | +0.0143 | the anchor |

One arm passes and the three cheaper ones are all resolved as worse, the nearest of them by -0.0023 with an interval whose high end stops at -0.0010. **Two times is where the free saving stops**, and 2.5x is available as a trade for -0.0023.

**What ships.** `models/facer_tuned.{ubj,json}`, 2,000 trees at learning rate 0.016 over the same 450 columns at depth 5. Only the trees changed: the 450 columns, their indices, the 450 medians and the label quantiles in the metadata are **identical** to the 4,000-tree file's, so the substitution is a change of capacity alone and nothing about the representation a user is scored on. The file is 5,193,951 bytes against 10,454,987, with 55,853 leaves against 112,697 when both are fitted on DEV and counted in one run, and two runs of `train_model --model tuned` give identical sha256 for both files. Refitting the light model in the same command reproduced it **byte for byte**, which is the claim `README.md` makes for the shipped models and is now checked rather than asserted. Its settings are read back out of `tune_cheap_tuned_sealed.csv`, so the artefact cannot drift from the search that justified it -- the same construction the light model has had since section 67.

**Measured cost** (one thread, best of seven, both arms timed in the same run; `tune_cheap_tuned_cost.csv`):

| batch | the shipped cut | `d099x` | faster |
|---|---:|---:|---:|
| 1 | 0.0885 ms/guide | 0.1398 | 1.58x |
| 100 | 0.0118 | 0.0236 | **2.00x** |
| 10,000 | 0.00933 | 0.01857 | **1.99x** |

At a batch of one the ratio falls to 1.58x because XGBoost's per-call overhead is most of the time, which is the same effect section 65 measured from the other side with ONNX. **Levels do not carry between sessions:** `d099x` reads 0.0181 ms at a batch of 100 in `cost_facer.csv` and 0.0236 ms here, a third more on a machine that had been fitting models for an hour. The ratio within one run is the quotable figure, and the report now says so.

**The standard protocol, so what ships carries a lead of its own** (step 4d, `--lr-confirm`: the same 15 whole-gene folds as step 2, with the rankings step 2 cached, only the shipped configuration refitted; `tune_cheap_tuned_confirm.csv`). Rho **0.7212** (sd 0.0083) over 100,701 held-out guides, paired per fold:

| against | their rho | difference | folds ahead |
|---|---:|---|---:|
| crisprHAL 2 | 0.6933 | **+0.0279 [+0.0239, +0.0318]** | 15 of 15 |
| the frozen baseline | 0.7074 | **+0.0138 [+0.0127, +0.0149]** | 15 of 15 |
| the tuned configuration | 0.7236 | -0.0024 [-0.0030, -0.0018] | 0 of 15 |

**The honest reading is that this is a small trade and not a free lunch.** The sealed genes cannot separate the shipped cut from the configuration; the standard protocol, with fifteen paired folds and far more power, can, and says the cut costs about 0.0024 rho. Both are reported. The protocol that decides is the one with no selection in it, which is why the rule was written against it, but a reader who cares about the last 0.002 should know the fifteen folds resolve it.

**The design path got cheaper as well as the model.** Half the trees means half the prediction, and one of the 450 columns is now one no tree splits on -- `V1121.xsgRNA.raw`, a single-position lookup, the same family as the baseline's sixteen dead base columns -- so the restricted featuriser builds 449. `check_design` re-ran clean on both shipped models: every protospacer, PAM and flank equal to the index, maximum absolute difference 0.0 in a column, in a prediction and between the three routes to a score, and the positive control holds, random normals with sd 1,000 in the dead slots leaving every one of the 600 scores exactly where it was. Re-timed (`e2e_facer_design.csv`, `e2e_facer_design_parts.csv`):

| at 100 kb, own columns only | `facer_tuned` before | `facer_tuned` now |
|---|---:|---:|
| ms per guide | 0.0222 | **0.0136** |
| the full 6,517-column block | 0.0408 | 0.0317 |
| speed-up from restricting | 1.83x | **2.34x** |
| against crisprHAL 2's 1.214 ms | 55x | **89x** |
| the model's own share of the path | 44.3% | **28.2%** |

**The light model needed no such change, and this is the measurement that says so.** Its 0.12 was chosen by a grid that ranked by fitted cost with the learning rate free, so it is already the best of the five learning rates at its own tree count and depth: in that cell of `tune_cheap_search.csv` 0.12 reads 0.7098 and the baseline's 0.05 reads 0.6929, so inheriting the baseline's step size would have cost it **0.0170 rho at the same price**.

**What was not changed.** The two configurations the report measures -- `champion` and `d099x` -- are untouched, and so is every number measured on them, including the headline 0.7215 and the +0.0143 lead. `cost_facer.csv`, `design_benchmark.csv` and `tune_confirm.csv` continue to measure configurations rather than shipped files, which is correct for held-out claims (a shipped model is trained on every curated guide and cannot carry one), and `design_benchmark.py`'s header now says so. The consequence is that **neither file in `models/` is one of the report's measured configurations**: both are cost-cut descendants whose own numbers are in `tune_cheap_sealed.csv` and `tune_cheap_tuned_sealed.csv` and in each model's `accuracy_in_the_paper` metadata field. **A claim made here first, and wrong:** this paragraph originally said the paper Doc's appendix numbers for the tuned model's design-path cost were now stale and were the one thing the session did not fix. Checked afterwards by reading all fourteen tabs: the Doc quotes no design-path cost anywhere, and its only cost table (Table 11, from `cost_repeats_inference.csv`, `cost_repeats_fit.csv` and `model_size.csv`) measures the two *configurations* -- `cost_repeats inference` builds them through `latency._make_models` from `tune_configs.json`, and `model_size facer` refits `champion` and `d099x` on a fold -- so not one cell of it reads a file in `models/`, and nothing in the Doc moved. Section 67 stated a wrong count and a wrong file; this was a wrong location. All three were claims about where a number lives, made without opening the thing that holds it.

**Audit.** Thirty-three checks were written in `report_checks_R6`, and because several of them sit in loops they run as **58**, which is exactly how far the audit total moved -- the count is stated here because section 67 stated one that turned out to be wrong. They cover the sweep's control, the retuning-against-truncating gaps at four tree counts, the shipped settings and their provenance, the sealed verdict and the rejected arms, the measured cost at three batches, the standard-protocol differences and the light model's cell. `paper_numbers_D` [D20] was re-pinned to the re-measured design path, including two band claims that reversed (the tuned model's 100 kb speed-up now passes two rather than staying under it, and its trees are about three tenths of the path rather than over two fifths). `verify_numbers` now checks the `WORKFLOW.md` table's third column against `tune_configs.json`. The audit is **3,905 checks, 0 mismatches**. The report grew 276 words, from 46,762 to 47,038.

## 69. The learning-rate cut is withdrawn: `models/facer.*` is the published model, and `WORKFLOW.md` goes (7 Dec; the user: "i thought you meant from facer light--never mind. drop facer_tuned entirely. look through the report/appendix again to add markers. workflow.md can be deleted, i've already captured it in diagram form anyway. make another file which is a compilation of edits to the paper that need to be made")

**What the instruction behind section 68 had meant.** "For deployment specifically, change the learning rate to optimise for
speed" was read as an instruction about the tuned model, and section 68 cut its learning rate accordingly. It was about the light
model, which had already been chosen that way. So the cut is withdrawn: the lineup is now the three things the user named --
the frozen baseline (a configuration, no file), **`facer`**, the published model, and **`facer_light`**, the cheap one -- and
`facer_tuned`, a fourth thing that was neither, is gone.

**What ships, and the one control worth recording.** `models/facer.{ubj,json}` is the tuned configuration `d099x` with nothing
moved: 450 columns, 4,000 trees, depth 5, learning rate 0.012716256741350442, seed 41, the tree count read out of stage 2
(`tune_stage2.csv`) as it was before the cut. The refit is **byte-identical** to the file that stood before section 68 -- sha256
`b55e9ba9df0fb04595a6090a03a2151252b69c6f985eb5ddbff334aa43080734`, 10,454,987 bytes -- so the published model's artefact is
bit for bit the one the paper's accuracy rows describe, and the two measurements that depend on the artefact could be expected to
return to where they were. They did: `check_design` reads rho **0.892047** again with **none of the 450 columns** unsplit, and
the design path at 100 kb reads **0.0223 ms per guide** on its own columns (55x crisprHAL 2's 1.214 ms), with the trees back to
**43.8%** of the path. `models/facer_tuned.{ubj,json}` is deleted; `facer_light.{ubj,json}` (351,942 bytes) is untouched.

**Section 68's finding stands as a finding.** A learning rate still costs nothing to score, and 2,000 trees at 0.016 still reach
rho 0.720540 on the sealed genes against the configuration's 0.721523 at twice the throughput. That is on record in
`tune_cheap_tuned_lr.csv`, `_sealed`, `_cost` and `_confirm`, and in the report; what changed is that it is not deployed, and the
15 standard folds' reading -- the cut 0.0024 behind the configuration in all 15 -- is now the reason not to.

**The rename reached the flag, not the labels of the configurations.** `--model facer|light` in `design_guide` and `train_model`,
`Facer(which="facer")`, `model_path` building `models/facer<ext>` for the published model; `design_check.csv` and
`e2e_facer_design{,_parts}.csv` were regenerated by their own modules and now carry the row label `facer`. The label
`facer_tuned` stays everywhere it names the *configuration* (`matched_search_folds.csv`, the `vs_crisprhal` arms,
`cost_facer.csv`), because there it is still exactly right and renaming it would mean editing published numbers.

**`WORKFLOW.md` is deleted** at the user's word -- the method is captured as a diagram -- and with it the two configuration-table
checks and the cross-document token rule that governed it. `PAPER_EDITS.md` takes that rule's place, so the audit still holds one
derivative document to the project's own numbers, and `README.md` links the new file where it linked the old one. The four
documents that remain are `PROGRESS_REPORT.md`, `README.md`, `CODE_MAP.md` and this log, with `PAPER_EDITS.md` as the fifth.

**The paper, marked not edited.** A fresh pass over the two live tabs placed **nine new ♄** (counted in the Doc after the
edit, not from the batch that made it): the label
"Default FACER" wherever it appears (Table 10, Table 11 and the caption), which is neither default nor a downloadable file; the
Discussion's offer of the "default and tuned configurations" as the pair a user chooses between; the Discussion sentence that
reads as an architecture claim, when equal tuning of crisprHAL 2 is the arm this project never ran; the Appendix's statement that
Family A is mainly a coding-strand or purine proxy "for E. coli", which is a CRISPRi result and contradicts the paper's own
Table 5; and three copy-editing errors. Every reason, with a suggested wording, is in `PAPER_EDITS.md`, which also lists the
twelve marks placed in earlier sessions whose reasons were never written down, as checks rather than verdicts.

**Audit. 3,907 checks, 0 mismatches** (3,905 before). Three checks went with `WORKFLOW.md` -- its cross-document token rule and
the two comparisons of its configuration table against the shipped metadata -- and five arrived: the same token rule applied to
`PAPER_EDITS.md`, the design check's rho, the full-block design-path cost at 100 kb for each shipped model (the figure the
documents quote beside the restricted one), and `facer_light`'s size in bytes. The six checks on what ships now read
`models/facer.json`, pin 4,000 trees and the learning rate, tie the tree count to stage 2's choice, and assert that the
learning-rate cut is not a file in `models/`. `--reproduce --only design-check` is green.

**Correction, same day (the user: "isn't crisprHAL 2 already searched by browne et al?").** Yes, and `PAPER_EDITS.md` entry 3
originally said the opposite -- it suggested the paper admit that equal tuning of crisprHAL 2 "was not tested here". Two things
were already on record and were not read before writing it: Browne et al. chose crisprHAL 2's learning rate, batch size, epochs,
input length and read-count cutoff by five-fold cross-validation, so "as released" means *at settings its authors chose*, exactly
as it does for FACER; and three nested searches of crisprHAL 2 on our own folds, which varied its architecture and regularisation
as well, lifted it by at most +0.0014 (claim 6's product-level row in `PROGRESS_REPORT.md`). What is actually missing is scale and
one split -- FACER's search was 200 draws plus a five-family mix at 97-157 draws per fold, and nothing has been searched on
crisprHAL 2's own train/test partitions, the split the head-to-head uses. The ♄ stays: the sentence still reads as an architecture
claim and still has the "comparable or surpassing" grammar. The entry now carries the above instead.

## 70. What is actually wrong with the fourteen older marks, and the architecture sentence fixed in the Doc (7 Dec; the user: "fix that sentence in the doc then. update paper edits to reflect changes, but more importantly point out what's wrong with the existing markers")

**The Doc sentence was edited, as asked.** The standing rule is mark-only -- the paper is the teammate's text and ♄ says "look at
this", so the prose is not rewritten from this side. The user lifted it for this one sentence. The Discussion's fourth paragraph now
reads "... can match or exceed the deep-learning configuration its authors chose. A nested search of crisprHAL 2's own
hyperparameters on our folds, varying its architecture and regularisation as well as its learning rate, raised it by +0.0014
(Appendix D.2), leaving FACER ahead, though no search of crisprHAL 2 reached the scale of the one behind FACER's own settings.", and
its ♄ is gone. Two `replaceAllText` requests on the report tab, one to drop the mark and one to replace the clause, because the
whole-sentence match spans text runs. Appendix D.2 already states the search and its two numbers, so the new sentence leans on the
paper's own appendix rather than on this repository.

**The teammate had already acted on three marks**, found by re-reading the Doc rather than by assuming the marks were untouched: the
"sourcesource" typo is fixed and its mark removed; the duplicated "in predictive performance" is fixed with the mark kept (the
6,232-to-412 claim it sits on is the actual question); and Table 10's row label "Default FACER" became "Untuned FACER" with the mark
removed. **That rename does not fix the defect** -- those settings (400 trees, depth 4, learning rate 0.05, 300 columns) were chosen
by one-knob sweeps before the 11 October freeze, so "untuned" is as wrong as "default"; XGBoost's own defaults are 100 trees, depth 6,
learning rate 0.3. Table 11's row and the prose sentence still carry the mark. The paper now holds **16 marks in the report tab and
four in the appendix**, counted in the Doc after the edit.

**The fourteen marks placed in earlier sessions, checked against the stored files.** The reasons had never been written down, so each
was re-derived from the file behind the sentence. `PAPER_EDITS.md` Part 2 now states the defect instead of the check to run.

- **Methods, the cross-validation sentence.** The stated protocol -- whole genes to one fold, guides outside genes in 100-kb blocks,
  three seeds "unless otherwise stated" -- is the protocol of Tables 3, 4 and 10, and nothing in the main text states the exceptions.
  Tables 2 and 9 are the published matrix on five random-row folds over five seeds (25 folds in `ablation_main.csv`;
  `interpret/representation.py`: "shuffled five-fold over rows, seeds 41 to 45"). Table 5 is one seed: the `seeds` column of
  `flank_scale_summary.csv` is 1 for every window arm, against 3 for the reach ladder of Table 4. Table 6 is LightGBM, not the
  XGBoost configuration the same paragraph describes, one fit per seed on the whole source screen. Table 7's two rows are five folds
  on one seed against fifteen folds on three.
- **Methods, the displacement sentence.** Accurate for the arm it describes (`flank_scale`, part `reach`: the protospacer, PAM and
  1 kb of flank are re-cut from the genome at the shifted position; guide-derived columns and labels untouched). The one qualification
  is that at 1 bp and 10 bp the re-cut windows overlap the true ones by more than 99%, so the retention there is near-arithmetic and
  the decay worth reading starts at 100 bp. Downgraded to a wording note.
- **Table 3 note, "the rest are detailed in Appendix E".** The pointer was dangling when the mark was placed; Appendix E exists now
  and its Table 3.1 lists all eleven families. **Clearable.**
- **Table 3 note, "most ... less than 0.02 ... whereas DNA thermodynamics and Family A".** The same file and protocol as Table 3
  (`ablation_paper_folds_summary.csv`, whole-gene folds, 3 seeds x 5) give supercoiling **+0.1363**, DNA shape **+0.1174**, nucleoid
  **+0.0651** and transcription **+0.0455**. All four are omitted from Table 3, all four beat every family it keeps except A and D
  (the largest kept is binding energetics, +0.0181), and two beat DNA thermodynamics itself (+0.0972). The sentence is true of the
  table and false of the measurement.
- **Table 6 note, "a high percentage of predictive performance was retained".** The eSpCas9 row's 87.9% divides the arriving rho on
  *all* target guides (**0.6891**) by the locally trained **0.7837**, and the target screen contains all 33,567 guides the model
  trained on. On the 25,922 guides absent from the SpCas9 screen the arriving rho is **0.6615**, or **84.4%** of the same
  denominator. The main text already quotes family A's increment on those guides (+0.1030) but not their retention, and the
  denominators are five random-row folds inside the target screen while the numerator is one fit scored on the whole screen.
- **Table 7 note, the human grouped cross-validation.** Three estimates exist and the sentence reports the smallest. Twin-grouped
  (identical protospacer, 3 seeds x 5 folds): **0.3063** to **0.3289**, **+0.0226**. Random-row (five folds, seed 41): **0.3819** to
  **0.4343**, **+0.0525**, and 49% of the human rows have a twin, so it leaks. Whole genes held out -- the protocol the Methods state
  -- gives **+0.0441** in the paper's own Appendix F.6.3 (0.2972 to 0.3413), nearly double the figure the sentence builds on; under
  human-fitted capacity Appendix F.6.1 has 0.4742 to 0.5011.
- **Table 8 note, "including Family A changed the direction", and the Discussion's conservation sentence.** No interval attaches to
  any row of Table 8. The project's only bootstrapped cross-kingdom intervals are on the shared-column arm
  (`kingdom_transfer_boot.csv`, test rows resampled 2,000 times): E. coli to human **-0.0465 [-0.0612, -0.0311]** and back
  **-0.0157 [-0.0323, +0.0009]**, the second already containing zero before family A is added to anything. `family_a_kingdom_transfer.csv`,
  the file the table comes from, carries a fourth arm the table omits -- base + A at human-fitted settings -- where human to
  E. coli is **-0.0091**: the sign change does not survive refitting the model on human.
- **Discussion, "deterministic transformations ... particularly useful when training data is limited".** Nothing here measures it.
  The matched comparison (412 candidate columns against 6,232) was only ever run at full size, where it is worth +0.00003, and
  `sample_complexity.csv` varies the training rows from 4,000 to 26,853 with the *model* changing, not the representation.
- **Discussion, "GC composition ... the most informative descriptor".** Supported against the purine and amino partitions (both about
  -0.001) and not against the four base fractions. The GC row's 200 nt cell is the best of a 33-cell search on seed 41
  (**+0.1063**, spread **0.0113** over its five folds) and was never replicated; the only cell replicated on seeds 42 and 43 is
  250 nt (**+0.1062**). On the matched coarse grid GC is **+0.1048** against the four fractions' **+0.1029**, a gap of **+0.0019**
  with per-fold spreads of **0.0108** and **0.0115**. The Results sentence is careful ("at a window length of 200 nt"); the
  Discussion's reads as a ranking over every descriptor.
- **Discussion, "flexibility, stability and structural properties".** The mechanism has been measured. Sequence-derived DNA shape
  (family I) is worth +0.1174 alone but **+0.0001** on top of family A, an interval of [-0.0014, +0.0016] over the same 15 folds
  with only 9 of them positive, while *measured* supercoiling (family K) is worth **+0.0238** [+0.0224, +0.0251] on top of it, on
  all 15 (`ablation_on_a_paper_folds_summary.csv`). The structural reading is not separable from composition, and the structural
  family that does add comes from data rather than from sequence. *(Corrected 23 December: this entry read +0.0018 and +0.0253,
  which were a random-row arm minus a whole-gene baseline -- see section 164.)*
- **Appendix E.4, "Family A was rebuilt at a genomic coordinate shifted by X bp".** The sentence describes a rebuild and the table
  under it is not one: `shift_null.csv` re-pairs stored family A rows to a circularly shifted position
  (`controls/family_a_controls.py`), which is why its smallest offset is 1 kb and it has no row below that. The rebuild-from-genome
  arm is the main text's Table 4.
- **Appendix E.6, "Table 3.5. GC strata of protospacer".** The old entry's reason was wrong: the appendix numbering is systematic
  (Table N for a section's main table, Table N.x for its sub-tables), so there is nothing to fix there. What the table does miss is an
  increment column, and the increment is what varies: family A is worth **+0.1277** in the lowest protospacer-GC stratum and
  **+0.0460** in the 0.55-0.60 stratum, which bears on the main text's "not merely acting as a proxy for protospacer GC" and is
  stated nowhere.
- **Appendix E.7, "Table 3.6. Controls".** Every number in it checks out against the teammates' files
  (`intergenic_orientation_controls_delta_ci.csv`, `reca_flank_summary.csv`, `asymmetry_replichore_summary.csv`,
  `flank_high_uniqueness_stratum.csv`). Two things remain: the main text never mentions TSS orientation, recA, the replichores or
  mappability, so the table is unreferenced; and the matched TSS row's interval contains zero while the unmatched row's does not, so
  the direction result needs both rows if it is used at all.

**Audit. 3,956 checks, 0 mismatches** (3,907 before). The 49 that arrived are a new module, `sgrna/paper/paper_marks.py`: every
number `PAPER_EDITS.md` states about a marked sentence, recomputed from the file it came from, because those numbers are in no other
document. Numbers the file quotes from the paper stay exempt (the defect being reported is that the paper says them), and the human
and control figures that live in the teammates' files are quoted from the paper and named, not recomputed here.

## 71. `facer_light` is dropped; the frozen baseline ships again as `facer_default` (7 Dec; the user: "we've decided to temporarily drop facer light, as it's not a very large improvement and is less accurate. re-instate the frozen baseline as facer default and drop facer-light altogether, keeping only a brief mention in the cost section")

**What ships.** Two files again, and they are the pair the paper's Discussion describes: `models/facer.{ubj,json}`, the tuned
configuration `d099x` verbatim (450 columns, 4,000 trees, depth 5, learning rate 0.0127; 10,454,987 bytes), and
`models/facer_default.{ubj,json}`, the frozen baseline `champion` verbatim (300 columns, 400 trees, depth 4, learning rate 0.05;
683,106 bytes). `models/facer_light.{ubj,json}` (351,942 bytes) is deleted. The flag is `--model facer|default` in
`design.train_model` and `design.design_guide`, and `train_model`'s `NAMES` maps each shipped name to the row of
`tune_configs.json` that justifies it (`facer` to `d099x`, `default` to `champion`), so neither file can drift from its own search.

**Why.** The cost cut bought 1.51x less scoring cost for rho 0.7062 on the 1,204 sealed genes against the baseline's 0.7073 -- a
difference of -0.0010 [-0.0029, +0.0010], which those genes cannot resolve, but a point estimate that is behind. The user's call:
not a large enough improvement to carry a third released file, and less accurate.

**The byte-identity control, which is why the earlier measurements still apply.** Refitting `champion` through
`design.train_model` reproduces the artefact that shipped before section 67 exactly -- 683,106 bytes, sha256
`189840dc86e6ee398e2560b731d61a3718fc229f390bfa0c741d8b62b337e194`, the same 300 columns and medians -- so every `facer_default`
number measured before 6 December describes this file and not a sibling of it. The two artefact-dependent measurements were re-run
anyway, so the labels in the result files are produced rather than edited by hand: `design_check.csv` (300 columns kept of 6,517,
20 of them split on by no tree, scores identical by three routes and unmoved by random values in the unsplit slots, rho 0.892
against the measured score of the 600 training guides it checks) and `e2e_facer_design.csv` with its parts file.

**The design path, re-measured for both shipped models.** At 100 kb, each model building only its own columns: `facer_default`
0.0048 ms per guide against crisprHAL 2's 1.214 (252x) and `facer` 0.0221 (55x), where the full 6,517-column block costs 0.0232
and 0.0411 in the same run. The prediction is 6.6% of the default model's design path and 44.3% of the published model's, which is
why the restricted featuriser helps the small model most -- and why the figure to compare on equal terms is 55x, not 252x.

**Where the dropped configuration's numbers live.** The cost section of `PROGRESS_REPORT.md` keeps one statement of what those
settings bought (300 trees at depth 3, learning rate 0.12: rho 0.7062 against 0.7073, 1.51x cheaper), `results/RESULTS.md` records
that it shipped on 6 December and was withdrawn on 7 December, and sections 66 and 67 above stand as the record of the search and
of the day it shipped. Nothing was removed from `results/`: the `tune_cheap_*.csv` files are all still there, and the
configuration is now a measurement rather than a file.

**Everything that moved.** Code: `design/train_model.py` (`NAMES`, `PAPER`, `settings`, the flag, the docstring),
`design/design_guide.py`, `design/check_design.py`, `cost/latency.py`, `paper/report_checks_R6.py` (the shipped-model block pins
400/d4/lr0.05/300, 683,106 bytes and the sha256, and that `facer_light.{ubj,json}` do not exist; two checks were added for the
sealed-gene figures the cost section now quotes), `paper/paper_numbers_D.py` [D20], and the headers of `tuning/tune_cheap.py` and
`paper/verify_numbers.py`. Documents: `README.md`, section 1.6 of `Runjia/README.md`, `models/NOTICE.md`, the cost table and two
paragraphs of `PROGRESS_REPORT.md`, two rows of `results/RESULTS.md`. Results regenerated: `design_check.csv`,
`e2e_facer_design.csv`, `e2e_facer_design_parts.csv`; `cost_facer.csv` needed nothing, because its rows are configurations rather
than shipped names.

**The paper.** Two marks were cleared in the Doc on the user's instruction -- the Methodology displacement sentence and the Table 3
pointer to Appendix E (entries 2 and 3 of Part 2 in `PAPER_EDITS.md`). The Discussion's trade-off sentence ("The default and tuned
configurations show a trade-off...") is true again now that the released pair is the baseline and the tuned configuration, so the
mark this project put on it is void; the Doc edit that removes it was refused by this session's permission classifier and is left
for the user. Counted in the Doc at 13:48, the marks stand at **11 in the report tab and four in the appendix**: three came off
between 12:30 and 13:48 without the sentence changing, which is recorded in `PAPER_EDITS.md`.

**Audit. 3,962 checks, 0 mismatches** (3,956 before). The net six: `report_checks_R6`'s shipped-model block, rewritten to pin the
default model's trees, depth, learning rate and columns, its 683,106 bytes, its sha256 and that `facer_light.{ubj,json}` are gone;
two new checks for the sealed-gene figures the cost section now quotes (rho 0.7062 and 0.7073); and [D20]'s `facer_light` rows
re-pinned to `facer_default`, including the ratio band (200 to 300, where the light model's was 200 to 400).

## 72. The exception tables re-measured on three seeds, the repeat count measured to ten, and intervals on the transfer table (7 Dec; the user: "for the tables that aren't using the 3-seeds standard, re-measure and update their numbers to be on 3 seeds instead of repeatedly claiming exceptions. why 3 actually, and not 5 or 10 or something? ... for the transfer to c. rodentium and that human table, update the numbers with ones that compare under the same protocol. add in the CI's too. run that test you mention")

Four tables were measured on a protocol the paper's Methods sentence does not describe (`PAPER_EDITS.md`, Part 2 entry 1). Three
are now on the standard one, the fourth is a deliberate departure with a reason, and the repeat count itself was measured instead
of argued.

**Why three seeds (new part `seed-count` of `interpret/flank_scale.py`).** Noshay et al. specify five-fold CV and no repeat of it,
so their "five" counts folds, which this project also uses; three seeds is three times their replication, not three fifths of it.
The headline contrast (family A over the 20-mer under the same 300-column selection, whole genes held out) was then run on ten
partitions, seeds 41-50: eight fresh partitions, 80 fits, 44 min on three threads, with seeds 42-43 read from `flank_scale.csv`
and seed 41 refitted as a control that reproduces its stored rows to 1e-12. `results/flank_seed_count.csv` and
`flank_seed_count_summary.csv` (one row per S = 1..10: the gain, its spread over folds and over seed means, and a 95% interval
computed each way). The gain stays within 0.1606-0.1612 at every S, a spread of 0.0006; the fold interval is +-0.0155 at one
seed, +-0.0054 at three, +-0.0049 at five and +-0.0030 at ten; the between-seed sd over all ten seeds is 0.00080 against a fold
sd of 0.01057, 13.2x larger. So one seed is the only inadequate choice, and past three the return is small and slow (10% measured
narrowing from three to five, 45% from three to ten, at 1.7x and 3.3x the fitting cost).

**Table 5, the composition sweep: three seeds, and five windows that were only ever a search.** Parts `window` and `partition`
were re-run on seeds 42 and 43 (18 + 28 arms), and part `window` was extended from the nine coarse GC windows to the 14 of
`PARTITION_WINDOWS`, because the five finer ones (75-400 nt) existed only as seed-41 cells of the asymmetric search -- a search
may explore on one partition, but the paper's Table 5 reads its cells as a ranking. Every cell of that table survives the
re-measurement: GC's best window is 200 nt at +0.1062 [+0.1008, +0.1115], the four nucleotide fractions peak at 250 nt at
+0.1027, purine and amino span -0.0006 to +0.0006 with every one of their 28 intervals containing zero, the plateau is exactly
150-500 nt, and 5,000 nt is +0.0423. What the re-measurement adds: the maximum is **not** separable from 250 nt (+0.0005
[-0.0004, +0.0013], 10 of 15 folds), the two GC columns recover 66% of the whole family's gain, and GC beats the four fractions
at eight of the nine windows they share with intervals clear of zero (+0.0024 to +0.0041; +0.0008 [-0.0008, +0.0025] at 1,000
nt), which is the half of `PAPER_EDITS.md` entry 9 that had never been measured.

**Table 6, the transfer table: paired on the same held-out rows, in all three directions.** `compare/transfer.py --retention`
now carries the table: the target's guides are split into grouped folds, the local model is fitted on the other four, the
arriving model is one fit on the whole source screen, and both are scored on the same held-out rows, three model seeds x five
folds, the XGBoost champion on both sides (`results/transfer_retention.csv`). E. coli SpCas9 -> eSpCas9 87.9% [87.8, 88.0];
-> C. rodentium 91.5% [90.9, 92.2]; back 89.2% [88.8, 89.6]; and -- the row the paper does not have -- eSpCas9 restricted to the
5,184 guides per fold absent from the SpCas9 library, 85.0% [84.7, 85.2]. The unpaired figures these replace (87.9, 91.1, 88.7)
are within half a point in every row, so the re-measurement confirms the table and supplies what it lacked: an interval, a
like-for-like denominator, and the separation of the shared guides, which is worth 2.96 points [2.67, 3.24] of retention (entry
5). Family A's share of the arriving rho is +0.0950, +0.0725 and +0.1423 in the three directions and +0.1031 [+0.1009, +0.1053]
on the unseen eSpCas9 guides, which confirms the paragraph's own +0.103 exactly; without it the same transfers keep 87.4%, 88.7%
and 88.2%, so the flank features raise retention rather than merely surviving it.

**Table 7, the human ladder,** was put on one protocol earlier the same day (section 71's companion work): three designs, three
seeds x five folds each, `results/human_protocol_compare.csv`; entry 6 of `PAPER_EDITS.md` carries it and withdraws its own
suggestion.

**Tables 2 and 9 keep their partition, and this is now stated once rather than left as an exception.** They run five seeds, which
is more replication than the Methods sentence promises; the random-row five-fold partition is the design of the matrix's own
paper and of the program Table 9 compares against, so re-partitioning by gene would make the comparison incomparable rather than
stricter.

**The scarce-data test the Discussion needed** (`interpret/representation.py --scarce`, `results/representation_scarce.csv`):
the 412 portable columns against all 6,232 on nested subsets of each fold's own training pool, same 25 folds. At 4,000 training
rows the 412 lead by +0.0076 [+0.0052, +0.0099] (0.4906 against 0.4831, 21 of 25 folds), at 8,000 they are level (+0.0007
[-0.0021, +0.0035]) and on the whole 11,104-row pool they lose (-0.0022 [-0.0044, +0.0001]). The mechanism is the selector:
both arms take 300 columns, so the portable arm ranks 412 candidates and the full arm 6,232.

**What is still on one seed** is now written out once, in Appendix C0 of `PROGRESS_REPORT.md`, with the reason for each: the
crisprHAL head-to-heads (21 min a fit), the searches (whose winners are replicated), the three `headtohead` layer increments
(an hour of fitting, not run), and single controls that state their own uncertainty.

**The displacement ladder** (part `displacement`, the arms `family A shifted S`) was the last one-seed table in
`flank_scale.csv`; on seeds 42 and 43 it keeps 68% [66, 69], 57% [55, 59], **31%** [29, 34] and 6% [3, 8] of the aligned gain at
100 bp, 300 bp, 1 kb and 3 kb (the 1 kb figure was 32% on seed 41), and from 10 kb out every interval contains zero. All 70 arms
of `flank_scale.csv` now have three seeds, which the audit pins.

**Everything that moved.** Code: `interpret/flank_scale.py` (the new part `seed-count` with `run_seed_count`,
`seed_count_folds` and `summary_seed_count`; part `window` extended to the 14 GC windows; `summary()` gained `gain_lo`/`gain_hi`),
`compare/transfer.py` (`--retention`, `--source`, `--source-genome`, `--seeds`), `compare/human_shape.py` (`--protocols`),
`compare/family_a_by_organism.py` and `cohorts/curated_ablation.py` (intervals on every row), `interpret/representation.py`
(`--scarce`), `paper/figures_paper.py` (panel b of Figure 1 on 15 folds), `paper/hooks.py`, `paper/reproduce.py` (three new
cases), and the audit modules `paper_numbers_B`, `paper_numbers_D`, `paper_marks`, `report_checks_R1`, `R5`, `R8`. Documents:
`PROGRESS_REPORT.md` (the transfer table and its three readings, the 14-window ladder, the scarce-data paragraph, the human
ladder, Appendix C0's "How many repeats, and why three", "A search is not a table" and the inventory of what is still on one
seed), `results/RESULTS.md` (four rows added or rewritten), `PAPER_EDITS.md` (entries 1, 5, 6, 8 and 9 rewritten; Part 5 added
with the cell-level replacements, read against the Doc at 17:16). New result files: `flank_seed_count.csv`,
`flank_seed_count_summary.csv`, `transfer_retention.csv`, `representation_scarce.csv`, `human_protocol_compare.csv`.

## 73. The layer increments on three seeds, and five marks cleared in the Doc (7 Dec; the user: "do the headtohead layer increments on 3 seeds too. remove markers from the docs where appropriate, if they've been addressed by this set of runs")

**The last one-seed table.** `compare/headtohead.py --run --arms curated_all curated_flank curated_local curated_longrange
curated_matched` on seeds 41, 42 and 43 (51 new folds, about 15 minutes; two of the arms had only three of their five folds at
seed 41). The three layer increments, paired per (seed, fold) over 15 folds and ahead in all of them: near-cut sequence
**+0.0744** [+0.0706, +0.0783], out to crisprHAL's ±189/166 nt span **+0.0538** [+0.0506, +0.0570] more, the 50-1,000 nt windows
**+0.0345** [+0.0318, +0.0371] more, together +0.1627 [+0.1577, +0.1678]. The seed-41 figures they replace were +0.074, +0.055
and +0.035, so the decomposition is unchanged and now has intervals; the near-cut arm's missing two folds are filled, so the
caveat that went with it is gone. The decision-scale figures hold exactly: the expected pick of ten candidates moves from the
**69.6th to the 75.9th** percentile, a paired +6.28 points [+6.01, +6.55]. The module writes to the main project's `results/`
(`config.RESULTS`, which `run_ext.sh` does not redirect), so the file was copied into the fork afterwards; `published_rows`, the
row-equalisation arm no document quotes, is left at one seed and the audit pins that it is the only such arm. Two older checks moved with the new folds: the near-cut arm of the matched-span table (Part 5 of the report) is now five folds at seed 41 rather than three, 0.6194 ± 0.0097 against crisprHAL 2's 0.6971 on the same folds (-0.078, where the three-fold figure was 0.6178 and -0.076), and a stale guard on an 8-row mean of `curated_flank` (0.7072) became the 15-fold 0.7077.

**Five marks cleared in the Doc** (report tab, `replaceAllText` on the mark prefix alone; re-read afterwards and the two tabs are
identical once every remaining mark prefix is dropped). They are the sentences this round of runs answered: the Table 6 retention
sentence, the Table 7 +0.0226 sentence, the Discussion's "deterministic transformations" sentence, the Discussion's "most
informative descriptor" sentence, and the trade-off sentence that had been void since `facer_light` was dropped. The report tab
now holds **six** marks and the appendix four. `PAPER_EDITS.md` Part 6 records each one with what answered it, and says why the
Methodology protocol sentence keeps its mark: three of its four exceptions are gone, but the published-matrix tables still use a
partition the main text does not name.

## 74. Tables 5 and 6 rewritten in the Doc, and the protocol exception stated once (7 Dec; the user: "update the paper doc's table 5 and 6 with the new numbers. make 1 disclaimer for the published-matrix tables")

The third and fourth exceptions to mark-only, on the user's instruction. Every cell of the paper's Tables 5 and 6 was replaced
with the three-seed measurement of §72, and the protocol sentence in Methods now names its own exception, so the paper no longer
has to carry one per table.

**How the edit was made.** `read_doc` on the live Doc, then the cell ranges of both tables computed from the returned JSON and
issued as `insertText` + `deleteContentRange` pairs in descending index order (insert before the paragraph mark, then delete the
old run, so each cell keeps its Times New Roman 12 formatting), followed by four `replaceAllText` requests restricted to
`tabsCriteria: ["t.w0yjtbzcwu02"]` so the three archived drafts of the same paragraphs were left alone. The batch was guarded by
`writeControl.requiredRevisionId`; the first attempt was **rejected** because the teammate's revision had moved since the read,
and a block-level diff of the two reads showed their edit touched neither live tab's text, so the recomputed indexes were
identical and the batch applied unchanged on the second attempt. A block-level diff after the write shows exactly four changed
blocks in the report tab and none in the appendix.

**Table 5.** GC `+0.106` → `+0.1062 [+0.1008, +0.1115]`; the four-base row `+0.103` → `+0.1027 [+0.0973, +0.1081]`; the two
`≈ 0` cells now carry the span of their own 14 arms (purine `−0.0006 to +0.0002`, amino `−0.0006 to +0.0006`, recomputed from
`flank_scale_summary.csv` for the cell rather than quoted from the combined figure in the report, which covers both families at
once). The window lengths (200 nt, 250 nt) and the surrounding text were already right and were not touched.

**Table 6.** All twelve cells replaced with the paired figures of `transfer_retention.csv`
(`0.6936 / 0.7888 / 87.9% [87.8, 88.0] / +0.0950 [+0.0918, +0.0983]`;
`0.6984 / 0.7630 / 91.5% [90.9, 92.2] / +0.0725 [+0.0646, +0.0804]`;
`0.6289 / 0.7051 / 89.2% [88.8, 89.6] / +0.1423 [+0.1327, +0.1520]`), and the two numbers the paragraph below repeats from the
table with them: `Δρ = +0.149` → `+0.1423`, and the absent-guide sentence's `+0.103` → `+0.1031 [+0.1009, +0.1053]`, which also
gained the retention on those guides (85.0% [84.7, 85.2]) because that is the figure the shared-library limit turns on.

**The disclaimer.** One sentence added after "This was repeated across three random seeds unless otherwise stated.": that every
analysis of the published feature matrix (Tables 2 and 9, and Appendix Table 3) keeps that matrix's own protocol of shuffled
five-fold cross-validation over rows repeated across five random seeds, since re-partitioning those folds by gene would make the
comparison with the published model incomparable rather than stricter. `PAPER_EDITS.md` entry 1 suggested replacing "unless
otherwise stated" with that exception; the phrase was **kept** instead, because the crisprHAL 2 head-to-heads behind Tables 10
and 11 are still one seed by design (21 minutes a fit; Appendix C0 of the report lists them), so the sentence would over-claim
without it. With the exception stated, that sentence's ♄ came off: the report tab now holds **five** marks and the appendix four.

## 75. The fourth transfer row in the Doc, and one local clone instead of two (7 Dec; the user: "add it as a row. also update paper_edits. and you can probably commit everything to the fork and delete the cloned folder--it's going to end up being the samething as the main repo anyway")

**The row.** Table 6 of the report tab now has four rows: the eSpCas9 transfer scored on the guides the source model never saw
sits directly under the eSpCas9 row, `0.6664 / 0.7843 / 85.0% [84.7, 85.2] / +0.1031 [+0.1009, +0.1053]`, so the shared-library
inflation that §72 measured (2.96 points [2.67, 3.24] of retention) is visible in the table rather than only in the sentence
below it. `insertTableRow` leaves five cells on the document's default style, not the table's, so the inserted text was set to
Times New Roman 12 and the four numeric cells centred to match. The paragraph's "all three transfer experiments" became "every
row above", because the new row is the first row's transfer on a subset of its own test rows and not a fourth transfer; the
sentence quoting the same two figures stays, since it carries the one thing the row label cannot -- that the subset is the 25,922
guides absent from the SpCas9 screen. A block diff of both live tabs shows the one added row and the one changed paragraph.

**One local clone.** The shared repository was cloned beside the fork so that `mirror_to_shared.py` had somewhere to apply the
change set; everything in it has been pushed, so the clone was removed on the user's instruction and the mirror now begins with a
fresh `git clone https://github.com/smal-boi/RSI-Crispr.git ../RSI-Crispr` (`CODE_MAP.md` says so where it describes the tool).
Nothing was lost: the clone's branches (`main` at the mirror commit, `docs/add-readme`) both matched their remotes, there were no
stashes and no uncommitted change, and the teammates' 54 `folds_*` files live in the shared repository's own history, which the
mirror has never touched. Two things in it were untracked by `.gitignore` and existed nowhere else, so they were moved to
`archive/from-shared-clone/` in the project rather than deleted: `ecoli models comparison/` (45 files, 40 MB -- the fitted
selectors, champions and per-seed results of the four August model families, regenerable from
`archive/baseline_ecoli_sgRNA_model.py`) and an 11 MB `ecoli_genome.gb`.

## 76. `PAPER_EDITS.md` holds only what the paper still needs, and the old copier is deleted (7 Dec; the user: "delete it. also, take out sections of paper_edits that have already been completed")

**`sync_to_shared.sh`** is gone from the project root. `mirror_to_shared.py` replaced it on 27 November (section 42) and the copy
at the root was the last thing pointing at the old way of working -- the shared repository nested inside the working folder, a
copier that wrote stale mirrors and never deleted. Two documents described it and now describe the mirror instead: `CODE_MAP.md`
where it names the supported tool, and the project's own root README (not in this repository), whose folder map still listed the
script and the nested `RSI-Crispr/` clone that section 75 removed.

**`PAPER_EDITS.md` went from 600 lines to 252.** Eleven sections whose defect no longer exists were taken out and replaced by one
**Closed** table at the top of the file: for each, what it was about, what happened to it, and what -- if anything -- is still
worth adding on its account. The entries removed are Part 1 entries 2 and 3, Part 2 entries 1, 2, 3, 5, 6, 8 and 9, the
cell-level replacement list of Part 5 that has now been applied, and Parts 6 and 7, whose record of which marks came off and
which cells changed lives in sections 73, 74 and 75 of this log. What stays is an entry for each of the nine live marks (Part 1
entries 1, 4 and 5 and Part 2 entries 4, 7, 10, 11, 12, 13 and 14), the three defects that lost their mark but not their defect
(Part 4), the consistency question nobody has marked (Part 3), and the two items of the replacement list that are still open:
Table 7's third human design and the figure for the appendix's empty Figures heading.

The entry numbers were **not** renumbered, because this log, `PROGRESS_REPORT.md` and `sgrna/paper/paper_marks.py` all cite them;
the gaps in the numbering are the closed entries, and the file says so. The pins in `paper_marks.py` for the four closed entries
it covers (1, 5, 6 and 9) were kept and labelled `(closed)` so the figures behind the new table stay audited, which its docstring
now explains.

**A consequence of section 75, found while re-running the audit here.** Five audit modules read a teammate's files from
`config.ROOT / "RSI-Crispr"` -- Jacky's orientation and cross-kingdom tables (R4, R5, R7, R8) and the teammate's human
gene/random-partition folds `folds_hdisc_grp_*` (R5) -- and each of those checks is guarded by `if ... exists()`, documented as
"skipped when absent". With the shared repository no longer checked out beside the fork, they are absent, so the audit now runs
**4,287 checks instead of 4,351**: 64 teammate checks are skipped and nothing in the output says so. The audit is still green on
everything it runs, and the numbers themselves are unchanged -- they are quoted in the report from the teammates' files and
recomputed only when those files are there -- but a silent reduction in an audit is the kind of thing this project does not
leave standing. Cloning the shared repository beside the fork restores them; whether to do that, keep a local-only copy of the
ten or so CSVs at that path, or make the skip print a line of its own, is the user's call and is not decided here.

## 77. The audit says when it skips, and `PAPER_EDITS.md` is cut to one entry per mark (7 Dec; the user: "do 1. also read through the report again and update paper edits to have the minimum necessary amount of information")

**The notice.** Option 1 of the three at the end of section 76. `verify_numbers.main()` now prints, immediately above its totals,
a NOTE whenever `<project root>/RSI-Crispr` is not checked out: that the teammates' files are absent, that every check reading
them is skipped, which modules those are (Jacky's orientation and cross-kingdom tables in R4, R5, R7 and R8; the teammate's
`folds_hdisc_grp_*` human partition folds in R5), how many checks that was when the notice was written, and the `git clone` that
restores them. The guards themselves are unchanged -- they are `exists()` tests with a bare `continue`, and silence was the whole
problem. Verified by running the audit: the NOTE prints above `4287 checks, 0 mismatches`.

**The re-read.** Every ♄ in both live tabs was extracted from a fresh `read_doc` and matched against its entry: nine marks at
22:05 on 7 December, five in the report tab (Table 11's first row, the sentence under Table 11, the Table 8 note, the Discussion's
mechanism sentence, the Discussion's cross-kingdom sentence) and four in the appendix (E.4's shift sentence, Table 3.5, Table 3.6,
F.5.1), which is exactly the nine the file accounts for. Two things the re-read corrected: the second Table 11 mark is on the
**sentence under the table**, not the caption, which that entry's title had said; and Appendix E.4's sentence is missing its
offset altogether -- it reads "shifted by  bp" -- which is now part of the entry. The three unmarked defects were confirmed still
present word for word, and Table 10's row still reads "Untuned FACER".

**The trim.** `PAPER_EDITS.md` goes from 252 lines to 195, and from four Parts to five headings: the nine marks, the unmarked
defects that remain, the one thing to decide, what is still worth adding, and Closed. Each marked sentence now carries its quote,
two or three sentences of what is wrong with the number that settles it, and one suggested wording -- the long alternative
readings, the "not an error" asides and the history of each mark are gone, since the log holds the history and
`PROGRESS_REPORT.md` holds the measurements. The entry numbers are still the original ones.

## 78. The four marks whose defect was a missing number, fixed in the Doc (7 Dec; the user: "fix the number ones in the doc")

The fifth exception to mark-only. Each of these was a sentence or a table that the project's own stored files could complete, so
each was completed rather than marked, and the three that carried a ♄ lost it: **six marks remain, three in the report tab and
three in the appendix**.

| entry | what went into the Doc | recomputed from |
|---|---|---|
| Part 2, entry 4 (Table 3 note, already unmarked) | a sentence saying the four families not shown are larger than every family shown except Family A and DNA thermodynamics, two of them larger than DNA thermodynamics as well: supercoiling **+0.1363**, DNA shape **+0.1174**, nucleoid **+0.0651**, transcription **+0.0455**, with a pointer to Appendix E.2 | `ablation_paper_folds_summary.csv`, `gain_same_selection`, which is the column Table 3's own Δ reports |
| Part 2, entry 7 (Table 8 note) | a fourth row, *guide-derived baseline + Family A (settings fitted on human)*, Human → *E. coli* **-0.009** and no value in the other direction, and a sentence saying the sign change is not robust and that every value in the table is a point estimate without an interval | Jacky's `family_a_kingdom_transfer.csv`, arm `base+a_flank_human_fitted` (-0.009148; the three rows the table already had match it to the digit: -0.048872, -0.010132, 0.041768, 0.108320, 0.021971, 0.016511) |
| Part 2, entry 10 (Discussion) | the hypothesis kept, and what was tested added: sequence-derived flexibility and shape add **+0.0001** on top of Family A, so composition and structure cannot be separated here, while measured supercoiling adds **+0.0253** | `curated_joint.csv` against `ablation_paper_folds_summary.csv`: 0.709243 and 0.732709 against a_flank's 0.707398 |
| Part 2, entry 13 (Appendix Table 3.5) | a Δρ column -- **+0.1277**, +0.0752, +0.0595, **+0.0460**, +0.0580 down the strata -- and, in the Results paragraph on protospacer GC, one sentence saying the gain is concentrated in AT-rich protospacers | `gc_strata_ablation.csv`, baseline against a_flank in each stratum |

**The file for entry 7 had to be fetched back.** `family_a_kingdom_transfer.csv` is Jacky's, and it lived only in the shared
repository that section 75 removed, so the number behind the new row could not be recomputed from this machine -- the audit's own
NOTE (section 77) says as much. Rather than write an unverifiable figure into the paper, the file was fetched from the shared
repository through the GitHub API into the session scratchpad, read there, and the Doc edit made only after the three rows the
table already held were confirmed to the digit. Nothing was copied into either repository, and the audit still skips those checks.

**Mechanics.** Two guarded batches per tab, index-based requests before any `replaceAllText` so the text edits could not shift a
table start, and the inserted cells restyled to match their neighbours (`insertTableRow` and `insertTableColumn` leave cells on
the document default: Times New Roman 12 and centred in the report's Table 8, Times New Roman with a bold header in the
appendix's Table 3.5). A block diff of both live tabs shows the one new row, the one new column, the four changed paragraphs and
nothing else. `PAPER_EDITS.md` is down to 142 lines: five entries for the six remaining marks, two unmarked defects, the one thing
to decide, two things still worth adding, and fifteen Closed rows.

**Both new paper numbers are pinned in the same edit that wrote them.** `paper_marks.py` entry 13 now recomputes all five strata
of the new column, not only the two extremes (74 checks, 0 mismatches), and `report_checks_R5` gained a pin for Table 8's fourth
row inside the guarded Jacky block, so it is recomputed whenever the shared repository is beside the fork and reported as skipped
by section 77's NOTE when it is not. The pins of the entries this section closes (4, 10 and 13) stay where they are, labelled
`(closed)` like 1, 5, 6 and 9 before them.

## 79. Two markers in the Doc: ♄ for wrong, 🜸 for written from this side (7 Dec; the user: "never fix the wording ones, only mark them out. the report needs to be human written. if there's anything in the report/appendix that's AI-written, mark them with a 🜸. update paper_edits to only contain outstanding necessary changes and their explanations")

**The standing rule, from here on.** Wording in the paper is never fixed from this side -- it is marked and left for a person,
because the report has to read as human-written. Numbers, cells, rows and columns are still corrected in the Doc when the user
asks for it; prose is not. The four edits of section 78 were made before the rule was stated, and the two of them that are prose
are now marked rather than reverted, because reverting would throw away a correction the user asked for.

**Every passage written into the live tabs from this side now carries 🜸** (U+1F738, alchemical marcasite), the way a wrong or
questionable sentence carries ♄. Thirteen marks in twelve places, twelve in the report tab and one in the appendix: the Methods
disclaimer (section 74), the Table 3 note sentence, Table 5's two "≈ 0" cells, the protospacer-GC sentence, Table 6's added row
label, the two edits in the paragraph under Table 6, Table 8's added row label, the Table 8 note clause, the Discussion's
mechanism clause, the two Discussion sentences on architecture (section 70), and the Δρ header of Appendix Table 3.5. The marker
sits immediately before the words it covers, so a mark inside a sentence covers the clause and not the sentence. A fresh
`read_doc` lists thirteen 🜸 and the six ♄ untouched.

**What is not marked, and why.** A number that replaced a number in a cell that already existed carries no authorship: every cell
of Tables 5 and 6, the two figures the paragraph under Table 6 repeats from the table, and the five increments of Appendix
Table 3.5 are measurements the user asked to have put there. The two whole rows and the one whole column added from this side are
marked at their label or header, which is the only prose in them. `PAPER_EDITS.md` says this in as many words, so the choice is
visible and reversible in one pass.

**`PAPER_EDITS.md` is now outstanding work only**, 144 lines: the six ♄ entries, the thirteen 🜸 passages with what each needs,
the two unmarked defects that remain, and the one inconsistency to decide (the flank-GC decile, computed twice with different
answers). The Closed table and the records of what was changed when are gone from it -- sections 70 and 72 to 79 of this log hold
that. Two optional improvements that the file used to carry are recorded here instead so they are not lost: **Table 7 could take
the third human design** (locus-grouped at 10 kb, +0.0182 [+0.0108, +0.0255], the strictest partition this fork can build, beside
the +0.0480 and +0.0226 it already shows), and **the appendix's Figures heading is still empty** although the figure that belongs
there, the offset ladder beside the window ladder on three seeds, is `results/figures/p_fig1_reach.pdf`.

## 80. Intervals in Table 8, and two marks withdrawn as reading artefacts (8 Dec; the user: "mark the two unmarked ones too. put intervals for table 8. you may see certain grammatical errors, that is because of suggestions on google docs, don't worry")

**The teammate rewrote all thirteen 🜸 passages in their own words and took the marks off**, which is what the marker was for.
Counted in a fresh `read_doc`: **no 🜸 anywhere in either live tab**, and the ♄ left at four in the report tab and three in the
appendix. The rewrites are theirs -- Table 6's second row is now "E. coli SpCas9 → E. coli eSpCas9 (only guides out the SpCas9
library)", Table 8's fourth row "Guide-derived baseline + Family A (fitted on human)", "in all rows" for "in every row above" --
and the Table 3 note sentence was dropped rather than rewritten. Nothing from that pass is outstanding, so the 🜸 inventory is
gone from `PAPER_EDITS.md`.

**The two unmarked defects.** One is now marked: the 6,232-to-412 sentence carries a ♄ (one `replaceAllText`, one occurrence), and
it is entry 15 of `PAPER_EDITS.md`. The other is **withdrawn**: the "spliced" reconstruction sentence in the Methodology is one
sentence with a pending suggestion inside it, which the connector returns inline -- both the inserted words ("can be used to
reconstruct ") and the words the suggestion would delete ("corresponds uniquely to each possible nucleotide. Using this ",
" was inferred and reconstructed"). The user said this would happen before it was found. A second claim of section 79 goes with it:
**Appendix E.4's sentence is not missing its offset** -- the number sits in an `equation` paragraph element, which a text dump
returns empty, so "shifted by  bp" was an artefact of how the Doc was read and not what the page says. Entry 12's other half, that
Table 3.3 re-pairs stored rows instead of rebuilding them, stands.

**Table 8 now carries intervals on its first row, and says why only that row has them.** The bootstrap this project owns is on the
6,216 columns the two published matrices share, and on the human side those columns carry no family A, so the baseline arm is the
only one of the four that can be resampled: `kingdom_transfer_boot.csv`, 2,000 resamples of the test rows, three seeds' predictions
averaged, 95% percentile ends. The first row's two cells were replaced by that run's own pairs -- **−0.046 [−0.061, −0.031]** and
**−0.016 [−0.032, +0.001]** -- rather than keeping the aligned-flank point estimates and attaching our ends to them, which is the
defect entry 5 reported in reverse. The figures move by 0.003 and 0.006 and the reading does not change; `PROGRESS_REPORT.md` has
quoted this pair since 16 October. One sentence was added to the caption, marked 🜸: the interval definition, and that the Family A
rows are single fits and carry none. Two `deleteContentRange`/`insertText` pairs in descending index order, both cells restyled to
Times New Roman 12, and the fourth row's two numeric cells restyled with them -- they had been left on the document default, Arial
11, since the row was added.

**Two new marks in Appendix F.3, found while placing the intervals.** The appendix prints "Bootstrap CI (shared-column transfer,
17,421 human guides, 2,000 resamples): E. coli → Human: −0.048 with CI [−0.062, −0.033] Human → E. coli: −0.056 with CI [−0.073,
−0.038]". No arm of `kingdom_transfer_boot.csv` is that negative, under either setting, and the human → *E. coli* interval contains
zero where the appendix has it excluding zero by a wide margin; both committed versions of the file, 16 October and 23 November,
hold the same four arms, so it is not quoting an older version either (entry 16, pinned in `paper_marks.py`: the file's most
negative arm, how many arms exclude zero, and that this one's upper end is above zero). The second mark is the provenance row above
it, "Aligned-flank transfer file (used in Table 8 of report) | -0.0489 | family_a_kingdom_transfer.csv", which was true until this
session's edit and now names the wrong file for the first row (entry 17). Both are marked, not fixed: they are prose and numbers in
a teammate's appendix section.

**One stale claim of this project's own, corrected.** `PROGRESS_REPORT.md` said the fork's copy of `kingdom_transfer_boot.csv`
"holds only the two `human_fitted` rows". Both copies hold all four arms and are byte-identical; the fork's gained the two champion
rows in 987d661 on 23 November. This is the class of error the 7 December rule was written for -- a claim about where a number
lives is itself unaudited -- so the place was read before the sentence was rewritten.

**`PAPER_EDITS.md` is 189 lines**: nine ♄ entries (1, 4, 11, 12, 14 and the new 15, 16, 17), the one 🜸, a paragraph on reading
the Doc through pending suggestions and equation elements, the three Table 8 rows that still carry no interval and the two ways to
close that, the flank-GC decile to decide, and a Withdrawn table for the two void findings. `paper_marks.py` is at 77 checks.

**The file had been deleted from the working tree** between two reads of it, at 10:54 by something using Finder (`.DS_Store` was
touched in the same minute; nothing else in `Runjia/` was missing and `git status` showed the one unstaged deletion). It was
restored from 9b0e5af, md5 `07ebab57ae84038a27eceda819122982`, which is the version this session had already read, and the rewrite
was applied to that. Said to the user in the same reply, in case the deletion was deliberate.

## 81. The shared repository is checked out beside the fork again, and `PAPER_EDITS.md` drops its Withdrawn table (8 Dec; the user: "keep the new numbers. should we use 95% CI or SD? also, i see that the project folder only has the fork and not the main team repo, it should be the other way round, right? and update paper edits again. no need to keep a withdrawn section")

**Table 8's first row keeps the bootstrapped pair** (section 80): the user confirmed the swap, so entry 17's mark stands as the
record that Appendix F.3's provenance row now names the wrong file for that row.

**The layout: both, with the fork as the working copy.** Not the other way round. Work is committed to the fork first and mirrored
afterwards, so the fork is where edits happen and the shared repository is the destination of record; what was missing was the
clone, and it is back at `/Users/runjia/Claude/Projects/RSI09/RSI-Crispr` (78 MB on disk, 32.9 MB on GitHub, head f75bf03 = the
mirror of fork da303a4). Deleting it on 7 December (section 75) cost two things that are now restored: the mirror target, and the
**65 audit checks** that read the teammates' files -- the audit's totals go from 4,293 to **4,358** with the clone present, both
measured, and the notice section 77 added no longer prints (it now quotes both totals rather than the 64 of 7 December, which the
Jacky check added in section 78 had already made stale). The 51 MB of untracked data that was unique to the old clone stays where section 75 put
it, in `archive/from-shared-clone/`; a fresh clone does not carry it. The folder map and the mirror paragraph of the project
README, and `CODE_MAP.md`'s mirror paragraph, are corrected to match.

**The mirror is five commits behind** -- a693749, 36105fb, 2b02a53, 9b0e5af and c88a6d0 -- and `mirror_to_shared.py` (dry run)
reports 7 modified, 0 deleted, 0 added, all preconditions holding. Not applied: the user asked about the layout, not for a push to
the team's repository, so it waits for a word.

**Intervals, not standard deviations, wherever a claim is being made.** Asked which the paper should use. It already answers the
question itself: the report tab carries **17 bracketed intervals against two places that use ± SD**, so intervals are the house
style, and the two exceptions are both legitimate -- Table 2's "Mean Spearman's ± SD" column, where the spread across the 25 folds
is the thing being described, and the crisprHAL 2 sentence, which states the paired claim in words ("across all 15 validation
folds") and uses the SDs only as texture. The general rule, written down here because it was asked: an SD over folds and an
interval over resamples answer different questions, and a difference between arms needs the second. On the whole-gene folds the
fold-to-fold SD (±0.0088 and ±0.0114) is several times the uncertainty of the paired difference between the same two models
(+0.0140, ahead in 15 of 15 folds; +0.0286 [+0.0239, +0.0331] on their own splits), so quoting SDs beside a real difference makes
it read as overlapping noise. Table 8 could not use an SD in any case: there are no folds in a transfer scored once on the whole
target matrix, the only resampling available is over test rows, and ρ's bootstrap distribution is skewed enough that percentile
ends say more than a symmetric ±. Putting a *paired* interval on Table 2 is not free -- `ablation_main.csv` stores the mean and SD
only, not the per-fold values -- so that table stays as it is unless the arms are re-run keeping per-fold ρ.

**`PAPER_EDITS.md` is 176 lines.** The Withdrawn table is gone on instruction ("whatever it contains has already been reflected in
the paper"), and with it the paragraph on reading the Doc through pending suggestions and equation elements, which was guidance for
this side rather than outstanding work; it is in memory instead. Entry 12 now carries the one line that mattered from it -- the
offset is in an equation element, so only the description of the control is wrong. What is left is nine ♄ entries, one 🜸, the
three Table 8 rows that carry no interval, and the flank-GC decile to decide.

## 82. The Table 8 caption note was deleted, not rewritten, and Table 5's new caption mislabels two of its cells (8 Dec; the user: "mirror it and push. i find no 🜸 in the docs, i think it had already been rephrased")

**No 🜸 is left in either tab, but not because the sentence was rephrased.** A block diff against the dump taken after section 80's
edit shows the Table 8 caption note **removed** -- the caption is back to its original words -- and one addition elsewhere: Table 5's
caption now ends "(95% confidence intervals reported)". So the interval statement moved to a different table in the authors' own
words rather than being rewritten in place, and what the deleted sentence said about Table 8 is outstanding again.

**Table 8's caption now states nothing about its intervals**, while its first row carries them and its other three do not.
`PAPER_EDITS.md` records what the caption needs and the trap in the obvious shortcut: Table 5's parenthetical cannot be copied
across, because in Table 8 it would claim three rows have an interval they do not have.

**Entry 18, and the tenth mark: Table 5's caption against its own purine and amino rows.** Those two cells read "0 [−0.0006,
+0.0002)" and "0 [−0.0006, +0.0006)", and the brackets are not confidence intervals -- they are the span of each family's
**fourteen** window estimates, smallest to largest, which is why they are an order of magnitude narrower than the intervals two
rows above them. Each of the 28 arms does have its own 95% interval and **every one contains zero**; the widest single arm is
purine at 400 nt, −0.0006 [−0.0017, +0.0004] (`flank_scale_summary.csv`, partition arms, three seeds, pinned as entry 18 in
`paper_marks.py`: the arm count per family, both ends of both spans, that no arm's interval excludes zero, and the widest arm).
The cells said "all arms −0.0006 to +0.0002" until they were put into brackets on 7 December, so it is the bracket shape together
with the new caption that makes them read as intervals -- an edit from this side and an edit from theirs, each defensible alone.
The mark went immediately before the parenthetical rather than before "Table 5", so it covers the words that are wrong.

**The skip notice quotes the skipped count, measured rather than carried.** Section 81 predicted 4,357 checks with the clone
present; the run gave **4,358**, so 65 checks are restored and not 64. The notice in `verify_numbers.py` had said "64 checks ...
against a total of 4,351", true when it was written on 7 December and stale as soon as section 78 added a check inside the guarded
Jacky block. It now gives the difference and the date it was measured, and *not* the two totals: the absolute figures move with
every check the project adds, which is how the first version went stale -- entry 18's eleven checks, added in this same session,
took the clone-present total from 4,358 to **4,369**, where the 65 is unchanged. Section 81 is corrected in place. A predicted
count is not an audited one, and a number that only stays true until the next commit should not be written down at all: the rule
of [[audit-the-number-in-the-same-edit]], applied twice to numbers about the audit itself.

**4,369 checks, 0 mismatches** on the tree this section describes.

**Mirrored to the shared repository and pushed**, on the user's instruction, carrying the five fork commits a693749 to c88a6d0
plus this one across as a single mirror commit; `mirror_to_shared.py` checks every file against the fork's blobs before it writes
and reports what it changed.

## 83. One figure module, six figures the paper can use, and a keep-test re-run that found nothing to delete (9 Dec; the user: "collate the figures in the repo to not repeat, also some of them still use the old name ... only generate figures corresponding to tables in the paper that would be illustrated better by a figure than a table; and also make figures for data that should be in the paper but are not yet reported ... should `/rederived` be merged ... is `interp_hal_cache` necessary ... are they all necessary? merge/ sort them for understandability ... delete unnecessary code blocks")

**The old name was in the images, not in the code.** `grep -i slicer` finds nothing in the fork outside `PROGRESS_REPORT.md` and this log, and the result files were renamed on 1 December (§ the rename section) -- but twelve of the sixteen stored figures were rendered before that date, so *SLICER* was drawn into the pixels and no text search could see it (the PDFs embed subset fonts; even inflating their streams returns no literal strings). It took opening `p_fig7_cost.png` to find "SLICER default", "SLICER tuned" and "SLICER's trees" in its legends. Every figure that ships now was redrawn today from the current files.

**Two figure modules became one.** `figures.py` drew seven ACS-format figures (three of them schematics drawn from constants) and <!-- docrefs:ignore:begin -->`sgrna/paper/figures_paper.py`<!-- docrefs:ignore:end --> drew nine from stored files; four of the seven duplicated four of the nine, and `p_fig_retention` duplicated panel a of `p_fig1_reach`, which already carries the retained share on its right-hand axis. What ships is `sgrna/paper/figures.py` with three groups -- `PAPER` (drawn by default), `EXTRA` (drawn only on request) and `DOCS` -- and the seven retired ACS functions are kept whole in `archive/figures_acs.py`, outside the package so neither `import_check` nor `code_map` scans them. `results/figures/` went from 16 stems and 4.6 MB to 7 and 2.2 MB.

**Which figures, and why each one earns its place.** The test applied was the user's: a figure only if it replaces a table that reads worse as a table, or if it shows something the paper states without evidence.

| figure | what it is for |
|---|---|
| `fig1_reach` | **replaces Table 4** (eight offsets from 1 bp to 1 Mb -- a decay curve printed as eight rows) and gives Table 5's "within 0.01 of the maximum across 150-500 nt" sentence the sweep it rests on; the table reports only the best window |
| `fig2_signal` | the step at the AT-rich end. The paper states -3.154 and "about 3.16 units below the remaining guides" in prose and **no table or figure carries it** |
| `fig3_accuracy_cost` | **new.** Tables 10 and 11 make one claim between them -- as good or better, far cheaper -- that neither shows: ρ on the 15 whole-gene folds against ms per guide at the batch of 100 the paper reports, and size on disk |
| `fig4_labels` | **new, and in the paper nowhere.** ρ against training rows for the tuned model, the frozen baseline and crisprHAL 2 on the same five sizes and folds |
| `fig5_ceiling` | the screen's own replicate agreement against what the models reach. **This is a claim the paper does not make**; it is drawn because the data should be reported, and flagged here because adding it is the authors' decision |
| `figA1_composition` | appendix: which composition carries the signal, and how finely the flank has to be described -- the evidence behind Table 5's purine and amino rows |

`extra_transfer`, `extra_rule`, `extra_width` and `extra_cost` stay in the module and are **not drawn**: they illustrate findings of `PROGRESS_REPORT.md` that the current paper does not report. The pipeline flowchart stays as `DOCS` because `CODE_MAP.md` embeds it; its file is now `figures/pipeline.png` rather than `fig7_pipeline.png`.

**The two new figures compute their own claims.** `fig4_labels` interpolates the crossing rather than quoting it, and lands on **about 9,100 guides, 3.0× fewer labels** -- the figure `PROGRESS_REPORT.md` describes in words, drawn from `data_efficiency.csv` (the tuned and frozen arms) and `sample_complexity.csv` (crisprHAL 2 at seed 41 on the same folds), which is the pairing `verify_numbers` already audits. `fig3_accuracy_cost` counts the folds it claims instead of asserting them: **19× cheaper per guide and ahead on 15 of the 15 folds**, both computed at draw time.

**`rederived/` stays, and could not be merged if we wanted to.** All twelve of its files have the **same name** as the file they check -- `selector_control.csv`, `portability_364.csv`, `grouped_retention.csv` and nine more -- so merging them into `results/` would overwrite the authoritative copies, which is the opposite of what a re-derivation is for. `CODE_MAP.md` already lists the folder as a deliberate keep; the generated index now says the collision is the reason.

**`interp_hal_cache/` is necessary, and is not a cache.** Thirteen CSVs are read by `hal_readout`, `vs_crisprhal_interpret` and `check_design`, and `verify_numbers` recomputes a number from one of them. The twenty-two `.npz` are read back too (`vs_crisprhal_interpret` loads them at three places to compare the models' attributions), and the `hal_*` half can only be remade inside the TensorFlow environment. The generated index used to call the whole folder "the interpretability caches made in the TensorFlow environment", which was wrong twice over; it now names the two halves and says which module reads them back, and the 35 files have their own group instead of sitting in "not placed in a section", which falls from 66 files to 38.

**The 397 result files are not unsorted, and foldering them would cost more than it returns.** `results/INDEX.md` is generated from the code and the report: every file is grouped by the finding it supports, with its role (*audited*, *cited*, *receipt*, *figure*, *document*) and the module that writes it, and the audit fails if a tracked file is missing from it -- 461 files in 23 groups. Moving them into subfolders on disk would break **982 call sites** naming **408 distinct files**, or need a path object that resolves bare names to subfolders, which trades a tidy folder for a surprising one. What was done instead: the stale figure rows were dropped, the readings got their own group, and the layout note at the top of the index now describes all three subfolders accurately.

**Nothing failed the keep test.** `CODE_MAP.md` records a four-rule test from the sweep of 22 November (a module or file stays if a document names it, the audit reads it, a staying module uses it, or a teammate's catalogue cites it). Re-running it mechanically over the current **124 modules**, including the teammates' `EXPERIMENT_CATALOG.md` now that the shared clone is back: **none fails all four**. `import_check`'s static scan agrees -- 0 names bound nowhere, 0 calls that do not fit, 0 definitions twice, 0 undocumented flags -- so there was no dead code to delete or archive beyond the retired figure set. All seven Colab scripts are already in `colab/`; the one loose script at the fork root is the teammates' baseline, kept as provenance and listed in the keep table.

**Two audit checks had to change with the figures.** `single-column figure is within 3.33 in` pinned `man.width_in.min()` to 3.33, which only held because the retired ACS set contained one single-column figure; the paper set is all double-column, so the line now checks the rule ACS actually states -- every width is either at most 3.33 in or between 4.167 and 7.0 in. And `doc_refs` found the one sentence of this log that names the module that is gone: the record of what was run on 29 November is true and is not rewritten, so the command is wrapped in the `docrefs:ignore` markers the checker provides for exactly this, with a parenthesis saying where the module went.

## 84. The workflow figure taken out, the figures whose point the paper does not carry archived, and the search for dead-end code (9 Dec; the user: "if code was used to prove a point that doesn't show up in the paper, archive it. you can also take out the figure that illustrates the workflow as i've already drawn one (pasted at the end of the appendices)")

**The workflow figure is gone.** `fig_pipeline` and its two files are deleted: the authors have drawn the workflow themselves and pasted it at the end of the paper's appendices, so a second drawing of the same thing is one more thing to keep in step. `CODE_MAP.md` no longer embeds it either -- the ASCII flow chart directly above the sentence that embedded it already says the same thing in the same file, which is why the sentence could simply go.

**One archive module, and the archive now runs.** `archive/figures_acs.py` is `archive/figures_retired.py`, and it holds the four figures whose point the paper carries as a table or not at all -- `fig_transfer`, `fig_rule`, `fig_width`, `fig_cost` -- beside the seven ACS figures and `fig_pipeline`. What ships draws six figures and holds nothing it does not draw: 481 lines against 595 in the archive, and `results/figures/` is 12 files and 1.9 MB.

Moving them found a defect in yesterday's work: **the archive could not have run.** It was placed outside the package with its relative imports intact (`from ..common import OUT`, `from .figures import ...`), so its own header -- "to run it again, copy it back into `sgrna/paper/`" -- was describing a file that would have raised `ImportError` the moment anyone tried. The imports are absolute now, the module has its own `--fig` entry point, and it was *run* to prove it: `archive/figures_retired.py --fig transfer,pipeline` drew both at 7.00 x 3.00 in and 7.00 x 2.50 in, and the four files were then deleted, which is itself the reason the header now says these are not drawn by default (they would add untracked files to a folder the audit counts). `PURPLE` moved into the palette block on the way: it had been defined under the "Figure 7: cost" banner because only that figure used it, and two figures that stay use it.

**No module proves a point the documents do not carry.** The four-rule keep test was re-run with the bar the user set -- not "does any document mention it" but "does the point show up" -- by looking for modules that no document except `EXTENSION_LOG.md` and the generated `CODE_MAP.md` names, whose results no claim cites and the audit does not read. **Nine of the 124 come up, and every one of the nine is imported or launched by a module that stays:**

| module | what uses it |
|---|---|
| `build/base_fast` | 13 modules, `design/check_design` and `cost/cost_repeats` among them -- it is the fast baseline builder |
| `design/design_guide`, `design/family_a_table`, `design/check_family_a_table` | each other, `design/train_model`, `design/design_benchmark`, `paper/paper_numbers_D`, `common` -- this is the released design tool, which proves no point because it is a product |
| `features/dnashape`, `features/shape_build` | `cohorts/shape_ablate`, `features/geom`, `paper/hooks`, `paper/report_checks_R8`, `common` |
| `compare/gene_grouped3` | `paper/paper_numbers_D` (the three-seed head-to-head it assembles is audited as `[D32]`), `tuning/tune_cheap` |
| `controls/genome_build` | `paper/paper_numbers_D`, `paper/reproduce` |
| `tuning/mlp_worker` | `tuning/mix_ecoli`, which launches it as the MLP arm of the blend |

So there is no orphaned experiment code to archive, and the only code that was proving a point nothing reads was the four undrawn figures, now archived.

**What the paper bar cannot reach, and why it is recorded instead of acted on.** Going further -- archiving the modules behind *findings* the paper leaves out -- is not a tidy-up but a cut in the chain the audit enforces. `PROGRESS_REPORT.md` is the source the paper is written from, it names the module behind each finding, and `doc_refs` fails if a name it uses no longer exists; the audit then recomputes those findings' numbers from the result files those modules write. Moving such a module would either break the pointer check or require wrapping the report's own sentences in `docrefs:ignore`, which is the checker turned off rather than satisfied. The boundary belongs in the documents: `CODE_MAP.md`'s by-section table already shows what each part of the report costs in code, and which parts the paper carries is a judgement the authors hold, not one this side should infer.

**Two pinned figure widths became rules.** Yesterday's single-column check and today's `widest figure within the 7.0 in double-column limit` both pinned a width that only held while the retired set existed (its pipeline schematic was drawn to the full 7.0 in; the widest that ships is 6.44 in). The limit is what matters and the line below it already checks the limit, so the pin is gone rather than re-pinned to a number the next figure would move again. The audit stands at **4,368 checks, 0 mismatches**, and `doc_refs` at 0 stale references over the fork's documents and docstrings.

**Also corrected:** two places said the teammates' clone being absent skips **64** checks where the measured figure, quoted by the audit's own notice since 8 December, is **65** -- a comment inside `verify_numbers.py` and the project README's mirror paragraph.

## 85. The retired figures deleted, and the paper read to settle what its code may leave (9 Dec; the user: "delete the retired figures. the paper drops shape, CRISPRi and the blend, i think. read the paper again to confirm. we may end up adding more content, but until then, take the current paper as the optimum. also update paper_edits")

**Deleted.** `archive/figures_retired.py` and the folder with it; `git log --diff-filter=D` holds the eleven drawings, and `sgrna/paper/figures.py` now says so instead of pointing at a file. The shipped module draws every figure it defines.

**Both live tabs were read again** (the full Doc, 3.9 MB of JSON, dumped to text and diffed against the morning's read): **byte-identical in both tabs** apart from the mark placed today. The first read was rejected on `requiredRevisionId` -- the revision had moved although neither live tab had, so the change was elsewhere in the thirteen tabs -- which is the guard doing its job rather than a conflict.

**One of the three guesses does not hold.** The paper **carries** the shape work in three places: appendix **B.9** (Family I), **E.3** (the joint, shape and capacity stress test) and **F.5.3** (shape, mechanics and folding reconstructed for human). B.9's "Codes used" line names `i_shape.py`, `shape_build.py`, `dnashape.py` and `geom.py` outright, so the four modules a guess would have archived are cited by the paper itself. The other two guesses hold: **the blend** has no occurrence of *blend*, *ensemble*, *mixture*, *CatBoost* or *MLP* in either tab (the single *CNN* is crisprHAL's own architecture), and **the CRISPRi experiment** survives only in the F.5.1 sentence that states a CRISPRi result as an *E. coli* one -- the sentence `PAPER_EDITS.md` entry 4 already marks.

**Neither absent finding's code can leave the package, for a concrete reason in each case.**

| absent from the paper | its code | why the code stays |
|---|---|---|
| the model blend | `tuning/mix_ecoli`, `tuning/mlp_worker` | `compare/vs_crisprhal` and `cost/latency` import `mix_ecoli` at four places: it is the champion machinery behind the paper's own Tables 10 and 11, and `mlp_worker` is the arm `mix_ecoli` launches |
| the dCas9 / CRISPRi boundary experiment | `compare/crispri_screens`, `compare/cui_screen`, `compare/strand` | `paper/reproduce.py` launches five `--reproduce` cases from these three, and `report_checks_R2`, `R6` and `R8` recompute report numbers from `cui_screen.csv` and ten more of their files |

So the rule learned on 22 November gains a fourth clause in practice: the paper is the report's external face, the report is audited against the code, and `--reproduce` runs the code, so code leaves the package only when all three agree it is unused. That is why eleven figures could be deleted today and no module could. The table above and the reasoning are now in `CODE_MAP.md` under "What the paper leaves out, and why its code stays", so the next pass does not re-derive it.

**The read found a defect worth more than the tidying.** The appendix's first line sends every reader to `https://github.com/mqj95962-max/RSI09-CRISPR`. That repository is real and public, and it holds **two things**: `FINAL_baseline_ecoli_sgRNA_model_5seeds.py` and a `Jacky/` folder, last pushed on **22 November**. It has **no `Runjia/` folder**, so every `File:` and `Files:` citation in appendices E.1 to F.6, and the appendix's own closing sentence ("Files are in `Runjia/results/` of the shared repository"), points into a tree that is not there -- and neither is the code the "Codes used" lines name. The repository meant is `https://github.com/smal-boi/RSI-Crispr` (public, pushed to today), which holds `Runjia/`, every cited file under `Runjia/results/`, and `results/INDEX.md` listing all 459 of them with their writer and role. This is **entry 19** of `PAPER_EDITS.md`, marked ♄ at 12:24 on the appendix's first line, which makes eleven marks.

**And a one-character one.** Of the **26** code files the appendix names, **25 resolve**: 23 in the fork and two (`run_human_boundary.py`, `run_human_strand_audit.py`) in `Jacky/human-boundary/scripts/`. The one that does not is `a_flank_fast.pyw`, a slip for `sgrna/build/a_flank_fast.py`. A typo is not a wrong claim, so it is in `PAPER_EDITS.md`'s "Not marked, and why" rather than in the Doc.

**Six checks added, and one of them was wrong at first.** `paper_marks.py` now pins the citation count from the appendix's own list (`CITED_CODE`, quoted from the Doc): 26 named, 23 in the fork, 3 not, of those 3 two in a teammate's folder and one resolving nowhere, and `a_flank_fast.py` present. The first version labelled the count of names missing from the fork "that resolve nowhere: a_flank_fast.pyw" -- 3, when only 1 resolves nowhere, because the other two are the teammates' scripts. The number was right and the label was wrong, which is the same defect as quoting a number for the wrong quantity; both were corrected before the run. `paper_marks` stands at **94 checks**, the audit at **4,374 checks, 0 mismatches**. The GitHub half of entry 19 cannot be audited: the audit makes no network calls, and `PAPER_EDITS.md` says so in the entry.

## 86. The teammate's human uncertainty sidecars, and a second bootstrap of Table 8's first row that disagrees with the fork's (9 Dec)

The mirror was rejected on the first push: the teammate had pushed between the fork's commit and the mirror (two merged pull requests, `Jacky/human-boundary/`), so the mirror commit was rebased onto theirs and pushed. Nothing of theirs touches `Runjia/`, and the audit was re-run against the updated clone -- **4,374 checks, 0 mismatches** -- because 65 of its checks read their files.

**What they added.** Six uncertainty sidecars for the human work: fold SD and SE across the five folds for each arm of the human ladder, Fisher intervals for the transfer autopsy and for its GC deciles, a bootstrap turning-point interval for the GC shape, and a note that one autopsy bootstrap is blocked. Plus a provenance map (`CODE_PROVENANCE_HUMAN.md`) and a findings briefing.

**They do not unblock Table 8.** `family_a_kingdom_transfer.csv`, the aligned-flank run the paper's three Family A rows come from, is unchanged -- four arms, five columns, one ρ per direction, no interval -- so `PAPER_EDITS.md`'s Table 8 section stands as written. That is now recorded there with the date it was checked.

**But one of the six files led somewhere.** `transfer_headline_with_ci.json` cites `cross_kingdom_bootstrap.json`, which turns out to be a **second bootstrap of the two cross-kingdom transfers** -- the same 6,216 shared columns, the same row counts (13,880 and 17,421), the same 2,000 resamples as the fork's `kingdom_transfer_boot.csv` -- and their `README.md` states it as item B1, DONE. Nothing in the audit read it.

| direction | the fork, champion settings | the teammate's bootstrap | their aligned-flank base arm |
|---|---|---|---|
| *E. coli* → human | −0.0465 [−0.0612, −0.0311] | −0.0479 [−0.0625, −0.0326] | −0.0489 (no interval) |
| human → *E. coli* | −0.0157 [−0.0323, **+0.0009**] | −0.0555 [−0.0730, **−0.0380**] | −0.0101 (no interval) |

The first direction agrees to **0.0014**. The second differs by **0.0398**, and it is the direction the paper's reading rests on: the fork's interval reaches above zero, theirs excludes it. One pair says the reverse transfer cannot be told from no relationship; the other says it is reliably negative. `PAPER_EDITS.md` entry 11 -- a cross-kingdom comparison stated more strongly than the data allow -- is argued from the fork's pair, and Table 8's first row quotes it.

Two facts narrow the question without settling it. Their **own** aligned-flank base arm gives −0.0101 for that direction, which is nearer the fork's figure than their own bootstrap is, so their two files disagree with each other too; and the script that writes `cross_kingdom_bootstrap.json` is **not in the shared repository** -- the file is named only by their documents and other results -- so what it fitted cannot be read off the tree. Nothing was marked in the Doc: the cell correctly quotes the file it names, the row was put there on instruction the day before, and which of two teammates' runs the paper quotes is a question for the authors, not a wording defect. It is written up in `PAPER_EDITS.md` under "Two bootstrapped pairs for Table 8's first row, and they disagree".

**Ten checks pin it.** `paper_marks.py` now recomputes both points, both differences, the sign of each interval's upper end, their aligned-flank arm and the fact that it still has no interval column -- guarded by the clone's presence, like the other 65. `paper_marks` stands at **104 checks**. Finding this took reading a teammate's new files rather than only the fork: the audit has read their `family_a_kingdom_transfer.csv` since R5 was written, but nothing read the bootstrap beside it.

## 87. The LightGBM search evened up to 200 draws: the library difference disappears, and what is left is the model class (10 Dec; the user: "even up the lgbm search budget to 200 draws. is is possible to tune both 'to plateau'? ... aim to come to an explanation for why the best model should be xgb or lgbm, justified rigorously with reasons and results ... collate all important figures into one table ... no need to write new code if a combination of old files does the same thing")

**Verified — and it overturns the previous entry's reading.** LightGBM was given the same two stages XGBoost had: 200
stage-1 draws on the DEV folds of seed 41 (`mix_ecoli --search lgb --draws 200`), then the top 15 re-scored on the DEV
folds of seeds 42–44 with the same escape from the tree-count cap (`--stage2 lgb`, new; a capped draw is re-run as
`name+"x"` with up to 6,000 trees, the way `d099x` came about). The winner is `lgb045x`.

| where | LightGBM | shipped XGBoost | difference |
|---|---:|---:|---:|
| standard protocol, 15 whole-gene folds | 0.7237 | 0.7236 | **+0.0001**, ahead in 8 of 15, paired *p* 0.77 |
| held-out CONFIRM genes, gene bootstrap | 0.7221 | 0.7215 | **+0.0005**, interval [−0.0009, +0.0021] |
| 40-draw LightGBM (what was reported before) | 0.7223 | 0.7236 | −0.0013 |

So the −0.0013 in entry 86's module was a **search-budget artifact**, not a library difference, and the honest statement
is that the two libraries are indistinguishable at equal budget, with CatBoost 0.0006–0.0008 behind and also
indistinguishable. The report section is rewritten accordingly: *Why the winning model is a shrunk additive tree
expansion, and not XGBoost in particular*, with one collated table of every independent model-class measurement (designs
A–E) and a single head-to-head column per design.

Three properties, each measured by removal, carry the 0.07 between the boosting band and the next class down, and none of
them is the library: the squared-error loss (swapping only `objective="huber"` in an otherwise identical LightGBM costs
**−0.1087**), the shrunk sequential fit (bagged trees sit at or below ridge in both cohorts; tree dropout costs −0.0403),
and basis functions allowed to bend before they interact (curvature inside single columns **+0.0456** over ridge,
interactions a further **+0.0149**). Having a column ranker at all is worth **0.0917**; which ranker is worth about its
own reseed noise.

**"Tuned to plateau" cannot be shown as stated, and does not need to be.** A random search over a continuous space has no
point where no better configuration exists. What is measurable, without extrapolating, is that more draws stop buying
anything: the last doubling is worth +0.00020 (xgb), +0.00008 (lgb) and +0.00011 (cat) against fold standard deviations
of 0.0042–0.0060; and — replicated independently in both families — re-scoring the top draws on fresh folds *widens*
their spread (0.0015 → 0.0035 over 12 draws; 0.0014 → 0.0030 over 15), the two stages' rank correlation is +0.378 and
+0.129, and the stage-1 best draw lands **fifth** in both. Inside the plateau the winner is chosen by fold noise.

Deliberately not done, and why:

* **`--blend` was not re-run.** Re-selecting finalists from the enlarged search and re-scoring blends would be a second
  use of the CONFIRM genes for a *new* selection. `mix_finalists.csv`, `mix_confirm.csv` and the blend story are left as
  they were; the new winner was taken to the standard protocol instead, and to the CONFIRM genes once, as a
  pre-specified single comparison that selects nothing.
* **No new module.** All four new capabilities are flags on modules that already owned the job: `--plateau` and
  `--stage2` on `tuning/mix_ecoli.py`, `--analyze {xgb,lgb,cat}` generalised on `tuning/tune_ecoli.py`, and `--selector`
  and `--confirm` on `compare/lgb_vs_xgb.py`. One real overlap was found and declined (`compare/lgb_vs_xgb.py` into
  `compare/gene_grouped3.prepare`: three modules read the latter's schema, so merging would risk it to save about fifteen
  lines) and is recorded in `CODE_MAP.md`'s "What looks removable and is kept".
* **A cross-check that the new path is the old one.** `--confirm` recomputes the shipped model's held-out ρ as
  0.721523346273116, bit-identical to the value `tune_confirm.csv` already held by the other route; the refit of `d099x`
  on the 15 protocol folds was likewise identical to the stored arm in all 15.

Also corrected in this entry's own working: the stage-1 best XGBoost draw lands **fifth** of twelve in stage 2, not tenth
as first written, and the one-seed curated table has XGBoost 0.70837 *ahead* of LightGBM 0.70819 while the three-seed
table has them the other way round (0.7086 to 0.7083) — the sign flips between designs, which is the finding, so neither
number may be quoted as the matched-settings result on its own. 48 new audit checks pin everything above
(`report_checks_R7`, "why the winning class is a shrunk additive tree expansion"; 333 checks, 0 mismatches).

## 88. The shipped model stays XGBoost, and the tie is written into the appendix (10 Dec; the user: "keep d099x, but mention in the part of the appendix where the model comparisons are that it ties with other gradient boosting methods. there should be a table, just update the numbers to be LightGBM (tuned) against XGBoost (tuned), etc.")

**Verified.** The open question at the end of §87 — whether to ship `lgb045x` instead — is answered: `d099x` stays. The
+0.0001 that LightGBM leads by is below the fold-to-fold noise of either arm, and every stored interpretability, cost,
size and transfer result was measured on the XGBoost fit, so switching would retire all of them to buy a difference the
same data cannot resolve. What changes is only what the paper claims: the library is no longer presented as a choice
that was made on evidence.

Written into the shared Doc, at the end of appendix D.4 and ahead of the page break that starts section E: a two-sentence
note and a three-row table, both marked 🜸 because the prose came from this side. The table:

| Model | ρ, 15 matched gene-grouped folds | ρ, genes withheld from selection |
|---|---:|---:|
| XGBoost (tuned, 202 draws) — FACER as shipped | 0.7236 | 0.7215 |
| LightGBM (tuned, 200 draws) | 0.7237 | 0.7221 |
| CatBoost (tuned, 30 draws) | 0.7230 | 0.7207 |

Three decisions inside that insertion, each of which could have gone the other way:

* **The CatBoost row says 30 draws.** A header reading "equal search budget" would have been wrong: `mix_cat_stage1.csv`
  holds 30 distinct draws against 202 and 200, and CatBoost has no second stage at all. The depth each row was searched
  to is in its label instead, so the row cannot be read as a like-for-like loss.
* **The caption points at the paragraph under Table 10 rather than restating the protocol.** That paragraph already
  quotes both of the XGBoost column's figures, so the new table adds two models to numbers the paper carries, and no
  reader has to reconcile two descriptions of the same folds. Table 10's own *cell* is the seed-41 slice of the same arm
  (`gene_grouped_vs_crisprhal.csv`, 0.7234085740685137 against the 0.723409 that file's seed-41 mean gives in
  `lgb_vs_xgb_folds.csv`), which is why the cell reads 0.723 and the paragraph 0.7236; that is the paper's own
  inconsistency and is left for the authors.
* **"Table D.1" is a label, not a number in the appendix's series.** The appendix numbers tables by section and section D
  has none, so there was no free number; renumbering belongs with the rewrite.

Nothing else in either live tab was touched, and no wording was fixed. Both live tabs were counted again after the write:
eleven ♄ as on 9 December, five in the report tab and six in the appendix, and the two new 🜸. 20 new audit checks pin the
insertion (`paper_marks`, labels `[D.1]`: both columns, the three statistics the note quotes, the draw count each row
claims, and that only two of the three searches have a second stage).

## 89. The redundancy explanation is refused by its own test, and the design-C cost column was three times too large (10 Dec; the user: "how about that no-redundant-columns comparison between models last time?")

**Verified.** The answer to the question as asked is that the comparison had never been run. `cohorts/curated_ablation.py
--class-protocol` defines two pools and its docstring states a prediction about both, but only the full
representation had ever been scored; the ten rows written into the report the night before were all
`base_full+a_flank`. The second arm was run here (`--class-arms mono_di`, ten classes x 3 seeds x 5 random-row folds,
712 columns, ~10 minutes) and is now design **F** of the collated table.

The prediction, in the module before the run: if boosting wins by coping with redundancy, the classes that rely on
decorrelated members (random forest, extra trees) and the one that measures distance (k-NN) close most of their gap on
the lossless pool, and the additive classes stay put.

| | full 6,517 | lossless 712 | gap to XGBoost, full | gap, lossless | closed |
|---|---:|---:|---:|---:|---:|
| XGBoost | 0.7083 | 0.6933 | ref | ref | |
| LightGBM | 0.7086 | 0.6932 | +0.0003 | -0.0001 | -0.0004 |
| k-NN | 0.6016 | 0.6063 | -0.1067 | -0.0870 | **+0.0196** |
| extra trees | 0.6539 | 0.6507 | -0.0544 | -0.0426 | **+0.0118** |
| random forest | 0.6477 | 0.6284 | -0.0606 | -0.0649 | **-0.0043** |
| ridge | 0.6478 | 0.6308 | -0.0605 | -0.0625 | -0.0020 |
| PLS | 0.6452 | 0.6280 | -0.0630 | -0.0653 | -0.0023 |
| elastic net | 0.6365 | 0.6187 | -0.0718 | -0.0746 | -0.0029 |
| GAM | 0.6934 | 0.6597 | -0.0149 | -0.0336 | -0.0187 |
| boosted stumps | 0.6886 | 0.6574 | -0.0197 | -0.0359 | -0.0162 |

So the prediction is half right and half wrong, which is a refusal, not a confirmation: k-NN and extra trees do close
some of their gap (+0.0196 of 0.1067, +0.0118 of 0.0544) and the three linear classes do stay put (at most 0.0029), but
the second bagged forest moves the wrong way, and the three classes the prediction named still trail by 0.0426 to
0.0870. Redundancy-handling is not what the class is buying. The explanation in the report therefore rests on the three
legs that *are* measured by removal -- the squared-error loss, the shrunk sequential fit, and bending before interacting
-- and the redundancy leg has been struck out rather than left as an untested assertion.

What the arm did show was not predicted and is the more interesting half: **the two classes that can bend but not
interact lose the most from dropping the redundant columns** (GAM -0.0336, stumps -0.0311) against -0.0150 and -0.0154
for the two boosters and -0.0032 for extra trees. Recorded in the report as a falsifiable hypothesis -- that the
engineered k-mer columns are pre-computed interaction, which a model that builds its own interactions needs least -- with
the test named (a GAM given explicit pairwise spline terms on the lossless pool should recover the 0.0336).

**Also corrected here, and it was my error from the night before: every `s/fold` figure in design C was three times too
large.** `class_protocol` times the whole class -- all three seeds and five folds -- into one `seconds` field, and I
divided it by 5 while the same row's own `folds` column said 15. The ten values are now 13, 13, 51, 30, 59, 51, 15, 35,
25 and 53 where they read 39, 39, 152, 90, 178, 152, 45, 104, 76 and 159. The column had been written unaudited, which is
why the audit did not catch it: `report_checks_R7` pinned the Spearman values of that file and not its timings. Eight new
pins now cover the column in every block that has one (A, C, D, E, F) and state the convention in their labels, so the
per-fold meaning is checked rather than assumed. A second consequence of the same reading: `C = ...set_index("model")`
now had two rows per model, so the existing design-C pins had to be filtered to the full arm before F could be added.

The CatBoost pins were also made stream-relative. The 200-draw CatBoost search is running, so a pin on the number of
draws in `mix_cat_stage1.csv` goes stale with every draw that lands; what the "30-draw search (cat015)" label and the
Doc's CatBoost row actually claim is that cat015 is the best of the stream's first 30, and that is what is pinned now, in
both `report_checks_R7` and `paper_marks`.

## 90. The CatBoost search stopped at 45 draws on instruction, and why that costs little (10 Dec; the user: "don't fit catboost now, 6h is a long time. just store whatever has been done and stop")

**Stored, not finished.** `mix_ecoli --search cat --draws 200` ran for four minutes past the 30 draws it already had and
was stopped. `mix_cat_stage1.csv` now holds **45 complete draws** (1,350 rows: five DEV folds of seed 41 by six tree
counts, 200 to 2,000, per draw), no draw left half-written, and the search resumes from draw 45 with
`./run_ext.sh sgrna.tuning.mix_ecoli --search cat --draws 200`, because draws already in the file are skipped and the
draw stream is fixed per family. The count holds for the time it was taken.

The cost estimate given before the run was wrong by more than three times: it scaled from cat015's own fit, which is an
expensive draw (depth 6, 600 columns), where the measured rate over the first six new draws was about 40 seconds a draw,
putting stage 1 at one and a half to two hours rather than six.

**What the 15 extra draws found: nothing.** cat015 is still the best of all 45 by mean stage-1 rho, and the best of the
new ones (cat037, 0.7151) is 0.0017 behind it. Two things make stopping cheap rather than a gap in the argument. First,
the stored `search_plateau.csv` already says the family is flat: its last recorded doubling, 20 draws to 30, is worth
**+0.00011**, against a fold-to-fold spread an order of magnitude larger, and that file carries the draw count it was
computed from (`n_draws_scored`, 30 for the CatBoost rows), so it is stale rather than wrong -- re-running `--plateau`
would fold the 15 new draws in and move the CatBoost rows, which is a few seconds of reading and no fitting.

Second, and more to the point: on the development folds the search judges by, CatBoost's expected best of 30 is
**0.7237** where XGBoost's expected best of 200 is **0.7226** -- CatBoost already *wins* that scoreboard -- and yet on
the standard protocol CatBoost finishes **0.0006 behind** the shipped XGBoost model. The quantity more CatBoost draws
would maximise has already been shown not to rank the arms, which is the same finding as the stage-1 best landing fifth
in both of the other two families. So the honest state of the CatBoost claim is unchanged by stopping: it ties at the
budget it has, its own search is flat, and the comparison that would settle it is not the one more draws improve.

## 91. One ranker, one grouping, one fold builder: the step-level duplicates merged (10 Dec; the user: "make sure there's minimal overlap in function. not like 'this does this comparison and that does a different comparison, so they both need to stay', but like 'this does a comparison by doing steps A through C, that one does a different comparison by doing steps B though D with slightly different parameters, thus they can be combined into one' ... make it so that for any section of code i point to, there is nothing else doing the same, or a similiar function")

**Verified.** Earlier sweeps asked which *modules* were removable and answered by purpose, which is the reasoning the user ruled
out. This one asked which *step sequences* were written more than once, mechanically: every function of `sgrna/` was reduced to a
sequence of normalised statement shapes and scored against every other by containment of its 4-gram shingles, so that a function
which is a special case of another scores high however its locals are named. Five pairs came back, and chasing their call graphs
found the rest. 45 files changed, **310 lines added against 423 removed**.

| written more than once | now | call sites |
|---|---|---|
| `controls/mappability_stratum._groups` and `interpret/interp_extra.paper_groups` -- character-for-character the same body, in two packages, under two names, imported by ten modules in six | `harness.curated.load_groups("gene_else_block100k", protos)`, a third kind beside `gene` and `block100k`, which read the same index already | 12 |
| `compare/gene_grouped3._folds` and `tuning/tune_cheap.standard_folds` -- the same five steps with the same parameters, differing only in which of four values they returned; the second's docstring said so | `harness.curated.standard_folds(seeds)` | 6 |
| `interpret/importance._permutation_models` | `_permutation`, whose logic it repeated with the arguments renamed | 1 |
| two `make(name)` closures in `cost/latency.py`, and the two identical prologues above them | `_surrogate(..., scatter=)` and `_registry()`; `scatter` is the one real difference, whether the scorer gathers its columns from all 6,517 with stored medians or reads a prefix | 4 |
| `controls/rederive.kmer_order_noselect` and `portability_364` | `kmer_sets(order, seeds, sd_col)` and two `functools.partial` registrations, because the two differed only in the arm order, the seeds and one column name | 2 |
| the three-line ranker idiom -- build the throw-away selector, fit it on the training rows, argsort its importances -- plus `harness.folds.rank_columns`, which was the same with a thread override and no budget | `harness.run_ablation.top_columns(A, y, seed, n, kind=, sample_weight=, n_jobs=, with_gain=)` | 58 in 36 files |

After it, `grep -rn "argsort(.*feature_importances_" sgrna/` returns **one** line, inside `top_columns`. Three `make_selector`
calls remain and all three are deliberate, each now a row of `CODE_MAP.md`'s "What looks removable and is kept": the one in
`controls/selector_audit.py`, whose subject is that construction; the inline LightGBM settings in `tuning/selector_grid.py`, whose
grid varies the tree count the helper fixes; and `interpret/tuned_settings.py`'s reads of `m.feature_importances_`, which are the
fitted champion's own importances and not a ranker's.

Each merge was proved before the original was cut, in one process, against the code it replaced: the new grouping is
`np.array_equal` to both old copies on all 33,567 guides; `standard_folds` returns protospacers, label, matrix and fold ids equal
to both builders' for seeds 41 to 43; the two permutation helpers agree for every seed and repeat count tried; the latency
surrogates predict identically with the random-draw order preserved. The suite that proves it for the result files is
`./run_audit.sh --reproduce`, which re-runs the resumable modules and fails if a tracked file changes.

**A stale artefact the gate found, and it was mine from the night before.** `tune-analysis` failed against
`results/tune_stage1_effects.txt`: generalising `--analyze` to take a family changed its head line from
`200 draws; champion ...` to `xgb: 200 draws; ...`, and the stored copy dated from 20 November. `tune_ecoli.py` is untouched by
this pass, and the diff is that line alone -- every number in the body, 200 draws, best 0.7226, median 0.7088, champion 0.7107,
depth6 0.7121 and 87 draws above it, is unchanged. The file is regenerated. The lesson is the narrow one: the full audit cannot
see a printed artefact, only `--reproduce` can, so a change to what a module *prints* has to run the reproduce suite and not only
the audit.

**Not done, and why.** The four feature-family `build` loops (`c_folding`, `d_mechanics`, `f_methylation`, `i_shape`) share the
same row-collecting scaffolding around different per-family calls, and would collapse into one helper with a guard argument. It is
left for a pass that can regenerate the family CSVs and compare them, which needs the ViennaRNA and quantum-descriptor builds
rather than stored rows, so it cannot be proved by `--reproduce` the way everything above can.

## 92. The CatBoost search run to 200 draws: the tie holds, the deficit was a budget artifact, and one of my own arguments is refuted (10 Dec; the user: "i have found access to a power source. run the catboost search", then "update the row and the sentence once stage 2 finishes")

**Verified.** Stage 1 went from 45 stored draws to **200**, stage 2 re-scored the top 15 on the DEV folds of seeds 42 to 44,
and the finalist was put on the same 15 matched folds and the same withheld genes as the other two libraries. Total about
2.5 h of fitting. The finalist is **`cat167x`**, 2,400 trees.

| design | arm | ρ | vs the shipped FACER | folds ahead | paired p / interval |
|---|---|---|---|---|---|
| A, 15 matched folds | `cat167x`, 200 draws | **0.7243** | +0.0007 | 9 of 15 | p 0.14 |
| A | `cat015`, 30 draws (what the paper had) | 0.7230 | -0.0006 | 7 of 15 | p 0.32 |
| B, withheld genes | `cat167x` | **0.7229** | +0.0013 | | [-0.0009, +0.0037] |
| B | `cat015` | 0.7207 | -0.0008 | | [-0.0031, +0.0016] |

So the three libraries still tie -- neither CatBoost difference is significant -- but CatBoost is now nominally *ahead* of
XGBoost on both columns rather than behind, and **the 0.0006 deficit the paper reported was an artifact of the shorter
search**, the same lesson LightGBM taught when its 0.0013 lead turned out to be one. Table D.1's CatBoost row and the
sentence above it are updated in the Doc; every other arm's pinned numbers were re-checked and are unchanged
(`lgb045x` still 0.7221 with [-0.0009, +0.0021]), so adding a fourth arm did not disturb the gene-block bootstrap.

**An argument of mine, refuted by the experiment.** `report_checks_R7.py` carried a block arguing that the development-fold
scoreboard "does not rank the arms" -- CatBoost led it at 30 draws while trailing on the standard protocol -- and that
stopping the search therefore cost little. Running it to 200 draws moved CatBoost from -0.0006 to +0.0007 on the standard
protocol, so the two measures now agree and the scoreboard was tracking something real. The block states the refutation.

**The plateau, re-measured rather than extrapolated.** On 200 real draws CatBoost's last doubling is worth **+0.00041**,
the largest of the three (XGBoost +0.00020, LightGBM +0.00008), and only **2** of its draws sit within 0.001 of its best
against 8 and 6: its search is the *least* converged of the three, not the most. `--plateau` had been right all along --
it ranks by best tree count, the rule at `mix_ecoli.py:245` and `:278`.

**The trap that nearly put a wrong number in the paper.** Ranking a draw by the mean across its six tree counts instead of
by its own best count gives a spurious +0.0003 for the extra 170 draws and the false reading "already at its plateau"; the
correct rule gives **+0.0021**. I stated the wrong figure before catching it. The pins now compute the gain the correct way
and say so in a comment, and `verify_numbers.py:204` independently pins `cat015` at 0.7237, the best-of-first-30 under that
rule. A second slip, also mine: the Doc edit's sentence range was computed with Python string offsets, but Docs indices are
UTF-16 code units and the paragraph opens with a non-BMP 🜸, so the replacement ate a space and doubled a period. Take
ranges from the API's own `startIndex`/`endIndex`, or convert with `len(s[:k].encode("utf-16-le")) // 2`.

**Also corrected.** `cat167x` fits in **7.8 s per fold** against the shipped model's 12.9 and `cat015`'s 16.8, so the claim
that the tuned XGBoost is both the cheapest to fit and tied on accuracy no longer holds; design A's seconds column carries
the new figure. Two pre-existing defects fell out of the re-run: R7's plateau loop read an `n == 30` row that the refreshed
file no longer has, so the module was crashing rather than failing a check, and two "span" checks took a max and a min over
a whole file that now holds four arms instead of three, which quietly widened what they measured -- both now name their arms.

**Not done, deliberately.** `--finalize` and `--blend` were not re-fitted, so the mixing result still uses the 30-draw
CatBoost finalist. That is disclosed in the report where the blend numbers are given, and it makes them a lower bound.

## 93. The library difference does not survive a change of nuclease (10 Dec; the user: "if catboost is really better than xgb, should we use it for facer instead?", then "run the espcas9 test", then "add it to the appendix, and keep cat167 for the blend")

**Verified. The answer is no, and now for a measured reason rather than an inherited one.** Every number favouring CatBoost
had been measured on the cohort its 200 draws were searched on: design A's folds contain development genes, and design B's
withheld genes are the same screen and the same organism. The out-of-sample test is crisprHAL 2's own **eSpCas9** split --
a different nuclease, its own training and test files, seen by no draw of any search.

| arm on eSpCas9 | ρ | over crisprHAL 2 | fit s |
|---|---|---|---|
| tuned XGBoost (`d099x`), as shipped | **0.8107** | +0.0286 [+0.0239, +0.0331] | 19.0 |
| `cat167x`, the 200-draw CatBoost finalist | **0.8081** | +0.0260 [+0.0214, +0.0305] | 13.7 |
| nine-model blend | 0.8095 | +0.0273 | 143.7 |
| frozen baseline | 0.7842 | +0.0021 [-0.0031, +0.0072] | 1.6 |

The ordering **reverses by 0.0026**, about four times the +0.0007 CatBoost shows on the E. coli folds. The split resolves
models that genuinely differ -- the frozen baseline is 0.026 behind the tuned fit there -- so this is not a null from a
blunt instrument. Taken with section 92 the pattern is complete: the deeper search bought **+0.0021** on the development
folds it optimises, **+0.0007** against the shipped model on a protocol those folds feed, and **-0.0026** where nothing
could be tuned for. That is the clearest demonstration of search-budget selection pressure in the project, and it is the
more interesting result than the library comparison it came out of. *Limitation:* the condition stores each arm's paired
interval against crisprHAL 2, not a paired bootstrap of the two FACER arms against each other, so the reversal is a point
estimate; what is interval-backed is that both beat crisprHAL 2.

**One flag added, chosen to generalise rather than special-case.** `--mix` labels its arm "mixed ensemble", so scoring
`cat167x` through it would have evicted the row the report's 0.8095 blend figure lives in -- the same clobber that cost
`lgb_vs_xgb_confirm.csv` its other three arms earlier in the day. Rather than overwrite and restore, `vs_crisprhal.py`
gained **`--arm LABEL=NAMES`** (repeatable): it names its arm, so any number of single-model arms sit beside the mixed
ensemble. `--mix`'s group semantics are untouched and every recorded invocation still means what it did. The run that
produced the table above carried both, and **the blend's row reproduced to six decimals** (0.809455), which is the
evidence that adding the arm disturbed nothing.

**Written up in the appendix, on instruction.** `PROGRESS_REPORT.md`'s library bullet carries the result, and its heading
changed: it read "FACER is an XGBoost model for a historical reason rather than a measured one", which this test makes
false. The Doc's appendix D.4 gained a third 🜸 paragraph after Table D.1, recorded with its provenance in
`PAPER_EDITS.md`; as always the wording is marked for the authors to rewrite, not offered as final prose. Fifteen pins in
`report_checks_R7.py`, including the blend row as a standing faithfulness check.

**The blend keeps `cat167`, on instruction and on the evidence.** Its members come from `best_of` on stage 1, which picks
`cat167` at 2,000 trees rather than the stage-2 `cat167x` at 2,400. After this result the deeper-searched variant has no
claim to special treatment, and forcing it in would have selected the CatBoost member by a different rule than the
LightGBM ones. The refit itself is still parked part-way: `--finalize` wrote the two LightGBM members and the 60 cached
prediction files survive, so `mix_ecoli --finalize --blend` resumes at the CatBoost members.

**A slip of mine, caught by reading the result back.** The inserted paragraph's marker came out as 🌸 (U+1F338) instead of
the project's 🜸 (U+1F738) -- one wrong surrogate pair. `paper_marks.py` counts 🜸, so a silent miscount was one character
away. Verify a marker by its code point, not by how it looks in a terminal.

## 94. Two wrong claims in one hour, and the check that would have caught both (10 Dec; the user: "the transfer being all lgbm is a major issue, you have to check through results to see if this is legit ... i've asked you to check the report so many times, how could a blatantly wrong statement be written in? what about the things i didn't point out ... you should check all the claims in the report just in case")

**The failure.** The library bullet of Appendix B said the interpretability, cost, size and transfer results were **all**
measured on the shipped XGBoost fit. That was written as a justification, without reading the files. Two of them --
`transfer.csv` and `transfer_model.csv` -- are LightGBM throughout. Every *number* in the sentence was right, so the
audit passed: 4,500 checks verify numbers against files and **nothing checked attributions**. Asked about it, I then
wrote a correction saying the transfer results are "LightGBM throughout", which was wrong in the same way -- it
generalised from two files without reading `transfer_retention.csv`, which backs the report's transfer table and is
`model = xgboost` in all 180 rows. Two unverified provenance claims in one hour, neither visible to any check.

**What is actually true**, file by file:

| result | model | was it disclosed? |
|---|---|---|
| headline paired transfer table (`transfer_retention.csv`, since 7 Dec) | xgboost, 180/180 rows | yes, explicitly |
| superseded unpaired ladder (`transfer.csv`, `transfer_model.csv`) | lightgbm | no -- now states it |
| FACER vs crisprHAL nuclease/kingdom | xgboost (`facer_*` arms) | yes |
| `headtohead.csv` -> +6.28 pick percentile | lightgbm | **no** -- now states it |
| `headtohead.csv` -> flank layer increments | lightgbm | yes, already did |

**The new guard: `sgrna/paper/provenance.py`, called by `verify_numbers` so `./run_audit.sh` covers it.** For every
`` `name.csv` `` cited in a document it compares the libraries named in the citing paragraph with the libraries present in
that file's model column, and fails on either a **contradiction** (the paragraph names one library, the file has no row
from it) or a **silent non-default** (the file is one non-XGBoost library and the paragraph names no model, so it reads
as the shipped fit). Paragraph granularity, because the documents hard-wrap; table rows judged individually, because the
first run flagged seven findings of which five were one Markdown table being treated as a single paragraph. Scoped to
the documents that make claims -- `CODE_MAP.md` and `results/INDEX.md` are inventories whose rows imply no model.

**It immediately found three more, in two documents I had not looked at**, which is the answer to "what about the
things I didn't point out": `results/RESULTS.md`'s transfer row quoted the superseded LightGBM figures with no model
named, and the +6.28 figure in `PROGRESS_REPORT.md` named none either. All three now name their model. The same sweep
over **cohort** (curated vs published) and **protocol** (random-row vs gene-grouped) attributions found **zero**
contradictions, so the defect was confined to the model class.

**Claims removed rather than repaired.** On instruction, two passages are gone instead of corrected, because the work
behind them has not been done: no cost table holds a CatBoost or LightGBM arm, so nothing is known about their inference
time, size or memory and the report now says so; and the importance-agreement tables are computed on the **full
redundant pool**, not on the lossless pool of design F, so no claim about whether a gain-based reading of the model
survives a library change is made at all. `importance.py` has no pool option, which is why that measurement does not
exist yet.

**A coupling worth naming, found while checking the above.** `vs_crisprhal.member_specs` takes a member's tree count
from `mix_finalists.csv` when the name is listed there and from `draw_k` otherwise. Refitting the blend moved `cat015`
off the finalist list, so its tree count went from 1,200 to 1,600 and the published eSpCas9 blend figure moved from
0.8095 to 0.8099. The new basis is the better one (`draw_k` prefers the stage-2 count, not chosen on the protocol the
model is then scored on), but refitting the blend silently changes an eSpCas9 number, and that is now written down.

**One measurement added, which resolves a limitation I had been restating.** `_rows` gained a reference arm, so each
eSpCas9 arm is bootstrapped paired against the shipped fit and not only against crisprHAL 2. With LightGBM's finalist
scored there for the first time: shipped 0.8107, `lgb045x` **0.8090** (−0.0017 [−0.0028, −0.0006]), `cat167x` **0.8081**
(−0.0026 [−0.0043, −0.0010]). **Both intervals exclude zero**, where every interval on the E. coli cohort contains it:
the libraries tie on the cohort they were searched on and the shipped fit wins on a change of nuclease.

## 95. Cost, measured for all three libraries, and it reverses the argument I had been making (10 Dec; the user: "measure actual cost for everything before comparing them")

Two cost claims stood on nothing: that switching library would retire the stored cost results, and -- in chat -- that the
shipped fit is the cheapest. No cost table had ever held a CatBoost or LightGBM arm. Three flags and one bug later it
does, on the same arms the accuracy comparison uses, at the same 450-column width:

| model | trees | fit s/fold | ms per guide, batches of 10,000 | MB on disk | MB gzipped |
|---|---:|---:|---:|---:|---:|
| shipped tuned XGBoost (`d099x`) | 4,000 | 12.89 | 0.01433 | 10.23 | 2.71 |
| LightGBM (`lgb045x`) | 4,000 | 16.85 | 0.04847 | 5.78 | 1.88 |
| CatBoost (`cat167x`) | 2,400 | **7.83** | **0.00082** | **1.45** | **0.73** |

**CatBoost is cheaper on every axis measured** -- 0.61x to fit, **0.06x** to score a guide, 0.14x to store. Its speed is
its tree shape, not its size: oblivious trees apply the same `depth` comparisons to every row, so 2,400 trees of depth 5
are 12,000 split conditions and 76,800 leaves against the shipped fit's 109,540 inner nodes. LightGBM is cheaper to
store (0.56x) and dearer to run (3.4x) and to fit (1.3x). **So cost is not a reason to keep XGBoost; the transfer result
is the whole case.** The sentence that stood here before had it backwards.

**What it took, and what it found.**
* `--arm LABEL=NAMES` in `cost.latency`, as in `compare.vs_crisprhal`: `--members` labels whatever it is given "mixed
  ensemble", so a single-library model could not be measured beside the others.
* `_arm_sets`, because `model_side` and `main` each held the arm dict as a literal -- so `--arm` reached the model part
  and silently not e2e or locus.
* The two libraries in `cost.model_size`, each with its own serialisation and node accounting, constructed exactly as
  `latency._surrogate` constructs them so a size and a latency describe one model.
* **A bug in `_surrogate`:** it called every name absent from `mix_finalists.csv` XGBoost, a third copy of the
  name -> (library, tree count) rule, and it was wrong. It now goes through `member_specs`, the one place that owns that
  rule, which also guarantees a cost number and an accuracy number for the same name describe the same model.

**Two stale numbers found on the way, both of a kind the audit cannot see.**
* `cost_facer.csv`'s blend row said **24,800** trees. It had been measured on the pre-refit members while the sentence
  beside it already named the new ones; the pin matched the file, and the file had gone stale. Now **26,000**.
* Re-timing moved every wall-clock level a few percent, so the published forward-pass ratios went from 73x and 633x to
  **77x** and **641x**, and the tuned configuration's 0.018 ms per guide to **0.017**. The report already said levels do
  not carry between sessions and that these rows rest on ratios measured inside one run; the pins now follow the file
  instead of standing as constants.

**Still not measured, so still not claimed:** whether a gain-based reading survives a library change. The
importance-agreement tables are computed on the full redundant pool; `importance.py` has no pool option, so the
measurement on design F's lossless 712-column pool does not exist and nothing about interpretability portability is
claimed anywhere.

## 96. Appendix D.5 restructured: one table, two columns, every cell paired (10 Dec; the user: "just do 1 table with a CONFIRM genes column and a transfer column, with error estimates. and the paragraph should be more interpretation, less re-presenting the same information")

The teammate had already cut the table to the withheld-genes column and dropped the `cat015` row, so what was missing was the
transfer column and the intervals. Table D.1 is now three columns, and every cell carries ρ with the paired difference against the
shipped fit:

| Model | Withheld CONFIRM genes | crisprHAL 2 eSpCas9 split |
|---|---|---|
| XGBoost (tuned, 202 draws) -- FACER as shipped | 0.7215 (reference) | 0.8107 (reference) |
| LightGBM (tuned, 200 draws) | 0.7221 (+0.0005 [-0.0009, +0.0021]) | 0.8090 (**-0.0017 [-0.0028, -0.0006]**) |
| CatBoost (tuned, 200 draws) | 0.7229 (+0.0013 [-0.0009, +0.0037]) | 0.8081 (**-0.0026 [-0.0043, -0.0010]**) |

**Read down the columns: every interval on the left contains zero and neither on the right does.** The libraries tie on the cohort
their searches ran on and the shipped fit wins on a change of nuclease. That is a stronger statement than the section used to
make, and it is the one the paragraph now interprets instead of reciting.

The paragraph it replaced began "FACER is kept as an XGBoost model because its interpretability, cost and transfer results were
all measured on that fit" -- false, and the origin of §94 and §95. Its replacement says what the measurements settle (the tie, the
resolved reversal, the +0.0021/-0.0026 budget asymmetry, the three cost ratios) and says plainly that interpretability portability
has not been measured on the lossless representation, so nothing is claimed about it. It carries 🜸, because the prose is written
from this side and the report has to read as human-written; the cells do not, because cells are corrected on instruction.

Marks re-counted in both live tabs afterwards: **eleven ♄** (five in the report tab, six in the appendix) and **one 🜸**. The
marker has done its work a third time -- the teammate rewrote all three 🜸 passages of that morning in their own words and took
the marks off -- so `PAPER_EDITS.md` now carries one outstanding entry where it carried three, and `paper_marks.py` no longer pins
the matched-folds statistics the Doc has stopped making. A pin for a claim a document no longer makes is a pin that cannot fail.

## 97. The redundancy explanation of the importance instability does not survive a width control (11 Dec; the user: "before saying anything about interpretability, use the no-redundancy featurisation", then "build it")

**Verified, and it overturns a claim the report had been making.** The section *A non-redundant representation is
readable column by column* rested on two figures -- SHAP agreeing between the five tree families at 0.872 per column on
the 104-column compact representation against 0.496 on the published matrix -- and read the difference as the
redundancy's doing. `importance.py --pool` now runs the seven-family protocol on a ladder of pools cut from the same
matrix, on the same folds, seed, models and 300-column budget, with a **width-matched control** beside two rungs: the
control keeps its rung's family-A columns and replaces the rung's guide indicators with the same number of published
base columns drawn at random, so width, budget and family A are matched and the restatement is left in. Agreement below
is over **every column of the pool**, meaned over the 10 tree-family pairs and 3 folds
(`importance_pool_ladder.csv`, 30 rows).

| pool | columns | model rho | gain | SHAP | permutation |
|---|---:|---:|---:|---:|---:|
| `lossless` -- design F's pool | 712 | 0.558 | 0.586 | 0.700 | 0.326 |
| its width control, 3 draws | 712 | 0.335-0.470 | 0.701-0.718 | 0.772-0.786 | 0.184-0.236 |
| `mono` -- dinucleotides dropped | 422 | 0.509 | 0.485 | 0.684 | 0.317 |
| `compact` -- 74 indicators, 24 composition columns | 98 | 0.497 | 0.587 | **0.849** | 0.783 |
| its width control, 3 draws | 98 | 0.164-0.384 | 0.808-0.822 | **0.923-0.938** | 0.526-0.575 |

Three results, and the first is the one that retires the claim.

**The redundant control agrees more about columns than the pool it controls**, on gain and on SHAP, at both widths and
in all six draws -- by 0.08 on SHAP at each width and by 0.12 and 0.23 on gain. Taking the restatement out does not
stabilise a per-column reading.

**The 0.496-against-0.872 contrast is a support step and a width step, with nothing left over.** The two numbers were
never comparable: 0.496 is a correlation over the union of the two models' top-300 sets, 446 of 6,580 columns (600 less
the 154.1 they pick in common), while 0.872 is over a whole 104-column pool, `compact_model.py` having no selection step
at all. Widening the support of one unchanged fit from its top 404 columns to all 712 moves SHAP agreement 0.572 ->
0.700, and narrowing the pool 712 -> 98 at that whole-pool statistic moves it 0.700 -> 0.849: +0.128 then +0.149, which
is the entire gap. The `compact` rung reproduces the published figure paired, at 0.849 against 0.872.

**Design F's pool is lossless and still restates itself**, which is why it sits at the bottom of the ladder and why
"lossless" was the wrong word for this argument. 252 of its 290 dinucleotide indicators are exactly the elementwise
product of two of its 74 mononucleotide indicators, on every non-missing row; the other 38 cannot be checked because one
of their mononucleotide columns is absent from the published matrix (`importance_restatement.csv`). The pool spends 364
columns on 74 columns of information.

The one method that **does** reward a non-redundant pool is **permutation importance**, alone among the three in being
defined against held-out accuracy: +0.12 at 712 columns and +0.23 at 98, every control draw below its rung. Where a
column has a near-copy, permuting it removes no information and the measurement is suppressed.

**The confound, and why the 712-column half of the table survives it.** A width control is also a less predictive pool,
and a weaker signal would push gain and SHAP up and permutation down, which is the pattern seen -- so predictive power
had to be checked before any of the six differences could be read. At 712 columns two of the three draws come within
0.09 and 0.10 rho of their rung on the five-family mean (0.470, 0.454 against 0.558) and within 0.05 and 0.06 on XGBoost
alone (0.542, 0.529 against 0.592, one fold, `importance_pool_accuracy.csv`), and those two draws still agree more than
the rung -- 0.710 and 0.701 on gain, 0.772 and 0.773 on SHAP. At 98 columns all three controls score 0.164 to 0.384
against 0.497, so that half is the confounded half and the conclusion rests on the other. A deliberately *more*
informative redundant pool was tried and is worse: 364 random trimer indicators with family A reach 0.391 to 0.408,
below the random-base draws, a sparse trimer subset having stopped encoding the 20-mer.

**Two corrections to the module while it was open.** `block_of` and three places in the header said the importances are
aggregated to **twelve** semantic blocks; both result files carry **fourteen**, and the published matrix leaves two of
the sixteen possible labels empty. The report already said 14 in both places it matters, so only the code was wrong.
And `reduced_columns`, which `faithfulness --reduced` uses, is **775** columns where `--pool lossless` is **712**: the
lossless pool is a strict subset and the 63 extra are the `published hand-named` and `protospacer indicators: unmapped`
blocks. Both are kept, each backing a stored result, and neither should be quoted as the other.

The open-question disclaimer under the cost table is replaced by the measurement it was waiting for: gain importance
agrees between tree families at 0.050 on the full matrix and 0.183 on design F's pool by column, and at 0.531 and 0.576
by block, where SHAP reaches 0.496 and 0.572 by column and 0.800 and 0.914 by block. The block-level reading ports
across libraries on either pool; the per-column gain reading ports on neither, and taking the restatement out does not
change that. The claim in the Doc is confined to the *Draft material not in the main text* tab -- the live report and
appendix tabs do not carry it -- so nothing was marked.

## 98. The libraries separate only where the labels were never optimised against, and the eSpCas9 split is not the clean holdout the appendix called it (11 Dec; the user: "do a few more transfer measurements for catboost and lgbm", then "is there leakage for the transfer measurements?")

**Two protocols added, no code written.** `vs_crisprhal.py --arm LABEL=NAMES` already existed for exactly this, so the two
finalists were scored on crisprHAL 2's WT-SpCas9 split and on our own five folds without touching the module.

| protocol | the nuclease the searches used? | shipped XGBoost | LightGBM (lgb045x) | CatBoost (cat167x) |
|---|:-:|---:|---:|---:|
| crisprHAL 2's eSpCas9 split (already stored) | no | 0.8107 | 0.8090, paired −0.0017 [−0.0028, −0.0006] | 0.8081, paired −0.0026 [−0.0043, −0.0010] |
| crisprHAL 2's WT-SpCas9 split (new) | yes | 0.7172 | 0.7166 | **0.7177** |
| our five folds (new) | yes | 0.7256 | 0.7263 | **0.7271** |

On both new protocols CatBoost comes out nominally **ahead** of the shipped fit, as it already does by +0.0007 on the
CONFIRM genes; on the eSpCas9 split it is behind with an interval that excludes zero. The libraries separate on one
protocol out of four, and it is the one whose labels no search optimised against. Neither new condition computes a paired
interval against the shipped fit -- `_rows` is given a reference arm only for `espcas9` -- so those four new figures are
point estimates and no reversal is claimed to be resolved.

**The leakage question, asked and answered.** No protocol leaks across its own train/test boundary: 0 shared protospacers
in the eSpCas9 split (the loader subtracts the test rows from the training indices), 0 in the WT split, and 0 in all five
folds, whose 33,567 cohort rows are 33,567 distinct protospacers. The overlap is in the **search**: 6,778 of the eSpCas9
test file's 11,898 guides are curated-cohort guides, scored by every draw under their WT labels. Those two counts were
already in the report's eSpCas9 tuning section, together with its locus-proximity paragraph, so nothing here is new
except the three disjointness checks -- and the finding that **the appendix asserts what the report contradicts**:
D.5 called the split "unseen by every draw of every search". Marked ♄ (entry 21), not rewritten.

The overlap does not explain the separation. The three finalists had near-equal exposure to it (202, 200 and 200 draws on
one cohort), so neither alternative is differentially leaked; and a deeper search over overlapping guides predicts
CatBoost should score *better* on that file, not worse, which is the opposite of −0.0026.

**A stale number found and re-baselined.** Re-running both conditions reproduced every arm to the last bit **except the
blend**, which moved +0.0002 in each (wt 0.720971 → 0.721182, folds 0.729255 → 0.729490). Two consecutive runs of `wt`
agree bit-for-bit, so the blend is deterministic and the stored rows were simply stale -- written before the current
blend definition, in files untouched since the flatten commit, while `vs_crisprhal_espcas9.csv` reproduces exactly. Only
`verify_numbers.py` quoted the old values; no document did. The pins now carry the reproducible ones, with the reason
recorded beside them.

**Also in D.5, on instruction:** a roster paragraph naming the eleven classes that were run and never searched. Of 18
distinct classes across the two inventories, six were ever searched -- three with the full two-stage search, three
(extra trees, a neural network, ridge) with a stage-1 search of their own -- and a search of their own did not close the
gap for those three (0.666, 0.692, 0.647 against 0.725). The three searched libraries were already the top three untuned
classes, so the budget did not create the ordering it was spent on.

## 99. CatBoost's own representation was never tested; testing it says the library claim is representation-dependent, and the first control I used was a straw man (11 Dec; the user: "catboost is meant for categorical data... would that change things significantly?", then "check through your experimental design to make sure it can stand up to questioning")

Every CatBoost arm in this project had been fitted on the one-hot indicator matrix, where ordered target statistics and
automatic feature combinations do nothing. Nothing outside `compare/boostmec.py` had ever passed `cat_features`. So the
library comparison never exercised the mechanism CatBoost exists for. `cohorts/categorical_encoding.py` does.

**The answer to the question asked: no, and the mechanism is actively worse.** Holding library and input fixed and
flipping only `one_hot_max_size`, plain one-hot beats target statistics by **+0.0114** at each arm's best depth and
**+0.0128** at matched depth 4 (0 of 15 folds). The whole narrow representation is **-0.0152** behind the shipped one at
its best, **-0.0266** for the native arm.

**What survives and matters: the library claim is representation-dependent.** With the encoding fixed, CatBoost leads
XGBoost by **+0.0095** at best depths on the narrow representation -- an order above the 0.0007 separating the three
libraries at equal budget on the shipped matrix. "The library is not load-bearing" is true of the shipped representation
and not in general.

**Three design faults found by checking, two of them mine and caught only because the check was run.**

1. *The control was a straw man.* The first pass compared CatBoost's target statistics against XGBoost on the 20
   positions coded as integers 0-3 and reported +0.0251 as the categorical mechanism's worth. Integer coding forces
   threshold splits on an arbitrary A<C<G<T order and costs **0.0232** against one-hot in the same library, so 79% of
   that margin measured the control's handicap. The decomposition only exists because the one-hot control was added:
   +0.0251 = +0.0199 handicap + 0.0052 residual, and the residual is not the mechanism either.
2. *Matched depth is not neutral across representations.* Each arm peaks at a different depth (10, 8, 6, 6), because a
   representation that must compose what another precomputes needs more of it. Depth 8, chosen first, sits past
   XGBoost-on-one-hot's optimum, which inflated the library effect from +0.0095 to +0.0180. The project's
   matched-settings convention is right for comparing classes on one representation and wrong across representations.
3. *Information fairness had to be proven, not asserted.* The claim that the narrow representation is no poorer rests on
   every kept base column being a function of the 20-mer: 88 positional ones are constant within the bases their names
   name, and the other 130 are binary indicators with **held-out R² = 1.0000**. The first version of that check used
   *training* R², which a depth-14 tree can fake.

Also checked and not assumed: CatBoost really was in CTR mode by default (bit-identical to forced CTR, different from
forced one-hot); the gain ranker is genuinely gain (default `feature_importances_` identical to `importance_type="gain"`,
300/300, against 177/300 for `"weight"`); the object round-trip for the flank block is exact; and the reference
reproduces the stored design-C `xgboost` row (0.7081 against 0.7083).

**The blend arm the user asked about first was dropped on their instruction** -- every 50/50 blend with the reference
scored below the reference alone and residual correlations were 0.93 to 0.98, so it added nothing worth reporting.

**Two files damaged and repaired in the same session.** `--reduced` was re-run with `--fixed 5 15 30`, copied from the
module header's own example rather than the defaults that produced the stored numbers, which replaced the `top 20
columns` and `random 20 columns` arms four audit pins read and turned them to `nan`. Re-running with the defaults
restored them exactly (-0.0150, max -0.0113, min -0.0198, random +0.0006). Earlier the same day `vs_crisprhal_wt.csv`
and `_folds.csv` had their blend rows re-baselined for a different reason (§98).

## 100. Which columns SHAP ranks highest, on both representations, and the same biology under two sets of names (11 Dec; the user: "according to SHAP, what are the most important columns? for the whole thing and for the reduced set")

The ranking was being computed on every faithfulness run and thrown away: `faithfulness()` sorted the SHAP vector and
stored only `seed_column` for cluster rank 1, leaving ranks 2-5 unnamed. `--top-columns` now stores it
(`faithfulness_shap_columns.csv` and its `_reduced` counterpart; three random folds x XGBoost and LightGBM).

| | full, 6,580 columns | reduced, 775 columns |
|---|---|---|
| 1 | `p20basepair.Hbond.energyraw` **4.95%** | `V80` = T at position 20 **4.28%** |
| 2 | `p19dimer.Hbond.energyraw` 2.87% | `V73` = G at position 18 3.29% |
| 3 | `p19dimer.HLgap.eVEraw` 2.22% | `V78` = A at position 20 2.99% |
| 4 | `CCsgRNA.raw` 2.14% | `sgRNA.gcsgRNA.raw` 2.92% |
| 5 | `sgRNA.gcsgRNA.raw` 2.14% | `CCsgRNA.raw` 2.43% |
| 6 | `p18basepair.Hbond.energyraw` 2.07% | `GGsgRNA.raw` 1.83% |
| top six | **16.4%** of all SHAP | **17.7%** |

**The two representations rank different names and the same biology.** Only 11 of 20 names are shared, which understates
the agreement: the full matrix's head is duplex energetics at positions 20, 19 and 18, the reduced set's is the raw base
identities at 20, 18 and 19, and the first column of each list is a function of the single base at position 20 -- every
positional column being determined by the bases its name points at (88/88, §99). Both then carry the same guide-wide
composition columns and the same two flank columns. Independent of the gain reading, this puts position 20 first by a
second method, the end that already held 63% of the champion's split gain.

**Only the very head is stable.** Position 20 is rank 1 in all six fold-model runs of both representations, and
`p19dimer.Hbond.energyraw` is rank 2 in all six of the full one, but third place already moves -- ranks 3 to 8 on the
full matrix, 2 to 4 on the reduced. So the head and the shares are quoted and no ordering past them is, which is what
the 11 December ladder predicted for per-column SHAP on a pool this wide.

## 101. Position 20 by perturbation: forcing the base and removing the position, each against its own control (12 Dec; the user: "test position 20 by perturbation", then "be sure to combine code together when necessary ... for each file to be 'linear independent'")

Three readings already put position 20 first -- 63% of the champion's split gain in the eight PAM-proximal positions
(§14), SHAP rank 1 in all six fold-model runs of both representations (§100), and the largest cell of the model-free
position x base map (§21.2) -- and not one of them is a perturbation. The first two say where a fitted tree put its
splits, which Finding 5 says is a statement about the selector on a matrix as redundant as this one (claim 1); the third is a marginal
statistic, confounded by everything that travels with the base at position 20. So: change the base and re-score, and
take the position away and refit.

**Position 20 is the base immediately 5' of the NGG PAM.** Checked in the code rather than assumed: `build/genome.py`
defines the PAM as "the 3 nt immediately 3' of the protospacer" and sets `proto_start0 = pam_start0 - length`, and
`build/a_flank_fast.py` puts the PAM's N at protospacer offset 20. Every one of the 33,567 curated guides carries an
NGG PAM (CGG 12,280, TGG 9,350, AGG 7,240, GGG 4,697) in a column of its own, outside the flanks.

**The substitution is exact, which is the only reason it is worth running.** 6,169 of the 6,517 columns are a pure
function of the 20-mer, and `build/base_fast.column_plan` rebuilds any subset of them from base codes, so forcing
position *p* to base *b* gives the feature vector the pipeline would have produced had the genome read that way. The
audit puts the rebuild error at **0.0** over 800 random columns x 800 guides, and every one of the 15 folds asserts it
again on its own selected columns before sweeping. This is what permutation importance cannot do here: permuting one of
the 355 columns that carry position 20 makes a row no sequence can produce, so the model is scored off its own support.
Of the 348 family-A columns exactly **four** read the protospacer at all (`eng.flank.qct.dimer.{HLgapeVE,Hbondenergy,Hbondstacking,Noelectrons}.u1`,
whose dimer window opens at u1 and so covers position 1) plus the up-window summaries, which dilute one such value
across 50 to 1,000 -- and only position 1. Holding the flank fixed is therefore exact for positions 2 to 20 and slightly
wrong for position 1 alone.

**Forcing the base: the PAM-proximal three are a different order of magnitude** (`importance_positions_profile.csv`,
`_substitute.csv`; three seeds x five folds, every held-out guide, the fold's own `facer_default` fit at rho 0.7085
(sd 0.0067); the figure is the mean over guides of the spread of the prediction across the four forced bases, in SD of
the label).

| position | 20 | 18 | 19 | 16 | 17 | 15 | 14 | 13 | 2 | 11 | 3 | 10 | 8 | 12 | 4 | 9 | 1 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| range (SD) | **0.7916** | 0.6109 | 0.5649 | 0.3750 | 0.3710 | 0.3137 | 0.3117 | 0.1890 | 0.1328 | 0.1307 | 0.1246 | 0.1227 | 0.1208 | 0.1112 | 0.1091 | 0.1084 | 0.1021 | 0.0761 | 0.0490 | 0.0413 |

Position 20 is the widest in **15 of 15 folds**, its narrowest margin over the runner-up is **0.1606 SD**, and its
across-fold sd is 0.0078. The nineteen other positions are the control: the question "is 0.79 large?" has no answer
without them, and they supply both a floor (0.041 at position 7) and the shape -- flat to position 13, then a climb
over the seed region.

**Taking the position away: 93 to 133 times a count-matched random drop** (`importance_positions_ablate.csv`). Dropping
every column that is a function of a position, re-selecting 300 columns inside what is left and refitting, at two
depths because a null at one capacity is not a null. All 20 positions were profiled at seed 41; positions 20, 18, 14 and
4 were run on all three seeds and given an arm that drops the same *number* of columns drawn uniformly from all 6,517.

| arm | dropped | loss, depth 4 | loss, depth 8 | matched random, d4 | excess over it, d4 | ratio | excess, d8 | ratio |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| position 20 | 355 | **0.1120** [0.1105, 0.1134] | **0.1190** [0.1171, 0.1210] | 0.0012 | **+0.1108** [+0.1095, +0.1121] | **93x** | **+0.1181** [+0.1164, +0.1199] | **133x** |
| position 18 | 1,028 | 0.0698 [0.0678, 0.0718] | 0.0773 [0.0755, 0.0790] | 0.0012 | +0.0686 [+0.0666, +0.0707] | 58x | +0.0763 [+0.0745, +0.0782] | 84x |
| position 14 | 1,290 | 0.0170 [0.0160, 0.0180] | 0.0183 [0.0168, 0.0199] | 0.0028 | +0.0142 [+0.0129, +0.0156] | 6x | +0.0165 [+0.0146, +0.0185] | 10x |
| position 4 | 1,288 | 0.0048 [0.0039, 0.0057] | 0.0058 [0.0043, 0.0073] | 0.0028 | +0.0020 [+0.0010, +0.0030] | 2x | +0.0044 [+0.0026, +0.0062] | 4x |

(Intervals are mean +- 1.96 SE over the 15 folds; the excess is paired within fold. Baseline rho 0.7085 at depth 4 and
0.7097 at depth 8.) **The control is the whole point.** A random drop of 355 columns costs 0.0012 and is not reliably
worse than keeping them at all -- it beats the baseline in 3 of 15 folds at depth 4 and 6 of 15 at depth 8 -- which is
the redundancy claim 1 established, reproduced here as a null. The positional drop of the same width costs 93 times as
much and is worse in 15 of 15 folds at both depths. So the redundancy that makes a column-level ranking meaningless
does not rescue position 20: nothing left in the matrix encodes it.

**The two instruments agree, and the depth does not matter.** Ablation loss against counterfactual range over the 20
positions: **rho 0.905** at depth 4 and 0.916 at depth 8. Depth 4 against depth 8: **rho 0.994**. The PAM-distal end is
flat on both -- position 7 loses 0.0005 at depth 4 and 0.0002 at depth 8, and costs anything at all in only 10 of 15
folds at depth 4 and 9 of 15 at depth 8. It is not alone in that: four positions (6, 7, 8, 10) are not worse in every
fold at depth 4, and seven (6 through 12) at depth 8.

**The two seeds those rank statistics were missing** (12 Dec, later the same day). The four numbers above are
correlations *across* the twenty positions, and until today sixteen of the twenty carried only seed 41 in the
`position` arm: positions 4, 14, 18 and 20 had three seeds, the rest one. The headline numbers of this section were
never affected -- they are all position 20, which had its three seeds -- but every statistic that ranks the positions
against each other was reading fifteen folds for four positions and five for the other sixteen. Seeds 42 and 43 were
run for those sixteen at both depths (320 refits, 39 CPU-minutes, `--append`), taking the file from 430 to 750 rows
with all twenty positions on three seeds. What moved: the two instruments' agreement fell, 0.919 to **0.905** at depth
4 and 0.923 to **0.916** at depth 8; the depths agreed slightly more, 0.992 to **0.994**; and the largest leak of the
twenty fell from 0.3649 to **0.3622**, which is position 20's own value, so the position that costs most to remove is
now also the one whose base is most recoverable from the survivors. The single-seed artefact that mattered most was
qualitative: position 7 looked like the only position not worse in every fold, and on three seeds the whole PAM-distal
end is noisy instead. Unchanged and re-audited: position 7's 0.0005 at depth 4, and position 20's +5.3-point leak
residual as the smallest of the twenty (checked against the sixteen recomputed positions, whose residuals run +6.1 to
+9.0 points; positions 4, 14 and 18 did not move).

**Base by base, the counterfactual reproduces the marginal map it cannot see** (`importance_positions_compare.csv`).
At position 20 the two agree in sign for all four bases, in order, and in total spread to 0.0001 SD:

| position 20 | A | C | G | T | spread |
|---|---:|---:|---:|---:|---:|
| counterfactual (this run) | +0.2278 | -0.2002 | -0.3485 | +0.3209 | **0.6693** |
| marginal (§21.2, no model) | +0.1933 | -0.1422 | -0.3216 | +0.3478 | **0.6694** |
| difference | +0.0345 | -0.0580 | -0.0269 | -0.0270 | -0.0001 |

The agreement is confined to the three positions that carry the signal: rho of the four bases is 1.0 at positions 20, 18
and 19 with 4 of 4 signs matching and spread ratios 0.9999, 1.0503 and 0.9794, and below them it collapses (rho 0.8 or
less, spread ratios 0.50 to 3.36, rho -0.4 at position 1 and -0.2 at position 4) -- as it should where both quantities
are near zero. **This is consistency between two readings of one dataset, not a deconfounding:** the per-base
differences reach 0.058 SD against an across-fold sd of 0.005, so they are systematic and not sampling, and the
cohort contains no instance of the experiment (below).

**The shipped artifacts, swept over their own training rows** (`importance_positions_shipped.csv`, `--shipped`). Both
rank position 20 first. `facer_default` gives 0.7926 there against the 0.7916 of the held-out refits, a difference of
**0.0011** (0.792622 against 0.791560; subtracting the rounded pair would say 0.0010), so for that model the training-row caveat does
not bind; `facer` gives 0.8535, and 0.0959 against 0.0396 at
position 7, responding 1.08 times as much at position 20 but 2.4 times as much where there is nothing to respond to.
**`facer` was never refitted held-out here, so its excess at the weak positions is unverified and could be
memorisation.** A single forced substitution at position 20 moves a prediction by a mean absolute 0.40 to 0.52 SD
(`facer_default`) or 0.42 to 0.55 (`facer`), largest for G in both.

**What survives in the matrix after the position is gone** (the `leak_accuracy` column). A four-class model reading the
dropped base off the surviving columns gets position 20 right 36.2% of the time against a 30.7% majority rate over the
whole cohort, not the held-out rows -- **+5.5 points, the lowest of all 20 positions** (the others run to +9.0 at
position 7). So the ablation is not a perfectly clean removal, but what is left is ordinary sequence correlation rather
than a column that escaped the filter, and it is least at the position that loses the most.

**Limits, and they are not small.** Nothing here was measured in a cell: these are perturbations of the model and the
screen's data, not of the enzyme. More specifically, **the cohort holds no two guides that differ at a single
position** -- checked at 20, 18 and 1, zero pairs each, and zero even when the PAM is allowed to differ, all 33,567
protospacers being distinct -- so the substitution is the model extrapolating to a sequence the screen never contained.
The biological reading that survives that is a gradient, not a mechanism: base identity in the PAM-proximal seed carries
the signal and the PAM-distal end carries almost none, now by removal-and-refit against a matched null rather than by
attribution alone. That matches the Cas9 seed literature, so it is a confirmation under a better instrument and not a
new claim.

**Consolidation.** The work went in as a fifth part of `interpret/importance.py` (`--parts positions`, steps
`audit substitute ablate compare`) rather than a module of its own, because it is that module's own argument carried to
its limit: `faithfulness` removes a column and its correlates, and a position is the same move with nothing left over.
Three duplications were collapsed in the process -- `importance.py` had been reading `v_column_mapping.json` by hand
where `build.decode_v_columns.load` exists for it, and carried its own copy of the quantum-column regex; one decode now
serves `block_of` (which region of the guide) and the new `positions_of` (which positions exactly), and `import json`
is gone from the module. `block_of` returns the same label for all 6,517 columns as before and `_v_positions` the same
dict, both checked column by column, so nothing downstream moves.

## 102. A bare machine, set up and checked: `run_bootstrap.sh` (12 Dec; the user: "put things on cloud compute ... in the long run, it'll be faster", then "yes, do that")

**Why, and what the honest gain is.** Nothing about the laptop is the bottleneck. The heaviest run of section 101, the
430-arm ablation, is 3,260 CPU-seconds with a median arm of 7.9 s, spread over 10 cores; the one direct hardware
comparison this project has measured is crisprHAL 2, 18.4 s/epoch on this CPU against 2.7x that on a T4 (section 59,
where that timing is recorded; there is no result file for it). A container with two to eight vCPUs would be slower per
arm, not faster. What
cloud buys is running independent arms at the same time and not tying up the machine, and that is the reason to make it
possible, not speed per fit. This was said to the user before anything was built.

**What stood in the way.** `data/` is 9.8 GB and `external_data/` another 3.1 GB, both outside the two repositories and
ignored by git, so a clone arrives with the code and no inputs; and there is no way to put 9.8 GB into a container from
here. The way through is that the inputs are reproducible rather than large: Part 1 rebuilds every file the models and
the experiments read in minutes, from inputs that are nearly all public.

**`run_bootstrap.sh`.** From a bare clone it puts the seven inputs of README Part 1.1 in place and runs 1.2 to 1.7.
Five are fetched from three public repositories, each pinned to the commit this project read it at: the MG1655 genome
and the gene table from `gitlab.pasteur.fr/dbikard/badSeed_public` at `da655dd`, crisprHAL's two curated guide files
from `github.com/tbrowne5/crisprHAL` at `db75343`, and PRECISE-1K's gene table from `github.com/SBRG/precise1k` at
`4829b83`. One ships in this repository (`sgrna/features/dinucleotide_shape_scales.tsv`). The seventh, Noshay et al.'s
198 MB published matrix, is a journal supplement with no fetchable URL, so it is given with `--matrix`, a local path or
a URL. Every one of the seven is then checked by SHA-256 against the file the stored results were made with, and the
script stops rather than build on one that differs; `--force` replaces it.

Two details are measurements, not preferences. crisprHAL is **not** cloned by default: the clone is 144 MB and ran at
about 100 KB/s when it was tried (34 MB in 5 min 47 s, then abandoned), while the two files the build actually reads
are 13 MB and GitHub serves a single file
at a pinned commit, so they are fetched directly (`--crisprhal-full` clones the repository for Part 3, which needs their
weights). The same route was tried for the Pasteur GitLab and it answers **403**, so CRISPRBact is cloned.

**The defect this found.** Step 1.5 does not run on a machine that has only the inputs Part 1.1 listed. Loading the
curated index calls `build_features._b_numbers`, which read PRECISE-1K's `gene_info.csv` unconditionally and died with a
`FileNotFoundError`; the module's own header had always named that file, but Part 1.1 had not, and the clean-export run
of section 49 had it in the project folder without noticing. The b-number exists only so family G can join PRECISE-1K
expression, and family G reads the same file itself, so the fix is a guard: without the file every `b_number` is None --
which is already what happens for the 369 reference genes PRECISE-1K does not name -- and the host gene, which comes
from the coordinates, is unaffected. Checked: with the file moved aside, `a_flank_curated.csv` comes out **byte for
byte** the same file, host gene assigned for 30,203 of 33,567 guides, b-number for 0. The bootstrap fetches the file
anyway, so the default path matches the laptop exactly; the guard is what makes the module honest about needing it.

**Run from nothing, and compared.** A `--depth 1` clone of the fork into an empty folder, `PY=` naming an existing
interpreter so nothing was installed, `--matrix` a local path:

| what | measured |
|---|---|
| end to end | **3 min 28 s**, exit 0 |
| fetched | **41.6 MB** (26.5 CRISPRBact, 14.1 crisprHAL, 1.0 PRECISE-1K) |
| built | 1.35 GB in `data/interim/` |
| `guide_index.csv`, `base_X.npy`, `base_meta.json`, `qct_lookup_tables.json`, `qct_columns.csv` (1.2), `v_column_mapping.json` (1.3), `expanded_X.npy`, `expanded_meta.json` (1.4) | all eight **byte for byte** identical |
| `curated_guide_index.csv` | **29** score fields of 33,567 print a 15th significant digit the stored file does not (`0.0045317231315458` against `0.00453172313154582`), which is the whole 29-byte size difference; read back with pandas all 33,567 compare **equal** and the largest difference over the five numeric columns is **0.0**, and read with Python's correctly-rounded `float()` the 29 differ by 1.0e-17 to 9.0e-17. Every other column, text and numeric, is equal in every row |
| `a_flank_curated.csv` | 33,567 x 349, same columns, max difference **0.0** over 348 numeric columns (the stored file prints fewer digits, so the bytes differ) |
| `models/facer{,_default}.{ubj,json}` | all four **byte for byte** identical |
| `design_check.csv` | same 24 rows, max difference **0.0** |

Then, on that machine: `interpret.importance --parts positions --steps audit` rewrote its stored result **byte for
byte**, and re-running one arm of its ablation (seed 41, position 20, depth 4) matched the stored rows at **0.0** in
`spearman`, `leak_accuracy`, `n_dropped` and `n_offered`, differing only in `seconds` (by up to 7.1). So a container
set up this way reproduces the work of section 101, which is the point.

**What it does not give you.** `./run_audit.sh` does not run there. It stops at
`data/interim/post_freeze/human/decoded.csv`: the audit reads interim files of the human, transfer and post-freeze
cohorts, which Part 1 does not build and whose own raw input is a second journal supplement. The audit therefore stays
where the whole of `data/` is, which is where it is run before every commit anyway. Also not fetched: the external
tracks families B, D2, E and G need, crisprHAL's weights, the TensorFlow environment of Part 3, Docker and Open MPI.

**Two bugs of my own, found by testing the failure paths rather than the happy one.** `--steps index,bogus` ran the
index step before noticing `bogus`, so the step list is now checked before anything runs; and an input that was present
but corrupted was silently re-fetched, although the header and the `--check` note both promised the script would stop.
Both are fixed, and all four paths were then run: an unknown flag exits 2 having done nothing, a bad step name exits 2
having done nothing, a corrupted input exits 1 and names the file, `--force` repairs it, and a missing matrix exits 1
saying what it is and where it comes from.

**The supplement turns out to be avoidable, and now is (the user: "yes do that, then commit and push").** Steps 1.2
and 1.3 exist to learn two lookup tables from Noshay et al.'s matrix -- `qct_lookup_tables.json` (27,393 bytes) and
`v_column_mapping.json` (611,193 bytes) -- and nothing else in the curated chain reads the matrix itself. Both now ship
in `sgrna/build/`, 624 KB of derived tables under version control, and with no `--matrix` the script copies them into
`data/interim/` and runs 1.4 to 1.7. So a container needs nothing hosted: clone, one command.

The one thing that did read the published frame on this path was a sanity statistic in `curated_matrix`, the count of
the 8,617 guides the two cohorts share, which it also writes into `expanded_meta.json` as `in_published`. It is now
conditional on `guide_index.csv` existing, and where that is absent the **key is left out** rather than written
all-False: `compare/headtohead` then raises `KeyError: 'in_published'` instead of quietly taking every guide for a new
one. Writing `null` would have been worse than either -- `np.asarray(None, dtype=bool)` is `array(False)`, silent. The
dict is built so the key keeps its position when it is there, so `expanded_meta.json` on a machine with the matrix is
unchanged to the byte.

Run from a fresh bare clone with no matrix anywhere, 6 of 7 inputs verified, **2 min 28 s**:

| what | measured |
|---|---|
| `expanded_X.npy` (33,567 x 6,169) | **byte for byte** identical to the stored matrix |
| `models/facer{,_default}.{ubj,json}` | all four **byte for byte** the committed files (`git status models` clean) |
| `curated_guide_index.csv` | max difference **0.0** over its 5 numeric columns, all 6 text columns equal in every row |
| `a_flank_curated.csv` | 33,567 x 349, max difference **0.0** over 348 numeric columns |
| `expanded_meta.json` | one difference only: `in_published` absent. Every shared key equal, order preserved |
| `qct_lookup_tables.json`, `v_column_mapping.json` | the shipped copies, identical to the built ones |

So the shipped models are reproducible from public data alone -- the genome, crisprHAL's two curated files, PRECISE-1K's
gene table and this repository -- which was not true of this project before today. What the route cannot build is the
published 13,880-guide frame: `guide_index.csv`, `base_X.npy`, `qct_columns.csv`, that flag, and what reads them (the
head-to-head, the anchor of Part 2.1). Asking for `--steps index`, `decode` or `cache` without a matrix is refused by
name rather than failing deep inside a module.

A shipped derived file can go stale, so `verify_numbers` now compares both against what `data/interim/` holds, wherever
that has been built; on a fresh clone there is nothing to compare and the check is skipped.

**A reproduce case that had been failing, and was not mine.** `./run_audit.sh --reproduce` came back 54 cases, 1
failed: `boostmec-size differs from the tracked file: model_size.csv`. The difference is one row's **position** -- the
stored file has `BoostMEC (released)` third, a re-run puts it last -- with all fourteen values, both hashes included,
identical. Checked against a clean `--depth 1` clone of HEAD with none of today's changes in it: the same difference,
so the case had been failing before this work, which is worth saying plainly because it sat inside the gate the guide
tells you to run before a commit. The cause is that all three writers of `model_size.csv` (two in `cost/model_size.py`,
one in `compare/boostmec.py`) dropped their own row and appended the new one. They now go through one `upsert_rows` in
`cost/model_size.py`, which replaces a row where it already sits and appends only a model the file does not name.
Re-running `boostmec size` then writes the tracked file **byte for byte**, and the four cases over those two modules
(`model-size-complexity`, `boostmec-oracle`, `boostmec-size`, `boostmec-compare`) all pass.

**And one gap in section 101's own commit, caught by the audit here.** `results/INDEX.md` is generated from
`git ls-files results`, and last night it was regenerated before the six `importance_positions_*.csv` files were staged,
so the committed index named none of them; the audit's "tracked files the index does not list" check read 6 against 0.
Regenerating after the files were tracked fixes it, and the lesson is the ordering: `code_map` has to run after `git
add`, not before.

**Not done, and the user's call.** Nothing has been moved to the cloud: this makes a container possible to set up, it
does not set one up. Hosting the 198 MB matrix somewhere a container can fetch is the one step that cannot be done from
here.

## 103. A gate for the command that adds a model to a cost table, and appendix E renumbered (13 Dec; the user: "yes, do both")

**`cost_repeats` had no `--reproduce` case, and could not have one.** The reproduce harness re-runs a module and fails if a
tracked file changes by a byte; a module whose output *is* a timing can never pass that. What can be checked is the thing a
rename would quietly break: the selection `_only` makes from the command line. `cost_repeats plan lgb045x cat167x` prints what
`inference` and `fit` would time under those names, what each part falls back to when none are given, and the message an unknown
name gets, and times nothing; `results/cost_repeats_plan.txt` is that output, and `cost-repeats-plan` is the 55th case. The
configuration tables moved out of `inference()` and `fit()` to module level (`SPEC`, `FITS`) so that `plan` reads the same objects
the timed parts run from -- a gate reading its own copy of the data gates nothing. The case bites: with `champion cat167x`, or
with `lgb045x` alone, the output no longer matches the stored file, and a name that is not in the table exits 1.

Writing it turned up three defects in the module's own header. Both libraries were dated **12 December** where the sessions in
the files say 13 December (`2026-12-13 09:20` and `09:23`). And the header claimed "all rows of one table come from one session",
which is the sentence that made me warn the user that adding a model would cascade through about 35 pinned numbers: it is false,
and was false before this week, because BoostMEC and crisprHAL 2 entered both files from their own commands. Each table holds
**four** sessions, one per command, which `paper_numbers_D` now asserts for the fit table as it already did for the scoring one.

**Appendix E renumbered in the Doc**, E.6 to E.5 and E.7 to E.6, closing the gap the deleted E.5 left: two `replaceAllText`
requests scoped to the appendix tab, one occurrence each, no other paragraph of any tab touched. The appendix's three
cross-references point at E.1, E.2 and E.4, all of them before the gap, so none needed changing. Markers unchanged at twelve ♄
(five in the report, seven in the appendix) and no 🜸.

**The quoted blocks in `PAPER_EDITS.md` had drifted, and nothing checks them.** `paper_marks.py` recomputes every number stated
about a marked sentence but cannot see the Doc, so a quote of it goes stale silently. Checking all **16** blocks against the live
tabs: the appendix's table labels had moved from the `3.x` series to `Ex` from the other side, so four references here and in
`paper_marks.py` were stale, and are corrected (3.3 is E4, and after the renumber below 3.5 is E5 and 3.6 is E6). Two entries are about sentences that are no longer in the paper
at all: entry 21's "unseen by every draw of every search", and the clause entry 20 records as having been fixed. D.5's paragraph
has been rewritten from the other side into four sentences, which is why the last 🜸 is gone and why entry 22's cost sentence --
still there verbatim, still ♄ -- is the only live mark in that section. Both entries are left standing rather than deleted,
because a sentence that is gone from the live tab may have been moved rather than dropped, and deleting entry 20 or 21 would also
retire their pins.

**The captions were renumbered too, on instruction** ("do the captions too"). They ran E1, E2, E2, E4, E6, E8 -- a duplicate and
three gaps -- and are now E1 to E6, one per section: three more `replaceAllText` requests in the appendix tab, one occurrence
each. Nothing referred to them. Neither tab's prose cites a table of appendix E anywhere, and the appendix's own
cross-reference list points at sections, so the only references to update were the four in this fork. Appendix E is the only
letter whose captions now line up with its section numbers; A, B and F number theirs sequentially within the letter, which comes
to the same thing only where every section has exactly one table.

**Not done.** `Table B.3 Family C columns` (section B.3) is written with a dot and without the period that `Table B4.`,
`Table B5.` and the rest carry. It is a style slip in a letter nothing asked about, so it is recorded here rather than changed.

## 104. The nearest-neighbour citation was the wrong paper, and the reference lists are numbered (13 Dec; the user: "fix the citations, though. It should be numbered list in alphabetical order everywhere")

The teammate's source-method match gate flagged family D as mis-cited. It was right, and the error was in four places.

(1) **The parameters are not SantaLucia & Hicks (2004).** `features/d_mechanics.py` cited that paper in two header lines while holding, value for value, Biopython's
`MeltingTemp.DNA_NN3` -- all ten Watson-Crick dinucleotides and both initiation terms -- which Biopython attributes to Allawi & SantaLucia (1997) and which
SantaLucia (1998) unified. Checked by importing both tables from the pinned Biopython (1.88, the version `README.md` installs): 10 of 10 dinucleotides equal
`DNA_NN3`, 9 of 10 also equal `DNA_NN4`, and the one that does not is AA/TT, -7.9 / -22.2 here against -7.6 / -21.3 there. The initiation terms separate them
outright: 0.1 / -2.8 and 2.3 / 4.1 here, where `DNA_NN4` uses a global 0.2 / -5.7 plus an A-T penalty of 2.2 / 6.9. Nine of ten values agreeing is why the wrong
year survived this long, so the citation is now pinned to the numbers in `paper_numbers_D` (six claims and two asserts under [D19]): swapping the table fails the
audit instead of leaving the reference quietly wrong.

(2) The header now cites SantaLucia, PNAS 95:1460 (1998), names `DNA_NN3` and Allawi & SantaLucia (1997) as the source of the values, and says what 2004 would
have given instead. `PROGRESS_REPORT.md`'s reference list was replaced the same way, with the curation sentence stating the 10, the 9 and the four AA/TT values.

(3) In the Doc, the appendix's B.4 sentence and its reference entry both said 2004. Both were corrected, and so was the DOI *hyperlink*, which `replaceAllText`
leaves pointing at the old target even once the visible text has changed -- the link had to be reset with `updateTextStyle`. Only the citation was touched; the
sentence around it is the teammate's and was left alone, and no marker was placed, because a citation is a fact and facts are corrected on request.

(4) **The reference lists are numbered now, in all four tabs that have one**: the report (10 entries), the appendix (23), Draft 2 (10) and Draft 1 (10), by
`createParagraphBullets` with `NUMBERED_DECIMAL_ALPHA_ROMAN` over each list's range. "Everywhere" was taken to include Draft 1, the record of what was sent to the
prof, because the change is formatting only and leaves its text identical; one `deleteParagraphBullets` puts it back if that tab is meant to stay exactly as sent.
All four were already in alphabetical order, checked by sorting the
author-and-year keys; nothing was reordered. Two appendix entries (the two UCSC ones) had lost their list formatting entirely and were plain paragraphs -- they
joined the numbered list and that inconsistency is gone. Read back after: all four lists `DECIMAL`, 53 entries, none unnumbered, all four still alphabetical, and
`References`, `D: Models` and `D.1` all correctly outside the range. `Hicks` now appears nowhere in any of the thirteen tabs, and `SantaLucia` twice, both 1998.

**A scanner bug worth recording.** My first pass reported 17 appendix entries, not 23, because it looked for the year in the first 200 characters of each
paragraph and two entries have author lists longer than that. The miscount would have truncated the bullet range and left six entries unnumbered. Match on the
whole paragraph.

**Draft 2, reviewed again, and two defects replaced** (the user, the same afternoon: "change the numbers and make simple edits where necessary. do not write, only
replace"). It equals the Actual Report line for line except its four Discussion and Conclusion paragraphs, so both defects were in text no later merge could have
reached: the Conclusion said *default FACER* where its own Tables 10 and 11 say *Untuned FACER*, and the label its tables use was put in its place -- its three
cost figures were checked and are right for that model (81x, 19x and 92.92% less stored, that last one 682,427 bytes against crisprHAL 2's 9,633,304), so only the
name was wrong -- and the double space in "25,922 eSpCas9 guides outside the  SpCas9 library" was closed in both tabs at once, 2 occurrences. All twelve in-text
table references resolve to captions. Three claims under [draft 2] in `paper_marks` pin the storage percentage, which no file holds.

**A third finding was withdrawn before it was acted on, which is the whole value of looking before replacing.** I had reported that the Discussion's "windows of
approximately 150-500 nt" overstated the range, on the grounds that only 150 to 300 nt are statistically indistinguishable from the best window (the ten symmetric
GC arms put the best at 200 nt, and 400 and 500 sit 2.73 and 2.38 sd below the 250 nt reference). That was the wrong criterion. **150 to 500 nt is the paper's own
audited range**: the Results state it as the windows "within 0.01 of the maximum", and `paper_numbers_D` pins it twice already -- [D5] counts six such windows and
[D24] asserts they are exactly 150, 200, 250, 300, 400 and 500 nt. Narrowing the Discussion to 150-300 would have contradicted the Results and broken two passing
checks. The six pins I had added for the stricter reading were removed; the reasoning is recorded at the end of `PAPER_EDITS.md` so the question is not reopened.

**Where A.1 belongs** (asked the same day): neither D.1 nor, mostly, the Methods. Three of its four sentences are already in the main text, the fourth -- NaN and
median imputation -- is in no tab at all and belongs in the Methods as one clause, and D holds one section per model, so iRF's section is the wrong home for
genome extraction. Written up at the end of `PAPER_EDITS.md`.

**Entry 22 fixed, and the mid-sentence label lower-cased** (the user: "lowercase the untuned mid-sentence, then fix entry 22"). Draft 2's Conclusion now reads
*untuned FACER*; the three *Untuned FACER* that remain in that tab are its two table labels and one sentence-initial use, so nothing else needed changing, and the
report tab had no mid-sentence case to fix.

D.5's cost sentence used to read "CatBoost fits in 0.61x, scores a guide in 0.06x and stores in 0.14x the shipped model's cost", and its three ratios were against
three different things: the 0.14x is CatBoost over the tuned model and was right, the 0.61x was a fold-fit figure of another session, and the 0.06x came from
`cost_facer.csv`, which times model prediction only, where Table 11 and every other cost figure in the paper are end to end with featurisation included. Fixed by
replacing the two numbers with that instrument's -- **0.79x** to fit, re-timed beside the rest of Table 11, and **0.86x** to score a guide end to end at the batch
of 100 Table 11 is measured at -- so all three ratios are now CatBoost over the tuned model. Nothing was reworded, which is the point: the defect was arithmetic
and the sentence needed no new prose, so the paper stays human-written. The old 0.06x stays pinned in `paper_marks` as what the model-only timer gives, so the
sentence cannot drift back to it, and the 15.3x disagreement between the two harnesses stays recorded.

**The first mark this side has ever taken off.** The ♄ on that sentence was removed with the fix, because a mark on a sentence that is now right is worse than no
mark. The appendix therefore goes from seven ♄ to **six** (entries 19, 12, 14, 17, 16 and 4), the report tab stays at **five**, and there are still no 🜸. Marks
are only ever removed when the sentence they sit on has been corrected on instruction; a wording mark still waits for a person.

## 105. Appendix A.1 deleted into the Methods, and appendix A renumbered (13 Dec; the user: "delete A1 and merge it into methodology. bump the numbering for A appendices up, and also those D appendices affected")

A.1 *Extraction of genomic sequence* was four sentences. Three were already in the main text: locating the 20-mer, the window lengths 50, 250, 500 and 1000nt, and the
position-specific features from the immediate target site are all in the Methods paragraph that begins "In order to construct features associated with long-range genomic
context", and the organism and accession are in the NCBI reference entry. The fourth was in no tab at all -- `impute`, `NaN` and `median` each counted zero in the report
tab -- so it was moved verbatim, as one sentence, to sit directly after the mapping sentence: "Unlocated or incompletely decoded guides are input as NaN (Not a Number)
and median-imputed inside the CSV." Applied to the report tab and Draft 2 in one request so the two stay identical (both paragraphs 898 characters before, 1,006 after);
Draft 1 was left as sent, at 898. Nothing was reworded.

The rest of A.1 was deleted and the section renumbered: **A.2, A.3 and A.4 are now A.1, A.2 and A.3**. The deletion was sent first, alone and under a revision guard, so
the document never held two A.1 headings. Tables A1 and A2 keep their labels: the appendix numbers its A tables in one series, not by section, and A.1 held no table.

**The provenance was kept rather than dropped.** A.1's "Codes used" and "Runtime artefacts" filenames were folded into the new A.1's own two lines, which is where
section G's single cross-reference "(A.1)" already pointed, so that pointer still resolves and G needed no edit. Folding them in also dropped three bogus autolinks:
`genome.py`, `qct.py` and `config.py` in the deleted line were linked to `http://genome.py` and the like, Google's autolinking of a bare filename, which no other
"Codes used" line in the appendix carries.

**Nothing in appendix D needed bumping, and that is a measured answer, not an assumption.** Every `A.<digit>` in all thirteen tabs was listed before the change and
again after: three section headings and one pointer in G, and no section of D -- nor of B, C, E or F -- names an A subsection anywhere. D.1 to D.5 are untouched. The
one numbering oddity in D is a style slip rather than a sequence one: `Table D.1.` has a dot where its sibling `Table D2.` does not, the same inconsistency as
`Table B.3` against `Table B4`. It is a label question tied to rewriting that passage, so it was left alone and is recorded in `PAPER_EDITS.md`.

The one wording consequence worth a person's eye: moved into the Methods, "inside the CSV" has no antecedent nearby, where in A.1 it followed the artefact list. The
sentence was moved verbatim because the instruction was to replace, not to write, so the choice of noun is left to the authors.

## 106. PAPER_EDITS.md cut back to outstanding work only (13 Dec; the user: "for paper edits, take out unnecessary history-keeping, don't list out every change ive already made")

540 lines to 277. What went: nine chronological "read again at HH:MM" paragraphs that tracked the marker counts session by session, replaced by one current count; the whole 🜸 section, because the Doc has no 🜸 left; entries 20, 21 and 22; the record of the Draft 2 merge; and the record of what was done to A.1. All of it is history, and history belongs in this file.

What stayed: the ten entries whose marks the Doc still carries (1, 4, 11, 12, 14, 15, 16, 17, 18, 19 -- eleven marks, entry 1 having two), the two Table 8 sections, the observations that are deliberately not marked, and the one thing left to decide.

**The mechanism was already specified, and unimplemented.** `paper_marks.py`'s own header said a closed entry "is taken out of `PAPER_EDITS.md` and becomes a row of its 'Closed' table, which keeps the figures the entry rested on" -- but no such table had ever been written. It exists now, seven rows, and it is what makes the trim safe: `EXTENSION_LOG.md`, `PROGRESS_REPORT.md` and `paper_marks.py` all cite entries by number, and every label in `paper_marks` that names a closed entry (`[5]` to `[7]`, `[9]`, `[10]`, `[13]`, `[D.1]`, `[D.2]`, `[D.5]`, `[D.5 entry 22]`, `[draft 2]`) now resolves to a row rather than to a deleted section. No check was removed, so nothing lost its audit: still 204.

That header was also wrong on a point of fact and is corrected: it listed entries **1 and 4 as closed since 7 December**, and both tabs carry their marks. It now names the closed set and says which labels back open entries.

**One mistake worth recording, caught by checking rather than by care.** My first pass of the rewrite assembled the kept sections and silently dropped two of them -- "Table 8 -- the three rows that still carry no interval" and "Two bootstrapped pairs for Table 8's first row, and they disagree" -- because the variable holding them was built and never concatenated. The file went from 540 lines to 225 instead of 277, and both dropped sections were outstanding work, not history. It was found by listing the headings of the result and comparing them with `git show HEAD`'s, and the two sections were restored from HEAD by line range. The lesson is the cheap one: after rewriting a document wholesale, diff its section list against the version in git before trusting it.

## 107. The two table labels that broke the appendix's one rule, and "the CSV" (14 Dec; the user: "fix the table numberings too, and change CSV to feature matrix")

**The rule the appendix actually follows.** Every lettered caption is `Table <letter><n>.` -- a sequential count inside the letter,
not a copy of the subsection number. Letter B shows that plainly: its seven tables sit in subsections B.1, B.2, B.3, B.4, B.5, **B.7**
and **B.11**, so the number after the letter counts tables, not sections. The whole set was listed before the change and again after:
**25** captions, A1 to A2, B1 to B7, D1 to D2, E1 to E6 and F1 to F8, each appearing exactly once, with no gap and no duplicate inside
any letter.

**Two of the 25 were written against that rule, and both are now fixed.** `Table B.3 Family C columns` carried a dot its siblings do
not and dropped the period they all end with; it sits in subsection B.3, which is how the subsection number came to be typed as the
table label. `Table D.1.` had the dot that `Table D2.` lacks, with both tables in subsection D.5. Two `replaceAllText` requests, one
occurrence each, matched on enough of the caption to be unique: they now read `Table B3.` and `Table D1.`. Nothing referred to either
label anywhere -- every `Table <letter><n>` in all thirteen tabs was enumerated, and the appendix's cross-reference list in section G
points at the numbered main-text tables only. The captions' runs all carried one style (Times New Roman, weight 400), checked before
sending, so the replacement could not strip formatting; read-back confirms it did not.

**The check labels were renamed with them.** `paper_marks.py` grouped these pins under `[D.1]` (**20** checks) and `[D.2]` (**6**),
which pointed at the Doc's table labels and would now point at nothing -- worse, a reader grepping the Doc for "D.1" lands on section
D.1, *Noshay et al.'s iRF*, which is the wrong place. They are `[D1]` and `[D2]`, and `[D.5]` keeps its dot because it names a section
rather than a table, so the two kinds of label are now told apart by their spelling. Four prose comments in `paper_marks.py` and one in
`reproduce.py` that named `Table D.1` were corrected with them. No check changed value.

**"Inside the CSV" is now "inside the feature matrix",** in both the report and Draft 2 (one `replaceAllText`, 2 occurrences; Draft 1
still carries the pre-merge paragraph and does not contain the sentence). This closes the one wording consequence §105 left for a
person: the sentence lost its antecedent when A.1 was folded into the Methods, and "feature matrix" is what the artefact behind it is
called everywhere else, `ecoli_feature_matrix.csv` included.

**The appendix's other 12 CSVs were left alone, deliberately.** Eleven are `Runtime CSV: <family>.csv` provenance lines and one is
F.4's "Refer to CSV file for full table"; each names a real `.csv` artefact, where "feature matrix" would be wrong. The only other
occurrence in any tab is "R's CSV reader" in the draft-material tab, describing `predict.R`'s behaviour.

The marks are untouched by all of this: **5** ♄ in the report, **6** in the appendix, **5** in Draft 2, and no 🜸 anywhere.

**Still not done, and recorded in `PAPER_EDITS.md` rather than changed.** `Table 5.1: Window robustness results` sits between Tables 5
and 6 in the main sequence. A sub-number is what a robustness check on Table 5's windows should have, so it reads as deliberate; giving
it a number of its own would renumber 6 to 11 in three tabs. That is the authors' structural call, not a style slip. (They made it the same day: §108.)

## 108. Table 5.1 became Table 6 and the rest moved up one (14 Dec; the user: "make 5.1 into table 6 and bump the rest")

**Eight `replaceAllText` requests in one batch, sent in descending order so that no replacement could be re-matched by a later one:**
11 to 12, 10 to 11, 9 to 10, 8 to 9, 7 to 8, 6 to 7, then 5.1 to 6, and last `Tables 6 to 8` to `Tables 7 to 9`, the one range
reference, which the singular searches never touch because `Tables 6` is not `Table 6`. **28** occurrences changed: 4, 5, 5, 4, 3, 3,
3 and 1, each one predicted from an enumeration of every `Table <n>` in every tab made before the batch was built.

**Four tabs, named by `tabsCriteria`, and one left out on purpose.** The report, the appendix, Draft 2 and the draft-material tab all
carry the live numbering. **Draft 1 was excluded**: it has no Table 5.1 and its own captions run 1 to 11 without a gap, so bumping it
would have opened one at 6 in the copy that was sent to the professor. It still reads 1 to 11, checked after the batch. The scratch
tabs were excluded for the same reason -- one of them records a "Table 6" of its own.

**What the read-back shows.** The report's and Draft 2's captions now run **1 to 12** in document order, no gap and no sub-number
anywhere in any tab. The appendix's section G source list reads 1 to 12 in order, and its four prose pointers resolve: D.1 and E.1 to
Table 10 (the published dataset), D.2 to Table 11 (existing predictors), F.3 to Table 9 of the report (bidirectional transfer). The
draft-material tab's five resolve too -- Tables 3, 5, 7 to 9, 11 and 12. The **25** lettered appendix captions are untouched, and so are
the marks: **5** ♄ in the report, **6** in the appendix, **5** in Draft 2, no 🜸.

**No caption lost its formatting, and that was established before sending rather than after.** The report's and Draft 2's captions are
three text runs with three styles each, so a match crossing a run boundary would have taken the first run's style for the whole span.
Every match was checked for that first: all 28 lay inside a single run, because the style changes after the number, not inside it.

**The fork's own references were bumped with the Doc, and a different paper's were not.** `PAPER_EDITS.md`: twelve references to Table
8 became Table 9, three to Table 11 became Table 12, three `Tables 10 and 11` became `Tables 11 and 12`, one Table 10 became Table 11,
and the list of cells that carry no authorship now reads `Tables 5, 7 and 9`. `paper_marks.py`: ten check labels and comments.
`report_checks_R6.py`: three. The references to Noshay et al.'s own Tables 1, 2 and 3 in `report_checks_CIT.py`, `report_checks_R8.py`,
`noshay_replicate.py`, `human_shape.py`, `human_baseline.py`, `genome_build.py` and `PROGRESS_REPORT.md` are another paper's tables and
were left exactly as they were; each was read before being ruled out, rather than filtered by pattern.

`PAPER_EDITS.md`'s quoted block for entry 17 now reads "used in Table 9 of report", which is what the appendix cell says after the
batch -- a quoted block is the Doc's words, so it moves when the Doc does. **4,998** checks, 0 mismatches; no check changed value,
since a table number appears in labels and prose only.

## 109. The appendix read again, its tables renumbered S1 to S25, and its duplicate section letter fixed (14 Dec; the user: "read through the appendix again and check for issues. standardise the numbering for tables, maybe to ACS convention")

**What the numbering became, and on what authority.** The 25 lettered captions -- A1, A2, B1 to B7, D1, D2, E1 to E6 and F1 to F8 --
are now **Table S1 to Table S25**, consecutive in order of appearance. That is what supporting-information tables are numbered in
ACS and PNAS practice, with the "S" prefix restarting at 1 for each item type; I could not find ACS's own text prescribing it for
tables, so it is the common convention rather than a cited rule, and the batch is one `replaceAllText` set to undo if the letters
are wanted back. The main text keeps 1 to 12. The scheme it replaces was already broken in three ways: letter C had no table
label at all, both D tables sat in subsection D.5, and letter B's seven spanned eleven subsections, so the letter never told a
reader which section a table was in.

**26 requests, one occurrence each, scoped by `tabsCriteria` to the appendix tab.** Every label was checked to sit inside a single
text run before sending, so none could take a neighbouring run's style; the read-back shows S1 to S25 contiguous in document
order, no lettered label left anywhere, and no S-label leaked into another tab. Nothing in any of the thirteen tabs referenced a
lettered appendix table in prose -- each of the 25 occurred exactly once, as its own caption -- so the renumbering touched no
cross-reference.

**The 26th request fixed a duplicate section letter.** The appendix ran A, B, C, D, E, F, G, **G**: "G: Source files for the main
tables" and then "G. Figures", which was also the only heading written with a dot instead of the colon the other seven use. It is
now **"H: Figures"**. No tab references Appendix G or H; the report cites A, B, D, E and F, and never C or the last section.

**The fork's references follow.** `PAPER_EDITS.md`: E4 to S15, E5 to S16, and E6 to S17 inside a quoted block, which is the Doc's
own words and so moves with it. `paper_marks.py`: the check labels `[D1]` (20 checks) and `[D2]` (6), plus four comments.
`reproduce.py`: one. Renaming those labels also removed a collision that had been there all along -- `paper_numbers_D.py` uses
`[D1]` and `[D2]` for the report's **claim** numbers, which are a different thing entirely, and the two schemes had the same
spelling.

### What the read found

**One wrong number, marked ♄ as entry 23.** Appendix B.9's family I arithmetic cannot reach its own total: the sentence's digits
are 9, 2, 2, 4 and then +24 = 152, and no arrangement of the first four gives the 128 that +24 would need. `features/i_shape.py`
reads **nine** scales (ten in `dinucleotide_shape_scales.tsv`, `stiff_roll` excluded as that file's header says), takes the mean
and SD of each on four widths and two sides -- **144** columns -- then adds the curvature proxy, one column per side and width,
which is **8**. 144 + 8 = **152**: Table S3's count for family I, and exactly what the built `i_shape.csv` holds, 153 columns of
which one is the guide ID and **8** are `.curv.`. Seven checks under `[23]` pin it, derived from the module's constants so they
run on a clone with no built features, and counted off the built file where it exists. The appendix now carries **7** ♄ and the
report **5**, twelve in all, still no 🜸.

**Nine more observations, listed in `PAPER_EDITS.md` rather than marked.** Two typos: **PLSt** for PLS in D.5's second table (the
class is `pls` in `curated_models_protocol.csv`), and `Qct_lookup_tables.json` for `qct_lookup_tables.json` in A.2 -- the
code-file check behind entry 19 covers only the `.py` names, so it would not catch either. Three captions (S1, S10, S11) sit below
their tables where twenty-two sit above. The reference list sits between sections C and D while D, F and the rest cite works in
it. D.5 and F.5.3 name no file, where D.1 to D.3 and every other subsection of E and F do; D.5's are
`lgb_vs_xgb_confirm.csv`, `vs_crisprhal_espcas9.csv` and `curated_models_protocol.csv`, while Table S24's four rows are in no file
of `results/` at all, checked value by value. One figure is listed in the last section and the report tab contains no "Fig." or
"Figure" anywhere, so nothing cites it. D.2 quotes crisprHAL 2's reproduction as ρ 0.694 against a published 0.695, where the
measured value is **0.6945** and `PROGRESS_REPORT.md` calls it an exact reproduction. Human baseline + A is quoted as **0.4343**
in F.5.3 and **0.4310** in F.6.1's bacterial-champion column; the first agrees with Table S18's **0.434** and with F.5.1's
**+0.0525** over a **0.382** baseline, and the two are probably different protocols rather than a contradiction. And Table S12
lists six families where S13 lists eleven, which is faithful to `ablation_main.csv` -- it holds exactly A, B, C, D, F and H plus
their permuted controls, so the other five were never run on the published matrix -- but a reader cannot tell that from the table.

**Three things are now in the decisions section:** the flank-GC decile that two modules answer differently, section C's uncaptioned
table (a caption there takes S10 and moves the sixteen after it along by one, and the caption itself is a person's sentence to
write), and the two values for human baseline + A.

**The read also produced four false positives, all caught before they were written down.** Missing `×` and `−` signs, the missing
`Δ` in E.6's and F.4's cells, and the blank first header of Table S15 are all **equation objects**, which a Doc read returns
empty; each was checked at run level, where the elements come back as `eq` exactly where the symbol belongs. The headings that
look run together -- "F.4 GC mismatch autopsyTests whether..." and six like it -- are vertical tabs, which render as line breaks.
This is the second session in which the equation artefact invented a defect, and the first in which it invented five; checking the
element kinds costs one script and is now the first thing to do with any missing symbol.

## 110. The reference list moved into the report, section C got a caption, and the kingdom transfer was replicated (14 December)

Fourteen things were asked for in one message. What follows is each of them and what it took.

**The appendix's reference list is now the report's.** The appendix carried 23 entries between sections C and D; the report carried
10 at the end under `REFERENCES`. Seventeen of the 23 were not in the report, so those seventeen were inserted at their alphabetical
positions among the report's ten -- nine `insertText` calls, highest index first so the earlier ones stayed valid -- and the whole
range was then renumbered with one `createParagraphBullets`. The report's ten were never retyped, which is why none of them could be
damaged in the move. The appendix's heading and all 23 entries were deleted in the same batch as the rest of the appendix work.
The merged list is **27** entries: 23 + 10 is 33, and six are the same work cited in both places. The 34th would have been UCSC,
which the report cited once as `(n.d.)` and the appendix twice as `(n.d.-a)` and `(n.d.-b)` for the assembly and the refGene track;
the lettered pair was kept, and the report's one in-text `(... [UCSC], n.d.)` became `n.d.-a` so the citation still resolves. The
first attempt at the merge dropped `(n.d.-b)`, because the dedupe key was 34 characters and both UCSC entries begin with the same
30; lengthening the key to 70 fixed it. Read back: 27 bulleted paragraphs, alphabetical, matching the computed list character for
character, and no `References` heading left in the appendix.

**Section C's table has a caption, so the appendix is now S1 to S26.** It was the only labelled table in the appendix without one.
The caption is the user's own wording, with the plural corrected to *families ... sources* on instruction. Because it takes S10, the sixteen captions from the old S10 up were each moved up one, in
descending order; the old S10 had to be matched on its caption text rather than its label, since the new caption had already taken
that string. All sixteen returned one occurrence, and the read-back is contiguous S1 to S26.

**Appendix E.4's shift-null sentence was replaced,** not marked: the user asked for the suggested text. It said Family A was rebuilt
at a coordinate shifted by *d* bp; it now says each guide was given the Family A row of a position shifted 1 kb or more along the
chromosome, so the column distributions and the autocorrelation are preserved and only the correspondence to the guide is broken.
The paragraph held an equation element, so it was deleted by range and reinserted rather than replaced by text match.

**Two more subsections name their files.** Scanning all 37 subsections for a `File:`, `Files:`, `Codes used:` or `Runtime CSV:`
line, or any file name at all, found five with none: D.4, D.5, F.2, F.5 and F.5.3. D.5 now names `lgb_vs_xgb_confirm.csv`,
`vs_crisprhal_espcas9.csv` and `curated_models_protocol.csv`; D.4, which is the FACER build protocol, now names `train_model.py`,
`design_guide.py` and `qct.py` with the three shipped artefacts they write. Both lines were inserted before their paragraph's own
newline, so they would not inherit the bold of the heading below. F.5 and F.6 are bare parent headings with nothing of their own.
F.2 and F.5.3 are left alone on instruction, there being nothing in the fork to point them at: Table S25's four rows are in no file
of `Runjia/results/`, checked value by value, and Table S20's counts come from the human build, whose artefacts are the teammate's.

**Table 5's purine and amino cells carry a real interval now.** They held `0 [-0.0006, +0.0002)` and `0 [-0.0006, +0.0006)`, which
are the spans of each family's fourteen window estimates, under a caption promising 95% intervals. A span of fourteen point
estimates cannot be converted into an interval for one of them: it is a different object, and here the narrower one. Each cell now
gives the largest of its fourteen gains with that arm's own interval -- purine **+0.0002 [-0.0010, +0.0013]**, amino
**+0.0006 [-0.0002, +0.0014]** -- both containing zero, which is the finding. Purine's fourteen gains span **0.0008** where one
arm's interval is **0.0023** wide; amino's span **0.0013** against **0.0016**. The caption's mark came off, since every row now
has what it claims.

**The 412-column sentence got its interval,** `0.00003 [-0.0029, +0.0030]`, already pinned in `report_checks_R1`, and its mark
came off with it.

**Table 9's first row is the teammate's bootstrap,** on instruction: `-0.048 [-0.062, -0.033]` and `-0.056 [-0.073, -0.038]`, from
`Jacky/human-boundary/results/cross_kingdom_bootstrap.json`. The appendix's F.3 bootstrap paragraph, which was marked for having no
file, turned out to be quoting that file correctly all along and now names it; its mark came off too.

**The replication: the disagreement is the column budget, for half of it.** The fork's own bootstrap of the same two transfers
agrees on *E. coli* to human and not on human to *E. coli*, where it gives `-0.0157 [-0.0323, +0.0009]` against their `-0.0555`.
One seed-41 fit per cell, 2,000 test-row resamples, run from the scratchpad and not stored: with the fork's 300-column budget,
human to *E. coli* is **-0.0114 [-0.0283, +0.0057]**; fitting all **6,216** shared columns instead, **-0.0278 [-0.0448, -0.0107]**.
That is half the distance to their figure and enough to put the interval below zero. The other direction hardly moves, **-0.0474**
at 300 columns against **-0.0443** at all of them, which is why the two sides never disagreed about it. Their file reports
`n_shared_features` 6216 and no selection step, so this is consistent with it; the script that wrote the file is not in the shared
repository, so the remaining half cannot be read off the tree.

**The lowest flank-GC decile has one value, and the two quotations differ by where the edge goes.** Recomputed from the same
arrays: 30,203 genic guides, an exact tenth of 3,020.3, and a decile edge at a flank GC of 0.444. `flank_signal.decile` uses
`searchsorted(side="right")`, which puts the guides sitting exactly on the edge into the second decile and leaves **2,981** in the
first, mean **-3.154**; the hypotheses modules use `f <= quantile(f, 0.10)`, which keeps them, giving **3,086** and **-3.091**. The
**105** guides between the two cuts are all on the edge, and their mean label is **-1.261** -- far above either figure, which is the
whole of the **0.063** between them. An equal-count cut of 3,020 falls between the two at -3.129. All three intervals are about
**0.416** wide, so nothing in the paper turns on the choice; the reproduced interval for the paper's own cut matches
`signal_decile.csv` to the digit, so the bootstrap behind it is the module's own.

**The first mark's row is the frozen baseline, not XGBoost's defaults.** `models/facer_default.json` is 400 trees, depth 4,
learning rate 0.05, subsample 0.8, colsample 0.8 and a 300-column budget. Five of the library's ten settings differ from that --
and only five: writing *six* in `paper_marks.py` and auditing it in the same edit caught the error immediately, the sixth being the
column budget, which is not a library setting. So *Untuned* overstates it exactly as *Default* did.

**`PAPER_EDITS.md` was rewritten without its history.** The `Closed` table, the dates on each entry, the "(new, N December)" tags
and every sentence about what an entry used to say are gone: they are in this log and in the Doc's own history. What is left is
six open entries, Table 9's missing intervals, what is deliberately not marked, and one thing to decide. Entry numbers were kept,
because `paper_marks.py` labels its checks with them.

**Marks: eleven down to seven,** three in the report and four in the appendix. Four came off because the sentence they sat on was
corrected on instruction (E.4, Table 5's caption, the 412-column sentence, F.3's bootstrap paragraph) and one because the control
experiments it asked for are in Draft 2 (Table S18). Two typos were fixed in passing: `PLSt` to `PLS`, and `Qct_lookup_tables.json`
to its real lower-case name.

`paper_marks.py` grew from 211 checks to 237: the new Table 5 cells, the decile reconciliation, and which configuration
`facer_default` is. The entry numbers in the check labels are unchanged.

## 111. One fit helper instead of ten copies of the same three lines (14 December)

`harness/folds.py` had `boost`, which fits the champion and returns **predictions**. Thirty-two modules never used it: they wrote
`xgb.XGBRegressor(**champion_params(seed))`, `.fit(...)`, `.predict(...)` out for themselves, 57 times in all. Counting the
constructions rather than grepping the module names, the inventory is 112 estimator constructions in 37 modules, of which 57 are
`XGBRegressor`.

**Why most of them could not have used `boost`.** It throws the model away. More than half the sites keep it: to read SHAP off it,
to read `feature_importances_`, to dump or save the booster, to time `predict` on its own, or -- `compare/strand.py` -- to score
several perturbed test matrices from the one fit. So `folds.fit` was added, returning the fitted model, with `boost` rewritten as
`fit(...).predict(X_te)` and nothing else. `fit` also takes `sample_weight`, which `boost` never could, so the four weighted sites
can migrate later. The rest of the module is unchanged.

**Proof that the helper is the same fit.** `fit(...).predict(X_te)` and `boost(...)` were compared with the inline
`XGBRegressor(**champion_params(seed))` fit on the same 24,000/3,000 split at four settings -- the champion at seeds 41 and 42,
depth 5 on top of it, 200 trees at a learning rate of 0.1 at seed 43 -- and all three agree **to the last bit**, largest absolute
difference **0**. The thread count was the risk worth measuring, because `boost` defaults to `folds.N_JOBS` (3) where
`champion_params` asks for -1: the champion's predictions are **identical at n_jobs -1, 3 and 1**, so a migrated call site cannot
move a number by inheriting the default, though it can lose time (2.9 s, 3.6 s and 8.4 s a fit). Every migrated call passes
`n_jobs=None` regardless, which keeps the -1 the call site had. The record is `results/fit_helper_equivalence.csv`, written by
`controls/equiv_check.py --fit-helper` and checked by `verify_numbers`.

That flag is new, and the two halves of `equiv_check` are deliberately separate: the featuriser half records milliseconds per guide,
which do not reproduce between runs, and `PROGRESS_REPORT.md` quotes them. Regenerating the whole file to add four rows moved family
A's figure from 0.068 to 0.081 ms per guide and would have broken two claims, for no reason but machine load. The fit-helper rows
went to their own file instead, and `featuriser_equivalence.csv` was restored to the values that were actually measured.

**Ten call sites migrated,** each champion settings, a plain fit and one prediction with the model discarded: `vs_crisprhal`,
`cui_screen`, `data_ablation`, `diagnose`, `redescription`, `representation` (twice), `importance`, `selector_audit` and `rederive`.
Each loses three lines and its local `import xgboost as xgb`, and nine of them no longer import `champion_params` at all.

**Two of the twelve the scope named were dropped,** and this is a correction to that scope: `importance.py:1223` and
`rederive.py:149` choose between XGBoost and LightGBM in an `if`/`else` and then fit whichever they built, so pointing only the
XGBoost branch at `boost` would duplicate the shared fit below it. They belong to the factory consolidation instead --
`harness/evaluate._make(name, seed)` already returns exactly that choice -- which is the next step and not this one.

**Gate.** Two modules were re-run end to end and their result files compared byte for byte with the stored ones:
`data_ablation.csv` and `representation_headroom.csv`, both identical by md5. That is transcription cover for two of the nine
modules; for the other seven the cover is the recorded equivalence plus a read of each diff, which is weaker and is stated as such.
`importance.py` and the costly parts of `selector_audit` and `rederive` were not re-run.

**What the factory consolidation would still find,** recorded here so the next pass does not have to re-derive it: the LightGBM
champion block appears verbatim in four modules; `importance.py` re-implements `evaluate._make`'s body twice, once as a
six-estimator dict and once as a local `_make(kind)` that shadows the harness name; and there are four separate `fit_predict`
definitions (`harness/folds`, `tuning/tune_ecoli`, `tuning/mix_ecoli`, `compare/topend`). Also worth knowing before that pass:
`tune_ecoli.xgb_params(cfg, seed)` is itself `champion_params(seed)` updated with ten keys, so the thirteen tuned sites are already
compatible with `boost(params=...)` -- the composition is the same dict.

## 112. One model factory, and a stale result file it uncovered (14 December)

`harness/evaluate._make(name, seed)` builds any of about a dozen model classes at the project's settings and returns
`(model, needs_scale)`. `interpret/importance.py` never used it: it built its own, three times over -- a seven-estimator dict,
two `if tag == "xgboost" ... else` pairs, and a local `_make(kind)` that shadowed the harness name -- with the canonical LightGBM
block written out **five times** in the one module. Those five were the only verbatim copies of that block in the repository;
every other LightGBM in the tree is parameterised and not a duplicate.

**Three of the seven settings were not the factory's, and that is why this is not a straight collapse.** Read side by side, the
module's random forest and extra-trees are **200** trees where the factory says 400, and its elastic net is **alpha 0.001** where
the factory says 0.05. Collapsing them would have moved `importance_model_pairs.csv`, `_methods.csv` and `_blocks.csv`, which are
cited. They are now declared in one `OWN_SETTINGS` dict and applied on top of the factory with `set_params`, so the difference is
visible in one place instead of hidden in a second implementation, and nothing moves. Checked before the edit: for all **seven**
names the factory plus `OWN_SETTINGS` constructs an object of the same class with an identical `get_params()` -- 40 parameters for
XGBoost, 20 for LightGBM, 18 for each forest, 11 for the elastic net, 8 for ridge, 7 for CatBoost. Eight construction sites and
sixteen dead imports went; `importance.py` is 35 lines shorter and holds no model literal at all.

The static scan found two sites the hand pass missed -- `faithfulness` called the local `_make(kind)` twice more, once inside a
nested `_refit` -- and named them as "name bound nowhere" and "call that does not fit". The settings are now pinned by
`controls/equiv_check --fit-helper`, read off the built objects rather than the source, so an edit to either `_make` or
`OWN_SETTINGS` fails the audit instead of quietly changing those files.

**Not collapsed, with reasons.** `controls/rederive.py`'s LightGBM is a different model (no `num_leaves`, no subsampling,
`config.N_ESTIMATORS` trees) and the module exists to reproduce result files whose producer was lost, so its settings are the lost
producer's and must stay. `cost/cost.py`'s copy lives inside a string template executed in a clean subprocess, which is the point
of the measurement -- importing the package there would change what is being timed. Everything else that mentions these classes is
parameterised: `tune.py`, `panel.py`, `sample_complexity.py`, `boostmec.py`, `mix_ecoli.py`, `selector_grid.py`,
`additivity_gam.py`, `latency.py`, `model_size.py`.

### The gate found a result file that does not reproduce, and it is not from this change

Re-running `--parts attribution --importance native` and diffing gave different bytes. The cause was run down rather than assumed:

* Old and new construction, fitted on the same fold of the same matrix, give **bit-identical** `feature_importances_` and
  predictions for both XGBoost and LightGBM, and two identical XGBoost constructions agree exactly, so the fit is deterministic.
* The **pre-change file**, checked out from `HEAD` and run, writes the same two md5s as the changed file -- `19da1c94…` and
  `44de0ffc…` -- and both differ from the stored `f2ba47ee…` and `45a1c244…`.

So `attribution.csv` and `attribution_summary.csv` have not reproduced from this code for some time, independently of today. The
LightGBM column of the summary is reproduced **exactly** (0.1382, 0.1163, 0.1729, 0.0619, 0.1803, 0.3304); only the XGBoost column
moves, by up to 0.021 of a share. The stored files were restored rather than committed, because `attribution_summary.csv` is cited
and `report_checks_R3` reads it: regenerating it would move report numbers on the back of a refactor, which is the one thing this
pass was supposed not to do. The cause was run down the same day, in section 113, which corrects the guess made here: it is **not**
a change of XGBoost version, and no version pin would help.

**Gate otherwise.** `attribution` is the only part of `importance.py` re-run; the rest of the module, and the three settings, rest
on the parameter-level equivalence above plus the static scan. The costly parts (`models`, `faithfulness`, the SHAP arms) were not
re-run.

## 113. The attribution files: not a version, a single draw (14 December)

Section 112 left `attribution.csv` and `attribution_summary.csv` not reproducing and guessed at an XGBoost version change. That
guess is wrong. What the files are is **one draw of a quantity whose seed-to-seed spread is larger than the drift**, and the right
response was to measure that spread rather than to re-freeze the file.

### What was ruled out, each by reading rather than by argument

| Candidate | Checked | Result |
|---|---|---|
| A library version | `pip`'s `dist-info` mtimes in the project venv | xgboost 3.4.1, numpy 2.5.3, lightgbm 4.7.0 and scikit-learn 1.9.1 were all installed **2 October**, the day before the files were written. Unchanged since. The README pins 3.4.1, which is what is installed |
| The input matrices | mtimes of `base_X.npy`, `base_meta.json`, `a_flank.csv` | 12-13 **September**, untouched |
| The champion's settings | `champion_params` at the 3 October commit against today | character-identical, `N_ESTIMATORS = 400` since 3 October |
| The loader and the imputer | `git diff` of `build_matrix.py` and `run_ablation.py` | documentation only (the header pass of 29 November); no code line changed |
| The part's own code | the 3 October `sgrna/attribution.py` against today's `attribution()` | 63 lines of diff, every one of them packaging: the import paths, the `--importance` switch and the SHAP branch. The gain path, `_kind` and `_corr_matrix` are character-identical |
| Thread count | the wide selection fit (6,580 columns, `colsample_bytree` 0.8) at `n_jobs` -1, 8, 4 and 1 | importances **bit-identical**, all 300 selected columns shared. The fit is deterministic on this machine |
| A different seed | seeds 42 and 43 | 0.4849 and 0.5049 against the stored 0.4901, so the file is not another seed's output mislabelled |

The dates matter: the files carry 22 November because that is when the repository was reorganised, but both the tracked copies and
the project root's are byte-identical and stamped **3 October 13:18**. The window to search was never the one section 112 searched.

### Why the quantity moves at all, and by how much

`attribution` fits one fold of one shuffled split and splits each model's gain, over its own 300 selected columns, between six
kinds of column. XGBoost's gain is continuous and nearly tied at the cut: the 300th column scores 0.00092355 and the 301st
0.00092282, a gap of **7.4e-07**, 0.08% of the value, with three columns within 1e-6 of it; at the top-50 cut used for the overlap
test the gap is **3.4e-06**, 0.15%. LightGBM's native importance on the same matrix is an integer split count (16, 16, 5, 5, ...),
so its ties are exact and break by index, which is why **its column of the summary reproduces to the digit and XGBoost's does not**.
The correlation column tells the same story from the other end: the stored `abs_corr` of a perfectly correlated pair is
**1.000001**, and the same float32 formula gives 1.00000012 or 0.99999982 today depending only on the shape of the matmul it sits
in, against exactly 1.0 in float64.

So the figures are a draw, and the spread is now measured rather than guessed. `--seed-spread` runs the part at seeds 41, 42 and 43
(`attribution_seeds.csv`, 13 pins in `report_checks_R3`):

| | seed 41 | seed 42 | seed 43 | spread | stored (3 Oct) |
|---|---|---|---|---|---|
| XGBoost's guide-indicator share | 47.8% | 48.5% | 50.5% | **2.7 points** | 49.0% |
| largest gap on any of the six kinds | 29.8 | 31.7 | 32.6 points | **2.9 points** | 31.0 |
| columns shared in the top 50 | 14 | 18 | 21 | 7 | 14 |

**The stored draw sits inside both ranges**, and the drift from re-running its own seed today -- 49.0% to 47.8%, 31.0 to 29.8
points -- is smaller than one seed step. LightGBM's indicator share reproduces at 0.1803 exactly, as the integer importance
predicts.

### The decision, and what it rests on

Neither option section 112 offered was taken, because the evidence rules both out. Pinning a version fixes nothing: the versions
are the ones the figures were taken at. Re-measuring would swap one draw for another, move two audited report integers from 49 and
31 to 48 and 30, and tell a reader nothing they did not have -- while the claim those numbers serve is that a 31-point gain gap
**collapses to 0.3 under SHAP**, which no part of a 2.7-point spread touches. So the stored files stand, and what was missing has
been added instead: the precision, measured, in the report next to the figures and pinned in the audit, with the cause of the
residual drift stated as not identified rather than guessed at. **Section 114 then found the cause and reversed this**: the files
predate the package, and they have been regenerated.

**Limits.** The seed sweep is on the gain path only; the SHAP files (`attribution_shap.csv`, `attribution_summary_shap.csv`, 4
October) were not re-run, nor were `importance_model_*.csv` or `faithfulness_*.csv`, which are also single-seed (seed 41, three
folds). The same near-tie argument applies to them by construction, since they rank the same continuous gain on the same matrix,
but it has not been measured there. What is established for them is only that the module's own headline -- per-column importance is
a statement about the selector, and only block-level and position-level readings survive -- is what their numbers were always
asked to carry.

## 114. The gain files were written before the package: regenerated, and the spread measured on both readings (14 December)

Section 113 kept `attribution.csv` and `attribution_summary.csv` and stated their precision. Asked to measure the same spread for
the SHAP and the seven-family files, the measurement found the cause instead, and it reverses that decision.

### The two files are older than the code that claims them

`results/attribution.csv` and `results/attribution_summary.csv` were written **3 October at 13:18:55**. `sgrna/` -- the whole
package, `attribution.py` included -- was first committed **3 October at 22:53**, nine and a half hours later; before that commit
`Runjia/` held loose prototype scripts and no package at all. The files written after it reproduce:

| file | written | reproduces today |
|---|---|---|
| `attribution.csv`, `attribution_summary.csv` | 3 Oct 13:18, before the package | **no** |
| `attribution_shap.csv`, `attribution_summary_shap.csv` | 4 Oct 17:34 | **yes, to the digit** -- all twelve shares identical |
| `importance_model_{pairs,methods,blocks}.csv` | 4 Oct 15:40 | **yes, bit for bit** -- all 156 rows of `pairs`, every statistic, max abs difference 0.0 |

A commit's date is when the code was committed, not when it was written, so this does not prove the prototype's code differed; it
proves that nothing in git reproduces those two files while everything written after the package does. Before concluding that, the
alternatives were ruled out by running them, not by argument: no cutoff of today's ranking (top 50, 100, 200, 400, 500, every
non-zero column, all 6,580) and no other fold (2 or 3) gives the stored vector, and neither does any other `importance_type`
(`weight`, `cover`, `total_gain`, `total_cover`); `gain` at the top 300 is the closest and still differs by up to 0.021 per kind.

**So they were regenerated from the module that writes them**, and the two figures the report quotes moved from 49% and 31 points
to **48%** and **30**. That is a provenance correction, not a re-measurement: a cited file that no committed code can reproduce is
worth less than one point of a figure whose own seed spread is 2.7 points.

### The spread, on both readings and on the seven families

`--seed-spread` now runs the attribution part at seeds 41, 42 and 43 on either reading, and the `models` part likewise.

| | seed 41 | 42 | 43 | spread |
|---|---|---|---|---|
| gain: XGBoost's guide-indicator share | 47.8% | 48.5% | 50.5% | **2.7 pts** |
| gain: largest gap on any of six kinds | 29.8 | 31.7 | 32.6 pts | 2.9 pts |
| gain: top-50 columns the two models share | 14 | 18 | 21 | 7 |
| SHAP: the same share | 21.4% | 20.7% | 21.6% | **0.9 pts** |
| SHAP: top-50 columns shared | 41 | 42 | 45 | 4 |
| seven families, SHAP: agreement per column | 0.4963 | 0.4942 | 0.4883 | **0.0080** |
| seven families, SHAP: agreement per block | 0.8004 | 0.7738 | 0.7657 | 0.0347 |
| seven families, gain: XGBoost's share on binary indicators | 57.5% | 57.5% | 57.0% | 0.5 pts |

**The conclusion is far larger than the spread on every count.** The reported contrast is 0.496 by column against 0.800 by block,
a gap of 0.304 against spreads of 0.008 and 0.035; the share contrast is 57% under gain against 31% under SHAP, 26 points against
0.5. And the two readings are not equally steady: SHAP's spread is a third of gain's on the same share, and the two models share 41
to 45 of their top 50 columns under SHAP against 14 to 21 under gain -- the same finding as the block-level agreement, from a second
direction. Worth stating plainly: seed 41 is the **highest** of the three on both SHAP agreement figures, so 0.496 and 0.800 are the
top of their ranges, not the middle.

### Two things the measurement turned up on the way

`paper/report_checks_R3` read `attribution_summary.csv`, `attribution_summary_shap.csv` and `faithfulness_shap_share.csv` from the
project root's **untracked** `results/` while all three are tracked here and listed in `INDEX.md`. That is how the audit kept
passing while the tracked copy drifted -- the regeneration was invisible to it until the read was pointed at the tracked copies.
It now reads them from `OUT`, like every other check.

`models` rewrites its three files after every fold, so a file that exists may hold a part-finished seed; the sweep's resume check
counts folds rather than testing for the file.

## 115. What a third consolidation pass can and cannot take out (14 December)

Fourteen candidates were put to the repository, and the answer to most of them is in the code rather than in taste. Two scans
decide the general question:

* **Nothing is unreachable.** All **498** tracked result files are reached by a literal reference, a `glob` or an f-string pattern
  in the code or the documents (46 such patterns). There is no dead file to delete.
* **Nothing is contained in anything.** Of 443 tracked CSVs on **325** distinct column signatures, **not one** file's rows are a
  subset of another's. The "same data in many files" is not duplication: every file carries rows nothing else has.

What there was instead is **37 column signatures shared by more than one file** -- families keyed by their file name where the key
could be a column. Two of those were merged:

| merged | from | to | checked by |
|---|---|---|---|
| the `models` tables | **40** files on two schemas (`_lossless`, `_matched41`, `_compact`, ..., plus `_s41/_s42/_s43`) | **4**: three tables keyed by `pool`, `pool_seed`, `seed`, and the seed summary | the published 156, 51 and 798 rows are identical to the merged tables' `full/41/41` slice on every column they carried |
| the whole-gene head-to-head | 4 files (a one-seed pair and a three-seed pair) | **2**, keyed by `seed` and by `seeds`/`n_folds` | the one-seed per-fold rows were the three-seed file's seed-41 slice, to the digit |

The published `models` files carried neither `pool` nor `seed` although every row of them was one pool at one seed -- the schema
from before the pool arms existed. The merged tables take the richer schema, so the full-pool rows of `importance_pool_ladder.csv`
gained three values that were blank for want of a column, and nothing else in it moved.

**Declined, with the reason:**

| candidate | why it stays |
|---|---|
| the six "orphan" `mix_{et,mlp,ridge}` files | read by `mix_ecoli` through `OUT.glob("mix_configs_*.json")` and `f"mix_{kind}_stage1.csv"`, which the index's reader column cannot see; the report names those three families in the blending work |
| **all** the mix files | `mix_finalists.csv` is the finalist registry of every family, and `d099x` -- the tuned model that ships -- is a row of it. `compare/vs_crisprhal` resolves a model name through it and `interpret/vs_crisprhal_interpret` names it as the source of the d099x settings. Mixing is absent from the paper (both live tabs checked: no "mix", "blend", "ensemble", "averaging") but present in this report as a stated negative finding |
| `interp_hal_cache`'s `full1/full2/halfA1/halfA2/halfB1/halfB2` | not six copies: two refits on all rows at different seeds and two pairs of disjoint halves. The report cites the min and max across them separately (crisprHAL 2 0.662-0.671 on halves against 0.691-0.692 on full). One fit cannot give a split-half agreement, each is an expensive refit, and `.npz` cannot be appended, so one archive would have to be rewritten to add a tag |
| the one-seed head-to-head | the paper quotes it as [D22] and `paper_numbers_D` keeps it as the three-seed run's positive control; it also holds the only crisprHAL 2 rows at batch 256, which the report discusses (0.6810 against 0.6971). Folded into the keyed table instead of deleted |
| `additivity_gam` into `tuned_settings` | not the same experiment: the base-only published matrix (6,232 columns, rho 0.53, GAM splines and stumps against a LightGBM control) against the curated cohort at tuned settings (rho 0.69-0.73, depth 1 to 8, each with its own learning rate and searched tree count) |
| the four `cost` modules into one | the end-to-end option already exists (`latency --e2e` writes `e2e_facer.csv`, `--locus` the design path) and `cost_repeats` imports `e2e_runner` from `latency`, so they already share code rather than copy it; they measure four different quantities, and their files store timings, which do not reproduce between runs, so such a merge could not be gated by re-running it |
| the ten `ablation_*` files | ten different runs, each with its own `baseline` row, and `a_flank` appears in five of them at different values because the protocol differs. The key is the harness's `--tag`, so a merge is possible, but `ablation_main.csv` carries the headline +0.161 |
| the `_gene_grouped` suffix | whole-gene folds are the standard, so the suffix is redundant -- but the plain names (`facer.csv`, `vs_crisprhal.csv`) are ambiguous beside `vs_crisprhal_*.csv`, and the files' real key is the model and the seed count, which is now in the table |

## 116. Four clarifications to the paper register, and what the files say about each (15 December)

Four open items of `PAPER_EDITS.md` were settled on instruction. Two were not defects at all, one is a cell the paper now states
differently, and one is a protocol question the stored files answer outright.

**Family I's column count is right, and the defect was in the reading.** Appendix B.9 reads `9 x 2 x 2 x 4 + 2 x 4 = 152`: the
**144** summary columns the four factors give, plus the **8** curvature columns, one per side and width. A Doc read returns an
inline equation's operators as nothing, so the sentence came back as `9224+24=152`, and no arrangement of those digits reaches the
total -- which is what the mark was placed on. The sentence was right all along; `features/i_shape.py` builds exactly 144 + 8, and
the pins stay under `[23]` because the arithmetic they check is the arithmetic the paper does.

**Appendix F.3's provenance row now points at the rows it describes.** It read "Aligned-flank transfer file (used in Table 9 of
report)", and Table 9's first row is the teammate's bootstrapped pair, not that file. Its own figure is a correct quotation of the
aligned-flank file, and that file is still where Table 9's other three rows come from, so the row was re-pointed rather than
deleted. The file carries **no** column of any kind that could give the first row an interval: four arms, five columns, one rho
per direction.

**Table 5's two blank windows: the cells give a range now instead of a maximum.** The purine and amino rows left the
best-performing window blank while the column beside them quoted a maximum, which is a reader's question the table did not answer.
Both cells now give the span of the 14 window arms -- **-0.0006 to +0.0002** for purine, **-0.0006 to +0.0006** for amino -- so the
dash is consistent with what sits beside it: all 28 intervals contain zero, and on a null the position of the maximum carries no
information. The caption promised 95% confidence intervals for a table in which two of four rows had stopped reporting one, and it
was narrowed in the same session, on instruction, to "where a maximum is given" -- true of the GC row (+0.1062 [+0.1008, +0.1115])
and of the four base fractions (+0.1027 [+0.0973, +0.1081]), both 95% t-intervals over the same fifteen folds as every other arm of
the sweep. The cells carry no mark, being numbers that replaced numbers on instruction; the parenthetical does, because it is this
side's wording inside the authors' own sentence.

**Human baseline + A: the appendix quotes two protocols, and the standard one is the three-seed repeat.** The two figures are not a
contradiction and neither is wrong.

| file | protocol | guide-derived baseline | baseline + A | increment |
|---|---|---|---|---|
| `Jacky/human-boundary/results/human_discovery_ladder.csv` | one seed (41), five folds | 0.3819 | **0.4343** | +0.0525 |
| `Jacky/human-boundary/results/human_discovery_capacity_3seed.csv` | three seeds, fifteen folds | **0.3835** | **0.4310** | **+0.0475** |

The first is what F.5.3 anchors its comparison column to, what Table S19 rounds to 0.434 and what F.5.1's +0.0525 is computed from;
the fork's own run of that protocol (`folds_human_base_plus_a_flank.csv`) reproduces its baseline + A to four decimals, gap
**0.0000**. The second is the same arm repeated on three seeds, which is this project's standard, and F.6.1 names its file. So the
standard-protocol figure is **0.4310** and the increment that goes with it is **+0.0475**, not the +0.0525 the human section
quotes. Two things follow for the paper rather than for the fork. The anchor in F.5.3 cannot simply be swapped: all four rows of
Table S25 are the one-seed ladder, and against a three-seed anchor three of their four verdicts would change, which is a
protocol mismatch rather than a correction. And Table S25's last row, baseline + A + I + D + C on one seed, is **0.4310** as well --
a different arm that agrees with F.6.1's cell to four decimals, which a reader can easily take for a cross-reference.

**A postscript on the marker itself.** The user pointed out that the Doc carried no 🜸 at all, and the file agreed with them: the
four written since 14 December had gone in as **U+1F778**, which is unassigned in Unicode 16 and which therefore no font draws, so
those passages were marked in a character that cannot be seen. The slip is in a surrogate pair -- 🜸 U+1F738 is D83D DF38, and
D83D DF78 is nothing -- and it propagated because each new marker was copied from what the Doc already held instead of being
resolved to a name. The first repair wrote D83C DF38, which is 🌸, a cherry blossom; the second got the pair right. All five now
read U+1F738 beside five U+2644, three of each in the report tab and two of each in the appendix. The test that settles it is
`unicodedata.name`, which raises for an unassigned code point and returns ALCHEMICAL SYMBOL FOR MARCASITE for the intended one.

## 117. The teammate bootstrapped every arm of the aligned-flank transfer, and it settles the disagreement in Table 9's first row (15 December)

On 15 December the shared repository gained `Jacky/human-boundary/results/family_a_kingdom_transfer_bootstrap_ci.csv`, a percentile
bootstrap of 2,000 resamples of frozen predictions, seed 41, over every arm of `family_a_kingdom_transfer.csv` -- the file Appendix
F.3 names for Table 9's rows. Until then only the first row of that table carried an interval, and §116 recorded that the fork could
not supply the others without re-running their pipeline. They re-ran it.

| arm | direction | ρ | 95% interval | n |
|---|---|---:|---|---:|
| guide-derived baseline | *E. coli* → human | −0.0489 | [−0.0640, −0.0341] | 16,490 |
| guide-derived baseline | human → *E. coli* | −0.0101 | [−0.0261, +0.0066] | 13,877 |
| family A alone | *E. coli* → human | +0.0418 | [+0.0270, +0.0563] | 16,490 |
| family A alone | human → *E. coli* | +0.1083 | [+0.0916, +0.1250] | 13,877 |
| baseline + family A | *E. coli* → human | +0.0220 | [+0.0066, +0.0366] | 16,490 |
| baseline + family A | human → *E. coli* | +0.0165 | [−0.0003, +0.0339] | 13,877 |
| baseline + family A, fitted on human | human → *E. coli* | −0.0091 | [−0.0257, +0.0072] | 13,877 |

Three consequences, in order of how much they matter.

**The first row of Table 9 does not come from the file the appendix names for it.** The paper gives −0.048 [−0.062, −0.033] and
−0.056 [−0.073, −0.038], which are `cross_kingdom_bootstrap.json` to three decimals in both directions (−0.04787 [−0.06249,
−0.03260] and −0.05552 [−0.07299, −0.03797]). The newly bootstrapped base arm of the aligned-flank file gives −0.0489 [−0.0640,
−0.0341] and −0.0101 [−0.0261, +0.0066]. The two fits differ by +0.0010 in the *E. coli* → human direction, which is a rounding
difference, and by **−0.0454** in the other, which is not: one interval excludes zero and the other does not.

**The disagreement §116 could not close is now three estimates against one.** The fork's own bootstrap of that direction gave
−0.0157 [−0.0323, +0.0009], their aligned-flank point gives −0.0101, and their new bootstrap of it gives −0.0101 [−0.0261,
+0.0066]. All three reach above zero. `cross_kingdom_bootstrap.json`'s −0.0555 [−0.0730, −0.0380] is the one that does not, and
the script that wrote it is still not in the shared repository. The column-budget replication in §116 explains about half the gap
and nothing explains the rest, so the honest summary is that the paper quotes the outlier of four.

**Family A's better transfer can now be stated rather than asserted.** In the *E. coli* → human direction the baseline's interval
[−0.0640, −0.0341] and baseline + A's [+0.0066, +0.0366] do not overlap, so the improvement is not a reading of two point
estimates. In the other direction they do overlap, baseline + A's interval reaches below zero at −0.0003, and the human-fitted arm
is [−0.0257, +0.0072], so nothing can be claimed there.

On instruction the three Family A rows were filled in from this file and the baseline's human → *E. coli* cell was marked instead of
changed, because which fit that row should report is the authors' decision and not a number to correct. The cells are quoted to
three decimals, matching the table's existing precision; at that precision baseline + A's lower bound in the human → *E. coli*
direction prints as −0.000, and the value is −0.0003.

## 118. Appendix C's citations moved into the report's reference list, verified against PubMed (15 December)

Appendix C ("Datasets and sources", Table S10) cited eight works in text. One, the NCBI genome record, was already in the report's
reference list; the other seven had no full entry anywhere in the Doc. On instruction they were written into the report tab's
REFERENCES list, merged alphabetically, taking it from ten entries to seventeen.

Each entry was verified before it was written, not composed from memory: the DOI was resolved to a PMID through NCBI E-utilities
(`esearch` by `[DOI]`), and the author list, journal, volume, issue, pages and year were taken from that record's `esummary`
rather than from a search result or from recall.

| in-text citation in Appendix C | PMID | what the record gives |
|---|---|---|
| Alkan et al., 2018 (CRISPRoff) | 30367669 | Genome Biology 19(1), 177; five authors |
| Guo et al., 2021 (GSE152880) | 34279217 | eLife 10, e67236; five authors |
| Lamoureux et al., 2023 (PRECISE1K) | 37713610 | Nucleic Acids Research 51(19), 10176-10193; eight authors |
| Lioy et al., 2018 (E_coli_analysis) | 29358050 | Cell 172(4), 771-783.e18; eight authors |
| Lorenz et al., 2011 (ViennaRNA) | 22115189 | Algorithms for Molecular Biology 6(1), 26; seven authors |
| Salgado et al., 2024 (RegulonDB) | 37971353 | Nucleic Acids Research 52(D1), D255-D264; 25 authors, so the entry lists nineteen, an ellipsis and the last |
| IIT Madras Bioinformatics, n.d. (SBFE tables) | -- | a web resource, cited as the appendix names it so the in-text form resolves |

Two decisions a reader may want stated.

**The accession in Table S10 was checked and is right.** A search for the Guo et al. (2021) paper reports its GEO series as
GSE152882, which would have made Table S10's GSE152880 look wrong. It is not: GSE152880 is one of a family of series released for
that paper on 25 June 2021 (GSE152879 is the companion RNA-seq), it is the one this project downloaded, and
`external_data/README.md` records it as `GSE152880_RAW.tar` extracted to `GapR-seq/wig/`. No mark was placed.

**Appendix C's in-text parentheticals were left where they are.** "Move" was read as moving the *references* into the report's
list, because Table S10 has no reference list of its own -- its citations are parenthetical, inside the rows, and deleting them
would leave the table's datasets unattributed. Nothing was removed from the appendix.

All seven entries carry 🜸, so the report tab now reads four ♄ and seven 🜸. They are the only text in the Doc written from this
side, and the marks come off when a human has checked the entries against the sources named above.

One thing noticed and not changed, because it is this repository's own note and not the paper's: `external_data/README.md` records
RegulonDB as "v14.5", while the work Appendix C cites for it is RegulonDB v12.0. Whether the downloaded files are a later release
than the paper describes is a question for whoever fetched them.

## 119. The width experiment at the published batch, and the `--assemble` bug it uncovered (15 December)

**The run.** `colab/crisprhal_wide_window.py` on a Colab T4 with `ACCUM = 4`, four arms on all five folds at an
accumulated batch of 1,024 (four micro-batches of 256) instead of the 256 the first run was pinned to. Eighteen of the
twenty arm/fold cells finished in about three and a half hours; the session then lost its GPU to Colab's usage limits
with fold 5's `mid_1023` and `wide_2023` still to run, and a retry the same evening was refused the same way. The VM and
`/content/crisprhal_wide_window_fcolab.csv` went with it, so the eighteen are transcribed from the console at four
decimals into `results/crisprhal_wide_window_batch1024.csv`, as the `fcolab` fragments of section 28's run were. Two
changes to the script so this costs less next time: every arm now also prints its row at full precision (the file was
already written after each arm, but only *downloaded* at the end, which is why a dead session has now taken it twice),
and the header says where the rows go, which is no longer the obvious place.

**What it shows.** The result does not depend on the batch. Against each fold's own 378 nt arm, the five-fold batch-256
experiment had -0.01953 (sd 0.01334) at 1,023 nt and -0.03884 (sd 0.02356) at 2,023 nt, below in 5 of 5 folds each; at
the published batch, on the four complete folds, -0.01805 (sd 0.00270) and -0.04522 (sd 0.01191), below in 4 of 4. Five
decimals because -0.01805 falls exactly on the four-decimal boundary. The arms rise
together -- `core_23` 0.5556 to 0.5687, `native_378` 0.6810 to 0.6993 -- and the order is unchanged. FACER's lead at
2,023 nt narrows from +0.0657 to +0.0525 and still holds in every fold, and crisprHAL 2's lead at 378 nt widens from
+0.0086 to +0.0269. A free check fell out of it: fold 1 at a *true* batch of 1,024 is already stored for the two narrow
arms, and the accumulated run reproduces it to 0.0004 at 23 nt and 0.0031 at 378 nt. That is the accumulation checked
against a genuine batch of 1,024 on this task, which no run before it had: the widest arm cannot hold one in 15 GB, which
is the reason `ACCUM` exists.

**The bug.** `compare/crisprhal_runs.py --run width --assemble` filtered only the main file to batch 256 and then globbed
`results/crisprhal_wide_window_f*.csv` with no filter at all, so batch-1,024 rows saved under the name the script's own
header recommended would have entered the batch-256 pool. The glob also matched `crisprhal_wide_window_folds.csv`, the
step's own output, which duplicated every row: 58 rows for 20 cells, up to 3 per cell. Which duplicate survived was then
decided by `sort_values("local")` with pandas' default *unstable* sort. Measured with the eighteen new rows added under
an `f` name: 4 of the 20 cells flip to batch 1,024 under the default sort and 0 under `kind="stable"`, moving the
published pair from -0.0195/-0.0388 to -0.0191/-0.0399 -- silently, and in the file the paper's Finding 2 reads from.
Nothing published was affected: the fix reproduces the stored `crisprhal_wide_window_folds.csv` and
`crisprhal_wide_window_summary.csv` byte for byte, which is how it was checked.

The fix makes the batch authoritative rather than the file name. `assemble()` takes the batch (`--batch`, default 256),
filters every source to it, skips its own two outputs by name, sorts with `kind="stable"` so the stated rule -- the local
CPU run wins, then the later file -- is actually what happens, and prints how many duplicates it dropped. A batch other
than 256 writes `crisprhal_wide_window_folds_batch<N>.csv` and `_summary_batch<N>.csv`, so the two experiments cannot
overwrite each other. `--batch 1024` reports 18 cells from 22 rows, the 4 dropped being fold 1's true-batch rows, which
the uniform accumulated rows replace.

Nothing has moved into `PROGRESS_REPORT.md` or `results/RESULTS.md`: two cells are missing and the batch-1,024 table is
not yet a five-fold result.

## 120. Recount of the Doc's markers (15 December)

`PAPER_EDITS.md` and `paper_marks.py` both still said the Doc carried seven 🜸. It carries none: the seven on the new
reference entries came off on 15 December, on instruction -- a reference entry is a single word written into a list the
authors already made, and marking it only asks a person to redo work already in their own style. The wording was wrong
from the moment the marks were removed and was corrected here rather than guessed at, because the teammate edits the Doc
between sessions and a count taken from memory is not a count.

A full read gives the report tab at 36,034 characters and the appendix at 36,435, and **the teammate has not edited
either tab since section 118**. Every saved read of the day tells the whole story, and it is all this side's own work:
34,010 characters with 4 ♄ and no 🜸 before the citations; 36,048 with 4 ♄ and 7 🜸 once the seven reference entries went
in; 36,034 with 4 ♄ and no 🜸 after the marks came off, which is 36,048 less the fourteen characters seven markers and
their spaces occupied; and 36,034 again now. The appendix has been 36,435 with two ♄ throughout. So the +2,024 is the
citation merge, not the authors -- an attribution worth checking rather than assuming, since the first draft of this
section credited it to them. Markers, counted over every tab:

| tab | ♄ | 🜸 |
| --- | --- | --- |
| Actual Report (Uncut) | 4 | 0 |
| Appendix | 2 | 0 |
| Draft 2 (the cut version, not live) | 3 | 0 |

The six live ♄ are each still on the sentence their entry describes, which was checked by printing the text that follows
each one: Table 9's first row and Table 12's first row, the sentence under Table 12, the Discussion's sentence on
transfer across bacterial systems, the appendix's first line with the repository URL, and Appendix G's list of files for
Table 11. So entries 1, 11, 19, 26 and 27 all still stand, and 2 + 1 + 1 + 1 + 1 is the six.

The four stale sentences in `paper_marks.py` are now in the past tense, and the pins they explain are untouched. A pin on
a passage that once carried 🜸 guards the numbers surviving a rewrite, which is as true after the mark comes off as
before; removing the pin because the mark went would lose the check that the rewrite has to pass.

## 121. Fold 5's two arms, and the width experiment complete at the published batch (16 December)

The GPU quota reset overnight. `colab/crisprhal_wide_window.py` with `PLAN = {5: ["mid_1023", "wide_2023"]}` ran the two
cells section 119 was missing, in 13.72 and 26.74 minutes on a T4. This time the rows came back from the run's own csv at
full precision -- 0.6936025855812192 and 0.6604240903722433, with the R2 and the 26,854 / 6,713 split that the eighteen
transcribed rows do not carry. The full-precision console print added in section 119 earned itself back immediately: a
finished Colab output is re-rendered into a cross-origin `googleusercontent` iframe, the same isolation that blocks
`files.upload()`, so neither the console nor the summary table could be read from the page at all, and the numbers were
taken by printing the file in a fresh cell. Run the patched plan through an `assert` on the line it replaces: the cell as
written runs all twenty arms, and a silent miss would have spent the day's quota repeating work.

**The width experiment now exists on all five folds at both batches.** Every arm gains at the published batch, and every
paired spread tightens:

| arm | ρ at batch 256 | ρ at batch 1,024 | vs its own 378 nt, batch 256 | vs its own 378 nt, batch 1,024 |
| --- | ---: | ---: | ---: | ---: |
| core_23 (23 nt) | 0.55559 ± 0.00637 | 0.56874 ± 0.00528 | -0.12540 ± 0.01771 (5/5) | -0.13060 ± 0.00922 (5/5) |
| native_378 (378 nt) | 0.68099 ± 0.01249 | 0.69934 ± 0.00676 | - | - |
| mid_1023 (1,023 nt) | 0.66145 ± 0.00873 | 0.68360 ± 0.00882 | -0.01953 ± 0.01334 (5/5) | -0.01574 ± 0.00567 (5/5) |
| wide_2023 (2,023 nt) | 0.64215 ± 0.01373 | 0.65522 ± 0.01575 | -0.03884 ± 0.02356 (5/5) | -0.04412 ± 0.01061 (5/5) |

**The batch-256 compromise did not confound the experiment.** Widening past the native window costs crisprHAL 2 accuracy
at its own published batch, below its 378 nt arm in 5 of 5 folds at both widths and at both batches, and the paired
standard deviations fall by about half. The one thing that moves is the size at 2,023 nt, from -0.03884 to -0.04412: the
penalty is slightly worse at the published batch, not better.

**It also corrects the comparison in crisprHAL 2's favour, which is the result worth stating plainly.** At 378 nt their
lead over FACER goes from +0.00857 (sd 0.01427, FACER ahead on 1 of 5 folds) to +0.02693 (sd 0.00467, FACER ahead on
none), so the one fold where FACER beat them at their own width was an artifact of the batch they were not given. At 23
nt their lead likewise grows, from +0.01160 to +0.02475. FACER's lead at 2,023 nt narrows from +0.06570 to +0.05262 and
still holds in 5 of 5 folds. So crisprHAL 2 as shipped is better than the batch-256 table credits at the widths it was
built for, and still loses ground as the window widens.

This answers the caveat the report carries, that "a lead quoted against the batch-256 arm is not a lead over crisprHAL 2
as shipped": there is now a lead quoted against crisprHAL 2 as shipped, and it is smaller but unanimous. The report's
estimate of what the batch is worth on these folds, -0.0161 from a 378 nt mean of 0.6971, is matched by the whole
experiment at -0.01835 (0.68099 against 0.69934) -- two runs of the same arm agreeing to 0.0022, which is the run-to-run
spread to expect of a single fit.

Assembled with `--run width --assemble --batch 1024`: 20 arm/fold cells from 24 rows, the 4 dropped being fold 1's
true-batch rows, which the uniform accumulated rows replace.

## 122. The input is fetched, not uploaded; and the batch-256 comparison is retired (16 December)

**The asset the run needs was documented nowhere in the repository.** `colab/crisprhal_wide_window.py` asked the person to
upload `crisprhal_widewindow_input.csv.gz` by hand, through `files.upload()`, which cannot be driven from a script: Colab
renders it in a cross-origin `googleusercontent` iframe. The release asset that both runs actually used existed only in a
notebook cell, so anyone following the file's own "paste into one cell" instruction had no working way in. The cell now
fetches it, checks its sha256 and keeps the upload only as a fallback for a private fork or no network. The URL, the size
and the digest are in the header; `data/interim/crisprhal_widewindow_input.csv.gz` is 19,924,555 bytes with sha256
0ca8184d87054d006ad33478760a7dea1aca20c85180a363468cdbfc5fad8925, which is the asset's digest as GitHub reports it, so the
three agree.

**The batch-256 figures are out of the report.** With the experiment complete at crisprHAL 2's own batch (section 121),
quoting a comparison against a configuration its authors did not ship is quoting a handicap. Four places carried it: the
width table of Finding 2, its second copy in the comparison section, the one-line summary of what each level of matching
shows, and the row in `results/RESULTS.md`. All four now carry 0.5687 / 0.6993 / 0.6836 / 0.6552 and the leads +0.025 at
23 nt, +0.027 at 378 nt and FACER's +0.053 at 2,023 nt, each ahead in 5 of 5 folds. The batch-256 files stay in `results/`
and the report cites them once, for the claim that their paired spreads are about twice as wide.

**Two things were checked rather than assumed before being changed.** The matched-span table earlier in the report compares
FACER's arms against crisprHAL 2 at 0.6971, which looks like an old number of the same quantity; it comes from
`crisprhal_rerun.csv`, and `compare/crisprhal_runs.py` trains that at `batch_size=1024`, so it was never a batch-256
comparison and was left alone. Its 0.6971 and the width experiment's 0.69934 are two independent runs of crisprHAL 2 at its
published configuration on the same five folds, agreeing to 0.0022. The pins in `report_checks_R2.py` were also left: they
are the 23 November review's record, they label themselves "fold 1, one seed, batch 256", and they keep auditing files that
still exist.

`paper_numbers.py`'s width block was rewritten to pin the new table instead: the four means, the paired differences with
their spreads and the fold that is flattest (3, at -0.0331) and steepest (1, at -0.0555), the three leads with the smallest
and largest of each, the 18 / 2 split between transcribed and full-precision rows, and the accumulation check against a
true batch of 1,024. The old pins went with the sentences they guarded, because a pin on a number the report no longer
makes cannot fail, which is worse than no pin at all.

## 123. The batch-256 disclaimer is out of the paper (16 December)

With the width arms re-run at crisprHAL 2's published batch (section 121) and the batch-256 figures out of the report
(section 122), the appendix was still telling readers that those arms used a smaller batch and that "absolute scores and
improvements over them are not valid comparisons with crisprHAL 2 as published". That is no longer true, so on instruction
the paragraph was deleted: 383 characters of appendix D.2, beginning "The input-width arms were trained at batch 256".

A search of every tab found the disclaimer once in the live paper. The report tab's only mention of a batch is the
inference timing, "a batch size of 100 guides", which is unrelated and was left. The tab "Draft material not in the main
text" also carries the phrase; it is not part of the live paper and was not touched.

Nothing was written in its place, and nothing needed to be. The paragraph before it already says crisprHAL 2 "is used as
shipped, with the configuration chosen by its authors", which the re-run makes true of the width arms as well, so deleting
the disclaimer leaves the section correct rather than incomplete. The deletion was a single `deleteContentRange` over one
whole paragraph, guarded by the revision id of the read it was computed from, so no empty paragraph is left behind. The
appendix went from 36,435 to 36,052 characters, exactly the 383 removed; the report tab stayed at 36,034; and the six ♄
are undisturbed, four in the report tab and two in the appendix.

What a reader is *not* told is that the published batch is reached by accumulation rather than in one step. Adding that
would be new prose in the authors' section, so it is left to them and noted in `PAPER_EDITS.md`.

## 124. Three figures for the ablations, the column count and the model comparison (16 December)

On instruction, three plots were added to `sgrna/paper/figures.py`, which now draws nine figures rather than six.

**`fig6_families`, Table 3 as a picture.** Each bar is one feature family added to the same 6,169-column guide-derived
baseline under an identical 300-column selection, paired fold by fold over the standard protocol and carrying the 95%
interval of the paired gain and the folds it holds in - the two things a column of means cannot show. The seven families
Table 3 selects are drawn in colour and the four the appendix carries in grey, so the table's selection is visible rather
than implied, and the grey bars make the point that the choice is not a ranking: Supercoiling (K) at +0.136 and DNA shape
(I) at +0.117 both sit above DNA thermodynamics (D) at +0.097, which Table 3 does carry. Off-target characteristics (H) is
the only family that is not ahead on every fold, at 7 of 15. Panel (b) splits family D by the columns it is built from:
its flank columns alone recover 99% of the gain.

**`fig7_columns`, more columns against more information.** Panel (a) is Table 2 placed at the width each arm actually
makes. The 46 features that can be recomputed from the protospacer and PAM add 46 columns and +0.0065; the 17 that cannot
add 17 columns and take 0.0007 off, so that arm sits below the baseline it was added to. Panel (b) asks the same question
at fifteen times the width, from `representation_scarce.csv`: 412 portable columns against all 6,232 published ones,
paired over 25 folds at three training sizes. The wide matrix is behind where labels are scarce (the 412 ahead on 21 of
25 folds at 4,000 training rows) and level at the full pool (8 of 25). At no size does the wider matrix buy anything.

**`fig8_models`, Table 11 against the ceiling and as paired differences.** This is the figure with the most to add,
because every model is scored on the same 15 whole-gene folds and the table reports only means. Panel (b) gives each
model's mean per-fold difference from crisprHAL 2 with the 95% interval of that paired difference: the three tuned arms -
the shipped model, LightGBM and CatBoost - span 0.0007 and their intervals overlap almost entirely, so their order in the
table is not a ranking. That restates sections 87 and 88's finding -- that the library difference disappears at an even search budget -- where a
reader will actually meet it. BoostMEC is behind on
15 of 15 folds and the frozen baseline ahead on 15 of 15.

**What was subsumed.** `fig5_ceiling` carried a four-model bar chart of absolute rho with the ceiling line. That is the
same comparison `fig8` makes, so it was removed from `fig5` and taken up by `fig8a`, which draws all six of Table 11
rather than four and keeps both the ceiling and the field's 0.7. `fig5` is now the replicate-agreement panel alone, which
is its own claim and the evidence for the line; the ceiling computation moved to a shared `_ceiling` helper so the two
figures cannot drift apart. Nothing else was merged, and the reason is recorded in the next paragraph.

**What was checked for overlap and kept.** `fig3_accuracy_cost` also plots model accuracy, but against the cost of one
prediction and the size on disk, which no new figure carries; `figA1_composition` works *inside* family A, where
`fig6` works between families. Neither is made redundant, so neither was touched.

**Audited.** The cells of Tables 2, 3 and 11 were already pinned (report R1, `paper_numbers_D`, `paper_marks`), so what
the new pins in `paper_numbers` cover is what the figures *derive* and print: the 99% share, the family and fold counts
beside each bar, the two column widths, the folds-ahead at each training size, the ceiling of 0.9460, and the 0.0007 span
of the three tuned arms. A figure recomputes from its file every time it is drawn, so it cannot drift from the source the
way prose can; the derived quantities are what needed pinning. `fig5`'s numbers are unchanged by the refactor, which the
redraw confirms at the same rho 0.810 and ceiling 0.946.

**The audit caught a defect the refactor introduced.** Dropping `fig5` to one panel left it 3.73 in wide, which is no legal
ACS width at all: single column is 3.33 in or less and double column starts at 4.167 in, so 3.73 falls in the gap between
them. The width rule has been checked since the figures were first written and it failed the moment the figure changed
shape -- `every figure is a legal ACS column width` went from 1 to 0 while the three count pins went from 6 to 9. `fig5`
is now 3.33 in, a true single column, and reads the same. The lesson is the cheap one: the check that mattered was not
about any number in the figure but about its geometry, and only a redraw plus the audit could have found it.

## 125. Memory against time through a fold, and what the selector costs (18 December)

**The trace, run for the first time.** `cost.py --what trace` samples resident memory and cumulative CPU every 0.05 s
through one fold of each of seven configurations; three repetitions each. It needs `psutil`, which was not installed, so
that is now pinned in Part 0 of the reproduce guide. The shipped configuration holds **3.06 GB for 15.6 s** -- 38.2
GB-seconds, 49.0 CPU-seconds, 3.2 cores busy on average -- and the curve shows the shape a peak cannot: a long plateau at
2.7 GB that is one continuous occupation, not a spike. Stored reduced columns finish in **3.0 s at 0.63 GB** (1.5 GB-s).

**The stage breakdown settles what training time is spent on.** Of the 15.6 s fold, ranking the columns is **11.6 s**,
loading 1.2 s, imputing 1.3 s, and the model's own fit **0.9 s**. The selector is **74% of a fold** and the model that is
actually shipped is under a sixteenth of it. That confirms the premise this section was asked to test.

**What was already known, and what is new.** The selector had been searched on every axis: depth and tree count (section
52), then learning rate, row subsample and model class (section 62), which pre-registered a *speed* rule -- half the
baseline's ranking seconds at no worse than -0.001 rho with the interval above -0.003 -- and found exactly one cell that
passes it: keep the 2,000 columns of largest variance, label-free and on the training rows only, and rank those with the
same XGBoost. It measured **+0.0003** [-0.0006, +0.0013] over 15 folds and **-0.0001** [-0.0019, +0.0018] on the 1,204
sealed genes, at 2.8x the ranking step. Section 62 left adopting it as the user's call and nothing was changed then.
What is new here is the end-to-end measurement: ranking faster is worth a fraction of a fold, not 2.8x of one, and
nobody had measured which fraction.

**The pre-filter is now a knob, off by default.** `top_columns` grew a `prefilter` argument -- the one place in the
project where ranking happens, which is why it goes there and not into nine fold loops -- threaded through
`train_predict` and reachable as `cost_repeats fit --prefilter N`. It reproduces `selector_grid`'s own `prefilter-`
ranking exactly: on a 900x400 random matrix the two gain vectors differ by **0.0** and give the same order, and the test
is not vacuous, since the pre-filter changes the top 20. It is off everywhere else: switching it on changes which
columns are selected, so every stored rho would move, and no stored accuracy number is computed with it.

**What it saves, paired in one session.** Both arms and both controls were timed in the same session, on the same fold,
with the same instrument, because the stored 12.8 s was measured on 24 November and a ratio across sessions is a ratio
across machine states. The control reproduced the stored numbers at **12.9 s** and **25.3 s** against 12.8 and 24.5,
which is what makes the pair readable:

| fit | baseline | with the pre-filter | faster |
| --- | --- | --- | --- |
| FACER default | 12.9 s wall, 78.0 CPU-s | **5.7 s**, 24.7 CPU-s | **2.27x** wall, 3.16x CPU |
| FACER tuned | 25.3 s wall, 132.0 CPU-s | **17.5 s**, 77.7 CPU-s | **1.44x** wall, 1.70x CPU |

The tuned model gains less because it is the larger share of its own fold: 450 columns and 4,000 trees, so shrinking the
ranker leaves more behind. Both are well short of 2.8x for the same reason the trace gives -- ranking is 74% of a fold,
not all of it, and Amdahl's law does the rest.

**Table 12 and its dependents.** On instruction the table keeps its six shipped rows and gains two: `Untuned FACER,
variance pre-filter` at 5.7 s and `Tuned FACER, variance pre-filter` at 17.5 s, with an em-dash in the inference and
storage columns, which were not re-measured. The two FACER training times were refreshed to the 18 December control
(12.8 to **12.9**, 24.5 to **25.3**), and refreshing them moved one derived figure: crisprHAL 2's fit over FACER
default's falls from **81x to 80x**, corrected in `paper_numbers_D`, in two places of `PROGRESS_REPORT.md` and in the
cost row of `RESULTS.md`. The audit then found three more dependents this side had missed -- `report_checks_R6` pins the
same two fit times and the same 81x, and `paper_marks` pins appendix D.5's sentence that CatBoost "fits in 0.79x" the
shipped model, which becomes **0.77x** against the re-timed 25.3 s. The D.5 cell was corrected in the Doc. That is the
real cost of refreshing a stored timing: five numbers move, in four files and one sentence of the paper, and only the
audit says which.

**Appendices B and C are now one.** The teammate merged them in the Doc between sessions: the live appendix runs A.1 to
A.3, then B.2 to B.11 for families B to K, then D, E and F, with no C section at all, and a separate `Appendix b+c merge
draft` tab holds the working copy. One cross-reference in the report had gone stale -- "provided in Appendices B and C"
-- and now reads "provided in Appendix B", in the report tab and in Draft 2, which is kept in agreement with it. Nothing
else needed changing, and two things that look like they do must not: `PROGRESS_REPORT.md` has **its own** Appendix C
("Feature sets and data sources") and `CODE_MAP.md` points at its Appendix C0, neither of which is the paper's appendix;
a blind replacement would have corrupted both. `Draft 1 of Report sent to prof` keeps the old wording because it records
what was sent.

## 126. Table 9's first row names its own source now, and the comparison it sits in is only half fair (18 December)

Appendix G's provenance list said `Table 9, bidirectional transfer: family_a_kingdom_transfer.csv (F.4).` On instruction the
cited document was changed, and reading the files first turned one wrong name into three wrong things in a nine-word clause:

* **The file named has no intervals.** `family_a_kingdom_transfer.csv` holds four arms and one point estimate each; every cell of
  Table 9 carries a 95% interval. The file that holds the intervals is `family_a_kingdom_transfer_bootstrap_ci.csv`, published by
  the teammate on 15 December, and section 117 is where the three Family A rows were filled in from it. A pin for exactly this
  already existed under `[17]` -- *columns in it that carry an interval of any kind: 0* -- so the list was contradicted by the
  audit before it was contradicted by this edit.
* **The first row is not in either of those files.** It is `cross_kingdom_bootstrap.json`, which `paper_marks` has pinned under
  `[27]` since 15 December, to three decimals in both directions.
* **The section pointer was wrong.** F.4 is the GC mismatch autopsy; the bidirectional transfer is F.3.

The line now reads `cross_kingdom_bootstrap.json for the guide-derived baseline, family_a_kingdom_transfer_bootstrap_ci.csv for
the Family A rows (F.3).` -- the one-file-per-row-group form the same list already used for Table 11, so nothing new was written,
only re-pointed. The ♄ on the human → *E. coli* cell stays: naming the split makes it visible, not settled.

**Is the comparison still fair, the rows being different fits?** Not in both directions, and the two files answer this themselves
because they share an arm. The guide-derived baseline appears in each:

| direction | the row the paper quotes (json) | the same arm in the Family A rows' file | difference |
|---|---|---|---|
| *E. coli* → human | −0.0479 [−0.0625, −0.0326] | −0.0489 [−0.0640, −0.0341] | 0.0010, intervals almost coincide |
| human → *E. coli* | −0.0555 [−0.0730, −0.0380] | −0.0101 [−0.0261, +0.0066] | 0.0454, **intervals do not overlap** |

The supports differ too: 6,216 shared columns, 13,880 *E. coli* and 17,421 human guides behind the quoted row, against 6,169,
13,877 and 16,490 behind the rest -- the quoted row tests on **931 more human guides**. So in the *E. coli* → human direction it
makes no difference which file the cell is read from, and mixing is harmless. In the human → *E. coli* direction the table is read
down the column as one experiment -- a negative baseline that Family A turns positive -- and the baseline measured on the same
rows as the Family A arms is −0.010 with an interval containing zero, not −0.056. The rescue is then from zero, not from a
negative, and the Discussion's "both transfer directions produced negative correlations" rests on the quoted figure alone.

Nine pins were added rather than left as prose: that the two intervals fail to overlap in one direction and do overlap in the
other, the three support counts behind each fit, and the 931-guide gap. `paper_marks` 325 → **334 checks, 0 mismatches**. The
points, the interval ends and the two differences (0.0010 and −0.0454) were already pinned on 15 December and were not touched.

## 127. Every model of the efficiency table as a curve, and one output folder for the cost package (18 December)

**The consolidation asked for was mostly already done, and the one real defect was not the one being looked for.** The four
`cost` modules were proposed for merging on 1 December and declined (line 4764); the reason was re-checked today and holds --
`cost_repeats._timings` imports `raw_times` from `latency` and `boostmec.fit` imports `SESSION`, `load1`, `machine` and
`save_fit` from `cost_repeats`, so they already share rather than copy. What was duplicated was the one line that says where to
write, in **four** different forms, and one of them was wrong: `cost.py` used `config.RESULTS`, the project root's results/, so a
run started through `run_ext.sh` wrote its CSVs beside the main tree and §125's files had to be copied into the fork by hand.
`sgrna/cost/__init__.py` now defines `OUT` once and all four modules take it. Checked by deleting `cost_flops.csv` and re-running
`--what flops`: it lands in the fork. `model_size` re-run reproduces every stored row, the only movement being CatBoost's
gzipped size by 2 bytes, which is gzip, not the model.

**`cost --what models` traces one fit per model of Table 12.** Eight arms, the stages marked as `MEMORY_CASES` marks them, so the
two sets of curves read on one axis. Two things had to be built for it:

* **The tagged files merge by config instead of overwriting.** crisprHAL 2 only trains under TensorFlow, so the set is built one
  interpreter at a time, and `--only` runs one case. The first version overwrote: one `--only BoostMEC` run replaced the other six
  models' rows in a file that had taken fifteen minutes to fill. `_merge_tagged` keeps the configs a run did not measure.
* **`--only` splits on semicolons**, because two of the case labels contain a comma.

**BoostMEC was traced at the wrong tree count first.** The case passed `TREE_LIMIT`, 7,000, where the released model carries
~912 and Table 12's row is the fit at that count: 193 s against 14.6 s, an order of magnitude of difference, for a model nobody
ships. The case now reads the count from `boostmec_released.csv` rather than naming it. Fixed, its fit stage is 13.3 s against the
table's 13.2 s.

**crisprHAL 2 is 1,924 s, 4.40 GB, 12,025 CPU-seconds and 7,428 GB-seconds** on this machine under the trace's four-thread cap --
and the run then died in the plot step, because the TensorFlow environment has no matplotlib. Both CSVs were already written, so
nothing was lost, but a 32-minute measurement should not be able to be lost to a figure: the plot step now reports and returns.

**Figure 9.** Panel (a) is the eight curves on a log time axis; panel (b) is memory-seconds, which Table 12 has no column for.
Against the frozen baseline, crisprHAL 2 is **124× in wall clock but 154× in memory-seconds**, and BoostMEC holds the least memory
of the eight while not being the quickest -- two orderings from one fit, which is the figure's reason for existing. The palette is
Okabe-Ito rather than the house two: four tree ensembles overlap in panel (a) and two hues cannot tell them apart. Panel (b) began
as a peak-against-time scatter and was rebuilt as bars, because five of the eight models landed in one cluster with their labels
on top of each other.

**Every arm is sampled under the same four-thread cap, so these are not Table 12's numbers** and their ratios are not the table's
ratios; the table lets each model have the machine. That is stated in the figure's docstring and pinned nowhere as a table figure.

**One reading was discarded, and saying why is the point.** A first pass put the tuned pre-filter arm at 43.8 s, *longer* than its
own 28.9 s control, and the storage measurement looked like a mechanism for it: the pre-filter's tuned model has 118,916 leaves
against 113,540 and is larger on disk, 10.59 MB against 10.23 MB. A re-run of the same case put it at 18.9 s, and `cost_repeats`,
a different instrument, had already put it at 17.5 s against 25.3 s. Two measurements against one: the 43.8 s reading is an
outlier and no slowdown is being reported. What survives is the storage finding, which is real and measured -- **the pre-filter's
columns do not give a smaller model**, 0.682 → 0.685 MB and 10.229 → 10.595 MB, so what it buys is ranking time, not a lighter
model. Inference is unchanged by construction: Table 12's inference column is timed on a surrogate built from the width and the
tree count, both identical, so that cell could be filled without a new measurement and the two storage cells could not.

Eleven pins were added under `fig9` in `paper_numbers`, including both ratios and the peak-against-memory-seconds disagreement.
`paper_numbers` stands at **1,585 checks, 0 mismatches** (the earlier total is not quoted here: more than this section's edits
landed between the two runs, so the difference is not this section's).

## 128. BoostMEC stays, and Table 12's row for it is marked (18 December)

**The question put was whether to drop BoostMEC from the paper altogether, on the reading that it is low-cost and low-accuracy
and so proves nothing. The premise does not hold.** At the batch of 100 that Table 12 is measured at, BoostMEC is the **slowest
of the six models to predict** -- 3.07 ms per guide against crisprHAL 2's 1.37 and the frozen baseline's 0.0726, so 2.2 times the
CNN and 42 times the baseline -- and the **largest of the six on disk** at 11.46 MB, above the CNN's 9.63 and the tuned model's
10.23. Nor is it the quickest to train: the frozen baseline fits in 12.9 s against its 13.2 s. Its one cheapest title is training
memory, 0.54 GB and 7 GB-seconds, the least of figure 9's eight arms. It was kept, on instruction.

**Three reasons the row earns its place.** It is the only published *tree-ensemble* baseline in the comparison, so it is what
separates the feature representation from the model class; with it gone, Table 11 reads as trees beating a CNN, which is not the
claim this work makes. It is the one model whose three cost measures contradict each other, which is the paper's own case for
reporting more than one cost column. And dropping a baseline after it loses is the one edit a reviewer is entitled to object to.

**The row is marked instead, and the trouble is that every cell in it is right.** Each is a correct quotation of its file; the
three cells are three measurements of three different things, and nothing in the caption says so. Read across, the row says
BoostMEC trains in about the time the frozen baseline takes and is therefore cheap.

* **The cells do not describe one model.** The 11.46 MB is the *released* artifact: 1,582 trees fitted on the authors' own
  23,902 guides (`model_size.csv`, row `BoostMEC (released)`). The 13.2 s is a refit on this paper's 26,853 training guides,
  which settles at about 908 trees (`cost_repeats_fit.csv`). A boosted ensemble's file size *is* its tree count, so the model
  that trains in 13.2 s carries **57%** of the trees the 11.46 MB file holds. crisprHAL 2's size is also its shipped file, but a
  CNN's parameter count is fixed by its architecture, so for that row shipped and refitted agree; for this one they cannot.
* **The training cell is the smaller of two figures in its own file.** `cost_repeats_fit.csv` holds `BoostMEC, final fit` at
  13.2 s and `BoostMEC, with its tree count` at **29.2 s** -- the same fit plus the ten-fold cross-validation that *fixes* the
  tree count, which is where the 908 comes from. At 13.2 s BoostMEC trains faster than tuned FACER (25.3 s), LightGBM (21.4 s)
  and CatBoost (19.4 s); at 29.2 s it is the slowest tree model in the table. Which figure is read decides the ranking.
* **The column excludes featurisation for every row, which is even-handed in form and not in effect.** Featurising the 26,853
  training guides costs 2.13 s on FACER's path and **83.5 s** on BoostMEC's, both at the per-guide rate the inference column
  measures at a batch of 10,000. So the column omits a sixth of the frozen baseline's real cost and six times BoostMEC's.
  Fitting from raw sequence the two are 15.1 s and 112.7 s -- **7.5 times apart**, where the row as printed implies **1.02**.

**One ♄ went on the BoostMEC row of Table 12**, at the start of the model cell, as entry 28 of `PAPER_EDITS.md` records. No
number in the row was changed, because no number in it is wrong: what is missing is a caption clause, and that is wording.

**The Doc, recounted from a full read.** The report tab is **36,288 characters with five ♄** (36,286 and four before this mark)
and the appendix **34,862 with two**, no 🜸 in either. Apart from the mark, both live tabs are byte-identical to the read taken
earlier today in section 126, so nothing was edited from the other side while this work ran. The appendix figure does not
reconcile with the 36,052 last recorded for it on 15 December (section 123): about 1,190 characters have left that tab since,
before this morning's read, and the reads to hand cannot say what they were. Nothing the entries rest on moved -- `paper_marks`
passes -- so this is recorded rather than chased.

**The merged tree was audited on a scratch clone** of fork `6afafea` and shared `3bef074`, the parallel session's five commits
included: **5,226 checks, 0 mismatches**. That is the confirming run section 127 said it owed, the four fixes of that section
included.

## 129. Two measures Table 12 does not carry: memory on its own instrument, and the wait before the first guide (18 December)

**Asked for after section 128's reading of Table 12: re-trace the eight arms uncapped so the memory figures can sit beside the
table's cells, and measure the cold start the table leaves out.** Both are measured; one of the two came back with a caveat
that matters more than the numbers.

**`--threads 0` pins nothing, which is what Table 12's training column does.** `cost_repeats` pins one thread for inference and
**none** for fitting, so the stored trace -- pinned to four -- was measured on a different instrument from the column it was to
be quoted beside. The flag is new; the default is still 4, and the output is tagged `_t<N>`, so the capped set stays where it is
and the two can be read against each other.

**The re-trace reproduces that column for the five tree models and not for crisprHAL 2.** On CPU-seconds, unpinned trace over
the table's own fit: **0.93, 0.97, 0.99, 0.96, 0.99** for FACER's two, LightGBM, CatBoost and BoostMEC -- agreement to 7%, and
to 1% for three of them. crisprHAL 2 comes back at **1.23 on CPU-seconds and 1.71 on wall clock** (1,777 s against the table's
1,037 s). The thread cap is not the cause: unpinning moved it only from 1,924 s to 1,777 s, because TensorFlow runs its own
thread pools and never saw `OMP_NUM_THREADS`. The cause is not established, and that is recorded rather than smoothed over:
**crisprHAL 2's traced seconds are the trace's, not Table 12's.**

**Peak memory survives the change of instrument; memory-seconds does not.** BoostMEC 1.00x, crisprHAL 2 1.04x, LightGBM 0.99x,
CatBoost 1.01x between the two instruments -- the comparison that matters is unmoved. FACER's two arms swing (1.17x and 0.84x),
which is the run-to-run spread this module's own docstring warns of, not the cap. GB-seconds moves with the wall clock, as it
must. So **peak memory can be quoted beside Table 12 and memory-seconds cannot**, except as the trace's own figure.

**On one instrument, crisprHAL 2 over the frozen baseline is 122x wall, 164x CPU-seconds, 151x GB-seconds and 1.10x peak.**
That last number is the point: **peak memory does not separate these models at all** -- every arm but one sits between 3.56 and
4.59 GB -- so a peak-memory column would say that every model fits the same laptop, which is not the accessibility claim the
Discussion makes. The one arm it does separate is BoostMEC, at **0.54 GB**. Neither run swapped (swap-outs unchanged across
both; 20 page-ins over the first and 4 over the second).

**Cold start: a fresh interpreter to the first scored guide, one thread, each model in its own process, three repetitions.**
Featurisation is deliberately outside it -- the first prediction is made on a zero row of the model's own width -- so what is
timed is the software and the file, not the pipeline that fills them.

| | import | load | first call | total |
|---|---|---|---|---|
| crisprHAL 2 | 3.779 | 0.057 | 0.132 | **4.231** |
| BoostMEC | 0.586 | **0.364** | 0.001 | **1.035** |
| FACER tuned | 0.577 | 0.018 | 0.001 | **0.689** |
| LightGBM (tuned) | 0.572 | 0.019 | 0.000 | **0.676** |
| FACER default | 0.575 | 0.002 | 0.000 | **0.665** |
| CatBoost (tuned) | 0.156 | 0.001 | 0.001 | **0.218** |

* **Importing the library is 57-89% of every total**, and BoostMEC's 0.364 s is the longest load of the six -- parsing the
  11.46 MB text model that section 128 marked. The artifact that is largest on disk is also slowest to open.
* **Starting up costs more than the scoring Table 12 prices.** At the table's batch of 100, startup is **31x** crisprHAL 2's
  scoring and **92x** the frozen baseline's; startup only equals scoring at **3,461 guides** for crisprHAL 2 and **8,367** for
  the baseline. Below those counts the column the table reports is not what a user waits for.
* **On startup the lead is 6.4x, against 18.8x on the inference column** -- so a cold-start column *narrows* the reported gap
  while making the absolute wait visible. It is worth adding for that reason, not against it.
* **No model had this measured on this machine before.** `inference_colab.csv`'s 6.0 s (Colab CPU) and 9.9 s (T4) for
  crisprHAL 2, against FACER's 1.9 and 1.4, are other machines; what crisprHAL 2 carried for this one was withdrawn the same
  day (section 132).
* LightGBM and CatBoost release no artifact for this comparison, so a model of the finalist's width and tree count stands in.
  Its saved size is reported beside the real one -- **0.84x and 1.01x** -- so the stand-in is checked rather than trusted.

**Forty-three pins in `report_checks_R6`** (306 checks, 0 mismatches), two rows in `results/RESULTS.md`, four files in the index.

## 130. The import guard was watching the wrong results tree, and a planted write proves it (18 December)

**The guard that asserts "importing a module writes nothing" was hashing a folder the modules do not write to.** `import_check.run()`
took `results = Path(config.RESULTS)` and hashed that tree before and after the import sweep. `config.RESULTS` is the main project's
`results/`, **685 files**; every module started through `run_ext.sh` writes to `EXT_OUT`, this fork's `results/`, **513 files**. The
sweep's child process is spawned with no `env=`, so it inherits `EXT_OUT` and its imports write to the fork -- while the parent hashed
the main tree. The same mistake as `cost.py`'s in section 127, in the module whose job is to catch it.

* **The check was not weak, it was vacuous, and a planted offender shows the difference.** A throwaway module under `sgrna/paper/`
  that writes two files to `OUT` at import -- one new, one overwriting a file already there, so both branches of the comparison are
  exercised -- is reported by the fixed code as `files_changed_by_import: 2`, naming both. With `OUT` set back to `config.RESULTS`,
  the pre-fix behaviour exactly, the same probe in place reports **0 changed** and an empty list. The guard would have passed while
  a module rewrote a tracked result file. The probe and its two files were deleted; the tree is back to 513.
* **Nothing in the package actually does it.** On the right tree the sweep is clean: 139 modules found, 1 excluded by name, 0 failed
  to import, **0 files changed**. No module in `EXCLUDE` had to be added. So the null stands -- but it is now a null measured by an
  instrument shown to have the range to fail.
* **The main tree was dropped rather than added to, for two reasons.** ~~Every one of the package's uses of `MAIN_RESULTS` is a read
  (`read_csv`, `glob`, `stored`); **zero** are writes, so hashing it guards nothing.~~ **Wrong, and corrected in section 131 the same
  day: `MAIN_RESULTS` is read-only, but that is not how the 19 modules that write to the main tree reach it -- they use
  `config.RESULTS` directly. Dropping it moved the blind spot instead of closing it. The sweep now hashes both trees.** And it is untracked and absent from a clone, so
  its file count made the committed receipt unreproducible -- `files_in_results: 685` was a number no one else could get. It is now
  513, which a clone reproduces. This is the convention `verify_numbers` already states in prose for the files it reads.
* The audit pins only `files_changed_by_import`, not the file count, so no stored number moved with this. `CODE_MAP.md` was
  regenerated for the module's new length.

## 131. The import guard watches both results trees, and the cost package's "all four" was three (18 December)

**Asked whether the other three `cost` modules had section 127's defect, the answer is no -- and the check found that section 127's
own claim was wrong, and that section 130's fix, made hours earlier, had moved a blind spot rather than closed it.** Both corrections
are below; neither moves a stored number.

**None of the three writes to `config.RESULTS`.** `cost_repeats.py` takes `from . import OUT as RESULTS`, `model_size.py` takes
`from . import OUT as _OUT`, and nothing anywhere in the package builds an output path from `config.RESULTS` any more -- the only
mentions left are the prose in `cost.py`'s and `__init__.py`'s headers recording the old defect. Every other `config.*` use in the
package is `INTERIM`, `EXTERNAL`, `ID_COL` or `N_FEATURES`, or `tf.config`, which is a different thing wearing the same name.

* **But `latency.py` was not taking the package's definition at all**, so section 127's "all four modules take it" was three of four.
  It took `common.OUT`, and the two agree only when `EXT_OUT` is set: `common.OUT` falls back to `config.RESULTS`, the main project's
  results/, while `cost/__init__.OUT` falls back to the fork's. Measured both ways -- with `EXT_OUT` set the two are the same folder;
  with it unset they are `.../RSI09/results` and `.../RSI-Crispr-fork/Runjia/results`. `run_ext.sh` always sets it, so nothing
  mis-landed; the fallback the file was written to fix was simply still reachable through one of its four modules. `latency.py` now
  takes `from . import OUT` at both sites, and `__init__.py` records that the "all four" was three.
* **The two `hal-*` parts are a third way of naming the folder** -- `os.path.join(a.hal, "RSI-Crispr-fork", "Runjia", "results", name)`,
  the repository layout as a literal, because those parts run in another checkout under the TensorFlow environment and without the
  package. Left as it is, documented in three lines of the module's own header; noted here because it is the one output path in the
  package that `EXT_OUT` does not move.

**Section 130's fix was half a fix.** It pointed the import sweep at `OUT` because the guard had been hashing `config.RESULTS` while
the modules wrote to the fork. The justification given -- that the main tree is read-only to the package, since every use of
`MAIN_RESULTS` is a read -- is true of that symbol and irrelevant: **19 modules build their output paths from `config.RESULTS`
directly** (`run_ablation`'s fold checkpoints and `ablation_<tag>.csv`, `tune`, `transfer`, `redescription`, `representation`,
`cui_screen`, `interp_extra`, `xgb_knobs`, `selector_audit` and others), and their headers say so in as many words: "not the `EXT_OUT`
folder that most modules use". 56 modules write to `OUT`, 20 write to `config.RESULTS` and seven write to both; a guard on either
tree alone is a guard on part of the package. (These counts were first written as 58 and 19; section 135 corrects them.)

* **Each single-tree version catches exactly half, and the halves are disjoint.** A probe module writing four files at import -- one
  new and one overwrite in each tree -- is caught **4 of 4** by the sweep as it now stands; **2 of 4** by section 130's version, which
  sees only the fork's two; **2 of 4** by the pre-130 version, which sees only the main project's two. The guard's original incident,
  `equiv_check` overwriting its own result file at import, writes to `OUT`: the version that stood for the first 28 days of this
  module's life could not have caught the event it was written for.
* **The receipt stays reproducible from a clone.** `files_in_results` still counts the fork's tree only (511, and 513 when this was
  written -- the file-name merge of section 133 removed two); the main tree's count is a property of the machine and is not stored.
  Its changes are, tagged `(main results/)` in `changed`, and `main_results_watched` records whether it was a separate folder at all
  -- false in a clone that has no main tree, where the check degenerates to one tree and says so.
* **A test artefact worth naming, because it read as a null.** Re-running the probe without resetting its files first reported 0 of 4
  for every version: the files were already on disk from the previous run with the exact bytes the probe writes, so there was nothing
  to change. The fixture has to be reset between trials, or a capacity check reports that nothing has capacity.

Nothing in the package writes to either tree at import: 139 modules, 1 excluded, 0 failed, **0 changed** across both. No module had to
be added to `EXCLUDE`. Audit **5,290 checks, 0 mismatches**, against the commit that carries this section, on a tree nothing else
was writing to. The 5,287 first recorded here was the run *before* the change; the run taken straight after it returned 5,285,
because a concurrent session was deleting two pins of its own while it ran, and that run certified neither of us. This section adds
no check of its own -- the `22.4` family stands at eight before and after -- so the net three are that session's (sections 132 to 134).

## 132. The unreproduced crisprHAL 2 latencies are deleted, and Table 12 carries cold start (18 December)

**Instruction: remove the latency figures that cannot be reproduced -- "if it can't be reproduced it's not real" -- leave CPU-seconds
out of Table 12 because it does not work for crisprHAL 2, add cold start, and let the result subsume the existing table.**

**What was deleted, and why all of it rather than the one figure.** `latency.HAL_INFERENCE` was a block of four numbers typed into
the code from a 24 November session under the other interpreter: a cold start and crisprHAL 2's scoring latency at batches of 1,
100 and 10,000. Section 129 found the cold start unreproduced. Each of the other three was checked against the same model
measured on this machine by `cost_repeats inference` before anything was deleted, and **none of them reproduces either** -- two
of the three too fast and one too slow, so a different instrument rather than a busier machine. The figures themselves are not
restated here, on instruction: what cannot be reproduced is not a result, and a withdrawn number left in a document is one a
later reader can quote. What they were is in the history of `sgrna/cost/latency.py`. Gone with the
block: the rows it injected into `results/inference_cost.csv` (regenerated by re-running its writer, so no result file was edited
by hand -- the file is now FACER's three rows and the dead `cold_start_s` column is dropped), the comment block that documented
it, and the audit pin that divided a measured FACER throughput by the typed crisprHAL one. **`inference_cost.csv` now has no
reader**; `inference_colab.csv`, whose cold starts (6.0 s CPU, 9.9 s T4, against FACER's 1.9 and 1.4) were measured rather than
typed, is untouched.

**One claim died with it and nothing replaces it.** PROGRESS_REPORT quoted "about 1,700x on throughput across ten laptop cores".
That ratio was a measured FACER figure over the typed crisprHAL one, so it goes; **crisprHAL 2's scoring has only ever been timed
on this machine at one thread**, so there is no unpinned figure to put in its place, and the sentence now says so instead of
quoting a number.

**Table 12 gained a fourth column, `Cold start (s)`**, and the existing three are unchanged -- the table subsumes what it was.
CPU-seconds was left out as instructed. One note on that: the 1.23x disagreement of section 129 is between the *trace* and the
table for crisprHAL 2; the table's own CPU-seconds, from `cost_repeats_fit.csv`, exist for all six models and are the figures that
would have made the training column machine-independent (crisprHAL 2 is 123x the baseline on them against 80x on wall clock, so
dropping them keeps the weaker version of the paper's own claim). The instruction stands; this records what it costs.

**The two pre-filter rows repeat their parent's cell**, as that table's inference column already does for them. Justified, not
assumed: the artifact those rows would load is 0.002 MB and 0.140 MB larger, and at the load rate the two FACER models measure
between them (**1.586 ms per MB**) that is 0.003 ms and 0.222 ms -- inside the third decimal either way.

**A second ♄ went under the table**, on the sentence that states the instrument: it now describes two of four measured columns.
Entry 29 of `PAPER_EDITS.md` says what the clause has to cover -- above all that featurisation is outside the new column, so its
seconds and the inference column's milliseconds must not be added. **The Doc carries eight ♄ and no 🜸** (report tab 36,353
characters, appendix 34,862), and no number in the table was changed.

**Five pins in `report_checks_R6` replace the two deleted** (309 checks, 0 mismatches).

## 133. What the results folder can and cannot be consolidated into (18 December)

**Asked for: consolidate `results/` if possible. Measured first, and the folder is already non-redundant in the only sense that
matters.** Two scans over all 444 tracked CSVs, as they stood before the merge below: **no file's bytes duplicate another's** (the audit has asserted that for some time)
and **no file's rows are a subset of another file's with the same header** -- 0 of 444. So nothing can be consolidated by deleting
data; every file carries rows no other file carries. The index also names a writer and a role for all 509 files, so there is no
dead file to drop either: 260 cited, 121 audited, 104 receipts, 23 figures, 1 document, 23.9 MB in all.

**What redundancy there is, is structural: 158 files in 49 groups share a header with another file.** Those groups fall into four
kinds, and only one of them is a candidate.

* **Resume checkpoints, 29 files** -- `draw, seed, fold, k, rho` (15 files: the `tune_*` and `mix_*` stages) and
  `experiment, seed, fold, r2, ...` (14: the `folds_*` files). A search or a cross-validation **resumes from the file named after
  its tag**; merging them into one table keyed by a column would mean a resuming run rewrites a file other runs are reading.
  Not consolidatable, and the name is load-bearing rather than decorative.
* **Per-tag stores, 6 files** -- `interp_hal_cache/hal_*_fit.csv`, one row each, with the arm already in a `tag` column, which
  looks like the clearest merge in the folder until the folder's layout is read: each sits beside the `hal_<tag>.npz` attribution
  file it is the fit receipt for. Merging the receipts while the readings stay per-tag makes that folder less uniform, not more.
* **One engine, one file per design, about 40 files** -- the `ablation_*` summaries, `crisprhal_wide_window_*`, the four strand
  within-gene pairs, `tune_*_confirm`, `human_shape_ablation*`. These *could* each become one table with a design column, and in
  the strand and ablation families the discriminator is already a column (`screen`, `experiment`). What stops it is not the shape
  but the price: each file is the output of its own run, so a merged file is only trustworthy if the runs are repeated, and these
  are CV sweeps and crisprHAL 2 fits. The merge would cost hours of compute to verify and saves directory entries.
* **A suffix that should have been a column, 4 files** -- and this one was mine, made this morning. Fixed below.

**`cost --what models` wrote `cost_trace_models_t0.csv` and `cost_trace_summary_models_t0.csv` beside the untagged pair, because
section 129 added a thread setting by tagging the file name.** The thread count is a property of a row, not of a file: both
instruments now live in one table with a `threads` column, merged on `(config, threads)`, and the four files are two. The figure
keeps a `_t<N>` suffix, because a figure can only show one instrument at a time. Migration moved the rows unchanged -- 26,446
capped and 24,906 unpinned samples, 8 configurations x 2 settings -- and the three readers now select: `figures.fig_memory` and
`paper_numbers`' fig9 pins take `threads == 4`, which is what they always read, and `report_checks_R6` takes both. **Every number
is unmoved**: fig9's pins stand at 1,585 checks and R6's at 309, 0 mismatches each, the same values as before the merge.

**Net: 509 files to 507.** The honest answer to the question is that this folder was consolidated when the modules were (sections
23, 33, 47 and 115) and what is left is one file per question with its tag in its name, which is the layout the resume logic and the
`rederived/` checks both depend on. The one real redundancy was four hours old and is gone.

## 134. Figure 9 is redrawn on the instrument the table is measured on (18 December)

**Instruction: switch fig9 to the unpinned rows, and update the paper accordingly.** The figure was drawn from the four-thread
rows because that is how the trace was first run (section 127), and section 129 then established that Table 12's training column
pins nothing: the instrument the figure used was not the instrument the table it sits beside is measured on. One word in the
query moves it, now that the thread setting is a column (section 133).

**What the switch buys is agreement.** On the unpinned rows the five tree models reproduce Table 12's own training column to 7%
on CPU-seconds, so their bars are the table's seconds and not a second opinion. crisprHAL 2 does not (1.23x on CPU-seconds,
1.71x on wall clock, cause not established), so its bar is the figure's own number; both are pinned in `report_checks_R6` and
the docstring says which is which rather than leaving a reader to assume the panel is uniform.

**Every pinned number moved, and none of them moved much.**

| fig9 | four threads | unpinned |
|---|---|---|
| crisprHAL 2, wall clock | 1,924 s | **1,777 s** |
| the frozen baseline | 15.6 s | **14.5 s** |
| crisprHAL 2, GB-seconds | 7,428 | **7,359** |
| the frozen baseline | 48.2 | **48.6** |
| ratio in memory-seconds | 154x | **151x** |
| ratio in wall clock | 124x | **122x** |
| crisprHAL 2's peak over BoostMEC's | 8.2x | **8.5x** |

The figure's two claims are untouched by the change, which is the useful part: **BoostMEC still holds the least memory of the
eight and is still not the quickest** (the pre-filtered baseline is, at 6.85 s), so memory-seconds still ranks the models
differently from either scalar in the table, and that is what panel (b) exists to show. Eleven pins re-pinned, 1,585 checks and
0 mismatches. The four-thread rows stay in the file and keep their row in `RESULTS.md`: they are the only comparison in which
every arm got the same share of the machine, which is worth keeping even though it is not the table's instrument.

**Nothing in the paper changes, because the paper has never carried this figure.** Searched: the report tab and the appendix
carry Figures 1 to 4, and the strings `GB-second`, `memory-second`, `resident memory`, `peak memory`, `RAM` and `footprint`
occur **zero** times in either. Table 12 prices training in seconds and storage in MB and says nothing about memory at all, so
there is no sentence to correct and no caption to mark. If the figure is to go into the paper that is a new figure and a new
caption, which is the authors' text to write.

**One side effect, measured and not committed.** `figures.py` draws every figure it defines, so redrawing fig9 rewrote all
eleven. The other ten came out byte-different but not drawing-different: the manifest's inches and dpi are unchanged, and what
moved is the saved bounding box -- `figA1_composition.png` 1893x1269 px to 1886x1273, `fig_hook.png` 3938x1624 to 3912x1634,
under 1% on each edge, with the ink fraction steady at 3.03% to 2.97% and 4.29% to 4.24%. That is a text-extent difference in
the drawing environment between whenever those were last written and now, not a change of content; fig9's own redraw moves
16% of its pixels and its ink from 6.85% to 6.45%, which is what a real change looks like next to it. The ten were restored to
their committed bytes, so this commit carries only the figure that was asked for. Whether the stored figures should all be
rewritten in one pass, so that the folder comes from one environment, is a separate question and not one this instruction
settles.

## 135. The 20 main-tree writers' headers hold, and two counts of mine did not (19 December)

Section 130 found this module's guard watching the wrong results tree and section 131 found the same mistake inside the cost
package's own header. The question this section answers is whether the rest of the package has it: of the modules that write to
the main project's `results/`, does any header name an output folder the code does not use?

**It does not, with one exception.** All 20 name the main tree in their `Writes:` line and mean it -- "in `config.RESULTS` (the
project root's results/ folder, not `EXT_OUT`)", "which `run_ext.sh` does not redirect", "not the fork's Runjia/results". Checked
file by file, no header names an output the code does not write and none omits one it does. Two of them state the package's rule
outright rather than leaving it implicit: `controls/diagnose` and `controls/family_a_controls` both end with "Unmarked `results/`
is EXT_OUT (the fork's Runjia/results)". Four headers that read as wrong survived checking: `compare/crisprhal_runs` does write
`preds_crisprhal_tuned_fold<fold>.csv` (line 441, in a call spread over two lines), `compare/vs_crisprhal` writes both
`final_eval_espcas9.csv` and `preds_final_wt_crisprhal.csv` where it says, and `compare/transfer` documents `transfer_model.csv`
and `hybrid.csv` under Provides, both correctly as the main tree.

* **The exception is `interpret/representation`, and it is section 127's defect exactly.** Its `Writes:` line scopes a
  parenthetical to "these four" -- `representation.csv`, `representation_depth.csv`, `representation_residual.csv`,
  `representation_headroom.csv`, which do go to `config.RESULTS` -- and then ends the second list of six with "in
  `config.RESULTS`". The code writes all six to `OUT_DIR`, which is `from ..common import OUT as OUT_DIR`: the fork's. The disk
  says when it stopped being true. Five of the six exist in both trees, byte-identical, the main copies dated through October and
  the fork copies all stamped 8 November 22:10 -- one bulk copy, made when the writes moved. The line was correct when it was
  written and nobody came back to it. The six are now marked as `EXT_OUT`, in the form `diagnose` uses.

* **Two counts of mine were wrong, and were committed and mirrored before this check found them.** Section 131 and this module's
  own header both said "58 modules take `OUT`, 19 take `config.RESULTS`". Neither number survived.
  - **58** came from `grep -rln "import OUT"`, which cannot see `from ..common import INTERIM, OUT` -- twelve modules where `OUT`
    is not the first name on the line. 70 import it.
  - **19** came from an AST scan of direct write calls, which cannot see a path handed to a helper. `harness/evaluate` writes
    `model_comparison.csv` and `interpretability.csv` to the main tree through `_append(df, path)`, so it is the twentieth.
  - Worse than either: the two numbers were not the same kind of thing. 58 counted modules that *import* `OUT` while 19 counted
    modules that *write*. Of the 70 importers, 56 write to `OUT` and 14 only read from it. The counts now read 56 writing to
    `OUT`, 20 to `config.RESULTS` and seven to both, and they say that they count writers.

* **The scan that settles it, and the one that did not.** A write count has to follow a helper to the parameter position it
  writes, so that `_append(df, path)` counts as a write to `path`; collecting `.to_csv` calls alone undercounts. An intermediate
  version over-counted instead: by treating the receiver of a chained call as a write target it reported `controls/diagnose` and
  `controls/family_a_controls` as main-tree writers, on the strength of a `pd.read_csv(config.RESULTS / ...)` feeding a fork-tree
  `.to_csv`. Both are reads. Three scans disagreed before the numbers held still, which is the argument for writing the check
  into the audit rather than running it again by hand.

* **Nothing guards a header's output folder.** `static_scan` checks that a module's docstring names every command-line flag,
  every environment variable it reads and its run line, and the audit enforces that. It does not check the folder the header says
  it writes to, which is why all three stale ones -- `cost.py` in section 127, this module in 130, `representation` here -- were
  found by hand.

* **The naming that caused it is still in place.** Nine modules bind a module-level `OUT` to `config.RESULTS`, in a package where
  `OUT` means the fork's results/: `curated_ablation`, `data_ablation`, `replicate_weight`, `cui_screen`, `sample_complexity`,
  `selector_audit`, `cohort_groups`, `representation`, `xgb_knobs`. `compare/sample_complexity` is the inverted case, importing
  the fork's folder as `EXT_OUT` while calling the main tree `OUT`. This is the same reading that let `latency.py` take
  `common.OUT` for the cost package's own (section 131), and renaming them is a separate change from this one.

Audit: 5,290 checks, 0 mismatches, the total unchanged -- this section adds no check, and the counts it corrects sit in
prose that nothing pins. That is the gap the section is about.

## 136. A header's results/ folder is audited now, and the part of it that cannot be (19 December)

Section 135 ended on the gap: `static_scan` enforces that a header names every flag, environment variable and run line, and
nothing enforced that it names the folder its writes go to, which is why all three stale ones were found by hand. This closes as
much of that as can be closed exactly. `static_scan` gains a fifth key, `mislabelled`, and the audit a ninth check under 22.4.

**What it checks, all of it exactly.** A module that writes under `config.RESULTS` whose docstring never names the main tree at
all; a literal file name it writes there that the docstring does not carry; and a module writing to *both* folders whose
docstring does not say which folder an unmarked `results/` means. Write targets are read from the syntax, and the scan follows a
helper to the argument it writes, so `_append(df, path)` counts as a write to `path` -- without that step `harness/evaluate`
reads as writing nothing to the main tree, which is exactly how section 135's count came to be one short.

* **Capacity, measured on a copy of the package rather than argued.** A `config.RESULTS` write planted in `compare/topend`, whose
  header says nothing about the main tree, raises three findings (all three checks fire at once, which is right: it writes there
  undeclared, the file is unnamed, and the module now writes to both). Renaming a main-tree output in `interp_extra`'s code so the
  header no longer carries the name raises one. Adding the default sentence to one of the seven takes the count from 7 to 6.
* **The first capacity test proved nothing, and looked like it had.** It mutated the header rather than the code, and the
  replacement matched no occurrence -- the file name is carried twice in that header, once followed by a comma and once by a full
  stop, and the pattern had the comma. The scan stayed silent and was right to: the header still named the file. A capacity test
  that fails to mutate is indistinguishable from a rule that works, so the mutation has to be confirmed to have landed, not
  assumed. The same discipline as the four-file probe of section 131, where identical bytes over existing files reported 0 of 4.
* **What is not checked, and why not.** Which of a header's named files goes to which folder -- the defect `representation`
  actually had -- is prose, and three ways of parsing it each failed differently. Nearest marker: 0 findings, and no capacity,
  since it missed the one header that prompted the work. A window from each file name to the next: one false positive, in
  `vs_crisprhal`, where the window ran past the end of the fork list into the phrase introducing the main-tree one. Treating a
  trailing phrase as closing the list before it: 43 false positives, because "the fold checkpoints named above
  (`config.RESULTS`)" scopes one item in `diagnose` and a whole list in `representation` as it stood. The same English scopes
  differently in two headers of the same package and no rule separates them without reading them. The third check is the
  mitigation and not a substitute: a module writing to both folders must state its default, which is the one thing the stale
  header did not do.
* **Seven headers gained the sentence**, the mixed writers: `curated_ablation`, `crisprhal_runs`, `cui_screen`,
  `sample_complexity`, `transfer`, `vs_crisprhal` and `representation`. `controls/diagnose` and `controls/family_a_controls`
  already carried it, which is where the wording comes from; neither writes to both folders, so neither is required to.
* **It costs nothing.** All five scans together run in 2.3 s on this machine, so the audit's 85 minutes are unchanged.

Audit: 5,291 checks, 0 mismatches, one more than section 135's 5,290 -- the ninth check under 22.4, which is this scan.
It is the first of the five whose count the audit has ever been able to move, since the other four were already at zero
when they were written.

## 137. `OUT` means the fork's results/ in every module now (19 December)

Section 135 left this as the hazard behind the three stale headers rather than a defect of its own: nine modules bound a
module-level `OUT` to `config.RESULTS`, in a package where `OUT` is the fork's results/ everywhere else. Nothing mis-landed
because of it -- each of the nine wrote where its header said -- but it is the reading that let `latency.py` take `common.OUT`
for the cost package's own (section 131), and it is the reason a scan had to be written to check headers that a consistent name
would have kept honest. The nine now call it `MAIN_OUT`: `curated_ablation`, `data_ablation`, `replicate_weight`, `cui_screen`,
`sample_complexity`, `selector_audit`, `cohort_groups`, `representation`, `xgb_knobs`.

* **Renamed with a tokenizer, not a regex.** Only NAME tokens move, so nothing inside a string is touched, and the lines of
  import statements are skipped by line number from the syntax tree. That exclusion is not cosmetic: in four of the nine the
  bare `OUT` on the import line is the name being taken *from* `common` under an alias -- `OUT as OUT_PF`, `as RESULTS_OUT`,
  `as EXT_OUT`, `as OUT_DIR` -- and renaming it would have imported a name that does not exist. Two comments in
  `curated_ablation` named the old constants and were corrected by hand, which the tokenizer cannot do.
* **The aliases are left as they are.** `OUT_PF`, `RESULTS_OUT`, `EXT_OUT` and `OUT_DIR` all point at the fork and none of them
  misleads; `EXT_OUT` names the environment variable, which is the clearest of the four. The ambiguity was never that the fork's
  folder has several local names, it was that bare `OUT` meant the other folder.
* **The rename is module-local by construction, not by inspection.** No module imports any of these names from another (the
  cross-module imports of these nine are all functions), there is no `import *` anywhere in the package, and no `getattr` reads
  the name dynamically.
* **What shows it is complete is the audit, not a reading of the diff.** 49 insertions against 49 deletions, and `CODE_MAP.md`
  and `results/INDEX.md` regenerate to identical bytes, so no line moved and no module changed length. All 139 modules import.
  And the first of the five static scans is the one that settles it: after the rename `OUT` is bound nowhere in any of the nine
  -- five never imported it and four import it only under an alias -- so a single missed reference would be read as a name
  bound in no enclosing scope and would fail the audit. It reports zero.
* **Behaviour is unchanged by construction rather than by re-running.** Every renamed token is a reference to the same object
  built from the same `config.RESULTS` path, so the files written and their contents cannot move; `./run_audit.sh --reproduce`,
  which re-runs the resumable modules, was not used, and would be the way to test that claim rather than argue it.

Audit: 5,291 checks, 0 mismatches, unchanged -- a rename adds no check. The one that matters here is the first static
scan, names bound in no enclosing scope, at 0: that is the check a missed reference would have failed.

## 138. `--reproduce` can check the main project's results/ now, and one case had been failing (19 December)

Section 137 said `./run_audit.sh --reproduce` "is what would test that rather than argue it", about the claim that renaming
`OUT` to `MAIN_OUT` moved no bytes. Running it is how this section starts, and the first thing it established is that the
sentence was too generous: of the nine renamed modules, three have cases at all -- seven of them, all passing byte for byte --
and not one case in the file could ever have tested a main-tree write.

**The reason was the harness, not the modules.** `run_case` copied and compared only the fork's `results/`. `project=True` built
a scratch copy of the whole project root and pointed `RSI09_ROOT` at it, so a missing fold checkpoint could only refit into the
copy, but nothing ever looked at that tree afterwards. A module writing under `config.RESULTS` therefore put its output where
the checker did not look, and declaring that file under `writes` would have failed as "not rewritten" on a perfectly correct
run. All 55 cases wrote files to the fork, which reads as a fact about the modules and was a fact about the checker.

* **`writes_main` asks the same two questions of the other tree**: was each declared file rewritten, and does it match the
  tracked one, byte for byte or within `rtol`. Differences are reported tagged `(main results/)`, the tag `import_check` uses
  for the same distinction. A case that declares `writes_main` without `project=True` fails *before anything runs*: that pair
  would send the module's writes into the tracked tree, which is the one mistake here that could do real damage.
* **`cohort-groups` is the first main-tree case**, and passes in 1 s. It is also the only one of the six uncovered renamed
  modules that could become a case: `data_ablation`, `replicate_weight`, `sample_complexity`, `selector_audit` and `xgb_knobs`
  have between 2 and 8 model-fit sites each and cannot reproduce bytes, which is the rule `CASES` already states.
* **Capacity measured against code, not against silence.** Changing `index=False` to `index=True` in `cohort_groups` fails the
  case with "differs from the tracked file: (main results/) cohort_groups.csv"; the mutation was then reverted and `git status`
  confirmed it. A case declaring `writes_main` with no `project=True` returns `(False, ...)` having run nothing.
* **Only the declared files are compared in that tree.** The rest of it is not swept, because `project=True` cases legitimately
  refit fold checkpoints into their copy, and a whole-tree comparison would fail on the behaviour `project=True` exists to
  allow. That is a choice with a reason, not a measurement, and the header says so.
* **A failing case this surfaced, which nothing in this work caused.** `vs-crisprhal-gene-assemble` fails identically with the
  committed `run_case`, so it predates the extension. Its output differs from the tracked file only in how a float is printed:
  `0.0104873928368438` against `0.010487392836843848`, the same double to 16 digits and to 17, every value and every row
  agreeing. The tracked file was last written by 42bce60, which regenerated the keyed result families, and
  `gene_grouped_facer.csv` carries the same shortened style; the case has been red since, unnoticed because `--reproduce` is not
  part of `./run_audit.sh`. It now takes `rtol=1e-9`, which is what the harness documents `rtol` for. No result moved: what
  changed is that the case no longer asks a question about CSV serialisation.
* **A hazard this does not close.** A case that is not `project=True` runs with the real `RSI09_ROOT`, so a module that writes
  under `config.RESULTS` without its case saying so would write into the tracked tree, and the new guard only catches a
  *declared* `writes_main`. Measured over the full run: no file under the main project's `results/` was modified, so no case
  does this today. Making that a guarantee rather than an observation would mean giving every case a scratch project root, or
  comparing the tracked main tree before and after each case.

* **Auditing the clone needed a path worked around first, which is a defect of the same family.** `verify_numbers` line 339
  reads `OUT.parents[2] / "results" / "sample_complexity.csv"`, reaching the main project's results by counting directories
  upward from this fork's layout. `parents[2]` is `RSI09` in the real checkout and the scratch folder in a clone, so the audit
  died there on a `FileNotFoundError` for a path in neither tree. It is the only `OUT.parents[` in the package and the fourth
  way of naming that folder, after `config.RESULTS`, `common.MAIN_RESULTS` and `latency.py`'s hardcoded
  `RSI-Crispr-fork/Runjia/results` (section 131). `config.RESULTS` is the one-token replacement, and it would make auditing a
  clone work instead of needing a symlink; it is not made here -- section 141 makes it -- because changing `verify_numbers`
  needs an audit to land and
  an audit was the thing being obtained. The clone was given a `results` symlink to the main project's folder instead, which
  the audit only reads -- no file under it was modified during the run. `run_ext.sh` cannot launch from a clone either, since
  it derives `RSI09_ROOT` from the same layout, so the three variables were set by hand.

Reproduce: 56 of 56, on a clone of f8ad177 -- the commit that added the case -- with nothing else writing to it. `cohort-groups` and
`vs-crisprhal-gene-assemble` pass, and so does `human-shape-twin`, which is what settles the paragraph above: in the shared
tree it failed on `INDEX.md` in one run and on `RESULTS.md` in the next, both documents another session was editing inside
`results/` -- `RESULTS.md` was written two minutes into the second run and stood modified in git when it ended -- and
`human_shape` can write neither, writing only its own CSVs and two JSON files under data/interim. On a quiet tree it passes.
The header now says this module needs the tree to itself, as the audit does.
Audit: 5,291 checks, 0 mismatches, against f8ad177 on that clone, with all five static scans at zero. The total is
unchanged from section 137 because nothing here adds a check.

## 139. Everything off the three-seed standard, found and sorted into two kinds (19 December)

**Instruction: run crisprHAL 2's two missing seeds on Colab through GitHub, and fix anything else off the standard protocol.**
Section 72 put the four exception *tables* on three seeds on 7 December. This is the same question asked of every result file
rather than of the tables: 97 of the 507 carry a seed column, **41 of them hold fewer than three seeds**, and the useful
distinction turned out not to be the count.

**Most of the 41 are single-seed by design, not by omission.** The `tune_*` and `mix_*` stages (15 files) and the `folds_*`
checkpoints are search and resume state -- a search may explore on one partition, and its *confirmation* is what runs three
seeds (`tune_*_confirm.csv`, with a per-seed column). The six `interp_hal_cache/hal_*_fit.csv` carry seeds 101, 102, 120, 121,
130, 131 because they are three *pairs*, not three repeats. What is left is claims, and claims split in two.

**Kind one, a protocol a reader is told about.** The width curve says "*Limit:* one seed per fold" where it is stated and again
in Appendix A; the CNN table names "seed 41" in the sentence above it; `selector_control` says "one seed" in the clause that
cites it; the fork-against-team comparison says **one seed** and that it cannot be settled here; and Tables 2 and 9 keep the
random-row partition of the matrix's own paper, which section 72 settled. These are declared, so they are the reader's to
discount, and the only one worth money is the width curve: 20 fits a seed at 11.9 min on a T4 is **4.0 h a seed**, 8 h for the
two missing, which is three Colab sessions and the author's call rather than mine.

**Kind two, a protocol nobody is told about. Two, and both are now closed.**

* **crisprHAL 2's sample-complexity curve.** FACER's side has seeds 41 and 42; crisprHAL 2's has seed 41 alone, and no sentence
  says so. It is also the arm a data-efficiency figure would be drawn from, so the omission would have been published. The run
  is `colab/crisprhal_sample_complexity_3seeds.py` (commit aa48ea1): seeds 42 and 43, fetched from GitHub with no upload step,
  the control first, resumable from its own printed lines.
* **Ten model classes on the curated cohort, which the report called eight, cited at one seed, while the three-seed
  measurement already existed.** `curated_models.csv` holds ten rows spanning 0.1076 at seed 41. `curated_models_protocol.csv`
  holds **the same ten models on three seeds** -- and `paper_marks.py` and `verify_numbers.py` were already reading it, so the
  Doc's numbers were checked against three seeds while the report's were not. The two agree: span **0.1070** against 0.1076,
  and **no model moves by more than 0.0014**. Moved to the three-seed file: the span in R1, R3 and R7, and the additivity
  paragraph's cells -- the GAM **0.6934** (was 0.6920), additive boosting **0.6886** (0.6885), the champion **0.7083**
  (0.7084), ridge **0.6478** (0.6473), the shares **97.9%** and 97.2%, the gap ridge leaves **0.0605** (0.0611), of which
  curvature closes **75%** (73%), and the GAM's distance from the champion **0.0149**, which is two fold sd rather than "about
  two". The count was wrong in `PROGRESS_REPORT.md`, in `RESULTS.md` and in R1's own label.

**What did not move, and why that is the point.** R6's wall-clock ratios and R7's comparison against crisprHAL 2 keep
`curated_models.csv`: their other side is crisprHAL 2 at seed 41 and that file's own fitting seconds, so putting one side on
three seeds would unmatch the pair -- the same error as drawing a figure on an instrument its table was not measured on
(section 134). R7 had been inheriting the file through a variable bound 450 lines earlier, which is how the switch reached it
by accident; it now reads the file it means by name. 255 checks in R3, 172 in R1, 427 in R7, 309 in R6, 0 mismatches.

## 140. One claim in the paper no longer followed from the data, and it was not the one that was reported (19 December)

**Reported from the teammate's side: the appendix gives CatBoost's inference at 0.06x the tuned model's cost while Table 12
gives 0.0763 / 0.0885 = 0.86x.** The appendix says **0.86x**. The sentence reads "CatBoost fits in 0.77x, scores a guide in
0.86x and stores in 0.14x the shipped model's cost", it occurs once in the live Doc and in no other tab, and all three figures
reproduce: 19.4 / 25.3 = 0.767, 0.0763 / 0.0885 = 0.862, 1.445 / 10.229 = 0.141. **0.06x is the sentence's own history, not its
present.** It was the model-only timer's ratio, corrected on 13 December, and `paper_marks.py` has pinned it ever since at
0.057 under entry 22 with the note "kept as the figure the sentence must not drift back to", beside a pin on how far the two
harnesses disagree: **15.3x**. So the report is of a sentence that was already fixed, and the guard against it returning is
already in the audit.

**Asked of the whole paper instead, one claim is stale, and it is in the Conclusion.** Every ratio, percentage and superlative
in both live tabs was pulled out and checked against the files.

* **"81 times faster model fitting" is 80.** The ratio of medians is **80.23**, of means **80.05**, and Table 12's own printed
  cells give **80.41**. 81 needs the untuned model's fit at **12.81 s**; its ten repeats run 12.33 to 13.34, median **12.93**,
  mean **12.90**. An earlier draft of Table 12 printed 12.8 (1037.3 / 12.8 = 81.0) and the cell was corrected to 12.9 without
  the sentence following it. Marked, entry 65, suggested wording "80 times" -- one digit, nothing else in the sentence.
* **The other two figures in that sentence are right**: 19x end to end (**19.02**, from `e2e_crisprhal.csv`'s 1.3648 ms a guide
  over `e2e_facer.csv`'s 0.0718 at a batch of 100; 18.84 from the repeats file, both printing as 19) and 93% less storage
  (**92.92%**, 682,427 bytes against 9,633,304).
* **Nothing else moved.** The appendix's whole cost block reproduces -- 0.629 / 0.0726 / 0.0795, 0.716 / 0.0885 / 0.0935, 2.94 /
  3.07 / 3.11, 15.4 / 1.37 / 1.22 at batches of 1, 100 and 10,000, and the ratios 24.5x, 18.8x, 15.4x and 42.3x. Table 11's six
  rows and their sds are exact (0.7074 +- 0.0088, 0.7236 +- 0.0079, 0.6933 +- 0.0114). "Across all 15 validation folds" is
  literally true: **15 of 15** in all four comparisons, the narrowest margin being the untuned model's +0.0033 over crisprHAL 2.
  Table 10's +0.045 and +0.080 are +0.0454 and +0.0795.

**The recount this needed.** The mark went in by a scoped `replaceAllText`, because the sentence occurs in Draft 2 as well and
that tab is not the paper. Read back afterwards, the live tabs carry **nine ♄ and no 🜸**: seven in the report tab, now
**36,612** characters, and two in the appendix at **34,856**. The teammate had edited the report tab between the 18 December
read and this one, from 36,353 characters to **36,610**, so the counts in `PAPER_EDITS.md` are not the previous ones plus a
marker and the file says so.

**Why it survived.** The sentence was pinned nowhere: `paper_marks.py` checked its storage percentage against *Draft 2's* copy
of the Conclusion, and no module read the fitting ratio at all. A claim derived from a cell does not move when the cell is
corrected, and nothing was watching this one. All three figures are pinned now, against the live sentence rather than a draft,
with the figure 81 would require (12.81 s) pinned beside the median that refutes it. 361 checks in `paper_marks`, 0 mismatches.

## 141. The audit's own way of naming the main results folder (19 December)

Section 138 recorded this and left it, because an audit was the thing being obtained and the defect sat in the module that
performs the audit. With that audit in hand it is safe to make, and it is two lines.

`verify_numbers` line 339 read `OUT.parents[2] / "results" / "sample_complexity.csv"`, reaching the main project's results by
counting directories upward from this fork's layout. In the real checkout `parents[2]` is `RSI09` and the expression is
right; from a clone it is the clone's grandparent, so the audit died on a `FileNotFoundError` for a path in neither tree.
That is why section 138's clone needed a `results` symlink beside it.

* **`MAIN_RESULTS`, not `config.RESULTS`.** Section 138 named `config.RESULTS` as the replacement, which would work under
  `run_ext.sh` and nowhere else. `common._main_results()` exists because two layouts do: it returns `config.ROOT / "results"`
  under `RSI09_ROOT` and `config.ROOT.parent / "results"` in the original checkout, and it chooses between them by probing for
  `sample_complexity.csv` or `preds_crisprhal_*`. The file this line reads is the file that probe is defined by, so
  `MAIN_RESULTS` is the accessor the package already had for exactly this read.
* **The fix cannot move a number, which is provable rather than hoped.** In this checkout `OUT.parents[2] / "results"`,
  `config.RESULTS` and `MAIN_RESULTS` all resolve to the same folder, so no check has a different value to compute. What
  changes is only the behaviour outside this checkout.
* **Capacity, against the environment that crashed.** In the clone with its symlink removed the old expression gives
  `.../scratchpad/results/sample_complexity.csv` and `exists: False`; the new one gives the real file and reads 75 rows. The
  full audit then ran there with no symlink at all, and the five `n=... crisprHAL stored` checks this line feeds are `ok`,
  which is what shows the line was exercised rather than skipped -- a run that never reached it would prove nothing.
* **Scope.** Two dozen `parents[N]` expressions remain and nearly all locate the package's own folder from `__file__`, which
  is stable. Three others build a results path from the layout: `common.py` line 49 is the documented probe with an existence
  test, and `latency.py` line 495 and `hal_readout.py` line 57 build `RSI-Crispr-fork/Runjia/results` under an explicit
  `--hal ROOT` argument, a stated convention rather than a silent guess (section 131). Line 339 was the only place rebuilding
  the main project's results without honouring `RSI09_ROOT`, and no `OUT.parents[` is left in the package.

Audit: 5,300 checks, 0 mismatches, on a clone of 876ab2b carrying this change, with no symlink. The nine above section 138's
5,291 come from two commits of the parallel session, not from here: this change adds no check, `verify_numbers` keeps its line
count so `CODE_MAP.md` and `results/INDEX.md` do not move, and no `--reproduce` case runs `verify_numbers`.

## 142. Every number in the paper tested against the files it comes from, and Table 4 does not reconcile (19 December)

**Instruction: the claims and analyses in the paper rest on the tables, directly or indirectly -- do they all hold?** Section
140 checked the ratios and superlatives. This is the complete test: every numeric token in both live tabs, against every stored
result file, every pin in `sgrna/paper/` and the project's own documents.

**379 numbers, and six do not resolve.** 178 in the report tab, 201 in the appendix. Four of the six are not measurements:
`10.1145`, `2017.12` and `2939672.2939785` are DOIs, and `500,200` is the column name `w{500,2000}` read by a rule that looks
for thousands separators. That leaves two.

* **87.67, Table 4's retained percentage at 1 bp**, and with it the whole gain and retained columns. Traced below.
* **12,222, the appendix's count of curated protospacers found once on hg38.** It is internally consistent -- 12,222 unique +
  893 at multiple sites + 23 missing = 13,138, the human matrix's distinct guides, which is pinned elsewhere -- but the
  breakdown is in no stored file and no module, so nothing here can confirm or refute it. Recorded, not marked: an unaudited
  count is not a wrong one.

**Table 4's \u03c1 column is right and its other two columns are not (entry 66).** `flank_reach_retention.csv` measures each offset
against **its own baseline on the same folds** -- the column is `aligned_gain_same_folds`, and the baseline it implies is
**0.54663**. Table 4 subtracts **0.5461**, Table 3's baseline, from a different experiment. The gains the file actually
holds, window method, are **0.14090** at 1 bp, **0.12840** at 10, **0.10667** at 100, **0.05009** at 1 kb, 0.00008 at 10 kb,
**0.00013** at 100 kb and **-0.00121** at 1 Mb. The gap, **0.00053**, is added to
every row: the table reads 87.67 / 79.92 / 66.45 / 31.36 where the file gives **87.64 / 79.86 / 66.35 / 31.16**, and at the
far end 0.34 / 0.38 / -0.46 against **0.05 / 0.08 / -0.75**, so the residue the table shows at 10 kb is **6.7 times** what was
measured. The \u03c1 column reproduces the file to **0.00004** on every row, which is what identifies the defect as the subtraction
rather than the measurement. The paragraph under the table survives it -- "practically none retained at 10 kb or beyond" is
true at either figure -- and so do the four rounded percentages the Results text quotes (88, 80, 66, 31), which both baselines
give. Pinned against the file, eleven checks.

**Everything else holds, including the parts that could easily not have.** Table 1's 6,169 of 6,232 is 99.0% and its 85.6
million values are 6,169 x 13,880. Table 2's three increments are its own rows' differences. Table 3's families are all under
0.02 but for D and A, and "0.546 to 0.707, +0.161 across 15 of 15 folds" is exact. Table 5's plateau (150-500 nt), its 5,000 nt
figure (+0.0423) and "two-thirds" for the two GC columns (66%) are what section 72 re-measured. Table 7's four retentions and
four Family A gains are the paired re-measurement of section 72 to the decimal. Tables 10 to 12 were checked in section 140.
**"Across all 15 validation folds" is literally true** -- 15 of 15 in all four comparisons.

**What this says about the audit.** `paper_numbers`' docstring opens "Audit of every number in the paper (point form)", and the
parenthesis is load-bearing: it pins the numbers the paper carried when it was point form. Table 4's cells and the Conclusion's
ratios are prose the authors wrote after, and the pins on the reach ladder check the *text's* rounded percentages (88, 80, 66,
31), which is why a table whose own cells disagree with the file by a constant baseline passed every audit. Both are pinned
now; the coverage test in this section is the thing to re-run when the paper is next edited, because it is the only check that
starts from the Doc rather than from what was already known to be in it.

## 143. `--reproduce` compares what the case wrote, not the whole folder (19 December)

Sections 138 and 141 both ran into this: a case is handed a scratch copy of `results/` when it starts and every file of that
copy is compared with the tracked one when it ends, so anything else rewriting `results/` in between is reported against
whichever case happened to be running. The longest case, `human-shape-twin` at about 90 s, failed twice that way in one
afternoon -- once on `INDEX.md`, once on `RESULTS.md`, documents `human_shape` cannot write -- while the parallel session was
editing both. The failing file moving between runs while the case stays the same is the signature of it.

The comparison now skips a file whose modification time did not move while the case ran. `before` already held those times,
for the "was it actually rewritten" question, so the change is a two-line guard.

* **Both halves had to be shown, because a narrowing can fail in either direction.** That it still catches what matters: a
  planted `(OUT / "INDEX.md").write_text("stray")` in `cohort_groups`, a file that case neither declares nor should touch,
  fails it on `differs from the tracked file: INDEX.md`. That it removes the noise: with the race injected by hand -- start
  `human-shape-twin`, wait 12 s, append a line to the tracked `RESULTS.md` -- the case is `ok` with the narrowing and
  `FAIL ... differs from the tracked file: RESULTS.md` with the committed code. Same injected race, run both ways.
* **Nothing real is given up.** A module writing where it should not still moves a modification time, which is what the sweep
  is for. Two gaps are left and neither is made by this change: a file a case *deletes* goes unreported, the loop walking what
  is present afterwards, and a file the parallel session rewrites while the case writes it too is still read as the case's.
  The header says both.
* **The map was regenerated from a clone holding HEAD and this change alone.** Regenerating in the working tree would have
  encoded the parallel session's uncommitted work -- `latency` at 609 lines against the 517 committed, `cost_repeats` at 402
  against 390 -- into a generated file: a map recording code nobody has committed is the same
  inconsistency, with the authors the other way round, that had to be repaired in the shared repository earlier the same day.
  Doing it in the clone also caught up what was already stale at HEAD against committed code: `paper_marks` 761 to 800,
  `report_checks_R7` 772 to 773, `RESULTS.md` 50.3 KB to 50.6, and five reader lists.

Reproduce: 56 of 56, the first full pass that needed no quiet tree. Audit: 5,311 checks, 0 mismatches, on a clone of 4c186d8
carrying only this change; the eleven above section 141's 5,300 are from three commits of the parallel session, and this change
adds none.

## 143a. Table 4 recomputed from the file it comes from (19 December)

**Instruction: recompute Table 4's gain and retained columns from the file.** Section 142 established that the \u03c1 column is the
reach run's own and reproduces, while the other two subtract Table 3's baseline (0.5461) rather than the reach run's (0.54663).
Both columns are now taken from `flank_reach_retention.csv` directly, through the Doc's table cells.

| offset | \u0394 was | \u0394 now | retained % was | retained % now |
|---|---|---|---|---|
| 0 bp | +0.1612 | **+0.1608** | 100.00 | 100.00 |
| 1 bp | +0.1414 | **+0.1409** | 87.67 | **87.64** |
| 10 bp | +0.1289 | **+0.1284** | 79.92 | **79.86** |
| 100 bp | +0.1071 | **+0.1067** | 66.45 | **66.35** |
| 1 kb | +0.0506 | **+0.0501** | 31.36 | **31.16** |
| 10 kb | +0.0006 | **+0.0001** | 0.34 | **0.05** |
| 100 kb | +0.0006 | **+0.0001** | 0.38 | **0.08** |
| 1 Mb | -0.0007 | **-0.0012** | -0.46 | **-0.75** |

**The table now reconciles in both directions.** Every \u03c1 cell is the baseline plus the new \u0394 to four decimals -- 0.54663 +
0.1409 = 0.6875, + 0.0001 = 0.5467, - 0.0012 = 0.5454 -- which it was not before, and every \u0394 and percentage is the file's.
Entry 66's pins were rewritten from "the table prints X, the file gives Y" into that reconciliation, 25 checks, so a future edit
that pulls the two apart again fails the audit rather than passing it.

**One thing for the authors, which is not an error, and not what it first looked like.** The 0 bp row now reads **+0.1608**
where Table 3 reads **+0.1612** for the same quantity, Family A's full gain. This was first written up as two runs differing
inside the fold-to-fold spread. It is not: it is **one measurement under two controls**, and the two differ by a fixed amount,
not by noise. `ablation_paper_folds_summary.csv` carries both columns --

* `gain_same_selection` = **0.16125**, against the 20-mer **put through the same 300-column selection** every family arm gets;
* `gain_vs_no_selection` = **0.16077**, against the raw 20-mer with no selection at all,

-- and 0.16077 is to five decimals the reach experiment's own `aligned_gain_same_folds`. So Table 3 and Table 4 are not two
runs: they are the same gain quoted against two baselines whose rho differs by **0.00047** (0.54615 selected, 0.54662 not).
The selection step costs the baseline arm that much, and charging it to Family A is what makes the gain look 0.0005 larger.

**Which control is right depends on the question, and each table already has the right one.** Table 3 asks what a family adds,
and every family arm goes through the 300-column selection, so its baseline must too -- otherwise the gain quietly includes
whatever the selection step does. Table 4 asks what *fraction* survives when the flank is read from the wrong place, and a
ratio of two gains has to take both from the same baseline; the reach run measures its own aligned arm on its own folds, so
that is the one. Mixing them is the only thing that was wrong, and it showed worst at the far end, where a constant 0.00053
added to a gain of 0.00008 turned 0.05% retained into 0.34%.

**The mark came off.** Table 4 was marked the same day (section 142) and the correction was made on instruction, so entry 66
closed. Two other entries closed with it, neither by this side: the authors corrected "81 times" to "80 times" (entry 65), and
removed Table 12's untuned row while renaming the tuned one *FACER*, which takes away the word entry 1 was about and both of its
marks. Six \u2644 are left, four in the report tab and two in the appendix.

## 144. The cost comparison standardised: real fitted models and real guides on both sides (19 December)

**Instruction: the crisprHAL 2 and FACER columns were not on the same protocol -- standardise them to real model and real
data.** They were not. `latency._surrogate` fitted every FACER configuration on `rng.standard_normal((3000, nf))`, 3,000 rows of
Gaussian noise, and `cost_repeats.hal` fed crisprHAL 2's **real shipped weights** 378-nt strings drawn letter by letter from
ACGT. So one side of the headline ratio was a real network on invented sequence and the other an invented model on real
sequence, and the header said so in a parenthesis no reader of the table would reach.

**Both sides are now real.** `latency.real_models` replaces `_make_models` in the `inference` part: FACER default and tuned are
loaded from `models/facer_default.ubj` and `models/facer.ubj`, the artefacts the design tool scores with, and LightGBM and
CatBoost -- which ship no artefact -- are fitted here on all **33,567** curated guides on the tuned model's own 450 columns,
so the three differ only in library and tree count. The shipped shapes turned out to be exactly what the surrogate assumed
(300 columns and 400 trees at depth 4; 450 and 4,000 at depth 5), which is why this is a swap of tree *contents*, not of
anything else. `hal` now scores **the same curated guides** through their real 378-nt contexts, joined protospacer to
protospacer through `crisprhal_runs._read` at offset 189: all 33,567 are present, every one 378 nt.

**Two controls, because a re-timing can move for reasons that have nothing to do with the change.**

* **Surrogate against real, alternating repeat by repeat in one session**, so drift hits both equally. At a batch of 100 the
  real model costs **1.00x, 1.04x, 1.03x and 1.00x** the surrogate for FACER default, FACER tuned, LightGBM and CatBoost; at
  10,000, **1.01x, 1.03x, 1.03x and 0.99x**. The surrogate was a good proxy for cost and a bad description of what was timed.
* **The machine against 24 November.** The first attempt put every model 10 to 16% above its stored figure, which would have
  been a fine story about real trees being deeper. It was not: a parallel session in this same clone was running
  `vs_crisprhal` and then `boostmec compare` at 100% of a core. Timed again on a quiet machine, **the surrogate reproduces its
  own stored numbers to 1%** -- 0.0720 against 0.0726, 0.0881 against 0.0885 -- so the session is comparable to the stored one
  and the difference that remains is the models.

**crisprHAL 2 is itself the third control.** Its one-hot tensor has the same shape for real and random contexts, so the forward
pass is identical work and its timing cannot move from this change. It came back at **1.3772 ms** against **1.3670**, 0.7%.

| at a batch of 100 | stored (surrogate / random) | standardised (real / real) | change |
|---|---|---|---|
| FACER default | 0.0726 | **0.0723** | -0.4% |
| FACER tuned | 0.0885 | **0.0928** | +4.9% |
| LightGBM `lgb045x` | 0.1204 | **0.1234** | +2.5% |
| CatBoost `cat167x` | 0.0763 | **0.0757** | -0.8% |
| crisprHAL 2 (control) | 1.3670 | **1.3772** | +0.7% |

**What moved in the paper.** Table 12's inference column: FACER **0.0928**, tuned LightGBM **0.1234**, tuned CatBoost
**0.0757**, crisprHAL 2 **1.38**, and the variance pre-filter row follows its parent as that column's convention already has
it. The appendix's CatBoost sentence goes from **0.86x** to **0.81x**. The ratios against the frozen baseline become **25.0x,
19.1x and 15.2x** at batches of 1, 100 and 10,000 (from 24.5, 18.8 and 15.4) and BoostMEC **42.5x** (from 42.3); against the
tuned model crisprHAL 2 is **14.8x** rather than 15.4x. Every claim keeps its direction and none changes by more than 5%.

**One row is not standardised and one repeat is not representative.** BoostMEC needs Docker, which was not running, so its
three cells are still the 24 November chain's -- which the surrogate control says is comparable to 1%, and section 142's rule
applies: a figure measured elsewhere is labelled, not quietly mixed in. And CatBoost at a batch of one has a coefficient of
variation of **98%** against 6.4% for the worst of the other fourteen: one repeat of 300 took **16.08 ms** against a 99th
percentile of **1.09**. Every pin uses medians, so the stalled repeat moves the number it feeds by **0.5%**; it is pinned
rather than dropped, because a session that hiccups once is a fact about the session.

## 144a. A case that removes a file is reported as removing it (19 December)

Section 143 narrowed the comparison to the files a case wrote and left two gaps named in the header. This closes the first:
the loop walked the files present when the case ended, so a file the case *deleted* was in neither the comparison nor any
other check, and a module that removed a tracked result would have passed.

* **The harness's own deletions had to be excepted, or the fix would have failed a case that is right.** A `fresh` case has
  its named files cleared *after* the mtime snapshot is taken, so "present at the start, absent at the end" describes them
  exactly. `human-shape-twin` is the only case using `fresh`, and would have been reported as deleting the very file it is
  there to rewrite. Those files are excluded: this module removed them, not the case, and a case that must restore one
  declares it under `writes`, where "was not rewritten" already demands it -- as `human-shape-twin` does.
* **Capacity, both directions.** A planted `(OUT / "INDEX.md").unlink()` in `cohort_groups`, a file that case neither declares
  nor should touch, fails it on `deleted: INDEX.md`. And `human-shape-twin` still passes, which is the test that the exception
  works rather than merely exists -- the half that a check written without it would have got wrong.
* **The main project's results/ keeps to the declared files, deletions included.** A `project=True` case legitimately refits
  checkpoints into its scratch copy of the project root, and a whole-tree sweep there would fail on the behaviour
  `project=True` exists to allow. The header states that rather than leaving it to be inferred from the code.

One gap is left, and neither narrowing made it: a file the parallel session rewrites while a case writes it too is still read
as the case's doing. Nothing in the scratch tree can distinguish those, because both writes are real.

Reproduce: 56 of 56. Audit: 5,311 checks, 0 mismatches, on a clone of d62052d carrying only this change -- the same total as
section 143, which is what a change that adds no check should give.

## 145. Every family measured again from a baseline that already holds family A (19 December)

**Instruction: run the ablation for rho against family, but against the baseline *plus family A* rather than the baseline.**
Table 3 and figure 6 add each family to the guide-derived baseline, which answers "what does this family add?" and not "what is
it worth once genomic context is in the model?" -- and two of the three tallest bars there read flanking DNA, so they are partly
family A seen through another instrument. The new design `paper_folds_on_a` (`curated_ablation --paper-folds-on-a`) adds each
family to the 20-mer **plus family A**: same whole-gene folds, same 300-column selection, same three seeds, paired fold by
fold. 13 arms x 3 seeds, about 65 s each, `ablation_on_a_paper_folds.csv` and its summary.

**The reference arm reproduces the stored one exactly.** The design refits the 20-mer + family A rather than reading it, so the
paired baseline comes through the same code as the arms. It lands on **0.70740**, and its difference from `flank_scale.csv`'s
aligned arm is **0.00000 on every one of the 15 folds** -- the two code paths are the same computation, which is what makes the
gains below comparable to figure 6's.

| family | once family A is in | alone | share family A carries | folds |
|---|---|---|---|---|
| Supercoiling (K) | **+0.0238** | +0.1363 | 83% | 15/15 |
| Transcription (G) | **+0.0154** | +0.0455 | 66% | 15/15 |
| Nucleoid organisation (E) | **+0.0125** | +0.0651 | 81% | 15/15 |
| RNA secondary structure (C) | **+0.0116** | +0.0143 | **19%** | 15/15 |
| Binding energetics (B) | **+0.0092** | +0.0181 | 49% | 15/15 |
| DNA thermodynamics (D) | +0.0007 | +0.0972 | **99%** | 11/15 |
| Off-target (H) | +0.0003 | -0.0003 | -- | 9/15 |
| Methylation motifs (F) | +0.0002 | +0.0077 | 97% | 7/15 |
| DNA shape (I) | +0.0001 | +0.1174 | **99.9%** | 9/15 |
| Sequence periodicity (J) | -0.0003 | +0.0081 | 100% | 8/15 |

**It is a different ranking, not a smaller version of the same one.** Over the ten families the rank correlation between the two
readings is **0.44**. Two of the three largest change: supercoiling stays, and DNA shape and thermodynamics are replaced by
transcription and nucleoid organisation. **DNA shape moves seven places**, from second of the ten families to ninth -- 99.9% of what it
earned alone is already in family A, which is what section 72 suspected of it and never measured on these folds. The families
that *rise* are the ones that read something family A cannot: RNA secondary structure, which is about how the guide RNA folds
rather than the DNA neighbourhood, keeps 81% of its own gain and climbs from seventh to fourth.

**Two independent checks.** The only previous estimates of this were indirect -- a joint arm's gain less family A's own, on the
random-row protocol, for two families. They were +0.0009 for DNA shape and +0.0243 for supercoiling; the direct measurement on
the paper's folds gives **+0.0001** and **+0.0238**, within 0.0008 and 0.0005 of figures taken under a different fold design.
And `d_mechanics` split by the columns it reads: its eight flank columns earned +0.0963 alone and keep **+0.0011** once family A
is in, 1% -- the clean form of the claim that the thermodynamics family is genomic context in another coordinate system.

**`shared_with_a` is only meaningful where the family has a gain to share.** Off-target's own gain is -0.0003, so its share
comes out at 2.09 and means nothing; the column is left in the file and the family is left out of the figure's share panel,
which is stated on the panel rather than silently done.

**Figures.** The ranking reshuffles, so the result needs its own panel rather than only a marker on figure 6's bars --
**fig6_families** now carries both halves. Panel (a) is unchanged in kind: what each family adds to the guide-derived baseline,
with a marker where that family lands once family A is in, which reads as the *fall*. Panel (b) is those landing places at their
own scale, which they need -- on panel (a)'s axis the whole of panel (b) is 2% of the width -- and in their own order, which is
the point: ranked by what survives, the order is not panel (a)'s. Family A has no bar in panel (b), since it is that panel's
baseline, and the panel says so on its face.

This replaced panel (b)'s previous occupant, the thermodynamics family split into the columns it reads. That split is the same
claim this measurement now makes for every family at once -- family D keeps +0.0007 of its +0.0972 once family A is in, against
the split's 99% of the gain sitting in the eight flank columns -- so drawing both spent a panel on the narrow version of a
general result. The split itself is not lost: it is pinned in `paper_numbers.py` and as `[D25]`, and it stays in
`ablation_on_a_paper_folds.csv` as its own two arms, so the number remains audited whether or not it is drawn.

A separate figure for this was drawn first (`fig10_families_on_a`, 19 December) and is gone again the same day. Its panel (a) is
what figure 6's panel (b) now is; its panel (b), the share of each family's own gain that family A already carries, was dropped
rather than moved -- a share is a derived quantity whose numerator is already drawn, and it was the weakest panel of the four.
What that panel handled carefully is worth keeping in words: a share needs a denominator that is really there, and the off-target
family's own gain is -0.0003, so its share computes to 209% and means nothing. It was omitted from that panel on the panel's own
face. Nothing now draws it, and `shared_with_a` stays in the summary file for the five families whose own gain is real.

**The marker is no longer an open diamond.** Figure 6 panel (a) is visually a forest plot, and in that idiom a diamond is the
pooled summary estimate, so the mark's conventional meaning contradicted its use. The project's data-viz procedure has a rule
for a second value of the same series -- before/after per item is a dumbbell, one hue and two shades -- so it is a dot in its own
bar's hue, 45% toward paper, edged in that hue (`_tint`).

**Two practices this confirmed.** Figures are not drawn by `run_audit.sh`, so changing the data under one means redrawing it by
hand; the standardised scoring session (section 144) fed exactly two of the twelve, and only those two were redrawn, because a
blanket redraw rewrites every file with bounding-box drift and no change of content. And the BoostMEC ratio that section 144
corrected in `CODE_MAP.md` came back at 42.3 twice: that line is **generated** from `compare/boostmec.py`'s docstring, so the
previous commit's guess that a parallel session had overwritten it was wrong -- regenerating the page restored it from the
module. It is fixed at the source now.

## 146. A forest plot of the screens, and the opening figure moves to training cost (20 December)

**`fig10_screens`.** Family A's gain in every screen it has been measured in, as a forest plot: seven rows, one per screen
and protocol, grouped into the five measured within a screen and the two measured zero-shot across screens. Each row is that
screen's own fold design, model and protocol, which the row's second line names, because `family_a_by_organism.csv` gathers
stored results rather than refitting anything. Box area is the inverse-variance weight; the text column carries the estimate,
its interval and how many of that screen's own folds or seeds the gain held in. Where the same transfer exists under three
model families only the first is drawn, so a screen is one row and not three. Every row is positive, **80 of the 81 folds and
seeds** are positive, and the range runs from **+0.018** in human to **+0.161** in the curated *E. coli* cohort.

**No pooled estimate, and the figure says why on its face.** The rows differ in organism, nuclease, library, fold design and
model, so the spread between them is not sampling error around one quantity and a pooled centre would be a number with no
referent. A forest plot's diamond means exactly that pooled estimate -- the convention section 145 removed from figure 6 for
misusing it -- so drawing one here would repeat the error with the idiom's own mark. What the figure supports is the
direction and the range, and the organism labels carry the explanation the transfer section argues.

**`fig_hook` panel (b) now reads training cost, not prediction cost.** Two reasons. Figure 3 already plots accuracy against
prediction cost, so the opening figure was spending its second panel on a picture the paper makes again later. And the
prediction axis runs 0.09 ms to 1.4 ms: a range nobody waits through, so the panel asked a reader to care about a difference
they cannot feel. Training is a cost a reader does feel -- **25 s against 17 minutes** on the same laptop and the same 26,853
guides, 41× -- and it is the axis on which the claim "a model built on genomic context is cheap" actually bites. Wall-clock
with each model's own threading, which is what a reader waits; CPU-seconds are not comparable across these tools, XGBoost's
threads spinning while they wait. BoostMEC is plotted at the cost of its whole procedure, 29.2 s including the ten-fold
cross-validation that fixes its tree count, to match FACER's figure, which includes the column ranking before its fit; its
final fit alone is 13.2 s and both are in `cost_repeats_fit.csv`.

## 147. The untuned model and the two withdrawn configurations stop being presented (20 December)

**Instruction: remove the two frozen models everywhere, keeping the published model and the variance pre-filter.** Three
things went: the untuned 400-tree configuration (`facer_default`, "Untuned FACER"), the 300-tree depth-3 model
(`facer_light`, shipped 6 December and withdrawn on 7th) and the 2,000-tree model at a higher learning rate. All three are
behind the published model, and an intermediate configuration that loses to the one that ships is not a result a reader
needs.

**Where the line was drawn, and why it is not "every occurrence".** `champion` appears 844 times across 73 files because it
is the configuration **every ablation is fitted under** -- Table 3's +0.1613, the family-A-on-top measurements, the
sealed-gene analysis and the tuning design all run on it, and `family_a_by_organism.csv` names it as the model in four of
the seven rows of the new forest plot. Deleting it there would not remove a product from the paper, it would misdescribe how
the measurements were made. So the removal is of the model **as something presented**: no figure draws it, the cost table
quotes one model, and the two withdrawn configurations lose their paragraph. It stays where it is the answer to "how was
this fitted?", and the shipped file and `--model default` flag stay until that is a release decision rather than a
presentation one.

**Figures.** Five of the twelve drew it: `fig_hook`, `fig3_accuracy_cost`, `fig4_labels`, `fig8_models` and `fig9_memory`.
Every one of the five also had the published model already measured on the same axis, so each lost a series rather than a
panel. `_fold_scores` kept serving it: dropping the key there broke the audit, which was the right signal, since
`paper_numbers` pins report claims from those same arrays -- an accessor returns what was measured, and which of those a
figure draws is the figure's choice.

**One figure lost its point and had to be repaired, which is the honest cost of this change.** Figure 3's panel (b) counted
bytes on disk, where the untuned model's 0.68 MB against crisprHAL 2's 9.6 MB was the whole claim. The published model is
**10.2 MB** against that 9.6 MB, so on disk it is *larger*, and the panel would have said nothing. What survives is the count
of numbers a fit produces -- **113,540 leaf values against 790,533 trainable parameters, 7.0×**, where the untuned model gave
125× -- so the panel now counts those and labels the two different things it counts. The report's size paragraph follows it
down from 125× to 7.0× and from 43× to 2.4× with structure.

**The cost table restates to the published model**, and most ratios shrink: fitting 80× → **41×**, the design path 252× →
**55×**, scoring 15-25× → **13-21×**, cold start 0.665 s → **0.689 s**. The one that improves is data efficiency: the
published model reaches ρ 0.70 at 13,880 guides where the untuned one needed 20,000, so "at least 1.3×" becomes **at least
1.9×**. Peak RAM is the row that cannot be restated: `cost_panel.csv` measures the 300-column pipeline, and the published
model's peak has not been measured. The row says so rather than reattributing the number, and the claim it carries survives
either way, since the peak is the 6,517-column feature matrix and not the model.

**Pins.** `[D20]`'s 252× pin and the "under a fourteenth of the design path" pin were the untuned model's; they are now the
published model's 55× and "over two fifths". `[D15]`'s fit-time ratio reads 41× against `FACER tuned`. `[D22]` gained four
pins for what the forest plot states on its face. Audit: 5,359 checks, no mismatch, and `paper_numbers_D` 1,025.

## 148. Memory stops being a cost axis, and the unsearched arm stops being named as a baseline (20 December)

**Instruction: peak RAM is not a good measure of computational cost, so remove every mention of it; and edit anything that
mentions the frozen baseline so that it does not, marking ♄ where that needs a real rewrite and adding no 🜸 where it is
only a deletion.** The first half is a judgement about what a peak means, and it is right: a peak says how much memory had
to be available, not how much work was done, and two fits with the same peak can differ by two orders of magnitude in how
long they hold it. Ours was also the 6,517-column feature matrix rather than the model, so the row priced the pipeline and
not the predictor.

**What went.** The cost table's peak-RAM row; the clause in reading (1) that memory is near parity, so the cost case rests
on time and labels; the clause in reading (2) that the design path drops the 1 Mb feature matrix from 2.95 GB to 0.14 GB;
three rows of `results/RESULTS.md` (two memory traces and one superseded "comparable memory"), compressed to one row about
where a fold's time goes; the memory pins in `report_checks_R6` and `paper_numbers`; and the Doc's figure-list entry for the
memory figure. No peak, no GB-second and no footprint figure is quoted in any document now.

**A figure went with it, so the set is eleven.** `fig9_memory` was the memory figure in both panels: panel (a) plotted
resident memory against elapsed time, whose only scalar reading is the peak, and panel (b) the memory-seconds. With the peak
withdrawn there was no claim for it to carry, so it is deleted rather than halved. What that loses is worth naming:
**GB-seconds, memory held through a fit, is the one memory measure a cloud bill is actually computed from**, and it is now
in no document. It stays in `cost_trace_summary_models.csv`, and the reason the figure existed -- that a peak and a
memory-second rank the models differently -- stays in this log.

**The instrument stays.** `cost.py --what memory / trace / models` still measures peak and GB-seconds, and
`memory_comparison.csv`, `cost_trace*.csv` and the `peak_gb` columns stay as they are. The same runs carry the wall-clock
and CPU-seconds the ledger does quote, `CODE_MAP.md` still describes what the module does because the module still does it,
and a measurement in a file is not a claim in a document. Only the claims went.

**The second half found a real inconsistency.** Finding 7's headline had not been restated with Part 5 on 19 December: it
still read *80 times faster to fit (12.9 s)*, *15.2 to 25.0 times faster to score* and *6,338 leaves (0.68 MB)* -- the
unsearched arm's figures, against the table's 41x and 13x to 21x two hundred lines below. It now reads **41x to fit (25.3 s
against 17.3 min), 13 to 21x to score, 33x against BoostMEC at a batch of 100, and 113,540 leaf values (10.2 MB) against
crisprHAL 2's 790,533 parameters (9.6 MB, so on disk ours is the larger file)**.

**The GPU claims had to be withdrawn, not restated.** Every one-core Colab and laptop forward-pass ratio -- 175x and 344x
on a Colab CPU, 15x to 110x on a T4, 329x and 817x on the laptop -- times `FACER configuration (synthetic data)`, a
400-tree stand-in of the shape the model had before the search, and no tuned-shape equivalent was ever measured on those
machines. Restating them would need a new Colab session, so the two ledger rows and the "15x to 110x on a T4" clause are
gone. What replaces them is a comparison on one VM that was already measured: **crisprHAL 2 fits in 326 s on a T4 against
29.0 s for the published model's own shape**, 11x, plus the laptop cold start (4.231 s against 0.689 s), which is measured
on the real fitted model. The Colab cold-start pair (1.4-1.9 s) was the stand-in's and went with the rest.

**Where the pre-tuning arm was a comparison, it is now the question it answers.** The subsection "Before tuning, no
difference from crisprHAL 2 is detected" is now "Where the lead comes from: the settings, not the model class", with the
same intervals ([−0.0031, +0.0072] and [−0.0047, +0.0124]), the same six metrics straddling zero and the same five-fold
figures, stated as what held before the search rather than as a model's results, and ending on the attribution the
measurements support: +0.0286 and +0.0226 with the search against intervals spanning zero without it. The head-to-head table
lost its Δρ column for that arm, the data-efficiency table its row, and the landscape table of published predictors now
enters the shipped model (ρ 0.7236 gene-grouped, 0.7172 / 0.8107 on crisprHAL 2's splits) instead of the unsearched one.

**Named for what it is, and kept where it is the method.** In prose the arm is now *the unsearched champion* or *the
unsearched arm*, never *the frozen baseline* and never a product: the protocol sentence still says every ablation is fitted
under an unsearched 400-tree configuration, and the leak audit still turns on that arm having no hyperparameter to
re-derive, because that is the argument. In code it keeps its name -- `champion`, `facer_default`, `frozen_baseline`,
`d_vs_frozen` are arm keys and stored column names, and renaming them would mean rewriting data, not prose. Four audit pins
whose claims no longer exist anywhere went (641x on the forward pass, the 0.0223 ms locus figure and its 54x, the 2.95 GB
matrix); the rest stay, since an extra protected number costs nothing and an unprotected one costs a lot.

**The Doc.** Two deletions, no new mark: the memory figure's line left the Appendix H figure list, and
`models/facer_default.json` left Appendix D.4's file list. Counted from a full read after the edits, the report tab holds
**36,517** characters with eight ♄ and three 🜸 and the appendix **38,010** with two ♄ and seven 🜸, which is what the
teammate's own edits of the day before left behind plus these two deletions. The discussion sentence that still claims *untuned FACER achieved
80 times faster model fitting ... 93% less model storage* was already ♄ under entry 30, which gives the figures that replace
it; nothing was reworded from this side.

**Housekeeping.** Two sections were numbered 145; the harness fix of 19 December is now 144a, which is where it belongs,
and the three references to "section 145" all meant the other one.

## 149. The unsearched configuration stops being a file (21 December; the user: "yes, remove the shipped default model and the flag")

**What went.** `models/facer_default.json` (14,222 bytes) and `models/facer_default.ubj` (683,106 bytes), and with them `--model` on
both tools that had it: `design.design_guide` (which chose which artefact scored the candidate guides) and `design.train_model`
(which chose which to fit). `models/` now holds one model, as two files. `design_guide.model_path` lost its `which` argument and
`Facer` its constructor argument; `check_design`, `cost.latency`'s two design parts and `interpret.importance --shipped` lost the
loop over the pair. Nothing is left that can ask for an artefact that is not there.

**What stayed, and the line between them.** `champion` is still a *configuration*: it is what every ablation in this folder is
fitted under, what `interpret.importance --settings facer_default` fits, and what `cost.cost_repeats` times under the label "FACER
default". The change is where that configuration comes from. `latency.real_models` loads a shipped artefact for any name in
`SHIPPED`, which is now `d099x` alone, so `champion` falls through to the branch that fits a configuration on the real curated
guides -- the same branch, protocol and seed as `lgb045x` and `cat167x`. The cost rows that name it therefore keep their meaning as
*a configuration's cost* and lose their meaning as *a shipped file's cost*; since 20 December (section 148) no document quotes
them, so nothing downstream had to move.

**What the audit had to be told.** Four groups of pins read the artefact and now read the configuration instead:

| pin | read | now |
|---|---|---|
| `paper_marks` entry [1] | `models/facer_default.json`'s `settings` | `results/tune_configs.json`'s `champion`, byte for byte the same ten settings |
| `report_checks_R6` | the artefact's trees, depth, rate, columns, its 683,106 bytes and its sha256 | the configuration in `tune_configs.json` and `tune_stage2.csv`, plus a check that neither it nor the withdrawn cost cut is a file and that `models/` holds exactly two `facer*` files |
| `report_checks_R3` | the shipped sweep at position 20 for both artefacts (0.7926 and 0.8535) | the published model's 0.8535 only; the stored file keeps the other column, unaudited, as the record of what was measured while it shipped |
| `paper_numbers_D` [D20] | the design path for both models | the published model only |

**Two things yesterday's sweep missed, found by this one.** `results/RESULTS.md`'s cost-with-spread row still quoted the
unsearched model as the cost reference (crisprHAL 2 at 24.8, 18.1 and 15.1 times *it*, and a 14-second fit beside the tuned
model's 25); it now quotes the shipped model on the same measurements, 21.6, 14.8 and 12.6 times and 25.3 s against 17.3 min. And
`paper_numbers_D` still computed two feature-matrix footprints in gigabytes (2.95 and 0.14 at 1 Mb) that section 148 had removed
from every document; the pin is now the count those footprints were derived from, the 113,201 NGG sites in 1 Mb of genome. The
lesson is the one already in the memory file: a sweep over the five documents is not a sweep over the pins, and the phrase that
hides a claim is rarely the phrase that was searched for -- here "the default model", which names no file and so matched nothing.

**The design-path row, restated.** With one model the comparison it used to make is gone: the saving from not building the
columns no tree splits on was 20 columns of 300 for the unsearched model and none of 450 for the published one, so for what ships
it is nil, and the row now says so. What survives is the saving that does apply -- 450 columns built instead of 6,517, 0.0221 ms
per guide at 100 kb against 0.0411, and the model's own prediction at 44% of that path against the base featuriser's 37%.

**Open.** `cost_repeats`' `featurisers` part still measures the unsearched configuration (it is the cheaper model and the part is
about featurisers, not models), and `interpret.importance`'s `--settings` still spells that configuration `facer_default`, after
a file that no longer exists. Both are names in code that no document reads; renaming them would touch stored result files that
nothing else needs to change.

## 150. The library choice, measured six ways (21 December; the user: "also, run these experiments", with a ranked list of four)

**What was asked, in the order it was ranked.** (1) The eSpCas9 comparison restricted to the guides absent from the search
cohort -- "the decisive missing experiment", since XGBoost's case is one screen where 57% of the test guides are in that
cohort under WT labels. (2) Paired intervals between the libraries on the WT split and on our own folds, which were point
estimates "for a missing argument". (3) A guide-level bootstrap on the *C. rodentium* transfer, so its +0.0017 is on the
same footing as eSpCas9's. (4) A third never-optimised-against screen to break a 1-1 tie, with crisprHAL's TevSaCas9
*C. rodentium* data named as the candidate. All four are done, in `sgrna/compare/library_evidence.py` (parts `unseen`,
`rodentium`, `tevsa`) and, for (2), in two lines of `compare.vs_crisprhal`.

**(2) was two arguments.** `_rows` takes `ref=`, the arm every other arm's paired interval is measured against, and
`espcas9` was the only condition passing it; `wt` and `folds` now pass the same `REF_ARM`. Re-running both reproduced
every stored ρ and added the columns. The answer is that neither protocol separates the libraries, and the within-cohort
reversal was noise: on crisprHAL 2's WT split, LightGBM **−0.0006** [−0.0030, +0.0017] and CatBoost **+0.0005** [−0.0025,
+0.0035]; pooled out of fold over all 33,567 guides of our own folds, **+0.0006** [−0.0004, +0.0016] and **+0.0015**
[+0.0002, +0.0028]. The second of those is the only interval anywhere in this project that resolves in CatBoost's favour,
and it is on the protocol its own 200 draws were scored against. The ensembles move the same way: ahead of the single
shipped fit by +0.0021 and +0.0040 on the WT split and +0.0024 and +0.0039 on our folds, level with it on eSpCas9.

**(1) answers less than it looks, and the reason is arithmetic.** One fit per arm, scored on four row sets of the same
split, so the rows are the only thing that changes:

| row set | guides | shipped ρ | LightGBM − shipped | CatBoost − shipped |
|---|---|---|---|---|
| all | 11,898 | 0.8107 | **−0.0017** [−0.0028, −0.0006] | **−0.0026** [−0.0043, −0.0010] |
| in the WT cohort | 6,778 | 0.8176 | **−0.0021** [−0.0036, −0.0007] | **−0.0028** [−0.0049, −0.0006] |
| absent from it | 5,120 | 0.8016 | −0.0009 [−0.0025, +0.0007] | −0.0023 [−0.0047, +0.0002] |
| absent, and over 100 nt from every cohort guide | 1,754 | 0.8110 | −0.0004 [−0.0032, +0.0024] | −0.0008 [−0.0048, +0.0032] |

CatBoost's point estimate moves from −0.0026 to −0.0023 and its interval from 0.00324 wide to 0.00487, which is 0.99 of
what √(11,898/5,120) predicts: **the restriction loses resolution, it does not change the answer**. Calling that an
evaporating gap would be reading the sample size. LightGBM's estimate does halve, so for it the shared guides carry about
half the measured difference. The fourth row set was meant to remove the shared *neighbourhood* as well as the shared
guide, and it shows why that cannot be done properly here: of the 25,922 eSpCas9 guides outside the cohort, 9,108 are
more than 100 nt from every cohort guide, 4,103 more than 200, 734 more than 500 and **85** more than 1,000 -- family A's
own window. The cohort tiles the genome. At 1 kb the row set is about 17 guides; at 100 nt it is 1,754 and the interval is
already 2.5 times the full split's.

**(3) shrinks the number it was meant to test.** Averaging each arm's three seeds of predictions and resampling the 25,210
*C. rodentium* TevSpCas9 guides gives CatBoost **+0.0011** [−0.0001, +0.0023] and LightGBM **−0.0006** [−0.0014, +0.0002]
against the shipped fit. The first misses zero by 0.0001 and the second contains it, so the answer to "if +0.0017 excludes
zero the two screens genuinely conflict" is that it does not: this screen fails to resolve what eSpCas9 resolves rather
than contradicting it. Two thirds of the shrinkage is the estimator, not the resampling -- averaging the three seeds is
worth about +0.003 to every arm and takes the gap from +0.0017 to +0.0011. The nine fits under it reproduce
`rodentium_tuned_transfer.csv` to six decimals, which is the control that the reconstruction here builds the same models.

**(4) breaks the tie, against CatBoost.** crisprHAL's TevSaCas9 set is 20,251 guides of *C. rodentium* at an I-TevI/SaCas9
fusion, and it needed a loader change: `transfer.load_dataset` finds the protospacer by scanning for a consistent NGG PAM,
and this screen is a 21-nt spacer with an **NNGRR(N)** PAM in 29 nt of context (1 / 21 / 6 / 2). `NON_NGG` now carries the
layout, and the 20-mer is taken from the PAM-proximal end of the 21, so position 20 means the same base in every screen and
what is dropped is the one PAM-distal base. The registration was checked against the genome before anything was fitted: for
400 sampled guides the 20-mer located in NC_013716.1 every time and the three genomic bases after it matched the context's
own every time; 20,250 of 20,253 unique guides locate, and their 1 kb flanks come from the genome, which puts the downstream
flank 3 nt late because the loader passes a 3-nt PAM. Fitted on the whole WT-SpCas9 screen and scored zero-shot:

| arm | shipped ρ | LightGBM − shipped | CatBoost − shipped |
|---|---|---|---|
| base (the published representation alone) | 0.1246 | −0.0006 [−0.0020, +0.0007] | −0.0013 [−0.0032, +0.0006] |
| base + family A | **0.1948** | −0.0007 [−0.0019, +0.0006] | **−0.0104** [−0.0122, −0.0085] |

Family A is worth **+0.0700** on this screen (+0.0695 and +0.0612 for the other two libraries), which is the capacity check
the tie-break needed: the screen carries signal, and most of what crosses a nuclease boundary is the flank block rather than
the protospacer chemistry. CatBoost is behind by ten times any difference measured anywhere else in this comparison, and only
in the arm that has family A, so what it handles worse is the flank block out of distribution.

**What the six protocols say together.** Counting our own folds, crisprHAL's two splits, the CONFIRM genes and the two
*C. rodentium* screens, twelve intervals and **four exclude zero**. Three are CatBoost's: two against it, on the two screens
whose labels no search has been scored against, and one in its favour, on the folds its own search was scored on. The fourth is
LightGBM's −0.0017 on the full eSpCas9 split, the only protocol on which it is outside the noise at all. So the shipped library's standing does not rest on the shared 57% --
an independent screen agrees with that split -- but it does rest on screens rather than on our own folds, where the ordering
reverses. The honest statement is the conditional one: **at a fixed representation and an equal search budget, which GBDT
library leads is a function of whose labels the protocol uses.**

**What it costs to say this.** 24 arm-scope rows from one set of six fits (about 5 minutes), 12 bootstrap intervals at 4,000
resamples each on the eSpCas9 split, two conditions of `vs_crisprhal` re-run (about 50 minutes, almost all of it bootstraps
over 33,567 rows), 9 fits for TevSpCas9 and 18 for TevSaCas9 with its 20,250 x 6,517 matrix built first. Every refit was
checked against the file it reproduces before its new rows were read: eSpCas9 to five decimals, *C. rodentium* to six.

**Limits.** All three libraries are given one 300-column selection by the same ranker, which is what `compare.transfer` does
and what the stored *C. rodentium* rows used, so this compares libraries at a fixed representation rather than each at its own
budget (450, 300, 450). Both transfers are zero-shot, not fits on the screen they are scored on, and the TevSaCas9 one is at a
nuclease whose PAM the featuriser does not model and reaches only ρ 0.19 -- enough to separate the three arms, not enough to
say any of them predicts TevSaCas9 cutting well. The 57/43 split is by guide identity; the neighbourhood version cannot be
measured on these screens at any separation that leaves rows.

**The paper.** Appendix D.5's Table S11 paragraph says the libraries' "only clear resolution is with the unseen crisprHAL 2
eSpCas9 split". Two things in that sentence are now unsupported: the split is 57% guides the search cohort holds, so "unseen"
overstates it, and on the part that is unseen neither interval excludes zero. The sentence is marked ♄ and is entry 45 of
`PAPER_EDITS.md`; the numbers in the table itself are right and are left alone. Counted from a full read after the edit, the
report tab is **36,199** characters and the appendix **34,299**, with ten ♄ between them and no 🜸: between yesterday's read
and this one the authors rewrote every 🜸 passage away, including the figure list of entry 31, and corrected Appendix G's
Table 11 provenance row (entry 26), so the two marks that came off and the one added here leave the total where it was.

## 151. Cold start is measured cold (21 December; the user: "if you're running it for the second time on your computer, it's not a cold start")

**The question.** Table 12's cold-start column held 4.231 s for crisprHAL 2 and 0.689 s for FACER, a 6.1x lead, from three
repetitions on 18 December. Two things were wrong with it. A 20-repetition rerun put crisprHAL 2 at **6.101 s on the first
repetition and between 1.897 and 2.069 s on the other nineteen** -- so the column was a median of three draws from two
different states. And the state it mostly measured was a fresh *interpreter* on a machine already holding the libraries in
memory, which is not a cold start at all.

**Why a fresh virtual environment per repetition would not have fixed it.** Considered and rejected: pip writes the
libraries, writing populates the page cache, and the import that follows reads them back out of memory. It measures a warm
start by a longer route, and how warm depends on how much RAM the install happened to evict. It also pays bytecode
compilation, a cost a user meets once ever rather than on every cold start.

**What was done.** `cost.py` gained `--purge`, which drops the page cache (`sudo purge`) before every child, outside the
timing clock, and writes `cost_coldstart_purged.csv` rather than displacing the warm rows. A failure raises rather than
warns: a silently skipped purge would return warm numbers under a cold label. 20 repetitions per model, each genuinely cold.

**Result (median [observed range], n = 20).** crisprHAL 2 **3.048** [2.975, 3.258]; BoostMEC **1.462** [1.370, 1.507];
FACER tuned **1.143** [1.099, 1.211]; LightGBM **1.091** [1.032, 1.142]; CatBoost **0.522** [0.499, 0.594]. Importing the
library is 53-82% of every total, and BoostMEC still has the longest artifact load (0.388 s).

**The lead falls from 6.1x to 2.7x, and that is the honest figure.** The purged measurement (2.67x) and the warm one
(2.80x) agree closely; it is the published 6.1x that is the outlier, because its numerator came from the single coldest
observation in the set and its denominator did not. Startup remains the *narrower* gap, against 14.8x on inference, and
more narrowly so than before. Break-even against a model's own scoring moves from 3,463 to **2,495** guides for
crisprHAL 2 and from 7,102 to **11,787** for FACER.

**Why the old per-model figures were never peers.** The first repetition cost +0.010 s (CatBoost), +0.071 s (LightGBM),
+0.076 s (BoostMEC), +0.144 s (FACER) and +4.158 s (crisprHAL 2) over its own warm median. The four tree models run in one
command and share numpy, so by the fourth the common pages are resident; crisprHAL 2 runs under its own interpreter and
was the only case ever measured genuinely cold. Purging before every child is what makes the five comparable.

**Carried into the paper.** Table 12's five measured cells now read median [range]; the appendix provenance line names
`cost_coldstart_purged.csv`; `report_checks_R6` pins all 17 cold-start values against the purged file (0 mismatches).
`cost_coldstart.csv` is kept as a receipt -- it is the evidence for the page-cache effect -- and no longer feeds the paper.
No prose in the main text cited the 6.1x figure, so nothing was orphaned.

**The pre-filter row keeps its parent's figure, on a new argument.** The old justification -- that the extra artifact
bytes move the total by under half a unit in the third decimal -- does not survive the purge, since a cold load costs about
2.4x a warm one and the extra 0.140 MB is worth 0.56 ms, above the 0.0005 s the old test allowed. The cell stands on the
comparison that matters instead: 0.56 ms against the parent's own run-to-run spread of 0.112 s, a factor of 200, so the two
rows are indistinguishable at any precision this measurement supports. `report_checks_R6` pins the rate, the spread and the
delta; 21 cold-start checks, 0 mismatches, nothing in the block reading the warm file any more.

**One cell is still unresolved**, flagged in `PAPER_EDITS.md`: the GPU row's 9.9 s is a single Colab measurement on another
machine with no purge, and `cost_gpu.csv` (1 December) has no cold-start column, so there is nothing on disk to replace it
with.

**A separate discrepancy surfaced.** Table 12's storage column prints 10.23 MB for FACER tuned, from `model_size.csv`,
while the artifact the cold-start harness actually loads, `models/facer.ubj`, is 10.455 MB -- 0.226 MB apart. The storage
column and the cold-start column therefore describe different files. Entry 45 of `PAPER_EDITS.md`.

## 152. The GPU cold start gets a measurement instead of a quotation (21 December; the user: "measure the cold-start timing for crisprhal2 on a gpu")

**What was there.** Section 151 left one cell of Table 12 unresolved: crisprHAL 2's cold start on a GPU, 9.9 s. Its source
is one row of `results/inference_colab.csv`, a single repetition pasted from a Colab session of 8 November whose script,
`colab/inference_bench_t4.py`, was merged into `colab/cost_gpu.py` on 1 December -- and the merge did not carry the
cold-start part over. So the number has no spread, no purge, and no code that would reproduce it. Against a laptop column
that now reads median [range] over 20 purged repetitions, it is the one cell measured a different way.

**What was added.** `colab/cost_gpu.py` gained a fourth phase, `coldstart`, and the knobs to run it alone
(`PHASES_DEFAULT = "coldstart"`, a few minutes against the full file's 35). Three decisions in it are worth stating:

* **The child is `cost.py`'s own body, phase for phase.** numpy is imported before the clock starts, because the parent's
  total covers it and a user waits for it too; then TensorFlow and Keras with one intra- and one inter-op thread; then
  `keras.models.load_model` on the released `WT-SPCAS9.keras`; then one prediction on a single zero row of the model's own
  input shape. The total is timed from the parent, so interpreter start-up is inside it. Only then do the two machines'
  numbers mean the same thing.
* **crisprHAL 2 is measured twice on the same VM**, once with the card visible and once with `CUDA_VISIBLE_DEVICES`
  emptied, and a FACER-shaped stand-in runs beside them. A T4 figure next to a laptop figure confounds the device with the
  machine -- a Colab VM has 2 vCPUs against this laptop's 10 -- so the comparison the paper can defend is GPU against CPU
  *on one machine*, with the laptop column as the third point.
* **The run cannot report a CPU fallback as the card.** The child asserts that TensorFlow sees a GPU in the card's case and
  sees none in the control's, and refuses the repetition otherwise. The page cache is dropped before every child where
  `/proc/sys/vm/drop_caches` allows it (Colab runs as root; macOS does not have it), and whether the drop succeeded is
  written into the row's own `placement`, so a warm repetition can never be pooled with a cold one.

**Checked here, on the part that does not need a card.** Run on this laptop under `.venv-crisprhal` with the GPU case
skipped and no purge, six repetitions, the new phase returns crisprHAL 2 at a median **1.883 s** total over the five warm
ones [1.878, 1.898] -- import 1.540 [1.533, 1.551], load 0.056 [0.055, 0.056], first call 0.095 [0.095, 0.097]. The
comparison is `cost_coldstart.csv`'s own warm rows for the same model on the same machine, repetitions 2 to 20: total
1.943 [1.897, 2.069], import 1.590 [1.560, 1.676], load 0.056 [0.054, 0.062], first call 0.095 [0.092, 0.105]. Load and
first call agree to the third decimal and the totals are 3% apart under a different virtual environment, so the Colab file
measures what `cost.py --what coldstart` measures; what it has not measured is a GPU. The first repetition of either run is
the odd one out (2.83 s here, 6.101 s there), which is section 151's point about the page cache, not a new one.

**Measured** (Colab, Tesla T4, 2 vCPU, 20 repetitions per case, `results/cost_gpu_coldstart.csv`; the user: "yes, run it
in the browser yourself"). Medians with the observed range:

| case | total | import | load | first call |
| --- | --- | --- | --- | --- |
| crisprHAL 2 on the T4 | **10.674** [9.652, 13.604] | 6.268 | 1.855 | 0.689 |
| crisprHAL 2, same VM, card hidden | **8.602** [7.656, 9.067] | 6.396 | 0.347 | 0.497 |
| FACER-shaped stand-in, same VM | **1.450** [1.391, 2.082] | 1.040 | 0.080 | 0.003 |

**The card makes the cold start worse.** On one machine, with nothing else changed, having the T4 visible costs
**+2.073 s** -- +1.508 s of it in the load phase, where the CUDA context is created and the weights are placed, +0.192 s in
the first call, and -0.128 s in the import, which is the same work either way. A GPU does not shorten the wait before the
first guide is scored; it lengthens it by a quarter, and only pays once enough guides follow.

**The published 9.9 s is not wrong, it is one draw.** It lies inside the measured range but below the median, and the
median is 10.674. Table 12's GPU cell can now read like its neighbours.

**The purge did not run here, and the rows say so.** Colab's sandbox refuses `/proc/sys/vm/drop_caches`, so every row is
labelled `warm cache` and none can be pooled with the laptop's purged column. The comparison that is legitimate is against
`cost_coldstart.csv`'s warm rows, and it is made below.

**What the machine does to the ratio, which is the paper's actual claim.** crisprHAL 2 over FACER is 2.79x on this laptop
warm, 2.67x on it purged, **5.93x on the VM's 2 vCPUs** and **7.36x on the T4**. The ratio is not machine-invariant: it
roughly doubles on the slower machine, because TensorFlow's import scales 4.02x from laptop to vCPU (1.590 to 6.396 s)
while XGBoost's scales 1.77x (0.589 to 1.040 s). Importing is 53-82% of every total, so the model with the heavier import
is punished hardest by a slow machine. **The laptop number is therefore the conservative one**, and the paper is right to
quote it: a cloud vCPU, which is where cold start is actually paid, would make FACER's advantage look twice as large.

**Carried into the paper** (the user: "yes, update the cell"). Table 12's GPU cold-start cell was 9.9 and now reads
10.674 [9.652, 13.604]. It is the only place either live tab states that figure -- the tabs were searched for the old value
and for every form of "cold start" before the edit -- so no prose went stale with it. Appendix G's provenance line for Table 12 was extended in the same
pass, on the user's say-so, from four files to five -- and then, once the cell became an em dash, the fifth name was
**moved on 22 December to appendix D.2's own `File:` line**, the section that states the GPU measurements were taken on
Colab T4s. Appendix G's Table 12 line is back to its four files, and the measurement is cited where it is described
rather than against a table that no longer shows it. Two things remain, and are entry 47 of
`PAPER_EDITS.md`: the caption does not say that this one cell is warm-cache while the other four are purged, and the
counterexample -- the card costing 2.073 s rather than saving any -- is in no part of the paper. Both are sentences.

**One caveat on the FACER row.** It is a stand-in of the shipped shape (4,000 trees, 450 columns) fitted on random rows, so
its file is 6.04 MB (the run's own line, not a column of the csv) against the released model's 10.455 MB. A full-size artifact would add roughly 0.06 s of load, which
moves 1.450 to about 1.51 and 5.93x to about 5.7x. Nothing here turns on it.

## 152a. The GPU cold start comes back warm, and says the card makes startup worse (21 December)

The cold-start phase designed in section 152 above -- three phases, 20 repetitions, the page cache dropped where /proc
allows it, crisprHAL 2 measured twice on one VM so that the device is not confounded with the machine -- was run on a T4.
Its design is not restated here.

**Colab refused the purge.** All 240 rows of `cost_gpu_coldstart.csv` are labelled `warm cache`; the container does not
permit dropping the page cache. So there is no cold GPU figure, and none is obtainable there. These are warm-process
numbers, the category the paper stopped using the same day, and they do not go in Table 12's cold-start column.

**What the run does establish, and it is better than the cell.** On one VM, one interpreter, 20 repetitions each,
crisprHAL 2 starts in **8.602 s** [7.656, 9.067] with the card hidden and **10.674 s** [9.652, 13.604] on the T4: the card
makes cold start **2.07 s slower**. The cost is device initialisation, which purging cannot reach in any case because it
is per-process state rather than cache -- the load phase goes 0.347 s to 1.855 s, and the first call 0.497 s to 0.689 s.
A FACER-shaped reference on the same VM's CPU starts in 1.450 s [1.391, 2.082].

**And it shows why the old cell was never comparable.** Within the VM crisprHAL 2's startup is 5.9x FACER's; on the laptop,
purged, it is 2.67x. Same software, a ratio differing more than two-fold, because a 2-vCPU VM punishes TensorFlow's import
far more than the laptop does. A column holding both measures the machine. Entry 46 of `PAPER_EDITS.md`; the cell is
unchanged pending that decision.

**The cell is now an em dash.** Nobody would choose a card to pay a cold start: the GPU helps training (326.2 s against
1037.3 s) and nothing else in this table, and the measurement shows it makes startup worse. Pricing it was pricing a
configuration no user would adopt. The within-VM result goes to the cost appendix, where it answers the objection that a
GPU would close the startup gap -- it widens it.

**`FACER default` no longer needs measuring.** The report carries tuned FACER alone now, so there is no second FACER row
whose cold start would need a marginal load rate; the upper bound in section 151, 200x inside the noise, is enough.

**The size file, not the artifact, is what is stale.** `models/facer.ubj` and `model_size.csv`'s `FACER tuned` row agree
on 4,000 trees and 450 columns -- base (102) + family A (348), so the release is tuned FACER + family A -- and disagree on
every quantity that depends on the fit: 229,716 nodes against 223,080, 116,858 leaves against 113,540, 10,454,987 bytes
against 10,229,364. Identical counts would have meant one fit saved twice; different counts mean the size file measured a
model that was never released, and its `sha256` and `commit` fields for that row are empty, so that fit cannot be
identified. Regenerating those rows from the released artifact moves Table 12's storage cell to 10.46 MB and the
discussion's "6% larger" to 8.5%. Entry 45.

## 153. The size file was not stale after all: a correction to section 152a (22 December)

Section 152a and commit `9d56b17` say `model_size.csv` "measured a model that was never released". **That is wrong**, and
the check that would have caught it was reading `model_size.py`'s own docstring before trusting a byte comparison.

It refits FACER "on the training part of the first fold of a five-fold split with seed 41", and records `n_train = 26853`
-- exactly 0.8000 of the 33,567 curated guides. The shipped `models/facer.ubj` carries `n_train = 33567` in `facer.json`.
The two are the same configuration fitted on different amounts of data, so 223,080 nodes against 229,716 and 10,229,364
bytes against 10,454,987 are what they should be, not a discrepancy. A re-run with the same seed reproduces the row byte
for byte; regenerating it would have changed nothing. The empty `sha256` and `commit` fields are untidy and were not the
cause.

**What survives is narrower.** Table 12's FACER row mixes conventions: the storage cell is the fold-fitted model while the
cold-start cell loads the release. A reader takes a storage column to mean the download, which is 10.46 MB. Entry 45 of
`PAPER_EDITS.md` sets out the two coherent ways to resolve that and recommends moving storage to the release; the cell is
unchanged pending that decision, and the qualitative claim is unaffected either way.

## 154. Two sessions, one clone: what collided and what it cost (22 December; the user: "mark the caption about the warm GPU cell")

Three corrections and one unresolved disagreement, all from the same cause -- this session and a parallel one editing the
same files and the same live document.

**The em dash was deliberate, not a stray keystroke.** Section 152a above says the GPU cold-start cell was found reading
"—675 [9.652, 13.604]" and infers a later keystroke in the live document. **That inference is wrong.** The other
session's own section 152a states "The cell is now an em dash" and argues the cell should hold no number: a warm-cache
median does not belong in a column whose other cells are purged. What was seen was that edit applied incompletely -- "10."
replaced by an em dash, "675 [9.652, 13.604]" left behind. The diff was read correctly; the motive was guessed, and the
guess was wrong. **A diff shows what changed, never why.**

**The cell has now been edited in opposite directions by the two sessions.** This one set it to the measured median on the
user's instruction; the other blanked it on its own argument. It currently holds **10.674 [9.652, 13.604]**. Which is
right is the authors' call, and entry 49 of `PAPER_EDITS.md` states both cases rather than settling it.

**The median is a tie, and three roundings of it disagree.** The 20 T4 totals have central observations 10.663 and 10.686,
so the median is exactly 10.6745. `f"{m:.3f}"` renders that 10.675, while `round(m, 3)` and pandas' `.round(3)` both give
10.674. This section and the Doc cell said 10.675 and now say **10.674**, which is what the run's own printed summary
shows and therefore what a reader re-running it sees; the other session's section already said 10.674, so the two agree
again. The same tie sits under the card-hidden total, 8.6015, now written **8.602**. The card's cost, 2.073 s, is the
difference of the two exact medians and is unaffected. Commit `88bfbd1`'s message still says 10.675 and cannot be
rewritten; this paragraph is the correction.

**The audit could not have caught it**, which is the part worth keeping. `chk` compares `round(got, dp) == round(want, dp)`,
so a value sitting on a rounding boundary passes against either neighbour: 10.675 and 10.674 both round to the same thing
under that test. **A tolerance test hides exactly the disagreement it is meant to find when the quantity is a tie.** Where
a figure is a median of an even sample, pin the two central observations as well, or quote one digit fewer.

**`PAPER_EDITS.md` lost two entries to a stale-copy overwrite.** Entries 46 and 47, written here on 21 December, were gone
by the next read: the other session rewrote the file from a copy that predated them. They are restored as **48** and
**49**, under free numbers because that session's section 152a already refers to an entry 46 of its own. Nothing was lost
permanently -- both were still in this session -- but nothing in the file said they had ever existed. **Append-only
writing protects your own additions and does nothing about someone else rewriting the whole file.**

**Both sections are numbered 152.** This one and the other session's, written independently about the same measurement;
its section 153 corrects its own 152. Renumbering someone else's section is not this session's call, and renumbering this
one would break the entries that cite it, so they stand as a pair, and this section is 154.

## 155. The electron trick and the quantum tables are two different mechanisms, checked against the matrix (22 December; the user asked whether a claim is true)

The claim put to this session: *"'Look at no. of electrons' only decodes the 20-mer. The 316 QCT columns come from
k-mer lookup tables."* **Both halves are true**, and both were re-checked against `data/interim/qct_columns.csv` rather
than against the docstrings that assert them.

**The decode.** The 20 `p{i}monomer.No.electronsraw` columns take exactly four values over all 13,880 rows -- 42, 48, 50,
56, the valence-electron counts of C, T, A and G -- so each position inverts to a base and the output is the 20-mer,
nothing else. 13,879 of the 13,880 rows decode completely; one has a missing monomer value and is flagged rather than
guessed. The reason it works is that this column is **injective over the four bases**, and most are not: `basepair.
No.electronsraw` is 98.0 for all four, `basepair.Hbond.energyraw` takes two values. Of the five units only the two
monomer descriptors separate all four bases, so the electron column is not a general key, it is the one that happens to
invert.

**The tables.** The 316 columns are 5 molecular units x their descriptors x their positions:
basepair 3 x 20 = 60, monomer 2 x 20 = 40, dimer 4 x 19 = 76, trimer 4 x 18 = 72, tetramer 4 x 17 = 68. Each descriptor
is one lookup keyed by the k-mer at that position -- 4, 16, 64 or 256 keys -- which is 1,364 stored values in
`qct_lookup_tables.json`. **Regenerating all 316 columns from those tables for the 13,879 decoded guides reproduces the
published matrix in every cell**: 188 columns bit-for-bit and the other 128 to within 5e-7, which is the tables' own
6-decimal storage against the matrix's 8. So the two mechanisms are disjoint: the electron columns give the sequence,
the tables give the descriptors, and the electron columns are themselves 20 of the 316.

**An off-by-one found on the way, and corrected.** `decode_v_columns.py` opened "Work out what the 5,888 `V####` columns
are" and repeated 5,888 as the column count. The matrix holds **5,887** V columns; 5,888 is the one-hot candidate space
(80 + 304 + 1152 + 4352), one of which never appears. Every other document already said 5,887 -- `README.md`,
`CODE_MAP.md`'s prose, `PROGRESS_REPORT.md`, `results/RESULTS.md`, and `report_checks_R1` pins it -- so this was one
file's docstring against the rest of the project. Fixed there; `CODE_MAP.md`'s generated row still quotes the old first
line and will correct itself the next time the map is regenerated, which is the other session's file today.

## 156. Four columns of the published matrix are corrupted by a digit that did not fit (22 December; the user: "chase it and write it up")

Section 155 left a loose end. Checking the claim about the electron decode, the 29 named descriptors turned out to
divide three ways: 17 regenerate exactly from the 20-mer (the 16 dinucleotide counts and `sgRNA.gcsgRNA.raw`, every
decodable row, no tolerance), 8 need more than the guide (folding, melting temperature, the four PAM indicators, the two
distances), and **4 -- the mononucleotide counts `AsgRNA.raw`, `CsgRNA.raw`, `GsgRNA.raw`, `TsgRNA.raw` -- disagreed
with the sequence on hundreds of rows for no reason I could state**. That is now stated.

**It is not our decode.** The published mononucleotide counts can be derived from the published *dinucleotide* counts
without using our sequences at all: the count of base b in positions 1-19 is the sum of the sixteen columns beginning
with b. Done that way the mono columns disagree with their own file on **exactly the rows they disagree with us on**,
cell for cell -- 232 for A, 486 for C, 705 for G, 664 for T. The matrix contradicts itself, and our reading of it is
not involved. Every row has the full 6,234 fields, so nothing is a parsing artefact either.

**The rule, and it is exact.** The four counts were written in the order **A, C, T, G** -- not the alphabetical order
their column names are stored in -- into fields one character wide. A count of ten or more does not fit. Its second
digit spills into the next field and pushes the rest along, and the fourth value falls off the end:

| | A | C | T | G |
|---|---|---|---|---|
| true counts of `CACACCAGAATCATCAATAA` | 10 | 6 | 3 | 1 |
| written as characters | `1` | `0` | `6` | `3` | (the `1` of G is lost) |
| so the file reads | A = 1 | C = 0 | T = 6 | G = 3 | |

**This reproduces all 795 affected rows, with no exceptions**, and the next best write order (C, A, T, G) reproduces
321. The affected set is exactly `{rows where some base occurs 10 or more times}` -- 795 of 13,879 decodable rows,
5.73% -- which is why the corruption was invisible to a spot check: 94% of the file is correct, and the four columns
sum to 20 on every correct row and to between 3 and 11 on every corrupted one.

**Who it hits is not random.** A base reaches ten occurrences in a 20-mer only when the guide is compositionally
lopsided, so the damage falls on exactly the guides a composition feature is there to describe. The overflowing base is
C in 264 rows, A in 232, T in 220 and G in 79. The affected guides are slightly AT-richer (mean GC 49.6% against 51.1%)
and **measurably less active: median `cut.score` 25.55 against 27.47, a difference of -1.92 [-3.41, -0.58]** over 2,000
bootstrap resamples at seed 41. A corrupted feature that correlates with the label is worse than a noisy one.

**It costs this project nothing**, which is worth saying plainly rather than implying a narrow escape. All 29 named
descriptors were excluded long before this was found -- the base set is 316 QCT + 5,853 indicators = 6,169 -- so no
model here has ever read these four columns. The finding is about the published input, not about our pipeline.

*Limits.* This is the **released** 13,880-row file. Noshay et al.'s iRF was trained on 40,468 sgRNAs, a matrix we have
never seen, and nothing here says whether that one carries the same defect; it would be a guess either way. Nor does
this touch their result: how much four of 6,232 columns moved their model cannot be read off the released file, and no
ablation of ours has isolated them.

## 156a. The storage cell becomes the download, and crisprHAL 2 stops being measured less (22 December)

**Storage.** Table 12's FACER cell is now **10.45 MB**, the released `models/facer.ubj`, and the discussion's "6% larger"
is "8.5%". The cell and the cold-start column now describe one object; before, storage was the fold-fitted model and cold
start loaded the release. `model_size.csv` keeps its 10.23 MB, which is correct for a fit on 26,853 guides, and
`report_checks_R7` keeps pinning it; `report_checks_R6` gains three pins on the released artifact. 10,454,987 bytes is
10.454987 MB, so it prints 10.45, not 10.46 -- an error caught by computing the pin rather than asserting it.

**Repeats.** `hal()` hardcoded `{1: 200, 100: 40, 10_000: 8}`, two thirds of the `REPS` every other model uses, and
`hal_fit` fitted 3 times against 5 elsewhere. Not a stale run: the sessions are 20:03 and 20:05 on 19 December. It matters
because the observed range grows with the count -- resampling FACER tuned at batch 100 gives mean widths of 0.0049 ms at
8 draws against 0.0079 at 60 -- so the model with fewer repeats looks steadier than it is. `hal()` now uses `REPS` and
`hal_fit` defaults to 5. The inference re-run costs under two minutes; the fits about 87.

**Deferred to that re-run:** Table 12's inference and training brackets move from interpolated percentiles to mean with a
95% interval, the convention the user chose. Entries 51 and 52.

## 157. The re-run was authorised and turned out to be unnecessary (22 December; the user: "re-run E.1 with per-fold output. calculate all of the CI's whenever they are necessary")

Appendix E.1 quoted seven point estimates with no spread, and `ablation_main.csv` keeps only a mean and a fold sd, so
the plan was to re-run the seven arms with the fold values retained -- about ten minutes, and a stated risk that the
re-run would move numbers already in print. **It was not needed.** `run_ablation.py` checkpoints every fold to
`results/folds_<tag>.csv` so a run can resume, and that checkpoint is also a record of the spread. `folds_main.csv` was
still there with all seven arms at 25 folds on the same seeds. Every stored mean reproduces `ablation_main.csv` and the
appendix cell exactly -- baseline 0.5273, `a_flank` 0.6068, Δρ +0.0795, and so on for all seven -- so the intervals
rest on the numbers that are already published and **nothing moved**. The lesson is cheap to state and worth keeping:
before re-running an experiment for its spread, look for the fold file the harness wrote for resumability.

The same key opened three more tables, found by **matching each appendix value to the mean of every fold file on disk**
rather than by guessing filenames -- 450 of them, and `folds_shift1000.csv` is not a name anyone would have reached for
from a row that says "1000".

| table | the interval is on | source | n |
|---|---|---|---|
| E.1, published matrix | Δρ, paired against the baseline of the same folds | `folds_main.csv` | 25 |
| E.2, external matrix | Δρ, paired t, as PROGRESS_REPORT already quotes | `ablation_paper_folds*` | 15 |
| E.3, joint stacks | Δρ, paired against the curated baseline | `folds_joint_*`, `folds_curabl_baseline.csv` | 25 |
| E.4, shift null | **ρ itself** -- that row has no Δρ column | `folds_shift<offset>.csv` | 15 |
| E.5, GC strata | Δρ, paired, within each stratum | `folds_gcstrat<i>_*.csv` | 15 |

Two things were done deliberately. E.4's seven intervals went on a **second line inside each cell** rather than
widening a row that is already seven columns of numbers. And in E.3 the rows `Baseline + A + K` and
`Baseline + A + I + K` both read **+0.1882** while their intervals differ in the third decimal of the lower bound
([+0.1850, +0.1913] against [+0.1851, +0.1913]), so every interval was matched to its row **by the row's label**, never
by its value -- the one table where a position slip would have been invisible.

**What still has none, and why it is not stubbornness.** F.1, F.5.3 and F.6.1 have no fold file anywhere on this
machine. They are the human-boundary runs, whose results live in a teammate's folder, and the fold files on our side
(`folds_human_*.csv`) hold five folds at a single seed -- below the three-seed standard this project holds itself to.
Giving those rows an interval means re-running someone else's experiment, which is a different request from this one.

`scratchpad/audit_ci.py` recomputes all 35 intervals from the fold files: 45 checks, 0 mismatches (E.2 is checked
twice, against the stored summary and against a paired t rebuilt from its own folds).

## 158. One scheduling stall is 6% of a mean, and a derivative check caught it (22 December; the user: "also fix the derivative check failure from their entry")

The parallel session's PAPER_EDITS entry 52 noted, while counting repeats for a change of convention in Table 12, that
CatBoost at batch 1 carries a single measurement far above the rest. Quoting those two numbers in PAPER_EDITS is what
broke `verify_numbers.py`'s derivative check, which requires every number in a derivative document to resolve to one of
the four sources. **Checked against the file rather than taken on trust, the observation is exact**, so this section is
the source it resolves to.

`cost_repeats_inference.csv`, CatBoost (cat167x) at batch 1, as the file stands on 22 December with 300 repeats:

| | ms per guide |
|---|---:|
| median | **0.8385** |
| largest observation | **16.0808** |
| second largest | 1.1091 |
| mean, all 300 | 0.8986 |
| mean, dropping the largest | 0.8479 |

The gap between the largest and the second largest is what makes this a stall rather than a tail: 16.0808 is **19.2
times the median** while the largest of the other 299 is 1.32 times it. One observation in 300 lifts the mean by **6.0%**,
which is larger than the distance between CatBoost and LightGBM at this batch (medians 0.8385 and 0.7606), so a mean
would reorder two models on the strength of one scheduling hiccup.

It does not touch Table 12, which prices batch 100. It matters because the fix proposed in that entry is to replace the
table's interpolated percentiles with a mean and a 95% interval: at batch 100 that is sound, at batch 1 a mean would
carry the stall. A median, or a mean with the outlier stated, is the safer convention wherever batch 1 is quoted --
`results/RESULTS.md`'s batch-1 ratios being the place to check.

*Limit.* These are the repeats as they stand today. That entry's own re-run is in flight and will rewrite this file, so
the values are a record of what was there when the check failed, not a claim about what the file will hold tomorrow.

## 159. The parity re-run lands, and I read one claim as safe that was not (22 December; the user: "update entry 28 and both pins when it lands")

The re-run section 156a deferred finished at **16:39**: `hal` at 15:07 and `hal_fit` at 15:10, each one session, each writing
over crisprHAL 2's old rows rather than appending -- every crisprHAL 2 row in `cost_repeats_inference.csv` now carries the single
stamp `2026-12-22 15:07`, which is what makes the medians below a measurement and not a mixture. Repeats went **200/40/8 to
300/60/15** at batches of 1, 100 and 10,000, and the fits **3 to 5**. No other model moved: BoostMEC's batch-100 median is
bit-identical at 3.072026 ms, and the only other change in either file is a float round-trip in FACER default's last digit.

**What moved.** crisprHAL 2 got faster to score and slower to fit:

| | before (200/40/8, 3 fits) | after (300/60/15, 5 fits) |
|---|---|---|
| inference, batch 1, ms/guide | 15.7446 | **14.0144** (-11.0%) |
| inference, batch 100 | 1.3772 | **1.3414** (-2.6%) |
| inference, batch 10,000 | 1.2216 | **1.2181** (-0.3%) |
| fit, median wall seconds | 1,037.257 | **1,049.593** (+1.2%) |
| fit, median minutes | 17.288 | **17.493** |
| fit, median CPU minutes | 160.28 | **163.96** |

and the ratios the paper and the ledger quote follow: BoostMEC over crisprHAL 2 at batch 100 **2.231 to 2.290**, crisprHAL 2 over
the frozen model **24.99 to 22.24** at batch 1, **19.06 to 18.564** at 100 and **15.20 to 15.16** at 10,000, and the fit ratio
**41.036 to 41.524** against the shipped model and **80.232 to 81.187** against the frozen one.

**The audit reads 5,407 checks and 34 mismatches, and 33 of them are this one model.** Five in `paper_marks`, twenty in
`paper_numbers_D`'s D.15 block, eight in `report_checks_R6`; the thirty-fourth is `results/INDEX.md`, four tracked files the
index does not list, which belongs to the session that added them. Three were closed here, which is the whole of what was asked:
entry 28's "2.2 times the CNN" is **2.3**, and the two pins that carry it and the Conclusion's inference ratio now read 2.3 and
**18.6**. The remaining twenty-nine are section 156a's own deferred work -- Table 12's cells and brackets, entries 51 and 52 --
and are left to it rather than raced.

**The number the re-run was watched for moved after all, and the reasoning here was wrong** (corrected in section 161, the
same evening). What this section claimed is that the Conclusion's inference claim could not have gone stale because the `[65]`
pin behind it reads `e2e_crisprhal.csv` and `e2e_facer.csv`, an instrument last written on 20 November and 1 December and
untouched by this campaign. The pin does read those files, but the sentence does not: its figures are Table 12's, and Table 12
is measured on `cost_repeats`. The band moved to **13 to 19** the same day. Which file a pin happens to read is not evidence
about where a sentence got its number. `cost_repeats_inference.csv` is a second reading of the same quantity, and at batch 100 it now
gives 18.564 where the e2e files give 19.020, the repeats reading 2.4% below the e2e one -- a disagreement between two
instruments measuring one thing, which is worth more than either number alone and is why the pin that carries it is kept.

**What did move in the paper is the fitting figure, and it moved by half a unit at a rounding boundary.** The Conclusion reads
*"the frozen FACER achieved 41 times faster model fitting"*; that ratio is now **41.524**, which rounds to 42. The sentence has
already been 81, then 80, then 41 -- the first two on this side's reading of a three-fit median, the third when the comparison
moved to the shipped model -- so a fourth change on a 1.2% shift in the numerator is the authors' to make or decline, and the
exact value is recorded here rather than rounded into the entry. Table 12's crisprHAL 2 row carries the same shift in two cells,
**1.3772 [1.3733, 1.3863]** and **1037.3 [1021.6, 1039.2]**, both of which section 156a is already rewriting to mean and interval.

**Three pins in the `[65]` block are now orphaned rather than stale.** They read the fit ratio against the frozen model -- 80.2,
80.1 and 12.81 -- and their comment says they are pinned "against the live sentence". That stopped being true on 20 December,
when the sentence moved to 41x against the shipped model, which `report_checks_R6` pins instead. Re-pointing them at 81.19 would
assert the paper says 81x when it says 41x, so they are left failing and flagged: what they need is a decision about whether a
ratio the paper no longer quotes should still be pinned at all.

**Section 158 is unaffected.** Its CatBoost figures come from the `2026-12-19 20:03` session, which this re-run did not touch;
re-read after the landing they are unchanged to four decimals -- median 0.8385, largest 16.0808, second largest 1.1091, 19.18x
against 1.32x, and LightGBM's 0.7606. The limit that section stated has been discharged.

## 159a. Equal repeats, and Table 12 moves to mean with a 95% interval (22 December)

**The re-run.** `cost_repeats.hal()` now uses the shared `REPS` and `hal_fit` defaults to 5, so every model in
`cost_repeats_inference.csv` has 300, 60 and 15 repeats at batches of 1, 100 and 10,000, and crisprHAL 2 has five fits
rather than three. Two figures moved: scoring at batch 100 from 1.3772 to **1.3525** mean (1.3414 median) and the fit
from 1037.3 to **1063.5** mean (1049.6 median). Both parts replace that model's rows rather than appending, so all five
fits come from one session (15:07, 22 December) instead of mixing November and December state.

**The convention.** On the user's instruction Table 12's three measured columns now carry **mean [95% CI]**, Student-t
at each cell's own repeat count, cold start included so that the table holds one convention and not two. The
discussion's "41 times faster model fitting" becomes 42, and "13 to 21 times faster end-to-end inference" becomes 13 to
19: the span across batches has narrowed from 12.6-21.6 to 12.6-19.0, because crisprHAL 2's batch-1 figure fell.

**Where the two conventions now sit side by side.** `report_checks_R6`'s existing pins, `paper_numbers_D`'s `[D15]`
block and `RESULTS.md` are all on medians, which is right for documenting the files, and another session had already
repinned them against this same re-run (41.5x, 17.5 min, 1050 s, 2502 guides). Converting those underneath it would
have thrashed, so Table 12's own cells are pinned in a separate marked block instead -- 23 checks, 0 mismatches, with a
comment naming the convention it guards and saying it is the block to remove if the table reverts.

**Still for the authors.** The column headers do not say the cells are means with a 95% interval, so a reader cannot
tell what the brackets are; and BoostMEC remains the one model timed in its own session, 24 November, Docker having
been down. Entries 51 and 52 of `PAPER_EDITS.md`.

## 160. Every superseded crisprHAL 2 number is replaced, and six pins are retired rather than re-pointed (22 December; the user: "retire them. whenever a new number comes up and is better than an old number, remove all traces of the old one and put in the new")

Section 159 left twenty-nine mismatches standing on the grounds that they were another session's deferred work. That was the
wrong call: a better measurement had arrived and the old one was still being quoted in six places. The rule now is that a number
superseded by a better measurement is replaced everywhere it is quoted, in the same pass that establishes the new one.

**Six pins retired, not re-pointed.** The `[65]` block carried the fit ratio against the frozen model -- **80.2x**, **80.1x**,
the arithmetic `1037.3 / 12.9` on Table 12's old cell, and three figures that existed only to argue 80 against 81. The paper
stopped quoting that ratio on 20 December, when the sentence moved to the shipped model, so there was nothing for them to be
pinned *against*; re-pointing them at 81.19 would have asserted a figure the paper does not carry. The frozen model's own fit,
12.9 s, is still pinned in D.15, so nothing measured was lost. The audit went from 5,407 checks to 5,401.

**Twenty-three numbers replaced.** In `paper_numbers_D`'s D.15 block: crisprHAL 2's repeats 200/40/8 to **300/60/15**, its
batch-1 median 15.7 to **14.0** ms/guide and batch-100 1.38 to **1.34** (batch 10,000 still prints 1.22), the ratio against the
frozen model 25.0 [24.9, 25.1] to **22.2 [22.2, 22.3]** at batch 1 and 19.1 [19.0, 19.1] to **18.6 [18.5, 18.7]** at 100, the
fits 3 to **5**, their median 1,037 s to **1,050** and 9,617 CPU-seconds to **9,838**, the fit in minutes 17.3 to **17.5** and
its shortest 17.0 to **17.4**, 160 CPU minutes to **164**, 9.3 cores busy to **9.4**, and the fit ratio 41 to **41.5**. In
`report_checks_R6`: the same 1,050 s, 41.5x and 17.5 min, the unpinned trace over the table's own fit 1.23 to **1.21** and its
wall-clock 1.71 to **1.69**, cold start over scoring the table's 100 guides 22x to **23x**, the guides at which startup equals
scoring 2,495 to **2,502**, and crisprHAL 2 over FACER at batch 100 14.8x to **14.4x**. In `PROGRESS_REPORT.md`: the fit ratio
in Finding 7 and in two sentences of Part 5, and Table 12's own row, 1,037 s and 41x to **1,050 s** and **41.5x**. In
`results/RESULTS.md`: 21.6/14.8/12.6 to **19.3/14.4/12.6**, 1.38 to **1.34**, 17.3 min to **17.5**, 41x to **41.5x**, 22x to
**23x**, 2,495 to **2,502**, and the superseded-claims row's pointer at the live figure.

**41.5 here, 42 in the paper, and both are right** (section 161). The project's own documents report medians, where the fit
ratio is 1,049.593 / 25.277 = **41.524**, and rounding that to 42 would contradict the 25.3 s and 17.5 min printed beside it.
Table 12 moved to means the same evening, where the same two fits are 1,063.5 s and 25.27 s and the ratio is **42.087**. One
measurement, two conventions, two defensible integers: the figure is a function of which statistic the table reports, not of the
data, which is worth more than either number alone.

**One load average was replaced and its description with it.** D.15's "load while scoring those fifteen, highest" went 2.42 to
**2.54**, because the highest now comes from a different day: the December pair was `inference` and `hal` chained in one session
on 19 December, and crisprHAL 2's half is now 22 December. The assertion that there are two December sessions still holds and
would have passed in silence, so the comment claiming they are chained was corrected -- the two are two days and nineteen hours
apart, which is a weaker guarantee than the one the comment stated.

**The four unlisted result files were mine, not another session's.** `cost_gpu_coldstart.csv` (section 152a) and the three
`library_*` files of the library-choice tests were tracked but absent from `results/INDEX.md`, and I had put them down to the
parallel session without checking; `git log` names my own commits. Regenerating the index with `code_map` listed them and also
refreshed the generated row for `decode_v_columns`, which still described **5,888** `V####` columns after that count was
corrected to 5,887 this morning -- a stale number that survived because the row is generated and the generator had not been run.

**The audit is green: 5,424 checks, 0 mismatches, exit 0**, the first clean run of the day.

## 161. One measurement, two conventions, two right answers -- and a third collision in the same clone (22 December)

The parallel session committed `67ec098` at **20:12**, eleven minutes after the sweep of section 160 reached the working tree,
and that commit carries both sessions' work: its own move of Table 12 to mean [95% CI] **and** every file section 160 had edited
but not yet committed. This is the third collision in this clone today and the first in that direction. It was not a clobber --
its message names the repinning it found and says it deliberately did not convert those pins underneath, pinning Table 12's own
cells in a separate block instead. Cooperative, and still the reason to commit a sweep in the same breath as making it.

**Both of us changed the same figure to different values, and both are right.** The fit ratio is **41.524** on medians
(1,049.593 s against 25.277) and **42.087** on means (1,063.5 against 25.27). Section 160 put 41.5 through
`PROGRESS_REPORT.md`, `RESULTS.md` and the D.15 and R6 pins, which report medians; section 159a put 42 in the paper, whose table
now reports means. The inference span behaves the same way: 12.56 to 19.26 on medians, 12.55 to 18.99 on means, and both print
as *13 to 19*. So the integer in the Conclusion is a function of which statistic the table reports, not of the measurement, and
the two documents disagree on purpose. What is **not** right is a document that reports medians quoting a mean-derived integer,
or the reverse, which is what would have happened had either sweep been applied across both.

**My reasoning in section 159 was wrong and is corrected there.** I argued the Conclusion's "13 to 21 times" could not have gone
stale because the `[65]` pin behind it reads the `e2e_*` files, which this campaign never touched. The pin does read those
files; the sentence does not. Its figures are Table 12's, and Table 12 is measured on `cost_repeats`, so the band moved the same
day. **Which file a pin reads is evidence about the pin, not about where a sentence got its number** -- the same mistake in kind
as a claim about where a number lives being unaudited until that place is read, and the Doc read that would have caught it is
the one I did not do for that sentence.

**And the green run is not mine alone.** The audit went 5,407 checks to 5,401 when six pins were retired and then to **5,424**,
and I had put the 23 back down to regenerating the results index. They are the other session's Table 12 block, already in the
working tree when the audit ran. The clean run -- 5,424 checks, 0 mismatches -- is jointly owned.

**Four section numbers in this file were used twice, and are not any more** (the user: "renumber them and add the check. if
things repeat just keep 1 copy"). `143`, `152`, `154` and `155` each headed two sections -- 167 headings, 163 distinct -- and
the file had stopped ascending: 155, 156, 154, 157, 158, 159, 155, 160, 161. I found three of the four by eye and had to be
corrected by counting, which is the whole argument for a check.

**The fix the file had already chosen.** Section 148's housekeeping note records the same collision on 19 December -- "two
sections were numbered 145; the harness fix of 19 December is now 144a, which is where it belongs" -- so the convention is a
letter suffix at the position the section occupies, not a renumber. Each second copy took one: `143a` (Table 4, after 143),
`152a` (the GPU run, after 152), `156a` (the storage cell, which sits after 156) and `159a` (equal repeats, after 159). Fourteen
"section N" references were repointed after reading each one to see which of the pair it meant -- ten here, three in
`PAPER_EDITS.md`, and `paper_marks`'s `[66]` comment -- and six were left bare because they correctly mean the first copy of
their pair. The alternative, renumbering 143-161 sequentially,
would have rewritten 83 references across 18 files **and** left every past commit message citing a section wrong, which is the
one thing that cannot be corrected afterwards.

**One repeat, one copy.** Section 152a opened by restating section 152's design -- three phases, 20 repetitions, the purge, the
card hidden and visible, the TensorFlow assertion -- point for point. That paragraph now points at section 152 instead and the
section begins with its result. Nothing else in the four pairs is duplicated: the two 143s are `--reproduce` and Table 4, the
two 154s a collision post-mortem and the storage cell, the two 155s the electron trick and the repeat count. Only the numbers
ever repeated.

**And the audit now checks it.** Three checks on `EXTENSION_LOG.md` itself: section numbers used more than once, sections out of
ascending order, and missing numbers in the range -- `(number, suffix)` ordered so that 144 < 144a < 145. Both failure
directions were shown rather than assumed: renaming `156a` back to `155` fails the first two, and renumbering `158` to `1580`
fails the ordering and reports 1,419 missing numbers. 167 headings, 167 distinct, ascending, integers 0 to 161 with no gaps.

## 162. The other session's seven unresolved numbers, recomputed (22 December; the user: "fix their 7 unresolved numbers too")

The derivative check requires every number in `PAPER_EDITS.md` to appear in a document that states where it comes from.
Entries 53 and 54 left seven that did not. Six were right and are recorded here with their derivations; the seventh pair
could not be reproduced by any method and was replaced.

**The three figures for the batch-1 tail** come from `cost_repeats_inference.csv`, CatBoost (cat167x) at a batch of one,
300 repeats, and all three check out:

* **skew +17.19.** This is the *uncorrected* third-moment estimator. The bias-corrected one -- what `pandas.Series.skew()`
  returns by default, and `scipy.stats.skew(bias=False)` -- is **17.2736**. Both describe the same tail; a reader who
  recomputes with pandas gets the second and would think the first wrong, so the estimator is named here.
* **the mean moves 5.65% when one observation is removed.** Exactly **5.6503%**, as a fall from the mean of all 300
  (0.898643) to the mean of 299 (0.847867). Section 158 states **6.0%** for the same stall -- 5.9887% exactly -- because
  it measures the rise from 299 to 300 instead. Neither is wrong and neither should be "corrected" into the other: it is
  the same arithmetic over two bases, like the 41.5 and 42 of section 161.
* **a t-interval of ±11.13%.** t(0.975, 299) = 1.967930 and sd = 0.880270, so the half-width is **0.100015 ms**, which is
  **±11.1295%** of the mean. The entry's point stands: an interval of that width on a quantity whose true spread is a
  fraction of a percent is an artifact of one stalled repetition, not a measurement.

**The GPU row's two cells, 1.0650 ms and 328.6 s, are in `cost_gpu.csv` and entry 54d is right that nothing names it.**
The first is the mean of `score`, T4, `raw contexts on host`, batch 100, n = 60 (median 1.0670 -- the figure the row
carried before Table 12 moved to means). The second is the mean of `fit`, T4, `synthetic contexts`, **n = 3** (median
326.2343), which confirms the entry's note that the GPU fit rests on three repeats against five everywhere else.

**84.97% is arithmetic and reproduces**: 0.6664 / 0.7843 = **84.9675%**, so Table 7's "85.0%" is sound even though the
column it described is gone.

**The two word counts could not be reproduced and have been replaced with counts that state their method.** Entry 54 read
"Report 4,691 words ... appendix 3,902 words". Five extractions of the live tabs were tried -- every token, tokens outside
tables only, tokens containing a letter, the same two without digits -- and none gives both figures; they fall between the
prose-only and full-text counts, and the two tabs do not move together under any one rule. What the entry now says is
**5,092 words in the report and 4,791 in the appendix**, every whitespace-separated token of the tab including table
cells, with the prose-only pair (4,537 and 3,736) recorded beside it. A word count without a stated method is not a
number anyone can check, which is why this one sat unresolved. **Everything else in that read reproduces exactly:** 12
tables in the report and 23 in the appendix, and the marks reconcile -- "8 marks and 2 pending rewrites" in the report is
the 10 ♄ the tab holds, and the appendix holds 2.

Audit: 5,427 checks, 0 mismatches. The derivative check is clean for the first time since those entries were written.

## 163. Two rows that answer the question the appendix now asks, and the last text from this side leaves the paper (22 December; the user: "add cost_gpu.csv to D.2's File line. insert into S12 the other ablations for the high-gain families on top of A")

**D.2's `File:` line now names `cost_gpu.csv`**, which entry 54d asked for. Both cells it sources were recomputed before the
line was changed rather than after: section 162.

**Table S12 gains the two joint arms that were measured and never shown.** `curated_joint.csv` holds six arms and the appendix
showed four of them; the two it did not show are exactly the high-gain families on top of A:

| row | ncols | ρ | Δρ [95% CI] |
|---|---|---|---|
| Baseline + A + I | 6,669 | 0.7075 | +0.1613 [+0.1558, +0.1668] |
| Baseline + A + K | 6,543 | 0.7312 | +0.1850 [+0.1794, +0.1906] |

The intervals are paired t on the per-fold Δρ against `ablation_paper_folds.csv`'s `20-mer, 300 selected` arm over the 15 folds
the two runs share, t(0.975, 14) = 2.144787 -- the same arms, the same baseline and the same formula as `summary_paper_folds`
uses for the five rows above them, so the whole table is like for like. Both rows are positive on 15 of 15 folds.

**They answer the sentence the authors had just written into E.2, and more sharply than the Δρ column shows.** That paragraph
says DNA shape "adds almost nothing once Family A is present", and until now nothing in the appendix let a reader check it. The
reading that answers it is not the gain over the plain baseline but the gain over the 20-mer **plus** Family A, which this design
refits as its own arm (ρ **0.707398**, reproducing `flank_scale.csv`'s aligned arm). Against it, **I adds +0.000068
[-0.001424, +0.001561] on 9 of 15 folds and K adds +0.023766 [+0.022390, +0.025141] on 15 of 15**. The shape claim is therefore
stronger than "almost nothing": the interval straddles zero and fewer than two thirds of the folds move the right way, so on
these folds the family adds nothing that can be told from noise once A is in -- `shared_with_a` is 0.9994. Supercoiling's gain
does not reduce to A: it keeps a quarter of what it earns alone, on every fold. Both figures are in the `File:` line.

**Family A's own row was deliberately not added** to S12: it would have put a second figure for A's gain beside Table 3's, which
is the defect this log has spent the day removing. A's ρ 0.7074 is in the provenance line, where it is the same number Table 3
already prints rather than a rival to it.

**Doing it on the wrong folds first cost nothing but was avoidable.** The rows went in from `curated_joint.csv` -- random-row
folds, 5 seeds, baseline 0.5445 -- against S12's whole-gene 15, and the `File:` line said so rather than hiding it. That was the
wrong answer to a question the repository had already answered: `--paper-folds-on-a` is a third design in the same module,
`ablation_on_a_paper_folds.csv` has been sitting in `results/` since 19 December, and it measures exactly these arms on exactly
these folds. The lesson is the one the module's own flag list states and I did not read to the end: **`--joint` and
`--paper-folds` are alternative designs, so a joint arm on the paper's folds is not a combination of the two flags -- it is a
third design, and it exists.** Check the designs a module offers before concluding a measurement is missing.

**And the last 🜸 left the document.** The report tab carried two, both on sentences written from this side about exactly these
two families -- "Two families not shown here produced larger apparent gains than any family in Table 3" and "Neither is retained
as a finding". Between this evening's two reads the authors rewrote both in their own voice and moved the content into E.2; the
report's only remaining "supercoiling" is a bibliography title. At that evening's read the Doc carried **twelve ♄ and no 🜸** --
ten in the report tab, two in the appendix -- and **no text written from this side survives anywhere in it**, which was the point
of the marker. The ♄ count moves as the authors work and is re-read each time; `PAPER_EDITS.md`'s outstanding list carries the
current one.

## 164. The same protocol mix, found twice in one evening: once in a table I had just written, once in a pin that had been passing for days (23 December; the user: "resolve the two rows' protocol difference by doing them correctly")

Section 163 put two rows into Table S12 from `curated_joint.csv` and stated in the `File:` line that they were random-row folds
while the five rows above them were whole-gene. Stating a mismatch is not resolving one. **It is resolved: the measurement
already existed.** `--paper-folds-on-a` is a third design in `curated_ablation.py`, run on 19 December, and
`ablation_on_a_paper_folds.csv` holds exactly these arms on exactly these folds. The two rows now read:

| row | ncols | ρ | Δρ [95% CI] |
|---|---|---|---|
| Baseline + A + I | 6,669 | 0.7075 | +0.1613 [+0.1558, +0.1668] |
| Baseline + A + K | 6,543 | 0.7312 | +0.1850 [+0.1794, +0.1906] |

against the same `20-mer, 300 selected` arm, over the 15 folds both runs share, by the same paired t that
`summary_paper_folds` applies to the other five rows. The two runs are the same measurement in every respect that matters:
grouping `gene_else_block100k`, `fold_ids(groups, 5, seed)`, `config.N_FEATURES` = 300, `flank_scale._cv`. Checked, not assumed:
the 15 (seed, fold) keys are identical, and the design's refit family A arm reaches ρ 0.707398, which is Table 3's own 0.7074.

**What the correct protocol changes is the conclusion, not the decimal.** The question is not what A+I scores but what I adds once
A is in, and this design measures that directly instead of by subtracting two means. Shape adds **+0.000068 [-0.001424,
+0.001561] with 9 of 15 folds positive** -- an interval straddling zero, `shared_with_a` 0.9994. The random-row subtraction gave
+0.0009 and no interval, which reads as "small"; the right measurement reads as "not distinguishable from nothing", which is a
different claim and the one the authors' sentence needs. Supercoiling is unharmed: **+0.023766 [+0.022390, +0.025141], 15 of 15**.

**Then the same mix turned up in a pin.** `paper_marks.py`'s entry 10 computed shape-on-A as `curated_joint.csv`'s arm minus
`ablation_paper_folds_summary.csv`'s family A ρ -- a random-row numerator and a whole-gene subtrahend -- giving **+0.0018** for
shape and **+0.0253** for supercoiling. Both are now **+0.0001** and **+0.0238**, read from the file that measures them, with
their intervals and fold counts pinned beside them. Two things are worth saying about how it survived:

* **The audit could not catch it.** The expected values had been derived from the same subtraction that the pin performs, so the
  pin agreed with itself. An audit compares a number against its source; it cannot tell that the source is two sources.
* **The paper never carried it.** Neither figure appears in either tab -- the entry-10 sentence was rewritten without quoting a
  number -- so this was wrong in the project's own documents only. `EXTENSION_LOG.md` carried it twice and now carries neither.

**The lesson is about reading a module's designs before concluding a measurement is missing.** `--joint` and `--paper-folds` are
alternatives in the same flag list, so a joint arm on the paper's folds looks impossible: not a combination of two flags. It is a
third design, with its own name, its own output files, and a comment block saying it exists to answer precisely this question --
"what the family is worth once genomic context is already in the model". I inferred absence from two flags not composing instead
of reading to the end of the list. The related habit already in this log -- probe a module's `--help` before deciding what it can
do -- has a converse: **read what a module's designs are before deciding one of them is missing.**

**A recount, because the authors are working in it.** Between the read that section 163 used and the one after these edits, five
marked passages were reworded and one mark came off: the report tab carries **nine ♄**, the appendix two, and still no 🜸. Which
single mark was resolved cannot be said from a substring match when the surrounding prose moved under it, and claiming one would
be the kind of unread assertion this log keeps catching. `PAPER_EDITS.md` now carries eleven with the time of the read.

## 165. Every pin that subtracts across files, checked for the mix of section 164 (23 December; the user: "check the other pins for the same protocol mix")

Section 164's defect was a difference whose two sides came from different protocols. Looking for more of it by reading 5,434
pins is not feasible, and reading the ones that *look* like ratios is how the first was missed, so the search was made
mechanical. `scratchpad/mixscan.py` parses each module of `sgrna/paper/`, maps every variable to the file it was read from --
following `.loc`, subscripts, method chains and plain aliases, repeated to a fixed point -- and reports every subtraction and
division whose two sides carry different files. It flagged **75 distinct file pairs** across fourteen modules.

Most of those are correct by construction: two arms of one protocol often live in two files, and a difference between them is a
quantity. So the flags were triaged by the only question that settles it -- **do the two files share support?** For every pair,
`scratchpad/keycheck.py` compares the `(seed, fold)` key sets, or the timing `session` values:

| verdict | pairs | what it means |
|---|---|---|
| identical support | 8 | the same folds in both files; the difference is paired and sound |
| partial overlap | 5 | one file has more folds than the other -- sound only if the code restricts to the shared ones |
| no shared key | 2 | the two were measured on different machines or by different commands |
| no key columns | 60 | summary files; decided by protocol class instead |

**The five partial overlaps are all correctly restricted, checked by reading each.** `folds_ladder_base_full+a_flank.csv` (15
folds) against `crisprhal_rerun.csv` (5) restricts the ladder with `.query("seed == 41")` and sorts both by fold before
subtracting; `headtohead.csv` against the same file filters both to seed 41; the two width files meet at `fold == 1` and
`batch == 1024`; `flank_scale.csv` against `categorical_encoding.csv` was a scanner artefact, both sides of that subtraction
being `flank_scale`'s own arms with `.dropna()` to align them. The fifth is the interesting one: `crisprhal_wide_window_summary`
minus `crisprhal_rerun` at batch 256 against 1,024 **is** a cross-protocol difference, and it is the point of the check -- its
comment says so and names both batches. A labelled protocol difference is a measurement; an unlabelled one is the bug.

**The two with no shared key are both deliberate and both say so**: the T4 forward pass over FACER's CPU path, which carries
"(different machines)" in its own claim text, and the featurisation-over-fit share, where inference and fit are separate
commands and can never share a session.

**The 60 summary-file pairs were triaged by protocol class** -- random-row curated, whole-gene curated, published matrix -- by
checking each pair where the two sides fall in different classes. All of them are the comparison itself rather than a slip:
`ablation_paper_folds_summary` over `ablation_curated` is "share of the random-row gain kept on the paper's folds";
`ablation_curated_gene` over `ablation_curated` is the grouping tax; `ablation_curated` minus `why_inflation` is the row-count
decomposition. Each names both protocols in its own label.

**So entry 10 was the only one of its kind.** That is a better answer than "none found", because the scan can now be re-run: it
is three lines in a scratch file and it reads the modules, not the numbers, so it stays honest as the pins change.

## 166. BoostMEC's row joins the protocol the rest of the table was already on (23 December; the user: "the boostmec cost row is done under a different protocol--fix that")

Every other model in Table 12 was re-timed on 19 December on real fitted models and real guide contexts (section 144), crisprHAL 2
again on 22 December at full repeats. BoostMEC's three scoring cells and its two fit rows were still the **24 November** chain's,
and `paper_numbers_D` said so in a comment and held an assertion to keep it true. Saying so is not fixing it: the row sat in a
comparison table measured in a different session from everything it is compared against. Re-timed with the same two commands as
before, on a quiet machine at load 2.28 to 2.53 -- inside the 2.06 to 2.54 of the December scoring sessions:

| | 24 Nov | 23 Dec |
|---|---|---|
| ms per guide, batch 1 (median) | 2.9380 | 2.9715 |
| batch 100 | 3.0720 | 3.1350 |
| batch 10,000 | 3.1100 | 3.2070 |
| final fit, wall s (median) | 13.165 | 13.146 |
| with its ten-fold tree count | 29.204 | 29.343 |
| trees | 908 | 898 |
| featurising the 26,853 training guides, s | 83.51 | 86.12 |

Nothing moves far: the largest change is 3.1% at a batch of 10,000. **The point was never that the number would change** -- it was
that a cell measured in another session cannot carry a comparison, and until it was re-measured nobody could say by how little.
Every other model's rows are bit-identical in both files (1,875 inference rows and 45 fit rows), the 375 scoring and 10 fit rows
being replaced in place as `_only` is built to do.

**What moved in the documents.** Scoring is now 3.14 ms at a batch of 100, so **33.8 times FACER tuned** and 43.4 times its default
(was 33.1 and 42.5); Table 12's cells become 3.1422 [3.1255, 3.1589] and 13.0 [12.3, 13.7]; its size and cold-start cells are
untouched, both coming from files this run does not write. Entry 28's arithmetic follows: featurising costs 86.1 s on BoostMEC's
path, fitting from raw sequence is 115.5 s against FACER's 27.9, **4.1 times apart**, and the refit carries 57% of the released
artifact's trees as before. Twenty-one pins across four modules and the module's own headline sentence were repointed.

**Two things the re-timing exposed.** Its batch-1 spread is now **7.2%**, against 1.7% in November, which is the honest figure for
300 repeats of a 3 ms measurement on a machine with a browser open and is why the cell quotes an interval. And entry 28's claim
that featurising costs "2.13 s on FACER's path" was the *default* model's rate standing beside totals built from the *tuned* one;
it is now the tuned model's 2.6 s throughout, which is the figure its own totals always used.

**Older ledger sections keep their numbers.** Sections 1843, 5277 and 6161 record what was measured when they were written, as
section 6794 does for the crisprHAL 2 re-timing, which likewise left them alone. A dated reading is not a stale claim; what must
not survive is a superseded number presented as current, and those live in the five documents, the pins and the Doc.

**A second recount, three hours after the first.** By the 12:45 read the report tab carried **two ♄** and the appendix one, down
from nine and two: the authors cleared most of the marked prose while this re-timing ran. Three **🜸** have appeared in the
appendix, on sentences about the published-matrix ablation of Table S10 -- not written in this session, and the convention
working as intended, since text from this side is marked for a person to rewrite rather than left to pass as theirs. The
outstanding list now says six marks and gives the time of the read; a count that is three hours old is not a count.

## 167. The 2.13 kind of error, swept for: one more row of borrowed cells, one table that is not on one support, and an audit that was losing 205 checks without saying so (23 December; the user: "fix the 2.13 kind of error everywhere else too. are there any other examples of rows that have numbers under different protocols?")

Section 166 found entry 28 quoting 2.13 s for "FACER's path" -- its *default* model's rate, standing beside totals built from
the *tuned* one. That is a different fault from section 164's: not two protocols subtracted, but **one configuration's figure
under another's name**. Three sweeps, none of which trusts reading:

**Documents.** `scratchpad/variantscan.py` builds value → (variant, quantity) from the cost files and flags any number in the
five documents that matches sibling variant X while the sentence names Y. **Nothing** -- and the scan would have missed 2.13
itself, because "FACER's path" names no variant at all, which is the lesson: this fault hides in the *absence* of a qualifier,
not in a wrong one. So a second scan, `scratchpad/ratioscan.py`, checks every "N times apart / faster / fewer" claim against the
numbers in its own sentence, which is how 2.13 was caught (2.13 + 25.3 is not 27.9). Twelve flags, eleven of them ratios whose
support is in the cited file rather than the sentence. The twelfth is already marked: the Discussion's "the frozen FACER
achieved 42 times faster model fitting", where **all three figures are the tuned model's** -- the same fault, found earlier and
sitting in the authors' queue.

**Pins.** `scratchpad/labelscan.py` parses every `chk` and `claim`, takes the variant names in the label and in the expression,
and flags a pin whose label names one variant of a model while its code reads another. Two hits, both correct: "BoostMEC is the
largest of the five on disk" reads `BoostMEC (released)`, which is the artifact the table shows, and "the row as printed makes
BoostMEC this many times the faster" reads the printed pair. Clean.

**Rows.** Every cell of Table 12 was recomputed from the file that should produce it. Twenty-three of twenty-eight match
exactly. The other five are one row: **the variance pre-filter row has no inference and no cold-start measurement of its own**
(`--prefilter` is a fit-only flag, and neither file holds that configuration), so those two cells are the parent model's, under
a caption promising means of repeats. The cold-start borrowing is defensible and already quantified -- 0.140 MB more to load,
costing under a twentieth of the spread -- but the inference borrowing is not: the two models differ by 4.7% in leaves. Entry 56.
And its training interval read **[17.4, 17.7]** where it computes to [17.3475, 17.7317]: 17.3475 rounded twice, through 17.35.
Fixed to [17.3, 17.7].

**Then the same question of the other tables.** The appendix's `File:` lines name each table's sources, so tables citing several
files are the candidates; three do, and two of those are today's own work. Among the report's tables, Table 11 is uniform -- its
five rows are 15 folds each, which `paper_marks` already pins -- but **Table 10 is not on one support**: its iRF row is five
folds of seed 41, from Noshay's own driver, while its two XGBoost rows are five seeds by five folds, and the text subtracts
across them for "+0.045" and "+0.080". All three can be paired on the folds they share, and on that footing the paper's claim
survives with intervals: the pipeline is worth **+0.0470 [+0.0322, +0.0618]** and Family A **+0.0774 [+0.0609, +0.0939]**, both
on five of five folds, and the two together **+0.1244 [+0.1171, +0.1317]**. Entry 57. Re-running iRF at three seeds was not
attempted -- it is the authors' own program under Open MPI, and pairing answers the question without it. The other repair,
putting the XGBoost rows on seed 41 alone (**0.5289** and 0.6063), would make Table 10 self-consistent and set it against
Table S10, which quotes the 25-fold values for the same two arms; pairing costs nothing and contradicts nothing.

**And a defect in the audit itself, found by making it.** The first version of the new interval pins referenced two variables
defined *further down* `report_checks_R6`. It raised `NameError`, and the runner printed nothing: the module stopped at 139
checks instead of 344, and **the only symptom was a smaller total**. Had the total not been watched, 205 checks would have gone
quietly missing. That is worth knowing about every number in this project: the audit reports mismatches loudly and absences not
at all, so the check count is itself a number to read. The run is now 5,466 checks, 0 mismatches, having been 5,434 before the
32 new pins -- every printed interval of Table 12, ends included, the two absences that make the pre-filter row's cells
borrowed, and Table 10's paired comparison.

## 168. The audit reports the checks it loses, and the rows that mixed protocols are measured on one standard (23 December; the user: "fix the audit's silent truncation so missing checks get reported. resolve all instances of differing protocols, by fixing a standard (with justification) and using it to measure everything in that row", then "for published models, report as their authors intended, for our own, report according to our own protocol")

**The diagnosis at the end of section 167 was wrong and is withdrawn.** It said a module that raises leaves "the only
symptom a smaller total". It does not: `run_alone` has no handler, so the traceback goes to stderr, the final count line
never prints, and the exit code is 1 -- and the static scan of section 22.4 flags an unbound name by itself, so the full
audit would have caught that slip twice over. What I had actually seen was `2>&1 | tail -4` on a block-buffered stdout,
which showed the last checks and not the traceback. **A view of the output is not the output.** The real gap is narrower:
a check that never runs *without* raising -- a false `exists()` guard, an early return, a loop over an empty frame -- is
silent, which is how 65 checks went missing when the teammates' repository stopped being checked out.

So each sub-audit's contribution is now a pinned number like any other. `_sub(name, call)` records the count before and
after, reports a raising module by name instead of letting it take the later modules' checks with it, and checks what it
ran against `_SUB_EXPECTED`. Proven against both failure modes on a copied package, because a safeguard that has never
been made to fire is a guess: an injected `NameError` gave `AUDIT MODULE FAILED report_numbers` and `computed 1066,
report 2041`, and an injected early `return` -- nothing raised at all -- gave `computed 1835, report 2041`.

**It then caught a real one the same afternoon.** Re-timing two models emptied the frame behind an appendix passage, and
`paper_numbers` stopped at an `IndexError` with **833 of its 1,586 checks unrun**. Before this section that would have
shown up as a total of 4,642 instead of 5,474, with nothing to say which module had gone quiet.

**Table 12's pre-filter row: measured, and the argument for borrowing was wrong.** The row showed its parent's scoring
figure on the argument that the pre-filter changes which columns are selected and not how many, so the model's shape, and
its cost, are unchanged. The plumbing to test that had been written on 21 December and never run. At the table's own
protocol -- one thread, batches 1, 100 and 10,000 at 300, 60 and 15 repeats -- the row's own figures are 0.7204, 0.0916
and 0.0962 ms per guide against the parent's 0.7407, 0.0935 and 0.0973, and the pre-filtered model carries 4.7% *more*
leaves. *(Corrected the same evening, section 168c: the sentence that stood here said the printed intervals did not
overlap and the model scored 2.0% faster, so the borrowing argument "failed in the measurable direction". That reading
was itself the cross-session artifact this section warns about -- the parent's figure came from 19 December. Timed in
one command the two are 0.0917 and 0.0920 ms on overlapping intervals: **indistinguishable**. The argument for borrowing
was right about the cost; it was still wrong to assert, because nothing had measured it.)*

**Table 10: the standard is the protocol the rest of that matrix already uses.** Its iRF row was five folds of seed 41
beside two XGBoost rows on five seeds by five folds. Cutting the XGBoost rows down to seed 41 would have weakened two
stored estimates and set the table against Table S10, so the standard is **their own protocol at seeds 41 to 45**, the
five seeds `folds_main.csv` and `ablation_main.csv` already carry, and their program was run at the four missing seeds.
It needed two fixes first: no `--seed` flag existed, and the resume key was `(node size, fold)`, so a second seed would
have read the first as done and skipped every fold.

| row | printed before | on the standard |
|---|---|---|
| Iterative random forest (iRF) | 0.4819 (5 folds, seed 41) | **0.4814** [0.4759, 0.4869] (25 folds) |
| XGBoost | 0.5273 (25 folds) | 0.5273, unchanged |
| XGBoost + Family A | 0.6068 (25 folds) | 0.6068, unchanged |

Paired on the 25 folds all three now share: replacing their pipeline with XGBoost is worth **+0.0459 [+0.0411, +0.0507]**,
Family A **+0.0795 [+0.0742, +0.0848]**, the two together **+0.1254 [+0.1203, +0.1306]**, each on 25 of 25 folds. The
text's "approximately 0.045" is now 0.046 and its "0.080" is unchanged, and a consistency check falls out that could not
have held before: Family A's paired gain here is exactly what Table S10's `Baseline + A` row prints, being now the same
comparison over the same folds. Node size 5, quoted beside it in this file, went the same way: **0.4762** over 25 folds
against 0.4753 at seed 41, with FACER ahead by 0.1306 and the champion by 0.0511. The five per-seed means at node 50 are
0.4819, 0.4795, 0.4810, 0.4825 and 0.4820 -- seed 41 was representative, so the old figure was not misleading, only
unsupported. The reason to measure was never that the number would change; it was that nobody could say it would not.

**`cost/mint.py`: one object per configuration, because a row's cells were answering from three.** `FACER tuned` was the
released artefact; `lgb045x` and `cat167x` were fitted on all the curated guides for scoring but **sized from a fold fit
built with four hyperparameters instead of the tuned set**, and their cold start came from a stand-in fitted on Gaussian
noise; the pre-filter row was a fold fit throughout. One fit each on all 33,567 guides, through
`mix_ecoli.fit_predict(..., return_model=True)` so the tuned parameters keep one home, saved beside `models/facer.*`:
LightGBM **6,349,426 bytes** and 61,879 leaves, CatBoost **1,448,168** and 76,800, the pre-filter **10,683,739** and
120,222. `models/facer.ubj` is untouched at 10,454,987 bytes.

Published models keep their authors' protocol, on the user's rule: crisprHAL 2 and BoostMEC load as released, and
BoostMEC's refit stays their convergence rule on their own fold. The cost of holding both conventions is that the
training sets differ -- ours 33,567 guides, BoostMEC's release 23,902 -- and **that runs against us**, more training data
meaning more nodes to walk. The comparison is conservative, not flattering, which is worth stating in the paper rather
than leaving for a reader to work out.

**Two things the re-timing taught that the numbers alone would not.** First, a predicted test was wrong: CatBoost's leaf
count is `trees x 2**depth` by construction, so it reads 76,800 before and after and "if any comes out the same, the mint
did not take" would have raised a false alarm; the sha256 and the byte count are what show it took. Second, and worse for
the table, **LightGBM's cell moved from 0.1237 [0.1232, 0.1242] to 0.1165 [0.1161, 0.1168] on a provably identical
model** -- the refit and the artefact have the same 61,879 leaves and predict identically, and only +0.0012 ms per guide
of the move is the native `Booster.predict` call path replacing the sklearn wrapper. Two non-overlapping intervals, one
model. The intervals in that table are within-session repeatability; they are not reproducibility, and the paper should
not be read as if they were.

**What was deleted rather than kept alive.** Appendix D.15 carried a passage about the 19 December session -- one stalled
CatBoost repeat of 16.08 ms, a 98% coefficient of variation against a 99th percentile of 1.09, a median moved 0.5% --
whose rows the re-timing replaced, `inference` keeping one measurement per model by design. Restoring superseded rows to
keep a claim alive would have put two sessions of one model in one file and made every cell of Table 12 ambiguous, so on
instruction the claim goes instead: today's figures stand in place of the old ones everywhere. In its place the spread is
reported for the sessions the table actually quotes -- 6.4% over the configurations of 19 and 22 December at loads 2.10
to 2.54, and 3.4% over the three minted ones at 1.69 to 2.22.

**Still open, and not measured here.** The purged cold start needs root, so those cells are still the stand-ins and the
borrowed parent figure. `BoostMEC (retrained)`'s 375 inference rows were taken at load 11.80 to 19.84 -- spoiled by this
section's own iRF run -- and `inference` will not replace them, that model not being in `SPEC`. And `FACER default`
cannot currently be timed at all: its artefact stopped shipping in section 149, so it falls to the refit branch, where
the assertion demands `facer.json`'s 450 columns against its own 300. No full `inference` run had happened since, so
nothing had hit it.

### 168b. The cold start, measured off the artefacts, and the last borrowed cell closed (23 December, evening)

The purged re-run took three attempts, and the first two are the instructive ones. **The first would have measured the
wrong thing**: `coldstart`'s `cases` had been pointed at the minted artefacts, but the surrogate-fitting block above
them was still there, and `surr.get(label, (kind, art))` lets a stand-in win over an artefact -- so LightGBM and CatBoost
were about to be timed on models fitted on Gaussian noise while the file recorded them as the artefacts. Wiring a path
and deleting the override it bypasses are one edit, not two, and sequencing them as two is what made a correct-looking
run wrong. `_cold_surrogates`, `_cold_prefiltered` and `latency.prefiltered_model` are now deleted outright, with
`PREFILTERED` and its branch; `_cold_boostmec_retrained` stays, BoostMEC's refit having no minted artefact by design.
**The second attempt died on sudo**: `purge` refreshes the ticket on every call, so a run self-sustains once it starts,
but BoostMEC's refit plus `settle`'s wait for a quiet machine outlasts the five-minute window before the first purge.

| row | before | after | what it had been |
|---|---|---|---|
| FACER tuned | 1.146 [1.133, 1.159] | **1.109 [1.099, 1.120]** | its own |
| Tuned LightGBM | 1.096 [1.084, 1.109] | **1.102 [1.093, 1.110]** | a stand-in fitted on noise |
| Tuned CatBoost | 0.528 [0.519, 0.537] | **0.510 [0.496, 0.525]** | a stand-in fitted on noise |
| BoostMEC | 1.456 [1.439, 1.473] | **1.445 [1.426, 1.465]** | its own |
| Tuned FACER, variance pre-filter | 1.146 [1.133, 1.159] | **1.113 [1.085, 1.140]** | the parent's, borrowed |
| BoostMEC (retrained) | absent | **1.110 [1.099, 1.120]** | nothing |
| crisprHAL 2 | 3.070 [3.032, 3.107] | unchanged, not re-run | its own |

**The borrowed cold-start cell was right in value, and that is worth saying plainly.** Its own 20 repetitions put the
pre-filter 0.0032 s from its parent, inside either interval -- so unlike the scoring cell, which was wrong by more than
its interval, this correction moves the number by less than the measurement resolves. Borrowing was still the wrong
thing to do, because nobody could have known which of the two cases they were in; being right by luck is not the same
as being right. The ♄ on that row is withdrawn: every one of its cells is now its own.

**The stand-ins were wrong about the file and right about the clock.** LightGBM's stood in at 4.83 MB against the real
6.35, a 24% understatement, and yet the cold start moved only 1.096 to 1.102 s -- a tree model's start-up is dominated
by importing the library (0.787 s of 1.102), not by reading the artefact. Two pin blocks are deleted rather than
re-pointed: the one justifying the borrowed cell, and the one weighing the stand-ins against the real files, whose ratio
is now 1 by construction. A pin that can only come out right is not a check.

**BoostMEC's refit, re-timed clean.** Its 375 inference rows had been taken at load 11.80 to 19.84 -- spoiled by this
day's own iRF run -- and `inference` cannot replace them, that model not being in `SPEC`; `compare.boostmec retrained`
can. At load 2.24 to 2.44 it scores **3.0465 [3.0412, 3.0519]** ms a guide at a batch of 100 against the contaminated
**4.9321 [4.7661, 5.0981]**, a 62% overstatement, on 919 trees and 88,570 leaves in 7.61 MB. Every other model's rows
are bit-identical across that write.

### 168c. The five tree models are timed in one command, and that overturns one of this day's own findings (23 December, evening)

Section 168 found that the cost column moves more between sessions than within one: LightGBM's cell shifted across
non-overlapping intervals on a model proved identical. The obvious consequence was not drawn at the time -- **if
between-session variation exceeds the printed interval, then any comparison the table makes between two rows timed in
different sessions is unsound**, and the file had drifted to six sessions. `inference` now times all five tree models in
one command, which brings it to four: the five together, crisprHAL 2's own, and BoostMEC's release and refit.

Fixing that needed a defect out of the way first. **`FACER default` could not be timed at all.** Its artefact stopped
shipping in section 149, so it fell to the refit branch, which asserted `nf == 450` against its own 300 and, below that,
had no xgb branch to reach -- the kind had always been shipped. Both are fixed: `facer.json`'s `column_index` *is* the
ranking, `top_columns(..., 41, 900)` over all 33,567 guides, so a configuration of width nf takes its first nf, exactly
as `model_size.facer` slices one ranking per member. Verified by recomputing that ranking: its first 450 are the stored
selection exactly. No full `inference` run had happened since section 149, so nothing had hit either fault.

| row | before, across sessions | timed together |
|---|---|---|
| FACER default | 0.0726 [0.0722, 0.0729] (19 Dec, retired artefact) | **0.0704 [0.0702, 0.0706]** |
| FACER tuned | 0.0935 [0.0930, 0.0940] (19 Dec) | **0.0917 [0.0915, 0.0920]** |
| Tuned LightGBM | 0.1165 [0.1161, 0.1168] (16:06) | **0.1218 [0.1202, 0.1234]** |
| Tuned CatBoost | 0.0746 [0.0745, 0.0747] (16:06) | **0.0751 [0.0750, 0.0752]** |
| Tuned FACER, variance pre-filter | 0.0918 [0.0916, 0.0919] (16:06) | **0.0920 [0.0919, 0.0921]** |

**And it overturns a finding from earlier the same day.** Section 168 reported that the pre-filter row, measured at last,
came out 2.0% faster than its parent on intervals that did not overlap, and concluded that the argument for borrowing
the cell -- same selection width, same shape, same cost -- had "failed in the measurable direction". That conclusion was
the cross-session artifact the same section had just warned about: the parent's 0.0935 came from 19 December. Timed in
one command the pair is 0.0917 and 0.0920, a difference of 0.0002 ms on overlapping intervals. **The borrowing argument
was right about the cost.** It was still wrong to assert, because nothing had measured it and the two cases are
indistinguishable only once you look. That is the difference between being right and being justified, and a correction
that lands on the original author's side is worth recording as plainly as one that does not.

**The stall is not a one-off, which brings back the claim deleted this afternoon.** Appendix D.15's passage about one
stalled CatBoost repeat was dropped because the 19 December rows behind it were superseded. Re-timing reproduced it in
the same place: CatBoost at a batch of one, one repeat of 300 at **13.38 ms** against a 99th percentile of **0.9040**.
It moves the median of those repeats by **0.01%** and their mean by **5.1%**, and it is why that column reports medians.
The claim is restored with today's figures rather than the old ones -- which is what "use today's in place of the old
ones everywhere" asks for when the phenomenon, and not merely the number, is what the appendix was describing. The
largest coefficient of variation over the fifteen configurations is 84% because of it; the largest of the other fourteen
is 5.0%, at loads 1.50 to 2.42.

## 169. `models/` says which of its files ship and which exist only to be measured (23 December; the user: "add the notice line distinguishing the shipped model from measurement artifacts")

Section 168 put three new files in `models/` -- `lgb045x.*`, `cat167x.*` and `d099x-pf2000.*`, minted so that each cost
cell reads off one object -- next to the one model the project releases. `models/NOTICE.md` described `facer.*` and the
two resource files and said nothing about the other three, so the folder read as four models of which one happened to be
documented. The notice now has a paragraph for them: not released, not alternatives, nothing in `sgrna/design` loads
them, and -- like `facer.*`, which is the point -- each saw every curated guide, so no held-out accuracy can be read off
any of them. Because they are fitted on the same guides, the CC BY-NC term and the three citations of the paragraph
above govern them too, which is the one part of this that is a licence question rather than a bookkeeping one.

**The mechanical difference is the sidecar,** and that is what the three new checks key on rather than a file list that
would need hand-editing at the next mint: a minted `.json` records `minted_by` and the artefact's `sha256`, and
`facer.json` records neither. The checks are that exactly three of the four sidecars are minted, that the one that is
not is the shipped model, and that `NOTICE.md` names every file the folder holds. A mint that leaves the notice behind
now fails the audit instead of passing it quietly, which is the same failure mode section 167 found in the audit itself.

**Two stale descriptions, found by reading the folder rather than the documents.** `CODE_MAP.md`'s hand-written tour
still said `models/` holds "the two shipped models", which has been wrong since section 149 deleted `facer_default.*`
two days ago, and `README.md`'s file tree said "the shipped model `facer` and the lookup tables it needs", which was
right when written and is now incomplete. Neither is a number, so neither was audited, and neither had been read since
the deletion -- the cost of a claim that lives only in prose. Both now name the minted artefacts. `NOTICE.md`'s own
"use the models for non-commercial research" lost its plural for the same reason.

Audit **5,482 checks, 1 mismatch** -- the mismatch is the other session's undocumented `--trees` in
`sgrna/compare/boostmec.py`, which is their file and is left for them.

**The evening read of the Doc, and two entries the authors closed themselves.** Finishing the day's work meant
re-reading both live tabs rather than subtracting from the morning's count, which is the rule `PAPER_EDITS.md` sets for
itself. Three ♄ remain, not five: Table 12's BoostMEC row label, the note under Table 12, and the appendix's repository
line. The two withdrawn today -- Table 10's iRF row and Table 12's pre-filter row -- are off, and no 🜸 is left in
either tab. **The authors edited between the two reads and closed two listed defects without being asked.** Appendix
D.2's "Inference time is the median of 60 timed repeats" now says *mean*, which was the single highest-value sentence on
the list because it is the only place in either tab that states the convention at all; and the note under Table 12 no
longer says "significantly faster", but "substantially faster fitting and inference than crisprHAL 2 under tested
conditions", which claims what was measured. The note also gained the convention, the thread and the batch size, so
what is left of that entry is the three sample sizes, the page-cache purge, and which rows were timed together -- the
last of which only became worth saying today. The transfer paragraph has also been rewritten around its own figures, so
the sentence the list complains about now summarises the paragraph it sits in rather than nothing.

**One stale sentence of my own went with it.** The list told the authors to write that BoostMEC's row "was timed in its
own session of 24 November while every other model was timed on 19 and 22 December". Every date in that clause is
superseded: BoostMEC's two rows were re-timed this morning and this evening, and the five FACER and library rows share
one session of this evening. Dated records keep their numbers, so the two archived reads of 21 December still say what
they said; the live list does not.

## 170. The load guard, the pooled tree count, and the retrained BoostMEC row measured clean (23 December, in the parallel session; this entry written from the other side of it, because that session committed its code and its paper notes without a ledger entry)

**Whose work this is.** Everything in this section was done in the second session working in `Runjia/` today (fork
`a2ba73e`): `cost_repeats.settle`'s refusal, `compare.boostmec.converged_trees`, the clean re-timing of
`BoostMEC (retrained)`, and `PAPER_EDITS.md`'s entry 59. It is recorded here because the working record is the source
every derivative document resolves against, and that session left `PAPER_EDITS.md` quoting seven figures that appeared
in no document at all -- which is what the audit reported the moment its commit landed. Each is re-derived below from
the stored file rather than copied from its notes.

**The guard.** Two of the afternoon's timing runs measured the machine. `retrained_cost` fitted before it timed, and
the ten-fold tree-count search runs ten LightGBM fits at once, so the one-minute load average was **18.75** when the
first timing started and **11.80** when the second gave up waiting -- both recorded in
`cost_repeats_machine.json`, entries of 13:56 and 14:42, which is how the diagnosis was made rather than guessed.
`settle` now raises instead of writing, the way `_purge` already refuses to return warm numbers under a cold label, and
`--allow-load` overrides it for a run meant to be discarded. Its first version warned and carried on, which is how the
11.80 rows reached `cost_repeats_inference.csv` at all.

**The pooled tree count.** `converged_trees` averages over every fold model behind Table 11 instead of taking one
seed's answer. Re-derived from `boostmec_released.csv`: fifteen fold models, trees 868 to 966, sd 28.5, mean 918.73,
so the pooled count is **919**. Their rule already averages best iterations over ten inner folds, so one run of it is
an estimate of a setting and not a model of its own. Pooling also takes the fit, and with it the load spike, out of the
timing path.

**The row, measured clean.** At load 2.44: **3.0465 [3.0412, 3.0519]** ms a guide at a batch of 100 against the
released artefact's 3.1422, about 3% *faster*; 919 trees, 88,570 leaves, **7,614,933** bytes; 29.2 [27.7, 30.8] s to
train; a purged cold start of 1.110 [1.099, 1.120] over twenty repetitions against 1.445. The direction is what a
third fewer leaves and no `rules.rds` to read predict.

**A withdrawal, and the two figures that survive only here.** The afternoon's reading that the refit scores *slower*
is withdrawn: it was **3.6174** ms a guide from the 11.80-load run, whose own fingerprint said as much -- skew
**+1.64** with one repetition at twice the median, against +0.10 and 1.04 for the released arm at load 2.32. Those two
numbers are in no result file, because the guard's point is that the rows they describe were overwritten; this ledger
is the only place they exist, which is the right place for the evidence of a discarded run. The explanation that had
been offered for the slowdown -- that LightGBM's native categorical splits cost more to evaluate than the released
model's integer-coded columns -- is withdrawn with it. **There was no slowdown to explain.**

**The storage figures entry 59 quotes.** `facer.ubj` 10,454,987 B (**10.4550** MB) against crisprHAL 2's 9,633,304
(**9.6333**), which is the Discussion's 8.5%; `lgb045x.txt` 6,349,426 (6.35); `cat167x.cbm` 1,448,168 (1.45);
`d099x-pf2000.ubj` 10,683,739 (**10.68**). `model_size.csv`'s own `FACER tuned` row is 10,229,364 and is a fold fit on
26,853 guides -- correct for what it is, and not the same object as the release, which `PAPER_EDITS.md` has recorded
as a non-defect since 22 December. Table 11's rho for the retrained model, the figure that pairs it with the cost
table, is the mean over those same fifteen fold models: **0.6201**, which `results/RESULTS.md` prints rounded to 0.620.

**One flag was undocumented,** `--trees` in `compare/boostmec.py`, which was the audit's only failure for three hours
across two sessions. Its header now names it, including that `retrained_cost` reads it off `sys.argv` rather than from
the parsed arguments because `PARTS` calls each part with none. Audit **5,482 checks, 0 mismatches** -- the first clean
run since this morning.
