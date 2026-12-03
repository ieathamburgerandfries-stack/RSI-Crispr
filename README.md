# FACER

FACER (Flank-Aware Cost-Efficient Ranker) picks the SpCas9 guide that cuts best at a chosen site in a bacterial genome. Give it a genome and a cut site; it returns the guide it predicts will cut best there.

It is a small gradient-boosted model (XGBoost) that reads the guide and the 1,000 nt of DNA on either side of its target. That flank is what the project found: it adds **+0.161** Spearman ρ over the 20-mer alone in *E. coli* (0.547 to 0.707), and the tuned model reaches **ρ 0.7215** on 1,204 genes no setting was chosen on — the figure we quote, because it holds out whole genes *and* was never seen by a search (the same model reads 0.7314 in gene-grouped cross-validation, where its settings were chosen). On crisprHAL 2's own published splits it leads crisprHAL 2, the published state of the art, by +0.0226 ρ on SpCas9 and +0.0286 on eSpCas9. The evidence is in [`Runjia/PROGRESS_REPORT.md`](Runjia/PROGRESS_REPORT.md).

## Quick start

About five minutes. You need Python 3.12 and git, and no GPU. It was run on macOS (Apple silicon); Linux was not tried.

**1. Download the code and the models.** The models are in the repository (`Runjia/models/`).

```bash
mkdir project && cd project
git clone https://github.com/ieathamburgerandfries-stack/RSI-Crispr
```

**2. Make a Python environment.** Name it `.venv` in the `project` folder; the scripts of the research guide look for that name.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
```

**3. Install the five packages the model needs**, at the versions it was run with (others were not tried):

```bash
pip install numpy==2.5.3 pandas==3.0.6 scipy==1.18.1 scikit-learn==1.9.1 xgboost==3.4.1
```

**4. Download a genome.** Any FASTA works, plain or `.gz`. This one is *E. coli* K-12 MG1655 (NCBI NC_000913.2):

```bash
cd RSI-Crispr/Runjia
curl -o genome.fasta "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000913.2&rettype=fasta&retmode=text"
```

**5. Design a guide.** The cut site is the 1-based coordinate of the base just before the cut on the plus strand.

```bash
PYTHONPATH=. python -m sgrna.design.design_guide --genome genome.fasta --cut-site 1234567
```

```
note: no NGG guide cuts exactly at 1234567; widened the window to 2 bp, the smallest that has one (use --exact to refuse)
gnl|ECOLI|COLI-K12  cut between 1234567 and 1234568   (4,639,675 bp, circular)
best guide (FACER tuned):  5'-GGCAAAGGCATCGGCGTGAT-3'   PAM CGG   strand -
  protospacer 1234567-1234586; cuts after 1234569 (+2 bp from the requested site); predicted score -2.52; NGG copies of the 20-mer: 1; sites sharing the seed: 1
  for scale: in the E. coli screen the median measured score is +0.3 and the top tenth starts at +3.6
```

If you see this, the install is complete. The tool lists every NGG guide on either strand whose cut lies within `--window` bp of the site (default 0, widened one bp at a time up to 200 until one is found), scores each from its 20-mer and flanks, and prints the best. Guides whose 20-mer has NGG sites elsewhere in the genome are set aside. Useful flags: `--window BP`, `--exact` (do not widen), `--top N` (rows of the candidate table), `--out FILE` (write the ranked candidates to a CSV), `--model default` (the 0.7 MB model instead of the 10 MB tuned one), `--contig NAME` (which record of a multi-record FASTA); `--help` lists the rest.

**6. (Optional) write the flank features for any genome.** The 348 flank columns ("family A") for every NGG guide, one row per guide:

```bash
PYTHONPATH=. python -m sgrna.design.family_a_table --genome genome.fasta --start 1234000 --end 1235000 --out locus.csv.gz     # one stretch, under a second
PYTHONPATH=. python -m sgrna.design.family_a_table --genome genome.fasta --out family_A_genome.csv.gz                          # the whole genome: about a minute, 246 MB
```

For a mammalian genome run one chromosome at a time and add `--linear`.

Does family A help in another organism? `python -m sgrna.compare.family_a_by_organism` prints the held-out gain from the stored runs: +0.161 ρ in *E. coli* SpCas9 down to +0.023 on human data, positive in all 15 folds of each of the four cross-validated cases.

These steps were run from a clean export of the tracked files with every other third-party package made unimportable, so the five packages above are all they need (step 6: numpy and pandas). The `pip install` line was not re-run; its versions are those of the environments the steps ran in.

### What the score means, and what it does not

The score is FACER's prediction of the *E. coli* screen's cutting score (higher cuts more). It ranks guides within a site; it is not a probability of cutting. It is validated for SpCas9 in *E. coli* and one other bacterium (*C. rodentium*); it is not for eukaryotes, whose guide rules differ. There is no off-target model: `sites sharing the seed` is a coarse count of NGG sites sharing the 12 PAM-proximal nucleotides.

## Reproduce the research

[`Runjia/README.md`](Runjia/README.md) is the step-by-step guide from here: rebuild the features and the shipped models from the raw data (two minutes), reproduce the headline numbers, rerun the comparisons with crisprHAL 2, BoostMEC and Noshay et al.'s iRF, and run the audit that recomputes every number the report quotes. It lists the raw inputs, which are other people's published data and are not in this repository.

## What is in the repository

```
Runjia/
├── sgrna/        the pipeline, by function: build, features, harness, tuning, cohorts, controls, interpret, compare, cost, design, paper
├── models/       the two shipped models (facer_tuned, facer_default) and the lookup tables they need
├── results/      every tracked result file, in one flat folder
├── colab/        the GPU runs that had to happen on Colab
└── run_ext.sh, run_audit.sh      run any module with the environment it needs; the audit
```

| read | for |
|---|---|
| [`Runjia/PROGRESS_REPORT.md`](Runjia/PROGRESS_REPORT.md) | the claims, with the evidence and the limit of each |
| [`Runjia/CODE_MAP.md`](Runjia/CODE_MAP.md) | a tour of the code and every module, by the report section it supports |
| [`Runjia/results/INDEX.md`](Runjia/results/INDEX.md), [`RESULTS.md`](Runjia/results/RESULTS.md) | every result file with the module that wrote it; each claim with its file and command |
| [`Runjia/EXTENSION_LOG.md`](Runjia/EXTENSION_LOG.md) | the working record: what was tried, merged and deleted, and why (deleted files are in git history) |

`USE THIS!! FINAL_baseline_ecoli_sgRNA_model_5seeds.py` is the team's original baseline script (XGBoost, five seeds, Colab); `Runjia/` reproduces its figure as a check on every change, and `Runjia/baseline_ecoli_sgRNA_model_swappable.py` is the same baseline with the model swappable (XGBoost, LightGBM, CatBoost, random forest, Ridge). The shared repository also holds `Jacky/` and `Joshua/`, teammates' experiments. Third-party terms for the files in `Runjia/models/` are in [`Runjia/models/NOTICE.md`](Runjia/models/NOTICE.md).

## Data and credits

The project extends the quantum chemical tensor feature set of [Noshay et al. 2023, NAR 51:10147](https://doi.org/10.1093/nar/gkad736). The models train on the 33,567 curated guides of crisprHAL 2 ([Browne et al.](https://github.com/tbrowne5/crisprHAL)) from the *E. coli* screen of Guo et al. (2018). Large outputs (`*.npy`, `*.pkl`, reference genomes) are not versioned; see [`.gitignore`](.gitignore).

FACER was called SLICER until 1 December 2026. The old name survives in git history.
