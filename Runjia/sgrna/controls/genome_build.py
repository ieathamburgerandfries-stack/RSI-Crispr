"""Remaking FACER on NC_000913.3 instead of NC_000913.2 changes the flank of 69 of 33,567 curated guides and moves the cross-validated rho by -0.0003 (interval -0.0012 to +0.0005).

Every coordinate in this project is on NC_000913.2 (the build of the GapR-seq tracks and of the Bikard screen's gene table), which NCBI replaced with NC_000913.3 in 2013: 1,977 bp longer, with a few dozen
insertions. Family A reads only sequence, so a guide's features change only if its +-1,000 nt flank does. Two parts answer whether the choice matters.

  contexts   Is the stored context of each guide present on .3? Each guide is located again on .3 beside its .2 position (the chromosome is circular, so contexts near the origin wrap), its flank is cut with
             `build.genome.guide_context`, and the result is compared with the stored context, for the 13,879 located guides of the published matrix and the 33,567 curated guides. A fixed random sample of
             2,500 of the contexts that crisprHAL 2 ships with its data (378 nt, or 406 nt for eSpCas9) is searched in both genomes, to say which build their authors used. Then family A is rebuilt from the
             .3 flanks of the curated guides that differ (`build.a_flank_fast`) and the cells that change are counted, and the curated guides outside genes (grouped in 100 kb blocks) whose block id would
             change with .3 coordinates are counted.
  cv         Does that move the headline result? The whole-gene cross-validation of the paper (`harness.folds.fold_ids` over all 33,567 guides, seeds 41 to 43, five folds each, the default model: 300 columns
             selected inside each training fold, 400 trees, depth 4) on identical folds for three arms: the 6,169 columns that read only the 20-mer, those plus family A as stored (.2), those plus family A rebuilt
             on .3. The folds are kept (a full remake would move 67 guides outside genes into another 100 kb block; with `fold_ids` that reshuffles every fold, so it is not a paired comparison). The
             tuned model is not run.

The bare numbers: 13,845 of 13,879 published and 33,498 of 33,567 curated guides keep their flank on .3 (99.8%), none lacks its protospacer and PAM; of crisprHAL 2's 2,500 sampled contexts 2,500 occur in .3 and 2,498 in
.2; the 69 curated guides that differ have 1,013 of 24,012 family-A cells changed (92 of 348 columns, nearly all window means and GC fractions); mean rho 0.5461 (20-mer), 0.7074 (family A on .2, the paper's Table 3),
0.7071 (on .3).

Run:
    ./run_ext.sh sgrna.controls.genome_build --parts contexts                       # about two minutes; writes the first two files
    ./run_ext.sh sgrna.controls.genome_build --parts cv [--threads 8] [--seeds 41 42 43]   # about 10 minutes with 8 threads when nothing else is running; resumes by seed from its own rows
    ./run_ext.sh sgrna.controls.genome_build --parts cv --summarise-only            # rewrite the summary from the stored rows, fit nothing

Flags:
    --parts {contexts,cv} [...]   which parts to run (default: both, in that order)
    --threads N                   `cv` only: processes for the column ranker and the model (default 8)
    --seeds S [S ...]             `cv` only: the fold seeds (default 41 42 43, the paper's); the summary and the audit expect the three
    --summarise-only              `cv` only: do not fit; read `genome_build_cv.csv` and `genome_build_cv_seeds.csv` and rewrite `genome_build_cv_summary.csv`

Reads:   data/reference/NC_000913.2.fasta; external_data/precise1k/data/sequence_files/genome.fasta (NC_000913.3, 4,641,652 bp, as PRECISE-1K ships it); data/interim/guide_index.csv and
         data/interim/curated_guide_index.csv (the stored 1,000 nt flanks); external_data/crisprHAL/data/{WT-SpCas9,eSpCas9}_{training,testing}_data.csv (their released contexts);
         data/interim/qct_lookup_tables.json (for family A); `cv` also data/interim/expanded_X.npy and expanded_meta.json, features/a_flank_curated.csv and the gene or 100 kb block of every guide
Writes:  results/genome_build_contexts.csv (one row per set of contexts: guides or sampled crisprHAL 2 contexts, how many occur unchanged on .2 and on .3), results/genome_build_family_a.csv (one row:
         guides that differ, family-A cells that change by block, guides outside genes whose block changes), results/genome_build_cv.csv (arm, seed, fold, rho), results/genome_build_cv_seeds.csv
         (per seed: how far the predictions of the two family-A arms differ) and results/genome_build_cv_summary.csv (one row: mean rho of the three arms, the two gains, the paired difference, its
         interval and how many folds the .3 arm was ahead)

Provides:
    locate(g3d, row, n)             (left, right) 1-based of a guide's own locus on .3 (`g3d` the genome twice over, `n` its length), or None
    cohort_contexts(index, g2, g3)  per-guide comparison of the stored context with the .3 one; returns (counts, rows that differ with their .3 contexts, left on .3)
    hal_contexts(g2, g3)            the sample of crisprHAL 2's released contexts searched in both builds
    family_a_changes(idx, differ)   the family-A cell counts for the curated guides that differ, with their rebuilt .3 block
    summarise()                     the one-row summary of the cross-validation arms
    main(argv=None)                 the commands above
"""
from __future__ import annotations

import argparse
import random
import time

import numpy as np
import pandas as pd

from .. import config
from ..build import genome
from ..common import OUT

G3_PATH = config.EXTERNAL / "precise1k" / "data" / "sequence_files" / "genome.fasta"
FLANK = 1000                     # nt of flank each side, as the stored contexts
WINDOW = 5200                    # nt searched beside the .2 position: on .3 the same locus lies 0 to about 2,000 nt further on
HAL_DIR = config.EXTERNAL / "crisprHAL" / "data"
HAL_FILES = ("WT-SpCas9_training_data.csv", "WT-SpCas9_testing_data.csv", "eSpCas9_training_data.csv", "eSpCas9_testing_data.csv")
HAL_SAMPLE, HAL_SEED = 2500, 7
ARMS = ("20mer", "A on .2", "A on .3")

CONTEXTS = OUT / "genome_build_contexts.csv"
FAMILY_A = OUT / "genome_build_family_a.csv"
CV_ROWS = OUT / "genome_build_cv.csv"
CV_SEEDS = OUT / "genome_build_cv_seeds.csv"
CV_SUMMARY = OUT / "genome_build_cv_summary.csv"


# ------------------------------------------------------------------------------------------------------------------ locating a guide on .3
def locate(g3d: str, row, n: int) -> tuple[int, int] | None:
    """(left, right), 1-based, of the guide's own locus on .3. `g3d` is the genome twice over (so windows wrap), `n` its length, `row` has protospacer, pam, strand and left (the .2 position)."""
    core = row.protospacer + row.pam
    needle = core if row.strand == "+" else genome.revcomp(core)
    expected = int(float(row.left))
    lo = (expected - 300) % n
    hits, w = [], g3d[lo:lo + WINDOW]
    p = w.find(needle)
    while p >= 0:
        hits.append((lo + p) % n)
        p = w.find(needle, p + 1)
    if not hits:                                    # a guide that moved further than the window: search the whole circle
        p = g3d.find(needle)
        while 0 <= p < n:
            hits.append(p)
            p = g3d.find(needle, p + 1)
    if not hits:
        return None
    p0 = min(hits, key=lambda h: min(abs(h - expected), n - abs(h - expected)))       # the copy beside the .2 position
    return (p0 + 1, p0 + 20) if row.strand == "+" else (p0 + 4, p0 + 23)               # on the minus strand the first three bases are the PAM


def cohort_contexts(index: pd.DataFrame, g2: str, g3: str):
    """Compare each located guide's stored context with the one cut from .3 at its own locus (and with the one cut from .2, which must be the stored one)."""
    n3, g3d = len(g3), g3 + g3
    same2 = same3 = absent = 0
    differ, left3 = [], {}
    for i, r in enumerate(index.itertuples(index=False)):
        if not bool(r.located):
            continue
        lr = (int(float(r.left)), int(float(r.right)))
        c2 = genome.guide_context(lr[0], lr[1], r.strand, FLANK, g2)
        same2 += (c2["upstream"] == r.upstream and c2["downstream"] == r.downstream)
        loc = locate(g3d, r, n3)
        if loc is None:
            absent += 1
            differ.append((i, None))
            continue
        left3[i] = loc[0]
        c3 = genome.guide_context(loc[0], loc[1], r.strand, FLANK, g3)
        if c3["upstream"] == r.upstream and c3["downstream"] == r.downstream and c3["protospacer"] == r.protospacer:
            same3 += 1
        else:
            differ.append((i, c3))
    n = same3 + len(differ)
    return dict(n=n, same_in_2=same2, same_in_3=same3, differ_in_3=len(differ), absent_in_3=absent), differ, left3


def hal_contexts(g2: str, g3: str) -> pd.DataFrame:
    """The sampled contexts of crisprHAL 2's released files, searched on both strands of both builds (circularly)."""
    rows = []
    for f in HAL_FILES:
        d = pd.read_csv(HAL_DIR / f, header=None)
        rows += [(f, str(s).upper()) for s in d[0] if isinstance(s, str) and s.isalpha()]
    g2c, g3c = g2 + g2[:500], g3 + g3[:500]
    tab: dict[str, list[int]] = {}
    for f, s in random.Random(HAL_SEED).sample(rows, HAL_SAMPLE):
        a = s in g2c or genome.revcomp(s) in g2c
        b = s in g3c or genome.revcomp(s) in g3c
        t = tab.setdefault(f, [0, 0, 0])
        t[0] += 1
        t[1] += a
        t[2] += b
    out = [dict(set=f"crisprHAL 2 released contexts, {f}", n=t[0], same_in_2=t[1], same_in_3=t[2], differ_in_3=t[0] - t[2], absent_in_3=np.nan) for f, t in tab.items()]
    tot = np.array(list(tab.values())).sum(0)
    out.append(dict(set="crisprHAL 2 released contexts, all four files (random sample)", n=int(tot[0]), same_in_2=int(tot[1]), same_in_3=int(tot[2]), differ_in_3=int(tot[0] - tot[2]), absent_in_3=np.nan))
    return pd.DataFrame(out)


def _curated_changes():
    """The curated guides whose flank differs on .3: (index of all guides, differing rows with their .3 contexts, counts, left on .3, g2, g3)."""
    from ..build.build_features import load_curated_index

    g2 = genome.load_genome()
    g3 = genome.load_genome(G3_PATH)
    idx = load_curated_index(verbose=False)
    counts, differ, left3 = cohort_contexts(idx, g2, g3)
    return idx, differ, counts, left3


def family_a_changes(idx: pd.DataFrame, differ: list):
    """Family A for the curated guides whose flank differs, from the stored (.2) and the .3 contexts; returns the counts and the .3 block (rows, values) for splicing."""
    from ..build import a_flank_fast

    rows = [i for i, c in differ if c is not None]
    sub = idx.iloc[rows].reset_index(drop=True)
    sub3 = sub.copy()
    sub3["upstream"] = [c["upstream"] for i, c in differ if c is not None]
    sub3["downstream"] = [c["downstream"] for i, c in differ if c is not None]
    A2, A3 = a_flank_fast.build_fast(sub), a_flank_fast.build_fast(sub3)
    cols = [c for c in A2.columns if c != config.ID_COL]
    chg = np.abs(A3[cols].to_numpy(float) - A2[cols].to_numpy(float)) > 1e-6
    by_block = pd.Series(chg.sum(0), index=cols).groupby([c.split(".")[2] for c in cols]).sum()
    res = dict(guides_differ=len(rows), cells_total=int(chg.size), cells_changed=int(chg.sum()), columns_touched=int(chg.any(0).sum()), columns_total=len(cols),
               guides_with_a_change=int(chg.any(1).sum()), **{f"cells_changed_{k}": int(v) for k, v in by_block.items()})
    out = idx[config.ID_COL].iloc[rows].tolist()
    return res, out, A3, cols


def contexts_part() -> None:
    g2 = genome.load_genome()
    g3 = genome.load_genome(G3_PATH)
    print(f"NC_000913.2 {len(g2):,} bp, NC_000913.3 {len(g3):,} bp", flush=True)
    rows = []
    pub = pd.read_csv(config.GUIDE_INDEX)
    t0 = time.time()
    c, _, _ = cohort_contexts(pub, g2, g3)
    rows.append(dict(set="published matrix, located guides", **c))
    print(f"  published: {c}  {time.time() - t0:.0f}s", flush=True)
    idx, differ, c, left3 = _curated_changes()
    rows.append(dict(set="curated cohort, located guides", **c))
    print(f"  curated: {c}", flush=True)
    t0 = time.time()
    h = hal_contexts(g2, g3)
    print(f"  crisprHAL 2 sample: {h.iloc[-1].to_dict()}  {time.time() - t0:.0f}s", flush=True)
    pd.concat([pd.DataFrame(rows), h], ignore_index=True).to_csv(CONTEXTS, index=False)
    res, _, _, _ = family_a_changes(idx, differ)
    inter = [i for i in range(len(idx)) if (pd.isna(idx.gene_name.iloc[i]) or idx.gene_name.iloc[i] == "") and i in left3]
    moved = sum(int(left3[i] // 100_000) != int(float(idx.left.iloc[i]) // 100_000) for i in inter)
    res.update(guides_outside_genes=len(inter), outside_genes_block_changes=moved)
    pd.DataFrame([res]).to_csv(FAMILY_A, index=False)
    print("  family A:", res, flush=True)
    print(f"written -> {CONTEXTS.name}, {FAMILY_A.name}")


# ------------------------------------------------------------------------------------------------------------------ the paired cross-validation
def summarise() -> pd.DataFrame:
    from scipy.stats import t as student

    d = pd.read_csv(CV_ROWS)
    p = d.pivot_table(index=["seed", "fold"], columns="arm", values="rho")
    diff = p["A on .3"] - p["A on .2"]
    n = len(diff)
    h = float(student.ppf(0.975, n - 1) * diff.std(ddof=1) / np.sqrt(n))
    row = dict(n_folds=n, seeds=int(d.seed.nunique()), rho_20mer=p["20mer"].mean(), rho_a_on_2=p["A on .2"].mean(), rho_a_on_3=p["A on .3"].mean(),
               gain_on_2=(p["A on .2"] - p["20mer"]).mean(), gain_on_3=(p["A on .3"] - p["20mer"]).mean(),
               diff_mean=diff.mean(), diff_sd=diff.std(ddof=1), diff_lo=diff.mean() - h, diff_hi=diff.mean() + h, folds_ahead=int((diff > 0).sum()),
               **{f"diff_seed_{int(s)}": float(g.mean()) for s, g in diff.groupby(level=0)})
    out = pd.DataFrame([row])
    out.to_csv(CV_SUMMARY, index=False)
    return out


def cv_part(seeds, threads: int) -> None:
    from scipy.stats import spearmanr

    from ..controls.mappability_stratum import _groups
    from ..harness import folds as sg
    from ..harness.curated import load_base, load_block
    from ..interpret import flank_scale as FS

    sg.N_JOBS = threads
    X, y, names, protos = load_base()
    v_a, a_names = load_block("a_flank", protos)
    idx, differ, counts, left3 = _curated_changes()
    res, ids, A3, cols = family_a_changes(idx, differ)
    pos = {nm: j for j, nm in enumerate(a_names)}
    rowpos = {p: i for i, p in enumerate(protos)}
    v_a3 = v_a.copy()
    use = [c for c in cols if c in pos]
    for k, g in enumerate(ids):
        v_a3[rowpos[g], [pos[c] for c in use]] = A3.iloc[k][use].to_numpy(np.float32)
    changed = np.array([rowpos[g] for g in ids])
    M = {"20mer": X, "A on .2": np.hstack([X, v_a]), "A on .3": np.hstack([X, v_a3])}
    groups = _groups(protos)
    rows = pd.read_csv(CV_ROWS).to_dict("records") if CV_ROWS.exists() and CV_ROWS.stat().st_size else []
    sd = pd.read_csv(CV_SEEDS).to_dict("records") if CV_SEEDS.exists() and CV_SEEDS.stat().st_size else []
    for seed in seeds:
        if any(r["seed"] == seed for r in sd):
            continue
        rows = [r for r in rows if r["seed"] != seed]
        fold = sg.fold_ids(groups, 5, seed)
        pred = {}
        for arm in ARMS:
            t0 = time.time()
            pred[arm] = FS._cv(M[arm], y, groups, fold, config.N_FEATURES, seed)
            for k in range(5):
                va = fold == k
                rows.append(dict(arm=arm, seed=seed, fold=k + 1, rho=float(spearmanr(y[va], pred[arm][va]).statistic)))
            print(f"  {arm:8s} seed {seed}  rho {spearmanr(y, pred[arm]).statistic:.4f}  {time.time() - t0:.0f}s", flush=True)
        d = pred["A on .3"] - pred["A on .2"]
        sd.append(dict(seed=seed, n_changed=len(changed), mean_abs_prediction_difference=float(np.abs(d).mean()),
                       mean_abs_prediction_difference_changed=float(np.abs(d[changed]).mean()),
                       rank_corr_changed=float(spearmanr(pred["A on .3"][changed], pred["A on .2"][changed]).statistic)))
        pd.DataFrame(rows).to_csv(CV_ROWS, index=False)
        pd.DataFrame(sd).to_csv(CV_SEEDS, index=False)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--parts", nargs="+", choices=["contexts", "cv"], default=["contexts", "cv"], help="which parts to run")
    ap.add_argument("--threads", type=int, default=8, help="cv: processes for the column ranker and the model")
    ap.add_argument("--seeds", type=int, nargs="+", default=[41, 42, 43], help="cv: the fold seeds")
    ap.add_argument("--summarise-only", action="store_true", help="cv: rewrite the summary from the stored rows, fit nothing")
    a = ap.parse_args(argv)
    if "contexts" in a.parts:
        contexts_part()
    if "cv" in a.parts:
        if not a.summarise_only:
            cv_part(a.seeds, a.threads)
        s = summarise()
        print(s.round(5).T.to_string(header=False))
        print(f"written -> {CV_SUMMARY.name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
