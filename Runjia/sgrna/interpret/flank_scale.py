"""The flank signal is a bulk GC effect over a few hundred bases: two GC columns reach +0.106 at 200 nt on each side, while purine and amino fractions add nothing.

Three questions about the largest finding, all asked under one protocol (gene-grouped five-fold CV over the 33,567 curated guides, whole genes in
a fold and guides outside genes grouped by 100 kb block, the default model with nothing searched, selection inside each training fold):

  displacement   Family A is read from DNA at a different position: each guide is given the family A row of the guide whose protospacer lies
                 `shift` bp away along the chromosome (circular), so the window sizes, the column distributions and the smoothness are unchanged and
                 only the correspondence to this guide's own DNA is broken. This is not a larger window and not a position feature: the model is told
                 nothing about location, it is handed the flank of somewhere else.
  window size    The gain of one symmetric pair of columns (the GC fraction of the `W` nt upstream of the protospacer and of the `W` nt downstream of the
                 PAM, on the guide's strand) over the base, for W from 10 nt to 5 kb. W beyond 1 kb is cut from the genome.
  partition      The same two columns, but the fraction of a different pair of base classes: purine against pyrimidine (A+G) and amino against keto (A+C), at the
                 same 14 windows as GC. GC (strong against weak, C+G) is the third of the three ways to split four bases into two pairs, so this asks whether GC is
                 special or any two-class composition would do.
  asymmetric     The upstream and downstream windows chosen separately (33 combinations, then a replication on two new fold assignments); see the section below.
  seed-count     How much a repeat of the fold assignment buys: the two headline arms (`base` and the aligned family A) on ten seeds, with the gain's interval
                 computed over folds and over seed means as the number of repeats grows from one to ten. This is the measurement behind the choice of three.
  resolution     At the four family A window widths (50, 250, 500, 1,000 nt, each side): the GC fraction alone (8 columns), GC and purine fractions (16),
                 the four base fractions A, C, G, T (32). If the gain were more than GC, the four-base arm would beat the GC arm.

    OMP_NUM_THREADS=6 python -m sgrna.interpret.flank_scale [--parts window partition resolution displacement] [--threads 6] [--seeds 41]

Per-fold results: `results/flank_scale.csv` (arm, part, seed, fold, rho); the table of gains over the base, paired by fold, is written by `summary()`.

Every arm is the same cross-validation with a different set of columns added to the 6,169 base columns. The arms of `window`, `partition` and `resolution` add only
the composition columns they name and fit the champion XGBoost on all columns; the arms of `displacement` add all of family A and keep the 300 top-ranked columns of
the whole matrix, selected inside each training fold. Every arm is cross-validated on the folds of `harness.folds.fold_ids` (whole groups to five folds, the group
being the gene or, outside genes, the 100-kb block), re-drawn for each seed. A run resumes: an arm already in `flank_scale.csv` for that part and seed is not fitted
again. `flank_composition` (the base fractions of each window, on the guide's strand) is imported by `interpret/flank_signal`, `cohorts/curation` and
`cohorts/curated_ablation`.

Run:
    OMP_NUM_THREADS=6 ./run_ext.sh sgrna.interpret.flank_scale --parts window resolution displacement --threads 6 --seeds 41     # the default
    ./run_ext.sh sgrna.interpret.flank_scale --parts partition                      # the purine and amino arms
    ./run_ext.sh sgrna.interpret.flank_scale --parts asymmetric                     # the two windows chosen separately
    ./run_ext.sh sgrna.interpret.flank_scale --parts reach --seeds 41 42 43         # the retention ladder, one step per decade from 1 bp to 1 Mb (about 15 minutes per seed)
    ./run_ext.sh sgrna.interpret.flank_scale --parts seed-count --threads 8         # the two headline arms on seeds 41 and 44-50 (about half an hour), then the seed table
    ./run_ext.sh sgrna.interpret.flank_scale --summary-only                         # recompute and print both summary tables from the stored per-fold files; fits nothing

Flags:
    --parts [NAME ...]   which parts to run (default window resolution displacement); `base`, the 20-mer and its base columns alone, is always added to the main
                         parts because every gain is against it
      window         the `gc W=` arms (base plus the GC fraction of the W nt upstream and of the W nt downstream) at the 14 windows of `PARTITION_WINDOWS`
                     (10 25 50 75 100 150 200 250 300 400 500 1000 2000 5000) and the `base4 W=` arms (base plus the A, C, G, T fractions of both windows, 8
                     columns) at the nine coarse windows of `WINDOWS`; part `window` of flank_scale.csv. The five finer GC windows were added on 7 December so
                     that the ranking among them rests on three seeds and not on the seed-41 cells of the asymmetric search
      partition      the `purine W=` and `amino W=` arms: the same two columns with A+G (against C+T) or A+C (against G+T) in place of C+G, at the 14 windows of
                     `PARTITION_WINDOWS` (the same 14 windows as the GC arms above); part `partition`
      resolution     the three arms `gc at 50/250/500/1000` (8 columns), `gcpur at 50/250/500/1000` (GC and purine fractions, 16) and `base4 at 50/250/500/1000` (the
                     four fractions, 32), each at the four widths of family A and both sides; part `resolution`
      displacement   the arms `family A shifted S`: family A read from the guide whose protospacer is S bp away (circular), S = 0 100 300 1,000 3,000 10,000 100,000
                     1,000,000 (0 is the aligned family); part `displacement`
      reach          the arms `family A window shifted S`, S = 1 10 100 1,000 10,000 100,000 1,000,000: every guide is moved S bp along the plus strand (circular), keeps its strand,
                     and its protospacer, PAM and 1,000 nt of flank on each side are cut from the genome at the new place and featurised (`shifted_family_a`, which first checks that the same code at S = 0
                     equals the stored family A, to float32 precision). Unlike `displacement` this exists at 1 and 10 bp, where the nearest guide to S bp away is the guide itself for 97% and 83% of guides.
                     Same model and folds as `displacement` (300 columns kept inside each training fold); part `reach`. Then `retention()` writes results/flank_reach_retention.csv
      full           also accepted (the help string does not list it): runs only the aligned arm `family A shifted 0`, and only when `displacement` is not also named
      asymmetric     the upstream and downstream windows chosen separately, from the grid 50 75 100 150 200 250 300 400 500 750 1000 nt, GC columns only, on seed 41:
                     (A) the symmetric windows 50 75 100 150 200 250 300 400 500 1000; (B) one side varied with the other held at 250; (C) the best cell found so far
                     and its neighbours in the grid; (D) on seeds 42 and 43 the base, 250/250 and the cell chosen on seed 41, as a replication. Symmetric cells
                     already in flank_scale.csv (seed 41) are copied, not refitted. Writes results/flank_window_tune.csv (part, arm, up, down, seed, fold, rho), then
                     results/flank_window_tune_summary.csv (gain over the base and difference from 250/250 per arm, columns `_41` for seed 41 and `_rep` for seeds 42
                     and 43).
      seed-count     the arms `base` and `family A shifted 0` on seeds 41 and 44 to 50, written to results/flank_seed_count.csv (part `seed_count`), with seeds 42
                     and 43 read from flank_scale.csv and seed 41 refitted as a control that must reproduce the stored per-fold values exactly. Then
                     `summary_seed_count` writes results/flank_seed_count_summary.csv: one row per number of repeats (1 to 10), the gain, its spread over folds
                     and over seed means, and a 95% interval computed each way. A separate file because `summary()` quotes one base mean for the whole table
    --seeds N [N ...]    seeds of the fold assignment and of the models for the main parts (default 41); `asymmetric` and `seed-count` ignore it and use their own
                         (41, 42 and 43 as described; 41 and 44 to 50)
    --threads N          threads of the XGBoost fits (default 6; sets `harness.folds.N_JOBS`)
    --summary-only       fit nothing: print both summary tables from the stored result files (flank_scale_summary.csv from flank_scale.csv, and
                         flank_window_tune_summary.csv from flank_window_tune.csv)
  After a run, `summary()` always prints and writes results/flank_scale_summary.csv (part, arm, base_rho, n_folds, rho, gain, gain_sd_over_folds, folds_positive,
  seeds) when a main part was run, and the asymmetric summary when `asymmetric` was run. When `reach` or `displacement` was run (or with --summary-only) `retention()` also prints and
  writes results/flank_reach_retention.csv: per offset and method (`window` from `reach`, `nearest guide` from `displacement`, not at 1 and 10 bp), the gain, its sd over folds, the aligned
  gain on the same folds, the retention (their ratio) and a 95% interval from resampling the folds.

Reads:   data/interim/expanded_X.npy and expanded_meta.json (the base columns), data/interim/curated_guide_index.csv (positions, strands and genes of the 33,567
         guides), data/reference/NC_000913.2.fasta (the genome the windows are cut from), data/interim/features/a_flank_curated.csv (`displacement`, `full`),
         results/flank_scale.csv (resuming, `asymmetric` and the summaries)
Writes:  results/flank_scale.csv, results/flank_scale_summary.csv, results/flank_reach_retention.csv, results/flank_window_tune.csv, results/flank_window_tune_summary.csv,
         results/flank_seed_count.csv, results/flank_seed_count_summary.csv
"""
from __future__ import annotations

import argparse
import time

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from .. import config
from ..common import OUT

RESULT = OUT / "flank_scale.csv"
SUMMARY = OUT / "flank_scale_summary.csv"
WINDOWS = (10, 25, 50, 100, 250, 500, 1000, 2000, 5000)
FAMILY_A_WINDOWS = (50, 250, 500, 1000)
PARTITION_WINDOWS = tuple(sorted(set(WINDOWS) | {75, 150, 200, 300, 400}))       # the 14 symmetric windows of Figure 1b
SHIFTS = (0, 100, 300, 1_000, 3_000, 10_000, 100_000, 1_000_000)
REACH_SHIFTS = (1, 10, 100, 1_000, 10_000, 100_000, 1_000_000)          # part `reach`: one step per decade, from 1 bp to 1 Mb
RETENTION = OUT / "flank_reach_retention.csv"
SEED_COUNT = OUT / "flank_seed_count.csv"                                # part `seed-count`: the two headline arms on ten fold assignments
SEED_COUNT_SUMMARY = OUT / "flank_seed_count_summary.csv"
SEED_COUNT_SEEDS = (41,) + tuple(range(44, 51))                          # 42 and 43 are read from flank_scale.csv; 41 is refitted as a reproduction control
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def _prefix_counts(genome: str, pad: int = 6000) -> np.ndarray:
    """Cumulative counts of A, C, G, T along the plus strand, genome plus `pad` nt of its start (circular)."""
    g = (genome + genome[:pad]).upper()
    arr = np.frombuffer(g.encode(), dtype=np.uint8)
    out = np.zeros((len(arr) + 1, 4), dtype=np.int64)
    for j, b in enumerate("ACGT"):
        out[1:, j] = np.cumsum(arr == ord(b))
    return out


def _window_fractions(cs: np.ndarray, start: np.ndarray, length: int, plus: np.ndarray) -> np.ndarray:
    """Base fractions (A, C, G, T on the guide's strand) of `length` nt from plus-strand coordinate `start`, circular."""
    n = len(cs) - 1 - 6000
    s = np.mod(start, n)
    cnt = cs[s + length] - cs[s]                                   # plus-strand A, C, G, T counts
    frac = cnt / float(length)
    minus = frac[:, ::-1]                                          # the guide strand reads the complement: A<->T, C<->G
    return np.where(plus[:, None], frac, minus)


def flank_composition(idx: pd.DataFrame, widths=WINDOWS) -> dict[int, tuple[np.ndarray, np.ndarray]]:
    """For each width W: (upstream, downstream) base fractions, each (n_guides, 4), on the guide's strand; upstream is 5' of the protospacer, downstream 3' of the PAM."""
    from ..build import genome

    cs = _prefix_counts(genome.load_genome())
    left = idx["left"].to_numpy(int) - 1                           # the index is 1-based and inclusive; the genome string is 0-based
    right = idx["right"].to_numpy(int) - 1
    plus = (idx["strand"].to_numpy() == "+")
    out = {}
    for W in widths:
        up_start = np.where(plus, left - W, right + 1)             # plus strand: [left - W, left - 1]; minus: [right + 1, right + W]
        dn_start = np.where(plus, right + 4, left - 3 - W)         # plus: [right + 4, right + 3 + W]; minus: [left - 3 - W, left - 4]
        out[W] = (_window_fractions(cs, up_start, W, plus), _window_fractions(cs, dn_start, W, plus))
    return out


def _cols(comp, W, kind):
    up, dn = comp[W]
    if kind == "gc":
        return np.column_stack([up[:, 1] + up[:, 2], dn[:, 1] + dn[:, 2]])
    if kind == "gcpur":
        return np.column_stack([up[:, 1] + up[:, 2], up[:, 0] + up[:, 2], dn[:, 1] + dn[:, 2], dn[:, 0] + dn[:, 2]])
    if kind == "base4":
        return np.column_stack([up, dn])
    if kind == "purine":                                             # A + G, against the pyrimidines C + T
        return np.column_stack([up[:, 0] + up[:, 2], dn[:, 0] + dn[:, 2]])
    if kind == "amino":                                              # A + C, against the keto bases G + T
        return np.column_stack([up[:, 0] + up[:, 1], dn[:, 0] + dn[:, 1]])
    raise ValueError(kind)


def _cv(M, y, groups, fold, n_features, seed):
    from ..harness import folds as sg

    pred = np.empty(len(y))
    for k in range(5):
        va = fold == k
        pred[va] = sg.fit_predict(M[~va], y[~va], M[va], None, n_features, seed)
    return pred


def _record(rows, part, arm, seed, fold, y, pred):
    for k in range(5):
        va = fold == k
        rows.append(dict(part=part, arm=arm, seed=seed, fold=k + 1, rho=float(spearmanr(y[va], pred[va]).statistic)))


def run(parts=("window", "resolution", "displacement"), seeds=(41,), threads: int = 6, verbose: bool = True) -> pd.DataFrame:
    from ..build import genome
    from ..build.build_features import load_curated_index
    from ..harness.curated import load_base, load_block
    from ..harness import folds as sg
    from ..controls.mappability_stratum import _groups

    sg.N_JOBS = threads
    X, y, names, protos = load_base()
    idx = load_curated_index(verbose=False).set_index(config.ID_COL).reindex(protos).reset_index()
    groups = _groups(protos)
    comp = flank_composition(idx, PARTITION_WINDOWS)
    done = pd.read_csv(RESULT) if RESULT.exists() and RESULT.stat().st_size else pd.DataFrame(columns=["part", "arm", "seed", "fold", "rho"])
    rows = done.to_dict("records")

    def have(part, arm, seed):
        return len(done) and ((done.part == part) & (done.arm == arm) & (done.seed == seed)).any()

    def do(part, arm, M, nf, seed):
        if have(part, arm, seed):
            return
        t0 = time.time()
        fold = sg.fold_ids(groups, 5, seed)
        pred = _cv(M, y, groups, fold, nf, seed)
        _record(rows, part, arm, seed, fold, y, pred)
        pd.DataFrame(rows).to_csv(RESULT, index=False)
        if verbose:
            print(f"  {part:12s} {arm:28s} seed {seed}  rho {spearmanr(y, pred).statistic:.4f}  {time.time() - t0:.0f}s", flush=True)

    for seed in seeds:
        do("base", "base", X, None, seed)
        if "window" in parts:
            for W in PARTITION_WINDOWS:                                      # the 14 windows of Figure 1b, GC columns on three seeds
                do("window", f"gc W={W}", np.hstack([X, _cols(comp, W, "gc")]), None, seed)
            for W in WINDOWS:                                                # the four-base arms stay on the nine coarse windows
                do("window", f"base4 W={W}", np.hstack([X, _cols(comp, W, "base4")]), None, seed)
        if "partition" in parts:
            for kind in ("purine", "amino"):
                for W in PARTITION_WINDOWS:
                    do("partition", f"{kind} W={W}", np.hstack([X, _cols(comp, W, kind)]), None, seed)
        if "resolution" in parts:
            for kind in ("gc", "gcpur", "base4"):
                do("resolution", f"{kind} at 50/250/500/1000", np.hstack([X] + [_cols(comp, W, kind) for W in FAMILY_A_WINDOWS]), None, seed)
        if "full" in parts and "displacement" not in parts:                  # the aligned full family on this seed: the same arm as shift 0 below
            A, _ = load_block("a_flank", protos)
            do("displacement", "family A shifted 0", np.hstack([X, A]), config.N_FEATURES, seed)
        if "displacement" in parts:
            A, anames = load_block("a_flank", protos)
            pos = idx["left"].to_numpy(float)
            order = np.argsort(pos)
            sp = pos[order]
            glen = float(genome.genome_length())
            for shift in SHIFTS:
                tgt = (pos + shift) % glen
                j = np.clip(np.searchsorted(sp, tgt), 0, len(sp) - 1)
                lft = np.clip(j - 1, 0, len(sp) - 1)
                pick = np.where(np.abs(sp[j] - tgt) <= np.abs(sp[lft] - tgt), j, lft)
                As = A if shift == 0 else A[order[pick]]
                do("displacement", f"family A shifted {shift}", np.hstack([X, As]), config.N_FEATURES, seed)
        if "reach" in parts:
            A, _ = load_block("a_flank", protos)
            for shift in REACH_SHIFTS:
                if have("reach", f"family A window shifted {shift}", seed):
                    continue
                As = shifted_family_a(idx, shift, check=(A if shift == REACH_SHIFTS[0] else None))
                do("reach", f"family A window shifted {shift}", np.hstack([X, As]), config.N_FEATURES, seed)
    return pd.DataFrame(rows)


def shifted_family_a(idx: pd.DataFrame, shift: int, check: np.ndarray | None = None) -> np.ndarray:
    """Family A (348 columns, one row per guide of `idx`) read from the DNA exactly `shift` bp along the plus strand: every guide is moved by `shift` bp (circular) keeping its strand, and its protospacer, PAM and 1,000 nt of flank
    on each side are cut from the genome at the new place, in the guide's orientation, then featurised by `build.a_flank_fast`. `shift` 0 is the aligned family. With `check` (the stored aligned family, float32) the same code at shift 0 is compared with it first, to float32 precision."""
    from ..build import a_flank_fast, genome

    g = genome.load_genome()
    glen = len(g)

    def block(S: int) -> np.ndarray:
        rows = []
        for left, strand in zip(idx["left"].to_numpy(int), idx["strand"].to_numpy()):
            new_left = (left - 1 + S) % glen + 1
            c = genome.guide_context(new_left, new_left + 19, strand, config.FLANK, g)
            rows.append((c["protospacer"], c["pam"], c["upstream"], c["downstream"]))
        pidx = pd.DataFrame(rows, columns=["protospacer", "pam", "upstream", "downstream"])
        pidx.insert(0, config.ID_COL, idx[config.ID_COL].to_numpy())
        pidx["located"] = True
        return a_flank_fast.build_fast(pidx).drop(columns=config.ID_COL).to_numpy(float)

    if check is not None:
        zero = block(0)
        same = bool((np.isnan(zero) == np.isnan(check)).all() and np.allclose(zero, check.astype(float), rtol=1e-6, atol=1e-6, equal_nan=True))      # the stored block is read as float32
        print(f"  check: family A rebuilt at shift 0 equals the stored one: {bool(same)}", flush=True)
        assert same, "family A rebuilt at an offset of 0 differs from a_flank_curated.csv"
    return block(shift)


def summary() -> pd.DataFrame:
    """One row per arm: its gain over the 20-mer base, paired fold by fold, with a 95% t interval over those folds."""
    from scipy.stats import t as student_t

    d = pd.read_csv(RESULT)
    base = d[d.arm == "base"].set_index(["seed", "fold"]).rho
    rows = []
    for (part, arm), g in d[d.arm != "base"].groupby(["part", "arm"], sort=False):
        g = g.set_index(["seed", "fold"])
        gain = g.rho - base.reindex(g.index)
        h = float(student_t.ppf(0.975, len(gain) - 1) * gain.std(ddof=1) / np.sqrt(len(gain))) if len(gain) > 1 else float("nan")
        rows.append(dict(part=part, arm=arm, n_folds=len(gain), rho=float(g.rho.mean()), gain=float(gain.mean()), gain_sd_over_folds=float(gain.std(ddof=1)),
                         gain_lo=float(gain.mean()) - h, gain_hi=float(gain.mean()) + h,
                         folds_positive=int((gain > 0).sum()), seeds=int(g.index.get_level_values(0).nunique())))
    s = pd.DataFrame(rows)
    s.insert(2, "base_rho", float(d[d.arm == "base"].rho.mean()))
    s.to_csv(SUMMARY, index=False)
    return s


def run_seed_count(seeds=SEED_COUNT_SEEDS, threads: int = 8, verbose: bool = True) -> pd.DataFrame:
    """How much does a repeat of the fold assignment buy? The two headline arms on ten seeds, written to a file of their own.

    `base` and `family A shifted 0` are exactly the arms of `run()`, fitted by the same code on the same groups, so the
    seeds this adds can sit beside the stored ones. They go to `flank_seed_count.csv` rather than to `flank_scale.csv`
    because `summary()` pairs every arm against the base over the seeds they share and quotes one base mean for the
    whole table: extra seeds on two arms would move numbers the rest of the table does not have.
    """
    from ..build.build_features import load_curated_index
    from ..harness.curated import load_base, load_block
    from ..harness import folds as sg
    from ..controls.mappability_stratum import _groups

    sg.N_JOBS = threads
    X, y, names, protos = load_base()
    idx = load_curated_index(verbose=False).set_index(config.ID_COL).reindex(protos).reset_index()
    groups = _groups(protos)
    A, _ = load_block("a_flank", protos)
    done = pd.read_csv(SEED_COUNT) if SEED_COUNT.exists() and SEED_COUNT.stat().st_size else pd.DataFrame(columns=["part", "arm", "seed", "fold", "rho"])
    rows = done.to_dict("records")
    for seed in seeds:
        fold = sg.fold_ids(groups, 5, seed)
        for arm, M, nf in (("base", X, None), ("family A shifted 0", np.hstack([X, A]), config.N_FEATURES)):
            if len(done) and ((done.arm == arm) & (done.seed == seed)).any():
                continue
            t0 = time.time()
            pred = _cv(M, y, groups, fold, nf, seed)
            _record(rows, "seed_count", arm, seed, fold, y, pred)
            pd.DataFrame(rows).to_csv(SEED_COUNT, index=False)
            if verbose:
                print(f"  seed_count   {arm:28s} seed {seed}  rho {spearmanr(y, pred).statistic:.4f}  {time.time() - t0:.0f}s", flush=True)
    return summary_seed_count(verbose=verbose)


def seed_count_folds() -> pd.DataFrame:
    """The per-fold rho of the two arms over every seed available, the fresh file and the stored one together.

    Seed 41 exists in both: it is refitted here as a control, and the two copies must agree exactly (the same code, the
    same groups, the same seed), which is checked rather than assumed.
    """
    fresh = pd.read_csv(SEED_COUNT)
    stored = pd.read_csv(RESULT)
    stored = stored[((stored.part == "base") | (stored.arm == "family A shifted 0")) & stored.seed.isin((41, 42, 43))]
    key = ["arm", "seed", "fold"]
    both = fresh.merge(stored, on=key, suffixes=("_fresh", "_stored"))
    if len(both):
        gap = float(np.abs(both.rho_fresh - both.rho_stored).max())
        assert gap < 1e-12, f"the refit of a stored seed does not reproduce it (largest difference {gap:.2e})"
    return pd.concat([fresh[key + ["rho"]], stored[stored.seed.isin((42, 43))][key + ["rho"]]], ignore_index=True)


def summary_seed_count(verbose: bool = True) -> pd.DataFrame:
    """The gain and its interval as seeds are added, one row per number of repeats.

    Two intervals per row, because they answer different questions: `fold` treats each of the 5S folds as a unit (what
    the report quotes elsewhere), `seed` treats each seed's mean as the unit, which is the only one of the two whose
    unit is independent -- the five folds of one seed partition the same guides.
    """
    from scipy.stats import t as student_t

    d = seed_count_folds()
    p = d.pivot_table(index=["seed", "fold"], columns="arm", values="rho")
    gain = (p["family A shifted 0"] - p["base"]).dropna()
    seeds = sorted(gain.index.get_level_values(0).unique())
    rows = []
    for s in range(1, len(seeds) + 1):
        g = gain[gain.index.get_level_values(0).isin(seeds[:s])]
        per_seed = g.groupby(level=0).mean()
        row = dict(seeds=s, n_folds=len(g), gain=float(g.mean()), fold_sd=float(g.std(ddof=1)),
                   seed_sd=float(per_seed.std(ddof=1)) if s > 1 else float("nan"))
        for label, v in (("fold", g.to_numpy()), ("seed", per_seed.to_numpy())):
            if len(v) > 1:
                h = float(student_t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v)))
                row[f"{label}_lo"], row[f"{label}_hi"], row[f"{label}_half_width"] = float(v.mean()) - h, float(v.mean()) + h, h
            else:
                row[f"{label}_lo"] = row[f"{label}_hi"] = row[f"{label}_half_width"] = float("nan")
        rows.append(row)
    s = pd.DataFrame(rows)
    s.to_csv(SEED_COUNT_SUMMARY, index=False)
    if verbose:
        print(s.to_string(index=False, float_format=lambda v: f"{v:.5f}"))
        print(f"written -> {SEED_COUNT_SUMMARY}")
    return s


def retention(B: int = 2000, seed: int = 0) -> pd.DataFrame:
    """The share of family A's gain that survives reading the flank from DNA `offset` bp away, one row per offset and method, written to `flank_reach_retention.csv`.

    `window` is part `reach` (the flank cut from the genome exactly `offset` bp along); `nearest guide` is part `displacement` (the family A row of the guide nearest to `offset` bp away, which is the guide itself
    for most guides at 1 and 10 bp and is not reported there). Retention is the mean gain at that offset over the mean gain of the aligned family on the same folds; its interval resamples the folds."""
    d = pd.read_csv(RESULT)
    base = d[d.arm == "base"].set_index(["seed", "fold"]).rho
    al = d[d.arm == "family A shifted 0"].set_index(["seed", "fold"]).rho
    rng = np.random.default_rng(seed)
    rows = []
    for part, method, prefix, offsets in (("reach", "window", "family A window shifted ", REACH_SHIFTS), ("displacement", "nearest guide", "family A shifted ", SHIFTS)):
        for off in offsets:
            g = d[(d.part == part) & (d.arm == f"{prefix}{off}")].set_index(["seed", "fold"]).rho
            if not len(g):
                continue
            if method == "nearest guide" and off in (0, 1, 10):
                continue
            gain, ref = g - base.reindex(g.index), al.reindex(g.index) - base.reindex(g.index)
            ok = ref.notna()
            gain, ref = gain[ok], ref[ok]
            ratios = np.array([gain.to_numpy()[k].mean() / ref.to_numpy()[k].mean() for k in rng.integers(0, len(gain), (B, len(gain)))])
            rows.append(dict(offset_bp=off, method=method, n_folds=len(gain), seeds=int(gain.index.get_level_values(0).nunique()), gain=float(gain.mean()),
                             gain_sd_over_folds=float(gain.std(ddof=1)), aligned_gain_same_folds=float(ref.mean()), retention=float(gain.mean() / ref.mean()),
                             retention_lo=float(np.percentile(ratios, 2.5)), retention_hi=float(np.percentile(ratios, 97.5))))
    out = pd.DataFrame(rows).sort_values(["offset_bp", "method"]).reset_index(drop=True)
    out.to_csv(RETENTION, index=False)
    return out


# ------------------------------------------------------------------------------------------------ the two windows tuned separately
# Part `asymmetric`: the upstream window U and the downstream window D chosen separately. Same engine as the symmetric arms above, so every arm is paired by fold with `flank_scale.csv`.
#   A  five symmetric windows added to the nine of `window` (75, 150, 200, 300, 400 nt);  B  one side varied over the grid with the other held at 250 nt;
#   C  the best cell and its neighbours (3 x 3);  D  the best cell, 250/250 and the base on seeds 42 and 43, because a cell chosen from many on the folds it is scored on overstates its lead.
# Results: `flank_window_tune.csv`; summary with paired differences against 250/250: `flank_window_tune_summary.csv` (columns `_41` for the selection seed, `_rep` for the replication seeds).
TUNE_RESULT = OUT / "flank_window_tune.csv"
TUNE_SUMMARY = OUT / "flank_window_tune_summary.csv"
TUNE_GRID = (50, 75, 100, 150, 200, 250, 300, 400, 500, 750, 1000)
TUNE_NEW_SYMMETRIC = (75, 150, 200, 300, 400)
TUNE_CENTRE = 250


def _arm(u: int, d: int) -> str:
    return f"gc up={u} down={d}"


def _asym_cols(comp, u: int, d: int) -> np.ndarray:
    up, dn = comp[u][0], comp[d][1]
    return np.column_stack([up[:, 1] + up[:, 2], dn[:, 1] + dn[:, 2]])


def run_asymmetric(threads: int = 9, verbose: bool = True) -> None:
    from ..build.build_features import load_curated_index
    from ..harness.curated import load_base
    from ..harness import folds as sg
    from ..controls.mappability_stratum import _groups

    sg.N_JOBS = threads
    X, y, names, protos = load_base()
    idx = load_curated_index(verbose=False).set_index(config.ID_COL).reindex(protos).reset_index()
    groups = _groups(protos)
    comp = flank_composition(idx, TUNE_GRID)
    done = pd.read_csv(TUNE_RESULT) if TUNE_RESULT.exists() and TUNE_RESULT.stat().st_size else pd.DataFrame(columns=["part", "arm", "up", "down", "seed", "fold", "rho"])
    rows = done.to_dict("records")
    old = pd.read_csv(RESULT)                                           # the symmetric arms already measured by flank_scale.py (same data, folds and model)

    def have(arm, seed):
        return len(done) and ((done.arm == arm) & (done.seed == seed)).any() or any(r["arm"] == arm and r["seed"] == seed for r in rows)

    def do(part, u, d, seed):
        arm = "base" if u is None else _arm(u, d)
        if have(arm, seed):
            return
        if u is not None and u == d and seed == 41:                         # a symmetric arm of flank_scale.py: reuse its per-fold values
            o = old[(old.arm == f"gc W={u}") & (old.seed == 41)]
            if len(o):
                for _, r in o.iterrows():
                    rows.append(dict(part=part, arm=arm, up=u, down=d, seed=41, fold=int(r.fold), rho=float(r.rho)))
                pd.DataFrame(rows).to_csv(TUNE_RESULT, index=False)
                return
        if u is None and seed == 41:
            o = old[(old.arm == "base") & (old.seed == 41)]
            for _, r in o.iterrows():
                rows.append(dict(part="base", arm="base", up=0, down=0, seed=41, fold=int(r.fold), rho=float(r.rho)))
            pd.DataFrame(rows).to_csv(TUNE_RESULT, index=False)
            return
        t0 = time.time()
        fold = sg.fold_ids(groups, 5, seed)
        M = X if u is None else np.hstack([X, _asym_cols(comp, u, d)])
        pred = _cv(M, y, groups, fold, None, seed)
        for k in range(5):
            va = fold == k
            rows.append(dict(part=part, arm=arm, up=0 if u is None else u, down=0 if u is None else d, seed=seed, fold=k + 1, rho=float(spearmanr(y[va], pred[va]).statistic)))
        pd.DataFrame(rows).to_csv(TUNE_RESULT, index=False)
        if verbose:
            print(f"  {part:12s} {arm:24s} seed {seed}  rho {spearmanr(y, pred).statistic:.4f}  {time.time() - t0:.0f}s", flush=True)

    def mean_rho(u, d, seed=41):
        r = pd.DataFrame(rows)
        return float(r[(r.arm == _arm(u, d)) & (r.seed == seed)].rho.mean())

    do("base", None, None, 41)
    for W in TUNE_NEW_SYMMETRIC + (50, 100, 250, 500, 1000):                    # A
        do("symmetric", W, W, 41)
    for W in TUNE_GRID:                                                          # B
        do("one side", W, TUNE_CENTRE, 41)
        do("one side", TUNE_CENTRE, W, 41)
    cells = {(r["up"], r["down"]) for r in rows if r["arm"].startswith("gc") and r["seed"] == 41}
    u0, d0 = max(cells, key=lambda c: mean_rho(*c))
    iu, idn = TUNE_GRID.index(u0), TUNE_GRID.index(d0)
    print(f"  best cell so far: up={u0} down={d0} (mean rho {mean_rho(u0, d0):.4f})", flush=True)
    for a in range(max(iu - 1, 0), min(iu + 2, len(TUNE_GRID))):                 # C
        for b in range(max(idn - 1, 0), min(idn + 2, len(TUNE_GRID))):
            do("refine", TUNE_GRID[a], TUNE_GRID[b], 41)
    cells = {(r["up"], r["down"]) for r in rows if r["arm"].startswith("gc") and r["seed"] == 41}
    u1, d1 = max(cells, key=lambda c: mean_rho(*c))
    print(f"  selected cell: up={u1} down={d1} (mean rho {mean_rho(u1, d1):.4f}); 250/250 {mean_rho(250, 250):.4f}", flush=True)
    for seed in (42, 43):                                                   # D
        do("replicate", None, None, seed)
        do("replicate", TUNE_CENTRE, TUNE_CENTRE, seed)
        do("replicate", u1, d1, seed)
    pd.DataFrame(rows).to_csv(TUNE_RESULT, index=False)


def summary_asymmetric() -> pd.DataFrame:
    """One row per arm. The columns ending `_41` are the selection seed (every arm has them); those ending `_rep` pool the replication seeds 42 and 43 (only the arms of part D have them)."""
    d = pd.read_csv(TUNE_RESULT).drop_duplicates(["arm", "seed", "fold"])
    base = d[d.arm == "base"].set_index(["seed", "fold"]).rho
    ref = d[d.arm == _arm(TUNE_CENTRE, TUNE_CENTRE)].set_index(["seed", "fold"]).rho
    rows = []
    for arm, g in d[d.arm != "base"].groupby("arm", sort=False):
        g = g.set_index(["seed", "fold"])
        gain, vs = g.rho - base.reindex(g.index), g.rho - ref.reindex(g.index)
        row = dict(arm=arm, part=g.part.iloc[0], up=int(g.up.iloc[0]), down=int(g.down.iloc[0]))
        for tag, sel in (("41", g.index.get_level_values(0) == 41), ("rep", g.index.get_level_values(0) != 41)):
            n = int(sel.sum())
            row.update({f"n_folds_{tag}": n, f"gain_{tag}": float(gain[sel].mean()) if n else np.nan,
                        f"gain_sd_{tag}": float(gain[sel].std(ddof=1)) if n > 1 else np.nan,
                        f"minus_250_250_{tag}": float(vs[sel].mean()) if n else np.nan,
                        f"minus_250_250_sd_{tag}": float(vs[sel].std(ddof=1)) if n > 1 else np.nan,
                        f"folds_ahead_{tag}": int((vs[sel] > 0).sum()) if n else 0})
        rows.append(row)
    s = pd.DataFrame(rows)
    s.to_csv(TUNE_SUMMARY, index=False)
    return s


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--parts", nargs="*", default=["window", "resolution", "displacement"], help="window, partition, resolution, displacement, reach, asymmetric, seed-count")
    ap.add_argument("--seeds", type=int, nargs="*", default=[41])
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--summary-only", action="store_true")
    a = ap.parse_args(argv)
    main_parts = tuple(p for p in a.parts if p not in ("asymmetric", "seed-count"))
    if not a.summary_only:
        if main_parts:
            run(main_parts, tuple(a.seeds), a.threads)
        if "asymmetric" in a.parts:
            run_asymmetric(a.threads)
        if "seed-count" in a.parts:
            run_seed_count(threads=a.threads)
    elif "seed-count" in a.parts:
        summary_seed_count()
    if main_parts or a.summary_only:
        print(summary().round(4).to_string(index=False))
        if a.summary_only or "reach" in a.parts or "displacement" in a.parts:
            print(retention().round(4).to_string(index=False))
    if "asymmetric" in a.parts or a.summary_only:
        print(summary_asymmetric().round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
