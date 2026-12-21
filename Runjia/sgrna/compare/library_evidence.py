"""Four tests of the library choice, each aimed at evidence the existing comparisons cannot give.

The shipped model is a tuned XGBoost, and at an equal search budget LightGBM and CatBoost tie with it on the standard
folds (`compare.lgb_vs_xgb`: 0.7237, 0.7243, 0.7236). The only places an ordering appears are crisprHAL 2's eSpCas9
split, where XGBoost leads by +0.0017 and +0.0026, and the zero-shot transfer to *C. rodentium*, where CatBoost leads
by +0.0017 (`rodentium_tuned_transfer.csv`). Both are point estimates with nothing attached, and the first is measured
on a split where **57% of the test guides are in the screen the settings were chosen on**, under that screen's own
labels. This module measures the four things that would settle it:

  unseen      the eSpCas9 split restricted to the 43% of test guides absent from the WT-SpCas9 cohort. If the lead
              survives there it is a lead; if it is a creature of the shared 57%, it is not. Scored on four row sets
              (all, the shared guides, the rest, and the rest over 100 nt from every cohort guide, which removes the
              shared neighbourhood as well as the shared guide) from one fit per arm, so they differ only in which rows
              are read. The fourth row set is small, and the run says how small: the cohort tiles the genome densely
              enough that a wider separation leaves nothing to measure.
  rodentium   a guide-level bootstrap of the *C. rodentium* transfer, replacing the three-seed spread, so that screen's
              +0.0017 is an interval on the same footing as eSpCas9's. The stored run reports a mean over three seeds
              and nothing about guides; this one averages the three seeds' predictions and resamples the 25,210 guides.
  tevsa       a third screen neither search ever saw: crisprHAL's *C. rodentium* **TevSaCas9** set, 20,251 guides at a
              different nuclease, a different PAM and a different spacer length, with the same zero-shot protocol.
              A tie-break only if it shows signal; the first thing it reports is whether family A still helps there.

The fourth test, paired intervals between the libraries on the WT split and on the standard folds, needed no module: it
is `compare.vs_crisprhal`'s `_rows(..., ref=)`, which `espcas9` was passing and `wt` and `folds` were not (section 150).

What this does not do is refit anything the project already has. The eSpCas9 arms are refitted because the stored file
holds no per-guide predictions, not because the numbers are in doubt: the `all` scope reproduces
`vs_crisprhal_espcas9.csv` to four decimals, and the run says so before it reports anything else.

**Equal columns, not each arm's own.** Every arm here takes the top 300 by the same XGBoost gain ranker, which is what
`compare.transfer` does and what the stored *C. rodentium* rows used, so the three libraries see one column set. A
library comparison at each arm's own budget (450, 300, 450) would confound the two.

Run (the project interpreter: xgboost, lightgbm and catboost):
    ./run_ext.sh sgrna.compare.library_evidence --part unseen        # ~5 min: six arms on crisprHAL's eSpCas9 split
    ./run_ext.sh sgrna.compare.library_evidence --part rodentium     # ~15 min: 9 fits, E. coli -> C. rodentium TevSpCas9
    ./run_ext.sh sgrna.compare.library_evidence --part tevsa         # ~40 min: builds the TevSaCas9 matrix, then 18 fits
    ./run_ext.sh sgrna.compare.library_evidence --part summary       # re-print every table from the stored files

Flags:
    --part NAME     unseen, rodentium, tevsa or summary (default summary, which fits nothing)
    --boot N        bootstrap resamples for every interval (default 4000, as `vs_crisprhal.paired_boot`)
    --seeds S       comma-separated seeds for the transfer parts (default 41,42,43, the standard three)

Reads:   data/interim/transfer_{WT-SpCas9,eSpCas9,TevSpCas9,TevSaCas9}/ (built here when absent, which for TevSaCas9
         needs external_data/C_rodentium/NC_013716.1.fasta), external_data/crisprHAL/data/*_{training,testing}_data.csv,
         results/tune_configs.json and mix_configs_{lgb,cat}.json through `vs_crisprhal.member_specs`, the main
         project's preds_final_espcas9_crisprhal.csv (crisprHAL 2's shipped predictions on their split),
         results/vs_crisprhal_espcas9.csv and rodentium_tuned_transfer.csv as the reproduction controls
Writes:  results/library_scopes_espcas9.csv (one row per arm x scope), results/library_transfer_boot.csv (one row per
         screen x model, with the paired interval against the shipped model), results/library_transfer_folds.csv (one
         row per screen x model x seed x arm: the fits the bootstrap is built from)
"""
from __future__ import annotations

import argparse
import json

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from .. import config
from ..common import OUT
from . import transfer as T
from .vs_crisprhal import hal_split, member_specs, paired_boot, train_predict

TUNED = ("d099x", "lgb045x", "cat167x")
LABEL = {"d099x": "XGBoost (tuned, shipped)", "lgb045x": "LightGBM (tuned)", "cat167x": "CatBoost (tuned)"}
REF = "d099x"
SEEDS = (41, 42, 43)
C_RODENTIUM = config.EXTERNAL / "C_rodentium" / "NC_013716.1.fasta"
SCOPES_CSV = OUT / "library_scopes_espcas9.csv"
BOOT_CSV = OUT / "library_transfer_boot.csv"
FOLDS_CSV = OUT / "library_transfer_folds.csv"

# the six arms of the stored eSpCas9 comparison, so the `all` scope reproduces it row for row
ESP_FAMILIES = {
    "champion": ["champion"],
    "tuned XGBoost (d099x)": ["d099x"],
    "XGBoost average of 5": ["d099x", "d077x", "d021x", "d080x", "d000x"],
    "mixed ensemble": [["d099x", "d077x", "d021x", "d080x", "d000x"], ["lgb011", "lgb018"], ["cat015", "cat023"]],
    "LightGBM (lgb045x)": ["lgb045x"],
    "CatBoost (cat167x)": ["cat167x"],
}
ESP_REF = "tuned XGBoost (d099x)"
# How far from a cohort guide a test guide has to sit for its neighbourhood to be new as well. Family A's widest window is
# 1 kb each way, but the cohort tiles the genome too densely for that: of the 25,922 eSpCas9 guides outside it, 9,108 are more
# than 100 nt from every cohort guide, 4,103 more than 200, 734 more than 500 and 85 more than 1,000. At 1 kb the row set is
# about 17 guides, so the only separable scale is the local one, and even it costs most of the resolution (see `unseen`).
FAR_NT = 100


def _fit_predict(name: str, A, y, B, seed: int):
    """One tuned configuration fitted on `A` and predicting `B`, built exactly as every other comparison in the project builds it.

    `tuning.mix_ecoli.fit_predict` is the one constructor for these three configurations (`compare.vs_crisprhal.train_predict`,
    `tuning.mix_ecoli.stage2` and `compare.lgb_vs_xgb` all go through it), including the detail that a draw's tree count is
    applied when predicting rather than when fitting. Reconstructing the estimators here instead would make a library comparison
    that differs from the project's other library comparisons in the one place it must not.
    """
    from ..tuning import mix_ecoli as M
    kind, _, k, cfg = member_specs([name])[0]
    out = M.fit_predict(kind, cfg, A, y, B, seed, ks=[k])
    return np.asarray(out[k]).ravel()


# ---------------------------------------------------------------- 1. the eSpCas9 split, by scope
def unseen(n_boot: int) -> pd.DataFrame:
    """The arms of `vs_crisprhal --condition espcas9`, scored on all test guides, on those in the WT cohort and on the rest."""
    from .vs_crisprhal import arms_from, _flat
    Xtr, ytr, Xte, yte, order, hal = hal_split("espcas9")
    both = hal.loc[hal.index.intersection(order)]
    pos = order.get_indexer(both.index)
    y = yte[pos]
    assert np.allclose(y, both["y"].to_numpy(), atol=1e-9), "label alignment with crisprHAL's predictions failed"
    ph = both["pred"].to_numpy()
    protos = pd.Index(both.index)

    wt_meta = json.loads((config.INTERIM / "transfer_WT-SpCas9" / "meta.json").read_text())
    esp_meta = json.loads((config.INTERIM / "transfer_eSpCas9" / "meta.json").read_text())
    wt = set(wt_meta["protospacers"])
    seen = np.asarray(protos.isin(wt))
    # Dropping the shared guides leaves the shared *neighbourhoods*: a guide the search never saw can still sit beside one
    # it did, and family A reads up to 1 kb each way. The fourth row set removes both, so the two can be told apart.
    left = pd.Series(esp_meta["left"], index=pd.Index(esp_meta["protospacers"])).reindex(protos).to_numpy(float)
    wt_left = np.sort(np.asarray(wt_meta["left"], dtype=float))
    j = np.clip(np.searchsorted(wt_left, left), 1, len(wt_left) - 1)
    near = np.minimum(np.abs(left - wt_left[j - 1]), np.abs(left - wt_left[j]))
    far = (~seen) & (near > FAR_NT)
    print(f"  eSpCas9 test guides {len(protos):,}: {seen.sum():,} in the WT-SpCas9 cohort ({100 * seen.mean():.1f}%), "
          f"{(~seen).sum():,} absent from it, {far.sum():,} of those over {FAR_NT} nt from every cohort guide too", flush=True)

    names = sorted({n for v in ESP_FAMILIES.values() for n in _flat(v)})
    preds, _ = train_predict(member_specs(names), Xtr, ytr, Xte)
    arms = arms_from({k: v[pos] for k, v in preds.items()}, ESP_FAMILIES)

    rows = []
    for scope, m in (("all", np.ones(len(y), bool)), ("in the WT cohort", seen), ("absent from it", ~seen),
                     (f"absent, and over {FAR_NT} nt away", far)):
        for lab, p in arms.items():
            d_h, lo_h, hi_h = paired_boot(y[m], p[m], ph[m], n_boot=n_boot)
            if lab == ESP_REF:
                d_r, lo_r, hi_r = 0.0, 0.0, 0.0
            else:
                d_r, lo_r, hi_r = paired_boot(y[m], p[m], arms[ESP_REF][m], n_boot=n_boot)
            rows.append(dict(scope=scope, arm=lab, n_test=int(m.sum()), rho=float(spearmanr(y[m], p[m]).statistic),
                             crisprhal=float(spearmanr(y[m], ph[m]).statistic),
                             diff=d_h, lo=lo_h, hi=hi_h, ref_arm=ESP_REF, d_vs_ref=d_r, ref_lo=lo_r, ref_hi=hi_r))
            print(f"    {scope:17s} {lab:24s} rho {rows[-1]['rho']:.4f}  vs crisprHAL {d_h:+.4f} [{lo_h:+.4f}, {hi_h:+.4f}]"
                  f"   vs {ESP_REF}: {d_r:+.4f} [{lo_r:+.4f}, {hi_r:+.4f}]", flush=True)
    out = pd.DataFrame(rows)
    out.to_csv(SCOPES_CSV, index=False)

    stored = OUT / "vs_crisprhal_espcas9.csv"
    if stored.exists():                                       # the control: the `all` scope is the stored comparison
        s = pd.read_csv(stored).set_index("arm").rho
        a = out[out.scope == "all"].set_index("arm").rho
        worst = max(abs(a[k] - s[k]) for k in a.index if k in s.index)
        print(f"\n  control: the `all` scope reproduces vs_crisprhal_espcas9.csv to {worst:.5f} "
              f"-> {'reproduces' if worst < 5e-4 else 'DOES NOT REPRODUCE, treat the rest as void'}")
    return out


# ---------------------------------------------------------------- 2 and 3. zero-shot transfer, bootstrapped on guides
def _transfer_preds(target: str, seeds, arms=("base+a_flank",), genome=None):
    """Fit each tuned configuration on all of WT-SpCas9 and predict every guide of `target`. -> (y, {(model, seed, arm): pred})."""
    from ..harness.run_ablation import _impute, top_columns
    Xs, ys, names = T.build("WT-SpCas9", verbose=True)
    Xt, yt, names_t = T.build(target, genome_fasta=genome, verbose=True)
    if list(names) != list(names_t):
        raise SystemExit("feature names differ between screens")
    n_base = json.loads((config.INTERIM / "transfer_WT-SpCas9" / "meta.json").read_text())["n_base"]
    cols = {"base": np.arange(n_base), "base+a_flank": np.arange(Xs.shape[1])}

    out = {}
    for arm in arms:
        A = np.asarray(Xs[:, cols[arm]], dtype=np.float32)
        B = np.asarray(Xt[:, cols[arm]], dtype=np.float32)
        A, B = _impute(A, B)
        for seed in seeds:
            top = top_columns(A, ys, seed, config.N_FEATURES)
            A2, B2 = A[:, top], B[:, top]
            for name in TUNED:
                p = _fit_predict(name, A2, ys, B2, seed)
                out[(name, seed, arm)] = p
                print(f"    {target:10s} {arm:12s} {name:8s} seed {seed}  rho {spearmanr(yt, p).statistic:.4f}", flush=True)
    return np.asarray(yt, float), out


def transfer_boot(target: str, label: str, seeds, n_boot: int, arms=("base+a_flank",), genome=None) -> pd.DataFrame:
    """One zero-shot screen: per-seed rows, then the seed-averaged predictions bootstrapped over guides against the shipped model."""
    y, preds = _transfer_preds(target, seeds, arms=arms, genome=genome)
    folds = pd.DataFrame([dict(screen=label, target=target, model=n, seed=s, arm=a, n_test=len(y),
                               spearman=float(spearmanr(y, p).statistic))
                          for (n, s, a), p in preds.items()])
    rows = []
    for arm in arms:
        avg = {n: np.mean([preds[(n, s, arm)] for s in seeds], axis=0) for n in TUNED}
        for n in TUNED:
            d, lo, hi = (0.0, 0.0, 0.0) if n == REF else paired_boot(y, avg[n], avg[REF], n_boot=n_boot)
            per_seed = folds[(folds.model == n) & (folds.arm == arm)].spearman
            rows.append(dict(screen=label, target=target, arm=arm, model=n, label=LABEL[n], n_test=len(y),
                             rho_seed_averaged=float(spearmanr(y, avg[n]).statistic),
                             rho_mean_over_seeds=float(per_seed.mean()), rho_sd_over_seeds=float(per_seed.std(ddof=1)),
                             ref_model=REF, d_vs_ref=d, lo=lo, hi=hi, excludes_zero=bool(lo > 0 or hi < 0)))
    return pd.DataFrame(rows), folds


def _store(boot: pd.DataFrame, folds: pd.DataFrame) -> None:
    for df, path, keys in ((boot, BOOT_CSV, ["screen", "arm", "model"]), (folds, FOLDS_CSV, ["screen", "model", "seed", "arm"])):
        prev = pd.read_csv(path) if path.exists() else pd.DataFrame(columns=df.columns)
        both = pd.concat([prev, df], ignore_index=True)
        both = both.drop_duplicates(subset=keys, keep="last").sort_values(keys)
        both.to_csv(path, index=False)
        print(f"  written: {path.name} ({len(both)} rows)")


def _print_boot(d: pd.DataFrame) -> None:
    for (screen, arm), g in d.groupby(["screen", "arm"]):
        print(f"\n  {screen}, {arm}, {int(g.n_test.iloc[0]):,} guides, predictions averaged over three seeds")
        for r in g.sort_values("model").itertuples():
            iv = "" if r.model == r.ref_model else f"   vs {r.ref_model}: {r.d_vs_ref:+.4f} [{r.lo:+.4f}, {r.hi:+.4f}]"
            print(f"    {r.label:28s} rho {r.rho_seed_averaged:.4f}  (per seed {r.rho_mean_over_seeds:.4f} "
                  f"sd {r.rho_sd_over_seeds:.4f}){iv}")


def summary() -> int:
    if SCOPES_CSV.exists():
        d = pd.read_csv(SCOPES_CSV)
        print("\ncrisprHAL 2's eSpCas9 split, by row set")
        for scope, g in d.groupby("scope", sort=False):
            print(f"\n  {scope} ({int(g.n_test.iloc[0]):,} guides)")
            for r in g.itertuples():
                iv = "" if r.arm == r.ref_arm else f"   vs the shipped model: {r.d_vs_ref:+.4f} [{r.ref_lo:+.4f}, {r.ref_hi:+.4f}]"
                print(f"    {r.arm:24s} rho {r.rho:.4f}  crisprHAL 2 {r.crisprhal:.4f}{iv}")
    if BOOT_CSV.exists():
        print("\nzero-shot transfer, bootstrapped over guides")
        _print_boot(pd.read_csv(BOOT_CSV))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--part", choices=("unseen", "rodentium", "tevsa", "summary"), default="summary")
    ap.add_argument("--boot", type=int, default=4000)
    ap.add_argument("--seeds", default=",".join(str(s) for s in SEEDS))
    a = ap.parse_args(argv)
    seeds = tuple(int(s) for s in a.seeds.split(",") if s)
    if not (OUT / "tune_configs.json").exists():
        raise SystemExit(f"results/ resolved to {OUT}, which holds no tune_configs.json; run this through ./run_ext.sh")

    if a.part == "unseen":
        print("1. crisprHAL 2's eSpCas9 split, restricted to the guides the settings were never chosen on")
        unseen(a.boot)
    elif a.part == "rodentium":
        print("2. E. coli SpCas9 -> C. rodentium TevSpCas9, bootstrapped over guides")
        boot, folds = transfer_boot("TevSpCas9", "C. rodentium TevSpCas9", seeds, a.boot, genome=str(C_RODENTIUM))
        _store(boot, folds)
        _print_boot(boot)
        st = OUT / "rodentium_tuned_transfer.csv"
        if st.exists():                                       # control: the per-seed fits reproduce the stored run
            s = pd.read_csv(st).query("arm == 'base+a_flank'").set_index(["model", "seed"]).spearman
            f = folds.query("arm == 'base+a_flank'").set_index(["model", "seed"]).spearman
            common = [k for k in f.index if k in s.index]
            worst = max(abs(f[k] - s[k]) for k in common) if common else float("nan")
            print(f"\n  control: {len(common)} of the per-seed fits are in rodentium_tuned_transfer.csv, worst gap {worst:.5f}"
                  f" -> {'reproduces' if worst < 5e-4 else 'DOES NOT REPRODUCE, treat the rest as void'}")
    elif a.part == "tevsa":
        print("3. E. coli SpCas9 -> C. rodentium TevSaCas9, a screen no search has seen")
        boot, folds = transfer_boot("TevSaCas9", "C. rodentium TevSaCas9", seeds, a.boot,
                                    arms=("base", "base+a_flank"), genome=str(C_RODENTIUM))
        _store(boot, folds)
        _print_boot(boot)
        g = folds.pivot_table(index=["model", "seed"], columns="arm", values="spearman")
        gain = (g["base+a_flank"] - g["base"]).groupby(level="model").mean()
        print("\n  does the screen carry the signal at all? family A's gain, per library:")
        for n in TUNED:
            print(f"    {LABEL[n]:28s} {gain[n]:+.4f}")
        if gain.min() <= 0:
            print("  family A does not help on this screen: it is not a tie-break, and the run says so.")
    return summary()


if __name__ == "__main__":
    raise SystemExit(main())
