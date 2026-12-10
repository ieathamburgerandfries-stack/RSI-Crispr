"""Would a tuned LightGBM ship better than the tuned XGBoost? At an equal search budget it is a tie: 0.7237 against
0.7236 over the standard 15 folds and 0.7221 against 0.7215 on genes no search ever saw, with CatBoost 0.7230 -- and all three 0.03 clear of crisprHAL 2.

Why this exists
---------------
FACER is an XGBoost model because the baseline script it grew out of was
(`FINAL_baseline_ecoli_sgRNA_model_5seeds.py`): depth 4, learning rate 0.05,
400 trees and the 300-column budget are inherited from it and were never
selected, and the tuning search then searched XGBoost's knobs because that was
the model in hand. Everything measured since says the library is not the
reason the model works:

  * as a predictor at matched settings, one seed:  XGBoost 0.7084, LightGBM 0.7082
  * the same on the standard three seeds:          XGBoost 0.7083, LightGBM 0.7086
  * as the champion's column selector:             LightGBM +0.0008, a tie
  * as the *shipped* model's selector:             LightGBM -0.0023, and it loses

What has never been measured is the one comparison that would decide what
ships: a LightGBM tuned on its own, against the tuned XGBoost and against
crisprHAL 2, on the project's standard protocol. This module runs it.

The default arms come from the blend search's finalists (`mix_finalists.csv`),
which holds the two best LightGBM configurations by stage-1 rho beside the five
best XGBoost ones. **Those budgets were not equal**: XGBoost had 202 stage-1
draws and LightGBM 40, so the 0.0013 they showed is a budget difference as much
as a library one. Evening the search up (`mix_ecoli --search lgb --draws 200`
then `--stage2 lgb`, the same two stages XGBoost got) produces `lgb045x`, and
that arm ties: 0.7237 against 0.7236, ahead in 8 of the 15 folds, paired p 0.77.
On the held-out CONFIRM genes (`--confirm`, the one comparison no search ever
saw) it is 0.7221 against 0.7215, interval [-0.0009, +0.0021]. Quote the
even-budget pair, not the finalists.

The column budget is not equal either, and it is not a knob of this module: the
prefilter is the top 900 of 6,517 by an **XGBoost** gain ranker, and each member
then takes its own `nf` from the front of that list (d099x 450, lgb011 300,
lgb018 600). A LightGBM arm is therefore fitted on columns a depth-4 XGBoost
thought were important. `--selector lightgbm` re-ranks the prefilter with a
LightGBM gain ranker and leaves everything else alone, which is the only way to
tell a library difference from the ranker's bias. (Measured the other way round,
the swap costs the *XGBoost* model -0.0023: `results/selector_model.csv`.)

The folds are the 15 of the standard protocol -- whole genes, intergenic guides
grouped by 100 kb block, three seeds -- exactly the ones
`gene_grouped_facer_3seeds.csv` and `crisprhal_gene_grouped_3seeds.csv` already
hold, so the comparison is paired fold by fold and neither stored arm is refitted.

    ./run_ext.sh sgrna.compare.lgb_vs_xgb                      # fit the LightGBM arms, then print and write the summary
    ./run_ext.sh sgrna.compare.lgb_vs_xgb --parts summary      # re-make the summary from the fold file alone
    ./run_ext.sh sgrna.compare.lgb_vs_xgb --selector lightgbm  # the same arms on columns a LightGBM ranker chose
    ./run_ext.sh sgrna.compare.lgb_vs_xgb --members lgb045x    # the even-budget LightGBM winner on the same 15 folds
    ./run_ext.sh sgrna.compare.lgb_vs_xgb --confirm lgb045x,d099x   # the same pair on the held-out CONFIRM genes

Flags:
    --members NAMES   comma-separated finalist names to fit (default `lgb011,lgb018`, the two LightGBM finalists of
                      `mix_finalists.csv`); any name `vs_crisprhal.member_specs` resolves works, so `d099x` refits the
                      shipped model and `champion` the frozen one
    --seeds S         comma-separated fold seeds (default 41,42,43: the standard protocol)
    --parts PART      `folds` fits the missing (model, seed, fold) cells and then summarises; `summary` only summarises
                      what the fold file already holds (default `folds`)
    --confirm NAMES   comma-separated names to score on the held-out CONFIRM genes instead of on the folds: each is
                      trained on every DEV row, once per seed, and the arms are compared with the gene-block bootstrap
                      of `tuning.tune_ecoli._boot_rho`. This is the only comparison no search ever saw, so it is a
                      single pre-specified use of those genes -- it selects nothing, and it leaves `mix_finalists.csv`
                      and the blend table alone. Predictions are cached under the names `tuning.mix_ecoli.finalize`
                      uses, so a name it already finalised (`d099x`) costs no fitting
    --selector KIND   the throw-away ranker that picks the 900-column prefilter every member then cuts its own budget
                      from: `xgboost` (default, `config.SELECTOR`, what every stored arm used) or `lightgbm`. The point
                      of `lightgbm` is the fairness control: with the default, a LightGBM arm is scored on columns an
                      XGBoost ranker chose, so its loss could be the ranker's bias rather than the library's. Arms fitted
                      this way are labelled `... [lgb-ranked]` and share the fold file with the others.

Reads:   the curated base and family A block (`harness.curated`), the cohort and its folds (`harness.curated.standard_folds`), the
         configurations through `compare.vs_crisprhal.member_specs` (results/tune_configs.json, mix_finalists.csv,
         mix_configs_*.json, mix_*_stage2.csv, tune_stage2.csv), and for the pairing
         results/gene_grouped_facer_3seeds.csv and results/crisprhal_gene_grouped_3seeds.csv. `--confirm` also reads the
         DEV / CONFIRM gene split and the column rankings of `tuning.tune_ecoli` (rank_devall_s{seed}.npy).
Writes:  results/lgb_vs_xgb_folds.csv (model, seed, fold, n_test, spearman, fit_seconds) -- resumes, one row per cell; and
         results/lgb_vs_xgb.csv (model, mean, sd, n_folds, then against crisprHAL 2 and against FACER tuned: lead_mean,
         lead_sd, folds_ahead, paired_t_p). `--confirm` writes results/lgb_vs_xgb_confirm.csv (arm, rho, rho_lo, rho_hi,
         and against the first name given: d_vs_first, d_lo, d_hi) and caches
         data/interim/post_freeze/tune/mixconf_{name}_k{k}_s{seed}.npy.

Provides: `fit_folds(members, seeds, selector)` fills the fold file; `summary()` builds the paired table;
          `confirm(members, seeds, B)` scores names on the CONFIRM genes; `main(argv=None)`.
"""
from __future__ import annotations

import argparse
import time

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, ttest_rel

from ..common import OUT

FOLDS_OUT = OUT / "lgb_vs_xgb_folds.csv"
SUMMARY_OUT = OUT / "lgb_vs_xgb.csv"
MEMBERS = ("lgb011", "lgb018")
SEEDS = (41, 42, 43)
LABEL = {"lgb011": "LightGBM tuned (lgb011)", "lgb018": "LightGBM tuned (lgb018)",
         "d099x": "FACER tuned (refit)", "champion": "FACER default (refit)"}
CONFIRM_OUT = OUT / "lgb_vs_xgb_confirm.csv"


def fit_folds(members=MEMBERS, seeds=SEEDS, selector=None) -> pd.DataFrame:
    from ..harness.curated import standard_folds
    from .vs_crisprhal import member_specs, train_predict

    def lab(n):
        return LABEL.get(n, n) + (" [lgb-ranked]" if selector == "lightgbm" else "")

    rows = pd.read_csv(FOLDS_OUT).to_dict("records") if FOLDS_OUT.exists() else []
    done = {(r["model"], int(r["seed"]), int(r["fold"])) for r in rows}
    want = [m for m in members if any((lab(m), s, k) not in done for s in seeds for k in range(5))]
    if not want:
        print("  every cell is already in the fold file", flush=True)
        return pd.DataFrame(rows)
    _, y, X, folds = standard_folds(seeds)
    specs = member_specs(want)
    for s in seeds:
        for k in range(5):
            todo = [n for _, n, _, _ in specs if (lab(n), s, k) not in done]
            if not todo:
                continue
            va = folds[s] == k
            t0 = time.time()
            preds, secs = train_predict([sp for sp in specs if sp[1] in todo], X[~va], y[~va], X[va], s, selector)
            for n in todo:
                rows.append(dict(model=lab(n), seed=s, fold=k, n_test=int(va.sum()),
                                 spearman=float(spearmanr(y[va], preds[n]).statistic),
                                 fit_seconds=round(float(secs[n]), 1)))
                print(f"  seed {s} fold {k}  {lab(n)}: rho {rows[-1]['spearman']:.4f} "
                      f"({rows[-1]['fit_seconds']:.0f}s fit, {time.time() - t0:.0f}s with selection)", flush=True)
            pd.DataFrame(rows).to_csv(FOLDS_OUT, index=False)
    return pd.DataFrame(rows)


def confirm(members=("lgb045x", "d099x"), seeds=SEEDS, B=1000) -> pd.DataFrame:
    """Each name trained on every DEV row and scored on the held-out CONFIRM genes, paired by gene-block bootstrap.

    Nothing here is selected: every configuration was chosen on DEV folds alone, so this is one pre-specified
    comparison on genes no search ever touched. Differences are reported against the first name given.
    """
    import numpy as np

    from ..tuning import tune_ecoli as T
    from ..tuning.mix_ecoli import columns, fit_predict
    from .vs_crisprhal import member_specs

    co = T.Cohort()
    preds, order = {}, []
    for kind, name, k, cfg in member_specs(members):
        cfg = dict(cfg)
        if kind in ("xgb", "lgb", "cat"):
            cfg["n_estimators"] = k
        P = []
        for sd in seeds:
            f = T.DIR / f"mixconf_{name}_k{k}_s{sd}.npy"
            if f.exists():
                P.append(np.load(f))
                continue
            top = np.load(T.DIR / f"rank_devall_s{sd}.npy")
            A, Bt = columns(cfg, top, co.X[co.dev], co.X[co.conf], kind)
            t0 = time.time()
            p = list(fit_predict(kind, cfg, A, co.y[co.dev], Bt, sd,
                                 (k,) if kind in ("xgb", "lgb", "cat") else None).values())[0]
            np.save(f, p)
            P.append(p)
            print(f"  fitted {name} k={k} seed {sd} ({time.time() - t0:.0f}s)", flush=True)
        lab = LABEL.get(name, name)
        preds[lab] = np.array(P)
        order.append(lab)
    point, bs = T._boot_rho(co.y[co.conf], co.g[co.conf], preds, B=B)
    ref = order[0]
    rows = []
    for a in order:
        d = bs[a] - bs[ref]
        rows.append(dict(arm=a, rho=point[a], rho_lo=np.percentile(bs[a], 2.5), rho_hi=np.percentile(bs[a], 97.5),
                         d_vs_first=point[a] - point[ref], d_lo=np.percentile(d, 2.5), d_hi=np.percentile(d, 97.5)))
    out = pd.DataFrame(rows)
    out.to_csv(CONFIRM_OUT, index=False)
    print(f"\n  {len(co.conf) if co.conf.dtype == bool else co.conf.size} CONFIRM rows, "
          f"{len(set(co.g[co.conf]))} gene blocks, {len(seeds)} seeds, reference arm {ref!r}")
    print(out.round(4).to_string(index=False))
    print(f"\n  wrote {CONFIRM_OUT}")
    return out


def _paired(a: pd.Series, b: pd.Series) -> dict:
    """a against b on the folds both hold."""
    j = pd.concat([a.rename("a"), b.rename("b")], axis=1).dropna()
    d = j.a - j.b
    return dict(lead_mean=float(d.mean()), lead_sd=float(d.std(ddof=1)), folds_ahead=int((d > 0).sum()),
                n_paired=int(len(d)), paired_t_p=float(ttest_rel(j.a, j.b).pvalue))


def summary() -> pd.DataFrame:
    """Every arm on the 15 folds, paired against crisprHAL 2 and against the shipped FACER."""
    mine = pd.read_csv(FOLDS_OUT)
    facer = pd.read_csv(OUT / "gene_grouped_facer_3seeds.csv")
    hal = pd.read_csv(OUT / "crisprhal_gene_grouped_3seeds.csv")[["model", "seed", "fold", "spearman"]]
    all_ = pd.concat([mine[["model", "seed", "fold", "spearman"]], facer[["model", "seed", "fold", "spearman"]], hal])
    wide = all_.pivot_table(index=["seed", "fold"], columns="model", values="spearman")
    rows = []
    for m in wide.columns:
        r = dict(model=m, mean=float(wide[m].mean()), sd=float(wide[m].std(ddof=1)), n_folds=int(wide[m].notna().sum()))
        for against, col in (("crisprHAL 2", "crisprHAL 2"), ("FACER tuned", "FACER tuned")):
            if col in wide.columns and col != m:
                r.update({f"{k}_vs_{against.split()[0].lower()}": v for k, v in _paired(wide[m], wide[col]).items()})
        rows.append(r)
    out = pd.DataFrame(rows).sort_values("mean", ascending=False)
    out.to_csv(SUMMARY_OUT, index=False)
    cols = ["model", "mean", "sd", "n_folds", "lead_mean_vs_crisprhal", "folds_ahead_vs_crisprhal",
            "paired_t_p_vs_crisprhal", "lead_mean_vs_facer", "folds_ahead_vs_facer"]
    print()
    print(out[[c for c in cols if c in out.columns]].round(4).to_string(index=False))
    print(f"\n  wrote {SUMMARY_OUT}")
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0][:200])
    ap.add_argument("--members", default=",".join(MEMBERS), help="comma-separated finalist names (default lgb011,lgb018)")
    ap.add_argument("--seeds", default=",".join(str(s) for s in SEEDS), help="comma-separated fold seeds (default 41,42,43)")
    ap.add_argument("--parts", default="folds", choices=["folds", "summary"], help="folds (default) fits then summarises; summary only summarises")
    ap.add_argument("--selector", default=None, choices=["xgboost", "lightgbm"],
                    help="ranker for the 900-column prefilter: xgboost (default, config.SELECTOR) or lightgbm (the fairness control)")
    ap.add_argument("--confirm", default=None,
                    help="comma-separated names to score on the held-out CONFIRM genes instead of on the folds")
    a = ap.parse_args(argv)
    if a.confirm:
        confirm(tuple(m.strip() for m in a.confirm.split(",") if m.strip()),
                tuple(int(s) for s in a.seeds.split(",")))
        return 0
    if a.parts == "folds":
        fit_folds(tuple(m.strip() for m in a.members.split(",") if m.strip()),
                  tuple(int(s) for s in a.seeds.split(",")), a.selector)
    summary()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
