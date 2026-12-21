"""Does each library's 200-draw search survive a change of organism and nuclease? All three do: tuned beats its own default by +0.0157, +0.0156 and +0.0352, every interval clear of zero.

The question behind it: the hyperparameters of `d099x` (shipped as FACER), `lgb045x` and `cat167x` were chosen by a 200-draw search on E. coli DEV genes, so a tuned arm could be
fitted to this screen rather than to the biology. A zero-shot transfer to a second organism is the cheapest test of that, and it is also the cheapest test of whether the three-way
near-tie between them (0.7236, 0.7237, 0.7244 over the standard folds) is a real ordering or noise: an ordering that survives a change of organism is an ordering.

Almost nothing here is new. `sgrna.compare.transfer.transfer_model` already fits on all of one screen and scores all of another, sequence-disjoint, reporting four arms;
`data/interim/transfer_TevSpCas9/` already holds the featurised C. rodentium matrix. The only gap was that the stored run used an untuned LightGBM. This module supplies the three
tuned configurations to that same function and changes nothing else:

  * `harness.evaluate._make` is patched to resolve the three tuned names through `compare.vs_crisprhal.member_specs`, and to defer to the shipped `_make` for every other
    name, which is what supplies the three unsearched arms: `xgboost` (`champion_params`, 400 trees at 0.05, depth 4), `lightgbm` and `catboost` are the same unsearched settings
    the report's +0.0162 search gain is measured over, so each tuned arm is paired against its own library rather than against another's.
    The constructors are `tuning.mix_ecoli`'s, not `cost/latency.py`'s: the latter passes the tree count, the learning rate and the depth, which is all a timing surrogate needs
    and would silently fit a *different* model here. `n_estimators=k` in place of the configuration's full count is exact, not an approximation, because boosting is sequential:
    the first k trees of an N-tree fit are the k-tree fit.
  * `transfer.TRANSFER_PATH` is pointed at this module's own output, so `results/transfer_model.csv` is untouched.

The control is the first arm run: untuned LightGBM must reproduce the stored +0.0719 family A gain (`family_a_by_organism.csv`, row 6). If it does not, the harness is being driven
wrongly and the rest means nothing; the module exits 1 and says so.

Caveat that cannot be measured away: C. rodentium's screen uses TevSpCas9, an I-TevI/SpCas9 fusion, so any drop is organism *and* nuclease. The bound on that confound is the
reverse direction already on record -- a model trained on C. rodentium TevSpCas9 gains +0.1489 on E. coli SpCas9, which is hard to explain if the Tev motif dominated its label.

Eighteen fits (six models x three seeds, four arms each), so this is not a `reproduce` case: it refits from scratch and cannot reproduce bytes. The rows it writes are what
`sgrna.compare.family_a_by_organism` reads to assemble rows 8 to 10 of its table.

Run (needs xgboost, lightgbm and catboost, so the project interpreter, not the audit's):
    ./run_ext.sh sgrna.compare.rodentium_tuned                     # the eighteen fits, then the summary; exit 1 if the control does not reproduce
    ./run_ext.sh sgrna.compare.rodentium_tuned --summarise-only    # re-print the summary from the stored rows, fitting nothing

Flags:
    --summarise-only   read results/rodentium_tuned_transfer.csv and print the summary; fail if it is absent

Reads:   data/interim/transfer_WT-SpCas9/ and data/interim/transfer_TevSpCas9/ (the featurised source and target matrices, built by `sgrna.compare.transfer --build`),
         external_data/C_rodentium/NC_013716.1.fasta (the target genome, for the sequence-disjointness check), results/tune_configs.json and results/mix_configs_{lgb,cat}.json
         (the three tuned configurations, through `vs_crisprhal.member_specs`)
Writes:  results/rodentium_tuned_transfer.csv (one row per model x seed x arm: 72 rows), via results/rodentium_tuned_transfer.partial.csv, which
         collects the rows as the fits finish and is moved onto the final name only once all of them are in, so a run that dies leaves the stored rows alone
"""
from __future__ import annotations

import argparse

import pandas as pd

from .. import config
from ..common import OUT
from ..compare import transfer as T
from ..compare.vs_crisprhal import member_specs
from ..harness import evaluate as ev

TUNED = ("d099x", "lgb045x", "cat167x")                 # the three arms of Table 11
UNTUNED = ("xgboost", "lightgbm", "catboost")           # each tuned arm's own library at its unsearched settings
LABEL = {"d099x": "XGBoost (tuned, shipped)", "lgb045x": "LightGBM (tuned)", "cat167x": "CatBoost (tuned)",
         "xgboost": "XGBoost (unsearched, the control for d099x)", "lightgbm": "LightGBM (unsearched, the control for lgb045x)",
         "catboost": "CatBoost (unsearched, the control for cat167x)"}
PAIRS = (("xgboost", "d099x"), ("lightgbm", "lgb045x"), ("catboost", "cat167x"))
SEEDS = (41, 42, 43)
STORED_LGB_GAIN = 0.0719                                # family_a_by_organism.csv, E. coli -> C. rodentium
C_RODENTIUM = config.EXTERNAL / "C_rodentium" / "NC_013716.1.fasta"
OUT_CSV = OUT / "rodentium_tuned_transfer.csv"
PARTIAL = OUT / "rodentium_tuned_transfer.partial.csv"   # written during the run; moved onto OUT_CSV only once every fit is in

_SHIPPED_MAKE = ev._make


def _make(name: str, seed: int):
    """The shipped `_make`, plus the three tuned names, built as `tuning.mix_ecoli` builds them."""
    if name not in TUNED:
        return _SHIPPED_MAKE(name, seed)
    kind, _, k, cfg = member_specs([name])[0]
    if kind == "xgb":
        import xgboost as xgb
        from ..tuning import tune_ecoli as Tu
        return xgb.XGBRegressor(**dict(Tu.xgb_params(dict(cfg, n_estimators=k), seed), n_jobs=-1)), False
    if kind == "lgb":
        import lightgbm as lgb
        return lgb.LGBMRegressor(
            n_estimators=k, learning_rate=cfg["learning_rate"], num_leaves=int(cfg["num_leaves"]),
            min_child_samples=int(cfg["min_child_samples"]), colsample_bytree=cfg["feature_fraction"],
            subsample=cfg["bagging_fraction"], subsample_freq=1, reg_lambda=cfg["lambda_l2"],
            reg_alpha=cfg["lambda_l1"], max_depth=int(cfg["max_depth"]), random_state=seed,
            n_jobs=-1, verbose=-1), False
    if kind == "cat":
        from catboost import CatBoostRegressor
        return CatBoostRegressor(
            iterations=k, learning_rate=cfg["learning_rate"], depth=int(cfg["depth"]),
            l2_leaf_reg=cfg["l2_leaf_reg"], rsm=cfg["rsm"], bootstrap_type="Bernoulli",
            subsample=cfg["subsample"], border_count=int(cfg["border_count"]), random_seed=seed,
            verbose=0, allow_writing_files=False), False
    raise SystemExit(f"{name}: unexpected library {kind!r}")


def _check_environment() -> None:
    """Fail with the cause, not a FileNotFoundError three frames down.

    `config.find_project_root` walks up from `Runjia/sgrna/`, which guesses this fork's layout wrong, so a bare
    `python -m` resolves `results/` to the fork rather than to Runjia and every read misses. `run_ext.sh` sets
    RSI09_ROOT, EXT_OUT and PYTHONPATH together; its own header explains why all three are needed.
    """
    if not (OUT / "tune_configs.json").exists():
        raise SystemExit(
            f"results/ resolved to {OUT}, which holds no tune_configs.json.\n"
            "Run this through run_ext.sh from Runjia/, which sets RSI09_ROOT, EXT_OUT and PYTHONPATH together:\n"
            "    ./run_ext.sh sgrna.compare.rodentium_tuned")


def _summarise() -> int:
    """Print the per-model table from the stored rows and check the control. Returns the exit status."""
    if not OUT_CSV.exists():
        raise SystemExit(f"{OUT_CSV} is not there: run without --summarise-only first")
    d = pd.read_csv(OUT_CSV)
    per_seed = d.pivot_table(index=["model", "seed"], columns="arm", values="spearman")
    gain = per_seed["base+a_flank"] - per_seed["base"]          # paired within a seed, then averaged
    piv = per_seed.groupby(level="model").mean()
    piv["gain from family A"] = gain.groupby(level="model").mean()
    piv["sd over the 3 seeds"] = gain.groupby(level="model").std(ddof=1)
    piv = piv.reindex([n for n in (*UNTUNED, *TUNED) if n in piv.index]).rename(index=LABEL)
    print("\n" + "=" * 86)
    print("E. coli SpCas9 -> C. rodentium TevSpCas9, zero shot, mean over 3 seeds")
    print("=" * 86)
    print(piv[["base", "base+a_flank", "gain from family A", "sd over the 3 seeds"]].round(4).to_string())

    # the question the run exists for: does each library's search survive a change of organism and nuclease?
    print("\ntuning carried over, per library (tuned minus that library's own default, paired by seed)")
    for default, tuned in PAIRS:
        if default not in per_seed.index.get_level_values("model") or tuned not in per_seed.index.get_level_values("model"):
            continue
        for arm in ("base", "base+a_flank"):
            dif = (per_seed.loc[tuned, arm] - per_seed.loc[default, arm]).to_numpy()
            print(f"  {tuned:8s} - {default:9s} on {arm:12s}: {dif.mean():+.4f}"
                  f"  (sd {dif.std(ddof=1):.4f} over {len(dif)} seeds, ahead in {int((dif > 0).sum())})")

    ctrl = float(piv.loc[LABEL["lightgbm"], "gain from family A"])
    ok = abs(ctrl - STORED_LGB_GAIN) < 0.005
    print(f"\ncontrol: untuned LightGBM gain {ctrl:+.4f} against the stored {STORED_LGB_GAIN:+.4f}"
          f"  -> {'reproduces' if ok else 'DOES NOT REPRODUCE, treat the rest as void'}")
    print(f"guides shared between the two screens: {d.guide_overlap.max() * d.n_test.iloc[0]:.0f} of {d.n_test.iloc[0]}")
    return 0 if ok else 1


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--summarise-only", action="store_true",
                    help="print the summary from the stored rows, fitting nothing")
    a = ap.parse_args(argv)
    _check_environment()
    if a.summarise_only:
        return _summarise()

    print("the configurations this run uses, for comparison with what the search recorded:")
    for n in TUNED:
        kind, _, k, cfg = member_specs([n])[0]
        shown = {key: cfg[key] for key in ("learning_rate", "max_depth", "depth", "num_leaves") if key in cfg}
        print(f"  {n:9s} {kind:4s} {k:5d} trees  {shown}")

    ev._make = _make                                     # resolve the tuned names
    T.TRANSFER_PATH = PARTIAL                            # leave results/transfer_model.csv alone
    PARTIAL.unlink(missing_ok=True)                      # this file is this module's own

    for name in (*UNTUNED, *TUNED):                      # the controls first: lightgbm's must reproduce +0.0719
        for seed in SEEDS:
            print(f"\n{LABEL[name]}, seed {seed}", flush=True)
            T.transfer_model("WT-SpCas9", "TevSpCas9", target_genome=str(C_RODENTIUM),
                             model=name, seed=seed, verbose=True)

    PARTIAL.replace(OUT_CSV)                             # only now: a run that dies leaves the stored rows untouched
    status = _summarise()
    print(f"\nwritten to {OUT_CSV}")
    return status


if __name__ == "__main__":
    raise SystemExit(main())
