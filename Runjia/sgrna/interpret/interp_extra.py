"""Three interpretability probes on one fixed model: sensitivity-n of SHAP, SHAP interaction values, and counterfactual flank edits.

All three use the production recipe -- base + family A on the curated cohort,
gain-ranked top-300 columns, the champion XGBoost -- fitted once on four of the
five whole-gene folds of the paper's design (seed 41; guides outside genes grouped
by 100 kb block) and probed on the guides of the fifth, whose genes the model
has never seen. None refits the model.

  --sens    Sensitivity-n (Ancona et al. 2018). For random subsets S of n columns,
            does the sum of attributions over S equal what the prediction loses
            when S is replaced by background values? This is the faithfulness
            check that needs no refit, which is what the drop-and-refit probe
            could not give on a redundant matrix. Run at column level and at
            block level, because Finding 5 says blocks are the only unit at
            which attributions are stable. Controls: SHAP columns permuted, and a
            ridge surrogate's attributions.
  --inter   SHAP interaction values on the same model: how much of what the model
            predicts is a sum of single-column effects, and which blocks interact.
  --cf      Counterfactual flank edits: change the DNA >20 nt from the cut
            (raise or lower GC, shuffle the order, swap bases without changing GC),
            recompute family A and ask what the model's prediction does. The
            edits that preserve composition are the controls.

    python -m sgrna.interpret.interp_extra --sens --inter --cf

Each probe refits the model and then reads only its held-out fold, so `--sens --inter --cf` fits it three times. With none of the three flags the command does
nothing. `paper_groups` (the gene of a guide, else its 100-kb block, as the fold groups of `harness.folds`) is imported by `design/design_benchmark`, and `_edit`
(one flank edit) by `interpret/vs_crisprhal_interpret`.

Run:
    ./run_ext.sh sgrna.interpret.interp_extra --sens --inter --cf        # any one, two or all three

Flags:
    --sens    sensitivity-n of SHAP. On 100 held-out guides with 50 training guides as background, the correlation (Pearson, across subsets, averaged over guides,
              with a standard error) between the summed attributions of a random subset of columns and the fall in prediction when that subset is replaced by
              background values. Column subsets of 1, 3, 10, 30 and 100 columns (60 subsets each) and block subsets of 1, 2, 3, 4 and 6 of the blocks of
              `importance.block_of` (40 each), for three attributions: TreeSHAP, a ridge surrogate, and the SHAP values with the columns permuted within each guide
              (the control). Writes results/interp_sensitivity_n.csv (unit, n, attribution, pearson, se, subsets, rows).
    --inter   SHAP interaction values on 400 held-out guides: the variance of the prediction that is main effects and the variance that is interactions, the share of
              absolute mass off the diagonal, the block-by-block mean |interaction| matrix and the 15 column pairs with the largest mean |interaction|. Writes
              results/interp_interactions.csv (one row: rows, columns, var_total, var_main, var_interaction, share_variance_interaction, share_variance_main,
              share_abs_mass_offdiagonal, corr_main_vs_total), results/interp_interaction_blocks.csv (the matrix) and results/interp_interaction_pairs.csv (col_i,
              col_j, mean_abs_interaction).
    --cf      counterfactual flank edits on up to 1,500 held-out guides: the DNA more than 20 nt from the protospacer is edited, family A is rebuilt by
              `features.a_flank.build`, and the change in the model's prediction is reported with a bootstrap 95% interval (2,000 resamples). The seven edits are GC
              +5 and +10 points on both flanks, GC -5 and -10 points, the order of the far flank shuffled with its composition kept, and 5% and 20% of the far bases
              swapped within A/T and within G/C (GC kept). Prints how far the rebuilt unedited prediction is from the stored one. Writes
              results/interp_counterfactual.csv (edit, mean_change, ci_lo, ci_hi, sd_across_guides, guides, label_sd).

Reads:   data/interim/expanded_X.npy and expanded_meta.json, data/interim/features/a_flank_curated.csv, data/interim/curated_guide_index.csv (genes, and for `--cf`
         the flank sequences), data/interim/qct_lookup_tables.json (the k-mer tables of `features.a_flank.build`, `--cf`)
Writes:  results/interp_sensitivity_n.csv, results/interp_interactions.csv, results/interp_interaction_blocks.csv, results/interp_interaction_pairs.csv,
         results/interp_counterfactual.csv. These go to `config.RESULTS`, the `results/` folder of the project root (`RSI09_ROOT`), not to the `EXT_OUT` folder that
         most modules use.
"""

from __future__ import annotations

import argparse
import zlib

import numpy as np
import pandas as pd

from .. import config

SEED = 41


def paper_groups(protos):
    """The paper's fold groups: the gene a guide lies in, else its 100 kb block (as in `harness.folds`)."""
    from ..build.build_features import load_curated_index

    idx = load_curated_index(verbose=False).set_index(config.ID_COL)
    gene = idx["gene_name"].reindex(protos)
    left = idx["left"].reindex(protos).to_numpy(float)
    return np.array([g if isinstance(g, str) and g else f"ig{int(l // 100_000)}" for g, l in zip(gene, left)], dtype=object)


def _fit(verbose=True):
    """The production recipe on four whole-gene folds of five (the paper's design, seed 41); fold 0 is held out."""
    import xgboost as xgb

    from ..harness.curated import load_base, load_block
    from ..harness.run_ablation import _impute, champion_params, make_selector

    X, y, names, protos = load_base()
    A, an = load_block("a_flank", protos)
    X = np.hstack([X, A])
    names = list(names) + list(an)
    from ..harness.folds import fold_ids as _fold_ids

    fold = _fold_ids(paper_groups(protos), 5, SEED)
    tr, te = np.where(fold != 0)[0], np.where(fold == 0)[0]
    Xtr, Xte = _impute(X[tr], X[te])
    sel = make_selector(SEED)
    sel.fit(Xtr, y[tr])
    top = np.argsort(sel.feature_importances_)[::-1][:config.N_FEATURES]
    m = xgb.XGBRegressor(**champion_params(SEED))
    m.fit(Xtr[:, top], y[tr])
    from scipy.stats import spearmanr
    rho = spearmanr(m.predict(Xte[:, top]), y[te]).statistic
    if verbose:
        print(f"  fitted on {len(tr):,}, held-out rho {rho:.4f}", flush=True)
    med = np.nanmedian(X[tr], axis=0)
    return dict(m=m, top=top, names=names, Xtr=Xtr[:, top], Xte=Xte[:, top],
                y=y, tr=tr, te=te, protos=protos, med=med,
                cols=[names[i] for i in top], rho=float(rho), an=list(an),
                nbase=X.shape[1] - A.shape[1])


def prediction_lost(predict, X, bg, cols, fx):
    """f(x) - E_b f(x with the columns `cols` taken from background row b), for every row of `X`; `fx` = predict(X). Also used by `vs_crisprhal_interpret.sens_n`."""
    acc = np.zeros(len(X))
    for b in bg:
        Z = X.copy(); Z[:, cols] = b[cols]
        acc += predict(Z)
    return fx - acc / len(bg)


def row_correlations(a, d):
    """Pearson correlation across subsets for each row that varies in both `a` and `d` (rows x subsets). Also used by `vs_crisprhal_interpret.sens_n`."""
    return [np.corrcoef(a[i], d[i])[0, 1] for i in range(len(a)) if a[i].std() > 0 and d[i].std() > 0]


def sensitivity_n(n_rows=100, n_bg=50, verbose=True):
    import shap
    from sklearn.linear_model import Ridge

    from .importance import block_of

    f = _fit(verbose)
    m, Xtr, Xte = f["m"], f["Xtr"], f["Xte"]
    rng = np.random.default_rng(SEED)
    rows = rng.choice(len(Xte), n_rows, replace=False)
    bg = Xtr[rng.choice(len(Xtr), n_bg, replace=False)]
    X = Xte[rows]
    # path-dependent TreeSHAP, the variant the report's SHAP figures use; the
    # interventional variant refuses this XGBoost build ("categorical split").
    phi = np.asarray(shap.TreeExplainer(m).shap_values(X, check_additivity=False))
    sc = Xtr.std(0); sc[sc == 0] = 1
    rg = Ridge(alpha=10.0).fit((Xtr - Xtr.mean(0)) / sc, f["y"][f["tr"]])
    phi_ridge = rg.coef_ * (X - Xtr.mean(0)) / sc
    phi_perm = np.stack([row[rng.permutation(row.size)] for row in phi])

    blk = np.array([block_of(c) for c in f["cols"]])
    blocks = sorted(set(blk))
    fx = m.predict(X)

    def removed(cols):
        return prediction_lost(m.predict, X, bg, cols, fx)

    def corr(attr, dlt, idx):   # mean over rows of corr across subsets
        a = np.stack([attr[:, c].sum(1) for c in idx], 1)   # rows x subsets
        r = row_correlations(a, np.stack(dlt, 1))
        return float(np.mean(r)), float(np.std(r) / np.sqrt(len(r)))

    rows_out = []
    plans = [("column", n, [rng.choice(len(f["cols"]), n, replace=False)
                            for _ in range(60)]) for n in (1, 3, 10, 30, 100)]
    for k in (1, 2, 3, 4, 6):
        sub = []
        for _ in range(40):
            bs = rng.choice(len(blocks), k, replace=False)
            sub.append(np.where(np.isin(blk, [blocks[i] for i in bs]))[0])
        plans.append(("block", k, sub))
    for unit, n, idx in plans:
        dlt = [removed(c) for c in idx]
        for name, attr in (("SHAP", phi), ("ridge surrogate", phi_ridge),
                           ("SHAP, columns permuted", phi_perm)):
            r, se = corr(attr, dlt, idx)
            rows_out.append(dict(unit=unit, n=n, attribution=name,
                                 pearson=r, se=se, subsets=len(idx), rows=n_rows))
        if verbose:
            g = [r for r in rows_out if r["unit"] == unit and r["n"] == n]
            print("  " + f"{unit:6s} n={n:<3d} " + "  ".join(
                f"{r['attribution'][:12]} {r['pearson']:+.3f}" for r in g), flush=True)
    out = pd.DataFrame(rows_out)
    out.to_csv(config.RESULTS / "interp_sensitivity_n.csv", index=False)
    return out


def interactions(n_rows=400, verbose=True):
    import shap

    from .importance import block_of

    f = _fit(verbose)
    m, Xte = f["m"], f["Xte"]
    rng = np.random.default_rng(SEED)
    X = Xte[rng.choice(len(Xte), n_rows, replace=False)]
    ex = shap.TreeExplainer(m)
    Phi = np.asarray(ex.shap_interaction_values(X))          # rows x p x p
    main = np.einsum("rii->r", Phi)
    total = Phi.sum((1, 2))
    inter = total - main
    off = np.abs(Phi).sum(0); np.fill_diagonal(off, 0)
    allmass = np.abs(Phi).sum()
    diagmass = np.abs(np.einsum("rii->ri", Phi)).sum()
    blk = np.array([block_of(c) for c in f["cols"]])
    blocks = sorted(set(blk))
    B = np.zeros((len(blocks), len(blocks)))
    ix = {b: np.where(blk == b)[0] for b in blocks}
    for i, bi in enumerate(blocks):
        for j, bj in enumerate(blocks):
            B[i, j] = np.abs(Phi[:, ix[bi]][:, :, ix[bj]]).sum() / len(X)
    pd.DataFrame(B, index=blocks, columns=blocks).to_csv(
        config.RESULTS / "interp_interaction_blocks.csv")
    summ = dict(
        rows=len(X), columns=Phi.shape[1],
        var_total=float(total.var()), var_main=float(main.var()),
        var_interaction=float(inter.var()),
        share_variance_interaction=float(inter.var() / total.var()),
        share_variance_main=float(main.var() / total.var()),
        share_abs_mass_offdiagonal=float(1 - diagmass / allmass),
        corr_main_vs_total=float(np.corrcoef(main, total)[0, 1]),
    )
    pd.DataFrame([summ]).to_csv(config.RESULTS / "interp_interactions.csv", index=False)
    top = np.dstack(np.unravel_index(np.argsort(-off, axis=None)[:40], off.shape))[0]
    pairs = [(f["cols"][i], f["cols"][j], float(off[i, j] / len(X)))
             for i, j in top if i < j][:15]
    pd.DataFrame(pairs, columns=["col_i", "col_j", "mean_abs_interaction"]).to_csv(
        config.RESULTS / "interp_interaction_pairs.csv", index=False)
    if verbose:
        for k, v in summ.items():
            print(f"  {k}: {v:.4f}" if isinstance(v, float) else f"  {k}: {v}")
        off_b = B.copy(); np.fill_diagonal(off_b, 0)
        k = np.dstack(np.unravel_index(np.argsort(-off_b, axis=None)[:12],
                                       off_b.shape))[0]
        for i, j in k:
            if i < j:
                print(f"  {blocks[i]} x {blocks[j]}: {off_b[i, j]:.4f}")
    return summ


# ---- counterfactual flank edits -------------------------------------------

NEAR = 20      # nucleotides next to the cut left untouched


# The seven edits of the flank counterfactual: (name, kind, fraction of the far flank rewritten). The name seeds each edit's random stream.
# Also used by `vs_crisprhal_interpret.flank_edits_full`.
EDITS = (("GC +5 points, both flanks", "gc_up", 0.05),
         ("GC +10 points, both flanks", "gc_up", 0.10),
         ("GC -5 points, both flanks", "gc_down", 0.05),
         ("GC -10 points, both flanks", "gc_down", 0.10),
         ("order shuffled, composition kept", "shuffle", 0.0),
         ("5% of bases swapped, GC kept", "swap_same_gc", 0.05),
         ("20% of bases swapped, GC kept", "swap_same_gc", 0.20))


def _edit(seq: str, kind: str, rng, frac: float = 0.05, side: str = "up") -> str:
    """Edit everything except the NEAR nt adjacent to the protospacer."""
    if side == "up":
        far, near = seq[:-NEAR], seq[-NEAR:]
    else:
        near, far = seq[:NEAR], seq[NEAR:]
    s = list(far)
    n = len(s)
    k = int(round(frac * n))
    if kind in ("gc_up", "gc_down"):
        pool = [i for i, c in enumerate(s) if (c in "AT") == (kind == "gc_up")]
        for i in rng.choice(pool, min(k, len(pool)), replace=False):
            s[i] = rng.choice(list("GC")) if kind == "gc_up" else rng.choice(list("AT"))
    elif kind == "shuffle":
        rng.shuffle(s)
    elif kind == "swap_same_gc":                  # A<->T, G<->C: GC unchanged
        comp = {"A": "T", "T": "A", "G": "C", "C": "G"}
        for i in rng.choice(n, k, replace=False):
            s[i] = comp.get(s[i], s[i])
    far = "".join(s)
    return far + near if side == "up" else near + far


def counterfactual(n_guides=1500, verbose=True):
    from ..build.build_features import load_curated_index
    from ..features import a_flank

    f = _fit(verbose)
    m = f["m"]
    protos, te = f["protos"], f["te"]
    rng = np.random.default_rng(SEED)
    pick = rng.choice(te, min(n_guides, len(te)), replace=False)
    idx = load_curated_index(verbose=False).drop_duplicates("protospacer") \
        .set_index("protospacer").reindex(protos[pick]).reset_index()
    idx = idx.rename(columns={"index": "protospacer"})
    idx[config.ID_COL] = idx["protospacer"]
    idx["located"] = True

    an = f["an"]
    pos_in_top = {c: i for i, c in enumerate(f["cols"])}
    a_cols = [c for c in an if c in pos_in_top]

    def predict(index):
        blk = a_flank.build(index).set_index(config.ID_COL).reindex(index[config.ID_COL])
        # unedited base columns come from the stored matrix; family A from the rebuild
        Xfull = np.asarray(np.load(config.INTERIM / "expanded_X.npy", mmap_mode="r"),
                           dtype=np.float32)[pick]
        sel = [i for i in f["top"] if i < f["nbase"]]
        Xb = np.full((len(index), len(f["cols"])), np.nan, dtype=np.float32)
        for j, i in enumerate(f["top"]):
            if i < f["nbase"]:
                Xb[:, j] = Xfull[:, i]
        for c in a_cols:
            Xb[:, pos_in_top[c]] = blk[c].to_numpy(dtype=np.float32)
        med = np.where(np.isnan(f["med"][f["top"]]), 0.0, f["med"][f["top"]])
        r, c = np.where(np.isnan(Xb)); Xb[r, c] = med[c]
        return m.predict(Xb)

    p0 = predict(idx)
    rebuilt_ok = float(np.mean(np.abs(p0 - m.predict(f["Xte"][np.searchsorted(te, pick)]))))
    if verbose:
        print(f"  unedited rebuild vs stored matrix: mean |diff| {rebuilt_ok:.5f}",
              flush=True)

    rows = []
    for name, kind, frac in EDITS:
        seed = zlib.crc32(name.encode())
        r2 = np.random.default_rng(seed)
        e = idx.copy()
        e["upstream"] = [_edit(s, kind, r2, frac, "up") for s in idx["upstream"]]
        e["downstream"] = [_edit(s, kind, r2, frac, "down") for s in idx["downstream"]]
        d = predict(e) - p0
        bs = np.random.default_rng(1).choice(len(d), (2000, len(d)))
        means = d[bs].mean(1)
        rows.append(dict(edit=name, mean_change=float(d.mean()),
                         ci_lo=float(np.percentile(means, 2.5)),
                         ci_hi=float(np.percentile(means, 97.5)),
                         sd_across_guides=float(d.std()), guides=len(d),
                         label_sd=float(f["y"].std())))
        if verbose:
            print(f"  {name:36s} {d.mean():+.4f}  [{rows[-1]['ci_lo']:+.4f}, "
                  f"{rows[-1]['ci_hi']:+.4f}]  sd {d.std():.4f}", flush=True)
    out = pd.DataFrame(rows)
    out.to_csv(config.RESULTS / "interp_counterfactual.csv", index=False)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--sens", action="store_true")
    ap.add_argument("--inter", action="store_true")
    ap.add_argument("--cf", action="store_true")
    a = ap.parse_args(argv)
    if a.sens:
        sensitivity_n()
    if a.inter:
        interactions()
    if a.cf:
        counterfactual()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
