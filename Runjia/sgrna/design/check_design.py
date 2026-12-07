"""Check the design tool against the stored feature matrices: it reads the same DNA, builds the same 6,517 columns and scores the same, and the restricted featuriser the shipped models use agrees with the full one column for column.

For 600 random curated guides, on either strand, the tool is given only the genome and the guide's coordinates. It must give back the protospacer, PAM and both 1,000 nt
flanks of the curated guide index, the stored base and flank columns, and the same prediction from them; and asking for the cut site of each guide must list that guide at
distance 0. Written to `results/design_check.csv`.

A fitted model keeps 300 or 450 of the 6,517 columns, and both featurisers can build those alone (`base_fast.column_plan`,
`flank_locus.column_plan`): a restriction worth 2 to 9 times in the design path. The saving is only safe if the restricted build is the
same build, so this also checks, for each shipped model, that its base and flank columns come out identical to the full block's, and that
every route to a score -- `predict_features` on the full block, `predict` from a context table, `predict_at_sites` from genome
coordinates -- returns the same numbers.

Of the columns a model keeps, those no tree splits on are not built either: `facer_default` has 20 of 300, `facer` none of 450. The
positive control for that is here too -- random values (sd 1,000) written into those slots must leave every one of the 600 scores exactly
where it was.

    python -m sgrna.design.check_design

Run:
    ./run_ext.sh sgrna.design.check_design          # the whole check; prints the table it writes

Flags: none. The command takes no arguments (`--help` prints the first line of this docstring; any other argument is an error). It compares 600 curated
    guides chosen with seed 0, loads the published model for the column comparison, and both shipped models for the restricted-featuriser checks.

Reads:   data/reference/NC_000913.2.fasta; data/interim/expanded_X.npy, expanded_meta.json, features/a_flank_curated.csv and curated_guide_index.csv (the stored
         columns and flanks); models/facer.json and .ubj, models/facer_default.json and .ubj, and models/resources/ (the shipped models and lookup tables)
Writes:  results/design_check.csv (item and value: how many of the 600 protospacers, PAMs and flanks match, how many columns compared, the largest difference in
         a column and in a prediction, how many guides are listed at distance 0 by their own cut site, the Spearman rho of the prediction against the measured
         score, and per shipped model the largest difference between the restricted and the full build of its base and flank columns and between the three
         routes to a score, how many of its columns no tree splits on, and the largest change in a score from random values in those slots)
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from .. import config
from ..common import OUT
from . import design_guide as D


def _restricted_checks(ctx, genome, sub) -> list:
    """Per shipped model: the restricted build against the full one, the three routes to a score against each other, and the positive
    control for dropping the columns no tree splits on -- random values in those slots must leave every score where it was."""
    from ..build import flank_locus as FL

    codes = FL.genome_codes(genome)
    left0 = sub["left"].to_numpy(np.int64) - 1
    sign = np.where(sub["strand"].to_numpy() == "+", 1, -1)
    rows = []
    for which in ("default", "facer"):
        f = D.Facer(which)
        lab = "facer" if which == "facer" else f"facer_{which}"            # the published model's file has no suffix, so neither does its row
        full = f.features(ctx)
        used = f.features_used(ctx)
        ref = np.array(full[:, f.index], dtype=np.float32)
        r, c = np.where(np.isnan(ref))
        ref[r, c] = f.median[c]
        # the comparison is over the columns that are built: `f.dead` is not, because no tree reads it (the next check is what licenses that)
        d_used = float(np.max(np.abs(ref[:, f.live] - used[:, f.live])))
        at = f.features_at_sites(codes, left0, sign)
        d_sites = float(np.max(np.abs(ref[:, f.live] - at[:, f.live])))
        p_full, p_ctx, p_sites = f.predict_features(full), f.predict(ctx), f.predict_at_sites(codes, left0, sign)
        noise = used.copy()
        noise[:, f.dead] = np.random.default_rng(0).normal(0, 1e3, (len(noise), len(f.dead))).astype(np.float32)
        rows += [(f"{lab}: columns kept of 6,517", len(f.index)),
                 (f"{lab}: of those, columns no tree splits on", len(f.dead)),
                 (f"{lab}: largest difference, restricted build from a context table", d_used),
                 (f"{lab}: largest difference, restricted build from genome coordinates", d_sites),
                 (f"{lab}: largest difference between the three routes to a score",
                  float(max(np.max(np.abs(p_full - p_ctx)), np.max(np.abs(p_full - p_sites))))),
                 (f"{lab}: largest change in a score from random values in the unsplit columns",
                  float(np.max(np.abs(f.model.predict(noise) - p_ctx))))]
    return rows


def main() -> int:
    argparse.ArgumentParser(description=__doc__.splitlines()[0]).parse_args()       # no flags: `--help` prints the first line of the header, any argument is an error, and the run is not started by accident
    from ..build.build_features import load_curated_index
    from ..harness.curated import load_base, load_block

    _, g = D.read_fasta(config.GENOME_FASTA)
    X, y, names, protos = load_base()
    A, an = load_block("a_flank", protos)
    idx = load_curated_index(verbose=False).set_index(config.ID_COL).reindex(protos)
    pick = np.sort(np.random.default_rng(0).choice(len(protos), 600, replace=False))
    sub = idx.iloc[pick]
    ctx = pd.DataFrame([D.site_context(g, int(l) - 1, s) for l, s in zip(sub["left"], sub["strand"])])
    same = {k: int((ctx[k].to_numpy() == sub[k].astype(str).to_numpy()).sum()) for k in ("protospacer", "pam", "upstream", "downstream")}
    sl = D.Facer("facer")
    F = sl.features(ctx)
    S = np.hstack([X[pick], A[pick]])
    nan_same = bool((np.isnan(F) == np.isnan(S)).all())
    diff = float(np.nanmax(np.abs(F - S)))
    p_new, p_old = sl.predict_features(F), sl.predict_features(S)
    # the cut site of each guide lists that guide, at distance 0
    found = 0
    for l, s in zip(sub["left"], sub["strand"]):
        s0 = int(l) - 1
        cands = D.find_candidates(g, D.cut_after(s0, s), 0)
        found += any(c["s"] == s0 and c["strand"] == s and c["distance"] == 0 for c in cands)
    rho = float(spearmanr(p_new, y[pick]).statistic)
    rows = [("guides checked", len(pick)), ("guides on the minus strand", int((sub["strand"] == "-").sum())),
            ("protospacer read from the genome equals the index", same["protospacer"]), ("PAM equals the index", same["pam"]),
            ("upstream flank equals the index", same["upstream"]), ("downstream flank equals the index", same["downstream"]),
            ("columns compared", F.shape[1]), ("missing-value pattern equal", float(nan_same)), ("maximum absolute difference in a column", diff),
            ("maximum absolute difference in the prediction", float(np.abs(p_new - p_old).max())),
            ("guides listed at distance 0 by their own cut site", found),
            ("Spearman rho of the prediction against the measured score (these guides were in training)", rho)]
    rows += _restricted_checks(ctx, g, sub)
    out = pd.DataFrame(rows, columns=["item", "value"])
    out.to_csv(OUT / "design_check.csv", index=False)
    print(out.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
