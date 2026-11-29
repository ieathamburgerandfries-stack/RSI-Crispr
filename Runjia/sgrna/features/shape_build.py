"""Build the shape/3D blocks for the curated cohort, one file per (source, control, block).

    python -m sgrna.features.shape_build
Output: data/interim/post_freeze/shape/<source>_<control>_<block>.npy (+ .json names), rows in the order
of `harness.curated.load_base()`.

Report section: Appendix B4.

Run:
    ./run_ext.sh sgrna.features.shape_build              # builds the caches below that are not there yet (long: three sources, then two shuffle controls)

Flags: none. The bare command calls `build(("mc", "md", "xrc"), (None,))`, the real-sequence blocks `mean`, `vec` and `geom` of the three sources, then
  `build(("mc",), ("block", "arm"))`, the same three blocks of the `mc` source with the two shuffled-flank controls of `geom`. A source whose three files
  already exist is skipped (`force=False`); there is no flag to rebuild, call `build(..., force=True)`. `build` also accepts the sources `comp` and `dcomp`
  (letter and dinucleotide composition in the same windows, block `mean` only); the bare command does not build them. The module creates the cache folder when
  it is imported.

Reads:   data/interim/expanded_meta.json and expanded_X.npy (through `sgrna.harness.curated.load_base`, for the order of the guides);
         data/interim/curated_guide_index.csv (protospacer and flanks);
         external_data/dnashaper_tables/TableCompiler.cpp (through `geom` and `dnashape`)
Writes:  data/interim/post_freeze/shape/<source>_<control>_<block>.npy and .json (the array and its column names; `<control>` is `real` for none, `<block>` is
         mean, vec or geom)

Provides: `path(source, control, block)` returns the cache path without suffix; `build(sources, controls, force=False)` writes the caches;
  `load(source, control, block)` returns (array, column names). Imported by `sgrna.cohorts.shape_ablate` (its `load`).
"""
from __future__ import annotations

import json
import time

import numpy as np
import pandas as pd

from sgrna import config
from sgrna.harness.curated import load_base

from . import geom
from ..common import INTERIM

DIR = INTERIM / "shape"
DIR.mkdir(parents=True, exist_ok=True)


def path(source, control, block):
    return DIR / f"{source}_{control or 'real'}_{block}"


def build(sources=("mc", "md", "xrc"), controls=(None,), force=False):
    _, _, _, protos = load_base()
    idx = pd.read_csv(config.INTERIM / "curated_guide_index.csv").set_index(config.ID_COL)
    idx = idx.reindex(protos).reset_index()
    assert idx.upstream.notna().all()
    for src in sources:
        if src == "dcomp":
            for ctl in controls:
                if not force and path(src, ctl, "mean").with_suffix(".npy").exists():
                    continue
                arr, nm = geom.dinuc_composition(idx, control=ctl if ctl in ("block", "arm") else None)
                np.save(path(src, ctl, "mean").with_suffix(".npy"), arr)
                path(src, ctl, "mean").with_suffix(".json").write_text(json.dumps(nm))
                print(f"  dcomp {ctl or 'real'}: mean={arr.shape[1]}", flush=True)
            continue
        if src == "comp":
            for ctl in controls:
                if not force and path(src, ctl, "mean").with_suffix(".npy").exists():
                    continue
                arr, nm = geom.composition(idx, control=ctl if ctl in ("block", "arm") else None)
                np.save(path(src, ctl, "mean").with_suffix(".npy"), arr)
                path(src, ctl, "mean").with_suffix(".json").write_text(json.dumps(nm))
                print(f"  comp {ctl or 'real'}: mean={arr.shape[1]}", flush=True)
            continue
        for ctl in controls:
            if not force and all(path(src, ctl, b).with_suffix(".npy").exists()
                                 for b in ("mean", "vec", "geom")):
                continue
            t0 = time.time()
            r = geom.compute(idx, src, control=ctl)
            for blk, (arr, names) in r.items():
                np.save(path(src, ctl, blk).with_suffix(".npy"), arr)
                path(src, ctl, blk).with_suffix(".json").write_text(json.dumps(names))
            print(f"  {src} {ctl or 'real'}: {time.time() - t0:.0f}s "
                  + " ".join(f"{k}={v[0].shape[1]}" for k, v in r.items()), flush=True)


def load(source, control, block):
    p = path(source, control, block)
    return (np.load(p.with_suffix(".npy")), json.loads(p.with_suffix(".json").read_text()))


if __name__ == "__main__":
    build(("mc", "md", "xrc"), (None,))
    build(("mc",), ("block", "arm"))
