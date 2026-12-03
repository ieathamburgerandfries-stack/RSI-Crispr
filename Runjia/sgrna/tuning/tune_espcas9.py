"""Hyperparameter search on crisprHAL 2's eSpCas9 TRAINING rows only, then one scoring on their test file.

Why this exists. FACER's "tuned" configurations (d099x and the rest) were selected on 70% of the genes of the curated WT-SpCas9 cohort
(`tune_ecoli.py`). Those 33,567 guides are all in the eSpCas9 screen too (26,789 in crisprHAL's eSpCas9 training file, 6,778 in its test
file), so applying them to the eSpCas9 split is a transfer of settings, not tuning for that screen. This runs the same procedure inside
the eSpCas9 training file alone and scores the result once on their test file against their shipped weights.

Protocol (the stages are `tune_ecoli`'s own, unchanged; only the cohort differs):
  cohort   crisprHAL's eSpCas9 training rows (47,591; the test file's 11,898 guides are never read until `--final`)
  groups   100-kb genomic blocks (the eSpCas9 guides carry no gene label; `tune_ecoli --external` groups the same way), split 70/30 into
           DEV and CONFIRM with the same seed as the main search
  stage 1  40 random configurations from the same space (a stream of its own) plus the champion and depth-6 anchors, 5 grouped folds in DEV
  stage 2  the best 3 re-scored on a further partition of DEV
  confirm  champion, depth-6, the winner and the top-3 average trained on all of DEV, scored on the held-out CONFIRM blocks
  final    the winner and the top-3 average fitted on ALL the training rows (selector fitted there too), scored on their 11,898-guide test
           file; paired bootstrap against their shipped ESPCAS9.keras predictions (`vs_crisprhal.espcas9`)

    ./run_ext.sh sgrna.tuning.tune_espcas9 --stage 1 [--draws N]      # resumes; then --stage 2, --confirm, --final
Needs `preds_final_espcas9_crisprhal.csv` (run `vs_crisprhal --condition hal-espcas9` first) for `--final`.
Writes:  results/tune_esp_{configs.json,stage1.csv,stage2.csv,confirm.csv} and results/vs_crisprhal_espcas9_retuned.csv
"""
from __future__ import annotations

import argparse
import json

import numpy as np
import pandas as pd

from ..common import OUT
from . import tune_ecoli as T

PLAN = T.Plan(T.SPLIT_SEED, "tune_esp_configs.json", "tune_esp_stage1.csv", "tune_esp_stage2.csv", "tune_esp_confirm.csv",
              T.DIR / "esp", "e", 100_000, 40, 61, (62,), 3, 3, "esp winner ({})", True, "average of top {}")


class EspCohort:
    """crisprHAL 2's eSpCas9 training rows, shaped like `tune_ecoli.Cohort` (X, y, g, dev, conf, plan)."""

    def __init__(self):
        from ..compare.vs_crisprhal import CACHE, _split_frames
        self.plan = PLAN
        PLAN.cache.mkdir(parents=True, exist_ok=True)
        tr, te, _ = _split_frames()
        meta = json.loads((CACHE / "meta.json").read_text())
        protos = pd.Index(meta["protospacers"])
        i_tr, i_te = (np.unique(protos.get_indexer(d["protospacer"])) for d in (tr, te))
        assert i_tr.min() >= 0 and i_te.min() >= 0, "a protospacer of their files is missing from the feature cache"
        i_tr = np.setdiff1d(i_tr, np.intersect1d(i_tr, i_te))
        X = np.load(CACHE / "X.npy", mmap_mode="r")
        y = np.asarray(meta["y"], float)[i_tr]
        left = np.asarray(meta["left"], float)[i_tr]
        ok = np.isfinite(y) & np.isfinite(left)
        self.X = np.asarray(X[i_tr][ok], np.float32)
        self.y = y[ok]
        self.g = (left[ok] // 100_000).astype(int).astype(str).astype(object)
        blocks = np.array(sorted(set(self.g)))
        conf = T._confirm_genes(blocks, PLAN.split_seed)
        self.is_conf = np.array([b in conf for b in self.g])
        self.dev, self.conf = np.where(~self.is_conf)[0], np.where(self.is_conf)[0]
        assert not (set(self.g[self.dev]) & set(self.g[self.conf]))


def final(n_members: int = 3):
    """Fit on all of their training rows, score their test file, paired against their shipped weights."""
    from ..compare import vs_crisprhal as V
    cfgs = json.loads((OUT / PLAN.configs).read_text())
    sel = T.selected(PLAN)
    fin = [n for n in sel.index if n not in T.ANCHORS][:n_members]
    specs = [("xgb", n, int(sel.loc[n, "k"]), cfgs[n]) for n in fin]
    families = {f"tuned on eSpCas9 train ({fin[0]})": [fin[0]], f"average of top {len(fin)}": fin}
    rows = V.espcas9(families, specs)
    pd.DataFrame(rows).to_csv(OUT / "vs_crisprhal_espcas9_retuned.csv", index=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--stage", type=int, choices=(1, 2))
    ap.add_argument("--draws", type=int, default=None)
    ap.add_argument("--confirm", action="store_true")
    ap.add_argument("--final", action="store_true")
    a = ap.parse_args()
    if a.stage or a.confirm:
        co = EspCohort()
        print(f"eSpCas9 training cohort {co.X.shape}; DEV {len(co.dev):,} / CONFIRM {len(co.conf):,} guides "
              f"({len(set(co.g[co.dev]))} / {len(set(co.g[co.conf]))} blocks)", flush=True)
        if a.stage == 1:
            T.stage1(co, a.draws)
        elif a.stage == 2:
            T.stage2(co)
        if a.confirm:
            pd.set_option("display.width", 220)
            print(T.confirm(co).round(4).to_string(index=False))
    if a.final:
        final()


if __name__ == "__main__":
    main()
