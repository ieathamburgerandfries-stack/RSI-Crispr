"""Output folders for the experiment modules, and the resolver for the main project's results that this repository does not track.

The experiment modules read the pipeline and write only under `results/` (this repository's tracked results, all in one folder) and
`data/interim/post_freeze/` (caches in the project's data folder, which is not in the repository; the name records when that work was done).
Run with:  RSI09_ROOT=<project root with data/>  PYTHONPATH=<fork>/Runjia

Run: none (a library; `./run_ext.sh <module>` sets the two variables above and EXT_OUT for the module you start).

Flags: none. One environment variable is read at import:
    environment variable EXT_OUT   the folder that `OUT` points to (default: `config.RESULTS`, the `results/` folder under the project root; `run_ext.sh` sets
        it to this fork's `Runjia/results`)

Library: no command line; imported by 64 modules: build.flank_locus, five of the seven cohorts modules (all but data_ablation and replicate_weight),
    cost.latency, design.check_design, check_family_a_table, design_benchmark and train_model, many modules of compare, controls and interpret,
    features.dnashape/geom/shape_build, tuning.mix_ecoli and tune_ecoli, and the paper modules (figures, paper numbers, report checks, verify_numbers, code_map,
    doc_refs, import_check, reproduce).

Provides:
    OUT           Path of the folder that experiment modules write their CSV results into (created at import)
    INTERIM       Path of `data/interim/post_freeze/`, the cache folder for work done after the freeze (created at import)
    MAIN_RESULTS  Path of the main project's results folder (the one that holds crisprHAL's stored predictions); found at import, not checked for existence
    EXTERNAL      Path of `external_data/` under the project root
    stored(pattern)   sorted list of files in MAIN_RESULTS that match the glob; raises FileNotFoundError, saying what is missing, if there are none

Reads:   nothing (existence checks in MAIN_RESULTS only)
Writes:  nothing but empty folders (OUT, `data/interim/post_freeze/`), created at import if absent
"""
from __future__ import annotations

import os
from pathlib import Path

from sgrna import config

# results of the extension work go into the fork, not the shared results folder
OUT = Path(os.environ.get("EXT_OUT", config.RESULTS))
OUT.mkdir(parents=True, exist_ok=True)
INTERIM = config.INTERIM / "post_freeze"
INTERIM.mkdir(parents=True, exist_ok=True)

def _main_results() -> Path:
    """The main project's results folder, which holds files the fork does not track (crisprHAL's stored predictions).

    Two layouts exist and the old code assumed only one. In the original checkout `config.ROOT` is a subfolder of the main
    project, so the folder is `ROOT.parent / "results"`; under `run_ext.sh`, `RSI09_ROOT` names the main project itself,
    so it is `ROOT / "results"`. Taking `ROOT.parent` unconditionally pointed at `Projects/results`, which does not exist,
    and made every module that reads those predictions fail with "No objects to concatenate".
    """
    for cand in (config.ROOT / "results", config.ROOT.parent / "results"):
        if (cand / "sample_complexity.csv").exists() or any(cand.glob("preds_crisprhal_*")):
            return cand
    return config.ROOT / "results"       # not found: do NOT raise here -- this runs at import, and a clone without the
                                         # untracked prediction files must still import every module. `stored()` raises.


def stored(pattern: str) -> list[Path]:
    """Files of the main project's results folder matching `pattern`, with a message that says what is missing."""
    files = sorted(MAIN_RESULTS.glob(pattern))
    if not files:
        raise FileNotFoundError(f"no file matching {pattern!r} in {MAIN_RESULTS}. These are crisprHAL 2's stored predictions "
                                f"and the main project's sample-complexity table; the fork does not track them. Point "
                                f"RSI09_ROOT at the main project (the folder that holds results/ and data/).")
    return files


MAIN_RESULTS = _main_results()
EXTERNAL = config.ROOT / "external_data"
