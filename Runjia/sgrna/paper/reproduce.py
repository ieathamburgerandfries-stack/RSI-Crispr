"""Do the modules still write the files the audit reads? Re-run each resumable module from its stored rows and fail if any tracked result changes.

The audit (`verify_numbers`) checks that the numbers in the documents equal the numbers in the result files. This is its counterpart for the *code*: that the module which wrote a result file still writes
that file, byte for byte, when run again. It is the check that proves a merge, a rename or a refactor changed no result, and before this module it was done by hand.

Each case in `CASES` is one command (a module and its arguments). It is run against a scratch copy of `results/` -- both of them, for a `project=True` case -- never against the tracked files, so a failing case cannot damage them. A case passes when
(1) it exits 0, (2) every file it is listed to write was actually rewritten (a command that quietly does nothing must not pass), and (3) no file the case wrote differs from the tracked one.

Point (3) compares the files the case actually wrote -- those whose modification time moved while it ran, new ones included -- and not the whole tree. Comparing every file made each case sensitive to anything else
rewriting `results/` meanwhile, because the scratch copy is taken when the case starts and compared when it ends: on 19 December the longest case (`human-shape-twin`, 89 s) failed twice that way, once on `INDEX.md`
and once on `RESULTS.md`, documents it cannot write, while another session was editing both. Nothing that matters is given up, because a module writing where it should not still moves a modification time. A file the case removes is
reported too, as `deleted`, the files this module itself clears for a `fresh` case excepted. One gap is left, and the narrowing did not make it: a file another session rewrites while the case writes it too is still read
as the case's doing. In the main project's results/ only the declared `writes_main` files are compared either way, deletions included, because a `project=True` case legitimately refits checkpoints into its copy and a
whole-tree sweep there would fail on the behaviour `project=True` exists to allow. A case whose output
is printed rather than written names the file the output must equal (`stdout`). Only cases that finish in minutes from stored rows and caches belong here; a module that times something, or refits a model from
scratch, cannot reproduce bytes and does not.

Two options for modules that resume from fold checkpoints (`results/folds_<tag>.csv`, which live in the main project's `results/`, outside the repository): `project=True` runs the case against a scratch copy of the
whole project root (data and external_data linked, `results/` copied), so a missing checkpoint could only ever refit into the copy, and it is also what makes `writes_main` possible, since a module that writes under
`config.RESULTS` needs somewhere harmless to write; `rtol=1e-9` compares the listed files as numbers instead of bytes, for results that
are re-summarised from stored folds and so agree to floating-point rounding (about 1e-14), not to the byte. `fresh=[...]` deletes the named files from the scratch copy first, for a module that resumes from its own result file and would otherwise do nothing. All three are named in the case, never assumed.

    ./run_audit.sh --reproduce                  # every case
    ./run_audit.sh --reproduce --only tune      # the cases whose name contains `tune`
    ./run_audit.sh --reproduce --list

To add a case: append a dict to `CASES` with the command, the result files it writes (relative to `results/`, written out in full), and run it; if it differs, it does not belong.

Report section: Part 4.

Run:
    ./run_ext.sh sgrna.paper.reproduce                     # every case in `CASES`, one line each: ok with its seconds, or FAIL with the reason; exit 1 if any failed
    ./run_ext.sh sgrna.paper.reproduce --only tune         # the cases whose name contains `tune`
    ./run_ext.sh sgrna.paper.reproduce --list              # print each case as `name  python -m <cmd>` and exit, running nothing
    ./run_audit.sh --reproduce [--only ...] [--list]       # the same through the audit's launcher

Flags:
    --only WORD [WORD ...]   run only the cases whose `name` contains at least one of these words (default: every case; no word means every case)
    --list                   print the selected cases and exit without running them
    environment variable EXT_OUT, RSI09_ROOT   not read from the caller: this module sets EXT_OUT to the scratch results folder of each case, and RSI09_ROOT to
                                               the scratch project root of a `project=True` case; the rest of the caller's environment is passed to the case

A case is a dict in `CASES` with these keys:
    name      str, the label printed and matched by `--only`
    cmd       list, a module name and its arguments, run as `python -m <module> <args>` from `Runjia/` in the interpreter that runs this module
    writes    list of file names relative to the fork's `results/` that the case must rewrite (checked by modification time, then compared with the tracked file)
    writes_main  the same, for file names relative to the *main project's* `results/` (`config.RESULTS`), for the 20 modules that write there. Needs `project=True`,
              and a case that asks for one without the other fails without being run, because it would write into the tracked tree. Only the named files are
              compared: the rest of that tree is not swept, because `project=True` cases legitimately refit fold checkpoints into their copy of it. Changed files
              are reported tagged `(main results/)`, as `import_check` tags them.
    stdout    file name relative to `results/` that the case's printed output must equal byte for byte (for a command that prints instead of writing)
    project   True: run against a scratch copy of the whole project root (`data/` and `external_data/` linked, `results/` copied), for modules that resume from
              fold checkpoints kept in the main project's `results/`
    rtol      float: compare the `writes` files as numbers within this relative tolerance instead of byte for byte (re-summarised results agree to about 1e-14)
    fresh     list of file names deleted from the scratch copy before the run, for a module that resumes from its own result file and would otherwise do nothing

Reads:   results/ (the tracked result files: copied into a scratch folder for each case, and the reference every rewritten file is compared with); for
         `project=True` cases, the project root's results/ is copied and its data/ and external_data/ are linked; whatever each case's module reads
Writes:  nothing under either tracked results/: each case writes into a temporary folder that is deleted afterwards, and the files named in its `writes` and
         `writes_main` are the ones that must come out identical

Provides: `CASES` is the list of cases above; `run_case(case)` returns (passed, one-line detail) for one case; `main(argv=None)` is the command above.
"""
from __future__ import annotations

import argparse
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from .. import common

RUNJIA = Path(common.OUT).parent            # the folder that holds sgrna/ and results/
RESULTS = RUNJIA / "results"


def _main_results() -> Path:
    from .. import config                    # imported late: `config` reads RSI09_ROOT, which this module rewrites per case
    return Path(config.RESULTS)


_MAIN_RESULTS = _main_results()             # the tracked main project's results/, the reference `writes_main` is compared with

CASES = [
    dict(name="tune-analysis", cmd=["sgrna.tuning.tune_ecoli", "--analyze"], stdout="tune_stage1_effects.txt"),
    dict(name="tune-confirm-split1", cmd=["sgrna.tuning.tune_ecoli", "--confirm"], writes=["tune_confirm.csv"]),
    dict(name="tune-confirm-split2", cmd=["sgrna.tuning.tune_ecoli", "--split", "2", "--confirm"], writes=["tune_split2_confirm.csv"]),
    dict(name="tune-confirm-base-cohort", cmd=["sgrna.tuning.tune_ecoli", "--cohort", "base", "--confirm"], writes=["tune_base_confirm.csv"]),
    dict(name="ablation-family-a-at-tuned", cmd=["sgrna.cohorts.tuned_ablation", "--design", "family_a", "--summarise-only"], writes=["family_a_at_tuned_summary.csv"]),
    dict(name="ablation-local-sequence", cmd=["sgrna.cohorts.tuned_ablation", "--design", "local_sequence", "--summarise-only"], writes=["local_sequence_bound_summary.csv"]),
    dict(name="family-a-by-organism", cmd=["sgrna.compare.family_a_by_organism"], writes=["family_a_by_organism.csv"]),
    dict(name="ablation-paper-folds", cmd=["sgrna.cohorts.curated_ablation", "--paper-folds", "--summary-only"], writes=["ablation_paper_folds_summary.csv"]),
    dict(name="human-protocols", cmd=["sgrna.compare.human_shape", "--protocols"], writes=["human_protocol_compare.csv"]),
    dict(name="flank-scale-asymmetric", cmd=["sgrna.interpret.flank_scale", "--parts", "asymmetric", "--summary-only"], writes=["flank_window_tune_summary.csv"]),
    dict(name="flank-scale-windows", cmd=["sgrna.interpret.flank_scale", "--summary-only"], writes=["flank_scale_summary.csv"]),
    dict(name="flank-scale-seed-count", cmd=["sgrna.interpret.flank_scale", "--parts", "seed-count", "--summary-only"], writes=["flank_seed_count_summary.csv"]),
    dict(name="human-additivity-twin", cmd=["sgrna.compare.human_baseline", "--parts", "twin-additivity", "--summarise-only"], writes=["human_additivity_twin_summary.csv", "human_additivity_twin_claim.csv"]),
    dict(name="design-check", cmd=["sgrna.design.check_design"], writes=["design_check.csv"]),
    dict(name="design-benchmark", cmd=["sgrna.design.design_benchmark"], writes=["design_benchmark.csv"]),
    dict(name="shape-paired", cmd=["sgrna.cohorts.shape_ablate", "--paired"], writes=["shape_ablation_paired.csv"]),
    dict(name="strand-families", cmd=["sgrna.compare.strand", "--parts", "families"], writes=["strand_families.csv", "strand_families_proxies.csv"], project=True, rtol=1e-9),
    dict(name="strand-families-within", cmd=["sgrna.compare.strand", "--parts", "families-within"], writes=["strand_families_within.csv"], project=True, rtol=1e-9),
    dict(name="strand-recoverable", cmd=["sgrna.compare.strand", "--parts", "recoverable"], writes=["strand_families_recoverable.csv"], project=True, rtol=1e-9),
    dict(name="eukaryote-diagonal", cmd=["sgrna.compare.eukaryote_rules", "--parts", "diagonal"], writes=["transfer_diagonal.csv"]),
    dict(name="ceiling", cmd=["sgrna.cohorts.ceiling", "--parts", "measured", "table"], writes=["curated_ceiling.json", "ceiling_parametric.csv"]),
    dict(name="curation", cmd=["sgrna.cohorts.curation", "--parts", "check", "variance", "label"], writes=["curation_check.csv", "curation_variance.csv", "label_orientation.csv"]),
    dict(name="curated-joint", cmd=["sgrna.cohorts.curated_ablation", "--joint"], writes=["curated_joint.csv"], project=True),
    dict(name="curated-ladder", cmd=["sgrna.cohorts.curated_ablation", "--ladder"], writes=["curated_ladder.csv"], project=True),
    dict(name="panel-saved-predictions", cmd=["sgrna.compare.panel", "--parts", "topk", "blend", "raw", "--no-train"], writes=["topk_panel.csv", "blend_with_hal.csv", "panel_espcas9.csv", "panel_wt.csv"]),
    dict(name="family-a-controls", cmd=["sgrna.controls.family_a_controls", "--parts", "rows", "windows", "shift", "chi"], writes=["why_inflation.csv", "window_robustness.csv", "shift_null.csv", "chi_sites.csv"], project=True, rtol=1e-9),
    dict(name="vs-crisprhal-paired", cmd=["sgrna.compare.vs_crisprhal", "--condition", "paired"], writes=["heldout_compare.csv"]),
    dict(name="vs-crisprhal-confirm", cmd=["sgrna.compare.vs_crisprhal", "--condition", "confirm"], writes=["clean_vs_hal.csv"]),
    dict(name="vs-crisprhal-gene-assemble", cmd=["sgrna.compare.vs_crisprhal", "--condition", "gene-assemble"], writes=["gene_grouped_vs_crisprhal.csv"], rtol=1e-9),
    dict(name="flank-signal", cmd=["sgrna.interpret.flank_signal", "--parts", "profile", "gate", "gc-corr", "asym-audit"],
         writes=["signal_corr.csv", "signal_decile.csv", "signal_slope.csv", "signal_target_gc.csv", "gate_test.csv", "gc_strata_corr_curated.csv", "asymmetry_strand_audit.csv"]),
    dict(name="flank-signal-ablations", cmd=["sgrna.interpret.flank_signal", "--parts", "gc-ablation", "asym-run"], writes=["gc_strata_ablation.csv", "asymmetry_expression.csv"], project=True, rtol=1e-9),
    dict(name="model-size-complexity", cmd=["sgrna.cost.model_size", "complexity"], writes=["complexity.json"]),
    dict(name="mechanism-local", cmd=["sgrna.interpret.mechanism", "--test", "distance", "bases", "human", "pairs"],
         writes=["mechanism_distance_profile.csv", "mechanism_position_base.csv", "mechanism_position_base_compare.csv", "mechanism_position_base_human.csv", "mechanism_pairs_blocks.csv", "mechanism_pairs_columns.csv"]),
    dict(name="mechanism-hypotheses", cmd=["sgrna.interpret.mechanism", "--test", "h1", "h2", "h3", "followups", "audit"],
         writes=["hypotheses_h1_contrasts.csv", "hypotheses_h1_strata.csv", "hypotheses_h2_curve.csv", "hypotheses_h2_thirds.csv", "hypotheses_h3_pam_density.csv", "hypotheses_h3_trimer_classes.csv",
                 "hypotheses_followup_absolute.csv", "hypotheses_followup_concentration.csv", "hypotheses_followup_curve20.csv", "hypotheses_followup_expression.csv", "hypotheses_followup_expression_partial.csv",
                 "hypotheses_followup_hinge.csv", "hypotheses_followup_replication.csv", "hypotheses_followup_top_genes.csv", "hypotheses_followup_within.csv", "hypotheses_audit_gate.csv", "hypotheses_audit_scale.csv"]),
    dict(name="base-enrichment", cmd=["sgrna.interpret.representation", "--base-enrichment"], writes=["base_enrichment.csv"]),
    dict(name="importance-attribution", cmd=["sgrna.interpret.importance", "--parts", "attribution"], writes=["attribution_shap.csv", "attribution_summary_shap.csv"]),
    dict(name="representation-portability", cmd=["sgrna.interpret.representation", "--portability", "--audit", "--run"], writes=["portability.csv", "portability_audit.csv"], project=True, rtol=1e-9),
    dict(name="representation-handnamed", cmd=["sgrna.interpret.representation", "--handnamed"], writes=["handnamed_split.csv"], project=True),
    dict(name="human-shape-twin", cmd=["sgrna.compare.human_shape", "--stage", "7", "--twin"], writes=["human_shape_ablation_twin.csv"], project=True, rtol=1e-9, fresh=["human_shape_ablation_twin.csv"]),
    dict(name="strand-flip", cmd=["sgrna.compare.strand", "--parts", "flip"], writes=["strand_flip.csv"], project=True),
    dict(name="vs-crisprhal-final-compare", cmd=["sgrna.compare.vs_crisprhal", "--condition", "final-compare"], writes=["final_eval_espcas9.csv"], project=True),
    dict(name="vs-crisprhal-transfer-report", cmd=["sgrna.compare.vs_crisprhal", "--condition", "transfer-report"], writes=["transfer_vs_crisprhal_nuclease.csv", "transfer_vs_crisprhal_kingdom.csv"]),
    dict(name="cui-final-exam-compare", cmd=["sgrna.compare.cui_screen", "--final-exam", "compare"], writes=["cui_final_exam.csv"], project=True),
    dict(name="cohort-groups", cmd=["sgrna.harness.cohort_groups"], writes_main=["cohort_groups.csv"], project=True),
    dict(name="crisprhal-width-assemble", cmd=["sgrna.compare.crisprhal_runs", "--run", "width", "--assemble"], writes=["crisprhal_wide_window_folds.csv", "crisprhal_wide_window_summary.csv"]),
    dict(name="diagnose-floors", cmd=["sgrna.controls.diagnose", "--what", "floors"], writes=["permutation_floors.csv"], project=True, rtol=1e-9),
    dict(name="diagnose-no-information", cmd=["sgrna.controls.diagnose", "--what", "no-information"], writes=["no_information.csv"], project=True),
    dict(name="boostmec-oracle", cmd=["sgrna.compare.boostmec", "oracle"], writes=["boostmec_oracle.csv"]),
    dict(name="boostmec-size", cmd=["sgrna.compare.boostmec", "size"], writes=["model_size.csv"]),
    dict(name="boostmec-compare", cmd=["sgrna.compare.boostmec", "compare"], writes=["boostmec_vs_facer_confirm.csv"]),
    dict(name="diagnose-redundancy-ceiling", cmd=["sgrna.controls.diagnose", "--what", "redundancy", "ceiling"], writes=["redundancy.csv", "ceiling.json"]),
    dict(name="genome-build-contexts", cmd=["sgrna.controls.genome_build", "--parts", "contexts"], writes=["genome_build_contexts.csv", "genome_build_family_a.csv"]),
    dict(name="genome-build-summary", cmd=["sgrna.controls.genome_build", "--parts", "cv", "--summarise-only"], writes=["genome_build_cv_summary.csv"], rtol=1e-9),
    # The library comparison had no case until 10 December, so the numbers in Table S10 and in designs A and B had no
    # byte-level gate. Both of these read stored rows and fit nothing, so they are cheap and exactly reproducible.
    dict(name="search-plateau", cmd=["sgrna.tuning.mix_ecoli", "--plateau"], writes=["search_plateau.csv"]),
    dict(name="lgb-vs-xgb-summary", cmd=["sgrna.compare.lgb_vs_xgb", "--parts", "summary"], writes=["lgb_vs_xgb.csv"]),
    # `cost_repeats` measures, so its tables cannot reproduce bytes and the command that adds a model to one had no gate at all.
    # What can be checked is the selection its configuration filter makes: this is the command the 13 December session was timed
    # under, and the case fails if those names no longer pick out those two configurations and nothing else (`cost_repeats.plan`).
    dict(name="cost-repeats-plan", cmd=["sgrna.cost.cost_repeats", "plan", "lgb045x", "cat167x"], stdout="cost_repeats_plan.txt"),
]


def _digest(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def _close_csv(a: Path, b: Path, rtol: float) -> bool:
    """Two CSVs with the same shape, columns and text, whose numbers agree within `rtol` (relative) and whose missing cells coincide."""
    import numpy as np
    import pandas as pd

    x, y = pd.read_csv(a), pd.read_csv(b)
    if x.shape != y.shape or list(x.columns) != list(y.columns):
        return False
    for c in x.columns:
        if x[c].dtype.kind in "fi" and y[c].dtype.kind in "fi":
            u, v = x[c].to_numpy(float), y[c].to_numpy(float)
            if (np.isnan(u) != np.isnan(v)).any():
                return False
            ok = ~np.isnan(u)
            if (np.abs(u - v)[ok] > rtol * np.maximum(np.abs(v[ok]), 1e-300)).any():
                return False
        elif not (x[c].astype(str) == y[c].astype(str)).all():
            return False
    return True


def _scratch_project(tmp: Path) -> Path:
    """A project root the case may write into: data and external_data linked, results copied."""
    from .. import config

    root = tmp / "project"
    root.mkdir()
    for d in ("data", "external_data"):
        (root / d).symlink_to(config.ROOT / d)
    shutil.copytree(config.ROOT / "results", root / "results", copy_function=shutil.copy2)
    return root


def _tree(root: Path) -> dict[str, Path]:
    return {str(p.relative_to(root)): p for p in sorted(root.rglob("*")) if p.is_file()}


def run_case(case: dict) -> tuple[bool, str]:
    """(passed, one-line detail) for one case, run against a scratch copy of `results/`."""
    if case.get("writes_main") and not case.get("project"):                     # without the scratch root the module would write into the tracked main results/
        return False, "writes_main needs project=True, or the case would write into the main project's tracked results/"
    with tempfile.TemporaryDirectory() as tmp:
        scratch = Path(tmp) / "results"
        shutil.copytree(RESULTS, scratch, copy_function=shutil.copy2)          # copy2 keeps mtimes, so "was it rewritten" is a comparison
        before = {k: p.stat().st_mtime_ns for k, p in _tree(scratch).items()}
        env = dict(os.environ, EXT_OUT=str(scratch))
        main_scratch, before_main = None, {}
        if case.get("project"):
            project_root = _scratch_project(Path(tmp))
            env["RSI09_ROOT"] = str(project_root)
            main_scratch = project_root / "results"
            before_main = {k: p.stat().st_mtime_ns for k, p in _tree(main_scratch).items()}
        for rel in case.get("fresh", []):              # a module that resumes from its own result file (skips the arms it holds) must start without it
            for base in (scratch, Path(env.get("RSI09_ROOT", tmp)) / "results"):
                (base / rel).unlink(missing_ok=True)
        t0 = time.perf_counter()
        proc = subprocess.run([sys.executable, "-m", *case["cmd"]], cwd=RUNJIA, env=env, capture_output=True, text=True)
        secs = time.perf_counter() - t0
        if proc.returncode != 0:
            return False, f"exit {proc.returncode} after {secs:.0f} s: {(proc.stderr.strip().splitlines() or ['no stderr'])[-1][:160]}"
        problems = []
        if "stdout" in case and proc.stdout.encode() != (RESULTS / case["stdout"]).read_bytes():
            problems.append(f"its output differs from {case['stdout']}")
        for rel in case.get("writes", []):
            f = scratch / rel
            if not f.exists() or f.stat().st_mtime_ns == before.get(rel):
                problems.append(f"{rel} was not rewritten")
        rtol = case.get("rtol")
        for rel in case.get("writes_main", []):                                 # the same two questions as `writes`, asked of the other tree
            f = main_scratch / rel
            if not f.exists() or f.stat().st_mtime_ns == before_main.get(rel):
                problems.append(f"{rel} was not rewritten under the main project's results/")
        changed = []
        for rel in case.get("writes_main", []):
            f, tracked = main_scratch / rel, _MAIN_RESULTS / rel
            if not f.exists() or not tracked.exists() or _digest(f) == _digest(tracked):
                continue
            if rtol and _close_csv(f, tracked, rtol):
                continue
            changed.append(f"(main results/) {rel}")
        after = _tree(scratch)
        gone = sorted(set(before) - set(after) - set(case.get("fresh", [])))     # `fresh` files this module deleted itself, before the run
        if gone:
            problems.append("deleted: " + ", ".join(gone[:5]) + (" ..." if len(gone) > 5 else ""))
        for rel, p in after.items():
            if p.stat().st_mtime_ns == before.get(rel):        # the case never wrote here, so a difference could only be the tracked tree moving under us
                continue
            tracked = RESULTS / rel
            if not tracked.exists() or _digest(p) == _digest(tracked):
                continue
            if rtol and rel in case.get("writes", []) and _close_csv(p, tracked, rtol):
                continue
            changed.append(rel)
        if changed:
            problems.append("differs from the tracked file: " + ", ".join(changed[:5]) + (" ..." if len(changed) > 5 else ""))
        return (not problems), (f"{secs:.0f} s" if not problems else "; ".join(problems))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--only", nargs="*", help="run the cases whose name contains one of these words")
    ap.add_argument("--list", action="store_true", help="list the cases and exit")
    a = ap.parse_args(argv)
    cases = [c for c in CASES if not a.only or any(w in c["name"] for w in a.only)]
    if a.list:
        for c in cases:
            print(f"{c['name']:30s} python -m {' '.join(c['cmd'])}")
        return 0
    failed = 0
    for c in cases:
        ok, detail = run_case(c)
        failed += not ok
        print(f"  {'ok  ' if ok else 'FAIL'} {c['name']:30s} {detail}", flush=True)
    print(f"\n{len(cases)} cases, {failed} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
