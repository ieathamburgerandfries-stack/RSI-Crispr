"""Every claim's stated model matches the model in the file it cites.

Why this exists
---------------
On 10 December 2026 a sentence in `PROGRESS_REPORT.md` said the interpretability, cost, size and transfer results were
*all* measured on the shipped XGBoost fit. Two of the files behind those words are LightGBM throughout. Every number in
the sentence was right, so `verify_numbers` passed; what was wrong was the **attribution**, and nothing checked
attributions. A correction written the same hour was wrong in the same way -- it generalised from two files to "the
transfer results are LightGBM throughout" without reading `transfer_retention.csv`, which backs the report's transfer
table and is XGBoost in all 180 rows. Two wrong claims in one hour, neither visible to any existing check.

What this checks
----------------
For every `` `name.csv` `` cited in a document, the libraries named in the citing *paragraph* are compared with the
libraries present in that file's model column:

* **contradiction** -- the paragraph names exactly one library and the file contains no row from it. This is the
  "measured on that fit" error.
* **silent non-default** -- the file contains exactly one library, it is not the shipped one (XGBoost), and the
  paragraph names no library at all. This is the error of omission that left the +6.28 pick-percentile figure of
  `headtohead.csv` reading as if it came from the shipped model.

A paragraph, not a line, because the documents hard-wrap and a model name often lands on the next line.

What is exempt, and why
-----------------------
* this file and `report_checks_R7.py`, which discuss the problem by example;
* text between `<!-- provenance:ignore:begin -->` and `<!-- provenance:ignore:end -->`, for a passage that deliberately
  contrasts one model's file with another's words.

    ./run_ext.sh sgrna.paper.provenance          # list every finding, exit 1 if any

Report section: the audit's own guard; `verify_numbers` calls `check()` so `./run_audit.sh` covers it.
Flags:   (none)
Reads:   PROGRESS_REPORT.md, PAPER_EDITS.md, CODE_MAP.md, results/RESULTS.md, results/INDEX.md; every results/*.csv a
         document cites
Writes:  (nothing)
"""
from __future__ import annotations

import pathlib
import re

import pandas as pd

HERE = pathlib.Path(__file__).resolve().parents[2]
RES = HERE / "results"
DOCS = ("PROGRESS_REPORT.md", "PAPER_EDITS.md", "CODE_MAP.md", "results/RESULTS.md", "results/INDEX.md")
# The documents that make claims. `CODE_MAP.md` and `results/INDEX.md` are inventories -- a row says which module writes
# a file and implies nothing about a model -- so the silent-non-default rule would only add noise there. A direct
# contradiction is still a defect in any document, so that rule applies to all of them.
CLAIM_DOCS = ("PROGRESS_REPORT.md", "PAPER_EDITS.md", "results/RESULTS.md")
MODEL_COLS = ("model", "arm", "library", "estimator", "member", "name", "kind", "cell")
SHIPPED = "xgboost"
WORDS = {"lightgbm": ("lightgbm", "light gbm", "lgbm"), "catboost": ("catboost", "cat boost"), "xgboost": ("xgboost", "facer", "champion", "d099x")}
IGNORE = re.compile(r"<!-- provenance:ignore:begin -->.*?<!-- provenance:ignore:end -->", re.S)


def libraries_in(path: pathlib.Path) -> set[str]:
    """Which of the three boosting libraries have rows in this file, by its model-ish columns."""
    try:
        d = pd.read_csv(path, nrows=5000)
    except Exception:
        return set()
    out: set[str] = set()
    for c in d.columns:
        if c.lower() not in MODEL_COLS:
            continue
        for v in d[c].astype(str).unique():
            vl = v.lower()
            if "lightgbm" in vl or "lgbm" in vl or re.fullmatch(r"lgb\d*x?", vl):
                out.add("lightgbm")
            if "catboost" in vl or re.fullmatch(r"cat\d*x?", vl):
                out.add("catboost")
            if "xgboost" in vl or re.fullmatch(r"d\d+x?|champion|facer.*", vl):
                out.add("xgboost")
    return out


def paragraphs(text: str):
    """(first line number, unit text) for each prose paragraph and each table row, with ignored spans blanked.

    A table row is its own unit. Markdown tables carry no blank line, so judging a whole table as one paragraph lets a
    row that names XGBoost taint every other row's citation -- which it did, on the first run of this check.
    """
    text = IGNORE.sub(lambda m: "\n" * m.group(0).count("\n"), text)
    out, start, buf = [], 1, []
    def flush():
        nonlocal buf
        if buf:
            out.append((start, " ".join(buf))); buf = []
    for i, line in enumerate(text.splitlines(), 1):
        if line.lstrip().startswith("|"):          # a table row stands alone
            flush()
            out.append((i, line))
        elif line.strip():
            if not buf:
                start = i
            buf.append(line)
        else:
            flush()
    flush()
    return out


def findings() -> list[str]:
    bad: list[str] = []
    for doc in DOCS:
        p = HERE / doc
        if not p.exists():
            continue
        for lineno, para in paragraphs(p.read_text()):
            named = {lib for lib, ws in WORDS.items() if any(w in para.lower() for w in ws)}
            for name in sorted(set(re.findall(r"`([A-Za-z0-9_]+\.csv)`", para))):
                f = RES / name
                if not f.exists():
                    continue
                libs = libraries_in(f)
                if not libs:
                    continue
                if len(named) == 1 and not (named & libs):
                    bad.append(f"{doc}:{lineno}: the paragraph names {sorted(named)[0]} but {name} has rows only from {sorted(libs)}")
                elif len(libs) == 1 and SHIPPED not in libs and not named and doc in CLAIM_DOCS:
                    bad.append(f"{doc}:{lineno}: {name} is {sorted(libs)[0]} only and the paragraph names no model, so it reads as the shipped fit")
    return bad


def check(chk=None) -> int:
    """Findings, printed; with `chk` (the audit's comparator) also pinned to zero."""
    bad = findings()
    for b in bad:
        print("  PROVENANCE " + b)
    print(f"provenance: {len(bad)} claim(s) whose stated model does not match the file cited")
    if chk is not None:
        chk("provenance: claims whose stated model does not match the file cited", float(len(bad)), 0, 0)
    return len(bad)


if __name__ == "__main__":
    import sys
    sys.exit(1 if check() else 0)
