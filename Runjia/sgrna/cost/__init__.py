"""cost -- see CODE_MAP.md for what lives here.

`OUT` is the one definition of where this package writes. Three of the four modules each had their own copy of it and
`cost.py` had a fourth that was wrong: it used `config.RESULTS`, the project root's results/, so a run started through
`run_ext.sh` wrote its CSVs beside the main tree instead of this fork's, and the files had to be copied by hand. The
rule is the project's everywhere else: `EXT_OUT` when it is set (`run_ext.sh` always sets it), otherwise the results/
folder beside this package. Consolidated 18 December; see EXTENSION_LOG.md section 126 for what was *not* merged.

Section 127 said all four modules took it; three did. `latency.py` kept `common.OUT`, which is the same folder under
`run_ext.sh` and a different one without it -- `common.OUT` falls back to the main project's results/, this one to the
fork's -- so the fallback this file exists to fix was still reachable through it. Corrected 18 December (section 131).
"""
import os
from pathlib import Path

OUT = Path(os.environ.get("EXT_OUT") or Path(__file__).resolve().parents[2] / "results")
OUT.mkdir(parents=True, exist_ok=True)
