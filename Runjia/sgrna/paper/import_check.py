"""Every module in the package imports, and importing it writes nothing. A guard on a hazard that bit this project once.

Why this exists
---------------
Several modules here were written as scripts with their whole body at the top level. That is convenient to run and quietly
dangerous to import: `import sgrna.controls.equiv_check` refitted two models and **overwrote its own result file** with
timings measured on a loaded machine, and `import sgrna.paper.verify_numbers` ran the entire audit and then raised
`SystemExit` in the importing process. Both happened, on 20 November 2026, to a script that was only trying to check that
the package loads. The three offenders now keep their bodies in `main()`; this module is what stops the pattern coming back.

What it asserts
---------------
1. Every module under `sgrna/` imports without raising -- which is also the only check in this project that the code
   *loads*, as distinct from the audit's check that the numbers in the documents match their files.
2. The import sweep leaves **both** results trees byte-identical: every file under each is hashed before and after. This package
   writes to two folders on purpose, and a guard on one of them is a guard on part of the package. 56 modules write to `OUT`
   (`sgrna.common.OUT`: `EXT_OUT` when it is set, which `run_ext.sh` always sets, else the fork's `results/`); 20 write to
   `config.RESULTS`, the main project's `results/`, and say so in their own headers ("not the `EXT_OUT` folder that most modules
   use"); seven write to both. These count the modules that *write*: 70 import `OUT`, and 14 of those only read from it.
   Until 18 December this module hashed `config.RESULTS` alone, so it watched the tree that holds the minority and missed
   `equiv_check`'s own result file -- the overwrite-at-import that is the reason this module exists -- which goes to `OUT`.
   Pointing it at `OUT` alone, earlier the same day, only moved the blind spot onto the other 20 (`MAIN_RESULTS` is
   indeed read-only everywhere, but that is not the route those modules take: they use `config.RESULTS` directly). It now hashes
   both. `files_in_results` counts the fork's tree only, so the stored receipt stays reproducible from a clone; the main tree's
   file count is a property of the machine and is not recorded, only its changes are, tagged `(main results/)` in `changed`, and
   `main_results_watched` says whether it was a separate folder at all.
3. Three static scans of the source, with the standard library alone (`static_scan`): no name is read that is bound in no enclosing scope, in the module or in the builtins; no call of a function of the same module, or of one it
   imports from another module of the package, has arguments that do not fit the signature; no function or class is defined twice in a module. Importing a module cannot find these, because a name used only inside a function
   is looked up when the function runs: on 28 November 2026 two parts that had not run since a consolidation (`released` of the BoostMEC retraining, `--paper-folds` of the curated ablation) called a loader with the wrong number of
   arguments, and a merged module defined `paired` twice, the second hiding the first. None of them was found by the audit, which reads result files, or by the import sweep.
4. A fourth static scan checks documentation: the header of every module says how to use it (`static_scan`, key `undocumented`): each command-line option and positional argument that a module defines with `add_argument` is named in the module docstring, each
   environment variable it reads (`os.environ.get`, `os.getenv`, `os.environ[...]` read) is named there, and a module that can be run (it has an `if __name__ == "__main__"` guard) names its own `sgrna.<package>.<module>`
   so the run line is there. A flag added later without a line in the header fails the audit, so the flag lists written at the top of the files cannot drift from the code.

The sweep runs in a subprocess, because the whole point is that an unsafe module may call `SystemExit` or write a file, and
neither should be able to reach the caller. `EXCLUDE` names the modules that are legitimately not importable, with the
reason; anything else that fails is a defect.

    ./run_ext.sh sgrna.paper.import_check

Report section: Part 4.

5. A fifth static scan checks where a module says it writes (`static_scan`, key `mislabelled`), because this package writes to two results/ folders and the header is the only place that says which. Three things are checked, all of them
   exactly: a module that writes under `config.RESULTS` whose docstring never names the main tree at all; a literal file name it writes there that the docstring does not carry; and a module writing to *both* folders whose docstring
   does not say which folder an unmarked `results/` means (the form `controls/diagnose` uses: "Unmarked `results/` is `EXT_OUT` (the fork's Runjia/results)"). Write targets are read from the syntax, following a helper to the
   argument it writes, so `_append(df, path)` counts as a write to `path` -- without that, `harness/evaluate` reads as writing nothing to the main tree. What it does *not* check is which of a header's named files goes to which
   folder: that is prose, and three attempts to parse it disagreed -- nearest marker caught nothing, a window to the next file name raised one false positive, and treating a trailing phrase as closing the list before it raised 43,
   because the same phrase scopes one file in `diagnose` and a whole list in `representation` (section 136). The third check is the mitigation: a mixed writer has to state its default, which is what the one stale header lacked.
Run:
    ./run_ext.sh sgrna.paper.import_check            # the sweep, the three source scans, the documentation scan and the write-target scan; exit 1 if any of them finds something
    ./run_ext.sh sgrna.paper.import_check --quiet    # same, prints nothing

Flags:
    --quiet    print nothing; only the exit status (0 clean, 1 a module failed to import, either results/ tree changed, or a static scan found something)

Provides:
    static_scan(root=None)   the five source scans as {'undefined', 'bad_calls', 'duplicates', 'undocumented', 'mislabelled'}: lists of "file:line: what" strings
    run(verbose=True, write=True)   the whole check as a dict; `write=False` leaves the stored receipt alone (the audit calls it that way)
                                    keys: n_modules, n_skipped, fails, files_in_results (the fork's tree), files_changed_by_import, changed, main_results_watched, excluded, static
    EXCLUDE   modules that cannot be imported on purpose, with the reason (the audit checks that this table and the sweep agree)

Reads:   every `.py` under `sgrna/`; the hash of every file under this fork's `results/` (`OUT`) and under the main project's (`config.RESULTS`) before and after the sweep.
Writes:  `results/import_check.json` (the receipt of the last run; not with `write=False`).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

from sgrna import config

from ..common import OUT

OUTJSON = OUT / "import_check.json"

# Modules that cannot be imported, and why. It is a standalone script rather than library code.
EXCLUDE = {
    "sgrna.interpret.hal_readout": "reads sys.argv at the top level and needs the TensorFlow venv",
}

_SWEEP = r"""
import importlib, json, pkgutil, sys, traceback
import sgrna
exclude = set(json.loads(sys.argv[1]))
names, fails = [], []
for m in pkgutil.walk_packages(sgrna.__path__, "sgrna."):
    names.append(m.name)
for name in sorted(names):
    if name in exclude:
        continue
    try:
        importlib.import_module(name)
    except BaseException as e:                      # SystemExit is a BaseException, and one module used to raise it
        fails.append([name, f"{type(e).__name__}: {e}".splitlines()[0][:200]])
print("@@" + json.dumps(dict(n_modules=len(names), n_skipped=len(exclude), fails=fails)))
"""


def static_scan(root: Path | None = None) -> dict:
    """{'undefined': [...], 'bad_calls': [...], 'duplicates': [...], 'undocumented': [...], 'mislabelled': [...]} for every module under `sgrna/` (see the module docstring); each entry is a line of text naming file, line and the name."""
    import ast
    import builtins
    import re
    import symtable

    root = Path(root or Path(__file__).resolve().parents[1])
    builtin = set(dir(builtins)) | {"__file__", "__name__", "__doc__", "__package__", "__spec__", "__builtins__", "__class__"}
    files = {p: p.read_text() for p in sorted(root.rglob("*.py")) if "__pycache__" not in p.parts}
    trees = {p: ast.parse(src) for p, src in files.items()}

    def modname(p: Path) -> str:
        rel = ".".join(p.relative_to(root.parent).with_suffix("").parts)
        return rel[: -len(".__init__")] if rel.endswith(".__init__") else rel

    def signature(n):
        a = n.args
        return [x.arg for x in a.posonlyargs + a.args], len(a.defaults), [x.arg for x in a.kwonlyargs], a.vararg is not None, a.kwarg is not None

    sigs, names = {}, {}
    for p, t in trees.items():
        d = {}
        for n in t.body:
            if isinstance(n, ast.FunctionDef):
                d[n.name] = signature(n)
            elif isinstance(n, ast.ClassDef):
                init = next((m for m in n.body if isinstance(m, ast.FunctionDef) and m.name == "__init__"), None)
                if init:
                    pos, nd, kwo, va, kw = signature(init)
                    d[n.name] = (pos[1:], nd, kwo, va, kw)
        sigs[modname(p)] = d
        names[modname(p)] = p

    undefined, bad, dup = [], [], []
    for p, src in files.items():
        rel = p.relative_to(root.parent)
        # 1. names bound nowhere
        top = symtable.symtable(src, str(p), "exec")
        defined = {s.get_name() for s in top.get_symbols() if s.is_assigned() or s.is_imported() or s.is_namespace() or s.is_declared_global()}

        def walk(t):
            for s in t.get_symbols():
                if t.get_type() != "module" and s.is_referenced() and s.is_global() and not s.is_declared_global() and s.get_name() not in defined and s.get_name() not in builtin:
                    undefined.append(f"{rel}: {s.get_name()} read in {t.get_name()}")
            for c in t.get_children():
                walk(c)
        walk(top)
        # 3. functions and classes defined twice at the top of a module
        seen = {}
        for n in trees[p].body:
            if isinstance(n, (ast.FunctionDef, ast.ClassDef)):
                if n.name in seen:
                    dup.append(f"{rel}: {n.name} defined at lines {seen[n.name]} and {n.lineno}")
                seen[n.name] = n.lineno
        # 2. calls that do not fit the callee: same-module functions, and functions imported from another module of the package
        cur = modname(p)
        imported, aliased, sources = {}, {}, {}
        for n in trees[p].body:
            if isinstance(n, (ast.FunctionDef, ast.ClassDef)):
                sources.setdefault(n.name, set()).add((cur, n.name))
        for n in ast.walk(trees[p]):
            if isinstance(n, ast.ImportFrom):
                if n.level:
                    base = cur.split(".") if p.name == "__init__.py" else cur.split(".")[:-1]
                    base = base[: len(base) - (n.level - 1)]
                    tgt = ".".join(base + ([n.module] if n.module else []))
                else:
                    tgt = n.module or ""
                for a in n.names:
                    al = a.asname or a.name
                    sources.setdefault(al, set()).add((tgt, a.name))
                    if tgt in sigs and a.name in sigs[tgt]:
                        imported.setdefault(al, set()).add((tgt, a.name))
                    if f"{tgt}.{a.name}" in sigs:
                        aliased.setdefault(al, set()).add(f"{tgt}.{a.name}")
        for fn in ast.walk(trees[p]):
            if not isinstance(fn, ast.FunctionDef):
                continue
            local = {x.arg for x in ast.walk(fn.args) if isinstance(x, ast.arg)} | {y.id for y in ast.walk(fn) if isinstance(y, ast.Name) and isinstance(y.ctx, ast.Store)}
            for c in ast.walk(fn):
                if not isinstance(c, ast.Call):
                    continue
                targets = []
                if isinstance(c.func, ast.Name) and c.func.id not in local and len(sources.get(c.func.id, ())) == 1:        # a name bound in two places (two imports of `load_block`, say) is ambiguous: not judged
                    if c.func.id in sigs[cur] and c.func.id not in imported:
                        targets = [(cur, c.func.id)]
                    elif c.func.id in imported:
                        targets = list(imported[c.func.id])
                elif isinstance(c.func, ast.Attribute) and isinstance(c.func.value, ast.Name) and c.func.value.id in aliased and len(aliased[c.func.value.id]) == 1:
                    m = next(iter(aliased[c.func.value.id]))
                    if c.func.attr in sigs[m]:
                        targets = [(m, c.func.attr)]
                if not targets or any(isinstance(x, ast.Starred) for x in c.args) or any(k.arg is None for k in c.keywords):
                    continue
                (tm, tn), = targets
                pos, nd, kwo, va, kw = sigs[tm][tn]
                given, kws, why = len(c.args), [k.arg for k in c.keywords], []
                if given > len(pos) and not va:
                    why.append(f"{given} positional for {len(pos)}")
                why += [f"unknown keyword {k}" for k in kws if k not in pos and k not in kwo and not kw]
                missing = [r for i, r in enumerate(pos[: len(pos) - nd]) if i >= given and r not in kws]
                if missing:
                    why.append(f"missing {missing}")
                if why:
                    bad.append(f"{rel}:{c.lineno}: {tn}(...) of {tm}: {'; '.join(why)}")
    # 4. the header of each module documents its command line, its environment switches and how to run it
    undoc = []
    for p, t in trees.items():
        if p.name == "__init__.py":
            continue
        rel, doc = p.relative_to(root.parent), ast.get_docstring(t) or ""
        for c in ast.walk(t):
            if isinstance(c, ast.Call) and isinstance(c.func, ast.Attribute) and c.func.attr == "add_argument":
                for a in (x.value for x in c.args if isinstance(x, ast.Constant) and isinstance(x.value, str)):
                    if (a.startswith("-") and a not in doc) or (not a.startswith("-") and not re.search(rf"\b{re.escape(a)}\b", doc)):
                        undoc.append(f"{rel}:{c.lineno}: argument {a} is not named in the docstring")
            env = None
            if isinstance(c, ast.Call) and isinstance(c.func, ast.Attribute) and c.func.attr in ("get", "getenv") and c.args and isinstance(c.args[0], ast.Constant) and isinstance(c.args[0].value, str):
                v = c.func.value
                if (isinstance(v, ast.Attribute) and v.attr == "environ") or (isinstance(v, ast.Name) and v.id == "os" and c.func.attr == "getenv"):
                    env = c.args[0].value
            elif isinstance(c, ast.Subscript) and isinstance(c.ctx, ast.Load) and isinstance(c.value, ast.Attribute) and c.value.attr == "environ" and isinstance(c.slice, ast.Constant) and isinstance(c.slice.value, str):
                env = c.slice.value
            if env and env not in doc:
                undoc.append(f"{rel}:{c.lineno}: environment variable {env} is read and not named in the docstring")
        runnable = any(isinstance(n, ast.If) and isinstance(n.test, ast.Compare) and isinstance(n.test.left, ast.Name) and n.test.left.id == "__name__" for n in t.body)
        if runnable and modname(p) not in doc:
            undoc.append(f"{rel}: the module can be run but its docstring does not name {modname(p)}")
    # 5. the header of each module names the results/ folder its own writes go to
    MAIN_MARK = (r"config\.RESULTS", r"main project", r"project root", r"RSI09_ROOT", r"project's own `?results/?`?")
    FORK_MARK = (r"EXT_OUT", r"fork's")
    FILE_RE = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.<>{}*-]*\.(?:csv|json|npz|npy|png|keras)")
    DEFAULT_RE = re.compile(r"unmarked\s+`?results/?`?\s+is\s+`?EXT_OUT", re.I)
    ARG_WRITE = {"to_csv", "to_json", "savefig", "to_parquet", "to_pickle", "savez", "savez_compressed"}
    RECV_WRITE = {"write_text", "write_bytes"}

    def _targets(node):                                   # what each write call in `node` writes TO
        for c in ast.walk(node):
            if not isinstance(c, ast.Call):
                continue
            f = c.func
            if isinstance(f, ast.Attribute) and f.attr in ARG_WRITE and c.args:
                yield c.args[0]
            elif isinstance(f, ast.Attribute) and f.attr in RECV_WRITE:
                yield f.value
            elif isinstance(f, ast.Name) and f.id == "open" and len(c.args) > 1 and isinstance(c.args[1], ast.Constant) and "w" in str(c.args[1].value):
                yield c.args[0]

    sinks = {}                                            # helper -> positional arguments it writes to, so `_append(df, path)` counts as a write to `path`
    for t2 in trees.values():
        for fn in ast.walk(t2):
            if not isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            pos, idx = [a.arg for a in fn.args.args], set()
            for tgt in _targets(fn):
                idx |= {pos.index(n.id) for n in ast.walk(tgt) if isinstance(n, ast.Name) and n.id in pos}
            if idx:
                sinks.setdefault(fn.name, set()).update(idx)

    mislabelled = []
    for p2, t2 in trees.items():
        if p2.name == "__init__.py":
            continue
        rel, doc = p2.relative_to(root.parent), ast.get_docstring(t2) or ""
        main, fork = {"config.RESULTS"}, set()
        for c in ast.walk(t2):
            if isinstance(c, ast.ImportFrom):
                fork |= {a.asname or "OUT" for a in c.names if a.name == "OUT"}
        assigns = {a.targets[0].id: a.value for a in ast.walk(t2)
                   if isinstance(a, ast.Assign) and len(a.targets) == 1 and isinstance(a.targets[0], ast.Name)}
        for _ in range(3):                                # RESULTS = Path(config.RESULTS); OUT = RESULTS / "x.csv"
            for k, v in assigns.items():
                u = ast.unparse(v)
                if re.search(r"\b(config|cfg)\.RESULTS\b", u) or any(re.search(rf"(?<![\w.]){re.escape(n)}(?![\w])", u) for n in main if n != "config.RESULTS"):
                    main.add(k)
                if any(re.search(rf"(?<![\w.]){re.escape(n)}(?![\w])", u) for n in fork):
                    fork.add(k)

        def _tree(e, main=main, fork=fork):
            u = ast.unparse(e)
            if any(re.search(rf"(?<![\w.]){re.escape(x)}(?![\w])", u) for x in main):
                return "main"
            return "fork" if any(re.search(rf"(?<![\w.]){re.escape(x)}(?![\w])", u) for x in fork) else None

        def _name(e, assigns=assigns):
            for n in ast.walk(e):
                if isinstance(n, ast.Constant) and isinstance(n.value, str) and FILE_RE.search(n.value):
                    return n.value
            return _name(assigns[e.id]) if isinstance(e, ast.Name) and e.id in assigns else None

        tgts = list(_targets(t2))
        for c in ast.walk(t2):
            if isinstance(c, ast.Call):
                nm = c.func.attr if isinstance(c.func, ast.Attribute) else getattr(c.func, "id", "")
                tgts += [c.args[i] for i in sinks.get(nm, ()) if i < len(c.args)]
        written = {}
        for e in tgts:
            tr = _tree(e)
            if tr:
                written.setdefault(tr, set()).add(_name(e))
        if "main" in written:
            if not any(re.search(m, doc) for m in MAIN_MARK):
                mislabelled.append(f"{rel}: writes to the main project's results/ and the docstring never names it")
            for fn in sorted(x for x in written["main"] if x):
                stem = re.sub(r"\{[^}]*\}|<[^>]*>", "", fn).strip("_-. ")
                if stem and stem not in doc:
                    mislabelled.append(f"{rel}: writes {fn} to the main project's results/ and the docstring does not name it")
        if set(written) == {"main", "fork"} and not DEFAULT_RE.search(doc):
            mislabelled.append(f"{rel}: writes to both results/ folders and the docstring does not say which one an unmarked results/ means")

    return dict(undefined=undefined, bad_calls=bad, duplicates=dup, undocumented=undoc, mislabelled=mislabelled)


def _hash_tree(root: Path) -> dict[str, str]:
    out = {}
    for p in sorted(root.rglob("*")):
        if p.is_file():
            out[str(p.relative_to(root))] = hashlib.sha256(p.read_bytes()).hexdigest()
    return out


def run(verbose: bool = True, write: bool = True) -> dict:
    """Import every module in a fresh interpreter and report what failed and which result files changed. `write=False` leaves the stored receipt (`import_check.json`) alone, which is how the audit calls it."""
    results = OUT                                   # the fork's results/ (EXT_OUT): where 56 modules write
    main = Path(config.RESULTS)                     # the main project's results/: where 20 write on purpose, saying so in their headers
    watched = [results] + ([main] if main.exists() and main.resolve() != results.resolve() else [])
    before = [_hash_tree(d) for d in watched]
    proc = subprocess.run([sys.executable, "-c", _SWEEP, json.dumps(sorted(EXCLUDE))],
                          capture_output=True, text=True)
    after = [_hash_tree(d) for d in watched]
    line = next((l for l in proc.stdout.splitlines() if l.startswith("@@")), None)
    if line is None:
        raise RuntimeError(f"sweep produced no result\nstdout:\n{proc.stdout[-2000:]}\nstderr:\n{proc.stderr[-2000:]}")
    info = json.loads(line[2:])
    changed = []
    for d, b, a in zip(watched, before, after):
        tag = "" if d == results else "(main results/) "      # the fork's files are named bare, as they always were
        changed += [tag + k for k in sorted(set(b) ^ set(a))]
        changed += [tag + k for k in sorted(k for k in b.keys() & a.keys() if b[k] != a[k])]
    info.update(files_in_results=len(before[0]), files_changed_by_import=len(changed), changed=changed,
                main_results_watched=len(watched) > 1,
                excluded={k: v for k, v in EXCLUDE.items()}, static=static_scan())
    if write:
        OUTJSON.write_text(json.dumps(info, indent=1))
    if verbose:
        print(f"  {info['n_modules']} modules found, {info['n_skipped']} excluded by name, "
              f"{len(info['fails'])} failed to import")
        for n, e in info["fails"]:
            print(f"    FAIL {n}: {e}")
        second = f" and {len(before[1])} under the main project's" if info["main_results_watched"] else " (the main project's is the same folder here)"
        print(f"  {info['files_in_results']} files under this fork's results/{second}: "
              f"{info['files_changed_by_import']} changed by the sweep")
        for c in changed:
            print(f"    CHANGED {c}")
        for k, label in (("undefined", "name bound nowhere"), ("bad_calls", "call that does not fit"), ("duplicates", "defined twice"), ("undocumented", "flag, environment variable or run line missing from a header"), ("mislabelled", "header that does not name the results/ folder its writes go to")):
            print(f"  static scan: {len(info['static'][k])} {label}")
            for line in info["static"][k]:
                print(f"    {line}")
        if write:
            print(f"written -> {OUTJSON}")
    return info


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args(argv)
    info = run(not a.quiet)
    return 1 if info["fails"] or info["files_changed_by_import"] or any(info["static"].values()) else 0


if __name__ == "__main__":
    raise SystemExit(main())
