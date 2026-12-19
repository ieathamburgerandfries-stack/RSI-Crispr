# ============================================================================
# crisprHAL 2's SAMPLE-COMPLEXITY curve on THREE SEEDS (the project's standard protocol)  --  ONE Colab cell: paste the whole file and run it.
#
# Runtime: GPU (Runtime -> Change runtime type -> T4 GPU). Nothing to upload: everything is fetched from GitHub.
#   The control (seed 41, fold 1, five sizes) is about 20 minutes; each further seed is 25 fits, about 1.5 hours.
#   A free session is cut off at roughly 3.5 hours, so the JOBS list below is deliberately short of that: run it once as it
#   stands (control + seed 42, about 1.8 h), then change JOBS to SEED_43 and run it again (about 1.5 h).
#
# WHY. `results/sample_complexity.csv` holds the one architecture-free comparison in the project: how many labelled guides each
# model needs to reach a given accuracy. FACER's side has seeds 41 and 42; crisprHAL 2's has **seed 41 only**, so the curve a
# figure would be drawn from is the only arm of that comparison not on the three-seed standard every other delta rho uses.
# This file is seeds 42 and 43 of crisprHAL 2's curve. Nothing else changes: their WT-SpCas9 network at its PUBLISHED
# configuration (their model-specific default epochs, batch 1,024, nothing re-tuned), their own 378 nt of context, our curated
# labels, and the same nested subsets the local run builds.
#
# THE CONTROL IS NOT OPTIONAL, AND IT RUNS FIRST. Seed 41's stored rows were fitted on this project's CPU, not on a T4. Mixing
# instruments inside one curve is exactly the defect section 134 had to undo in the memory figure, so the first five fits here
# repeat seed 41 fold 1 on the card. If they reproduce the stored CPU values the two instruments agree and seeds 42 and 43 may
# be read beside seed 41; if they do not, the whole curve has to be refitted on one instrument and this run has cost 20 minutes
# instead of three hours. It tests the fit path as well as the hardware: crisprHAL's own `train()` is `model.fit()` inside a
# try/except that prints the error and returns, so this file calls Keras directly, which raises instead.
#
# AFTER IT RUNS: the cell downloads crisprhal_sample_complexity_3seeds.csv. In the project, merge it with
#   ./run_ext.sh sgrna.compare.sample_complexity --model none        # prints the summary of the merged file
# after appending its rows to results/sample_complexity.csv (same columns; model, seed, fold, n_train is the key).
# IF THE SESSION DIES: every finished fit prints a line beginning `ROW,`. Copy those lines into DONE_ROWS below and run the
# cell again -- it skips what is already there, so nothing is refitted. The VM's files are lost when it stops; the printed
# lines are the backup, which is why they are printed one per fit rather than only written to the csv.
# ============================================================================
import contextlib, io, os, subprocess, sys, time, urllib.request

LABELS_URL = ("https://raw.githubusercontent.com/ieathamburgerandfries-stack/RSI-Crispr/"
              "main/Runjia/colab/sample_complexity_labels.csv.gz")
HAL_URL = "https://github.com/tbrowne5/crisprHAL.git"
HAL_DIR, LABELS = "/content/crisprHAL", "/content/sample_complexity_labels.csv.gz"
OUT = "/content/crisprhal_sample_complexity_3seeds.csv"

MODEL, BATCH, SPLIT_SEED = "WT-SPCAS9", 1024, 41
SIZES = (4000, 8000, 13880, 20000, 26853)       # the sizes of the other two curves, nested
CONTROL = {4000: 0.5072, 8000: 0.6207, 13880: 0.6632, 20000: 0.6811, 26853: 0.6877}   # seed 41 fold 1, stored, fitted on CPU

SEED_42 = [(42, f) for f in (1, 2, 3, 4, 5)]
SEED_43 = [(43, f) for f in (1, 2, 3, 4, 5)]
JOBS = [(41, 1)] + SEED_42          # <- second session: set this to SEED_43

DONE_ROWS = """
"""                                  # <- paste the printed ROW, lines here if a session was cut off

try:
    import tensorflow as tf
except ImportError:
    subprocess.run([sys.executable, "-m", "pip", "-q", "install", "tensorflow>=2.19"], check=True)
    raise SystemExit("TensorFlow was just installed: Runtime -> Restart session, then run this cell again")
print("tensorflow", tf.__version__, "| GPUs:", tf.config.list_physical_devices("GPU"))
if not tf.config.list_physical_devices("GPU"):
    raise SystemExit("No GPU: Runtime -> Change runtime type -> T4 GPU, then run this cell again")
if not os.path.isdir(HAL_DIR):
    subprocess.run(["git", "clone", "-q", HAL_URL, HAL_DIR], check=True)
if not os.path.exists(LABELS):
    urllib.request.urlretrieve(LABELS_URL, LABELS)

import numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import r2_score
from sklearn.model_selection import KFold

sys.path.insert(0, HAL_DIR); _cwd = os.getcwd(); os.chdir(HAL_DIR)
try:
    import models as hal_models
    from models import models
    from processing import processing
finally:
    os.chdir(_cwd)
proc = processing(); EPOCHS = hal_models.modelVersionDefaultEpochs[MODEL]

# our side: the curated guides in the order the splits are defined over, and their labels
meta = pd.read_csv(LABELS)
# their side: a 378 nt context per protospacer, from the repository just cloned (it covers all 33,567)
hal = pd.concat([pd.read_csv(f"{HAL_DIR}/data/WT-SpCas9_{s}ing_data.csv", header=None, names=["seq", "y"])
                 for s in ("train", "test")])
hal["protospacer"] = hal["seq"].str[189:209]          # their own 378 nt: 189 upstream, the 20 nt guide and PAM, 166 downstream
hal = hal.drop_duplicates("protospacer")
seqs = hal.set_index("protospacer")["seq"].reindex(meta["protospacer"]).to_numpy()
y = meta["y"].to_numpy(dtype=float)
assert len(meta) == 33567, f"expected 33,567 guides, got {len(meta):,}"
assert pd.notna(seqs).all(), "crisprHAL's files do not cover every curated protospacer"
assert len({len(s) for s in seqs}) == 1 and len(seqs[0]) == 378, "contexts are not 378 nt"
print(f"{len(meta):,} guides, {EPOCHS} epochs, batch {BATCH}, {len(JOBS)} (seed, fold) jobs x {len(SIZES)} sizes")

splits = list(KFold(5, shuffle=True, random_state=SPLIT_SEED).split(np.arange(len(y))))
rows = [dict(zip(["model", "seed", "fold", "n_train", "n_test", "spearman", "r2", "fit_seconds"],
                 ["crisprHAL 2", int(a), int(b), int(c), int(d), float(e), float(f), float(g)]))
        for a, b, c, d, e, f, g in (ln.split(",")[2:] for ln in DONE_ROWS.strip().splitlines() if ln.startswith("ROW,"))]
done = {(r["seed"], r["fold"], r["n_train"]) for r in rows}
if rows:
    print(f"{len(rows)} fits carried over from DONE_ROWS")

for seed, fold in JOBS:
    tr_all, va = splits[fold - 1]
    X_va = proc.onehotencode(seqs[va]).astype("float32")
    order = np.random.default_rng(seed).permutation(tr_all)     # nested: each subset contains the smaller ones
    for n in SIZES:
        if n > len(order) or (seed, fold, n) in done:
            continue
        idx = order[:n]
        tf.keras.backend.clear_session(); tf.keras.utils.set_random_seed(seed)
        said = io.StringIO()            # their constructor prints a banner; keep what it says only if it holds an error
        with contextlib.redirect_stdout(said):
            m = models(MODEL, summary=False)
        if "ERROR" in said.getvalue():
            raise RuntimeError(said.getvalue().strip())
        if getattr(m, "model", None) is None or m.model.input_shape[1] != 378:
            raise RuntimeError("did not build at 378 nt")
        t0 = time.time()
        m.model.fit(proc.onehotencode(seqs[idx]).astype("float32"), y[idx],
                    epochs=EPOCHS, batch_size=BATCH, verbose=0)         # Keras directly: it raises, their train() does not
        pred = np.asarray(m.model.predict(X_va, batch_size=2048, verbose=0)).ravel()
        rho = float(spearmanr(y[va], pred).statistic)
        if not np.isfinite(pred).all() or np.std(pred) == 0 or rho < 0.30:
            raise RuntimeError(f"seed {seed} fold {fold} n={n}: degenerate fit (rho {rho:.4f})")
        rows.append(dict(model="crisprHAL 2", seed=seed, fold=fold, n_train=int(n), n_test=int(len(va)),
                         spearman=rho, r2=float(r2_score(y[va], pred)), fit_seconds=round(time.time() - t0, 1)))
        pd.DataFrame(rows).to_csv(OUT, index=False)
        r = rows[-1]
        print(f"ROW,crisprHAL 2,{seed},{fold},{n},{len(va)},{rho:.6f},{r['r2']:.6f},{r['fit_seconds']}", flush=True)
        print(f"    seed {seed} fold {fold} n={n:6d}: rho {rho:.4f}   {r['fit_seconds'] / 60:.1f} min", flush=True)

d = pd.DataFrame(rows)
ctrl = d[(d.seed == 41) & (d.fold == 1)].set_index("n_train").spearman
if len(ctrl):
    print("\ncontrol, seed 41 fold 1 -- stored on CPU against this card:")
    for n, v in CONTROL.items():
        got = ctrl.get(n)
        if got is not None:
            print(f"  n={n:6d}  stored {v:.4f}   T4 {got:.4f}   diff {got - v:+.4f}")
    gap = max(abs(ctrl.get(n, v) - v) for n, v in CONTROL.items())
    print(f"  largest difference {gap:+.4f} -- "
          + ("the two instruments agree, so these seeds may be read beside seed 41"
             if gap < 0.01 else "TOO LARGE: refit the whole curve on one instrument rather than mixing these rows in"))
for seed in sorted(set(d.seed)):
    s = d[d.seed == seed]
    print(f"\nseed {seed}: {len(s)} fits")
    print(s.sort_values(["fold", "n_train"])[["fold", "n_train", "spearman", "fit_seconds"]].to_string(index=False))
try:
    from google.colab import files
    files.download(OUT)
except Exception as e:
    print("download", OUT, "from the file browser:", e)
