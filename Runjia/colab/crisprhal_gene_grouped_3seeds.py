# ============================================================================
# crisprHAL 2 on whole-gene folds, THREE SEEDS (the project's standard protocol)  --  ONE Colab cell: paste the whole file and run it.
#
# Runtime: GPU (Runtime -> Change runtime type -> T4). 15 fits at about 5.3 minutes each, so about 80 minutes.
# You will be asked once to upload crisprhal_widewindow_input_genefolds3.csv.gz (data/interim/ in the project folder, about 20 MB:
# the 33,567 curated guides, their 2,023 nt windows and labels, and one column `gene_fold_s41`, `gene_fold_s42`, `gene_fold_s43`,
# each putting every gene -- and every guide outside a gene, by its 100 kb block -- in one of five folds).
# Write it with:  ./run_ext.sh sgrna.compare.gene_grouped3 --run prepare
#
# WHY. colab/crisprhal_gene_grouped.py ran this comparison on seed 41 only (5 folds). Every Delta rho in the paper is reported under
# whole-gene five-fold cross-validation with THREE seeds, mean +- sd over the 15 folds, so the one-seed version is the only number in
# the head-to-head that could be on the standard protocol and is not. This file is that run. Nothing else changes: crisprHAL 2's
# WT-SpCas9 network with its PUBLISHED configuration (48 epochs, nothing re-tuned), its own 378 nt context (189 upstream, the 20 nt
# guide and PAM, 166 downstream), at its PUBLISHED batch size of 1,024 -- the same settings the seed-41 run used, so seed 41's five
# folds here should reproduce crisprhal_gene_grouped_fcolab_b1024.csv (0.7080, 0.6715, 0.6893, 0.6997, 0.6954) up to GPU
# non-determinism. That is the positive control: if seed 41 does not come back close to those, stop and do not use the run.
#
# AFTER IT RUNS: the cell downloads crisprhal_gene_grouped_3seeds.csv. Save it as results/crisprhal_gene_grouped_3seeds.csv and run
#   ./run_ext.sh sgrna.compare.gene_grouped3 --run assemble
# If the session runs out of compute units first, paste the printed lines back: each fold prints its rho and the csv is rewritten
# after every fold, so re-running the cell skips the (seed, fold) pairs already in the file.
# ============================================================================
import contextlib, io, os, subprocess, sys, time

BATCH, HALF, CORE = 1024, 1000, 23
SEEDS = (41, 42, 43)
UP, DOWN = 189, 166
MODEL = "WT-SPCAS9"
HAL_DIR = "/content/crisprHAL"
DATA = "/content/crisprhal_widewindow_input_genefolds3.csv.gz"
OUT = "/content/crisprhal_gene_grouped_3seeds.csv"

try:
    import tensorflow as tf
except ImportError:
    subprocess.run([sys.executable, "-m", "pip", "-q", "install", "tensorflow>=2.19"], check=True)
    raise SystemExit("TensorFlow was just installed: Runtime -> Restart session, then run this cell again")
print("tensorflow", tf.__version__, "| GPUs:", tf.config.list_physical_devices("GPU"))
if not tf.config.list_physical_devices("GPU"):
    raise SystemExit("No GPU: Runtime -> Change runtime type -> T4 GPU, then run this cell again")
if not os.path.isdir(HAL_DIR):
    subprocess.run(["git", "clone", "-q", "https://github.com/tbrowne5/crisprHAL.git", HAL_DIR], check=True)
if not os.path.exists(DATA):
    from google.colab import files
    up = files.upload()                                      # choose crisprhal_widewindow_input_genefolds3.csv.gz
    os.replace(next(iter(up)), DATA)

import numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import r2_score

sys.path.insert(0, HAL_DIR); _cwd = os.getcwd(); os.chdir(HAL_DIR)
try:
    import models as hal_models
    from models import models
    from processing import processing
finally:
    os.chdir(_cwd)
proc = processing(); EPOCHS = hal_models.modelVersionDefaultEpochs[MODEL]
df = pd.read_csv(DATA)
cols = [f"gene_fold_s{s}" for s in SEEDS]
assert len(df) == 33567 and df["seq"].str.len().eq(2 * HALF + CORE).all(), "unexpected input file"
for c in cols:
    assert set(df[c]) == {0, 1, 2, 3, 4}, f"{c}: expected five folds"
y = df["y"].to_numpy(dtype=float)
seqs = np.array([s[HALF - UP:HALF + CORE + DOWN] for s in df["seq"]])
hal_models.modelVersionInputLength[MODEL][0] = UP + CORE + DOWN

rows = pd.read_csv(OUT).to_dict("records") if os.path.exists(OUT) else []
done = {(int(r["seed"]), int(r["fold"])) for r in rows}
for seed in SEEDS:
    fold = df[f"gene_fold_s{seed}"].to_numpy()
    for k in range(5):
        if (seed, k) in done:
            print(f"seed {seed} fold {k}: already in the file", flush=True)
            continue
        tr, va = np.where(fold != k)[0], np.where(fold == k)[0]
        tf.keras.backend.clear_session(); tf.keras.utils.set_random_seed(seed)
        said = io.StringIO()    # crisprHAL's constructor prints a banner and blank lines per fit: keep what it says only if it holds an error
        with contextlib.redirect_stdout(said):
            m = models(MODEL, summary=False)
        if "ERROR" in said.getvalue():
            raise RuntimeError(said.getvalue().strip())
        if getattr(m, "model", None) is None or m.model.input_shape[1] != UP + CORE + DOWN:
            raise RuntimeError("did not build at 378 nt")
        X = proc.onehotencode(seqs[tr]).astype("float32"); Xv = proc.onehotencode(seqs[va]).astype("float32")
        t0 = time.time()
        m.model.fit(X, y[tr], epochs=EPOCHS, batch_size=BATCH, verbose=0)        # Keras directly: it raises on failure
        pred = np.asarray(m.model.predict(Xv, batch_size=BATCH, verbose=0)).ravel()
        rho = float(spearmanr(y[va], pred).statistic)
        if not np.isfinite(pred).all() or np.std(pred) == 0 or rho < 0.30:
            raise RuntimeError(f"seed {seed} fold {k}: degenerate fit (rho {rho:.4f})")
        rows.append(dict(model="crisprHAL 2", seed=seed, fold=k, spearman=rho, r2=float(r2_score(y[va], pred)),
                         fit_minutes=round((time.time() - t0) / 60, 2), n_train=len(tr), n_test=len(va),
                         note=f"Colab T4, 378 nt, batch {BATCH}"))
        pd.DataFrame(rows).to_csv(OUT, index=False)
        print(f"seed {seed} fold {k}: rho {rho:.4f}   {rows[-1]['fit_minutes']:.1f} min", flush=True)

d = pd.DataFrame(rows)
print("\n", d[["seed", "fold", "spearman", "fit_minutes"]].to_string(index=False))
print(f"\nmean rho {d.spearman.mean():.4f} +- {d.spearman.std(ddof=1):.4f} over {len(d)} folds")
print("seed 41 positive control against crisprhal_gene_grouped_fcolab_b1024.csv (0.7080 0.6715 0.6893 0.6997 0.6954):")
print(" ", d[d.seed == 41].sort_values("fold").spearman.round(4).tolist())
try:
    from google.colab import files
    files.download(OUT)
except Exception as e:
    print("download", OUT, "from the file browser:", e)
