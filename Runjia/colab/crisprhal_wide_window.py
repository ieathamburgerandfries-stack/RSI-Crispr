# ============================================================================
# crisprHAL 2 at wider input, on every fold  --  ONE Colab cell: paste the whole file and run it.
#
# Runtime: any NVIDIA GPU (Colab's T4 included) -- crisprHAL 2's GRU is built for cuDNN's fused kernel, and falls back to a much
# slower generic kernel on a CPU. Off Colab, set HAL_DIR/DATA/OUT to local paths; the upload prompt is skipped when DATA exists.
# The input, crisprhal_widewindow_input.csv.gz, is fetched by this cell from a release asset on the public fork:
#   https://github.com/ieathamburgerandfries-stack/RSI-Crispr/releases/download/wide-window-input-v1/crisprhal_widewindow_input.csv.gz
# 19,924,555 bytes, sha256 0ca8184d87054d006ad33478760a7dea1aca20c85180a363468cdbfc5fad8925, checked after the download.
# It is data/interim/crisprhal_widewindow_input.csv.gz in the project folder (columns protospacer, y, seq (2,023 nt), ok:
# the 33,567 curated guides in the order of data/interim/curated_guide_index.csv). Nothing needs uploading by hand, which
# matters because files.upload() cannot be driven from a script: Colab renders it in a cross-origin googleusercontent
# iframe, so only a person can click "Choose Files". It is kept below only as a fallback for a private fork or no network.
#
# WHY. FACER reads up to +/-1,000 nt of flank, crisprHAL 2 reads 378 nt (189 up, 166 down). Restricting FACER to their span
# showed their convolutions win by about 0.02, so FACER's lead comes from DNA their input never reaches. This retrains crisprHAL 2
# at four widths with its PUBLISHED configuration (epochs, dropout, filters and GRU width as released, tuned at 378 nt; nothing is
# re-tuned) on the same rows, label and folds as the FACER arms: KFold(5, shuffle=True, random_state=41) over the 33,567 curated
# guides. The question is only whether the published configuration is degraded by input wider than it was designed for.
#
# STATUS: every arm has been run (fold 1 at all widths in the first Colab run; folds 2-5 in a second; the 23 nt arm and the 378 nt arms of
# folds 2 and 3 on a CPU), so with the default PLAN this file reproduces the whole experiment: all four widths on all five folds,
# about 3.5 hours on a T4 (6 + 14 + 27 minutes per fold plus 1.5 for the 23 nt arm). To run only part of it, edit PLAN. Fold 1's 378 nt arm
# was reproduced on the T4 as a harness check (0.6809 against 0.6799); CHECK = True repeats it first. A cheap robustness run: PLAN = {2: ["native_378"],
# 3: ["native_378"]} retrains the two 378 nt arms that were trained on a CPU (about 12 minutes).
#
# THE PUBLISHED BATCH, BY ACCUMULATION. cuDNN cannot allocate the GRU workspace at 2,023 nt and batch 1,024 on a 15 GB card: the
# BiGRU reads the first conv block's output, so it sees 1,012 timesteps there against 189 at 378 nt, and its reserve space scales
# with batch x timesteps (an estimate from the architecture puts the forward activations near 10 GiB at batch 1,024, against 2.5 at
# 256). That is capacity, not capability. The first run therefore used a true batch of 256 at every width, and the batch is not free:
# at 378 nt it costs 0.0161 (0.6810 against 0.6971 on these five folds) and 0.0131 on the whole-gene folds, which is why an absolute
# score from those arms is not a score against crisprHAL 2 as shipped. ACCUM = 4 restores the published batch without the memory:
# four micro-batches of 256, one optimiser update, which this environment makes exact to 1.5e-08 in the weights (see the comment in
# fit(); there is no BatchNormalization in the network). A card with 24 GB or more can instead run ACCUM = 1, BATCH = 1024.
#
# BEFORE --assemble ON A MIXED SET: the per-fold files carry one row per arm and batch, but the assembler keeps one value per arm and
# fold and chooses between a local and a Colab row, not between batches. Runs at 256 and at 1,024 must not be averaged together, so
# teach it the batch dimension (or assemble them separately) before joining the two.
#
# HISTORY. Earlier drafts trained through crisprHAL's own train()/predict(), which swallow exceptions: a failed 2,023 nt fit came
# back as a randomly initialised network scored at rho 0.043. This file calls Keras directly (which raises) and refuses any fit
# whose predictions are constant or whose rho is below 0.30. It is one file in place of the earlier fold-1-only script, a
# separate folds 2-5 script that had to be pasted over cells of it, and two cell-3 drafts.
#
# AFTER IT RUNS: the cell downloads crisprhal_wide_window_fcolab.csv (if the session runs out of compute units first, paste the
# CSV| lines back: they are printed at full precision after every arm, because the download only happens at the end and a
# session that dies before it takes OUT with it).
# WHERE TO SAVE IT depends on ACCUM. At ACCUM = 1 (batch 256) the rows belong in the assembled pool: save as
# results/crisprhal_wide_window_fcolab3.csv (fcolab.csv and fcolab2.csv hold the values already transcribed) and run
#   python -m sgrna.compare.crisprhal_runs --run width --assemble
# At ACCUM > 1 they do NOT. --assemble globs results/crisprhal_wide_window_f*.csv with no batch filter (only the main
# crisprhal_wide_window.csv is filtered to batch 256), and the glob also catches its own output, folds.csv, so the pool
# holds 58 rows for 20 arm/fold cells, up to 3 per cell. Which duplicate survives is decided by sort_values("local") with
# pandas' default *unstable* sort, so it is arbitrary among rows sharing a local flag. Measured on the 18 rows of
# 15 Dec: adding them under an f-name changes 4 of the 20 cells to batch 1,024 (all of fold 1) under the default sort and
# 0 under kind="stable", moving the published summary from -0.0195/-0.0388 to -0.0191/-0.0399.
# Save batch-1,024 rows outside the glob instead: results/crisprhal_wide_window_batch1024.csv.
# ============================================================================
import contextlib, hashlib, io, os, subprocess, sys, time

# ---- what to run: {fold: [arms]} ------------------------------------------------------------------------------------------------
# Arms: core_23 (guide + PAM), native_378 (their span: 189 up, 166 down), mid_1023 (+/-500), wide_2023 (+/-1,000).
PLAN = {f: ["core_23", "native_378", "mid_1023", "wide_2023"] for f in (1, 2, 3, 4, 5)}
# Only the two CPU-trained 378 nt arms:  PLAN = {2: ["native_378"], 3: ["native_378"]}
CHECK = False                # True: run fold 1's 378 nt arm first as the harness check (must give about 0.680)
BATCH, ACCUM, SEED, HALF, CORE = 256, 4, 41, 1000, 23   # ACCUM micro-batches of BATCH = the published batch of 1,024, one update
# ACCUM = 1 reproduces the first run (a true batch of 256, the only thing a 15 GB card can hold at 2,023 nt).
WIDTHS = {"core_23": (0, 0), "native_378": (189, 166), "mid_1023": (500, 500), "wide_2023": (1000, 1000)}
HAL_DIR, DATA, OUT = "/content/crisprHAL", "/content/crisprhal_widewindow_input.csv.gz", "/content/crisprhal_wide_window_fcolab.csv"
ASSET = ("https://github.com/ieathamburgerandfries-stack/RSI-Crispr/releases/download/wide-window-input-v1/"
         "crisprhal_widewindow_input.csv.gz")                 # see the header: 19,924,555 bytes, sha256 0ca8184d...5fad8925
ASSET_SHA = "0ca8184d87054d006ad33478760a7dea1aca20c85180a363468cdbfc5fad8925"

# ---- environment ----------------------------------------------------------------------------------------------------------------
# Colab ships TensorFlow, so do not pin a version (an old pin often fails on Colab's newer Python). crisprHAL declares no TF
# requirement; anything from 2.19 up behaves, and the harness check below is what certifies the environment.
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
    if subprocess.run(["wget", "-q", "-O", DATA, ASSET]).returncode != 0 or not os.path.getsize(DATA):
        if os.path.exists(DATA):
            os.remove(DATA)                                  # a failed wget leaves an empty file that would look fetched
        from google.colab import files                       # fallback only: a private fork, or no network for the asset
        up = files.upload()                                  # choose crisprhal_widewindow_input.csv.gz
        os.replace(next(iter(up)), DATA)
    else:
        _sha = hashlib.sha256(open(DATA, "rb").read()).hexdigest()
        if _sha != ASSET_SHA:
            os.remove(DATA)
            raise SystemExit(f"the fetched input has sha256 {_sha}, not {ASSET_SHA}: refusing to train on it")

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
MODEL = "WT-SPCAS9"
proc = processing(); EPOCHS = hal_models.modelVersionDefaultEpochs[MODEL]
df = pd.read_csv(DATA)
assert len(df) == 33567 and df["seq"].str.len().eq(2 * HALF + CORE).all(), "unexpected input file"
y = df["y"].to_numpy(dtype=float); full = df["seq"].to_numpy()
splits = list(KFold(5, shuffle=True, random_state=SEED).split(np.arange(len(y))))


def fit(fold, name):
    up, down = WIDTHS[name]; length = up + CORE + down
    tr, va = splits[fold - 1]
    seqs = np.array([s[HALF - up:HALF + CORE + down] for s in full])
    hal_models.modelVersionInputLength[MODEL][0] = length
    tf.keras.backend.clear_session(); tf.keras.utils.set_random_seed(SEED)
    said = io.StringIO()    # crisprHAL's constructor prints a banner and blank lines per fit: keep what it says only if it holds an error
    with contextlib.redirect_stdout(said):
        m = models(MODEL, summary=False)
    if "ERROR" in said.getvalue():
        raise RuntimeError(said.getvalue().strip())
    if getattr(m, "model", None) is None or m.model.input_shape[1] != length:
        raise RuntimeError(f"fold {fold} {name}: did not build at {length} nt")
    if ACCUM > 1:
        # crisprHAL's own optimiser (adam, lr 5e-4, MSE -- the defaults of its constructor), with the published batch restored
        # by accumulation instead of by memory. Verified in this environment (TF 2.19.1, Keras 3.15.1): four accumulated
        # micro-batches of 256 and one true batch of 1,024 leave the weights 1.5e-08 apart, against 2.1e-03 for four separate
        # updates at 256. The network has no BatchNormalization, so nothing else depends on the batch; dropout masks are drawn
        # per micro-batch, which changes the sampling and not the objective.
        m.model.compile(optimizer=tf.keras.optimizers.Adam(learning_rate=0.0005, gradient_accumulation_steps=ACCUM),
                        loss="mean_squared_error")
    X = proc.onehotencode(seqs[tr]).astype("float32"); Xv = proc.onehotencode(seqs[va]).astype("float32")
    t0 = time.time()
    m.model.fit(X, y[tr], epochs=EPOCHS, batch_size=BATCH, verbose=0)           # Keras directly: it raises on failure
    pred = np.asarray(m.model.predict(Xv, batch_size=BATCH, verbose=0)).ravel()
    rho = float(spearmanr(y[va], pred).statistic)
    if pred.shape[0] != len(va) or not np.isfinite(pred).all() or np.std(pred) == 0 or rho < 0.30:
        raise RuntimeError(f"fold {fold} {name}: degenerate fit (rho {rho:.4f}); an untrained net lands near 0")
    return dict(model="crisprHAL 2", arm=name, input_nt=length, batch=BATCH * ACCUM, fold=fold, spearman=rho,
                r2=float(r2_score(y[va], pred)), fit_minutes=round((time.time() - t0) / 60, 2),
                n_train=len(tr), n_test=len(va),
                note=f"{ACCUM} x {BATCH} accumulated" if ACCUM > 1 else f"true batch {BATCH}")


if CHECK:
    print("== harness check: fold 1, 378 nt (first run: 0.6799) ==", flush=True)
    r = fit(1, "native_378")
    print(f"   rho {r['spearman']:.4f}   {r['fit_minutes']:.1f} min", flush=True)
    if abs(r["spearman"] - 0.6799) > 0.02:
        raise SystemExit(f"harness check failed: {r['spearman']:.4f} is not near 0.680, so nothing else here can be trusted")
    print("   harness reproduces the first run\n", flush=True)

rows = []
for fold, arms in PLAN.items():
    for name in arms:
        r = fit(fold, name); rows.append(r)
        pd.DataFrame(rows).to_csv(OUT, index=False)                              # saved after every arm: a crash loses one arm
        print(f"fold {fold} {name:>10} ({r['input_nt']:>4} nt): rho {r['spearman']:.4f}   {r['fit_minutes']:.1f} min", flush=True)
        # Full precision to the console as well. OUT lives on the VM and is only downloaded at the end, so a session that
        # dies mid-run takes it with it (this has now happened twice). The console output is saved in the notebook and
        # survives, so these lines are the recoverable record: paste them into results/crisprhal_wide_window_fcolab*.csv.
        print("CSV|" + ",".join(str(r[k]) for k in ("arm", "input_nt", "fold", "spearman", "r2", "fit_minutes",
                                                    "n_train", "n_test")), flush=True)

print("\n", pd.DataFrame(rows)[["fold", "arm", "input_nt", "spearman", "fit_minutes"]].to_string(index=False))
print("\nFACER on the same folds (results/headtohead.csv): full flank 0.7079 / 0.7121 / 0.7112 / 0.7136 on folds 2-5 "
      "and 0.6944 on fold 1; matched to 378 nt 0.6724 / 0.6733 / 0.6793 / 0.6802 and 0.6568")
try:
    from google.colab import files
    files.download(OUT)
except Exception as e:                                                           # not in Colab, or the download was blocked
    print("download", OUT, "from the file browser:", e)
