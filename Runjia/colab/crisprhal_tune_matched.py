# ============================================================================
# Give crisprHAL 2 a search of its own: nested, 12 draws per fold with patience.
#   -- run in Google Colab on a GPU runtime (Runtime -> Change runtime type -> T4)
#
# RAN 16 OCTOBER. Result: 0.6987 mean over the five folds (0.6890, 0.7011,
# 0.7044, 0.6993, 0.6997) against their published configuration's 0.6971 and
# SLICER's 0.7212 (mean of its five per-fold scores). Their published configuration WON the inner search in four
# folds of five; the fifth picked a draw 0.0016 ahead on the inner split, which
# is noise. 33 fits, ~2.6 GPU-hours, because patience stopped every fold after
# 5-8 draws.
#
# CORRECTION to the premise below: this is NOT the search SLICER got. SLICER's
# tuned arm used 97-157 draws per fold (627 total, results/tuning.csv); the
# "12 per fold" came from tune.py's CLI default rather than from the run that
# produced the number. Equalising honestly is ~100 draws per fold, ~500 fits,
# ~40 GPU-hours. What this run establishes is weaker but still useful: a small
# search finds nothing better than their defaults, while the same small search
# on our side buys +0.0103.
#
# WHY. The held-out-fold margin is SLICER 0.7213 against crisprHAL 0.7040,
# +0.0172 with a guide-paired 95% CI of [+0.0136, +0.0209]. That margin is an
# UPPER BOUND, and the report says so, because the two searches were not equal:
#
#   SLICER      97-157 random draws inside EACH of 5 outer folds, chosen on an
#               inner 80/20 split of that fold's training rows (627 total)
#   crisprHAL   10 draws on ONE inner split of fold 1's training rows, because
#               each fit cost ~17 CPU-minutes locally (7.3 h for the search)
#
# Neither search ever touched an outer validation fold, so neither number is
# leaked -- but theirs is the weaker search, and a reviewer will say so. This
# script removes the asymmetry.
#
# WHY NOW. Measured, not assumed: their published configuration fits one fold in
# 5.48 min on a Colab T4 against 17.0 min locally, a 3.1x speed-up
# (results/crisprhal_wide_window.csv, results/crisprhal_rerun.csv). That is what
# makes a matched nested search affordable at all.
#
# COST, from those measurements rather than from the report's earlier guess.
# 12 draws x 5 folds + 5 final refits = 65 fits. The draws average larger than
# their default configuration -- the local search's median fit was 44 min against
# 17 for the default -- so budget ~14 min/fit on a T4 and therefore
# **10-15 GPU-hours**, i.e. 2-4 free sessions with the resume below. The report
# previously estimated "2-4 GPU-h, one free Colab session"; that was computed
# before any Colab timing existed and it is too optimistic by 3-5x.
#
# INTERPRETATION, FIXED IN ADVANCE so the result cannot be read after the fact.
# Their own fully-tuned PUBLISHED WT model scores 0.695 on their own WT split,
# where SLICER scores 0.6997 at the same data scale (~26.8k training rows). So:
#
#   * tuned crisprHAL reaches >= ~0.716 on our folds  ->  the +0.0172 was mostly
#     a tuning-effort artefact; the honest conclusion on our folds is parity,
#     matching what their published weights already say on their splits.
#   * tuned crisprHAL lands ~0.704-0.710              ->  the margin survives a
#     matched search, and ~+0.005-0.010 is the number to quote (consistent with
#     the +0.005 we see against their published model on their own split).
#   * tuned crisprHAL exceeds 0.7213                  ->  we report that we lose
#     on our own folds once their search is equalised. Say it plainly.
#
# The positive control is draw 0: it is their published configuration, so fold
# scores for it must land near 0.686-0.702 (results/crisprhal_rerun.csv). If
# they do not, the harness is wrong and nothing else here can be trusted.
# ============================================================================

# UPDATE (30 Nov). TRIALS/PATIENCE below are raised from the 12/4 that produced
# the 16 Oct result to 60/8, so patience -- not the draw ceiling -- decides
# when a fold's search stops, which is the honest form of "give it the same
# OPPORTUNITY to improve" (equal wall-clock minutes on a GPU was considered and
# rejected: SLICER is CPU-bound and cheap per draw, crisprHAL is GPU-bound and
# expensive per draw, so equal minutes just swaps one hardware confound for
# another -- see the project log). The actual GPU is now read back and stamped
# on every row (`gpu` column), since "Runtime -> T4" requests a tier, not
# identical silicon across sessions.
#
# draws() is a deterministic function of (SEED, fold) and does not depend on
# the ceiling, so a fresh run reproduces the 16 Oct draws 0-11 exactly before
# continuing into new territory -- re-running this does not invalidate that
# result, it extends it.
#
# OUT now points at a NEW filename (crisprhal_matched_folds_v2.csv), not the
# `crisprhal_matched_folds.csv` that RESULTS.md cites and that
# paper_numbers_D.py, report_checks_R6.py, report_checks_R7.py and
# controls/rederive.py all read. That file is left untouched by this script on
# purpose: promoting a new result to replace the audited 0.6987 is a decision
# to make after seeing the new number, not a side effect of running this cell.
# If the converged result supersedes it, update those four files' filename and
# RESULTS.md's citation deliberately, the same way the Noshay reimplementation
# was retired in favour of the original-code run (EXTENSION_LOG #51).

# FOLDS (1 Dec): a session can run just some of the outer folds (see FOLDS below), each subset in its own resume file, so that several Colab sessions can work on
# different folds at once.
#
# FIX (1 Dec): a session that ran into Colab's time limit lost its resume file, which lived in /content, so "2-4 free sessions with the resume"
# was not true. The file is now written to Drive (/MyDrive/rsi09/); the first cell run in a session asks once for access to Drive, and the
# next session resumes from the last finished fit (the output says how many fits it found). Set PERSIST_TO_DRIVE = False to keep it in
# /content. The per-fit banner of crisprHAL's constructor ("INITIALIZATION OF MODELS", "WT-SPCAS9 model loaded.", and the blank lines
# around them) is no longer printed; an error in it still is.
#
# FIX (30 Nov): the clone below used to be a comment meant for its own Colab
# cell ("!git clone ..."), so it silently never ran when the whole file is
# pasted into ONE cell, which is how this is meant to be used (every other
# script in colab/ is self-contained this way). It is now real code: this
# cell clones crisprHAL if missing and prompts for the data file if missing,
# same as colab/crisprhal_gene_grouped.py.
#
# ONE Colab cell: Runtime -> Change runtime type -> GPU (T4), paste this
# whole file, run it. It will prompt you to upload
# crisprhal_widewindow_input.csv.gz (data/interim/ in the project, ~33,567
# rows: protospacer, y, seq, ok; +/-1,000 nt per guide -- this script slices
# their 378 nt window out of it, 189 up / 20 core / 3 PAM / 166 down, so the
# rows stay in `expanded_meta.json` order, which is what makes the folds
# identical to every other arm in the report).
#
# Do NOT pin TensorFlow in a separate cell before this -- Colab's Python is
# often too new for older TF releases and the install fails. Draw 0 (their
# published configuration) is the environment check: if its fold scores don't
# land near 0.686-0.702, something about the environment is wrong.

# --- the search --------------------------------------------------------------
import contextlib, io, json, os, subprocess, sys, time
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.model_selection import KFold

import tensorflow as tf
if not tf.config.list_physical_devices("GPU"):
    raise SystemExit("No GPU: Runtime -> Change runtime type -> GPU, then run this cell again")
try:
    GPU_NAME = subprocess.check_output(
        ["nvidia-smi", "--query-gpu=name", "--format=csv,noheader"], text=True
    ).strip().splitlines()[0]
except Exception:
    GPU_NAME = str(tf.config.list_physical_devices("GPU")[0])
print(f"tensorflow {tf.__version__} | GPU: {GPU_NAME}")

DATA = "/content/crisprhal_widewindow_input.csv.gz"
HAL = "/content/crisprHAL"
FOLDS = (1, 2, 3, 4, 5)                          # the outer folds THIS session runs: set (3,) to run only fold 3, e.g. in a second Colab session beside another one
                                                 # that does the rest. A subset writes its own file (..._v2_folds3.csv): two sessions that shared one file would
                                                 # overwrite each other's rows. Concatenate the files into crisprhal_matched_folds_v2.csv afterwards.
OUT_NAME = ("crisprhal_matched_folds_v2" + ("" if tuple(FOLDS) == (1, 2, 3, 4, 5) else "_folds" + "".join(map(str, FOLDS))) + ".csv")   # resume file; download this into results/
                                                 # under this name -- NOT crisprhal_matched_folds.csv (see UPDATE above)
OUT = "/content/" + OUT_NAME
PERSIST_TO_DRIVE = True    # /content is wiped when Colab ends a session (time limit, idle, disconnect) and the file cannot be
                           # downloaded afterwards; on Drive every finished fit survives and the next session resumes from it
if PERSIST_TO_DRIVE:
    try:
        from google.colab import drive
        drive.mount("/content/drive")
        os.makedirs("/content/drive/MyDrive/rsi09", exist_ok=True)
        OUT = "/content/drive/MyDrive/rsi09/" + OUT_NAME
    except Exception as e:
        print(f"Drive not available ({type(e).__name__}): the resume file stays in /content and will not survive a new session")

if not os.path.isdir(HAL):
    subprocess.run(["git", "clone", "-q", "--depth", "1",
                    "https://github.com/tbrowne5/crisprHAL.git", HAL], check=True)
if not os.path.exists(DATA):
    from google.colab import files
    up = files.upload()                 # choose crisprhal_widewindow_input.csv.gz
    os.replace(next(iter(up)), DATA)
SEED = 41
HALF, CORE = 1000, 23
UP, DOWN = 189, 166                              # their WT-SpCas9 window
TRIALS = 60                                      # per-fold draw CEILING (raised from 12 on 30 Nov -- see UPDATE above); patience below is what actually stops a fold
PATIENCE = 8                                     # stop a fold's search once best hasn't improved in this many draws (raised from 4)
INNER_FRAC = 0.2

sys.path.insert(0, HAL)
os.chdir(HAL)
from models import models, modelVersionDefaultEpochs
from processing import processing
MODEL = "WT-SPCAS9"
proc = processing()
default_epochs = modelVersionDefaultEpochs[MODEL]

DEFAULTS = dict(learning_rate=0.0005, drop_rate=0.3, CNN_filters=128,
                window_size=3, CNN_drop=0.3, CNN_dense1=128, CNN_dense2=64,
                RNN_size=128, RNN_dense1=128, RNN_dense2=64, CNN_RNN_drop=0.3)
SPACE = dict(
    learning_rate=[1e-4, 2.5e-4, 5e-4, 1e-3], drop_rate=[0.2, 0.3, 0.4],
    CNN_filters=[64, 128, 192], window_size=[3, 5], CNN_drop=[0.2, 0.3, 0.4],
    CNN_dense1=[64, 128, 256], CNN_dense2=[32, 64, 128],
    RNN_size=[64, 128, 192], RNN_dense1=[64, 128, 256],
    RNN_dense2=[32, 64, 128], CNN_RNN_drop=[0.2, 0.3, 0.4])
EPOCHS = [32, 48, 64]
BATCHES = [512, 1024]


def draws(n, fold):
    """Draw 0 is their published configuration, so the search is anchored."""
    rng = np.random.default_rng(SEED * 1000 + fold)
    out = [dict(DEFAULTS, epochs=default_epochs, batch_size=1024)]
    for _ in range(n - 1):
        cfg = {k: v[int(rng.integers(len(v)))] for k, v in SPACE.items()}
        cfg["epochs"] = int(EPOCHS[int(rng.integers(len(EPOCHS)))])
        cfg["batch_size"] = int(BATCHES[int(rng.integers(len(BATCHES)))])
        out.append(cfg)
    return out


df = pd.read_csv(DATA)
seqs = np.array([s[HALF - UP:HALF + CORE + DOWN] for s in df["seq"]])
assert len(seqs[0]) == UP + CORE + DOWN, len(seqs[0])
y = df["y"].to_numpy(float)
print(f"{len(df):,} guides, {len(seqs[0])} nt, {default_epochs} default epochs")

done = pd.read_csv(OUT) if os.path.exists(OUT) else pd.DataFrame()
seen = set(zip(done.get("stage", []), done.get("fold", []), done.get("draw", [])))
print(f"resume file {OUT}: " + (f"{len(done)} fits already recorded (folds with a final: "
      f"{sorted(done[done['stage'] == 'final']['fold'].tolist())})" if len(done) else "none, starting from fold 1"))


def fit_score(cfg, tr_seq, tr_y, va_seq, va_y):
    import tensorflow as tf
    tf.keras.backend.clear_session()
    tf.keras.utils.set_random_seed(SEED)
    kw = {k: v for k, v in cfg.items() if k not in ("epochs", "batch_size")}
    # crisprHAL's constructor prints "INITIALIZATION OF MODELS" and "<model> model loaded." with blank lines around each, once per fit.
    # Capture that, but keep it if it contains an error: the constructor catches its own exceptions and reports them only by printing.
    said = io.StringIO()
    with contextlib.redirect_stdout(said):
        m = models(MODEL, summary=False, **kw)
    if "ERROR" in said.getvalue():
        raise RuntimeError(said.getvalue().strip())
    t0 = time.time()
    # Call .fit/.predict directly: crisprHAL's own train() catches its
    # exceptions and returns None identically on success and failure, which once
    # let an untrained network be scored here.
    m.model.fit(proc.onehotencode(tr_seq), tr_y, epochs=cfg["epochs"],
                batch_size=cfg["batch_size"], verbose=0)
    p = np.asarray(m.model.predict(proc.onehotencode(va_seq), verbose=0)).ravel()
    assert np.isfinite(p).all() and np.std(p) > 0, "degenerate predictions"
    return float(spearmanr(va_y, p).statistic), round(time.time() - t0, 1)


def record(row):
    global done
    row["gpu"] = GPU_NAME
    done = pd.concat([done, pd.DataFrame([row])], ignore_index=True)
    done.to_csv(OUT, index=False)


outer = list(KFold(5, shuffle=True, random_state=SEED).split(np.arange(len(y))))
for fold, (tr, va) in enumerate(outer, start=1):
    if fold not in FOLDS:
        continue
    inner = KFold(int(round(1 / INNER_FRAC)), shuffle=True,
                  random_state=SEED + fold)
    itr, iva = next(iter(inner.split(tr)))
    best, best_cfg, stale = -np.inf, None, 0
    for i, cfg in enumerate(draws(TRIALS, fold)):
        if ("search", fold, i) in seen:
            prev = done[(done["stage"] == "search") & (done["fold"] == fold)
                        & (done["draw"] == i)].iloc[0]
            if prev["spearman"] > best:
                best, best_cfg, stale = prev["spearman"], json.loads(prev["config"]), 0
            continue
        rho, secs = fit_score(cfg, seqs[tr][itr], y[tr][itr],
                              seqs[tr][iva], y[tr][iva])
        record(dict(stage="search", fold=fold, draw=i, spearman=rho,
                    is_published_config=(i == 0), seconds=secs,
                    config=json.dumps(cfg)))
        print(f"  fold {fold} draw {i:2d}: inner rho {rho:.4f}  ({secs/60:.1f} min)",
              flush=True)
        if rho > best:
            best, best_cfg, stale = rho, cfg, 0
        else:
            stale += 1
            if stale >= PATIENCE:
                print(f"  fold {fold}: no improvement in {PATIENCE}, stopping")
                break
    if ("final", fold, -1) not in seen:
        rho, secs = fit_score(best_cfg, seqs[tr], y[tr], seqs[va], y[va])
        record(dict(stage="final", fold=fold, draw=-1, spearman=rho,
                    is_published_config=(best_cfg == draws(TRIALS, fold)[0]),
                    seconds=secs, config=json.dumps(best_cfg)))
        print(f"fold {fold} FINAL: outer rho {rho:.4f}  ({secs/60:.1f} min)",
              flush=True)

f = done[done["stage"] == "final"]
if tuple(FOLDS) != (1, 2, 3, 4, 5):
    print(f"\nfolds {list(FOLDS)} of this session are in {OUT}; the other folds are in their own files: concatenate them (one header) into crisprhal_matched_folds_v2.csv")
if len(f) == 5:
    eff = done[done["stage"] == "search"].groupby("fold")["draw"].max() + 1
    print(f"\nmatched-search crisprHAL 2: mean rho {f['spearman'].mean():.4f} "
          f"(folds {', '.join(f'{v:.4f}' for v in f['spearman'])})")
    print(f"effective draws per fold: {eff.to_dict()}  (ceiling {TRIALS}; "
          f"SLICER's own search used 97-157/fold; GPU: {GPU_NAME})")
    print("16 Oct run (ceiling 12, patience 4): 0.6987 mean -- compare against that, not just against SLICER")
    print("SLICER tuned on the same folds: 0.7213 pooled out-of-fold")
    print("crisprHAL at its 10-draw search: 0.7040 pooled out-of-fold")

# --- cell 4: bring it home --------------------------------------------------
# Download crisprhal_matched_folds_v2.csv (printed as "resume file" above: Drive's rsi09 folder, or /content) and put it in results/ under
# that name (NOT over crisprhal_matched_folds.csv -- see the UPDATE note at the
# top). Check the "gpu" column is constant across the file before treating the
# run as apples-to-apples with itself.
#
# To use the new number instead of the 16 Oct one, that's a deliberate
# supersession, not an automatic one: update the filename in paper_numbers_D.py,
# report_checks_R6.py, report_checks_R7.py and controls/rederive.py (all of
# which currently read crisprhal_matched_folds.csv) and the citation in
# RESULTS.md, the same way the Noshay reimplementation's files were retired
# once its original-code run was accepted (EXTENSION_LOG #51).
#   python -m sgrna.compare.vs_crisprhal --condition paired        # re-run the paired bootstrap
# The pooled out-of-fold comparison needs per-guide predictions, so if the
# matched search wins, re-export them as preds_crisprhal_matched_fold*.csv
# (columns y,pred, one file per fold, validation rows in fold order) -- that is
# the format `vs_crisprhal --condition paired` reconstructs the alignment for.
