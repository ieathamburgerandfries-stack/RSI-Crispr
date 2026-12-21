# ============================================================================
# What a GPU buys: crisprHAL 2 and FACER-shaped trees on a Colab T4  --  ONE Colab cell: paste the whole file and run it.
#
# Runtime: GPU (Runtime -> Change runtime type -> T4). About 35 minutes (three fits of crisprHAL 2 take about 5.5 minutes each; set FIT_REPEATS = 0 below to skip them,
# and the run takes about 12 minutes). Nothing to upload: timing does not depend on the sequences, so the inputs are random 378-nt contexts and random labels.
#
# WHY. The cost section of the paper gives CPU times measured on a quiet laptop (one thread for scoring) and, separately, what a GPU changes. crisprHAL 2 is a network and
# meant for a GPU; FACER is a tree model whose features are built on the host. This file times, with every repeat kept (so a spread can be drawn, as for the CPU):
#   1. crisprHAL 2's shipped WT-SpCas9 network scoring 1, 100 and 10,000 guides on the T4: (a) from raw 378-nt contexts on the host (one-hot encoding, copy to the card,
#      forward pass, copy back: what a request costs), (b) with the encoded batch already on the card (forward pass only). Its Keras batch size is swept (32, 256, 1024,
#      2048) and the best is kept, so it is not penalised by Keras' default of 32.
#   2. FACER-shaped XGBoost models (default: 400 trees, depth 4, 300 columns; tuned: 4,000 trees, depth 5, 450 columns) scoring the same batch sizes on the T4 with the
#      matrix on the host or on the card, and on one CPU thread of this Colab machine. This is the forward pass only: FACER's features are built on the host CPU in
#      either case (0.08 ms per guide on the laptop, `cost_repeats_inference.csv`), so the card can only ever speed up the part that costs least.
#   3. fits: crisprHAL 2's published configuration (48 epochs, batch 1,024, 26,853 guides: the training part of FACER's cost fold) on the T4, and the two XGBoost shapes
#      on the T4 and on this machine's CPU threads.
#   4. cold start: a fresh interpreter to the first scored guide, the same three phases the laptop measures in `sgrna/cost/cost.py --what coldstart` -- importing the
#      library, loading the released artifact, and the first prediction -- timed from the parent, so interpreter start-up is inside the total. crisprHAL 2 is measured
#      twice on the same VM, once with the card visible and once with CUDA_VISIBLE_DEVICES emptied, because a T4 figure next to a laptop figure confounds the device with
#      the machine; the FACER-shaped stand-in on the same VM is the third reference. The child asserts that TensorFlow can see a GPU in the card's case and cannot in the
#      control's, so a driver that fell back to the CPU cannot be reported as the card. The page cache is dropped before every child where /proc allows it (Colab does),
#      and whether that succeeded is written into the row's placement, never pooled with a warm one.
# Scoring cost of a tree ensemble depends on the number of trees and their depth and not on the values, and so does the cost of a fixed number of epochs of a network, so
# random inputs are a fair stand-in for timing and say nothing about accuracy.
#
# AFTER IT RUNS: the cell downloads cost_gpu.csv (one row per repeat). Save it as results/cost_gpu.csv in the project; the cost figure and the audit read it.
# PARTS: PHASES_DEFAULT = "coldstart" below (or COST_PHASES=coldstart) runs only the cold start, a few minutes, and downloads cost_gpu_coldstart.csv instead, because
# a partial run must not replace the whole file. COST_COLD_REPS (default 20, the laptop's count) and COST_COLD_PURGE=0 are the other knobs.
# This file replaces colab/inference_bench_t4.py, inference_bench_onecore.py, facer_cpu_check.py and crisprhal_inference_bench.py (their medians stay in results/inference_*.csv).
# ============================================================================
import json, os, pathlib, shutil, subprocess, sys, textwrap, time
from collections import deque

FIT_REPEATS = 3
REPS = {1: 200, 100: 60, 10000: 30}                  # repeats per batch size
COLD_REPS = int(os.environ.get("COST_COLD_REPS", 20))        # fresh interpreters per cold-start case; 20 is what the laptop run of 21 December used
COLD_PURGE = os.environ.get("COST_COLD_PURGE", "1") != "0"   # drop the page cache before each child, as `cost.py --purge` does on the laptop
PHASES_DEFAULT = "inference,fit,coldstart"                   # <- set this to "coldstart" to measure only the cold start (a few minutes instead of 35)
PHASES = tuple(q for q in os.environ.get("COST_PHASES", PHASES_DEFAULT).split(",") if q)
DOWNLOAD = os.environ.get("COST_DOWNLOAD", "1") != "0"       # 0: print the csv as a gzip/base64 blob at the end instead of downloading it
SKIP = os.environ.get("COST_SKIP", "").split(",")            # "hal" or "xgb", as the worker reads it, so the parent's cold start honours the same switch
SMOKE = os.environ.get("COST_GPU_SMOKE") == "1"      # a few seconds on any machine, to check the file; the numbers it writes mean nothing
if SMOKE:
    REPS, FIT_REPEATS, COLD_REPS = {1: 2, 100: 2, 10000: 2}, 0, 2
HAL_DIR = os.environ.get("HAL_DIR", "/content/crisprHAL")
OUT = os.environ.get("COST_OUT", "/content/cost_gpu.csv")
if set(PHASES) != {"inference", "fit", "coldstart"}:              # a partial run gets its own name: merging would have it replace the full file
    OUT = OUT.replace(".csv", "_" + "_".join(PHASES) + ".csv")

if not os.path.isdir(HAL_DIR):
    subprocess.run(["git", "clone", "-q", "https://github.com/tbrowne5/crisprHAL.git", HAL_DIR], check=True)
if "google.colab" in sys.modules:
    subprocess.run([sys.executable, "-m", "pip", "install", "-q", "-U", "xgboost"], check=True)

WORKER = textwrap.dedent('''
    import contextlib, io, os, sys, time, json, csv, subprocess
    phase, HAL, OUT = os.environ["COST_PHASE"], os.environ["HAL_DIR"], os.environ["COST_OUT"]
    REPS = {int(k): v for k, v in json.loads(os.environ["COST_REPS"]).items()}
    FIT = int(os.environ["COST_FIT"]); SKIP = os.environ.get("COST_SKIP", "").split(",")
    os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")
    if phase == "inference":                                   # one host thread, for every library, before anything is imported
        for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "TF_NUM_INTRAOP_THREADS", "TF_NUM_INTEROP_THREADS", "VECLIB_MAXIMUM_THREADS"):
            os.environ[k] = "1"
    import numpy as np
    rows = []
    gpu_name = subprocess.run(["nvidia-smi", "--query-gpu=name,driver_version", "--format=csv,noheader"], capture_output=True, text=True).stdout.strip()
    has_gpu = bool(gpu_name)
    CARD = "T4" if has_gpu else "no GPU (smoke test)"            # what the rows are labelled with; the xgboost device falls back to the CPU without a card
    meta = dict(phase=phase, gpu=gpu_name or "none", cpu_count=os.cpu_count())

    def add(model, device, placement, what, batch, rep, value, unit):
        rows.append(dict(model=model, device=device, placement=placement, what=what, batch=batch, rep=rep, value=value, unit=unit))

    def timed(fn, reps):
        fn(); out = []
        for _ in range(reps):
            t = time.perf_counter(); fn(); out.append(time.perf_counter() - t)
        return out

    def best_batch_size(n, fn_of_bs):
        cands = sorted({min(n, b) for b in (32, 256, 1024, 2048)})
        return min(cands, key=lambda bs: float(np.median(timed(lambda: fn_of_bs(bs), 3 if n >= 10000 else 5))))

    rng = np.random.default_rng(41)

    def shaped_xgb(trees, depth, cols, n, device):
        import xgboost as xgb
        X = rng.normal(size=(n, cols)).astype(np.float32); w = rng.normal(size=cols)
        y = (X @ w + 0.5 * X[:, 0] * X[:, 1] + rng.normal(size=n)).astype(np.float32)
        return xgb.XGBRegressor(n_estimators=trees, learning_rate=0.05, max_depth=depth, subsample=0.8, colsample_bytree=0.8, tree_method="hist", random_state=41,
                                device=device if has_gpu else "cpu"), X, y

    SHAPES = (("FACER default shape", 400, 4, 300), ("FACER tuned shape", 4000, 5, 450))

    def write():
        with open(OUT, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["model", "device", "placement", "what", "batch", "rep", "value", "unit"]); w.writeheader(); w.writerows(rows)

    if phase == "inference":
        if "hal" not in SKIP:
            import tensorflow as tf
            sys.path.insert(0, HAL); cwd = os.getcwd(); os.chdir(HAL)
            from processing import processing
            os.chdir(cwd)
            tf.config.threading.set_intra_op_parallelism_threads(1); tf.config.threading.set_inter_op_parallelism_threads(1)
            meta["tf"] = tf.__version__; meta["tf_gpus"] = [g.name for g in tf.config.list_physical_devices("GPU")]
            h = tf.keras.models.load_model(HAL + "/models/WT-SPCAS9.keras", compile=False)
            L = h.input_shape[1]; proc = processing()
            ctx_all = np.array(["".join(rng.choice(list("ACGT"), L)) for _ in range(max(REPS))])
            X_all = proc.onehotencode(ctx_all)
            for n, reps in REPS.items():
                ctx = ctx_all[:n]
                bs = best_batch_size(n, lambda b: h.predict(proc.onehotencode(ctx), batch_size=b, verbose=0))
                for i, t in enumerate(timed(lambda: h.predict(proc.onehotencode(ctx), batch_size=bs, verbose=0), reps)):
                    add("crisprHAL 2", CARD, "raw contexts on host", "score", n, i, 1000 * t / n, "ms/guide")
                add("crisprHAL 2", CARD, "raw contexts on host", "best batch size", n, 0, bs, "guides")
                with tf.device("/GPU:0" if has_gpu else "/CPU:0"):
                    xt = tf.constant(X_all[:n])
                def fwd(b):
                    return tf.concat([h(xt[j:j + b], training=False) for j in range(0, n, b)], 0).numpy()
                bs2 = best_batch_size(n, fwd)
                for i, t in enumerate(timed(lambda: fwd(bs2), reps)):
                    add("crisprHAL 2", CARD, "encoded batch on the card", "forward", n, i, 1000 * t / n, "ms/guide")
                add("crisprHAL 2", CARD, "encoded batch on the card", "best batch size", n, 0, bs2, "guides")
                med = np.median([r["value"] for r in rows if r["placement"] == "raw contexts on host" and r["batch"] == n and r["unit"] == "ms/guide"])
                print(f"  crisprHAL 2, {n} guides: {med:.4f} ms/guide from raw contexts (batch size {bs}), best batch size on the card {bs2}", flush=True)
            write()
        if "xgb" not in SKIP:
            try:
                import cupy as cp
            except Exception:
                cp = None
            for lab, trees, depth, cols in SHAPES:
                m, X, y = shaped_xgb(trees, depth, cols, 20000, "cuda")
                m.set_params(n_jobs=2); m.fit(X, y)                        # fitted on the card, then scored where each row says
                bst = m.get_booster(); Xs = rng.normal(size=(max(REPS), cols)).astype(np.float32)
                for dev, place in (("cpu", "one CPU thread"), ("cuda", "matrix on host"), ("cuda", "matrix on the card")):
                    if dev == "cuda" and not has_gpu:
                        continue
                    if place == "matrix on the card" and cp is None:
                        continue
                    bst.set_param({"device": dev, "nthread": 1})
                    for n, reps in REPS.items():
                        if place == "matrix on the card":
                            bd = cp.asarray(Xs[:n])
                            def f():
                                bst.inplace_predict(bd); cp.cuda.Stream.null.synchronize()
                        else:
                            def f():
                                bst.inplace_predict(Xs[:n])
                        for i, t in enumerate(timed(f, reps)):
                            add(lab, CARD if dev == "cuda" else "Colab CPU", place, "forward", n, i, 1000 * t / n, "ms/guide")
                print(f"  {lab}: scored", flush=True)
            write()
    else:
        n_train = 26853
        if "xgb" not in SKIP:
            for lab, trees, depth, cols in SHAPES:
                for dev, place in (("cuda", CARD), ("cpu", "Colab CPU, all threads")):
                    reps = (max(FIT, 1) if dev == "cuda" else (2 if trees == 400 else 1)) if FIT else 1
                    for i in range(reps):
                        m, X, y = shaped_xgb(trees, depth, cols, n_train, dev); m.set_params(n_jobs=os.cpu_count() if dev == "cpu" else 1)
                        t0 = time.perf_counter(); m.fit(X, y); t = time.perf_counter() - t0
                        add(lab, place, "synthetic matrix", "fit", n_train, i, t, "s")
                    print(f"  {lab} fit on {place}: {np.median([r['value'] for r in rows if r['model'] == lab and r['device'] == place]):.1f} s", flush=True)
            write()
        if FIT and "hal" not in SKIP:
            import tensorflow as tf
            sys.path.insert(0, HAL); cwd = os.getcwd(); os.chdir(HAL)
            from models import models, modelVersionDefaultEpochs
            from processing import processing
            os.chdir(cwd)
            meta["tf"] = tf.__version__; meta["tf_gpus"] = [g.name for g in tf.config.list_physical_devices("GPU")]
            proc = processing(); epochs = modelVersionDefaultEpochs["WT-SPCAS9"]
            for i in range(FIT):
                tf.keras.backend.clear_session(); tf.keras.utils.set_random_seed(41 + i)
                ctx = np.array(["".join(rng.choice(list("ACGT"), 378)) for _ in range(n_train)])
                X = proc.onehotencode(ctx); y = rng.normal(size=n_train)
                said = io.StringIO()    # crisprHAL's constructor prints a banner and blank lines per fit: keep what it says only if it holds an error
                with contextlib.redirect_stdout(said):
                    m = models("WT-SPCAS9", summary=False)
                if "ERROR" in said.getvalue():
                    raise RuntimeError(said.getvalue().strip())
                t0 = time.perf_counter(); m.train(X, y, epochs=epochs, batch_size=1024, verbose=0); t = time.perf_counter() - t0
                add("crisprHAL 2", CARD, "synthetic contexts", "fit", n_train, i, t, "s")
                print(f"  crisprHAL 2 fit {i + 1}/{FIT}: {t / 60:.2f} min", flush=True)
                write()
    write()
    print("META" + json.dumps(meta))
''')

open("_cost_worker.py", "w").write(WORKER)

# ---------------------------------------------------------------------------------------------------------------- the cold start: one fresh interpreter per repetition
# The child is `sgrna/cost/cost.py`'s `_COLD_HAL` and `_COLD["xgb"]` bodies, phase for phase, so the two machines' rows mean the same thing: numpy is imported before the
# clock (the parent's total covers it, as a user waits for it too), then the library, then the released artifact, then one prediction on a single zero row.
COLD_CHILD = textwrap.dedent('''
    import json, os, sys, time
    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "3"
    kind, art, hal = os.environ["COLD_KIND"], os.environ["COLD_ART"], os.environ["HAL_DIR"]
    want_gpu = os.environ["COLD_WANT_GPU"] == "1"
    import numpy as np
    if kind == "hal":
        _t = time.time()
        sys.path.insert(0, hal)                      # the released file's custom objects resolve out of crisprHAL's own repository
        import tensorflow as tf
        import keras
        tf.config.threading.set_intra_op_parallelism_threads(1)
        tf.config.threading.set_inter_op_parallelism_threads(1)
        t_import = time.time() - _t
        seen = [d.name for d in tf.config.list_physical_devices("GPU")]
        if want_gpu and not seen:
            raise SystemExit("COLD: TensorFlow sees no GPU, and this case is the card's -- a CPU number must not be filed as the card's")
        if not want_gpu and seen:
            raise SystemExit("COLD: TensorFlow still sees " + str(seen) + ", and this case is the CPU control")
        _t = time.time()
        model = keras.models.load_model(art, compile=False)
        t_load = time.time() - _t
        shape = (1,) + tuple(int(d) for d in model.input_shape[1:])
        X = np.zeros(shape, dtype=np.float32)
        _t = time.time()
        pred = float(np.ravel(model.predict(X, verbose=0))[0])
        t_first = time.time() - _t
        nf = int(np.prod(shape[1:]))
        dev = ",".join(seen) or "cpu"
    else:
        _t = time.time()
        import xgboost as xgb
        t_import = time.time() - _t
        _t = time.time()
        m = xgb.Booster(); m.load_model(art)
        t_load = time.time() - _t
        nf = int(m.num_features())
        X = np.zeros((1, nf), dtype=np.float32)
        _t = time.time()
        pred = float(np.ravel(m.predict(xgb.DMatrix(X)))[0])
        t_first = time.time() - _t
        dev = "cpu"
    assert np.isfinite(pred), "the first prediction is not finite"
    print("COLD" + json.dumps(dict(t_import_s=round(t_import, 4), t_load_s=round(t_load, 4), t_first_s=round(t_first, 4),
                                   n_features=nf, artifact_mb=round(os.path.getsize(art) / 1e6, 3), device_seen=dev)))
''')


def _drop_caches():
    """Drop the page cache, so the next child reads its libraries from disk. True if it worked; the caller records which."""
    try:
        subprocess.run(["sync"], check=True, timeout=60)
        with open("/proc/sys/vm/drop_caches", "w") as f:    # Colab runs as root; a laptop without /proc or without root returns False
            f.write("3\n")
        return True
    except Exception:
        return False


def cold_phase(out):
    """crisprHAL 2 from a fresh interpreter, on the card and with the card hidden, plus a FACER-shaped stand-in on the same VM."""
    import csv as _csv
    open("_cold_child.py", "w").write(COLD_CHILD)
    gpu_name = subprocess.run(["nvidia-smi", "--query-gpu=name", "--format=csv,noheader"], capture_output=True, text=True).stdout.strip() \
        if shutil.which("nvidia-smi") else ""
    card = (gpu_name.splitlines() or [""])[0].replace("Tesla ", "").strip() or ""
    hal_art = os.path.join(HAL_DIR, "models", "WT-SPCAS9.keras")
    cases = []
    if "hal" not in SKIP:
        if card:
            cases.append(("crisprHAL 2", "hal", hal_art, True, card, "fresh interpreter on the card"))
        else:
            print("  no card: the GPU case is skipped, and only the CPU control runs", flush=True)
        cases.append(("crisprHAL 2", "hal", hal_art, False, "CPU of the same VM", "fresh interpreter, GPU hidden"))
    if "xgb" not in SKIP:
        try:
            import xgboost as _xgb                                  # a stand-in of the shipped shape, as `_cold_surrogates` builds LightGBM's and CatBoost's
            import numpy as _np
            _rng = _np.random.default_rng(41)
            _X = _rng.normal(size=(2000, 450)).astype(_np.float32); _w = _rng.normal(size=450)
            _y = (_X @ _w + _rng.normal(size=2000)).astype(_np.float32)
            _m = _xgb.XGBRegressor(n_estimators=4000, learning_rate=0.05, max_depth=5, subsample=0.8, colsample_bytree=0.8,
                                   tree_method="hist", random_state=41, device="cpu", n_jobs=os.cpu_count())
            _m.fit(_X, _y)
            _art = os.path.join(os.path.dirname(out) or ".", "facer_tuned_shape.ubj")
            _m.get_booster().save_model(_art)
            print(f"  FACER tuned stand-in: 4,000 trees on 450 columns, {os.path.getsize(_art) / 1e6:.2f} MB", flush=True)
            cases.append(("FACER tuned shape", "xgb", _art, False, "CPU of the same VM", "fresh interpreter"))
        except Exception as e:
            print(f"  no xgboost on this machine, so the FACER stand-in is skipped ({type(e).__name__})", flush=True)

    rows = []
    for model, kind, art, want_gpu, device, place in cases:
        print(f"  {model} [{place}] ...", flush=True)
        for rep in range(COLD_REPS):
            purged = _drop_caches() if COLD_PURGE else False
            if COLD_PURGE:
                time.sleep(1.0)                                     # the purge and the kernel settling afterwards stay outside the clock
            env = {**os.environ, "COLD_KIND": kind, "COLD_ART": art, "HAL_DIR": HAL_DIR,
                   "COLD_WANT_GPU": "1" if want_gpu else "0", "TF_CPP_MIN_LOG_LEVEL": "3"}
            if not want_gpu:
                env["CUDA_VISIBLE_DEVICES"] = ""
            t0 = time.perf_counter()
            r = subprocess.run([sys.executable, "_cold_child.py"], env=env, text=True, capture_output=True)
            total = time.perf_counter() - t0
            line = next((q for q in r.stdout.splitlines() if q.startswith("COLD")), None)
            if r.returncode != 0 or line is None:
                print("    FAILED:", (r.stdout + r.stderr).strip()[-600:], flush=True)
                continue
            got = json.loads(line[4:])
            tag = place + (", purged cache" if purged else ", warm cache")
            for what, value in (("import", got["t_import_s"]), ("load", got["t_load_s"]),
                                ("first call", got["t_first_s"]), ("total", round(total, 3))):
                rows.append(dict(model=model, device=device, placement=tag, what="cold start: " + what,
                                 batch=1, rep=rep, value=value, unit="s"))
            print(f"    import {got['t_import_s']:.2f} s, load {got['t_load_s']:.2f} s, first call {got['t_first_s']:.2f} s, "
                  f"{total:.2f} s from a cold interpreter" + ("" if purged else " on a warm cache"), flush=True)
    with open(out, "w", newline="") as f:
        w = _csv.DictWriter(f, fieldnames=["model", "device", "placement", "what", "batch", "rep", "value", "unit"])
        w.writeheader(); w.writerows(rows)
    return {"gpu": gpu_name, "cpu_count": os.cpu_count(), "cold_reps": COLD_REPS, "purge_asked": COLD_PURGE}


meta, parts = {}, []
for phase in PHASES:
    print(f"phase: {phase} ...", flush=True)
    out = f"cost_gpu_{phase}.csv"
    if phase == "coldstart":
        meta[phase] = cold_phase(out)
        parts.append(out)
        continue
    env = {**os.environ, "COST_PHASE": phase, "HAL_DIR": HAL_DIR, "COST_OUT": out, "COST_REPS": json.dumps(REPS), "COST_FIT": str(FIT_REPEATS), "TF_CPP_MIN_LOG_LEVEL": "3"}
    p = subprocess.Popen([sys.executable, "_cost_worker.py"], env=env, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    tail = deque(maxlen=40)
    for line in p.stdout:
        tail.append(line.rstrip())
        if line.startswith("META"):
            meta[phase] = json.loads(line[4:])
        elif line.startswith("  "):
            print(line.rstrip(), flush=True)
    if p.wait() != 0:
        print("FAILED", phase, "\n".join(tail)); continue
    parts.append(out)

import pandas as pd
if parts:
    d = pd.concat([pd.read_csv(q) for q in parts], ignore_index=True)
    d["gpu"] = next((m["gpu"] for m in meta.values() if m.get("gpu")), "")
    d["session"] = time.strftime("%Y-%m-%d %H:%M")
    d.to_csv(OUT, index=False)
    json.dump(meta, open(OUT.replace(".csv", "_machine.json"), "w"), indent=1)
    per_guide = d[d.unit == "ms/guide"]
    if len(per_guide):
        g = per_guide.groupby(["model", "device", "placement", "batch"]).value.agg(["count", "median", lambda x: x.quantile(0.025), lambda x: x.quantile(0.975)])
        g.columns = ["repeats", "median", "q025", "q975"]
        print("\nms per guide (every repeat is in the csv):"); print(g.round(4).to_string())
    fit = d[(d.unit == "s") & (d.what == "fit")]
    if len(fit):
        f = fit.groupby(["model", "device"]).value.agg(["count", "median", "min", "max"]); print("\nfit seconds:"); print(f.round(1).to_string())
    cold = d[d.what.str.startswith("cold start")]
    if len(cold):
        c = cold.groupby(["model", "device", "placement", "what"]).value.agg(["count", "median", "min", "max"])
        print("\ncold start, seconds (one fresh interpreter per repeat; the total is timed from the parent):"); print(c.round(3).to_string())
    print("\nmachine:", json.dumps(meta))
    if DOWNLOAD and "google.colab" in sys.modules:
        from google.colab import files
        files.download(OUT)
    elif not DOWNLOAD:                                      # COST_DOWNLOAD=0: print the file instead of downloading it, so a reader with no file access can rebuild it
        import base64, gzip
        print("\nBEGIN_CSV_GZ_B64")
        print(base64.b64encode(gzip.compress(pathlib.Path(OUT).read_bytes())).decode())
        print("END_CSV_GZ_B64")
    print(f"\nwrote {OUT}")
