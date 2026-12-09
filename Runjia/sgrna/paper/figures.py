"""The paper's figures, every one drawn from a stored result file.

Six figures carry the paper, and four more are available but not drawn by default. A figure is here only when it does something the
paper's tables cannot: show a shape (a decay, a plateau, a curve), or show a result the text states without evidence beside it.

  fig1_reach          replaces Table 4 and gives Table 5 its evidence: the gain left when the flank is read from DNA a given distance
                      away (1 bp to 1 Mb) and the window-length sweep, where the 150-500 nt plateau the text claims is visible
  fig2_signal         the step at the AT-rich end, which the text states as two numbers and no table carries, and the same dependence
                      split by the base at guide position 20
  fig3_accuracy_cost  what Tables 10 and 11 say together: accuracy against the cost of one prediction, and the size on disk
  fig4_labels         how many labelled guides each model needs -- in the project's results, in the paper nowhere
  fig5_ceiling        what the screen's own replicate agreement allows any model to reach, against what the models reach. This is a
                      claim the paper does not yet make
  figA1_composition   which composition carries the signal and how finely the flank has to be described (appendix)

  extra_transfer, extra_rule, extra_width, extra_cost are drawn only with `--fig extra` or by name: findings of
  `PROGRESS_REPORT.md` that the current paper does not report, kept here so they do not have to be rebuilt.

ACS graphics specifications are applied throughout (JACS author guidelines): single column <= 3.33 in, double column <= 7.0 in, depth
<= 9.167 in, sans-serif lettering >= 7 pt, no rule thinner than 0.5 pt, vector PDF with a 600 dpi PNG beside it, RGB, and every figure
legible without colour -- marker shape and line style carry identity alongside hue. Colour follows the project's data-viz procedure:
assigned by the job (categorical / sequential / diverging), validated rather than eyeballed, thin marks, recessive chrome, no dual
axes, no rainbow ramps, no hue at a diverging midpoint.

    python -m sgrna.paper.figures --fig all

Run:
    ./run_ext.sh sgrna.paper.figures                      # the six paper figures
    ./run_ext.sh sgrna.paper.figures --fig reach,cost     # some of them, by key
    ./run_ext.sh sgrna.paper.figures --fig all            # the paper set and the four extras

Flags:
    --fig KEYS    which figures to draw: `paper` (default, the six above), `extra` (the four others), `docs` (the pipeline
                  flowchart `CODE_MAP.md` embeds), `all`, or comma-separated keys of `FIGS`: reach, signal, accuracy_cost, labels,
                  ceiling, composition, transfer, rule, width, cost, pipeline

Reads:   results/ -- flank_scale.csv, flank_reach_retention.csv, flank_window_tune.csv (optional), signal_decile.csv, signal_slope.csv,
         novel_resolution.csv (reach, signal, composition); crisprhal_gene_grouped_3seeds.csv, boostmec_released.csv,
         gene_grouped_facer_3seeds.csv, cost_repeats_inference.csv, model_size.csv (accuracy_cost, ceiling); data_efficiency.csv,
         sample_complexity.csv (labels); eukaryote_transfer.csv, transfer_to_ecoli.csv, transfer_vs_crisprhal_kingdom.csv,
         eukaryote_contrast_g_minus_t.csv (transfer, rule); crisprhal_wide_window_folds.csv, headtohead.csv (width); cost_gpu.csv,
         cost_repeats_fit.csv (cost). The ceiling figure also reads the screen's raw counts from `config.EXTERNAL`
         (crisprHAL/rawData/E_coli_WTSpCas9_counts.tsv), the one input outside this repository.
Writes:  results/figures/<name>.pdf and results/figures/<name>.png (600 dpi) for each figure drawn, and results/figure_manifest.csv
         (one row per figure drawn: name, width and height in inches).

Provides: `PAPER`, `EXTRA` and `DOCS` list the three groups by key; `FIGS` maps every key to its drawing function, each of which draws, saves and
  returns its manifest row; `_style`, `_save`, `_panel` and the palette are the house style, imported by nothing else now that the ACS
  set is retired (`archive/figures_acs.py`); `main(argv=None)` is the command above.
"""
from __future__ import annotations

import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from sgrna import config

from ..common import OUT

FIGDIR = OUT / "figures"
FIGDIR.mkdir(parents=True, exist_ok=True)

SINGLE, DOUBLE = 3.33, 7.00                  # inches
# categorical slots 1-2 of the validated palette; both clear 3:1 on a light surface
BLUE, ORANGE = "#2a78d6", "#eb6834"
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e4e1"
# diverging: blue <-> red with a neutral GREY midpoint (never a hue at the middle)
DIVERGING = LinearSegmentedColormap.from_list(
    "bwr_acs", ["#104281", "#2a78d6", "#9ec5f4", "#f0efec", "#f3a3a2", "#e34948", "#8f1f1f"])


def _style():
    plt.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7.5,
        "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
        "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "xtick.major.size": 2.2, "ytick.major.size": 2.2, "xtick.direction": "out",
        "ytick.direction": "out", "lines.linewidth": 0.9, "lines.markersize": 3.4,
        "axes.edgecolor": INK2, "axes.labelcolor": INK, "text.color": INK,
        "xtick.color": INK2, "ytick.color": INK2,
        "axes.spines.top": False, "axes.spines.right": False,
        "grid.color": GRID, "grid.linewidth": 0.4, "grid.linestyle": "-",
        "legend.frameon": False, "figure.dpi": 150, "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02, "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def _panel(ax, letter, dx=-0.17, dy=1.06):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=8.5, fontweight="bold",
            va="top", ha="left", color=INK)


def _save(fig, name):
    for ext, kw in (("pdf", {}), ("png", {"dpi": 600})):
        fig.savefig(FIGDIR / f"{name}.{ext}", **kw)
    plt.close(fig)
    w, h = fig.get_size_inches()
    assert w <= DOUBLE + 1e-6, f"{name}: {w:.2f} in exceeds the 7.0 in double-column limit"
    assert h <= 9.167, f"{name}: {h:.2f} in exceeds the 9.167 in depth limit"
    print(f"  {name}: {w:.2f} x {h:.2f} in -> pdf + 600 dpi png", flush=True)
    return dict(figure=name, width_in=round(float(w), 3), height_in=round(float(h), 3))


R = OUT
LABEL = {"chari2015Train293T": "Chari 293T", "doench2014-Hs": "Doench 2014 Hs", "doench2014-Mm": "Doench 2014 Mm", "doench2016_hg19": "Doench 2016",
         "hart2016-Hct1161lib1Avg": "Hart HCT116", "hart2016-HelaLib1Avg": "Hart HeLa", "morenoMateos2015": "Moreno-Mateos zf",
         "wang2015_hg19": "Wang 2015", "xu2015TrainHl60": "Xu HL60", "xu2015TrainKbm7": "Xu KBM7", "xu2015TrainMEsc": "Xu mESC", "E. coli": "E. coli"}
GREEN = "#3a9a5b"


def _clean(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="y", color=GRID, lw=0.5)
    ax.set_axisbelow(True)


def _sd_bars(ax, x, y, e, color, marker, label, **kw):
    ax.errorbar(x, y, yerr=e, color=color, marker=marker, ms=3.4, lw=0.9, capsize=1.6, elinewidth=0.6, label=label, **kw)


# ------------------------------------------------------------------------------------------------ Figure 1: reach
def _all_seed_gains(part):
    """Gain over the 20-mer per arm of one part of `flank_scale.csv`, paired by (seed, fold) over every seed the arm has: mean and sd over its folds (15 for the arms of `reach` and the aligned family)."""
    fr = pd.read_csv(R / "flank_scale.csv")
    base = fr[fr.arm == "base"].set_index(["seed", "fold"]).rho
    rows = []
    for arm, g in fr[fr.part == part].groupby("arm", sort=False):
        g = g.set_index(["seed", "fold"])
        d = g.rho - base.reindex(g.index)
        rows.append(dict(arm=arm, gain=float(d.mean()), gain_sd_over_folds=float(d.std(ddof=1)), n_folds=len(d)))
    return pd.DataFrame(rows)


def _tune_symmetric_gains():
    """Gain over the 20-mer of the symmetric arms (same window on both sides) that the `asymmetric` part of `flank_scale.py` added to its first sweep; seed 41, five folds."""
    f = R / "flank_window_tune.csv"
    if not f.exists():
        return pd.DataFrame(columns=["arm", "gain", "gain_sd_over_folds", "W"])
    t = pd.read_csv(f)
    t = t[t.seed == 41]
    base = t[t.arm == "base"].set_index("fold").rho
    rows = []
    for arm, g in t[(t.arm != "base") & (t.up == t.down)].groupby("arm", sort=False):
        d = g.drop_duplicates("fold").set_index("fold").rho - base
        rows.append(dict(arm=f"gc W={int(g.up.iloc[0])}", gain=float(d.mean()), gain_sd_over_folds=float(d.std(ddof=1)), W=float(g.up.iloc[0])))
    return pd.DataFrame(rows)


def fig_reach():
    _style()
    fig, ax = plt.subplots(1, 2, figsize=(DOUBLE * 0.92, 2.25))
    d15 = _all_seed_gains("displacement")                                # both panels: seeds 41 to 43, 15 folds; the aligned family is the arm `family A shifted 0`
    al15 = d15[d15.arm == "family A shifted 0"].iloc[0]
    full15 = float(al15.gain)
    r = _all_seed_gains("reach")                                         # the flank cut from the genome at the exact offset, one step per decade from 1 bp to 1 Mb
    r["shift"] = r.arm.str.extract(r"(\d+)$").astype(float)
    r = r.sort_values("shift")
    x0 = 0.3                                                             # where the aligned family is drawn on the logarithmic axis
    xr = np.concatenate([[x0], r["shift"]])
    _sd_bars(ax[0], xr, np.concatenate([[full15], r.gain]), np.concatenate([[float(al15.gain_sd_over_folds)], r.gain_sd_over_folds]), BLUE, "o", None)
    ax[0].axhline(0, color=INK2, lw=0.5)
    ax[0].set_xscale("log")
    ax[0].set_xticks([x0, 1, 10, 100, 1000, 1e4, 1e5, 1e6])
    ax[0].set_xticklabels(["0\n(aligned)", "1 bp", "10 bp", "100 bp", "1 kb", "10 kb", "100 kb", "1 Mb"], fontsize=6.0)
    ax[0].set_xlabel("distance from the guide to the DNA its flank features are read from", fontsize=6.6)
    ax[0].set_ylabel("gain in ρ over the 20-mer alone")
    ax[0].annotate(f"aligned: +{full15:.3f}", (x0, full15), xytext=(0.5, full15 + 0.004), fontsize=6.5, color=INK)
    sec = ax[0].secondary_yaxis("right", functions=(lambda g: 100 * g / full15, lambda q: q * full15 / 100))   # the same gain as a share of the aligned gain: the retention
    sec.set_ylabel("share of the aligned gain kept (%)", fontsize=6.6)
    sec.tick_params(labelsize=6.0)
    _clean(ax[0])
    w = _all_seed_gains("window")                                        # panel b: the 14 GC windows on seeds 41 to 43, 15 folds each (three seeds since 7 December)
    w["W"] = w.arm.str.extract(r"W=(\d+)").astype(float)
    wt = _tune_symmetric_gains()                                         # any finer window of the asymmetric *search* grid that part `window` does not hold on
    wt = wt[~wt.W.isin(w[w.arm.str.startswith("gc ")].W)].sort_values("W")   # three seeds: drawn open, since those cells are seed 41 alone. Empty since 7 December
    q = w[w.arm.str.startswith("gc ")].sort_values("W")
    _sd_bars(ax[1], q.W, q.gain, q.gain_sd_over_folds, BLUE, "o", "GC of each side, 2 columns (15 folds)")
    if len(wt):
        _sd_bars(ax[1], wt.W, wt.gain, wt.gain_sd_over_folds, BLUE, "o", "the search grid's finer windows (seed 41)", mfc="white", ls="none")
    ax[1].axhline(full15, color=INK2, lw=0.6, ls=(0, (4, 2)))
    ax[1].text(11, full15 + 0.004, f"full family A, 348 columns: +{full15:.3f}", fontsize=6.3, color=INK2)
    ax[1].set_xscale("log")
    ax[1].set_xticks([10, 25, 50, 100, 250, 500, 1000, 2000, 5000])
    ax[1].set_xticklabels(["10", "25", "50", "100", "250", "500", "1k", "2k", "5k"])
    ax[1].set_xlabel("window length on each side of the protospacer (nt)")
    ax[1].set_ylabel("gain in ρ over the 20-mer alone")
    ax[1].legend(frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.9), fontsize=6.3)
    _clean(ax[1])
    _panel(ax[0], "a")
    _panel(ax[1], "b")
    fig.tight_layout()
    return _save(fig, "fig1_reach")


# ------------------------------------------------------------------------------------------------ Figure 2: the signal
def fig_signal():
    _style()
    dec = pd.read_csv(R / "signal_decile.csv")
    sl = pd.read_csv(R / "signal_slope.csv")
    fig, ax = plt.subplots(1, 2, figsize=(DOUBLE * 0.72, 2.25))
    ax[0].errorbar(dec.decile, dec.mean_label, yerr=[dec.mean_label - dec.lo, dec.hi - dec.mean_label], color=BLUE, marker="o", ms=3.4, lw=0.9, capsize=1.6, elinewidth=0.6)
    ax[0].axhline(0, color=INK2, lw=0.5)
    ax[0].set_xticks(range(1, 11))
    ax[0].set_xlabel("decile of flank GC (1 = most AT-rich)")
    ax[0].set_ylabel("mean cutting score")
    ax[0].annotate(f"{dec.mean_label.iloc[0]:.2f}".replace("-", "−"), (1, dec.mean_label.iloc[0]), xytext=(1.5, dec.mean_label.iloc[0] + 0.15), fontsize=6.5)
    _clean(ax[0])
    cols = {"A": BLUE, "C": GREEN, "G": ORANGE, "T": INK2}
    mk = {"A": "o", "C": "^", "G": "s", "T": "D"}
    for b in "ACGT":
        q = sl[sl.base == b]
        r = q.iloc[0]
        ax[1].plot(q.flank_gc, q.mean_label, color=cols[b], marker=mk[b], ms=3.2, lw=0.9)
        ax[1].text(q.flank_gc.iloc[-1] + 0.004, q.mean_label.iloc[-1], f"{b}  (ρ {r.spearman:.2f})", color=cols[b] if b != "T" else INK, fontsize=6.3, va="center")
    ax[1].set_xlim(0.41, 0.66)
    ax[1].set_xlabel("flank GC (quintile means)")
    ax[1].set_ylabel("mean cutting score")
    ax[1].set_title("by the base at guide position 20", fontsize=6.4)
    _clean(ax[1])
    for a, l, dx in zip(ax, "ab", (-0.17, -0.17)):
        _panel(a, l, dx=dx)
    fig.tight_layout()
    return _save(fig, "fig2_signal")


# ------------------------------------------------------------------------------------------------ Figure 3: transfer
def fig_composition():
    """Appendix Figure A1: which composition works (a), how finely the flank must be described (b)."""
    _style()
    fr = pd.read_csv(R / "flank_scale.csv")                              # every arm on three seeds since 7 December: 15 folds a point
    base = fr[fr.arm == "base"].set_index(["seed", "fold"]).rho

    def curve(prefix, parts):
        rows = []
        for arm, g in fr[fr.part.isin(parts) & fr.arm.str.startswith(prefix + " W=")].groupby("arm", sort=False):
            dd = (g.set_index(["seed", "fold"]).rho - base).dropna()
            rows.append((float(arm.split("W=")[1]), float(dd.mean()), float(dd.std(ddof=1))))
        return pd.DataFrame(sorted(rows), columns=["W", "gain", "sd"])

    gc = curve("gc", ("window",))                                        # the 14 windows now live in part `window` itself
    fig, ax = plt.subplots(1, 2, figsize=(DOUBLE * 0.72, 2.3), gridspec_kw=dict(width_ratios=[1.25, 1]))
    for name, dfc, col, mk in (("GC (C+G against A+T): 2 columns", gc, BLUE, "o"), ("purine (A+G against C+T): 2 columns", curve("purine", ("partition",)), ORANGE, "s"),
                               ("amino (A+C against G+T): 2 columns", curve("amino", ("partition",)), GREEN, "^"), ("A, C, G, T separately: 8 columns", curve("base4", ("window",)), INK2, "D")):
        _sd_bars(ax[0], dfc.W, dfc.gain, dfc.sd, col, mk, name)
    ax[0].axhline(0, color=INK2, lw=0.5)
    ax[0].set_xscale("log")
    ax[0].set_xticks([10, 50, 250, 1000, 5000])
    ax[0].set_xticklabels(["10", "50", "250", "1k", "5k"])
    ax[0].set_xlabel("window length on each side (nt)")
    ax[0].set_ylabel("gain in ρ over the 20-mer alone")
    ax[0].legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 0.06), fontsize=5.6, handlelength=1.6)
    _clean(ax[0])
    res = pd.read_csv(R / "novel_resolution.csv").set_index("arm")
    pts = sorted((int(a.split()[2]), float(res.loc[a, "rho"]), float(res.loc[a, "sd"])) for a in res.index if "binned" in a)
    n, r, e = (np.array(z) for z in zip(*pts))
    ax[1].errorbar(n, r, yerr=e, color=BLUE, marker="o", ms=3, lw=0.9, capsize=1.6, elinewidth=0.6)
    ref = float(res.loc["base + family A comp block (24 cols)", "rho"])
    ax[1].axhline(ref, color=INK2, lw=0.6, ls=(0, (3, 2)))
    ax[1].text(n[-1], 0.6415, "dashed: the 24 columns of the model (0.673)", fontsize=5.6, color=INK2, va="bottom", ha="right")
    ax[1].set_xscale("log")
    ax[1].set_xticks(n)
    ax[1].get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax[1].set_xlabel("columns (GC, purine; equal bins of the kb)")
    ax[1].set_ylabel("Spearman ρ")
    _clean(ax[1])
    for a, l, dx in zip(ax, "ab", (-0.2, -0.2)):
        _panel(a, l, dx=dx)
    fig.tight_layout()
    return _save(fig, "figA1_composition")


# ---------------------------------------------------------------- Figure 3: accuracy against cost


def fig_accuracy_cost():
    """Figure 3: Tables 10 and 11 in one picture -- what each predictor scores against what one prediction costs, and what the fitted
    model occupies. Accuracy is the mean over the 15 whole-gene folds of `_fold_scores` with the sd over those folds; cost is the median
    over the repeats of `cost_repeats_inference.csv` at the batch of 100 guides and the single CPU thread the paper's table reports,
    with a 95% bootstrap interval; size is the fitted model on disk from `model_size.csv`."""
    _style()
    sc = _fold_scores()
    inf = pd.read_csv(R / "cost_repeats_inference.csv")
    sz = pd.read_csv(R / "model_size.csv").set_index("model").bytes_file
    SIZE_NAME = {"FACER default": "FACER default", "FACER tuned": "FACER tuned", "crisprHAL 2": "crisprHAL 2", "BoostMEC": "BoostMEC (released)"}
    order = [("FACER default", BLUE, "o"), ("FACER tuned", GREEN, "s"), ("crisprHAL 2", ORANGE, "D"), ("BoostMEC", PURPLE, "^")]
    fig, ax = plt.subplots(1, 2, figsize=(DOUBLE * 0.88, 2.5), gridspec_kw=dict(width_ratios=[1.45, 1]))
    cost = {}
    for name, colour, marker in order:
        med, lo, hi = _median_ci(inf[(inf.model == name) & (inf.batch == 100)].ms_per_guide.to_numpy())
        cost[name] = med
        y, e = float(sc[name].mean()), float(sc[name].std(ddof=1))
        ax[0].errorbar([med], [y], xerr=[[med - lo], [hi - med]], yerr=[[e], [e]], color=colour, marker=marker,
                       ms=4.4, lw=0, elinewidth=0.7, capsize=1.5, zorder=3)
        dx, ha = (7, "left") if name != "crisprHAL 2" else (-7, "right")
        ax[0].annotate(name, (med, y), textcoords="offset points", xytext=(dx, -0.5), fontsize=6.3, color=colour, va="center", ha=ha)
    ax[0].set_xscale("log")
    ax[0].set_xlabel("cost of one prediction (ms per guide, batch of 100, one CPU thread)")
    ax[0].set_ylabel("Spearman ρ, 15 whole-gene folds")
    ax[0].grid(axis="y", color=GRID, lw=0.5)
    ax[0].set_axisbelow(True)
    ax[0].set_xlim(cost["FACER default"] / 3.2, cost["crisprHAL 2"] * 3.2)
    ahead = int((sc["FACER default"] > sc["crisprHAL 2"]).sum())
    ax[0].text(0.02, 0.06, f"the frozen baseline is {cost['crisprHAL 2'] / cost['FACER default']:.0f}× cheaper per guide than\n"
                           f"crisprHAL 2, and ahead of it on {ahead} of the {len(sc['crisprHAL 2'])} folds",
               transform=ax[0].transAxes, fontsize=6.3, color=INK2, va="bottom")
    _panel(ax[0], "a", dx=-0.14)
    x = np.arange(len(order))
    ax[1].bar(x, [sz[SIZE_NAME[n]] / 1e6 for n, _, _ in order], color=[c for _, c, _ in order], width=0.62, linewidth=0)
    for xi, (name, _, _) in zip(x, order):
        ax[1].text(xi, sz[SIZE_NAME[name]] / 1e6 * 1.12, f"{sz[SIZE_NAME[name]] / 1e6:.1f}", ha="center", fontsize=6.3)
    ax[1].set_yscale("log")
    ax[1].set_xticks(x)
    ax[1].set_xticklabels([n.replace("FACER ", "FACER\n") for n, _, _ in order], fontsize=6.2)
    ax[1].set_ylabel("fitted model on disk (MB, log scale)")
    ax[1].grid(axis="y", color=GRID, lw=0.5)
    ax[1].set_axisbelow(True)
    _panel(ax[1], "b", dx=-0.22)
    fig.tight_layout(w_pad=1.4)
    return _save(fig, "fig3_accuracy_cost")


# ---------------------------------------------------------------- Figure 4: labels needed


def fig_labels():
    """Figure 4: how many labelled guides each model needs. Five training sizes on the paper's own whole-gene folds (seed 41, five
    folds): FACER at the frozen baseline and at the tuned settings (`data_efficiency.csv`) against crisprHAL 2 at its published
    configuration on the same folds (`sample_complexity.csv`). The dashed line is crisprHAL 2 trained on the whole pool; the marker on
    the tuned curve is where it reaches that score, interpolated between the two sizes that bracket it."""
    _style()
    de = pd.read_csv(R / "data_efficiency.csv")
    hal = pd.read_csv(R / "sample_complexity.csv")
    hal = hal[(hal.model == "crisprHAL 2") & (hal.seed == 41)]
    series = [("FACER tuned", de[de.arm == "tuned d099x"], GREEN, "s"),
              ("FACER, frozen baseline", de[de.arm == "champion"], BLUE, "o"),
              ("crisprHAL 2", hal.rename(columns={"spearman": "rho"}), ORANGE, "D")]
    fig, ax = plt.subplots(figsize=(SINGLE * 1.42, 2.35))
    for label, d, colour, marker in series:
        g = d.groupby("n_train").rho.agg(["mean", "std"]).sort_index()
        ax.errorbar(g.index, g["mean"], yerr=g["std"], color=colour, marker=marker, ms=3.6, lw=1.0,
                    elinewidth=0.7, capsize=1.6, label=label, zorder=3)
    full = float(hal[hal.n_train == hal.n_train.max()].spearman.mean())
    ax.axhline(full, color=ORANGE, lw=0.8, ls=(0, (1.5, 2)), zorder=1)
    t = de[de.arm == "tuned d099x"].groupby("n_train").rho.mean().sort_index()
    below = t[t <= full]
    n_cross = float(t.index.max())
    if len(below) and below.index.max() < t.index.max():
        n0 = float(below.index.max()); n1 = float(t.index[t.index > n0].min())
        n_cross = n0 + (full - float(t.loc[n0])) * (n1 - n0) / (float(t.loc[n1]) - float(t.loc[n0]))
    ax.plot([n_cross], [full], marker="*", ms=7.5, color=GREEN, zorder=4, lw=0)
    ax.annotate(f"the tuned model reaches crisprHAL 2's full-pool score\nwith about {round(n_cross, -2):,.0f} guides"
                f" – {hal.n_train.max() / n_cross:.1f}× fewer labels",
                xy=(n_cross, full), xytext=(7, 7), textcoords="offset points", fontsize=6.3, color=INK2)
    ax.set_xscale("log")
    ax.set_xticks(sorted(t.index))
    ax.set_xticklabels([f"{int(n) // 1000:,}k" if n % 1000 == 0 else f"{n / 1000:.1f}k" for n in sorted(t.index)])
    ax.minorticks_off()
    ax.set_xlabel("labelled guides the model is trained on")
    ax.set_ylabel("Spearman ρ, five whole-gene folds")
    ax.grid(axis="y", color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    ax.legend(loc="lower right", fontsize=6.3, handlelength=2.0)
    fig.tight_layout()
    return _save(fig, "fig4_labels")


def fig_transfer():
    _style()
    t = pd.read_csv(R / "eukaryote_transfer.csv")
    t = t[t.model.str.startswith("pipeline")]
    t = pd.concat([t[["trained_on", "scored_on", "rho"]], pd.read_csv(R / "transfer_to_ecoli.csv")[["trained_on", "scored_on", "rho"]]], ignore_index=True)
    cols = list(LABEL)
    rows = ["E. coli"] + [k for k in LABEL if k != "E. coli"]
    M = np.full((len(rows), len(cols)), np.nan)
    for i, a in enumerate(rows):
        for j, b in enumerate(cols):
            q = t[(t.trained_on == a) & (t.scored_on == b)]
            if len(q):
                M[i, j] = q.rho.iloc[0]
    k = pd.read_csv(R / "transfer_vs_crisprhal_kingdom.csv")
    fig = plt.figure(figsize=(DOUBLE, 3.0))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.55, 1], wspace=0.55)
    ax = fig.add_subplot(gs[0])
    im = ax.imshow(M, cmap=DIVERGING, norm=TwoSlopeNorm(vcenter=0, vmin=-0.3, vmax=0.8), aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            if np.isfinite(M[i, j]):
                ax.text(j, i, f"{M[i, j]:.2f}".replace("0.", ".").replace("-.", "−."), ha="center", va="center", fontsize=4.8, color=INK if abs(M[i, j]) < 0.55 else "white",
                        fontweight="bold" if rows[i] == cols[j] else "normal")
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([LABEL[c] for c in cols], rotation=60, ha="right", fontsize=5.6)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([LABEL[r] for r in rows], fontsize=5.6)
    ax.set_xlabel("scored on")
    ax.set_ylabel("trained on")
    ax.set_title("ρ of a model trained on the row, scored on the column\n(bold diagonal: five-fold CV on the dataset itself)", fontsize=6.2)
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02)
    cb.ax.tick_params(labelsize=5.5)
    ax.axhline(0.5, color="white", lw=1.2)
    ax.axvline(len(cols) - 1.5, color="white", lw=1.2)
    bx = fig.add_subplot(gs[1])
    k = k.sort_values("facer_base")
    y = np.arange(len(k))
    bx.hlines(y, k.crisprhal_core23, k.facer_base, color=GRID, lw=1.2)
    bx.plot(k.facer_base, y, "o", color=BLUE, ms=3.6, label="FACER, 20-mer")
    bx.plot(k.crisprhal_core23, y, "s", color=ORANGE, ms=3.4, label="crisprHAL 2, 23 nt")
    bx.axvline(0, color=INK2, lw=0.5)
    bx.set_yticks(y)
    bx.set_yticklabels([LABEL[d] for d in k.dataset], fontsize=5.6)
    bx.set_xlabel("ρ on the eukaryotic dataset,\ntrained on E. coli only", fontsize=6.6)
    bx.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.45, 1.0), ncol=2, fontsize=5.8, handletextpad=0.2, columnspacing=1.0)
    _clean(bx)
    bx.grid(axis="x", color=GRID, lw=0.5)
    bx.grid(axis="y", visible=False)
    _panel(ax, "a", dx=-0.32)
    _panel(bx, "b", dx=-0.62)
    return _save(fig, "extra_transfer")


def fig_rule():
    _style()
    c = pd.read_csv(R / "eukaryote_contrast_g_minus_t.csv")
    c = c[~c.underpowered.astype(bool)].copy()
    from .report_checks_R4 import _contrast_pos20
    rng = np.random.default_rng(41)
    extra = []
    for grp, name in (("TevSpCas9", "C. rodentium"), ("eSpCas9", "E. coli, eSpCas9")):
        e, lo, hi, n = _contrast_pos20(grp, rng)
        extra.append(dict(group=name, g_minus_ac_pos20=e, g_minus_ac_lo=lo, g_minus_ac_hi=hi, underpowered=False))
    c = pd.concat([c, pd.DataFrame(extra)], ignore_index=True)
    c["lab"] = c.group.map(LABEL).fillna(c.group)
    c = c.sort_values("g_minus_ac_pos20")
    fig, ax = plt.subplots(figsize=(SINGLE, 2.5))
    y = np.arange(len(c))
    col = [ORANGE if g in ("E. coli", "C. rodentium", "E. coli, eSpCas9") else BLUE for g in c.group]
    ax.hlines(y, c.g_minus_ac_lo, c.g_minus_ac_hi, color=col, lw=1.0)
    ax.scatter(c.g_minus_ac_pos20, y, c=col, s=14, zorder=3)
    ax.axvline(0, color=INK2, lw=0.5)
    ax.set_yticks(y)
    ax.set_yticklabels(c.lab, fontsize=5.8)
    ax.set_xlabel("effect of G at guide position 20, against the mean of A and C\n(SD of the label, 95% bootstrap interval)")
    _clean(ax)
    ax.grid(axis="x", color=GRID, lw=0.5)
    ax.grid(axis="y", visible=False)
    fig.tight_layout()
    return _save(fig, "extra_rule")


# ------------------------------------------------------------------------------------------------ Figure 5: ceiling
def _fold_scores():
    """rho per whole-gene fold on the project's standard protocol -- 3 seeds x 5 folds, 15 folds per arm: crisprHAL 2 at its published
    batch (`crisprhal_gene_grouped_3seeds.csv`, seed 41 reproducing the earlier one-seed run to 0.0003), BoostMEC with its released
    hyperparameters, FACER default and tuned. The one-seed files (`crisprhal_gene_grouped_fcolab_b1024.csv`, `gene_grouped_facer.csv`)
    are kept as the positive control for the three-seed run, not as the figure's source."""
    hal = pd.read_csv(R / "crisprhal_gene_grouped_3seeds.csv")
    hal = hal[hal.model == "crisprHAL 2"].sort_values(["seed", "fold"]).spearman.to_numpy()
    bm = pd.read_csv(R / "boostmec_released.csv").sort_values(["seed", "fold"]).rho.to_numpy()
    sl = pd.read_csv(R / "gene_grouped_facer_3seeds.csv").sort_values(["seed", "fold"])
    return {"crisprHAL 2": hal, "BoostMEC": bm, "FACER default": sl[sl.model == "FACER default"].spearman.to_numpy(),
            "FACER tuned": sl[sl.model == "FACER tuned"].spearman.to_numpy()}


def fig_ceiling():
    _style()
    d = pd.read_csv(config.EXTERNAL / "crisprHAL" / "rawData" / "E_coli_WTSpCas9_counts.tsv", sep="\t")
    tot = d[["Cas1_S", "Cas2_S", "dCas1_NS", "dCas2_NS"]].sum()        # counts per million over the whole library, then the control-count filter, as in cohorts/ceiling.py
    d = d[(d.dCas1_NS + d.dCas2_NS) / 2 >= 73]
    cpm = lambda c: c / tot[c.name] * 1e6
    u = np.log2((cpm(d.Cas1_S) + 0.5) / (cpm(d.dCas1_NS) + 0.5))
    v = np.log2((cpm(d.Cas2_S) + 0.5) / (cpm(d.dCas2_NS) + 0.5))
    from scipy.stats import spearmanr
    rho = float(spearmanr(u, v).statistic)
    fig, ax = plt.subplots(1, 2, figsize=(DOUBLE * 0.9, 2.45), gridspec_kw=dict(width_ratios=[1, 1.15]))
    hb = ax[0].hexbin(-u, -v, gridsize=55, bins="log", cmap="Blues", mincnt=1, linewidths=0.1)
    ax[0].set_xlabel("cutting score, replicate pair 1")
    ax[0].set_ylabel("cutting score, replicate pair 2")
    ax[0].text(0.04, 0.93, f"Spearman ρ = {rho:.3f}\n{len(d):,} guides", transform=ax[0].transAxes, fontsize=6.5, va="top")
    cb = fig.colorbar(hb, ax=ax[0], fraction=0.045, pad=0.02)
    cb.set_label("guides (log)", fontsize=6)
    cb.ax.tick_params(labelsize=5.5)
    rel = 2 * rho / (1 + rho)
    ceil = float(np.sqrt(rel))
    sc = _fold_scores()
    order = [("crisprHAL 2", ORANGE), ("BoostMEC", PURPLE), ("FACER default", BLUE), ("FACER tuned", GREEN)]
    x = np.arange(len(order))
    mean = np.array([sc[k].mean() for k, _ in order])
    sd = np.array([sc[k].std(ddof=1) for k, _ in order])
    ax[1].bar(x, mean, yerr=sd, color=[c for _, c in order], width=0.6, capsize=2.5, error_kw=dict(lw=0.7))
    for xi, m_, s_ in zip(x, mean, sd):
        ax[1].text(xi, m_ + s_ + 0.012, f"{m_:.3f}", ha="center", fontsize=6.3)
    ax[1].axhline(0.7, color=INK2, lw=0.8, ls=(0, (1.5, 2)))
    ax[1].axhline(ceil, color=GREEN, lw=0.8, ls=(0, (1.5, 2)))
    from matplotlib.lines import Line2D
    ax[1].legend(handles=[Line2D([], [], color=GREEN, lw=0.9, ls=(0, (1.5, 2)), label=f"attainable ceiling of the released score ({ceil:.3f})"),
                          Line2D([], [], color=INK2, lw=0.9, ls=(0, (1.5, 2)), label="the field's ceiling (0.7)")],
                 frameon=False, loc="upper left", bbox_to_anchor=(0.0, 1.02), fontsize=6.2, handlelength=2.4)
    ax[1].set_xticks(x)
    ax[1].set_xticklabels([k.replace(" ", "\n", 1) for k, _ in order], fontsize=6.3)
    ax[1].set_ylim(0, 1.22)
    ax[1].set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax[1].set_ylabel("Spearman ρ, whole genes held out")
    _clean(ax[1])
    _panel(ax[0], "a", dx=-0.3)
    _panel(ax[1], "b", dx=-0.2)
    fig.tight_layout()
    return _save(fig, "fig5_ceiling")


# ------------------------------------------------------------------------------------------------ Figure 6: input width
def fig_width():
    _style()
    a = pd.read_csv(R / "crisprhal_wide_window_folds.csv")
    h = pd.read_csv(R / "headtohead.csv")
    h = h[h.seed == 41].pivot_table(index="fold", columns="arm", values="spearman")
    order = [("core_23", 23, "curated_all"), ("native_378", 378, "curated_matched"), ("mid_1023", 1023, None), ("wide_2023", 2023, "curated_flank")]
    fig, ax = plt.subplots(figsize=(SINGLE * 1.15, 2.4))
    xs = np.array([o[1] for o in order], float)
    hal = a.pivot_table(index="fold", columns="arm", values="spearman")
    for f in hal.index:
        ax.plot(xs, [hal.loc[f, o[0]] for o in order], color=ORANGE, lw=0.4, alpha=0.35)
    ax.plot(xs, [hal[o[0]].mean() for o in order], color=ORANGE, marker="s", ms=3.6, lw=1.2, label="crisprHAL 2, published configuration")
    sx = np.array([o[1] for o in order if o[2]], float)
    for f in h.index:
        ax.plot(sx, [h.loc[f, o[2]] for o in order if o[2]], color=BLUE, lw=0.4, alpha=0.35)
    ax.plot(sx, [h[o[2]].mean() for o in order if o[2]], color=BLUE, marker="o", ms=3.6, lw=1.2, label="FACER")
    ax.set_xscale("log")
    ax.set_xticks(xs)
    ax.set_xticklabels(["23\n(guide+PAM)", "378\n(crisprHAL 2's\ninput)", "1,023", "2,023"])
    ax.set_xlabel("DNA both models are given (nt)")
    ax.set_ylabel("ρ, five random-row folds (thin lines: folds)")
    ax.legend(frameon=False, loc="lower right", fontsize=6)
    _clean(ax)
    fig.tight_layout()
    return _save(fig, "extra_width")


# ------------------------------------------------------------------------------------------------ Figure 7: cost
PURPLE = "#8e5fb0"


def _gpu_data():
    """crisprHAL 2 on the Colab T4 from `cost_gpu.csv` (one row per repeat, written by `colab/cost_gpu.py`): ms per guide by (placement, batch), and the fit seconds."""
    d = pd.read_csv(R / "cost_gpu.csv")
    h = d[(d.model == "crisprHAL 2") & (d.unit == "ms/guide")]
    score = {("host" if pl.startswith("raw") else "card", int(b)): g.value.to_numpy() for (pl, b), g in h.groupby(["placement", "batch"])}
    return score, d[(d.model == "crisprHAL 2") & (d.what == "fit")].value.to_numpy(), "cost_gpu.csv"


def _median_ci(v, n_boot=2000, seed=0):
    """Median and a 95% bootstrap interval over the repeats."""
    v = np.asarray(v, float)
    rng = np.random.default_rng(seed)
    med = float(np.median(v))
    if len(v) < 3:
        return med, med, med
    b = np.median(rng.choice(v, size=(n_boot, len(v)), replace=True), axis=1)
    return med, float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))


def _bar(ax, x, v, color, w):
    med, lo, hi = _median_ci(v)
    ax.bar(x, med, width=w, color=color, linewidth=0)
    ax.errorbar([x], [med], yerr=[[med - lo], [hi - med]], color=INK, lw=0.7, capsize=1.6)


def fig_cost():
    _style()
    inf = pd.read_csv(R / "cost_repeats_inference.csv")
    fit = pd.read_csv(R / "cost_repeats_fit.csv")
    gpu, gpu_fit, _ = _gpu_data()
    cg = pd.read_csv(R / "cost_gpu.csv")
    colab_trees = {int(b): g.value.to_numpy() for b, g in cg[(cg.model == "FACER default shape") & (cg.device == "Colab CPU") & (cg.what == "forward")].groupby("batch")}
    fig, ax = plt.subplots(1, 3, figsize=(DOUBLE * 0.98, 2.8), gridspec_kw=dict(width_ratios=[1.5, 1.0, 1.15]))
    models = ["FACER default", "FACER tuned", "BoostMEC", "crisprHAL 2"]
    cols = {"FACER default": BLUE, "FACER tuned": GREEN, "BoostMEC": PURPLE, "crisprHAL 2": ORANGE}
    batches = [1, 100, 10_000]
    lo, hi = 10 ** -2.4, 10 ** 2.6
    for bi, b in enumerate(batches):
        for mi, m in enumerate(models):
            _bar(ax[0], bi + (mi - 1.5) * 0.2, inf[(inf.model == m) & (inf.batch == b)].ms_per_guide.to_numpy(), cols[m], 0.18)
        for mi, (v, c) in enumerate(((gpu.get(("host", b)), ORANGE), (gpu.get(("card", b)), "#f5b08f"), (colab_trees.get(b), BLUE))):
            if v is not None:
                _bar(ax[1], bi + (mi - 1) * 0.26, v, c, 0.23)
    for a in ax[:2]:
        a.set_yscale("log")
        a.set_ylim(lo, hi)
        a.set_xticks(range(3))
        a.set_xticklabels([f"{b:,}" for b in batches])
        a.set_xlabel("guides per call", fontsize=6.6)
        _clean(a)
    ax[0].set_ylabel("ms per guide (log scale)")
    ax[0].set_title("Quiet laptop CPU, one thread, raw sequence in", fontsize=6.6, pad=3)
    ax[1].set_title("Colab T4 session (one VM, not quiet)", fontsize=6.6, pad=3)
    ax[1].set_yticklabels([])
    from matplotlib.patches import Patch
    ax[0].legend(handles=[Patch(color=cols[m], label=m) for m in models], frameon=False, loc="upper right", fontsize=5.8, ncol=2, columnspacing=0.8, handlelength=1.2)
    ax[1].legend(handles=[Patch(color=ORANGE, label="crisprHAL 2, raw contexts, host to card"), Patch(color="#f5b08f", label="crisprHAL 2, forward pass, batch on the card"),
                          Patch(color=BLUE, label="FACER's trees (default shape), forward pass, Colab CPU")],
                 frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), fontsize=5.4, handlelength=1.2)
    groups = [("FACER default", fit[fit.model == "FACER default"].wall_seconds.to_numpy(), BLUE),
              ("FACER tuned", fit[fit.model == "FACER tuned"].wall_seconds.to_numpy(), GREEN),
              ("BoostMEC, final fit", fit[fit.model == "BoostMEC, final fit"].wall_seconds.to_numpy(), PURPLE),
              ("BoostMEC, + tree count", fit[fit.model == "BoostMEC, with its tree count"].wall_seconds.to_numpy(), PURPLE),
              ("crisprHAL 2, laptop CPU", fit[fit.model == "crisprHAL 2"].wall_seconds.to_numpy(), ORANGE), ("crisprHAL 2, T4", gpu_fit, ORANGE)]
    for i, (lab, v, c) in enumerate(groups):
        if len(v):
            _bar(ax[2], i, v, c, 0.62)
    ax[2].set_yscale("log")
    ax[2].set_ylim(1, 3000)
    ax[2].set_xticks(range(len(groups)))
    ax[2].set_xticklabels([g[0] for g in groups], fontsize=5.6, rotation=40, ha="right", rotation_mode="anchor")
    ax[2].set_ylabel("seconds for one fit (log scale)")
    ax[2].set_title("Fitting (laptop: all ten cores)", fontsize=6.6, pad=3)
    _clean(ax[2])
    _panel(ax[0], "a", dx=-0.16)
    _panel(ax[1], "b", dx=-0.1)
    _panel(ax[2], "c", dx=-0.16)
    fig.tight_layout()
    return _save(fig, "extra_cost")




# ---------------------------------------------------------------- Fig 7: the evaluation pipeline
def fig_pipeline():
    """Flowchart: how a number in this paper is produced, including the two leakage controls."""
    fig, ax = plt.subplots(figsize=(DOUBLE, 2.5))
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    stages = [
        (0.005, "33,567 curated\nguides\n(crisprHAL label)", "#ffffff"),
        (0.175, "base 6,169 cols\n+ family A 348\n(from the genome)", "#eef4fd"),
        (0.345, "fixed selector\ntop 450 of 6,517\n(fitted in-fold)", "#eef4fd"),
        (0.515, "boosted trees\ndepth 5, 4,000\nsquared error", "#eef4fd"),
        (0.685, "gene-grouped CV\n5 folds × 3 seeds\n+ 100 kb blocks", "#fdf0ea"),
        (0.855, "audit\nevery number\nrecomputed", "#ffffff"),
    ]
    for x, label, fc in stages:
        ax.add_patch(FancyBboxPatch((x, 0.47), 0.14, 0.33, boxstyle="round,pad=0.008",
                                    linewidth=0.6, edgecolor=INK2, facecolor=fc))
        ax.text(x + 0.07, 0.635, label, ha="center", va="center", fontsize=6)
        if x > 0.01:
            ax.add_patch(FancyArrowPatch((x - 0.025, 0.635), (x - 0.004, 0.635),
                                         arrowstyle="-|>", mutation_scale=6, linewidth=0.6, color=INK2))
    ax.add_patch(FancyBboxPatch((0.065, 0.07), 0.87, 0.29, boxstyle="round,pad=0.008",
                                linewidth=0.5, edgecolor=ORANGE, facecolor="#fdf0ea", alpha=0.45))
    ax.text(0.5, 0.295, "leakage controls, because both have bitten this project", ha="center",
            fontsize=6.3, color=INK, fontweight="bold")
    ax.text(0.5, 0.185, "whole genes and 100 kb blocks held out, so a positional column cannot score by "
                        "locus recognition\n"
                        "train/test Hamming distance reported: minimum 3, no identical guides across any split",
            ha="center", va="center", fontsize=5.7, color=INK2)
    ax.text(0.5, 0.90, "every ρ in this paper is produced this way; the sealed-gene experiment puts the "
                       "adaptive component at +0.009 ρ",
            ha="center", fontsize=6.3, color=INK2)
    return _save(fig, "pipeline")

PAPER = ("reach", "signal", "accuracy_cost", "labels", "ceiling", "composition")
EXTRA = ("transfer", "rule", "width", "cost")
DOCS = ("pipeline",)                                 # not a paper figure: `CODE_MAP.md` embeds it
FIGS = {"reach": fig_reach, "signal": fig_signal, "accuracy_cost": fig_accuracy_cost, "labels": fig_labels,
        "ceiling": fig_ceiling, "composition": fig_composition,
        "transfer": fig_transfer, "rule": fig_rule, "width": fig_width, "cost": fig_cost,
        "pipeline": fig_pipeline}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Draw the paper's figures from the stored result files.")
    ap.add_argument("--fig", default="paper", help="paper (default), extra, all, or comma-separated keys of FIGS")
    a = ap.parse_args(argv)
    want = {"paper": list(PAPER), "extra": list(EXTRA), "docs": list(DOCS),
            "all": list(PAPER) + list(EXTRA) + list(DOCS)}.get(a.fig)
    if want is None:
        want = [k.strip() for k in a.fig.split(",") if k.strip()]
    bad = [k for k in want if k not in FIGS]
    if bad:
        raise SystemExit(f"unknown figure key(s) {bad}; choose from {', '.join(FIGS)} or paper / extra / all")
    rows = [FIGS[k]() for k in want]
    man = OUT / "figure_manifest.csv"
    df = pd.DataFrame(rows)
    if man.exists():
        old = pd.read_csv(man)
        df = pd.concat([old[~old.figure.isin(df.figure)], df]).sort_values("figure")
    df.to_csv(man, index=False)
    print(f"  manifest: {man}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
