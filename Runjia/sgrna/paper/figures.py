"""The paper's figures, every one drawn from a stored result file.

Twelve figures, every one drawn, in the order of the figure review of 18 December 2026 (`ARC` and `SUPPLEMENT` at the
foot of this module hold that order; the file names keep the numbering the figures had before it, because renumbering them
would silently break the Doc's captions and `PROGRESS_REPORT.md`, and the paper's numbers are fixed at assembly). A figure is here only when it does something the paper's tables cannot: show a shape (a decay, a
plateau, a curve), or show a result the text states without evidence beside it. A figure whose point the paper does not carry is not
kept here unused and not kept at all: the ACS set, the four extras and the workflow flowchart were deleted on 9 December 2026 (git
history holds them; `EXTENSION_LOG.md` sections 83 to 85 say what each was).

  fig_hook            the opening figure: genomic context as the largest of eleven families, beside what a model built on it
                      scores against what one prediction costs. Both panels were already drawn and sat sixth and third
  fig1_reach          replaces Table 4 and gives Table 5 its evidence: the gain left when the flank is read from DNA a given distance
                      away (1 bp to 1 Mb), and which composition carries it -- GC against purine, amino and the four bases, the
                      controls that moved up from the appendix on 18 December 2026 in place of the uncontrolled GC sweep
  fig2_signal         the step at the AT-rich end, which the text states as two numbers and no table carries, and the same dependence
                      split by the base at guide position 20
  fig3_accuracy_cost  what Tables 10 and 11 say together: accuracy against the cost of one prediction, and the size on disk
  fig4_labels         how many labelled guides each model needs -- in the project's results, in the paper nowhere
  fig5_ceiling        what the screen's own replicate agreement allows any model to reach. This is a claim the paper does not yet
                      make. It carried the models itself until 16 December 2026, when fig8_models took them (section 124)
  fig6_families       Table 3 with an interval on each family's gain and the folds it holds in, the appendix families beside the
                      seven the table selects, where each family that has a joint fit is also marked at what it adds once family A
                      is in the model, and the thermodynamics family split by the columns it reads
  fig7_columns        Table 2 placed at the width each arm makes, where 17 more columns cost 0.0007, and the same question at
                      fifteen times the width against training size
  fig8_models         Table 11 against the ceiling and as paired differences from crisprHAL 2, where the three tuned arms are
                      shown to be a tie rather than a ranking
  fig9_memory         Table 12's two scalars as the curve they come from: how much memory each model holds and for how long,
                      where a fold's ranking step is most of its time and crisprHAL 2 is two orders of magnitude to the right
  figA1_composition   how finely the flank has to be described (appendix; its composition panel moved into fig1_reach)
  fig10_families_on_a figure 6's question asked from a baseline that already holds family A: what each family adds once genomic
                      context is in the model, with where it sat before beside it, and the thermodynamics family's two halves
                      asked the same way (added 19 December 2026, section 145)

ACS graphics specifications are applied throughout (JACS author guidelines): single column <= 3.33 in, double column <= 7.0 in, depth
<= 9.167 in, sans-serif lettering >= 7 pt, no rule thinner than 0.5 pt, vector PDF with a 600 dpi PNG beside it, RGB, and every figure
legible without colour -- marker shape and line style carry identity alongside hue. Colour follows the project's data-viz procedure:
assigned by the job (categorical / sequential / diverging), validated rather than eyeballed, thin marks, recessive chrome, no dual
axes, no rainbow ramps, no hue at a diverging midpoint.

Run:
    ./run_ext.sh sgrna.paper.figures                        # all twelve
    ./run_ext.sh sgrna.paper.figures --fig reach,labels     # some of them, by key

Flags:
    --fig KEYS    which figures to draw: `paper` (the default and the same as `all`, the eleven above), or comma-separated keys of
                  `FIGS`: hook, reach, signal, accuracy_cost, labels, ceiling, composition, families, families_on_a, columns, models, memory

Reads:   results/ -- ablation_paper_folds_summary.csv, curated_joint.csv, ablation_curated_shape.csv (hook, families);
         flank_scale.csv, flank_reach_retention.csv, flank_window_tune.csv (optional), signal_decile.csv, signal_slope.csv,
         novel_resolution.csv (reach, signal, composition); crisprhal_gene_grouped_3seeds.csv, boostmec_released.csv,
         gene_grouped_facer.csv, cost_repeats_inference.csv, model_size.csv (accuracy_cost, models); data_efficiency.csv,
         sample_complexity.csv (labels); ablation_paper_folds_summary.csv (families); handnamed_split.csv,
         representation_scarce.csv (columns); lgb_vs_xgb.csv (models). `_ceiling` reads the screen's raw counts from
         `config.EXTERNAL` (crisprHAL/rawData/E_coli_WTSpCas9_counts.tsv), the one input outside this repository, for both the
         ceiling figure and the line on fig8a.
Writes:  results/figures/<name>.pdf and results/figures/<name>.png (600 dpi) for each figure drawn, and results/figure_manifest.csv
         (one row per figure drawn: name, width and height in inches).

Provides: `PAPER` lists the nine keys; `FIGS` maps every key to its drawing function, each of which draws, saves and returns its
  manifest row; `_style`, `_save`, `_panel`, `_clean`, `_median_ci`, `_ceiling` and the palette are the house style and the shared
  computations, imported by nothing else;
  `main(argv=None)` is the command above.
"""
from __future__ import annotations

import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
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
PURPLE = "#8e5fb0"
GREY = "#b9b8b4"                              # recessive fill: a bar shown for completeness, not for the claim


def _tint(hex_colour, f=0.45):
    """The same hue, f of the way to paper. The data-viz procedure's `before -> after per item` is a dumbbell in one hue and
    two shades, so a second value of the same series is this colour and never a second hue or a second marker shape."""
    r, g, b = (int(hex_colour[i:i + 2], 16) for i in (1, 3, 5))
    return "#%02x%02x%02x" % tuple(int(round(v + (255 - v) * f)) for v in (r, g, b))


def _clean(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="y", color=GRID, lw=0.5)
    ax.set_axisbelow(True)


def _sd_bars(ax, x, y, e, color, marker, label, **kw):
    ax.errorbar(x, y, yerr=e, color=color, marker=marker, ms=3.4, lw=0.9, capsize=1.6, elinewidth=0.6, label=label, **kw)


def _composition_curve(prefix, parts):
    """Gain over the 20-mer for one composition summary at each window length, paired by (seed, fold) over every seed the arm has.

    `prefix` names the arm in `flank_scale.csv` (`gc`, `purine`, `amino`, `base4`) and `parts` the parts that hold it. Used by
    figure 1's panel b and by the appendix composition figure; it was a closure inside `fig_composition` until 18 December 2026.
    """
    fr = pd.read_csv(R / "flank_scale.csv")                              # every arm on three seeds since 7 December: 15 folds a point
    base = fr[fr.arm == "base"].set_index(["seed", "fold"]).rho
    rows = []
    for arm, g in fr[fr.part.isin(parts) & fr.arm.str.startswith(prefix + " W=")].groupby("arm", sort=False):
        dd = (g.set_index(["seed", "fold"]).rho - base).dropna()
        rows.append((float(arm.split("W=")[1]), float(dd.mean()), float(dd.std(ddof=1))))
    return pd.DataFrame(sorted(rows), columns=["W", "gain", "sd"])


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
    fig, ax = plt.subplots(1, 2, figsize=(DOUBLE * 0.92, 2.45))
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
    # panel b: which composition carries the signal. Moved here from appendix figure A1 on 18 December 2026. The GC curve was
    # drawn alone until then, and a curve with nothing to fail against is a measurement, not a finding: purine and amino are the
    # two other ways to split the four bases in half, and both sit on zero at every window.
    for name, dfc, col, mk in (("GC (C+G against A+T): 2 columns", _composition_curve("gc", ("window",)), BLUE, "o"),
                               ("purine (A+G against C+T): 2 columns", _composition_curve("purine", ("partition",)), ORANGE, "s"),
                               ("amino (A+C against G+T): 2 columns", _composition_curve("amino", ("partition",)), GREEN, "^"),
                               ("A, C, G, T separately: 8 columns", _composition_curve("base4", ("window",)), INK2, "D")):
        _sd_bars(ax[1], dfc.W, dfc.gain, dfc.sd, col, mk, name)
    ax[1].axhline(0, color=INK2, lw=0.5)
    ax[1].axhline(full15, color=INK2, lw=0.6, ls=(0, (4, 2)))
    ax[1].text(10.5, full15 + 0.003, f"full family A, 348 columns: +{full15:.3f}", fontsize=6.0, color=INK2)
    ax[1].set_xscale("log")
    ax[1].set_xticks([10, 25, 50, 100, 250, 500, 1000, 2000, 5000])
    ax[1].set_xticklabels(["10", "25", "50", "100", "250", "500", "1k", "2k", "5k"])
    ax[1].set_xlabel("window length on each side of the protospacer (nt)")
    ax[1].set_ylabel("gain in ρ over the 20-mer alone")
    ax[1].legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 0.02), fontsize=5.4, handlelength=1.6)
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
    """Appendix figure: how finely the flank has to be described.

    This figure had two panels until 18 December 2026. Panel (a) -- which composition carries the signal -- moved into figure 1,
    where the GC curve it stands beside needs it: purine and amino are the controls that make GC a finding rather than a
    measurement, and they were in the appendix while the uncontrolled curve was in the main text. What is left is the
    coarse-graining ladder, which is appendix material because it tunes a representation rather than establishing one.
    """
    _style()
    fig, ax = plt.subplots(figsize=(SINGLE, 2.3))
    res = pd.read_csv(R / "novel_resolution.csv").set_index("arm")
    pts = sorted((int(a.split()[2]), float(res.loc[a, "rho"]), float(res.loc[a, "sd"])) for a in res.index if "binned" in a)
    n, r, e = (np.array(z) for z in zip(*pts))
    ax.errorbar(n, r, yerr=e, color=BLUE, marker="o", ms=3, lw=0.9, capsize=1.6, elinewidth=0.6)
    ref = float(res.loc["base + family A comp block (24 cols)", "rho"])
    ax.axhline(ref, color=INK2, lw=0.6, ls=(0, (3, 2)))
    # bottom-right, the only corner the rising curve and its intervals leave clear: under the dashed line is where the data is
    ax.text(0.98, 0.03, f"dashed: the 24 columns of the model ({ref:.3f})", transform=ax.transAxes,
            fontsize=5.8, color=INK2, va="bottom", ha="right")
    ax.set_xscale("log")
    ax.set_xticks(n)
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.set_xlabel("columns (GC, purine; equal bins of the kb)")
    ax.set_ylabel("Spearman ρ")
    _clean(ax)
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
    # The annotation sat at (7, 7) offset from the star, which put it through the two rising curves. It is moved into the
    # clear band above them, with a leader to the star and the headroom the band needs.
    ax.annotate(f"the tuned model reaches crisprHAL 2's full-pool score\nwith about {round(n_cross, -2):,.0f} guides"
                f" – {hal.n_train.max() / n_cross:.1f}× fewer labels",
                xy=(n_cross, full), xycoords="data", xytext=(0.015, 0.99), textcoords="axes fraction",
                fontsize=6.3, color=INK2, va="top", ha="left",
                arrowprops=dict(arrowstyle="-", lw=0.5, color=INK2, shrinkA=2, shrinkB=3))
    ax.set_xscale("log")
    ax.set_xticks(sorted(t.index))
    ax.set_xticklabels([f"{int(n) // 1000:,}k" if n % 1000 == 0 else f"{n / 1000:.1f}k" for n in sorted(t.index)])
    ax.minorticks_off()
    ax.set_xlabel("labelled guides the model is trained on")
    ax.set_ylabel("Spearman ρ, five whole-gene folds")
    ax.grid(axis="y", color=GRID, lw=0.5)
    ax.set_axisbelow(True)
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, hi + (hi - lo) * 0.16)                               # the band the annotation now sits in
    ax.legend(loc="lower right", fontsize=6.3, handlelength=2.0)
    fig.tight_layout()
    return _save(fig, "fig4_labels")






# ------------------------------------------------------------------------------------------------ Figure 5: ceiling
def _fold_scores():
    """rho per whole-gene fold on the project's standard protocol -- 3 seeds x 5 folds, 15 folds per arm: crisprHAL 2 at its published
    batch (`crisprhal_gene_grouped_3seeds.csv`, seed 41 reproducing the earlier one-seed run to 0.0003), BoostMEC with its released
    hyperparameters, FACER default and tuned. The one-seed files (`crisprhal_gene_grouped_fcolab_b1024.csv`, `gene_grouped_facer.csv`)
    are kept as the positive control for the three-seed run, not as the figure's source."""
    hal = pd.read_csv(R / "crisprhal_gene_grouped_3seeds.csv")
    hal = hal[hal.model == "crisprHAL 2"].sort_values(["seed", "fold"]).spearman.to_numpy()
    bm = pd.read_csv(R / "boostmec_released.csv").sort_values(["seed", "fold"]).rho.to_numpy()
    sl = pd.read_csv(R / "gene_grouped_facer.csv").sort_values(["seed", "fold"])
    return {"crisprHAL 2": hal, "BoostMEC": bm, "FACER default": sl[sl.model == "FACER default"].spearman.to_numpy(),
            "FACER tuned": sl[sl.model == "FACER tuned"].spearman.to_numpy()}


def _ceiling():
    """The ceiling any model can reach on the released score: Spearman between the screen's two replicate pairs, stepped up to the
    agreement of their mean by Spearman-Brown and square-rooted. Returns the filtered table, the two replicate scores, that
    agreement and the ceiling itself. Reads the screen's raw counts from `config.EXTERNAL`, the one input outside this repository;
    `fig_ceiling` draws the agreement and `fig_models` draws the line on the models."""
    d = pd.read_csv(config.EXTERNAL / "crisprHAL" / "rawData" / "E_coli_WTSpCas9_counts.tsv", sep="\t")
    tot = d[["Cas1_S", "Cas2_S", "dCas1_NS", "dCas2_NS"]].sum()        # counts per million over the whole library, then the control-count filter, as in cohorts/ceiling.py
    d = d[(d.dCas1_NS + d.dCas2_NS) / 2 >= 73]
    cpm = lambda c: c / tot[c.name] * 1e6
    u = np.log2((cpm(d.Cas1_S) + 0.5) / (cpm(d.dCas1_NS) + 0.5))
    v = np.log2((cpm(d.Cas2_S) + 0.5) / (cpm(d.dCas2_NS) + 0.5))
    rho = float(stats.spearmanr(u, v).statistic)
    return d, u, v, rho, float(np.sqrt(2 * rho / (1 + rho)))


def fig_ceiling():
    """Figure 5: what the screen's own replicate agreement allows any model to reach. The released E. coli screen's two replicate
    pairs are scored independently and compared; Spearman-Brown steps that agreement up to the agreement of their mean, and its
    square root bounds any predictor of that mean. Where the models sit against the bound is Figure 8a -- this figure is the
    evidence for that line, and carried the models itself until 16 December 2026, when Figure 8 took them with all six of Table 11
    rather than four (`EXTENSION_LOG.md` section 124)."""
    _style()
    d, u, v, rho, ceil = _ceiling()
    fig, ax = plt.subplots(figsize=(SINGLE, 2.5))                  # single column: between 3.33 and 4.167 in is no legal ACS width
    hb = ax.hexbin(-u, -v, gridsize=55, bins="log", cmap="Blues", mincnt=1, linewidths=0.1)
    ax.set_xlabel("cutting score, replicate pair 1")
    ax.set_ylabel("cutting score, replicate pair 2")
    ax.text(0.04, 0.95, f"Spearman ρ = {rho:.3f}\n{len(d):,} guides\nceiling √(2ρ/(1+ρ)) = {ceil:.3f}",
            transform=ax.transAxes, fontsize=6.5, va="top")
    cb = fig.colorbar(hb, ax=ax, fraction=0.045, pad=0.02)
    cb.set_label("guides (log)", fontsize=6)
    cb.ax.tick_params(labelsize=5.5)
    fig.tight_layout()
    return _save(fig, "fig5_ceiling")






# ------------------------------------------------------------------ Figure 6: what each feature family adds

# the paper's own names for the seven families Table 3 selects, and short ones from appendix B for the four it leaves to the appendix
FAMILY = {"a_flank": "Genomic context (A)", "d_mechanics": "DNA thermodynamics (D)", "b_energy": "Binding energetics (B)",
          "c_folding": "RNA secondary structure (C)", "f_methylation": "Methylation motifs (F)",
          "h_offtarget": "Off-target characteristics (H)", "j_periodicity": "Sequence periodicity (J)",
          "d_supercoiling": "Supercoiling (K)", "i_shape": "DNA shape (I)", "e_nucleoid": "Nucleoid organisation (E)",
          "g_transcription": "Transcription (G)"}
TABLE3 = ("a_flank", "d_mechanics", "b_energy", "c_folding", "f_methylation", "h_offtarget", "j_periodicity")
# Families for which a joint fit with family A was run, so the bar can be read against what the family adds once family A is
# already in the model. `curated_joint.csv` and `ablation_curated_shape.csv` are both on the curated cohort, which is not the
# basis of the bars (`ablation_paper_folds_summary.csv`, 3 seeds x 5 whole-gene folds); the marker is annotated as such.
def _gain_on_top_of_a():
    """How much each family adds once family A is in the model, measured directly on the standard protocol.

    Until 19 December 2026 this was an indirect estimate for two families only (`curated_joint.csv`'s joint arm less family A's
    own gain, on the random-row protocol), which gave +0.0009 for `i_shape` and +0.0243 for `d_supercoiling`. The
    `paper_folds_on_a` design now fits every family on top of the 20-mer plus family A on the paper's own whole-gene folds, the
    same folds and the same 300-column selection as the bars themselves, so the marker and the bar it sits beside are two
    readings of one experiment rather than two protocols (section 145). Returns {family: gain}, empty if the file is missing."""
    try:
        return {f: float(v) for f, v in pd.read_csv(R / "ablation_on_a_paper_folds_summary.csv").set_index("family")["gain_on_a"].items()}
    except (OSError, KeyError):
        return {}


def fig_families():
    """Figure 6: Table 3 with the two things a table of means cannot carry -- an interval on each gain, and how many folds it holds
    in. Each bar adds one family to the same 6,169-column guide-derived baseline under an identical 300-column selection and is
    paired fold by fold over the standard protocol, 3 seeds x 5 folds, with the 95% interval of the paired gain
    (`ablation_paper_folds_summary.csv`). Table 3's seven families are drawn in colour and the four the appendix carries in grey, so
    the selection is visible rather than implied. Panel (b) splits the thermodynamics family by the columns it is built from: nearly
    all of its gain is in the eight that read flanking DNA, which is why the paper reads it as context and not as a better
    description of the protospacer."""
    _style()
    d = pd.read_csv(R / "ablation_paper_folds_summary.csv").set_index("family")
    fam = sorted((f for f in FAMILY if f in d.index), key=lambda f: d.loc[f, "gain_same_selection"])
    g = d.loc[fam, "gain_same_selection"].to_numpy()
    err = [g - d.loc[fam, "gain_same_selection_lo"].to_numpy(), d.loc[fam, "gain_same_selection_hi"].to_numpy() - g]
    fig, ax = plt.subplots(1, 2, figsize=(DOUBLE * 0.95, 3.15), gridspec_kw=dict(width_ratios=[1.8, 1]))
    y = np.arange(len(fam))
    ax[0].barh(y, g, xerr=err, height=0.66, linewidth=0, color=[BLUE if f in TABLE3 else GREY for f in fam],
               error_kw=dict(lw=0.6, capsize=1.5, ecolor=INK2))
    for i, (yi, f) in enumerate(zip(y, fam)):
        ax[0].text(g[i] + err[1][i] + 0.004, yi, f"{int(d.loc[f, 'folds_positive_same_selection'])}/"
                                                 f"{int(d.loc[f, 'n_folds'])}", va="center", fontsize=5.8, color=INK2)
    ax[0].axvline(0, color=INK2, lw=0.5)
    ax[0].set_yticks(y)
    ax[0].set_yticklabels([FAMILY[f] for f in fam], fontsize=6.3)
    ax[0].set_xlabel("gain in Spearman ρ over the guide-derived baseline (95% interval)")
    ax[0].set_xlim(-0.012, max(g) + err[1][-1] + 0.028)
    ax[0].grid(axis="x", color=GRID, lw=0.5)
    ax[0].set_axisbelow(True)
    # What the bars cannot say on their own: two of the three tallest are largely family A read through another instrument.
    # Drawing where each lands once family A is already in the model turns two apparent runners-up into what they are.
    on_a = _gain_on_top_of_a()
    for f, v in on_a.items():
        if f in fam:
            yi = fam.index(f)
            c = BLUE if f in TABLE3 else GREY
            ax[0].plot([v, g[yi]], [yi, yi], color=INK2, lw=0.6, ls=(0, (1.5, 1.5)), zorder=3)
            ax[0].plot([v], [yi], marker="o", ms=3.6, mfc=_tint(c), mec=c, mew=0.7, ls="none", zorder=4)
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    handles = [Patch(facecolor=BLUE, label="in Table 3"), Patch(facecolor=GREY, label="in the appendix")]
    if on_a:
        handles.append(Line2D([], [], marker="o", ms=3.6, mfc=_tint(BLUE), mec=BLUE, mew=0.7, ls="none",
                              label="the same family once family A is in"))
    ax[0].legend(handles=handles, loc="lower right", fontsize=6.0, handlelength=1.3, handleheight=0.9)
    _panel(ax[0], "a", dx=-0.42)
    split = [("whole family", "d_mechanics"), ("flank columns only", "d_mechanics, flank columns only"),
             ("guide columns only", "d_mechanics, guide columns only")]
    sg = np.array([d.loc[k, "gain_same_selection"] for _, k in split])
    serr = [sg - [d.loc[k, "gain_same_selection_lo"] for _, k in split],
            [d.loc[k, "gain_same_selection_hi"] for _, k in split] - sg]
    ys = np.arange(3)[::-1]                          # whole family at the top, then the two halves it splits into
    ax[1].barh(ys, sg, xerr=serr, height=0.58, linewidth=0, color=[BLUE, BLUE, GREY],
               error_kw=dict(lw=0.6, capsize=1.5, ecolor=INK2))
    ax[1].set_yticks(ys)
    ax[1].set_yticklabels([lab for lab, _ in split], fontsize=6.3)
    ax[1].set_xlabel("gain in Spearman ρ (95% interval)")
    ax[1].set_xlim(0, max(sg) * 1.22)
    ax[1].set_ylim(-1.15, 2.5)
    ax[1].text(0.98, 0.02, f"the flank columns alone recover\n{sg[1] / sg[0] * 100:.0f}% of the whole family's gain",
               transform=ax[1].transAxes, ha="right", va="bottom", fontsize=6.3, color=INK2)
    ax[1].grid(axis="x", color=GRID, lw=0.5)
    ax[1].set_axisbelow(True)
    ax[1].set_title("DNA thermodynamics, by the columns it reads", fontsize=6.8, pad=4)
    _panel(ax[1], "b", dx=-0.38)
    fig.tight_layout(w_pad=1.2)
    return _save(fig, "fig6_families")


# ------------------------------------------------------------------ Figure 10: the families once genomic context is already in


def fig_families_on_a():
    """Figure 10: every family measured again on top of the 20-mer **plus family A**, which is the question figure 6 cannot answer.

    Figure 6 adds each family to the guide-derived baseline, so a family that reads flanking DNA is credited with information family A
    already carries, and two of the three tallest bars there are largely family A read through another instrument. This runs the same
    ablation from a baseline that already holds family A -- same folds, same 300-column selection, same three seeds, paired fold by
    fold (`ablation_on_a_paper_folds_summary.csv`). Panel (a) draws what each family adds once context is in, with the open marker and
    the dashed line showing where the same family sat against the plain baseline, so the collapse is visible rather than argued. Panel
    (b) asks it of the thermodynamics family's two halves: the eight columns that read flanking DNA against the twenty-two that are
    functions of the protospacer."""
    _style()
    f_on_a = R / "ablation_on_a_paper_folds_summary.csv"
    if not f_on_a.exists():                       # say which command produces it rather than fail on a missing path
        raise SystemExit(f"{f_on_a.name} is not in {R}: run `./run_ext.sh sgrna.cohorts.curated_ablation --paper-folds-on-a` first")
    d = pd.read_csv(f_on_a).set_index("family")
    fam = sorted((f for f in FAMILY if f in d.index), key=lambda f: d.loc[f, "gain_on_a"])
    g = d.loc[fam, "gain_on_a"].to_numpy()
    err = [g - d.loc[fam, "gain_on_a_lo"].to_numpy(), d.loc[fam, "gain_on_a_hi"].to_numpy() - g]
    alone = d.loc[fam, "gain_alone"].to_numpy()
    fig, ax = plt.subplots(1, 2, figsize=(DOUBLE * 0.95, 3.15), gridspec_kw=dict(width_ratios=[1.8, 1]))
    y = np.arange(len(fam))
    ax[0].barh(y, g, xerr=err, height=0.66, linewidth=0, color=[BLUE if f in TABLE3 else GREY for f in fam],
               error_kw=dict(lw=0.6, capsize=1.5, ecolor=INK2))
    for i, f in enumerate(fam):                       # where the family sat before family A was in the model
        if alone[i] == alone[i]:
            c = BLUE if f in TABLE3 else GREY
            ax[0].plot([g[i], alone[i]], [i, i], color=INK2, lw=0.6, ls=(0, (1.5, 1.5)), zorder=3)
            ax[0].plot([alone[i]], [i], marker="o", ms=3.6, mfc=_tint(c), mec=c, mew=0.7, ls="none", zorder=4)
        ax[0].text(max(g[i] + err[1][i], alone[i]) + 0.004, i, f"{int(d.loc[f, 'folds_positive'])}/{int(d.loc[f, 'n_folds'])}",
                   va="center", fontsize=5.8, color=INK2)
    ax[0].axvline(0, color=INK2, lw=0.5)
    ax[0].set_yticks(y)
    ax[0].set_yticklabels([FAMILY[f] for f in fam], fontsize=6.3)
    ax[0].set_xlabel("gain in Spearman ρ over the 20-mer plus family A (95% interval)")
    lo = min(0.0, float(np.min(g - err[0])))
    ax[0].set_xlim(lo - 0.006, max(float(np.nanmax(alone)), float(np.max(g + err[1]))) + 0.028)
    ax[0].grid(axis="x", color=GRID, lw=0.5)
    ax[0].set_axisbelow(True)
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    ax[0].legend(handles=[Patch(facecolor=BLUE, label="in Table 3"), Patch(facecolor=GREY, label="in the appendix"),
                          Line2D([], [], marker="o", ms=3.6, mfc=_tint(BLUE), mec=BLUE, mew=0.7, ls="none",
                                 label="the same family over the plain baseline")],
                 loc="lower right", fontsize=6.0, handlelength=1.3, handleheight=0.9)
    _panel(ax[0], "a", dx=-0.42)
    split = [("whole family", "d_mechanics"), ("flank columns only", "d_mechanics, flank columns only"),
             ("guide columns only", "d_mechanics, guide columns only")]
    sg = np.array([d.loc[k, "gain_on_a"] for _, k in split])
    serr = [sg - [d.loc[k, "gain_on_a_lo"] for _, k in split], [d.loc[k, "gain_on_a_hi"] for _, k in split] - sg]
    sa = np.array([d.loc[k, "gain_alone"] for _, k in split])
    ys = np.arange(3)[::-1]
    ax[1].barh(ys, sg, xerr=serr, height=0.58, linewidth=0, color=[BLUE, BLUE, GREY],
               error_kw=dict(lw=0.6, capsize=1.5, ecolor=INK2))
    for yi, v0, v1 in zip(ys, sg, sa):
        if v1 == v1:
            ax[1].plot([v0, v1], [yi, yi], color=INK2, lw=0.6, ls=(0, (1.5, 1.5)), zorder=3)
            ax[1].plot([v1], [yi], marker="o", ms=3.6, mfc=_tint(BLUE), mec=BLUE, mew=0.7, ls="none", zorder=4)
    ax[1].axvline(0, color=INK2, lw=0.5)
    ax[1].set_yticks(ys)
    ax[1].set_yticklabels([lab for lab, _ in split], fontsize=6.3)
    ax[1].set_xlabel("gain in Spearman ρ (95% interval)")
    ax[1].set_xlim(min(0.0, float(np.min(sg - serr[0]))) - 0.004, float(np.nanmax(sa)) * 1.15)
    ax[1].set_ylim(-1.15, 2.5)
    _keep = sg[1] / sa[1] if sa[1] else float("nan")
    ax[1].text(0.98, 0.02, f"the flank columns keep {_keep * 100:.0f}% of what they\nearned before family A was in the model",
               transform=ax[1].transAxes, ha="right", va="bottom", fontsize=6.3, color=INK2)
    ax[1].grid(axis="x", color=GRID, lw=0.5)
    ax[1].set_axisbelow(True)
    ax[1].set_title("DNA thermodynamics, by the columns it reads", fontsize=6.8, pad=4)
    _panel(ax[1], "b", dx=-0.38)
    fig.tight_layout(w_pad=1.2)
    return _save(fig, "fig10_families_on_a")


# ------------------------------------------------------------------ Figure 7: columns against information


def fig_columns():
    """Figure 7: a wider matrix is not more information. Panel (a) is Table 2 placed at the width each arm actually makes -- the
    published 364 positional indicators and what the hand-named blocks add to them, mean and sd over the 5 x 5 folds
    (`handnamed_split.csv`). The 46 features that can be recomputed from the protospacer and PAM add 46 columns and +0.0065; the 17
    that cannot add 17 columns and take 0.0007 off, so the arrow runs backwards. Panel (b) asks the same question at fifteen times
    the width: 412 portable columns against all 6,232 published ones on nested subsets of each fold's own training pool
    (`representation_scarce.csv`), as the paired difference over 25 folds with its 95% interval. The wide matrix is behind where
    labels are scarce and level at the full pool -- at no size does it buy anything."""
    _style()
    h = pd.read_csv(R / "handnamed_split.csv").set_index("arm")
    base = float(h.loc["base_364", "spearman"])
    fig, ax = plt.subplots(1, 2, figsize=(DOUBLE * 0.92, 2.5))
    # label, colour, marker, and the offset in points that puts the label beside its own point rather than over a neighbour
    ARM = {"base_364": ("364 indicators (published)", INK2, "o", (-13, 14), "left"),
           "+noncomputable_17": ("+ the 17 that cannot be recomputed", ORANGE, "v", (9, -1), "left"),
           "+computable_46": ("+ the 46 that can", BLUE, "^", (-9, -1), "right"),
           "+all_63": ("+ all 63", GREEN, "s", (9, -1), "left")}
    ax[0].axhline(base, color=INK2, lw=0.7, ls=(0, (1.5, 2)), zorder=1)
    lo, hi = 1.0, 0.0
    for arm, (lab, colour, marker, off, ha) in ARM.items():
        n_, r, sd = float(h.loc[arm, "n_columns"]), float(h.loc[arm, "spearman"]), float(h.loc[arm, "spearman_sd"])
        lo, hi = min(lo, r - sd), max(hi, r + sd)
        ax[0].errorbar([n_], [r], yerr=[[sd], [sd]], color=colour, marker=marker, ms=4.6, lw=0, elinewidth=0.7, capsize=1.6, zorder=3)
        ax[0].annotate(lab, (n_, r), textcoords="offset points", xytext=off, fontsize=6.0, color=colour, ha=ha, va="center")
    ax[0].set_xlabel("columns in the feature matrix")
    ax[0].set_ylabel("Spearman ρ, 5 seeds × 5 folds")
    ax[0].set_xlim(352, 448)
    ax[0].set_ylim(lo - 0.0009, hi + 0.0016)
    _clean(ax[0])
    _panel(ax[0], "a", dx=-0.2)
    sc = pd.read_csv(R / "representation_scarce.csv")
    wide = int(sc[sc.arm == "published_full"].n_columns.iloc[0])
    thin = int(sc[sc.arm == "portable"].n_columns.iloc[0])
    piv = sc.pivot_table(index=["n_train", "seed", "fold"], columns="arm", values="rho")
    sizes = sorted(sc.n_train.unique())
    mid, half, pos = [], [], []
    for n in sizes:
        v = (piv.xs(n, level="n_train").dropna()["portable"] - piv.xs(n, level="n_train").dropna()["published_full"]).to_numpy()
        mid.append(v.mean())
        half.append(float(stats.t.ppf(0.975, len(v) - 1) * v.std(ddof=1) / np.sqrt(len(v))))
        pos.append(int((v > 0).sum()))
    mid, half = np.array(mid), np.array(half)
    ax[1].axhline(0, color=INK2, lw=0.7)
    ax[1].errorbar(sizes, mid, yerr=half, color=BLUE, marker="o", ms=4.4, lw=0.9, elinewidth=0.7, capsize=2, zorder=3)
    for n, m_, h_, p_ in zip(sizes, mid, half, pos):
        ax[1].annotate(f"{p_}/25 folds", (n, m_ + h_), textcoords="offset points", xytext=(0, 4), fontsize=5.9,
                       color=INK2, ha="center")
    ax[1].set_xlabel("labelled guides the model is trained on")
    ax[1].set_ylabel(f"ρ, {thin} columns − ρ, all {wide:,}\n(paired over 25 folds, 95% interval)")
    ax[1].set_xticks(sizes)
    ax[1].set_xticklabels([f"{n:,}" for n in sizes])
    ax[1].set_ylim(min(mid - half) - 0.0035, max(mid + half) + 0.0045)
    ax[1].set_xlim(sizes[0] - (sizes[-1] - sizes[0]) * 0.16, sizes[-1] + (sizes[-1] - sizes[0]) * 0.16)
    _clean(ax[1])
    _panel(ax[1], "b", dx=-0.28)
    fig.tight_layout(w_pad=1.6)
    return _save(fig, "fig7_columns")


# ------------------------------------------------------------------ Figure 8: every model against crisprHAL 2


def fig_models():
    """Figure 8: Table 11, against the ceiling and as paired differences. Every model is scored on the same 15 whole-gene folds
    (3 seeds x 5 folds), so panel (a) places each at its mean rho beside the ceiling the screen's own replicate agreement allows,
    and panel (b) gives the mean of its per-fold difference from crisprHAL 2 at its published settings, with the 95% interval of
    that paired difference and the folds the lead holds in. This is the figure's reason to exist: the table's three tuned arms span
    0.0007 and their intervals overlap almost entirely, so their order in the table is not a ranking, which a column of means
    cannot show. FACER default and tuned, BoostMEC and crisprHAL 2 are paired fold by fold through `_fold_scores`; the two library
    arms come from the paired columns of `lgb_vs_xgb.csv`, which carries no per-fold scores."""
    _style()
    sc = _fold_scores()
    lx = pd.read_csv(R / "lgb_vs_xgb.csv").set_index("model")
    hal = sc["crisprHAL 2"]
    # paper's labels; `key` is the row in _fold_scores, or the row of lgb_vs_xgb.csv when there are no per-fold scores
    MODELS = [("CatBoost (tuned)", "cat167x", False), ("LightGBM (tuned)", "lgb045x", False),
              ("Tuned FACER", "FACER tuned", True), ("Untuned FACER", "FACER default", True),
              ("crisprHAL 2 (retrained)", "crisprHAL 2", True), ("BoostMEC (retrained)", "BoostMEC", True)]
    mean, lead, half, ahead, n_f = {}, {}, {}, {}, {}
    for label, key, paired in MODELS:
        if paired:
            v = sc[key]
            mean[label] = float(v.mean())
            n_f[label] = len(v)
            if key != "crisprHAL 2":
                dv = v - hal
                lead[label], ahead[label] = float(dv.mean()), int((dv > 0).sum())
                half[label] = float(stats.t.ppf(0.975, len(dv) - 1) * dv.std(ddof=1) / np.sqrt(len(dv)))
        else:
            mean[label] = float(lx.loc[key, "mean"])
            n_f[label] = int(lx.loc[key, "n_folds"])
            lead[label] = float(lx.loc[key, "lead_mean_vs_crisprhal"])
            ahead[label] = int(lx.loc[key, "folds_ahead_vs_crisprhal"])
            n = int(lx.loc[key, "n_paired_vs_crisprhal"])
            half[label] = float(stats.t.ppf(0.975, n - 1) * float(lx.loc[key, "lead_sd_vs_crisprhal"]) / np.sqrt(n))
    # the two sources must agree where they overlap, or the panels are drawn from different runs
    for label, key in (("Tuned FACER", "FACER tuned"), ("Untuned FACER", "FACER default")):
        assert abs(mean[label] - float(lx.loc[key, "mean"])) < 5e-4, f"{label}: _fold_scores and lgb_vs_xgb.csv disagree"
    labels = [m[0] for m in MODELS]
    ours = {"CatBoost (tuned)", "LightGBM (tuned)", "Tuned FACER", "Untuned FACER"}
    fig, ax = plt.subplots(1, 2, figsize=(DOUBLE * 0.96, 2.95), gridspec_kw=dict(width_ratios=[1, 1.08]))
    y = np.arange(len(labels))[::-1]
    _, _, _, rep_rho, ceil = _ceiling()
    ax[0].barh(y, [mean[l] for l in labels], height=0.64, linewidth=0,
               color=[BLUE if l in ours else ORANGE for l in labels])
    for yi, l in zip(y, labels):
        ax[0].text(mean[l] + 0.012, yi, f"{mean[l]:.4f}", va="center", fontsize=6.0, color=INK2, zorder=5,
                   bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
    ax[0].axvline(ceil, color=GREEN, lw=0.8, ls=(0, (1.5, 2)), zorder=4)
    ax[0].text(ceil - 0.012, len(labels) - 0.4, f"ceiling {ceil:.3f} ", fontsize=6.0, color=GREEN, va="top", ha="right")
    ax[0].axvline(0.7, color=INK2, lw=0.8, ls=(0, (1.5, 2)), zorder=4)
    ax[0].text(0.7 - 0.012, -0.62, "the field's 0.7", fontsize=6.0, color=INK2, va="bottom", ha="right")
    ax[0].set_yticks(y)
    ax[0].set_yticklabels(labels, fontsize=6.3)
    ax[0].set_xlabel("Spearman ρ, 15 whole-gene folds")
    ax[0].set_xlim(0, ceil * 1.1)
    ax[0].grid(axis="x", color=GRID, lw=0.5)
    ax[0].set_axisbelow(True)
    _panel(ax[0], "a", dx=-0.46)
    dl = [l for l in labels if l in lead]
    yd = np.arange(len(dl))[::-1]
    ax[1].barh(yd, [lead[l] for l in dl], xerr=[[half[l] for l in dl], [half[l] for l in dl]], height=0.6, linewidth=0,
               color=[BLUE if l in ours else ORANGE for l in dl], error_kw=dict(lw=0.6, capsize=1.6, ecolor=INK2))
    for yi, l in zip(yd, dl):
        off = half[l] + 0.004 if lead[l] > 0 else -half[l] - 0.004
        ax[1].text(lead[l] + off, yi, f"{ahead[l]}/{n_f[l]}", va="center", fontsize=5.9, color=INK2,
                   ha="left" if lead[l] > 0 else "right")
    ax[1].axvline(0, color=INK2, lw=0.7)
    ax[1].text(0, len(dl) - 0.3, " crisprHAL 2", fontsize=6.0, color=INK2, va="top")
    ax[1].set_yticks(yd)
    ax[1].set_yticklabels(dl, fontsize=6.3)
    ax[1].set_xlabel("Spearman ρ minus crisprHAL 2, paired by fold (95% interval)")
    ax[1].set_xlim(min(lead[l] - half[l] for l in dl) - 0.026, max(lead[l] + half[l] for l in dl) + 0.016)
    ax[1].grid(axis="x", color=GRID, lw=0.5)
    ax[1].set_axisbelow(True)
    _panel(ax[1], "b", dx=-0.44)
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(facecolor=BLUE, label="this project's representation"),
                        Patch(facecolor=ORANGE, label="published predictor")],
               loc="lower center", ncol=2, fontsize=6.3, handlelength=1.3, handleheight=0.9, bbox_to_anchor=(0.5, -0.015))
    fig.tight_layout(w_pad=1.1, rect=(0, 0.055, 1, 1))
    return _save(fig, "fig8_models")

def _median_ci(v, n_boot=2000, seed=0):
    """Median and a 95% bootstrap interval over the repeats."""
    v = np.asarray(v, float)
    rng = np.random.default_rng(seed)
    med = float(np.median(v))
    if len(v) < 3:
        return med, med, med
    b = np.median(rng.choice(v, size=(n_boot, len(v)), replace=True), axis=1)
    return med, float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))










def fig_memory(ax=None):
    """Figure 9 -- resident memory against elapsed time, one curve per model of the efficiency table.

    The table reports a peak and a training time, two scalars. A peak says how much memory had to be available but not for how
    long; `memory`'s own docstring records an arm whose peak moved by a factor of five between runs. The curve carries both: the
    height is the peak, the area under it is the memory-seconds, and the shape says whether a fit holds the machine for its whole
    length or touches a high mark once. Panel (b) plots the three quantities together, so that two models with the same peak and
    very different occupations are not read as the same cost.

    Drawn from `cost_trace_models.csv` (`cost --what models`), the median repetition of each model, from the rows traced with
    **no thread cap** -- the instrument Table 12's training column is measured on, which pins threads for inference and not for
    fitting. Until 18 December this figure was drawn from the four-thread rows, which are still in the file under `threads == 4`;
    the switch was made because those times were not the table's and these are, to 7% on CPU-seconds for the five tree models
    (`report_checks_R6`). crisprHAL 2 is the exception at 1.23x on CPU-seconds and 1.71x on wall clock for reasons not
    established, so its bar is this figure's own figure and not the table's; the tree models' are both.
    """
    d = pd.read_csv(R / "cost_trace_models.csv").query("threads == 0")      # unpinned: Table 12's instrument (sections 133, 134)
    d = d[d["rep"] == d["rep"].min()].copy()
    g = pd.read_csv(R / "cost_trace_summary_models.csv").query("threads == 0").set_index("config")

    # Okabe-Ito, which is colourblind-safe by construction: eight models need identity, and the two-hue house palette cannot
    # carry four tree ensembles that overlap. Each pre-filter arm is its parent's colour, dashed, so the pair reads as a pair.
    STYLE = {
        "crisprHAL 2":                     ("#D55E00", "-",  1.7),
        "BoostMEC":                        ("#E69F00", "-",  1.2),
        "CatBoost (tuned)":                ("#009E73", "-",  1.0),
        "LightGBM (tuned)":                ("#56B4E9", "-",  1.0),
        "FACER tuned":                     ("#0072B2", "-",  1.2),
        "FACER default":                   ("#000000", "-",  1.7),
        "FACER tuned, var2000 selector":   ("#0072B2", "--", 1.0),
        "FACER default, var2000 selector": ("#000000", "--", 1.0),
    }
    order = [c for c in STYLE if c in set(d["config"])]
    lab = {c: c.replace(", var2000 selector", ", pre-filter") for c in order}

    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 3.1))

    a = axes[0]
    for c in order:
        q = d[d["config"] == c].sort_values("t_s")
        col, ls, lw = STYLE[c]
        a.plot(q["t_s"], q["rss_gb"], color=col, linestyle=ls, linewidth=lw, label=lab[c], alpha=0.9)
    a.set_xscale("log")
    a.set_xlim(0.2, 3000)                       # below 0.2 s every curve is the interpreter starting up, and flat
    a.set_xlabel("elapsed time (s), log scale")
    a.set_ylabel("resident memory (GB)")
    a.set_title("(a) one fit per model", fontsize=7, loc="left")
    a.legend(fontsize=5.2, frameon=False, loc="lower right", handlelength=1.8, labelspacing=0.3)  # upper left sat on the dashed arms

    # Panel (b) was a peak-against-time scatter and five of the eight models landed in one cluster with their labels on top of
    # each other. Bars on a named axis cannot collide, and memory-seconds is the quantity the table has no column for.
    b = axes[1]
    gs = g.loc[order, "gb_seconds"].sort_values()
    ys = np.arange(len(gs))
    b.barh(ys, gs.to_numpy(), color=[STYLE[c][0] for c in gs.index], alpha=0.85, height=0.68)
    b.set_yticks(ys)
    b.set_yticklabels([lab[c] for c in gs.index], fontsize=5.6)
    b.set_xscale("log")
    b.set_xlim(4, 120000)                       # room for the longest value label inside the axes
    for y_, c in zip(ys, gs.index):
        b.annotate(f"{gs[c]:,.0f} GB-s  ({g.loc[c, 'wall_s']:,.0f} s)", xy=(gs[c], y_), xytext=(4, 0),
                   textcoords="offset points", va="center", fontsize=5.0, color=STYLE[c][0])
    b.set_xlabel("memory held through the fit (GB-seconds)")
    b.set_title("(b) the quantity the table has no column for", fontsize=7, loc="left")

    for a_ in axes:
        a_.grid(alpha=0.25, linewidth=0.4)
        for sp in ("top", "right"):
            a_.spines[sp].set_visible(False)
    fig.tight_layout()
    return _save(fig, "fig9_memory")


# ------------------------------------------------------------------ The hook: the claim and what it buys


def fig_hook():
    """The opening figure: the claim on the left, its consequence on the right.

    Added 18 December 2026 after the figure review. Until then figure 1 was `fig1_reach`, whose two panels both answer
    objections -- is the signal local, were the windows chosen after a sweep -- that a reader only has once they believe there
    is an effect. Neither panel states the result. This one does, from panels that were already drawn and sat sixth and third:
    (a) the family ablation of `ablation_paper_folds_summary.csv`, which says genomic context is the largest of eleven
    families, and (b) accuracy against the cost of one prediction, which says what a model built on it costs. Both numbers in
    the annotations are computed here, not quoted.
    """
    _style()
    d = pd.read_csv(R / "ablation_paper_folds_summary.csv").set_index("family")
    fam = sorted((f for f in FAMILY if f in d.index), key=lambda f: d.loc[f, "gain_same_selection"])
    g = d.loc[fam, "gain_same_selection"].to_numpy()
    err = [g - d.loc[fam, "gain_same_selection_lo"].to_numpy(), d.loc[fam, "gain_same_selection_hi"].to_numpy() - g]
    fig, ax = plt.subplots(1, 2, figsize=(DOUBLE * 0.96, 2.9), gridspec_kw=dict(width_ratios=[1.5, 1]))

    y = np.arange(len(fam))
    ax[0].barh(y, g, xerr=err, height=0.68, linewidth=0,
               color=[BLUE if f == "a_flank" else GREY for f in fam],
               error_kw=dict(lw=0.6, capsize=1.5, ecolor=INK2))
    ax[0].axvline(0, color=INK2, lw=0.5)
    ax[0].set_yticks(y)
    ax[0].set_yticklabels([FAMILY[f] for f in fam], fontsize=6.3)
    ax[0].get_yticklabels()[fam.index("a_flank")].set_fontweight("bold")
    ax[0].set_xlabel("gain in Spearman ρ over the guide-derived baseline (95% interval)")
    ax[0].set_xlim(-0.012, max(g) + err[1][-1] + 0.072)
    ax[0].grid(axis="x", color=GRID, lw=0.5)
    ax[0].set_axisbelow(True)
    gA = float(d.loc["a_flank", "gain_same_selection"])
    nA = int(d.loc["a_flank", "folds_positive_same_selection"]), int(d.loc["a_flank", "n_folds"])
    iA = fam.index("a_flank")
    ax[0].text(g[iA] + err[1][iA] + 0.005, iA, f"+{gA:.3f}\n{nA[0]}/{nA[1]} folds",
               fontsize=6.4, color=INK, ha="left", va="center", fontweight="bold", linespacing=1.25)
    _panel(ax[0], "a", dx=-0.44)

    sc = _fold_scores()
    inf = pd.read_csv(R / "cost_repeats_inference.csv")
    order = [("FACER default", BLUE, "o"), ("FACER tuned", GREEN, "s"), ("crisprHAL 2", ORANGE, "D"), ("BoostMEC", PURPLE, "^")]
    cost = {}
    for name, colour, marker in order:
        med, lo, hi = _median_ci(inf[(inf.model == name) & (inf.batch == 100)].ms_per_guide.to_numpy())
        cost[name] = med
        v, e = float(sc[name].mean()), float(sc[name].std(ddof=1))
        ax[1].errorbar([med], [v], xerr=[[med - lo], [hi - med]], yerr=[[e], [e]], color=colour, marker=marker,
                       ms=4.4, lw=0, elinewidth=0.7, capsize=1.5, zorder=3)
        dx, ha = (7, "left") if name != "crisprHAL 2" else (-7, "right")
        ax[1].annotate(name, (med, v), textcoords="offset points", xytext=(dx, -0.5), fontsize=6.0, color=colour,
                       va="center", ha=ha)
    ax[1].set_xscale("log")
    ax[1].set_xlim(cost["FACER default"] / 4.0, cost["crisprHAL 2"] * 4.0)
    ax[1].set_xlabel("cost of one prediction (ms per guide)", fontsize=6.6)
    ax[1].set_ylabel("Spearman ρ, 15 whole-gene folds")
    ax[1].grid(axis="y", color=GRID, lw=0.5)
    ax[1].set_axisbelow(True)
    # the whole published-to-tuned distance, against which family A's own gain is stated
    span = float(sc["FACER tuned"].mean() - sc["crisprHAL 2"].mean())
    ax[1].text(0.02, 0.02, f"+{span:.3f} from crisprHAL 2 to tuned;\nfamily A alone is {gA / span:.1f}× that",
               transform=ax[1].transAxes, fontsize=6.0, color=INK2, va="bottom", ha="left", linespacing=1.3)
    _panel(ax[1], "b", dx=-0.26)
    fig.tight_layout(w_pad=1.3)
    return _save(fig, "fig_hook")


# ---------------------------------------------------------------- Fig 7: the evaluation pipeline

PAPER = ("hook", "signal", "reach", "accuracy_cost", "labels", "families", "families_on_a", "models", "ceiling", "columns",
         "composition", "memory")
FIGS = {"hook": fig_hook, "reach": fig_reach, "signal": fig_signal, "accuracy_cost": fig_accuracy_cost,
        "labels": fig_labels, "families": fig_families, "columns": fig_columns, "models": fig_models,
        "memory": fig_memory, "ceiling": fig_ceiling, "composition": fig_composition,
        "families_on_a": fig_families_on_a}

# The arc the figure review of 18 December 2026 settled. The file names are this module's stable identifiers and carry the
# numbering the figures had before that review, not the one the arc implies: renumbering the files would silently break the
# Doc's captions and `PROGRESS_REPORT.md`, so the numbers are fixed when the manuscript is assembled, from this order.
ARC = (("hook", "hook"), ("signal", "mechanism"), ("reach", "evidence"), ("accuracy_cost", "evidence"),
       ("labels", "application"))
SUPPLEMENT = ("families", "families_on_a", "models", "ceiling", "columns", "composition", "memory")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Draw the paper's figures from the stored result files.")
    ap.add_argument("--fig", default="paper", help="paper (default, all twelve), or comma-separated keys of FIGS")
    a = ap.parse_args(argv)
    want = list(PAPER) if a.fig in ("paper", "all") else [k.strip() for k in a.fig.split(",") if k.strip()]
    bad = [k for k in want if k not in FIGS]
    if bad:
        raise SystemExit(f"unknown figure key(s) {bad}; choose from {', '.join(FIGS)} or paper")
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
