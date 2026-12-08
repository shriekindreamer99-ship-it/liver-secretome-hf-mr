import os
"""Render the Fig. 2 print proof from the frozen detectability and precision tables."""

from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import NullLocator, PercentFormatter
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
FROZEN = ROOT / "outputs/final_postfreeze"
DESTINATION = ROOT / "outputs/manuscript/main_figures/Fig2"
WIDTH_MM = 182
HEIGHT_MM = 133
TOTAL = 117
INK = "#1B303C"
BLUE = "#225F80"
TEAL = "#007F78"
CLAY = "#D8A28A"
MIST = "#AFCAD9"
PEARL = "#E7EAED"
MUTED = "#506472"
RULE = "#D1DADF"
FIELD = "#F1F3F5"
HATCH = "#788895"
WHITE = "#FFFFFF"


def at(fig, x, y, text, **kwargs):
    return fig.text(x / WIDTH_MM, 1 - y / HEIGHT_MM, text, **({"va": "top"} | kwargs))


def axes(fig, x, top, width, height):
    return fig.add_axes([x / WIDTH_MM, 1 - (top + height) / HEIGHT_MM,
                         width / WIDTH_MM, height / HEIGHT_MM])


def rule(fig, y):
    fig.add_artist(Line2D([18.8 / WIDTH_MM, 176 / WIDTH_MM],
                          [1 - y / HEIGHT_MM] * 2, transform=fig.transFigure,
                          color=RULE, linewidth=0.65))


def load_inputs():
    curves = pd.read_csv(FROZEN / "a1_mde_cumulative.csv")
    counts = pd.read_csv(FROZEN / "a1_scenario_counts.csv")
    assert curves.groupby("outcome").size().to_dict() == {"HERMES2 HF": 98, "LV mass": 109}
    assert curves.groupby(["outcome", "gene"]).size().eq(1).all()
    assert curves.n_total.eq(TOTAL).all()
    for _, group in curves.groupby("outcome"):
        ordered = group.sort_values("rank")
        assert ordered.mde.is_monotonic_increasing
        assert np.allclose(ordered.cdf_all, np.arange(1, len(group) + 1) / TOTAL)
        assert ordered.n_untestable.eq(TOTAL - len(group)).all()
    assert counts.denominator.eq(TOTAL).all()
    assert counts[["all_ci_inside", "all_ci_over", "untestable"]].sum(axis=1).eq(TOTAL).all()
    assert counts.groupby("outcome").untestable.first().to_dict() == {"HERMES2 HF": 19, "LV mass": 8}
    first_hf = counts[(counts.outcome == "HERMES2 HF") & (counts.scenario_percent == 5)]
    assert first_hf[["all_ci_inside", "all_ci_over", "untestable"]].iloc[0].tolist() == [47, 51, 19]
    hf = counts[counts.outcome.eq("HERMES2 HF")]
    delta = hf.scenario_percent / 100
    assert np.allclose(hf.near_zero_or_low, 1 / (1 + delta))
    assert np.allclose(hf.near_zero_or_high, 1 + delta)
    return curves, counts


def draw_detectability(ax, curve, heart_failure):
    x = np.expm1(curve.mde.to_numpy()) if heart_failure else curve.mde.to_numpy()
    y = curve.cdf_all.to_numpy()
    ceiling = y[-1]
    x_min, x_max = .009, .59 if heart_failure else .58
    assert x_min < x.min() <= x.max() < x_max

    ax.set_xscale("log")
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set(xlim=(x_min, x_max), ylim=(0, 1), yticks=np.linspace(0, 1, 5))
    ticks = [.01, .02, .05, .10, .20, .50]
    ax.set_xticks(ticks, [f"{t + int(heart_failure):.2f}" for t in ticks])
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    ax.axhspan(ceiling, 1, color=FIELD, lw=0, zorder=0)
    ax.grid(axis="y", color=RULE, linewidth=.46, zorder=1)
    ax.axhline(ceiling, color=MUTED, linewidth=.66, dashes=(2.3, 2.3), zorder=2)
    ax.step(np.r_[x_min, x, x_max], np.r_[0, y, ceiling], where="post",
            lw=1.6, color=BLUE, zorder=3, solid_capstyle="butt")
    ax.text(.983, (1 + ceiling) / 2, f"{TOTAL - len(curve)} untestable",
            ha="right", va="center", transform=ax.transAxes,
            color=MUTED, fontsize=7.3)
    ax.text(.983, ceiling - .061, f"{ceiling:.1%}", ha="right", va="center",
            transform=ax.transAxes, color=BLUE, fontsize=12, weight="bold",
            bbox={"facecolor": WHITE, "edgecolor": "none", "pad": .8}, zorder=4)
    ax.set_xlabel("Minimum detectable OR (increase)" if heart_failure
                  else "Minimum detectable effect (SD)", labelpad=4.3)


def draw_precision(ax, counts, heart_failure):
    rows = np.arange(len(counts))
    left = np.zeros(len(counts), dtype=int)
    ax.set(xlim=(0, TOTAL), ylim=(2.49, -.49))
    ax.set_xticks(np.linspace(0, TOTAL, 5), ["0%", "25%", "50%", "75%", "100%"])
    if heart_failure:
        labels = [f"{r.near_zero_or_low:.3f}–{r.near_zero_or_high:.2f}"
                  for r in counts.itertuples()]
    else:
        labels = [f"±{r.cut_beta:.2f} SD" for r in counts.itertuples()]
    ax.set_yticks(rows, labels)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=5.1)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color=RULE, linewidth=.44)
    for field, fill, edge, hatch, text_color, weight in [
        ("all_ci_inside", TEAL, WHITE, None, WHITE, "bold"),
        ("all_ci_over", CLAY, WHITE, None, INK, "normal"),
        ("untestable", PEARL, HATCH, "//", INK, "normal"),
    ]:
        values = counts[field].to_numpy()
        ax.barh(rows, values, left=left, height=.40, color=fill, edgecolor=edge,
                hatch=hatch, linewidth=.38, zorder=2)
        for row, start, count in zip(rows, left, values):
            ax.text(start + count / 2, row, str(count), ha="center", va="center",
                    fontsize=8.2, color=text_color, weight=weight, zorder=3)
        left += values


def main():
    for name in ("Arial.ttf", "Arial Bold.ttf"):
        path = Path("licensed-times-new-roman") / name
        if path.exists():
            font_manager.fontManager.addfont(str(path))
    mpl.rcParams.update({
        "font.family": ["Arial", "DejaVu Sans"], "font.size": 8,
        "axes.labelsize": 8.25, "axes.linewidth": .64, "axes.edgecolor": INK,
        "axes.labelcolor": INK, "axes.spines.top": False, "axes.spines.right": False,
        "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "xtick.color": MUTED,
        "ytick.color": MUTED, "xtick.major.size": 2.6, "ytick.major.size": 2.6,
        "xtick.major.width": .58, "ytick.major.width": .58, "text.color": INK,
        "hatch.linewidth": .42, "pdf.fonttype": 42, "figure.facecolor": WHITE,
    })
    curves, counts = load_inputs()
    fig = plt.figure(figsize=(WIDTH_MM / 25.4, HEIGHT_MM / 25.4))
    rule(fig, 18.2)
    rule(fig, 81.7)
    at(fig, 5.2, 49.5, "Share of all 117 proteins", rotation=90, va="center",
       ha="center", fontsize=8.25)

    for index, (key, heading, left, letter_x) in enumerate([
        ("LV mass", "Left ventricular mass", 18.8, 7.6),
        ("HERMES2 HF", "Heart failure", 106.3, 94.9),
    ]):
        curve = curves[curves.outcome.eq(key)].sort_values("rank")
        scenario = counts[counts.outcome.eq(key)].sort_values("scenario_percent")
        at(fig, left, 4.8, heading, fontsize=12.7, weight="bold")
        cohort = "  ·  HERMES2" if index else ""
        at(fig, left, 11.7, f"{len(curve)}/{TOTAL} estimable{cohort}",
           fontsize=8.05, color=MUTED)
        at(fig, letter_x, 21.2, "AB"[index], fontsize=11, weight="bold")
        at(fig, left, 21.8, "Theoretical detectability", fontsize=9.45)
        draw_detectability(axes(fig, left, 28.1, 69.7, 42.0), curve, bool(index))
        at(fig, letter_x, 84.7, "CD"[index], fontsize=11, weight="bold")
        at(fig, left, 85.3, "Observed precision", fontsize=9.45)
        draw_precision(axes(fig, left, 91.3, 69.7, 22.8), scenario, bool(index))

    at(fig, 97.4, 120.4, "Share of all 117 proteins", ha="center", fontsize=8.25)
    legend = [
        Patch(facecolor=TEAL, edgecolor="none", label="CI entirely within bounds"),
        Patch(facecolor=CLAY, edgecolor="none", label="CI extends beyond bounds"),
        Patch(facecolor=PEARL, edgecolor=HATCH, linewidth=.38, hatch="//", label="Untestable"),
    ]
    fig.legend(handles=legend, frameon=False, loc="center",
               bbox_to_anchor=(97.4 / WIDTH_MM, 1 - 128 / HEIGHT_MM), ncol=3,
               fontsize=7.55, handlelength=1.65, handletextpad=.58, columnspacing=1.5)
    output = DESTINATION / "Fig2_print_proof"
    fig.savefig(output.with_suffix(".pdf"), facecolor=WHITE,
                metadata={"Title": "Figure 2 | Detectability and observed precision"})
    fig.savefig(output.with_suffix(".png"), dpi=600, facecolor=WHITE)
    plt.close(fig)


if __name__ == "__main__":
    main()
