#!/usr/bin/env python3
"""Generate Chapter 3 publication figures for exp-02-phylogenetic-distance.

Outputs (300 DPI PNG + vector PDF) to results/figures/:
  - fig03_tier_shift_contiguity_misassemblies.{pdf,png}
  - fig04_failure_mode_taxonomy.{pdf,png}
  - fig05_per_class_heatmap.{pdf,png}
  - fig06_pareto_and_runtime.{pdf,png}

Reads exclusively from results/summary_tables/*.tsv using dynamic relative paths
(zero host paths). Uses Okabe-Ito colorblind-safe palette.
Python 3.11 compatible (no backslashes inside f-strings).
"""

from __future__ import annotations

import os
import tempfile
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "mpl_exp02"))

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import LinearSegmentedColormap, SymLogNorm
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Paths & Okabe-Ito Palette
# ---------------------------------------------------------------------------
EXP02_DIR = Path(__file__).resolve().parents[2]
SUM_DIR = EXP02_DIR / "results" / "summary_tables"
FIG_DIR = EXP02_DIR / "results" / "figures"

COL_TARGET = "#7F7F7F"
COL_MEDUSA = "#E69F00"
COL_MULTICSAR = "#0072B2"
COL_RAGOUT = "#009E73"
COL_ALERT = "#D55E00"
COL_CLONAL = "#CC79A7"

TOOLS = ["Medusa", "Multi-CSAR", "Ragout"]
TOOL_DISPLAY = {
    "Medusa": "MeDuSa",
    "Multi-CSAR": "Multi-CSAR",
    "Ragout": "Ragout",
}
TOOL_COLOR = {
    "Medusa": COL_MEDUSA,
    "Multi-CSAR": COL_MULTICSAR,
    "Ragout": COL_RAGOUT,
}
CLONAL_CLASS = "Alphaproteobacteria"


def configure_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 11.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.2,
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": "#222222",
        "ytick.color": "#222222",
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.8,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "hatch.linewidth": 0.8,
    })


def abbrev_species(sp: str) -> str:
    parts = sp.strip().split()
    if len(parts) >= 2:
        return f"{parts[0][0]}. {' '.join(parts[1:])}"
    return sp


def fmt_p(p: float) -> str:
    if pd.isna(p):
        return "NA"
    if p < 0.0001:
        return "<0.0001"
    if p < 0.001:
        return f"{p:.4f}"
    if p < 0.01:
        return f"{p:.4f}"
    return f"{p:.3f}"


def fmt_p_eq(p: float) -> str:
    if pd.isna(p):
        return "p = NA"
    if p < 0.0001:
        return "p < 0.0001"
    return f"p = {fmt_p(p)}"


def save_both(fig: plt.Figure, stem: str) -> None:
    out_pdf = FIG_DIR / f"{stem}.pdf"
    out_png = FIG_DIR / f"{stem}.png"
    fig.savefig(out_pdf, bbox_inches="tight", pad_inches=0.22)
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.22)
    plt.close(fig)


def draw_bracket(
    ax: plt.Axes,
    x1: float,
    x2: float,
    y: float,
    h: float,
    text: str,
    color: str = "#222222",
    fontsize: float = 7.9,
    bold: bool = False,
) -> None:
    ax.plot([x1, x1, x2, x2], [y - h, y, y, y - h], color=color, linewidth=1.0, zorder=7)
    ax.text(
        (x1 + x2) / 2.0,
        y + h * 0.35,
        text,
        ha="center",
        va="bottom",
        fontsize=fontsize,
        color=color,
        fontweight="bold" if bold else "normal",
        zorder=8,
    )


def get_wilcoxon_row(
    w_df: pd.DataFrame,
    cohort: str,
    metric: str,
    tool: str,
    ragout_mode: str,
) -> pd.Series:
    sub = w_df[
        (w_df["cohort"] == cohort)
        & (w_df["metric"] == metric)
        & (w_df["scaffolder"] == tool)
        & (w_df["ragout_mode"] == ragout_mode)
    ]
    return sub.iloc[0]


def get_friedman_row(
    f_df: pd.DataFrame,
    cohort: str,
    tier: str,
    metric: str,
) -> pd.Series:
    sub = f_df[
        (f_df["cohort"] == cohort)
        & (f_df["tier"] == tier)
        & (f_df["metric"] == metric)
    ]
    return sub.iloc[0]


def get_spearman_row(
    sp_df: pd.DataFrame,
    scope: str,
    tool: str,
    covariate: str,
    outcome: str,
) -> pd.Series:
    sub = sp_df[
        (sp_df["scope"] == scope)
        & (sp_df["scaffolder"] == tool)
        & (sp_df["covariate"] == covariate)
        & (sp_df["outcome"] == outcome)
    ]
    return sub.iloc[0]


# ---------------------------------------------------------------------------
# Figure 3: Paired Tier-Shift (auNGA_norm & Extensive Misassemblies)
# ---------------------------------------------------------------------------
def plot_fig03(
    master: pd.DataFrame,
    desc: pd.DataFrame,
    w_tier: pd.DataFrame,
    fried: pd.DataFrame,
) -> None:
    fig, (ax_a, ax_b) = plt.subplots(
        1, 2,
        figsize=(15.4, 7.6),
        gridspec_kw={"wspace": 0.27},
    )
    fig.subplots_adjust(left=0.06, right=0.98, top=0.77, bottom=0.195)

    target_desc = desc[
        (desc["cohort"] == "true_cross_sp_12")
        & (desc["tier"] == "SAME_SP")
        & (desc["assembly"] == "Target")
    ].iloc[0]
    tgt_aunga = float(target_desc["auNGA_norm_med"])
    tgt_mis = float(target_desc["mis_med"])

    true_df = master[master["cohort_flag"] == "true_cross_species"]
    clonal_df = master[master["cohort_flag"] == "clonal_genus_control"]

    pair_offset = 0.19
    centers = [0.0, 1.0, 2.0]

    panel_specs = [
        (ax_a, "auNGA_norm_itt", "auNGA_norm", tgt_aunga, "A. Normalized Contiguity (auNGA_norm, ITT)"),
        (ax_b, "misassemblies_itt", "misassemblies", tgt_mis, "B. Extensive # Misassemblies (ITT, symlog)"),
    ]

    for ax, col_itt, metric_key, tgt_val, title in panel_specs:
        # Subtle vertical dividers between tool groups
        ax.axvline(0.5, color="#D8DEE6", linestyle="-", linewidth=0.9, zorder=0)
        ax.axvline(1.5, color="#D8DEE6", linestyle="-", linewidth=0.9, zorder=0)

        # Target baseline
        ax.axhline(tgt_val, color=COL_TARGET, linestyle="--", linewidth=1.3, zorder=1)

        xticks = []
        xlabels = []

        for cx, tool in zip(centers, TOOLS):
            col = TOOL_COLOR[tool]
            x_same = cx - pair_offset
            x_diff = cx + pair_offset
            xticks.extend([x_same, x_diff])
            xlabels.extend(["SAME_SP", "DIFF_SP"])

            sub_t = true_df[true_df["scaffolder"] == tool]
            s_df = sub_t[sub_t["tier"] == "SAME_SP"].set_index("class_name")
            d_df = sub_t[sub_t["tier"] == "DIFF_SP"].set_index("class_name")
            classes = sorted(s_df.index.intersection(d_df.index))

            same_vals = s_df.loc[classes, col_itt].to_numpy(dtype=float)
            diff_vals = d_df.loc[classes, col_itt].to_numpy(dtype=float)

            # Boxplots on true_cross_sp_12
            bp = ax.boxplot(
                [same_vals, diff_vals],
                positions=[x_same, x_diff],
                widths=0.23,
                patch_artist=True,
                showfliers=False,
                zorder=2,
                whiskerprops=dict(color=col, linewidth=1.1, alpha=0.85),
                capprops=dict(color=col, linewidth=1.1, alpha=0.85),
                medianprops=dict(color=col, linewidth=2.4, zorder=4),
            )
            bp["boxes"][0].set(facecolor=col, edgecolor=col, alpha=0.26, linewidth=1.1)
            bp["boxes"][1].set(facecolor=col, edgecolor=col, alpha=0.11, linewidth=1.1)

            # Subtle deterministic horizontal jitter so coincident points stay readable
            rng_offsets = np.linspace(-0.045, 0.045, len(classes))
            # Sort classes by diff value for clean pairing spread
            classes_sorted = sorted(classes, key=lambda c: float(d_df.loc[c, col_itt]))

            for j, cls in enumerate(classes_sorted):
                y_s = float(s_df.loc[cls, col_itt])
                y_d = float(d_df.loc[cls, col_itt])
                dx = float(rng_offsets[j]) * (0.7 if tool != "Ragout" else 0.85)
                px_s = x_same + dx
                px_d = x_diff + dx

                ax.plot(
                    [px_s, px_d],
                    [y_s, y_d],
                    color="#9AA5B1",
                    linewidth=0.9,
                    alpha=0.52,
                    zorder=3,
                )

                # SAME_SP point (all SUCCESS)
                ax.scatter(
                    [px_s], [y_s],
                    s=34, color=col, edgecolor="white", linewidth=0.5,
                    marker="o", alpha=0.90, zorder=5,
                )

                # DIFF_SP point distinguished by outcome
                status_d = str(d_df.loc[cls, "status"])
                is_noop_d = bool(d_df.loc[cls, "is_noop"])
                if status_d == "FAILED":
                    ax.scatter(
                        [px_d], [y_d],
                        s=60, color=COL_ALERT, edgecolor="white", linewidth=0.6,
                        marker="X", alpha=0.96, zorder=6,
                    )
                elif is_noop_d:
                    ax.scatter(
                        [px_d], [y_d],
                        s=44, facecolor="white", edgecolor="#1F2937", linewidth=1.45,
                        marker="s", zorder=6,
                    )
                else:
                    ax.scatter(
                        [px_d], [y_d],
                        s=34, color=col, edgecolor="white", linewidth=0.5,
                        marker="o", alpha=0.90, zorder=5,
                    )

            # Clonal-genus control (B. melitensis) overlay
            c_s = float(
                clonal_df[(clonal_df["scaffolder"] == tool) & (clonal_df["tier"] == "SAME_SP")][col_itt].iloc[0]
            )
            c_d = float(
                clonal_df[(clonal_df["scaffolder"] == tool) & (clonal_df["tier"] == "DIFF_SP")][col_itt].iloc[0]
            )
            ax.plot(
                [x_same, x_diff], [c_s, c_d],
                color=COL_CLONAL, linestyle="--", linewidth=1.45, zorder=5,
            )
            ax.scatter(
                [x_same, x_diff], [c_s, c_d],
                s=54, color=COL_CLONAL, edgecolor="#222222", linewidth=0.85,
                marker="D", zorder=7,
            )

            # Tool group label below tier + median tick labels
            y_tool_pos = -0.175
            ax.text(
                cx, y_tool_pos, TOOL_DISPLAY[tool],
                transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=10.2, fontweight="bold",
                color=col if tool != "Medusa" else "#B87C00",
            )

        ax.set_xticks(xticks)
        ax.set_xticklabels(xlabels, fontsize=8.2)
        ax.set_xlim(-0.46, 2.46)
        ax.set_title(title, loc="left", pad=22)
        ax.yaxis.grid(True, linestyle="-", alpha=0.25, color="#C8D0D8", zorder=0)
        ax.set_axisbelow(True)

        # Friedman omnibus badge under panel title
        fr_s = get_friedman_row(fried, "true_cross_sp_12", "SAME_SP", col_itt)
        fr_d = get_friedman_row(fried, "true_cross_sp_12", "DIFF_SP", col_itt)
        fr_txt = (
            f"Friedman (n=12): SAME_SP W={fr_s['kendalls_W']:.2f} ({fmt_p_eq(fr_s['p_value'])})  |  "
            f"DIFF_SP W={fr_d['kendalls_W']:.2f} ({fmt_p_eq(fr_d['p_value'])})"
        )
        ax.text(
            0.0, 1.015, fr_txt,
            transform=ax.transAxes, ha="left", va="bottom",
            fontsize=7.9, color="#374151",
        )

    # Panel A specifics
    ax_a.set_ylim(-0.045, 1.24)
    ax_a.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax_a.set_ylabel("Normalized Contiguity (auNGA_norm)")
    ax_a.text(
        0.50, tgt_aunga + 0.018, f"Target ({tgt_aunga:.3f})",
        ha="center", va="bottom", fontsize=7.6, color="#4B5563", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="#CBD5E1", linewidth=0.5, alpha=0.92),
        zorder=7,
    )

    xlabels_a = []
    for cx, tool in zip(centers, TOOLS):
        mode = "target_fallback_itt" if tool == "Ragout" else "available_case"
        wr = get_wilcoxon_row(w_tier, "true_cross_sp_12", "auNGA_norm", tool, mode)
        p_adj = float(wr["p_adj_holm"])
        r_rb = float(wr["rank_biserial_r"])
        lbl = f"p_adj={fmt_p(p_adj)}\nr={r_rb:+.2f}"
        is_sig = p_adj < 0.05
        draw_bracket(
            ax_a, cx - pair_offset, cx + pair_offset,
            y=1.06, h=0.032, text=lbl,
            color=COL_ALERT if is_sig else "#374151",
            fontsize=7.9, bold=is_sig,
        )
        med_s = float(wr["median_same"])
        med_d = float(wr["median_diff"])
        xlabels_a.append(f"SAME_SP\n(med {med_s:.2f})")
        xlabels_a.append(f"DIFF_SP\n(med {med_d:.2f})")
    ax_a.set_xticklabels(xlabels_a, fontsize=8.0)

    # Panel B specifics
    ax_b.set_yscale("symlog", linthresh=10.0, linscale=0.85)
    ax_b.set_yticks([0, 1, 2, 5, 10, 20, 50, 100, 160])
    ax_b.set_yticklabels(["0", "1", "2", "5", "10", "20", "50", "100", "160"])
    ax_b.set_ylim(-0.65, 520)
    ax_b.set_ylabel("Extensive # Misassemblies (symlog scale)")
    ax_b.text(
        0.50, tgt_mis - 0.14, f"Target ({tgt_mis:.1f})",
        ha="center", va="top", fontsize=7.6, color="#4B5563", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="#CBD5E1", linewidth=0.5, alpha=0.92),
        zorder=7,
    )

    xlabels_b = []
    for cx, tool in zip(centers, TOOLS):
        mode = "target_fallback_itt" if tool == "Ragout" else "available_case"
        wr = get_wilcoxon_row(w_tier, "true_cross_sp_12", "misassemblies", tool, mode)
        p_adj = float(wr["p_adj_holm"])
        r_rb = float(wr["rank_biserial_r"])
        lbl = f"p_adj={fmt_p(p_adj)}\nr={r_rb:+.2f}"
        draw_bracket(
            ax_b, cx - pair_offset, cx + pair_offset,
            y=270, h=48, text=lbl,
            color="#374151", fontsize=7.9, bold=False,
        )
        med_s = float(wr["median_same"])
        med_d = float(wr["median_diff"])
        xlabels_b.append(f"SAME_SP\n(med {med_s:.1f})")
        if tool == "Ragout":
            xlabels_b.append(f"DIFF_SP\n(med {med_d:.1f}; 5.0 obs)")
        else:
            xlabels_b.append(f"DIFF_SP\n(med {med_d:.1f})")
    ax_b.set_xticklabels(xlabels_b, fontsize=7.9)

    # Clean B. pertussis outlier annotation in Panel B
    ax_b.annotate(
        "B. pertussis\n(149 / 157)",
        xy=(1.19, 157),
        xytext=(0.68, 165),
        ha="center",
        va="center",
        fontsize=7.3,
        color="#374151",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=0.7),
        arrowprops=dict(arrowstyle="->", color="#64748B", lw=0.8, shrinkA=2, shrinkB=5),
    )
    ax_b.annotate(
        "",
        xy=(0.20, 149),
        xytext=(0.45, 162),
        arrowprops=dict(arrowstyle="->", color="#64748B", lw=0.8, shrinkA=2, shrinkB=5),
    )

    # Shared legend above panels
    legend_handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=COL_MEDUSA, markeredgecolor="white",
               markersize=7.8, label="MeDuSa (SUCCESS)"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=COL_MULTICSAR, markeredgecolor="white",
               markersize=7.8, label="Multi-CSAR (SUCCESS)"),
        Line2D([0], [0], marker="o", color="none", markerfacecolor=COL_RAGOUT, markeredgecolor="white",
               markersize=7.8, label="Ragout (SUCCESS)"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor="white", markeredgecolor="#1F2937",
               markeredgewidth=1.45, markersize=7.2, label="Ragout Silent No-Op (n=2)"),
        Line2D([0], [0], marker="X", color="none", markerfacecolor=COL_ALERT, markeredgecolor="white",
               markersize=9.2, label="Ragout FAILED → Target ITT (n=6)"),
        Line2D([0], [0], marker="D", color=COL_CLONAL, linestyle="--", linewidth=1.4,
               markerfacecolor=COL_CLONAL, markeredgecolor="#222222", markersize=6.8,
               label="B. melitensis clonal control (excluded from box/tests)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.51, 0.905),
        ncol=3,
        frameon=False,
        fontsize=8.5,
        columnspacing=1.7,
        handletextpad=0.6,
    )

    fig.suptitle(
        "Species-Boundary Shift: Contiguity and Misassemblies Across 12 True Cross-Species Classes (k = 5)",
        x=0.51, y=0.96, fontsize=12.6, fontweight="bold", color="#111111",
    )
    fig.text(
        0.51, 0.015,
        "Boxes, medians (printed beneath each tier), and paired Wilcoxon tests (Holm-adjusted across 3 tools; "
        "rank-biserial r) use true_cross_sp_12 (n = 12). "
        "Failed Ragout runs fall back to the unscaffolded Target draft (ITT). "
        "Panel B reports observed DIFF_SP median (5.0 obs) alongside ITT median (2.0).",
        ha="center", va="bottom", fontsize=7.8, color="#4A5568",
    )

    save_both(fig, "fig03_tier_shift_contiguity_misassemblies")


# ---------------------------------------------------------------------------
# Figure 4: 3-Panel Failure-Mode Taxonomy
# ---------------------------------------------------------------------------
def plot_fig04(master: pd.DataFrame, sp_df: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(15.8, 10.0))
    gs = GridSpec(2, 2, figure=fig, width_ratios=[1.16, 1.04], wspace=0.31, hspace=0.34)
    ax_a = fig.add_subplot(gs[:, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 1])
    fig.subplots_adjust(left=0.195, right=0.975, top=0.855, bottom=0.09)

    # ------------------------------------------------------------------
    # Panel A: Ragout Hard Collapse Cliff (13 Classes ordered by DIFF_SP AF)
    # ------------------------------------------------------------------
    rag_diff = (
        master[(master["scaffolder"] == "Ragout") & (master["tier"] == "DIFF_SP")]
        .sort_values("fastani_med_af", ascending=True)
        .reset_index(drop=True)
    )
    y_pos = np.arange(len(rag_diff), dtype=float)

    ax_a.axvline(0.0, color="#333333", linestyle="-", linewidth=1.0, zorder=1)
    for i in range(len(rag_diff)):
        if i % 2 == 0:
            ax_a.axhspan(i - 0.45, i + 0.45, color="#F7F9FB", zorder=0)

    # Horizontal cliff divider between Betaproteobacteria (51.4% AF) and Actinomycetes (44.4% AF)
    cliff_y = None
    for i in range(len(rag_diff) - 1):
        if float(rag_diff.loc[i, "fastani_med_af"]) < 48.0 <= float(rag_diff.loc[i + 1, "fastani_med_af"]):
            cliff_y = i + 0.5
            break
    if cliff_y is not None:
        ax_a.axhline(cliff_y, color=COL_ALERT, linestyle="--", linewidth=1.35, zorder=2)
        ax_a.axhspan(-0.55, cliff_y, color="#FFF4EE", alpha=0.55, zorder=0)
        ax_a.text(
            0.071, cliff_y + 0.14,
            "Sibelia synteny cliff (~45% AF / 82% ANI)",
            ha="right", va="bottom", fontsize=7.9, fontweight="bold", color=COL_ALERT,
        )

    ylabels = []
    for i, row in rag_diff.iterrows():
        cls = str(row["class_name"])
        sp = abbrev_species(str(row["target_species"])).replace(" ", r"\ ")
        af = float(row["fastani_med_af"])
        status = str(row["status"])
        is_noop = bool(row["is_noop"])
        is_clonal = str(row["cohort_flag"]) == "clonal_genus_control"
        delta = float(row["delta_auNGA_vs_target_itt"])
        delta_mis = float(row["delta_mis_vs_target_itt"])

        tag = "\n[Clonal Control]" if is_clonal else ""
        ylabels.append(f"{cls} ($\\it{{{sp}}}$)\n[{af:.1f}% AF]{tag}")

        if status == "FAILED":
            ax_a.scatter(
                [0.0], [i], s=74, color=COL_ALERT, marker="X",
                edgecolor="white", linewidth=0.6, zorder=5,
            )
            ax_a.text(
                0.0028, i, "CRASH (Sibelia exit 1)",
                ha="left", va="center", fontsize=7.8, fontweight="bold", color=COL_ALERT,
            )
        elif is_noop:
            ax_a.scatter(
                [0.0], [i], s=58, facecolor="white", edgecolor="#1F2937",
                linewidth=1.55, marker="s", zorder=5,
            )
            ax_a.text(
                0.0028, i, "Silent No-Op (0.000)",
                ha="left", va="center", fontsize=7.8, fontweight="bold", color="#374151",
            )
        elif delta < 0:
            ax_a.plot([0.0, delta], [i, i], color=COL_MEDUSA, linewidth=3.4, solid_capstyle="round", zorder=3)
            ax_a.scatter([delta], [i], s=52, color=COL_MEDUSA, edgecolor="white", linewidth=0.6, marker="v", zorder=5)
            ax_a.text(
                delta - 0.0022, i, f"{delta:+.4f}",
                ha="right", va="center", fontsize=7.8, fontweight="bold", color="#B87C00",
            )
        else:
            ax_a.plot([0.0, delta], [i, i], color=COL_RAGOUT, linewidth=3.4, solid_capstyle="round", zorder=3)
            if is_clonal:
                ax_a.scatter([delta], [i], s=64, color=COL_RAGOUT, edgecolor=COL_CLONAL, linewidth=1.8, marker="D", zorder=5)
            else:
                ax_a.scatter([delta], [i], s=52, color=COL_RAGOUT, edgecolor="white", linewidth=0.6, marker="o", zorder=5)
            extra = f" (+{int(round(delta_mis))} mis)" if cls == "Betaproteobacteria" else ""
            ax_a.text(
                delta + 0.0024, i, f"{delta:+.4f}{extra}",
                ha="left", va="center", fontsize=7.8, fontweight="bold", color="#006B4E",
            )

    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels(ylabels, fontsize=8.0)
    for tick_lbl, (_, row) in zip(ax_a.get_yticklabels(), rag_diff.iterrows()):
        if str(row["cohort_flag"]) == "clonal_genus_control":
            tick_lbl.set_color("#6C2F54")

    ax_a.set_xlim(-0.034, 0.074)
    ax_a.set_ylim(-0.62, len(rag_diff) - 0.35)
    ax_a.set_xlabel("Ragout ΔauNGA_norm vs. Target (DIFF_SP, ITT)")
    ax_a.set_title("A. Ragout Hard Collapse Cliff (Ordered by fastANI AF)", loc="left", pad=40)
    ax_a.xaxis.grid(True, linestyle="-", alpha=0.25, color="#C8D0D8", zorder=0)
    ax_a.set_axisbelow(True)

    sp_rag = get_spearman_row(sp_df, "POOLED_all_26", "Ragout", "fastani_med_af", "delta_auNGA_vs_target_itt")
    ax_a.text(
        0.975, 0.025,
        f"Pooled dose-response (n = 26):\nSpearman ρ = {sp_rag['spearman_rho']:+.3f}, {fmt_p_eq(sp_rag['p_raw'])}\n"
        "<45% AF: 6/8 crash, 2/8 silent no-op",
        transform=ax_a.transAxes,
        ha="right", va="bottom", fontsize=7.9, color="#1F2937",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#CBD5E1", linewidth=0.9),
    )

    legend_a = [
        Line2D([0], [0], marker="o", color=COL_RAGOUT, lw=2.2, markersize=6.5, label="Contiguity gain"),
        Line2D([0], [0], marker="v", color=COL_MEDUSA, lw=2.2, markersize=6.5, label="Degraded vs. Target"),
        Line2D([0], [0], marker="s", color="none", markerfacecolor="white", markeredgecolor="#1F2937",
               markeredgewidth=1.4, markersize=6.5, label="Silent No-Op"),
        Line2D([0], [0], marker="X", color="none", markerfacecolor=COL_ALERT, markeredgecolor="white",
               markersize=8.2, label="Hard Crash (Sibelia)"),
    ]
    ax_a.legend(
        handles=legend_a, loc="lower left", bbox_to_anchor=(0.0, 1.005),
        ncol=2, frameon=False, fontsize=7.9, columnspacing=1.2, handletextpad=0.5,
    )

    # ------------------------------------------------------------------
    # Panel B: Multi-CSAR Silent Contig Deletion vs fastANI AF
    # ------------------------------------------------------------------
    diff_all = master[master["tier"] == "DIFF_SP"].copy()
    ax_b.axhline(0.0, color=COL_TARGET, linestyle="--", linewidth=1.1, zorder=1)

    for tool, marker, sz, lbl in [
        ("Medusa", "^", 44, "MeDuSa (n = 13)"),
        ("Ragout", "s", 40, "Ragout completed (n = 7)"),
        ("Multi-CSAR", "o", 52, "Multi-CSAR (n = 13)"),
    ]:
        sub = diff_all[(diff_all["scaffolder"] == tool) & (diff_all["status"] == "SUCCESS")]
        ax_b.scatter(
            sub["fastani_med_af"], sub["delta_gf_vs_target"],
            s=sz, color=TOOL_COLOR[tool], marker=marker,
            edgecolor="white", linewidth=0.55, alpha=0.88, label=lbl, zorder=4 if tool == "Multi-CSAR" else 3,
        )
        # Highlight B. melitensis clonal control
        cl = sub[sub["cohort_flag"] == "clonal_genus_control"]
        if len(cl) == 1 and tool == "Multi-CSAR":
            ax_b.scatter(
                cl["fastani_med_af"], cl["delta_gf_vs_target"],
                s=76, facecolor="none", edgecolor=COL_CLONAL, linewidth=1.8, marker="o", zorder=5,
            )

    mc_b = diff_all[diff_all["scaffolder"] == "Multi-CSAR"].set_index("class_name")
    gf_annots = [
        ("Mollicutes", "M. bovis\n(−28.0 pp)", (18.5, -27.2), "left"),
        ("Clostridia", "C. perfringens\n(−17.0 pp)", (26.5, -18.8), "left"),
        ("Bacteroidia", "B. fragilis\n(−12.8 pp)", (32.5, -11.4), "left"),
    ]
    for cls, text, xy_txt, ha_mode in gf_annots:
        x0 = float(mc_b.loc[cls, "fastani_med_af"])
        y0 = float(mc_b.loc[cls, "delta_gf_vs_target"])
        ax_b.annotate(
            text, xy=(x0, y0), xytext=xy_txt,
            ha=ha_mode, va="center", fontsize=7.8, fontweight="bold", color="#004C78",
            arrowprops=dict(arrowstyle="->", color="#0072B2", lw=0.85, shrinkA=2, shrinkB=5),
        )

    sp_mc_gf = get_spearman_row(sp_df, "DIFF_SP_all_13", "Multi-CSAR", "fastani_med_af", "delta_gf_vs_target")
    ax_b.text(
        0.975, 0.05,
        f"Multi-CSAR (DIFF_SP, n = 13):\nSpearman ρ = {sp_mc_gf['spearman_rho']:+.3f}, {fmt_p_eq(sp_mc_gf['p_raw'])}\n"
        "MeDuSa & Ragout: ~0.0 pp loss",
        transform=ax_b.transAxes,
        ha="right", va="bottom", fontsize=7.9, color="#1F2937",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#CBD5E1", linewidth=0.9),
    )

    ax_b.set_xlim(-3, 105)
    ax_b.set_ylim(-31.8, 3.8)
    ax_b.set_xlabel("DIFF_SP Panel Median fastANI Aligned Fraction (%)")
    ax_b.set_ylabel("Δ Genome Fraction vs. Target (pp)")
    ax_b.set_title("B. Multi-CSAR Silent Contig Deletion vs. Aligned Fraction", loc="left", pad=12)
    ax_b.grid(True, linestyle="-", alpha=0.25, color="#C8D0D8", zorder=0)
    ax_b.set_axisbelow(True)
    ax_b.legend(loc="center right", bbox_to_anchor=(0.985, 0.45), frameon=True, facecolor="white",
                edgecolor="#D5DCE2", fontsize=7.8, framealpha=0.95)

    # ------------------------------------------------------------------
    # Panel C: Fragmentation-Driven Misassembly Inflation (DIFF_SP)
    # ------------------------------------------------------------------
    ax_c.axhline(0.0, color=COL_TARGET, linestyle="--", linewidth=1.0, zorder=1)
    for tool, marker, sz, lbl in [
        ("Medusa", "^", 48, "MeDuSa (n = 13)"),
        ("Multi-CSAR", "o", 48, "Multi-CSAR (n = 13)"),
    ]:
        sub = diff_all[diff_all["scaffolder"] == tool]
        x = sub["draft_seqs"].to_numpy(dtype=float)
        y = sub["delta_mis_vs_target_itt"].to_numpy(dtype=float)
        # Subtle OLS guide line
        slope, intercept = np.polyfit(x, y, 1)
        x_line = np.linspace(10, 315, 100)
        ax_c.plot(x_line, slope * x_line + intercept, color=TOOL_COLOR[tool], linestyle="--",
                  linewidth=1.1, alpha=0.55, zorder=2)
        ax_c.scatter(
            x, y, s=sz, color=TOOL_COLOR[tool], marker=marker,
            edgecolor="white", linewidth=0.55, alpha=0.88, label=lbl, zorder=4,
        )

    med_c = diff_all[diff_all["scaffolder"] == "Medusa"].set_index("class_name")
    mc_c = diff_all[diff_all["scaffolder"] == "Multi-CSAR"].set_index("class_name")

    ax_c.annotate(
        "B. pertussis\n(303 seqs: +146 / +154)",
        xy=(303, float(mc_c.loc["Betaproteobacteria", "delta_mis_vs_target_itt"])),
        xytext=(218, 146),
        ha="center", va="center", fontsize=7.8, fontweight="bold", color="#1F2937",
        bbox=dict(boxstyle="round,pad=0.2", facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=0.7),
        arrowprops=dict(arrowstyle="->", color="#475569", lw=0.85, shrinkA=2, shrinkB=5),
    )
    ax_c.annotate(
        "",
        xy=(303, float(med_c.loc["Betaproteobacteria", "delta_mis_vs_target_itt"])),
        xytext=(258, 142),
        arrowprops=dict(arrowstyle="->", color="#475569", lw=0.85, shrinkA=2, shrinkB=5),
    )
    ax_c.annotate(
        "B. fragilis\n(197 seqs: +54 / +54)",
        xy=(197, float(mc_c.loc["Bacteroidia", "delta_mis_vs_target_itt"])),
        xytext=(235, 32),
        ha="center", va="center", fontsize=7.8, fontweight="bold", color="#1F2937",
        bbox=dict(boxstyle="round,pad=0.2", facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=0.7),
        arrowprops=dict(arrowstyle="->", color="#475569", lw=0.85, shrinkA=2, shrinkB=5),
    )

    sp_med_mis = get_spearman_row(sp_df, "DIFF_SP_all_13", "Medusa", "draft_seqs", "delta_mis_vs_target_itt")
    sp_mc_mis = get_spearman_row(sp_df, "DIFF_SP_all_13", "Multi-CSAR", "draft_seqs", "delta_mis_vs_target_itt")
    ax_c.text(
        0.028, 0.96,
        f"Spearman vs. draft_seqs (n = 13):\n"
        f"MeDuSa: ρ = {sp_med_mis['spearman_rho']:+.3f}, {fmt_p_eq(sp_med_mis['p_raw'])}\n"
        f"Multi-CSAR: ρ = {sp_mc_mis['spearman_rho']:+.3f}, {fmt_p_eq(sp_mc_mis['p_raw'])}",
        transform=ax_c.transAxes,
        ha="left", va="top", fontsize=7.9, color="#1F2937",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#CBD5E1", linewidth=0.9),
    )

    ax_c.set_xlim(0, 328)
    ax_c.set_ylim(-8, 174)
    ax_c.set_xlabel("Input Draft Fragmentation (# sequences)")
    ax_c.set_ylabel("Δ Extensive Misassemblies vs. Target")
    ax_c.set_title("C. Fragmentation-Driven Misassembly Inflation (DIFF_SP)", loc="left", pad=12)
    ax_c.grid(True, linestyle="-", alpha=0.25, color="#C8D0D8", zorder=0)
    ax_c.set_axisbelow(True)
    ax_c.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#D5DCE2", fontsize=7.9)

    fig.suptitle(
        "Three Distinct Cross-Species Failure Modes Under Default Scaffolder Settings (All 13 Classes)",
        x=0.52, y=0.96, fontsize=13.0, fontweight="bold", color="#111111",
    )
    fig.text(
        0.52, 0.02,
        "Ragout fails loudly (6 Sibelia crashes) or silently produces unchanged input (2 no-ops) below ~45% fastANI AF (Panel A). "
        "Multi-CSAR silently drops unaligned contigs as AF declines (Panel B). "
        "Both MeDuSa and Multi-CSAR accumulate extensive misassemblies proportionally to input draft fragmentation (Panel C).",
        ha="center", va="bottom", fontsize=7.9, color="#4A5568",
    )

    save_both(fig, "fig04_failure_mode_taxonomy")


# ---------------------------------------------------------------------------
# Figure 5: 13-Class × Arm Heatmaps (auNGA_norm & Δ Genome Fraction)
# ---------------------------------------------------------------------------
def plot_fig05(master: pd.DataFrame) -> None:
    fig, (ax_a, ax_b) = plt.subplots(
        1, 2,
        figsize=(16.6, 8.8),
        gridspec_kw={"width_ratios": [7.0, 6.0], "wspace": 0.13},
    )
    fig.subplots_adjust(left=0.225, right=0.975, top=0.835, bottom=0.175)

    # Order Classes by DIFF_SP fastani_med_ani descending (clonal control at row 0)
    diff_info = (
        master[(master["scaffolder"] == "Medusa") & (master["tier"] == "DIFF_SP")]
        .sort_values(["fastani_med_ani", "class_name"], ascending=[False, True])
        .reset_index(drop=True)
    )
    class_order = diff_info["class_name"].tolist()
    n_rows = len(class_order)

    # Build Panel A matrix (13 x 7) and status grid
    cols_a = [
        ("Target", "TARGET"),
        ("Medusa", "SAME_SP"),
        ("Medusa", "DIFF_SP"),
        ("Multi-CSAR", "SAME_SP"),
        ("Multi-CSAR", "DIFF_SP"),
        ("Ragout", "SAME_SP"),
        ("Ragout", "DIFF_SP"),
    ]
    mat_a = np.full((n_rows, len(cols_a)), np.nan, dtype=float)
    fail_a = np.zeros((n_rows, len(cols_a)), dtype=bool)
    noop_a = np.zeros((n_rows, len(cols_a)), dtype=bool)

    cols_b = cols_a[1:]
    mat_b = np.full((n_rows, len(cols_b)), np.nan, dtype=float)
    fail_b = np.zeros((n_rows, len(cols_b)), dtype=bool)
    noop_b = np.zeros((n_rows, len(cols_b)), dtype=bool)

    for i, cls in enumerate(class_order):
        t_val = float(master[master["class_name"] == cls]["target_auNGA_norm"].iloc[0])
        mat_a[i, 0] = t_val
        for j, (tool, tier) in enumerate(cols_b):
            rec = master[
                (master["class_name"] == cls)
                & (master["scaffolder"] == tool)
                & (master["tier"] == tier)
            ].iloc[0]
            if str(rec["status"]) == "FAILED":
                fail_a[i, j + 1] = True
                fail_b[i, j] = True
            else:
                mat_a[i, j + 1] = float(rec["auNGA_norm"])
                mat_b[i, j] = float(rec["delta_gf_vs_target"])
                if bool(rec["is_noop"]):
                    noop_a[i, j + 1] = True
                    noop_b[i, j] = True

    # Draw Panel A heatmap
    cmap_a = plt.get_cmap("YlGnBu").copy()
    cmap_a.set_bad(color="#E5E8EC")
    im_a = ax_a.imshow(mat_a, cmap=cmap_a, vmin=0.0, vmax=1.0, aspect="auto")

    for i in range(n_rows):
        for j in range(len(cols_a)):
            if fail_a[i, j]:
                rect = mpatches.Rectangle(
                    (j - 0.5, i - 0.5), 1.0, 1.0,
                    facecolor="#E5E8EC", edgecolor="#94A3B8",
                    hatch="///", linewidth=0.6, zorder=3,
                )
                ax_a.add_patch(rect)
                ax_a.text(
                    j, i, "FAIL",
                    ha="center", va="center", fontsize=8.1, fontweight="bold",
                    color=COL_ALERT, zorder=4,
                    bbox=dict(boxstyle="square,pad=0.08", facecolor="#E5E8EC", edgecolor="none", alpha=0.85),
                )
            else:
                val = mat_a[i, j]
                txt_col = "white" if val >= 0.58 else "#111827"
                if noop_a[i, j]:
                    ax_a.text(
                        j, i, f"{val:.2f}\nNO-OP",
                        ha="center", va="center", fontsize=7.0, fontweight="bold",
                        color=txt_col, zorder=4,
                    )
                else:
                    ax_a.text(
                        j, i, f"{val:.2f}",
                        ha="center", va="center", fontsize=8.3, fontweight="bold" if val >= 0.45 else "normal",
                        color=txt_col, zorder=4,
                    )

    # Draw Panel B heatmap (Okabe-Ito diverging cmap, SymLogNorm centered at 0)
    cmap_b = LinearSegmentedColormap.from_list(
        "oi_div",
        ["#8C2D00", "#D55E00", "#F4B084", "#FFFFFF", "#8AB8D9", "#0072B2", "#003C5F"],
    )
    cmap_b.set_bad(color="#E5E8EC")
    norm_b = SymLogNorm(linthresh=0.5, linscale=0.85, vmin=-30.0, vmax=30.0, base=10)
    im_b = ax_b.imshow(mat_b, cmap=cmap_b, norm=norm_b, aspect="auto")

    for i in range(n_rows):
        for j in range(len(cols_b)):
            if fail_b[i, j]:
                rect = mpatches.Rectangle(
                    (j - 0.5, i - 0.5), 1.0, 1.0,
                    facecolor="#E5E8EC", edgecolor="#94A3B8",
                    hatch="///", linewidth=0.6, zorder=3,
                )
                ax_b.add_patch(rect)
                ax_b.text(
                    j, i, "FAIL",
                    ha="center", va="center", fontsize=8.1, fontweight="bold",
                    color=COL_ALERT, zorder=4,
                    bbox=dict(boxstyle="square,pad=0.08", facecolor="#E5E8EC", edgecolor="none", alpha=0.85),
                )
            else:
                val = mat_b[i, j]
                txt_col = "white" if abs(val) >= 4.0 else "#111827"
                if noop_b[i, j]:
                    ax_b.text(
                        j, i, f"{val:+.2f}\nNO-OP",
                        ha="center", va="center", fontsize=7.0, fontweight="bold",
                        color=txt_col, zorder=4,
                    )
                else:
                    ax_b.text(
                        j, i, f"{val:+.2f}",
                        ha="center", va="center", fontsize=8.0,
                        fontweight="bold" if val <= -0.8 else "normal",
                        color=txt_col, zorder=4,
                    )

    # Cell gridlines & group dividers
    for ax, n_c, vlines in [
        (ax_a, len(cols_a), [0.5, 2.5, 4.5]),
        (ax_b, len(cols_b), [1.5, 3.5]),
    ]:
        ax.set_xticks(np.arange(n_c))
        ax.set_yticks(np.arange(n_rows))
        for gx in np.arange(-0.5, n_c, 1.0):
            ax.axvline(gx, color="white", linewidth=1.0, zorder=2)
        for gy in np.arange(-0.5, n_rows, 1.0):
            ax.axhline(gy, color="white", linewidth=1.0, zorder=2)
        for vx in vlines:
            ax.axvline(vx, color="#1F2937", linewidth=1.8, zorder=5)
        # Separate clonal-genus control row 0 from true_cross_sp_12
        ax.axhline(0.5, color="#111111", linewidth=2.5, zorder=6)
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color("#333333")
            spine.set_linewidth(0.9)

    labels_a = [
        "Target\nDraft",
        "MeDuSa\nSAME", "MeDuSa\nDIFF",
        "Multi-CSAR\nSAME", "Multi-CSAR\nDIFF",
        "Ragout\nSAME", "Ragout\nDIFF",
    ]
    labels_b = labels_a[1:]
    ax_a.set_xticklabels(labels_a, fontsize=8.4, fontweight="bold")
    ax_b.set_xticklabels(labels_b, fontsize=8.4, fontweight="bold")
    ax_b.tick_params(axis="y", labelleft=False, length=0)

    # Y-axis labels on Panel A
    ylabels = []
    for _, row in diff_info.iterrows():
        cls = str(row["class_name"])
        sp = abbrev_species(str(row["target_species"])).replace(" ", r"\ ")
        ani = float(row["fastani_med_ani"])
        af = float(row["fastani_med_af"])
        tag = "  [Clonal Control]" if str(row["cohort_flag"]) == "clonal_genus_control" else ""
        ylabels.append(f"{cls} ($\\it{{{sp}}}$){tag}\n[DIFF: {ani:.1f}% ANI | {af:.1f}% AF]")
    ax_a.set_yticklabels(ylabels, fontsize=8.2)
    for tick_lbl, (_, row) in zip(ax_a.get_yticklabels(), diff_info.iterrows()):
        if str(row["cohort_flag"]) == "clonal_genus_control":
            tick_lbl.set_color("#6C2F54")
            tick_lbl.set_fontweight("bold")

    ax_a.set_title("A. Normalized Contiguity (auNGA_norm)", loc="left", pad=14)
    ax_b.set_title("B. Δ Genome Fraction vs. Target (pp, symlog)", loc="left", pad=14)

    # Horizontal colorbars positioned cleanly underneath each heatmap
    pos_a = ax_a.get_position()
    cax_a = fig.add_axes([pos_a.x0, 0.085, pos_a.width, 0.022])
    cb_a = fig.colorbar(im_a, cax=cax_a, orientation="horizontal")
    cb_a.set_label("auNGA_norm (0 = fragmented, 1 = finished ground truth)", fontsize=8.7)
    cb_a.set_ticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])

    pos_b = ax_b.get_position()
    cax_b = fig.add_axes([pos_b.x0, 0.085, pos_b.width, 0.022])
    cb_b = fig.colorbar(im_b, cax=cax_b, orientation="horizontal")
    cb_b.set_label("Δ Genome Fraction vs. Target (percentage points; orange = sequence loss)", fontsize=8.7)
    cb_b.set_ticks([-30, -10, -2, -0.5, 0, 0.5, 2, 10, 30])
    cb_b.set_ticklabels(["-30", "-10", "-2", "-0.5", "0", "+0.5", "+2", "+10", "+30"])

    fig.suptitle(
        "Per-Class Scaffolding Matrix Ordered by DIFF_SP fastANI (k = 5 Paired Panels)",
        x=0.55, y=0.945, fontsize=13.0, fontweight="bold", color="#111111",
    )
    fig.text(
        0.55, 0.02,
        "Classes ordered by DIFF_SP median fastANI descending; Brucella melitensis (clonal-genus control, 99.6% ANI) "
        "is separated above the bold black divider. "
        "Hatched gray FAIL cells denote Ragout/Sibelia exit code 1 crashes (n = 6); "
        "NO-OP denotes unchanged draft output (n = 2).",
        ha="center", va="bottom", fontsize=7.9, color="#4A5568",
    )

    save_both(fig, "fig05_per_class_heatmap")


# ---------------------------------------------------------------------------
# Figure 6: Pareto Trade-Off & Wall-Clock Runtime / Compute Share
# ---------------------------------------------------------------------------
def plot_fig06(master: pd.DataFrame) -> None:
    fig, (ax_a, ax_b) = plt.subplots(
        1, 2,
        figsize=(15.4, 7.3),
        gridspec_kw={"width_ratios": [1.06, 1.0], "wspace": 0.27},
    )
    fig.subplots_adjust(left=0.065, right=0.975, top=0.79, bottom=0.195)

    true_df = master[master["cohort_flag"] == "true_cross_species"]
    t_unique = true_df.drop_duplicates(subset=["class_name"])
    tgt_mis = float(t_unique["target_misassemblies"].median())
    tgt_aunga = float(t_unique["target_auNGA_norm"].median())

    # ------------------------------------------------------------------
    # Panel A: Contiguity vs. Misassembly Pareto Shift (true_cross_sp_12)
    # ------------------------------------------------------------------
    ax_a.axhline(tgt_aunga, color=COL_TARGET, linestyle="--", linewidth=1.1, zorder=1)
    ax_a.axvline(tgt_mis, color=COL_TARGET, linestyle="--", linewidth=1.1, zorder=1)

    # Subtle per-Class trajectories in background
    for tool in TOOLS:
        col = TOOL_COLOR[tool]
        s_df = true_df[(true_df["scaffolder"] == tool) & (true_df["tier"] == "SAME_SP")].set_index("class_name")
        d_df = true_df[(true_df["scaffolder"] == tool) & (true_df["tier"] == "DIFF_SP")].set_index("class_name")
        for cls in s_df.index.intersection(d_df.index):
            ax_a.plot(
                [float(s_df.loc[cls, "misassemblies_itt"]), float(d_df.loc[cls, "misassemblies_itt"])],
                [float(s_df.loc[cls, "auNGA_norm_itt"]), float(d_df.loc[cls, "auNGA_norm_itt"])],
                color=col, alpha=0.15, linewidth=0.95, zorder=2,
            )

    # Target baseline marker
    ax_a.scatter(
        [tgt_mis], [tgt_aunga], s=140, color=COL_TARGET, edgecolor="#222222",
        linewidth=0.9, marker="*", zorder=8,
    )
    ax_a.annotate(
        "Target draft\n(1.0 mis, 0.057)",
        xy=(tgt_mis, tgt_aunga), xytext=(0.05, -0.05),
        ha="left", va="center", fontsize=7.5, color="#4B5563", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="#CBD5E1", linewidth=0.6, alpha=0.95),
        arrowprops=dict(arrowstyle="->", color="#6B7280", lw=0.8, shrinkA=2, shrinkB=6),
    )

    # Cohort medians + IQR crosshairs and arrows
    for tool in TOOLS:
        col = TOOL_COLOR[tool]
        s_sub = true_df[(true_df["scaffolder"] == tool) & (true_df["tier"] == "SAME_SP")]
        d_sub = true_df[(true_df["scaffolder"] == tool) & (true_df["tier"] == "DIFF_SP")]

        sx_m = float(s_sub["misassemblies_itt"].median())
        sx_q1, sx_q3 = np.quantile(s_sub["misassemblies_itt"], [0.25, 0.75])
        sy_m = float(s_sub["auNGA_norm_itt"].median())
        sy_q1, sy_q3 = np.quantile(s_sub["auNGA_norm_itt"], [0.25, 0.75])

        dx_m = float(d_sub["misassemblies_itt"].median())
        dx_q1, dx_q3 = np.quantile(d_sub["misassemblies_itt"], [0.25, 0.75])
        dy_m = float(d_sub["auNGA_norm_itt"].median())
        dy_q1, dy_q3 = np.quantile(d_sub["auNGA_norm_itt"], [0.25, 0.75])

        # IQR crosshairs
        ax_a.errorbar(
            [sx_m], [sy_m],
            xerr=[[sx_m - sx_q1], [sx_q3 - sx_m]],
            yerr=[[sy_m - sy_q1], [sy_q3 - sy_m]],
            fmt="none", ecolor=col, elinewidth=1.4, capsize=3.5, alpha=0.72, zorder=4,
        )
        ax_a.errorbar(
            [dx_m], [dy_m],
            xerr=[[dx_m - dx_q1], [dx_q3 - dx_m]],
            yerr=[[dy_m - dy_q1], [dy_q3 - dy_m]],
            fmt="none", ecolor=col, elinewidth=1.4, capsize=3.5, alpha=0.58, zorder=4,
        )

        # Shift arrow SAME_SP -> DIFF_SP
        ax_a.annotate(
            "",
            xy=(dx_m, dy_m),
            xytext=(sx_m, sy_m),
            arrowprops=dict(arrowstyle="-|>", color=col, lw=2.3, mutation_scale=15, shrinkA=6, shrinkB=7),
            zorder=5,
        )

        # Medians
        ax_a.scatter(
            [sx_m], [sy_m], s=92, color=col, edgecolor="white", linewidth=1.1,
            marker="o", zorder=7,
        )
        ax_a.scatter(
            [dx_m], [dy_m], s=104, color=col, edgecolor="#222222", linewidth=0.95,
            marker="^", zorder=7,
        )

    # Observed (n=6 completed) Ragout DIFF_SP point
    rag_obs = true_df[
        (true_df["scaffolder"] == "Ragout")
        & (true_df["tier"] == "DIFF_SP")
        & (true_df["status"] == "SUCCESS")
    ]
    rx_obs = float(rag_obs["misassemblies"].median())
    ry_obs = float(rag_obs["auNGA_norm"].median())
    ax_a.scatter(
        [rx_obs], [ry_obs], s=66, facecolor="white", edgecolor=COL_RAGOUT,
        linewidth=1.8, marker="^", zorder=8,
    )

    # Clean non-overlapping text callouts
    ax_a.text(
        6.5, 0.72, "Multi-CSAR\nSAME_SP (0.355)",
        ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=COL_MULTICSAR,
        bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.88),
    )
    ax_a.annotate(
        "", xy=(6.5, 0.56), xytext=(6.5, 0.715),
        arrowprops=dict(arrowstyle="->", color=COL_MULTICSAR, lw=0.8, alpha=0.7),
    )
    ax_a.annotate(
        "Multi-CSAR DIFF_SP\n(0.233, −1.56 pp GF)",
        xy=(18.0, 0.233), xytext=(46, 0.36),
        ha="left", va="center", fontsize=7.7, fontweight="bold", color="#004C78",
        bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#CBD5E1", linewidth=0.7),
        arrowprops=dict(arrowstyle="->", color=COL_MULTICSAR, lw=0.9, shrinkA=2, shrinkB=6),
    )
    ax_a.annotate(
        "MeDuSa SAME_SP (0.181)",
        xy=(17.0, 0.181), xytext=(48, 0.22),
        ha="left", va="center", fontsize=7.6, fontweight="bold", color="#B87C00",
        arrowprops=dict(arrowstyle="->", color=COL_MEDUSA, lw=0.9, shrinkA=2, shrinkB=6),
    )
    ax_a.annotate(
        "MeDuSa DIFF_SP (0.080)",
        xy=(18.0, 0.080), xytext=(48, 0.095),
        ha="left", va="center", fontsize=7.6, fontweight="bold", color="#B87C00",
        arrowprops=dict(arrowstyle="->", color=COL_MEDUSA, lw=0.9, shrinkA=2, shrinkB=6),
    )
    ax_a.annotate(
        "Ragout SAME_SP (0.240)",
        xy=(4.5, 0.240), xytext=(0.15, 0.44),
        ha="left", va="center", fontsize=7.6, fontweight="bold", color="#006B4E",
        bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="none", alpha=0.88),
        arrowprops=dict(arrowstyle="->", color=COL_RAGOUT, lw=0.9, shrinkA=2, shrinkB=6),
    )
    ax_a.annotate(
        "Ragout DIFF_SP\nITT: 0.065 | Obs (n=6): 0.086",
        xy=(rx_obs, ry_obs), xytext=(10.5, -0.048),
        ha="left", va="center", fontsize=7.3, fontweight="bold", color="#006B4E",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#CBD5E1", linewidth=0.6, alpha=0.95),
        arrowprops=dict(arrowstyle="->", color=COL_RAGOUT, lw=0.85, shrinkA=2, shrinkB=5),
    )

    ax_a.set_xscale("symlog", linthresh=10.0, linscale=0.9)
    ax_a.set_xticks([0, 1, 2, 5, 10, 20, 50, 100, 160])
    ax_a.set_xticklabels(["0", "1", "2", "5", "10", "20", "50", "100", "160"])
    ax_a.set_xlim(-0.45, 195)
    ax_a.set_ylim(-0.105, 1.05)
    ax_a.set_xlabel("Extensive # Misassemblies (symlog scale)")
    ax_a.set_ylabel("Normalized Contiguity (auNGA_norm, ITT)")
    ax_a.set_title("A. Contiguity vs. Misassembly Pareto Shift (n = 12)", loc="left", pad=14)
    ax_a.grid(True, linestyle="-", alpha=0.25, color="#C8D0D8", zorder=0)
    ax_a.set_axisbelow(True)

    # ------------------------------------------------------------------
    # Panel B: Wall-Clock Runtime (log10 s) & Compute Share
    # ------------------------------------------------------------------
    runtime_order = ["Multi-CSAR", "Medusa", "Ragout"]
    pair_offset = 0.19
    centers = [0.0, 1.0, 2.0]
    xticks = []
    xlabels = []

    tot_wall = float(master["wall_seconds"].sum())
    shares = {t: 100.0 * float(master[master["scaffolder"] == t]["wall_seconds"].sum()) / tot_wall for t in TOOLS}
    rag_fail_min = float(master[(master["scaffolder"] == "Ragout") & (master["status"] == "FAILED")]["wall_seconds"].sum()) / 60.0

    ax_b.axvline(0.5, color="#D8DEE6", linestyle="-", linewidth=0.9, zorder=0)
    ax_b.axvline(1.5, color="#D8DEE6", linestyle="-", linewidth=0.9, zorder=0)

    for cx, tool in zip(centers, runtime_order):
        col = TOOL_COLOR[tool]
        x_same = cx - pair_offset
        x_diff = cx + pair_offset
        xticks.extend([x_same, x_diff])
        xlabels.extend(["SAME_SP", "DIFF_SP"])

        # Boxplots on true_cross_sp_12
        s_true = true_df[(true_df["scaffolder"] == tool) & (true_df["tier"] == "SAME_SP")]["wall_seconds"].to_numpy(dtype=float)
        d_true = true_df[(true_df["scaffolder"] == tool) & (true_df["tier"] == "DIFF_SP")]["wall_seconds"].to_numpy(dtype=float)

        bp = ax_b.boxplot(
            [s_true, d_true],
            positions=[x_same, x_diff],
            widths=0.24,
            patch_artist=True,
            showfliers=False,
            zorder=2,
            whiskerprops=dict(color=col, linewidth=1.15),
            capprops=dict(color=col, linewidth=1.15),
            medianprops=dict(color=col, linewidth=2.4, zorder=4),
        )
        bp["boxes"][0].set(facecolor=col, edgecolor=col, alpha=0.26, linewidth=1.15)
        bp["boxes"][1].set(facecolor=col, edgecolor=col, alpha=0.11, linewidth=1.15)

        # Strip points across all_13
        rng = np.random.default_rng(42 + int(cx * 10))
        for tier, xpos in [("SAME_SP", x_same), ("DIFF_SP", x_diff)]:
            sub_all = master[(master["scaffolder"] == tool) & (master["tier"] == tier)]
            jit = rng.uniform(-0.075, 0.075, len(sub_all))
            for (_, rec), dx in zip(sub_all.iterrows(), jit):
                y = float(rec["wall_seconds"])
                if str(rec["cohort_flag"]) == "clonal_genus_control":
                    ax_b.scatter([xpos + dx], [y], s=48, color=COL_CLONAL, edgecolor="#222222",
                                 linewidth=0.75, marker="D", zorder=6)
                elif str(rec["status"]) == "FAILED":
                    ax_b.scatter([xpos + dx], [y], s=58, color=COL_ALERT, edgecolor="white",
                                 linewidth=0.6, marker="X", zorder=6)
                else:
                    ax_b.scatter([xpos + dx], [y], s=30, color=col, edgecolor="white",
                                 linewidth=0.45, marker="o", alpha=0.86, zorder=5)

        # Median labels cleanly below lower whisker / above upper whisker
        med_s = float(np.median(s_true))
        med_d = float(np.median(d_true))
        y_top_s = float(np.max(master[(master["scaffolder"] == tool) & (master["tier"] == "SAME_SP")]["wall_seconds"]))
        y_top_d = float(np.max(master[(master["scaffolder"] == tool) & (master["tier"] == "DIFF_SP")]["wall_seconds"]))
        ax_b.text(x_same, y_top_s * 1.18, f"{med_s:.0f} s", ha="center", va="bottom",
                  fontsize=8.0, fontweight="bold", color="#1F2937")
        ax_b.text(x_diff, y_top_d * 1.18, f"{med_d:.0f} s", ha="center", va="bottom",
                  fontsize=8.0, fontweight="bold", color="#1F2937")

        ax_b.text(
            cx, -0.105,
            f"{TOOL_DISPLAY[tool]}\n({shares[tool]:.1f}% CPU)",
            transform=ax_b.get_xaxis_transform(),
            ha="center", va="top", fontsize=9.6, fontweight="bold",
            color=col if tool != "Medusa" else "#B87C00",
        )

    ax_b.set_yscale("log")
    ax_b.set_yticks([5, 10, 20, 50, 100, 200, 500, 1000])
    ax_b.set_yticklabels(["5", "10", "20", "50", "100", "200", "500", "1,000"])
    ax_b.set_ylim(4.0, 2900)
    ax_b.set_xticks(xticks)
    ax_b.set_xticklabels(xlabels, fontsize=8.4)
    ax_b.set_xlim(-0.46, 2.46)
    ax_b.set_ylabel("Wall-Clock Runtime per Job (seconds, log10 scale)")
    ax_b.set_title("B. Wall-Clock Runtime & Benchmark Compute Share", loc="left", pad=14)
    ax_b.yaxis.grid(True, linestyle="-", alpha=0.25, color="#C8D0D8", zorder=0)
    ax_b.set_axisbelow(True)

    ax_b.text(
        0.025, 0.96,
        f"Total benchmark compute: {tot_wall / 60.0:.1f} min (78 jobs)\n"
        f"Ragout: {shares['Ragout']:.1f}% ({rag_fail_min:.1f} min on 6 FAILED runs)\n"
        f"MeDuSa: {shares['Medusa']:.1f}%  |  Multi-CSAR: {shares['Multi-CSAR']:.1f}%",
        transform=ax_b.transAxes,
        ha="left", va="top", fontsize=7.9, color="#1F2937",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#CBD5E1", linewidth=0.9),
    )

    # Shared legend above panels
    legend_handles = [
        Line2D([0], [0], marker="o", color=COL_MEDUSA, lw=2.0, markersize=7.2, label="MeDuSa (SAME_SP)"),
        Line2D([0], [0], marker="^", color=COL_MEDUSA, lw=0, markersize=7.5, label="MeDuSa (DIFF_SP)"),
        Line2D([0], [0], marker="o", color=COL_MULTICSAR, lw=2.0, markersize=7.2, label="Multi-CSAR (SAME_SP)"),
        Line2D([0], [0], marker="^", color=COL_MULTICSAR, lw=0, markersize=7.5, label="Multi-CSAR (DIFF_SP)"),
        Line2D([0], [0], marker="o", color=COL_RAGOUT, lw=2.0, markersize=7.2, label="Ragout (SAME_SP)"),
        Line2D([0], [0], marker="^", color=COL_RAGOUT, lw=0, markersize=7.5, label="Ragout (DIFF_SP ITT / obs)"),
        Line2D([0], [0], marker="X", color="none", markerfacecolor=COL_ALERT, markeredgecolor="white",
               markersize=8.6, label="FAILED job (Panel B)"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor=COL_CLONAL, markeredgecolor="#222222",
               markersize=6.6, label="B. melitensis clonal control"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.51, 0.90),
        ncol=4,
        frameon=False,
        fontsize=8.2,
        columnspacing=1.5,
        handletextpad=0.55,
    )

    fig.suptitle(
        "Operational Trade-Offs: Accuracy Pareto Shift & Compute Cost Across Divergence Tiers (k = 5)",
        x=0.51, y=0.955, fontsize=12.8, fontweight="bold", color="#111111",
    )
    fig.text(
        0.51, 0.02,
        "Panel A shows true_cross_sp_12 (n = 12) medians and IQR crosshairs with background Class trajectories "
        "(arrows indicate SAME_SP → DIFF_SP shift; hollow triangle marks completed n = 6 Ragout runs). "
        "Panel B reports medians directly above each group; DIFF_SP Multi-CSAR runs 12.6× faster than Ragout.",
        ha="center", va="bottom", fontsize=7.8, color="#4A5568",
    )

    save_both(fig, "fig06_pareto_and_runtime")


def main() -> int:
    configure_style()
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    master = pd.read_csv(SUM_DIR / "master_benchmark_results.tsv", sep="\t")
    desc = pd.read_csv(SUM_DIR / "descriptive_summary.tsv", sep="\t")
    w_tier = pd.read_csv(SUM_DIR / "wilcoxon_tier_shift.tsv", sep="\t")
    fried = pd.read_csv(SUM_DIR / "friedman_cross_tool.tsv", sep="\t")
    sp_df = pd.read_csv(SUM_DIR / "spearman_dose_response.tsv", sep="\t")

    plot_fig03(master, desc, w_tier, fried)
    plot_fig04(master, sp_df)
    plot_fig05(master)
    plot_fig06(master)

    print(f"Saved fig03-fig06 (PNG + PDF) to {FIG_DIR.relative_to(EXP02_DIR)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
