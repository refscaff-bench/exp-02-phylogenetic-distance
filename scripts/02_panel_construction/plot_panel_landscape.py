#!/usr/bin/env python3
"""Generate publication-grade Chapter 1-2 figures for exp-02-phylogenetic-distance.

Outputs (300 DPI PNG + vector PDF) to results/figures/:
  - fig01_phylogenetic_ani_landscape.{pdf,png}
  - fig02_ani_vs_aligned_fraction.{pdf,png}

Uses Okabe-Ito colorblind-safe palette and dynamic relative paths (zero host paths).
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
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Paths & Palette (Okabe-Ito colorblind-safe)
# ---------------------------------------------------------------------------
EXP02_DIR = Path(__file__).resolve().parents[2]
MANIFEST_TSV = EXP02_DIR / "results" / "02_panel_construction" / "panel_manifest.tsv"
SUMMARY_TSV = EXP02_DIR / "results" / "02_panel_construction" / "panel_summary_by_class_tier.tsv"
FIG_DIR = EXP02_DIR / "results" / "figures"

COL_SAME = "#0072B2"     # Blue
COL_DIFF = "#D55E00"     # Vermilion
COL_CLONAL = "#CC79A7"   # Reddish purple (clonal-genus control)
COL_DIV1 = "#009E73"     # Bluish green (Div I purified highlight)
COL_LINE_95 = "#2B2B2B"
COL_LINE_82 = "#566573"
COL_CONNECT = "#B0B8C1"
COL_CORRIDOR = "#EAEEF2"

CLONAL_CLASS = "Alphaproteobacteria"
BFRAG_CLASS = "Bacteroidia"


def configure_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 11.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 10.5,
        "axes.edgecolor": "#333333",
        "axes.linewidth": 0.9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": "#222222",
        "ytick.color": "#222222",
        "xtick.labelsize": 9.0,
        "ytick.labelsize": 9.0,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


def abbrev_species(sp: str) -> str:
    parts = sp.strip().split()
    if len(parts) >= 2:
        return f"{parts[0][0]}. {' '.join(parts[1:])}"
    return sp


def make_class_label(class_name: str, species_name: str, include_tag: bool = True) -> str:
    sp_short = abbrev_species(species_name)
    sp_tex = sp_short.replace(" ", r"\ ")
    label = f"{class_name} ($\\it{{{sp_tex}}}$)"
    if include_tag:
        if class_name == CLONAL_CLASS:
            label += "\n[Clonal-Genus Control]"
        elif class_name == BFRAG_CLASS:
            label += "\n[Div I Purified]"
    return label


def plot_fig01(manifest: pd.DataFrame, summary: pd.DataFrame, class_order: list[str]) -> None:
    # Reverse so highest DIFF_SP median fastANI appears at the top
    y_order = list(reversed(class_order))
    y_pos = np.arange(len(y_order), dtype=float)
    offsets = np.array([-0.14, -0.07, 0.0, 0.07, 0.14])

    fig, ax = plt.subplots(figsize=(11.8, 9.0))
    fig.subplots_adjust(left=0.30, right=0.95, top=0.80, bottom=0.135)

    # Subtle alternating row bands for readability
    for i in range(len(y_order)):
        if i % 2 == 0:
            ax.axhspan(i - 0.46, i + 0.46, color="#F7F9FB", zorder=0)

    # Reference lines
    ax.axvline(95.0, color=COL_LINE_95, linestyle="--", linewidth=1.2, zorder=1)
    ax.axvline(82.0, color=COL_LINE_82, linestyle=":", linewidth=1.2, zorder=1)

    sp_map = manifest.groupby("class_name")["target_species"].first().to_dict()

    for i, cls in enumerate(y_order):
        sub_same = manifest[(manifest["class_name"] == cls) & (manifest["tier"] == "SAME_SP")].sort_values("fastani_ani")
        sub_diff = manifest[(manifest["class_name"] == cls) & (manifest["tier"] == "DIFF_SP")].sort_values("fastani_ani")

        same_vals = sub_same["fastani_ani"].dropna().to_numpy(dtype=float)
        diff_vals = sub_diff["fastani_ani"].dropna().to_numpy(dtype=float)
        same_med = float(np.median(same_vals))
        diff_med = float(np.median(diff_vals))

        is_clonal = cls == CLONAL_CLASS
        diff_color = COL_CLONAL if is_clonal else COL_DIFF
        diff_marker = "D" if is_clonal else "^"

        # Connecting bar between medians
        ax.plot([diff_med, same_med], [i, i], color=COL_CONNECT, linewidth=2.4, zorder=2, solid_capstyle="round")

        # Individual genome points (n=5 per tier)
        ax.scatter(
            same_vals,
            i + offsets[: len(same_vals)],
            s=28,
            color=COL_SAME,
            alpha=0.58,
            edgecolor="none",
            marker="o",
            zorder=3,
        )
        ax.scatter(
            diff_vals,
            i + offsets[: len(diff_vals)],
            s=30 if is_clonal else 32,
            color=diff_color,
            alpha=0.68,
            edgecolor="#333333" if is_clonal else "none",
            linewidth=0.5 if is_clonal else 0.0,
            marker=diff_marker,
            zorder=3,
        )

        # Median markers
        ax.scatter(
            [same_med], [i],
            s=95, color=COL_SAME, edgecolor="white", linewidth=1.1,
            marker="o", zorder=5,
        )
        ax.scatter(
            [diff_med], [i],
            s=95 if is_clonal else 102, color=diff_color,
            edgecolor="white" if not is_clonal else "#222222",
            linewidth=1.1 if not is_clonal else 0.9,
            marker=diff_marker, zorder=5,
        )

        # Non-overlapping median fastANI text labels
        diff_left_anchor = float(np.min(diff_vals)) - 0.55
        same_right_anchor = float(np.max(same_vals)) + 0.55

        if is_clonal:
            # Place both labels clearly outside the tight 97.5-99.9% cluster
            ax.text(
                diff_left_anchor, i, f"{diff_med:.1f}%",
                ha="right", va="center", fontsize=8.3, fontweight="bold",
                color="#7B3561", zorder=6,
            )
            ax.text(
                same_right_anchor, i, f"{same_med:.1f}%",
                ha="left", va="center", fontsize=8.3, fontweight="bold",
                color=COL_SAME, zorder=6,
            )
        else:
            # If a distant outlier pulls min far left of the median, anchor label cleanly above the median marker
            if diff_med - float(np.min(diff_vals)) > 3.0:
                ax.text(
                    diff_med, i + 0.25, f"{diff_med:.1f}%",
                    ha="center", va="bottom", fontsize=8.0, fontweight="bold",
                    color=diff_color, zorder=6,
                    bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.85),
                )
            else:
                ax.text(
                    diff_left_anchor, i, f"{diff_med:.1f}%",
                    ha="right", va="center", fontsize=8.3, fontweight="bold",
                    color=diff_color, zorder=6,
                )
            ax.text(
                same_right_anchor, i, f"{same_med:.1f}%",
                ha="left", va="center", fontsize=8.3, fontweight="bold",
                color=COL_SAME, zorder=6,
            )

    # Top labels for vertical reference lines (above plotting area)
    top_y = len(y_order) - 0.35
    ax.text(95.0, top_y, "95% species\nboundary", ha="center", va="bottom", fontsize=8.2, color=COL_LINE_95, fontweight="bold")
    ax.text(82.0, top_y, "82% skani\ndefault floor", ha="center", va="bottom", fontsize=8.2, color=COL_LINE_82, fontweight="bold")

    # Y-axis labels with colored highlights for special cohorts
    ylabels = [make_class_label(c, sp_map[c], include_tag=True) for c in y_order]
    ax.set_yticks(y_pos)
    ax.set_yticklabels(ylabels)
    for tick_label, cls in zip(ax.get_yticklabels(), y_order):
        if cls == CLONAL_CLASS:
            tick_label.set_color("#6C2F54")
        elif cls == BFRAG_CLASS:
            tick_label.set_color("#006B4E")

    ax.set_xlim(70.5, 104.2)
    ax.set_ylim(-0.65, len(y_order) - 0.38)
    ax.set_xlabel("fastANI (%) vs. Target Ground Truth (minFraction = 0.0)")
    ax.xaxis.grid(True, linestyle="-", alpha=0.28, color="#C8D0D8", zorder=0)
    ax.set_axisbelow(True)

    # Legend cleanly above the reference line labels
    legend_handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor=COL_SAME, markeredgecolor="white",
               markersize=9, label="SAME_SP median (k=5, n=65)"),
        Line2D([0], [0], marker="^", color="none", markerfacecolor=COL_DIFF, markeredgecolor="white",
               markersize=9.5, label="DIFF_SP true cross-species (n=60)"),
        Line2D([0], [0], marker="D", color="none", markerfacecolor=COL_CLONAL, markeredgecolor="#222222",
               markersize=8, label="DIFF_SP clonal-genus control (n=5)"),
        Line2D([0], [0], color=COL_CONNECT, linewidth=2.4, label="Within-Class ANI span"),
    ]
    ax.legend(
        handles=legend_handles,
        loc="lower center",
        bbox_to_anchor=(0.48, 1.085),
        ncol=2,
        frameon=False,
        fontsize=8.8,
        handletextpad=0.6,
        columnspacing=1.8,
    )

    fig.suptitle(
        "Empirical Phylogenetic Distance Landscape Across 13 Bacterial Classes (k = 5 Paired Panels)",
        x=0.52, y=0.955, fontsize=12.6, fontweight="bold", color="#111111",
    )
    fig.text(
        0.52, 0.02,
        "Small translucent symbols show individual staged reference genomes (n = 5 per Class × tier); "
        "large opaque symbols and labels show panel medians.\n"
        "Classes ordered by DIFF_SP median fastANI descending. All 65 SAME_SP genomes ≥95% ANI; "
        "all 60 true cross-species DIFF_SP genomes <95% ANI.",
        ha="center", va="bottom", fontsize=7.9, color="#4A5568",
    )

    out_pdf = FIG_DIR / "fig01_phylogenetic_ani_landscape.pdf"
    out_png = FIG_DIR / "fig01_phylogenetic_ani_landscape.png"
    fig.savefig(out_pdf, bbox_inches="tight", pad_inches=0.22)
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.22)
    plt.close(fig)


def plot_fig02(manifest: pd.DataFrame, summary: pd.DataFrame, class_order: list[str]) -> None:
    fig, (ax_a, ax_b) = plt.subplots(
        1, 2,
        figsize=(16.0, 6.9),
        gridspec_kw={"width_ratios": [1.05, 1.0], "wspace": 0.62},
    )
    fig.subplots_adjust(left=0.065, right=0.97, top=0.795, bottom=0.145)

    # ------------------------------------------------------------------
    # Panel A: fastANI vs Aligned Fraction (all 130 staged genomes)
    # ------------------------------------------------------------------
    same_df = manifest[manifest["tier"] == "SAME_SP"]
    diff_true_df = manifest[(manifest["tier"] == "DIFF_SP") & (manifest["cohort_flag"] == "true_cross_species")]
    diff_clonal_df = manifest[(manifest["tier"] == "DIFF_SP") & (manifest["cohort_flag"] == "clonal_genus_control")]

    ax_a.axvline(95.0, color=COL_LINE_95, linestyle="--", linewidth=1.2, zorder=1)
    ax_a.axvspan(95.0, 101.2, color="#EBF3F9", alpha=0.55, zorder=0)

    ax_a.scatter(
        diff_true_df["fastani_ani"], diff_true_df["fastani_af"],
        s=42, color=COL_DIFF, alpha=0.80, edgecolor="white", linewidth=0.45,
        marker="^", label=f"DIFF_SP true cross-species (n={len(diff_true_df)})", zorder=3,
    )
    ax_a.scatter(
        diff_clonal_df["fastani_ani"], diff_clonal_df["fastani_af"],
        s=50, color=COL_CLONAL, alpha=0.92, edgecolor="#222222", linewidth=0.7,
        marker="D", label=f"DIFF_SP clonal control (n={len(diff_clonal_df)})", zorder=4,
    )
    ax_a.scatter(
        same_df["fastani_ani"], same_df["fastani_af"],
        s=38, color=COL_SAME, alpha=0.80, edgecolor="white", linewidth=0.45,
        marker="o", label=f"SAME_SP (n={len(same_df)})", zorder=3,
    )

    ax_a.text(
        94.6, 5.0, "95% species\nboundary",
        ha="right", va="bottom", fontsize=8.3, fontweight="bold", color=COL_LINE_95,
    )
    ax_a.text(
        98.1, 5.0, "Same-species\nregime",
        ha="center", va="bottom", fontsize=7.9, color=COL_SAME, alpha=0.9,
    )

    ax_a.set_xlim(74.0, 101.2)
    ax_a.set_ylim(-1.0, 105.5)
    ax_a.set_xlabel("fastANI (%) vs. Target Ground Truth")
    ax_a.set_ylabel("fastANI Aligned Fraction (%)")
    ax_a.grid(True, linestyle="-", alpha=0.28, color="#C8D0D8", zorder=0)
    ax_a.set_axisbelow(True)
    ax_a.set_title("A. ANI vs. Aligned Fraction (All 130 Staged Genomes)", loc="left", pad=18)
    ax_a.legend(
        loc="upper left", frameon=True, facecolor="white", edgecolor="#D5DCE2",
        fontsize=8.3, framealpha=0.95,
    )

    # ------------------------------------------------------------------
    # Panel B: DIFF_SP Length Ratio & Distinct Species Count
    # ------------------------------------------------------------------
    y_order = list(reversed(class_order))
    y_pos = np.arange(len(y_order), dtype=float)
    offsets = np.array([-0.14, -0.07, 0.0, 0.07, 0.14])

    ax_b.axvspan(0.70, 1.30, color=COL_CORRIDOR, alpha=0.75, zorder=0, label="QC bounds [0.70, 1.30]")
    ax_b.axvline(1.00, color=COL_LINE_95, linestyle="--", linewidth=1.1, zorder=1)
    ax_b.axvline(0.70, color="#8A96A3", linestyle=":", linewidth=0.9, zorder=1)
    ax_b.axvline(1.30, color="#8A96A3", linestyle=":", linewidth=0.9, zorder=1)

    sp_map = manifest.groupby("class_name")["target_species"].first().to_dict()
    sum_diff = summary[summary["tier"] == "DIFF_SP"].set_index("class_name")

    for i, cls in enumerate(y_order):
        sub = manifest[(manifest["class_name"] == cls) & (manifest["tier"] == "DIFF_SP")].sort_values("len_ratio")
        ratios = sub["len_ratio"].to_numpy(dtype=float)
        med_r = float(np.median(ratios))
        is_clonal = cls == CLONAL_CLASS
        color = COL_CLONAL if is_clonal else COL_DIFF
        marker = "D" if is_clonal else "^"
        n_sp = int(sum_diff.loc[cls, "n_distinct_species"])

        ax_b.plot([float(np.min(ratios)), float(np.max(ratios))], [i, i], color="#9AA5B1", linewidth=1.5, zorder=2)
        ax_b.scatter(
            ratios, i + offsets[: len(ratios)],
            s=32, color=color, alpha=0.72,
            edgecolor="#333333" if is_clonal else "none", linewidth=0.5 if is_clonal else 0.0,
            marker=marker, zorder=3,
        )
        ax_b.scatter(
            [med_r], [i],
            s=82, color=color,
            edgecolor="#222222" if is_clonal else "white", linewidth=0.95,
            marker=marker, zorder=5,
        )

        txt_color = "#B04200" if n_sp < 5 else "#2B2B2B"
        txt_weight = "bold" if n_sp < 5 else "normal"
        txt_str = f"{n_sp}/5 spp.*" if n_sp < 5 else f"{n_sp}/5 spp."
        ax_b.text(1.335, i, txt_str, ha="left", va="center", fontsize=8.3, color=txt_color, fontweight=txt_weight)

    ax_b.text(1.335, len(y_order) - 0.22, "Distinct spp.", ha="left", va="bottom", fontsize=8.2, fontweight="bold", color="#222222")

    ylabels_b = [make_class_label(c, sp_map[c], include_tag=False) for c in y_order]
    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels(ylabels_b, fontsize=8.6)
    ax_b.set_xlim(0.65, 1.49)
    ax_b.set_xticks([0.70, 0.85, 1.00, 1.15, 1.30])
    ax_b.set_ylim(-0.65, len(y_order) - 0.15)
    ax_b.set_xlabel("Genome Length Ratio (ref_bp / gt_bp)")
    ax_b.grid(True, axis="x", linestyle="-", alpha=0.25, color="#C8D0D8", zorder=0)
    ax_b.set_axisbelow(True)
    ax_b.set_title("B. DIFF_SP Length Ratio & Species Balance", loc="left", pad=18)

    fig.suptitle(
        "Genomic Distance Verification & Panel Quality Audit (exp-02 Paired Cohorts)",
        x=0.51, y=0.955, fontsize=12.8, fontweight="bold", color="#111111",
    )
    fig.text(
        0.52, 0.025,
        "*Two genera have exactly 4 eligible named species in NCBI GenBank Tier B1 "
        "(Elizabethkingia anophelis and Escherichia coli); their 5th panel slot uses the 2nd-best "
        "HQ assembly from a shuffled species (zero duplicate accessions).",
        ha="center", va="bottom", fontsize=7.9, color="#4A5568",
    )

    out_pdf = FIG_DIR / "fig02_ani_vs_aligned_fraction.pdf"
    out_png = FIG_DIR / "fig02_ani_vs_aligned_fraction.png"
    fig.savefig(out_pdf, bbox_inches="tight", pad_inches=0.22)
    fig.savefig(out_png, dpi=300, bbox_inches="tight", pad_inches=0.22)
    plt.close(fig)


def main() -> int:
    configure_style()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    manifest = pd.read_csv(MANIFEST_TSV, sep="\t")
    summary = pd.read_csv(SUMMARY_TSV, sep="\t")

    # Order Classes by DIFF_SP median fastANI descending
    diff_sum = summary[summary["tier"] == "DIFF_SP"].sort_values(
        ["fastani_med_ani", "class_name"], ascending=[False, True]
    )
    class_order = diff_sum["class_name"].tolist()

    plot_fig01(manifest, summary, class_order)
    plot_fig02(manifest, summary, class_order)
    print(f"Saved figures to {FIG_DIR.relative_to(EXP02_DIR)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
