"""
Generate five publication-grade, insight-driven static visualizations of the
Lagrange–Markov spectrum and save them into `lagrange_markov_spectrum/visuals/`.

Run from the repository root:
    python3 -m lagrange_markov_spectrum.src.generate_visuals
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PatchCollection
from matplotlib.patches import Circle, Rectangle
import numpy as np

from .lagrange_spectrum import (
    FREIMAN_CONSTANT,
    cantor_sumset_intervals,
    compute_periodic_spectrum,
    convergent_qualities,
    e_cf_terms,
    empirical_box_dimension_curve,
    find_spectrum_gaps,
    pi_cf_terms,
)
from .markov_tree import (
    generate_markov_tree,
    markov_numbers_up_to,
    zagier_asymptotic,
)

# Palette matching the dark scientific blueprint aesthetic
BG = "#0B1120"
PANEL_BG = "#111827"
GRID = "#1F2937"
TEXT = "#F1F5F9"
MUTED = "#94A3B8"
GOLD = "#F59E0B"
AMBER = "#FB923C"
CYAN = "#38BDF8"
VIOLET = "#A855F7"
EMERALD = "#10B981"
CORAL = "#F43F5E"
PINK = "#EC4899"

VISUALS_DIR = Path(__file__).resolve().parent.parent / "visuals"


def _apply_theme() -> None:
    plt.rcParams.update(
        {
            "figure.facecolor": BG,
            "axes.facecolor": PANEL_BG,
            "axes.edgecolor": "#334155",
            "axes.labelcolor": TEXT,
            "axes.titlecolor": TEXT,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "text.color": TEXT,
            "grid.color": GRID,
            "grid.linestyle": "--",
            "grid.alpha": 0.65,
            "font.family": "DejaVu Sans",
            "legend.facecolor": "#0F172A",
            "legend.edgecolor": "#334155",
        }
    )


# ====================================================================
# Figure 1: Convergent Approximation Landscape (Why phi is most irrational)
# ====================================================================

def make_fig_01_approximation_landscape(out_path: Path) -> None:
    fig, (ax_log, ax_lin) = plt.subplots(1, 2, figsize=(16, 6.8), gridspec_kw={"width_ratios": [1.25, 1.0]})
    fig.patch.set_facecolor(BG)

    series = [
        ("Golden ratio $\\varphi = [\\overline{1}]$", [1] * 35, GOLD, "o", 2.2),
        ("Silver ratio $1+\\sqrt{2} = [\\overline{2}]$", [2] * 30, AMBER, "s", 2.0),
        ("Markov $\\alpha_5 = [\\overline{2,2,1,1}]$", [2, 2, 1, 1] * 9, "#FACC15", "^", 1.8),
        ("Markov $\\alpha_{13} = [\\overline{2,2,1^4}]$", [2, 2, 1, 1, 1, 1] * 6, "#84CC16", "v", 1.6),
        ("Bronze $[\\overline{3}]$ ($L=\\sqrt{13}$)", [3] * 25, VIOLET, "D", 1.8),
        ("$e = [2;1,2,1,1,4,1,1,6,\\dots]$", e_cf_terms(34), CYAN, "o", 2.0),
        ("$\\pi = [3;7,15,1,292,1,\\dots]$", pi_cf_terms(32), CORAL, "o", 2.2),
    ]

    for label, terms, color, marker, lw in series:
        quals = convergent_qualities(terms)
        xs = [q["log10_q"] for q in quals if q["log10_q"] <= 14.5]
        ys = [q["lambda"] for q in quals if q["log10_q"] <= 14.5]
        ax_log.plot(xs, ys, label=label, color=color, marker=marker, markersize=4.5, linewidth=lw, alpha=0.92)
        if "e =" not in label and "\\pi" not in label:
            ax_lin.plot(xs, ys, label=label, color=color, marker=marker, markersize=4.8, linewidth=lw, alpha=0.92)

    # Annotate pi's 355/113 spike
    pi_q = convergent_qualities(pi_cf_terms(20))
    q_355 = [q for q in pi_q if q["n"] == 3][0]
    ax_log.annotate(
        "$355/113$\n$\\lambda \\approx 293.6$",
        xy=(q_355["log10_q"], q_355["lambda"]),
        xytext=(q_355["log10_q"] + 1.8, q_355["lambda"] * 0.72),
        color=CORAL,
        fontsize=9.5,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=CORAL, lw=1.4),
        bbox=dict(boxstyle="round,pad=0.3", fc="#1E1B2E", ec=CORAL, lw=1.0),
    )

    # Reference lines on both panels
    for ax in (ax_log, ax_lin):
        ax.axhline(math.sqrt(5), color=GOLD, ls=":", lw=1.2, alpha=0.7)
        ax.axhline(3.0, color=CYAN, ls="--", lw=1.5, alpha=0.85)
        ax.grid(True)

    ax_log.set_yscale("log")
    ax_log.set_ylim(1.7, 500)
    ax_log.set_xlim(0, 14.8)
    ax_log.set_xlabel("Denominator scale $\\log_{10}(q_n)$", fontsize=11)
    ax_log.set_ylabel("Convergent quality $\\lambda_n = \\frac{1}{q_n |q_n \\alpha - p_n|} = \\alpha_{n+1} + \\frac{q_{n-1}}{q_n}$", fontsize=10.5)
    ax_log.set_title("Global View (Log Scale): Bounded vs. Unbounded Quality", fontsize=12.5, fontweight="bold", pad=10)
    ax_log.text(14.5, 3.18, "Markov threshold $L = 3$", color=CYAN, fontsize=9, ha="right")
    ax_log.legend(loc="upper right", fontsize=8.5, framealpha=0.9)

    # Linear zoom on badly approximable aristocracy
    ax_lin.axhline(math.sqrt(8), color=AMBER, ls=":", lw=1.1, alpha=0.65)
    ax_lin.axhline(math.sqrt(221) / 5, color="#FACC15", ls=":", lw=1.1, alpha=0.65)
    ax_lin.axhline(math.sqrt(13), color=VIOLET, ls=":", lw=1.1, alpha=0.65)
    ax_lin.set_ylim(1.95, 3.85)
    ax_lin.set_xlim(0, 14.5)
    ax_lin.set_xlabel("Denominator scale $\\log_{10}(q_n)$", fontsize=11)
    ax_lin.set_ylabel("Convergent quality $\\lambda_n$ (linear scale)", fontsize=10.5)
    ax_lin.set_title("Zoom on Badly Approximable Numbers ($L < 4$)", fontsize=12.5, fontweight="bold", pad=10)

    ax_lin.text(14.3, math.sqrt(5) + 0.03, "$\\sqrt{5} \\approx 2.236$", color=GOLD, fontsize=8.8, ha="right")
    ax_lin.text(14.3, math.sqrt(8) + 0.03, "$\\sqrt{8} \\approx 2.828$", color=AMBER, fontsize=8.8, ha="right")
    ax_lin.text(14.3, 3.03, "Markov ceiling $L = 3$", color=CYAN, fontsize=8.8, ha="right", fontweight="bold")
    ax_lin.text(14.3, math.sqrt(13) + 0.03, "$\\sqrt{13} \\approx 3.606$", color=VIOLET, fontsize=8.8, ha="right")

    fig.suptitle(
        "Why $\\varphi$ Is the Most Irrational Number: Convergent Quality $\\lambda_n$ Across Scales",
        fontsize=15,
        fontweight="bold",
        y=0.98,
    )
    fig.text(
        0.5,
        0.012,
        "So-what: Smaller $\\limsup \\lambda_n$ means fractions stay farther away. Markov irrationals lock beneath $L = 3$, whereas $e$ climbs linearly and $\\pi$ spikes erratically ($L = \\infty$).",
        ha="center",
        fontsize=10,
        color=MUTED,
        style="italic",
    )
    plt.tight_layout(rect=(0.0, 0.04, 1.0, 0.94))
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


# ====================================================================
# Figure 2: Markov Spanning Tree, Discrete Staircase & Zagier Growth
# ====================================================================

def make_fig_02_markov_tree_and_staircase(out_path: Path) -> None:
    fig = plt.figure(figsize=(17.5, 9.8))
    fig.patch.set_facecolor(BG)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.35, 1.0], height_ratios=[1.0, 1.0], hspace=0.34, wspace=0.22)

    ax_tree = fig.add_subplot(gs[:, 0])
    ax_stair = fig.add_subplot(gs[0, 1])
    ax_zag = fig.add_subplot(gs[1, 1])

    # --- Panel A: Markov Spanning Tree (depth <= 5) ---
    nodes = generate_markov_tree(max_depth=5)
    by_id = {n.node_id: n for n in nodes}

    # Assign clean hierarchical coordinates
    coords = {}
    coords[0] = (0.0, 0.0)
    coords[1] = (0.0, -1.0)
    coords[2] = (0.0, -2.0)

    # For depth >= 3, use binary tree x-positions based on L/R suffix after "RR"
    for n in nodes:
        if n.depth >= 3:
            bits = n.path[2:]  # e.g., "L", "R", "LL", "LR", ...
            k = len(bits)
            idx = int("".join("0" if c == "L" else "1" for c in bits), 2)
            # Spread uniformly in [-1, 1] scaled by depth
            x = ((idx + 0.5) / (2 ** k) - 0.5) * 10.5
            y = -float(n.depth)
            coords[n.node_id] = (x, y)

    spine_colors = {
        "root": "#E2E8F0",
        "fibonacci": GOLD,
        "pell": CYAN,
        "interior": VIOLET,
    }

    # Draw edges first
    for n in nodes:
        if n.parent_id is not None:
            x0, y0 = coords[n.parent_id]
            x1, y1 = coords[n.node_id]
            ec = spine_colors[n.spine] if n.spine in ("fibonacci", "pell") else "#475569"
            lw = 2.2 if n.spine in ("fibonacci", "pell") else 1.3
            ax_tree.plot([x0, x1], [y0, y1], color=ec, lw=lw, alpha=0.85, zorder=1)

    # Draw nodes
    for n in nodes:
        x, y = coords[n.node_id]
        col = spine_colors[n.spine]
        if n.depth <= 4:
            size = 420 if n.depth <= 3 else 310
            ax_tree.scatter([x], [y], s=size, color=PANEL_BG, edgecolors=col, linewidths=2.0, zorder=3)
            fs = 8.8 if n.depth <= 3 else 7.6
            ax_tree.text(x, y, str(n.m), ha="center", va="center", fontsize=fs, fontweight="bold", color=col, zorder=4)
            sub = f"{n.triple}\n({n.farey})"
            offset_y = 0.0 if n.depth <= 2 else -0.36
            offset_x = 0.65 if n.depth <= 2 else 0.0
            ax_tree.text(
                x + offset_x,
                y + offset_y,
                sub,
                ha="left" if n.depth <= 2 else "center",
                va="center",
                fontsize=6.8,
                color=MUTED,
                zorder=4,
            )
        else:
            ax_tree.text(
                x,
                y,
                str(n.m),
                ha="center",
                va="center",
                fontsize=7.2,
                fontweight="bold",
                color=col,
                zorder=4,
                bbox=dict(boxstyle="round,pad=0.28", fc=PANEL_BG, ec=col, lw=1.6),
            )

    ax_tree.set_xlim(-5.9, 5.9)
    ax_tree.set_ylim(-5.65, 0.65)
    ax_tree.axis("off")
    ax_tree.set_title("Markov Spanning Tree via Vieta Jumping (with Farey Fractions)", fontsize=12.5, fontweight="bold", pad=8)

    # Custom legend for spines
    for label, col in [
        ("Root / singular triples", "#E2E8F0"),
        ("Fibonacci spine ($x=1$: $1,2,5,13,34,89,\\dots$)", GOLD),
        ("Pell spine ($x=2$: $5,29,169,985,\\dots$)", CYAN),
        ("Interior branches", VIOLET),
    ]:
        ax_tree.scatter([], [], color=PANEL_BG, edgecolors=col, linewidths=2.0, s=90, label=label)
    ax_tree.legend(loc="upper right", fontsize=8.5, framealpha=0.92)

    # --- Panel B: Discrete Staircase L_m -> 3 ---
    ms = markov_numbers_up_to(10**7)
    top_k = 35
    ms_sub = ms[:top_k]
    Ls = [math.sqrt(9 * m * m - 4) / m for m in ms_sub]
    gaps_to_3 = [3.0 - L for L in Ls]
    ranks = np.arange(1, len(ms_sub) + 1)

    ax_stair.plot(ranks, gaps_to_3, color=GOLD, lw=1.8, marker="o", markersize=4.5, alpha=0.9)
    ax_stair.set_yscale("log")
    ax_stair.set_xlabel("Rank $k$ among Markov numbers", fontsize=10.5)
    ax_stair.set_ylabel("Distance to threshold $3 - L_m \\approx \\frac{2}{3m^2}$", fontsize=10)
    ax_stair.set_title("Exponential Crowding Toward $3$: $\\log(3 - L_m)$", fontsize=12, fontweight="bold", pad=8)
    ax_stair.grid(True)

    for idx_ann in [0, 1, 2, 4, 9, 19]:
        m_val = ms_sub[idx_ann]
        ax_stair.annotate(
            f"$m={m_val}$",
            xy=(ranks[idx_ann], gaps_to_3[idx_ann]),
            xytext=(ranks[idx_ann] + 1.4, gaps_to_3[idx_ann] * 1.9),
            fontsize=8,
            color=TEXT,
            arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8),
        )

    # --- Panel C: Zagier's Asymptotic M(X) ~ C (log 3X)^2 ---
    ms_big = markov_numbers_up_to(10**8)
    xs_grid = np.geomspace(5, 10**8, 250)
    counts = np.searchsorted(ms_big, xs_grid, side="right")
    zag = np.array([zagier_asymptotic(x) for x in xs_grid])

    ax_zag.plot(xs_grid, counts, color=CYAN, lw=2.3, label="Exact count $M(X) = |\\{m \\leq X\\}|$")
    ax_zag.plot(xs_grid, zag, color=CORAL, ls="--", lw=1.9, label="Zagier (1982): $C (\\log 3X)^2$, $C \\approx 0.1807$")
    ax_zag.set_xscale("log")
    ax_zag.set_xlabel("Upper bound $X$ (log scale)", fontsize=10.5)
    ax_zag.set_ylabel("Number of Markov numbers $\\leq X$", fontsize=10)
    ax_zag.set_title("Extreme Sparsity of Markov Numbers (Zagier's Law)", fontsize=12, fontweight="bold", pad=8)
    ax_zag.grid(True)
    ax_zag.legend(loc="upper left", fontsize=8.8)

    fig.suptitle(
        "Anatomy of the Discrete Markov Spectrum ($L < 3$): Spanning Tree, Crowding, and Sparsity",
        fontsize=15,
        fontweight="bold",
        y=0.97,
    )
    fig.text(
        0.5,
        0.012,
        "So-what: Every Markov number arises uniquely from Vieta jumping on a single binary tree; even up to $10^8$ there are fewer than 75 Markov numbers, yet $L_m = \\sqrt{9-4/m^2}$ rushes exponentially to $3$.",
        ha="center",
        fontsize=10,
        color=MUTED,
        style="italic",
    )
    plt.subplots_adjust(left=0.03, right=0.97, top=0.90, bottom=0.08)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


# ====================================================================
# Figure 3: Computed Full Lagrange Spectrum [sqrt(5), 5.2]
# ====================================================================

def make_fig_03_full_lagrange_spectrum(out_path: Path) -> None:
    # Compute genuine periodic spectrum points
    pts = compute_periodic_spectrum(
        specs=(((1, 2), 14), ((1, 2, 3), 9), ((1, 2, 3, 4), 7)),
        max_value=5.25,
    )
    # Also add exact Markov numbers below 3 up to 10^6
    markov_ms = markov_numbers_up_to(10**6)
    markov_Ls = [math.sqrt(9 * m * m - 4) / m for m in markov_ms]

    vals_all = np.array(sorted(set(markov_Ls + [p.value for p in pts])), dtype=float)
    vals_by_max = {
        2: np.array([p.value for p in pts if p.max_digit <= 2], dtype=float),
        3: np.array([p.value for p in pts if p.max_digit == 3], dtype=float),
        4: np.array([p.value for p in pts if p.max_digit == 4], dtype=float),
    }

    fig = plt.figure(figsize=(18, 11))
    fig.patch.set_facecolor(BG)
    gs = fig.add_gridspec(3, 3, height_ratios=[1.45, 1.05, 0.9], hspace=0.42, wspace=0.22)

    ax_main = fig.add_subplot(gs[0, :])
    ax_z1 = fig.add_subplot(gs[1, 0])
    ax_z2 = fig.add_subplot(gs[1, 1])
    ax_z3 = fig.add_subplot(gs[1, 2])
    ax_dim = fig.add_subplot(gs[2, :])

    # --- Row 1: Full Spectrum Stratified Barcode ---
    # Background regime shading
    ax_main.axvspan(math.sqrt(5) - 0.05, 3.0, color=GOLD, alpha=0.07)
    ax_main.axvspan(3.0, FREIMAN_CONSTANT, color=VIOLET, alpha=0.07)
    ax_main.axvspan(FREIMAN_CONSTANT, 5.25, color=EMERALD, alpha=0.09)

    # Plot bands
    ax_main.vlines(markov_Ls, 3.15, 3.85, color=GOLD, lw=1.1, alpha=0.9, label="Markov staircase ($L < 3$, exact)")
    ax_main.vlines(vals_by_max[2], 2.15, 2.85, color=AMBER, lw=0.45, alpha=0.55, label="Alphabet $\\{1, 2\\}$ (period $\\leq 14$)")
    ax_main.vlines(vals_by_max[3], 1.15, 1.85, color=VIOLET, lw=0.35, alpha=0.45, label="Alphabet $\\{1, 2, 3\\}$ (period $\\leq 9$)")
    # Solid continuum base for Hall's Ray [F, 5.25] on the max a_i = 4 band
    ax_main.add_patch(
        Rectangle(
            (FREIMAN_CONSTANT, 0.15),
            5.25 - FREIMAN_CONSTANT,
            0.70,
            facecolor=EMERALD,
            edgecolor="none",
            alpha=0.52,
            zorder=1,
        )
    )
    ax_main.vlines(vals_by_max[4], 0.15, 0.85, color="#34D399", lw=0.35, alpha=0.55, zorder=2, label="Alphabet $\\{1, 2, 3, 4\\}$ (period $\\leq 7$)")

    # Key vertical markers
    landmarks = [
        (math.sqrt(5), "$\\sqrt{5}$", GOLD, 4.02),
        (math.sqrt(8), "$\\sqrt{8}$", AMBER, 4.02),
        (3.0, "$3$", CYAN, 4.02),
        (math.sqrt(12), "$\\sqrt{12}$", "#E879F9", 4.02),
        (math.sqrt(13), "$\\sqrt{13}$", VIOLET, 4.02),
        (FREIMAN_CONSTANT, "$F \\approx 4.528$", EMERALD, 4.02),
    ]
    for xv, txt, col, yv in landmarks:
        ax_main.axvline(xv, color=col, ls="--", lw=1.2, alpha=0.8)
        ax_main.text(xv, yv, txt, color=col, fontsize=9.5, ha="center", va="bottom", fontweight="bold")

    ax_main.set_xlim(2.18, 5.22)
    ax_main.set_ylim(0.0, 4.45)
    ax_main.set_yticks([0.5, 1.5, 2.5, 3.5])
    ax_main.set_yticklabels(["$\\max a_i = 4$", "$\\max a_i = 3$", "$\\max a_i \\leq 2$", "Markov ($<3$)"], fontsize=9.5)
    ax_main.set_xlabel("Lagrange number $L(\\alpha)$", fontsize=10.5)
    ax_main.set_title(
        f"Computed Full Lagrange Spectrum $\\mathcal{{L}} \\cap [\\sqrt{{5}}, 5.2]$  ({len(vals_all):,} periodic points + solid Hall's Ray $[F, \\infty)$)",
        fontsize=13,
        fontweight="bold",
        pad=14,
    )
    ax_main.grid(True, axis="x")

    # Regime labels
    ax_main.text(2.58, 0.35, "DISCRETE\nMARKOV\nSTAIRCASE", color=GOLD, fontsize=8.5, ha="center", fontweight="bold", alpha=0.9)
    ax_main.text(3.78, 3.55, "FRACTAL TRANSITION ZONE $[3, F]$", color=VIOLET, fontsize=9.5, ha="center", fontweight="bold")
    ax_main.text(4.88, 3.45, "HALL'S RAY $[F, \\infty)$\n(100% Solid Continuum)", color=EMERALD, fontsize=9.2, ha="center", fontweight="bold")

    # --- Row 2: Three Zoomed Insets on Real Gaps ---
    zoom_specs = [
        (ax_z1, 3.00, 3.35, "Zoom A: Early Cantor Dust $[3.00, 3.35]$", AMBER),
        (ax_z2, 3.40, 3.70, "Zoom B: $\\sqrt{12} \\to \\sqrt{13}$ Transition", VIOLET),
        (ax_z3, 4.35, 4.65, "Zoom C: Last Gaps Closing Into Solid Hall's Ray $[F, \\infty)$", EMERALD),
    ]
    for ax_z, lo, hi, title, col in zoom_specs:
        sub = vals_all[(vals_all >= lo) & (vals_all <= hi)]
        if lo <= FREIMAN_CONSTANT <= hi:
            # Render solid continuum for [F, hi] so finite-period ticks don't look like gaps
            ax_z.add_patch(
                Rectangle(
                    (FREIMAN_CONSTANT, 0.1),
                    hi - FREIMAN_CONSTANT,
                    0.8,
                    facecolor=EMERALD,
                    edgecolor="none",
                    alpha=0.68,
                    zorder=1,
                )
            )
            sub_left = sub[sub < FREIMAN_CONSTANT]
            sub_right = sub[sub >= FREIMAN_CONSTANT]
            ax_z.vlines(sub_left, 0.1, 0.9, color=col, lw=0.75, alpha=0.82, zorder=2)
            ax_z.vlines(sub_right, 0.1, 0.9, color="#A7F3D0", lw=0.55, alpha=0.55, zorder=2)
            # Only highlight real gaps strictly below Freiman's constant F
            gaps = find_spectrum_gaps(sub_left, low=lo, high=FREIMAN_CONSTANT, min_gap=0.004)[:3]
            ax_z.text(
                0.5 * (FREIMAN_CONSTANT + hi),
                0.50,
                "SOLID CONTINUUM\n$[F, \\infty)$\n(0 gaps; ticks = period $\\leq 7$)",
                color="#06281E",
                fontsize=7.8,
                fontweight="bold",
                ha="center",
                va="center",
                zorder=4,
                bbox=dict(boxstyle="round,pad=0.3", fc="#6EE7B7", ec=EMERALD, alpha=0.92, lw=1.0),
            )
        else:
            ax_z.vlines(sub, 0.1, 0.9, color=col, lw=0.75, alpha=0.78)
            gaps = find_spectrum_gaps(sub, low=lo, high=hi, min_gap=0.004)[:3]

        for ga, gb, gw in gaps:
            ax_z.axvspan(ga, gb, color=CORAL, alpha=0.18)
            if gw >= 0.012:
                ax_z.text(
                    0.5 * (ga + gb),
                    0.94,
                    f"gap\n{gw:.3f}",
                    color=CORAL,
                    fontsize=7.5,
                    ha="center",
                    va="top",
                    fontweight="bold",
                )
        if lo <= math.sqrt(12) <= hi:
            ax_z.axvline(math.sqrt(12), color="#E879F9", ls="--", lw=1.2)
            ax_z.text(math.sqrt(12) - 0.004, 0.05, "$\\sqrt{12}$", color="#E879F9", fontsize=8.5, ha="right")
        if lo <= math.sqrt(13) <= hi:
            ax_z.axvline(math.sqrt(13), color=CYAN, ls="--", lw=1.2)
            ax_z.text(math.sqrt(13) + 0.004, 0.05, "$\\sqrt{13}$", color=CYAN, fontsize=8.5, ha="left")
        if lo <= FREIMAN_CONSTANT <= hi:
            ax_z.axvline(FREIMAN_CONSTANT, color="#A7F3D0", ls="--", lw=1.8, zorder=5)
            ax_z.text(FREIMAN_CONSTANT - 0.005, 0.04, "$F$", color=EMERALD, fontsize=9.5, ha="right", fontweight="bold")
        ax_z.set_xlim(lo, hi)
        ax_z.set_ylim(0, 1.05)
        ax_z.set_yticks([])
        ax_z.set_title(title, fontsize=10.5, fontweight="bold", pad=6)
        ax_z.set_xlabel("$L(\\alpha)$", fontsize=9.5)
        ax_z.grid(True, axis="x")

    # --- Row 3: Empirical Box-Counting Dimension & Density Profile ---
    t_grid = np.linspace(3.02, 5.15, 140)
    dims = empirical_box_dimension_curve(vals_all, t_grid)
    ax_dim.plot(t_grid, dims, color=CYAN, lw=2.3, label="Empirical box-counting dim $\\dim_B(\\mathcal{L}_{\\mathrm{enum}} \\cap [3, t])$")
    ax_dim.fill_between(t_grid, 0, dims, color=CYAN, alpha=0.14)
    ax_dim.axvline(3.0, color=CYAN, ls="--", lw=1.1, alpha=0.7)
    ax_dim.axvline(math.sqrt(12), color="#E879F9", ls="--", lw=1.1, alpha=0.7)
    ax_dim.axvline(FREIMAN_CONSTANT, color=EMERALD, ls="--", lw=1.4, alpha=0.85)
    ax_dim.axhline(1.0, color=EMERALD, ls=":", lw=1.1, alpha=0.7)
    ax_dim.set_xlim(2.95, 5.20)
    ax_dim.set_ylim(0.0, 1.08)
    ax_dim.set_xlabel("Upper cutoff $t$", fontsize=10.5)
    ax_dim.set_ylabel("Empirical dim", fontsize=10)
    ax_dim.set_title("Fractal Dimension Growth Across $[3, F]$ (Empirical Finite-Period Estimate)", fontsize=11.5, fontweight="bold", pad=6)
    ax_dim.grid(True)
    ax_dim.legend(loc="lower right", fontsize=9)

    fig.suptitle(
        "The Full Lagrange Spectrum: From Discrete Markov Numbers to Fractal Dust and Hall's Ray",
        fontsize=15.5,
        fontweight="bold",
        y=0.975,
    )
    fig.text(
        0.5,
        0.01,
        "So-what: Above $3$, $\\mathcal{L}$ does not jump straight to a continuum—each new partial quotient alphabet layers denser Cantor clusters until the last gap closes at Freiman's constant $F \\approx 4.52783$.",
        ha="center",
        fontsize=10,
        color=MUTED,
        style="italic",
    )
    plt.subplots_adjust(left=0.07, right=0.97, top=0.91, bottom=0.07)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


# ====================================================================
# Figure 4: 2D Gauss–Cantor Sumset Geometry K(N) x K(N) -> K(N) + K(N)
# ====================================================================

def make_fig_04_cantor_sum_geometry(out_path: Path) -> None:
    configs = [
        (2, 5, AMBER, "N = 2: $K(2) \\times K(2)$\n(Digits $\\{1, 2\\}$: Thin Dust & Wide Corridors)"),
        (3, 4, VIOLET, "N = 3: $K(3) \\times K(3)$\n(Digits $\\{1, 2, 3\\}$: Span $> 1$, Still Slightly Too Thin)"),
        (4, 3, EMERALD, "N = 4: $K(4) \\times K(4)$\n(Digits $\\{1, 2, 3, 4\\}$: Hall's Theorem — Zero Gaps!)"),
    ]

    fig = plt.figure(figsize=(18.0, 9.6))
    fig.patch.set_facecolor(BG)
    gs = fig.add_gridspec(2, 3, height_ratios=[3.2, 1.05], hspace=0.30, wspace=0.22)

    for col_idx, (N, depth, color, title) in enumerate(configs):
        info = cantor_sumset_intervals(N, depth)
        ivs = info["cantor_intervals"]
        merged = info["sumset_intervals"]
        gaps = info["gaps"]
        lo_sum, hi_sum = info["bounds"]
        span = hi_sum - lo_sum

        ax2d = fig.add_subplot(gs[0, col_idx])
        ax1d = fig.add_subplot(gs[1, col_idx])

        # Draw 2D Cantor product K(N) x K(N) as filled rectangles
        rects = []
        for x0, x1 in ivs:
            w = x1 - x0
            for y0, y1 in ivs:
                rects.append(Rectangle((x0, y0), w, y1 - y0))
        pc = PatchCollection(rects, facecolor=color, edgecolor="none", alpha=0.85)
        ax2d.add_collection(pc)

        lo_c = ivs[0][0]
        hi_c = ivs[-1][1]
        pad = 0.04 * (hi_c - lo_c)
        ax2d.set_xlim(lo_c - pad, hi_c + pad)
        ax2d.set_ylim(lo_c - pad, hi_c + pad)
        ax2d.set_aspect("equal", adjustable="box")
        ax2d.set_xlabel("$x = [0; a_{i+1}, a_{i+2}, \\dots] \\in K(" + str(N) + ")$ (future tail)", fontsize=9.5)
        if col_idx == 0:
            ax2d.set_ylabel("$y = [0; a_{i-1}, a_{i-2}, \\dots] \\in K(" + str(N) + ")$ (past tail)", fontsize=9.5)
        ax2d.set_title(title, fontsize=11.2, fontweight="bold", pad=8)
        ax2d.grid(True, alpha=0.35)

        # Draw 45-degree projection line x + y = s
        xs_line = np.linspace(lo_c - pad, hi_c + pad, 200)
        if gaps:
            biggest_gap = max(gaps, key=lambda g: g[1] - g[0])
            t_gap = 0.5 * (biggest_gap[0] + biggest_gap[1])
            ax2d.plot(xs_line, t_gap - xs_line, color=CORAL, ls="--", lw=1.9, label=f"Escaping gap ray $x+y={t_gap:.3f}$")
            ax2d.legend(loc="upper right", fontsize=8.4, framealpha=0.92)
        else:
            t_mid = 0.5 * (lo_sum + hi_sum)
            ax2d.plot(xs_line, t_mid - xs_line, color=CYAN, ls="--", lw=1.8, label="Every $45^\\circ$ ray $x+y=s$ hits dust!")
            ax2d.legend(loc="upper right", fontsize=8.4, framealpha=0.92)

        # --- Bottom 1D Sumset Strip S_N = K(N) + K(N) ---
        for a, b in merged:
            ax1d.add_patch(Rectangle((a, 0.25), b - a, 0.5, facecolor=color, edgecolor="none", alpha=0.92))
        for ga, gb in gaps:
            ax1d.add_patch(Rectangle((ga, 0.12), gb - ga, 0.76, facecolor=CORAL, edgecolor="none", alpha=0.45))

        ax1d.set_xlim(lo_sum - 0.02, hi_sum + 0.02)
        ax1d.set_ylim(0.0, 1.05)
        ax1d.set_yticks([])
        ax1d.set_xlabel(f"$s = x + y \\in S_{N} = K({N}) + K({N})$   (span $= {span:.3f}$)", fontsize=9.5)
        cov_pct = info["coverage_fraction"] * 100.0
        span_note = "span < 1" if span < 1.0 else "span > 1"
        status = f"Gaps: {info['num_gaps']}  |  Coverage: {cov_pct:.2f}%  |  {span_note}"
        ax1d.set_title(status, fontsize=9.8, color=CORAL if info["num_gaps"] > 0 else EMERALD, fontweight="bold", pad=5)
        ax1d.grid(True, axis="x", alpha=0.4)

    fig.suptitle(
        "The Geometric Reason Hall's Ray Exists: $45^\\circ$ Projections of $K(N) \\times K(N)$",
        fontsize=15.5,
        fontweight="bold",
        y=0.975,
    )
    # Explicit mathematical definition banner right under the title
    fig.text(
        0.5,
        0.918,
        "Gauss–Cantor Set:  $K(N) = \\{[0; a_1, a_2, \\dots] \\in [0,1] : 1 \\leq a_i \\leq N\\}$    |    "
        "Perron Cut:  $\\lambda_0 = a_0 + x + y$   ($x, y \\in K(N)$)    |    "
        "$t \\in \\mathcal{L}$ $\\Leftrightarrow$ diagonal $x + y = t - a_0$ hits $K(N) \\times K(N)$",
        ha="center",
        va="center",
        fontsize=10.3,
        color=TEXT,
        bbox=dict(boxstyle="round,pad=0.45", fc="#172033", ec=CYAN, lw=1.1),
    )
    fig.text(
        0.5,
        0.015,
        "Hall's Tiling Mechanism: When $S_4 = K(4)+K(4)$ is a solid interval of span $1.243 \\geq 1$ (0 gaps), integer shifts $\\bigcup_{a_0 \\geq 5} (a_0 + S_4)$ overlap seamlessly with no gaps left—creating Hall's Ray $[c, \\infty)$!",
        ha="center",
        fontsize=10,
        color=MUTED,
        style="italic",
    )
    plt.subplots_adjust(left=0.05, right=0.97, top=0.84, bottom=0.09)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


# ====================================================================
# Figure 5: Hyperbolic / Ford Circle Geometry of Irrationality
# ====================================================================

def _ford_circles(x_min: float, x_max: float, q_max: int) -> List[Tuple[int, int, float, float]]:
    """Return list of (p, q, center_x, radius) for reduced fractions p/q in [x_min, x_max]."""
    out = []
    for q in range(1, q_max + 1):
        p_lo = max(0, int(math.floor(x_min * q)) - 1)
        p_hi = int(math.ceil(x_max * q)) + 1
        for p in range(p_lo, p_hi + 1):
            if math.gcd(p, q) == 1:
                cx = p / q
                r = 1.0 / (2.0 * q * q)
                if cx + r >= x_min and cx - r <= x_max:
                    out.append((p, q, cx, r))
    return out


def make_fig_05_ford_circles(out_path: Path) -> None:
    fig = plt.figure(figsize=(17.5, 9.6))
    fig.patch.set_facecolor(BG)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1.05], hspace=0.34, wspace=0.22)

    ax_top = fig.add_subplot(gs[0, :])
    ax_phi = fig.add_subplot(gs[1, 0])
    ax_pi = fig.add_subplot(gs[1, 1])

    phi_frac = (math.sqrt(5) - 1) / 2.0  # 0.6180339887...
    silver_frac = math.sqrt(2) - 1.0  # 0.4142135624...
    alpha5_frac = (9 + math.sqrt(221)) / 10.0 - 2.0  # 0.3866068747...
    pi_frac = math.pi - 3.0  # 0.1415926536...

    # --- Top Panel: Overview of [0, 1] ---
    circles_top = _ford_circles(0.0, 1.0, q_max=22)
    for p, q, cx, r in circles_top:
        circ = Circle((cx, r), r, facecolor="#1E293B", edgecolor="#475569", lw=0.8 if q > 5 else 1.3, alpha=0.85)
        ax_top.add_patch(circ)
        if q <= 5 and 0.0 <= cx <= 1.0:
            ax_top.text(cx, r, f"{p}/{q}", ha="center", va="center", fontsize=8 if q <= 3 else 6.8, color=TEXT)

    geodesics = [
        (pi_frac, "$\\pi - 3 \\approx 0.1416$", CORAL),
        (alpha5_frac, "$\\alpha_5 - 2 \\approx 0.3866$", "#FACC15"),
        (silver_frac, "$\\sqrt{2} - 1 \\approx 0.4142$", AMBER),
        (phi_frac, "$\\varphi - 1 \\approx 0.6180$", GOLD),
    ]
    for xv, label, col in geodesics:
        ax_top.axvline(xv, color=col, lw=2.0, ls="-", alpha=0.92, label=label)

    ax_top.set_xlim(0.0, 1.0)
    ax_top.set_ylim(0.0, 0.32)
    ax_top.set_xlabel("Real axis $x = \\{\\alpha\\} \\in [0, 1]$", fontsize=10.5)
    ax_top.set_ylabel("Hyperbolic height $y$", fontsize=10.5)
    ax_top.set_title("Ford Circles in the Upper Half-Plane $\\mathbb{H}^2$: Vertical Geodesics Descending to $\\mathbb{R}$", fontsize=12.5, fontweight="bold", pad=8)
    ax_top.legend(loc="upper center", ncol=4, fontsize=9.2, framealpha=0.92)
    ax_top.grid(True, alpha=0.35)

    # --- Bottom-Left: Zoom around phi - 1 = 0.618034 ---
    lo_phi, hi_phi = 0.56, 0.68
    circles_phi = _ford_circles(lo_phi, hi_phi, q_max=34)
    fib_fracs = {(1, 2), (2, 3), (3, 5), (5, 8), (8, 13), (13, 21), (21, 34)}
    for p, q, cx, r in circles_phi:
        is_fib = (p, q) in fib_fracs
        ec = GOLD if is_fib else "#475569"
        fc = "#2A2210" if is_fib else "#1E293B"
        circ = Circle((cx, r), r, facecolor=fc, edgecolor=ec, lw=1.4 if is_fib else 0.7, alpha=0.88)
        ax_phi.add_patch(circ)
        if is_fib and q <= 13 and r < 0.042 and lo_phi < cx < hi_phi:
            ax_phi.text(cx, r, f"{p}/{q}", ha="center", va="center", fontsize=8 if q <= 8 else 6.8, color=GOLD, fontweight="bold")

    ax_phi.axvline(phi_frac, color=GOLD, lw=2.2, zorder=5)
    ax_phi.set_xlim(lo_phi, hi_phi)
    ax_phi.set_ylim(0.0, 0.045)
    ax_phi.set_xlabel("$x$ near $\\varphi - 1 \\approx 0.61803$", fontsize=10)
    ax_phi.set_ylabel("Height $y$", fontsize=10)
    ax_phi.set_title("Zoom on $\\varphi$: Threading the Tightest Cusps ($L = \\sqrt{5}$)", fontsize=11.5, fontweight="bold", pad=8)
    ax_phi.text(
        0.565,
        0.039,
        "Fibonacci circles ($3/5, 5/8, 8/13, 13/21$)\nonly graze $\\varphi$ near their edges—\nnever a deep direct hit!",
        fontsize=8.8,
        color=GOLD,
        bbox=dict(boxstyle="round,pad=0.35", fc="#0F172A", ec=GOLD, lw=0.9),
    )
    ax_phi.grid(True, alpha=0.35)

    # --- Bottom-Right: Zoom around pi - 3 = 0.141593 ---
    lo_pi, hi_pi = 0.08, 0.20
    circles_pi = _ford_circles(lo_pi, hi_pi, q_max=34)
    for p, q, cx, r in circles_pi:
        is_hit = (p, q) == (1, 7)
        ec = CORAL if is_hit else "#475569"
        fc = "#33141E" if is_hit else "#1E293B"
        circ = Circle((cx, r), r, facecolor=fc, edgecolor=ec, lw=1.8 if is_hit else 0.7, alpha=0.88)
        ax_pi.add_patch(circ)
        if (p, q) in {(1, 7), (1, 6), (1, 8), (1, 5), (2, 13), (2, 15)}:
            ax_pi.text(cx, r, f"{p}/{q}", ha="center", va="center", fontsize=8 if q <= 8 else 6.8, color=CORAL if is_hit else TEXT, fontweight="bold" if is_hit else "normal")

    ax_pi.axvline(pi_frac, color=CORAL, lw=2.2, zorder=5)
    ax_pi.set_xlim(lo_pi, hi_pi)
    ax_pi.set_ylim(0.0, 0.045)
    ax_pi.set_xlabel("$x$ near $\\pi - 3 \\approx 0.14159$", fontsize=10)
    ax_pi.set_ylabel("Height $y$", fontsize=10)
    ax_pi.set_title("Zoom on $\\pi$: Plunging Deep Into $1/7$ (and $16/113$)", fontsize=11.5, fontweight="bold", pad=8)
    ax_pi.text(
        0.084,
        0.036,
        "$\\pi - 3$ dives straight through\nthe heart of the $1/7$ Ford circle\n(and later $16/113$ at depth $\\lambda \\approx 293.6$!)",
        fontsize=8.8,
        color=CORAL,
        bbox=dict(boxstyle="round,pad=0.35", fc="#0F172A", ec=CORAL, lw=0.9),
    )
    ax_pi.grid(True, alpha=0.35)

    fig.suptitle(
        "Hyperbolic Geometry of Diophantine Approximation: Ford Circles vs. Irrational Geodesics",
        fontsize=15.5,
        fontweight="bold",
        y=0.975,
    )
    fig.text(
        0.5,
        0.012,
        "So-what: Each rational $p/q$ sits beneath a Ford circle of radius $1/(2q^2)$. An irrational is 'more irrational' precisely when its vertical geodesic avoids plunging deep into large Ford circles.",
        ha="center",
        fontsize=10,
        color=MUTED,
        style="italic",
    )
    plt.subplots_adjust(left=0.06, right=0.97, top=0.90, bottom=0.08)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def generate_all() -> None:
    _apply_theme()
    VISUALS_DIR.mkdir(parents=True, exist_ok=True)
    jobs = [
        ("01_approximation_landscape.png", make_fig_01_approximation_landscape),
        ("02_markov_tree_and_staircase.png", make_fig_02_markov_tree_and_staircase),
        ("03_full_lagrange_spectrum.png", make_fig_03_full_lagrange_spectrum),
        ("04_cantor_sum_geometry.png", make_fig_04_cantor_sum_geometry),
        ("05_ford_circles_diophantine.png", make_fig_05_ford_circles),
    ]
    for fname, fn in jobs:
        out = VISUALS_DIR / fname
        print(f"Generating {out.name} ...")
        fn(out)
    print("All 5 static visuals generated successfully.")


if __name__ == "__main__":
    generate_all()
