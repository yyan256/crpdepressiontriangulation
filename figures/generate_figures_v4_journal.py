# -*- coding: utf-8 -*-
"""Journal-style figure suite for PSY-D-26-02386 (v4).

Style targets (Psychiatry Research / Elsevier):
  - Arial, no in-image titles (captions live in the manuscript)
  - Bold panel letters (A/B/C) where multi-panel
  - Colour-blind-safe palette (blue/orange/red/grey), 600 dpi
  - Forest plots: square/diamond markers, right-side estimate columns
Sizes: double-column ~7.5 in, 1.3-column ~5.2 in.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Polygon
import numpy as np
import os

OUT = os.path.dirname(os.path.abspath(__file__))

# ---------------------------------------------------------------- palette
BLUE   = "#2166AC"   # primary (without BMI / observational paths)
LBLUE  = "#92C5DE"   # secondary (with BMI)
RED    = "#B2182B"   # null emphasis / tags
ORANGE = "#D95F02"   # suggestive / reverse MR
GREY   = "#4D4D4D"   # neutral text
LGREY  = "#B3B3B3"
INK    = "#1A1A1A"

plt.rcParams.update({
    "font.family": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 10,
    "axes.edgecolor": INK,
    "axes.labelcolor": INK,
    "axes.linewidth": 0.9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.color": INK, "ytick.color": INK,
    "text.color": INK,
    "savefig.dpi": 600,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.06,
})

def panel(ax, s, dx=0.0, dy=0.0):
    ax.text(-0.06 + dx, 1.05 + dy, s, transform=ax.transAxes,
            fontsize=13, fontweight="bold", va="bottom", ha="left")

# =====================================================================
# Figure 1 — triangulation framework (clean, journal style)
# =====================================================================
def fig1():
    fig, ax = plt.subplots(figsize=(7.6, 6.2))
    ax.set_xlim(0, 10); ax.set_ylim(-0.4, 7.6); ax.axis("off")

    def box(x, y, w, h, text, fc, ec, fs=10, tc=INK, bold=True):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.06,rounding_size=0.12",
                                    fc=fc, ec=ec, lw=1.3))
        ax.text(x + w/2, y + h/2, text, ha="center", va="center",
                fontsize=fs, color=tc, fontweight="bold" if bold else "normal")

    def arrow(p1, p2, color, lw=1.9, ls="-", rad=0.0, ms=13):
        ax.add_patch(FancyArrowPatch(p1, p2, arrowstyle="-|>", mutation_scale=ms,
                                     color=color, lw=lw, linestyle=ls,
                                     connectionstyle=f"arc3,rad={rad}", zorder=3))

    # main mediation triangle
    box(0.25, 5.35, 2.25, 1.05, "Pro-inflammatory\ndiet (DII $\\uparrow$)", "#FDF0E7", "#E8A66B")
    box(3.95, 5.35, 2.35, 1.05, "Systemic\ninflammation (CRP)", "#E7F0F8", "#5B93C4")
    box(7.45, 6.10, 2.30, 0.95, "Somatic\ndimension", "#FBE9EC", "#D47A84")
    box(7.45, 4.35, 2.30, 0.95, "Cognitive\ndimension", "#F2F2F2", "#9E9E9E")

    arrow((2.55, 5.88), (3.93, 5.88), BLUE)
    ax.text(3.24, 6.02, "a = 0.080***", ha="center", fontsize=9, color=BLUE, fontweight="bold")
    arrow((6.34, 6.10), (7.42, 6.52), BLUE)
    ax.text(6.72, 6.58, "b = 0.069***", ha="center", fontsize=9, color=BLUE, fontweight="bold")
    arrow((6.34, 5.62), (7.42, 4.88), BLUE)
    ax.text(6.80, 5.02, "b = 0.066***", ha="center", fontsize=9, color=BLUE, fontweight="bold")

    # direct path c' (dashed red, below the a/b paths)
    arrow((2.55, 5.50), (7.42, 6.28), RED, lw=1.3, ls=(0, (5, 3)), rad=-0.18)
    ax.text(4.30, 4.62, "c$'$ (direct path)", ha="center", fontsize=9, color=RED)

    # indirect proportions
    ax.text(8.60, 7.32, "indirect: 7.3% (15.1% w/o BMI)", fontsize=8.4, color=BLUE,
            ha="center", style="italic")
    ax.text(8.60, 4.10, "indirect: 7.5% (12.9% w/o BMI)", fontsize=8.4, color=BLUE,
            ha="center", style="italic")

    # BMI (multiple possible roles)
    box(2.60, 2.95, 1.70, 0.85, "BMI", "#F2F2F2", "#9E9E9E")
    arrow((3.75, 3.82), (4.72, 5.31), GREY, lw=1.25, ls=(0, (4, 3)))
    arrow((4.32, 3.62), (7.42, 4.62), GREY, lw=1.25, ls=(0, (4, 3)), rad=-0.16)
    ax.text(3.05, 2.52, "BMI may act as confounder,\nmediator, or collider", fontsize=8.2,
            color=GREY, style="italic", ha="center")

    # reverse causation
    box(2.90, 0.80, 3.00, 0.85, "Reverse causation\n(MDD $\\rightarrow$ CRP)",
        "#FBEFDF", "#DD9B44", fs=9)
    arrow((5.05, 1.69), (5.12, 5.31), ORANGE, lw=1.4, ls=(0, (5, 3)), rad=0.20)

    # MR evidence summary (single box, three bullets)
    bx, by, bw, bh = 6.85, 0.55, 3.00, 1.80
    ax.add_patch(FancyBboxPatch((bx, by), bw, bh, boxstyle="round,pad=0.06,rounding_size=0.10",
                                fc="white", ec=GREY, lw=1.1))
    ax.text(bx + bw/2, by + bh - 0.26, "MR evidence", ha="center", fontsize=9.5,
            fontweight="bold", color=INK)
    rows = [
        (RED,    "CRP $\\rightarrow$ MDD: null"),
        (ORANGE, "MDD $\\rightarrow$ CRP: hypothesis-generating"),
        (GREY,   "Nutrient two-step: not supported"),
    ]
    for i, (c, s) in enumerate(rows):
        yy = by + bh - 0.58 - i * 0.32
        ax.plot([bx + 0.15], [yy], marker="o", ms=3.5, color=c)
        ax.text(bx + 0.28, yy, s, fontsize=8.0, color=INK, va="center")
    ax.text(bx + bw/2, by + 0.14, "p = 0.93 / 0.038;\nfiber not estimable, VitD $\\alpha$ p = 0.46",
            fontsize=7.2, color=GREY, style="italic", ha="center", va="bottom")

    # legend
    handles = [
        plt.Line2D([], [], color=BLUE, lw=2.2, label="Observational path (estimated)"),
        plt.Line2D([], [], color=RED, lw=1.3, ls="--", label="Direct path c$'$"),
        plt.Line2D([], [], color=GREY, lw=1.25, ls="--", label="BMI (multiple possible roles)"),
        plt.Line2D([], [], color=ORANGE, lw=1.4, ls="--", label="MR reverse (hypothesis-generating)"),
    ]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(-0.02, -0.03),
              fontsize=8.2, frameon=False, ncol=2, columnspacing=1.4, handlelength=1.9)
    fig.savefig(f"{OUT}/Figure1_triangulation_de_novo.png")
    plt.close(fig)

# =====================================================================
# shared grouped-bar renderer (Figures 2 & 4)
# =====================================================================
def grouped_bars(fname, cats, no_bmi, w_bmi, ci1, ci2, ylabel, xtick2=None, figsize=(5.2, 4.3), ymax=None):
    x = np.arange(len(cats)); w = 0.36
    fig, ax = plt.subplots(figsize=figsize)
    yerr1 = [np.array(no_bmi) - np.array([c[0] for c in ci1]),
             np.array([c[1] for c in ci1]) - np.array(no_bmi)]
    yerr2 = [np.array(w_bmi) - np.array([c[0] for c in ci2]),
             np.array([c[1] for c in ci2]) - np.array(w_bmi)]
    ax.bar(x - w/2, no_bmi, w, yerr=yerr1, capsize=3.5, color=BLUE,
           label="Without BMI adjustment", error_kw=dict(lw=1.0, ecolor=GREY), zorder=3)
    ax.bar(x + w/2, w_bmi, w, yerr=yerr2, capsize=3.5, color=LBLUE,
           label="With BMI adjustment", error_kw=dict(lw=1.0, ecolor=GREY), zorder=3)
    off = ymax * 0.030 if ymax else max(no_bmi) * 0.035
    for i in range(len(cats)):
        ax.text(x[i] - w/2, no_bmi[i] + off, f"{no_bmi[i]:.1f}", ha="center", va="bottom",
                fontsize=9.5, fontweight="bold", color=BLUE, zorder=4)
        ax.text(x[i] + w/2, w_bmi[i] + off, f"{w_bmi[i]:.1f}", ha="center", va="bottom",
                fontsize=9.5, fontweight="bold", color=BLUE, zorder=4)
    ax.set_xticks(x)
    labels = [c if not xtick2 else f"{c}\n{xtick2[i]}" for i, c in enumerate(cats)]
    ax.set_xticklabels(labels, fontsize=9.5)
    ax.set_ylabel(ylabel)
    ax.set_ylim(0, ymax or (max([c[1] for c in ci1]) * 1.22))
    ax.yaxis.grid(True, lw=0.45, alpha=0.45, color="#C9C9C9")
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=9, loc="upper right")
    ax.tick_params(axis="x", length=0)
    fig.tight_layout()
    fig.savefig(f"{OUT}/{fname}")
    plt.close(fig)

def fig2():
    grouped_bars(
        "Figure2_BMI_mediation_de_novo.png",
        ["Somatic\ndimension", "Cognitive\ndimension"],
        [15.1, 12.9], [7.3, 7.5],
        [(9.9, 20.4), (5.9, 20.0)], [(3.8, 10.9), (2.5, 12.6)],
        "Indirect association (%)", figsize=(5.2, 4.2), ymax=22.5)

def fig4():
    grouped_bars(
        "Figure4_multi_marker_de_novo.png",
        ["hs-CRP", "WBC"],
        [15.1, 8.4], [7.3, 3.7],
        [(9.9, 20.4), (4.2, 14.1)], [(3.8, 10.9), (1.1, 8.9)],
        "Indirect association (%)",
        xtick2=["(MR null, de novo)", "(MR null, de novo)"],
        figsize=(5.0, 4.4), ymax=23.5)

# =====================================================================
# Figure 3 — two-step MR forest (3 panels, journal style)
# =====================================================================
def fig3():
    rows = [
        ("A", "Step 1:  vitamin D $\\rightarrow$ CRP  ($\\alpha$)", -0.0651, 0.0877, 0.458),
        ("B", "Step 2:  CRP $\\rightarrow$ MDD  ($\\beta$)",        -0.0013, 0.0148, 0.931),
        ("C", "Indirect effect  ($\\alpha \\times \\beta$)",         8.36e-5, 9.71e-4, 0.931),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.9))
    for ax, (lab, title, b, se, p) in zip(axes, rows):
        lo, hi = b - 1.96 * se, b + 1.96 * se
        m = max(abs(lo), abs(hi)) * 1.30
        ax.axvline(0, color=INK, lw=1.0, zorder=2)
        ax.hlines(0, -m, m, color="#E6E6E6", lw=0.8, zorder=1)
        ax.errorbar(b, 0, xerr=[[b - lo], [hi - b]], fmt="s", color=BLUE,
                    ecolor=BLUE, elinewidth=2.4, capsize=4.5, capthick=1.6,
                    markersize=7, markeredgecolor="white", markeredgewidth=0.8, zorder=4)
        ax.set_xlim(-m, m); ax.set_ylim(-1.1, 1.5)
        ax.set_yticks([])
        ax.set_title(title, fontsize=9.3, pad=7)
        ax.set_xlabel("Effect estimate", fontsize=8.8)
        ax.text(0.03, 0.97, f"{b:.3g}", transform=ax.transAxes, ha="left", va="top",
                fontsize=10.5, fontweight="bold", color=INK)
        ax.text(0.03, 0.79, f"95% CI [{lo:.2g}, {hi:.2g}]", transform=ax.transAxes,
                ha="left", va="top", fontsize=8.2, color=GREY)
        ax.text(0.03, 0.63, f"p = {p:.3f}", transform=ax.transAxes, ha="left",
                va="top", fontsize=8.6, color=INK)
        panel(ax, lab, dx=0.02, dy=-0.02)
        ax.tick_params(labelsize=8)
    fig.subplots_adjust(wspace=0.22, left=0.045, right=0.985, top=0.86, bottom=0.20)
    fig.savefig(f"{OUT}/Figure3_two_step_MR_de_novo.png")
    plt.close(fig)

# =====================================================================
# Figure 5 — IL6R drug-target forest plot (proper forest)
# =====================================================================
def fig5():
    rows = ["rs4129267", "rs6672627", "IVW (fixed effect)"]
    b  = [-0.0548, -0.0377, -0.0533]
    se = [0.0503, 0.1616, 0.0480]
    p  = [0.275, 0.816, 0.267]
    lo = [b[i] - 1.96 * se[i] for i in range(3)]
    hi = [b[i] + 1.96 * se[i] for i in range(3)]

    fig, ax = plt.subplots(figsize=(7.6, 3.0))
    y = np.array([2, 1, 0])
    XL, XR = -0.46, 0.72
    ax.axvline(0, color=INK, lw=1.0, zorder=2)
    for i in range(3):
        c = RED if i == 2 else GREY
        ax.hlines(y[i], lo[i], hi[i], color=c, lw=2.4, zorder=3)
        for xx in (lo[i], hi[i]):
            ax.plot([xx], [y[i]], marker="|", ms=9, mew=1.6, color=c, zorder=3)
        if i == 2:  # diamond for pooled estimate
            dxx = 0.022
            poly = Polygon([(b[i] - dxx, y[i]), (b[i], y[i] + 0.14),
                            (b[i] + dxx, y[i]), (b[i], y[i] - 0.14)],
                           closed=True, fc=RED, ec=RED, zorder=4)
            ax.add_patch(poly)
        else:
            ax.plot([b[i]], [y[i]], marker="s", ms=7, color=c,
                    markeredgecolor="white", markeredgewidth=0.8, zorder=4)
        ax.text(0.52, y[i], f"{b[i]:.3f}  [{lo[i]:.3f}, {hi[i]:.3f}]   p = {p[i]:.3f}",
                fontsize=8.6, va="center", color=INK)
    # column header
    ax.text(0.52, 2.62, "$\\beta$  [95% CI]     p", fontsize=8.6, fontweight="bold",
            color=INK, ha="left")
    ax.set_yticks(y); ax.set_yticklabels(rows, fontsize=9.5)
    ax.set_ylim(-0.55, 2.95)
    ax.set_xlim(XL, XR)
    ax.set_xlabel("Effect of genetically proxied IL6R inhibition on MDD ($\\beta$, log-odds)", fontsize=9.5)
    ax.xaxis.grid(True, lw=0.45, alpha=0.45, color="#C9C9C9")
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0)
    fig.tight_layout()
    fig.savefig(f"{OUT}/Figure5_IL6R_forest_de_novo.png")
    plt.close(fig)

# =====================================================================
# Figure S1 — DAG
# =====================================================================
def dag():
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    ax.set_xlim(0, 10); ax.set_ylim(0, 6.2); ax.axis("off")

    def node(x, y, w, h, text, fc, ec, fs=9.8):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.06,rounding_size=0.12",
                                    fc=fc, ec=ec, lw=1.3))
        ax.text(x + w/2, y + h/2, text, ha="center", va="center",
                fontsize=fs, fontweight="bold", color=INK)

    def edge(p1, p2, color=GREY, lw=1.5, ls="-", rad=0.0):
        ax.add_patch(FancyArrowPatch(p1, p2, arrowstyle="-|>", mutation_scale=12,
                                     color=color, lw=lw, linestyle=ls,
                                     connectionstyle=f"arc3,rad={rad}"))

    node(0.35, 3.55, 2.00, 0.95, "Diet (DII)", "#FDF0E7", "#E8A66B")
    node(4.15, 4.95, 1.70, 0.80, "BMI", "#F2F2F2", "#9E9E9E")
    node(4.15, 3.55, 1.70, 0.85, "CRP", "#E7F0F8", "#5B93C4")
    node(7.55, 3.50, 2.20, 0.95, "Depression\n(PHQ-9 dimensions)", "#FBE9EC", "#D47A84")
    node(2.90, 0.45, 4.20, 1.30,
         "Covariate set\nage, sex, race/ethnicity, education,\nsmoking, alcohol, physical activity,\nsleep, income",
         "#F7F7F7", "#A6A6A6", fs=8.4)

    edge((2.37, 4.32), (4.13, 5.22), rad=-0.15)   # DII -> BMI
    edge((2.37, 4.02), (4.13, 4.02))              # DII -> CRP
    edge((2.37, 3.72), (7.53, 3.72), rad=-0.28)   # DII -> Depression (below CRP node)
    edge((5.00, 4.93), (5.00, 4.44))              # BMI -> CRP
    edge((5.87, 5.22), (8.42, 4.49), rad=0.16)    # BMI -> Depression
    edge((5.87, 3.97), (7.53, 3.97))              # CRP -> Depression
    edge((4.00, 1.79), (4.72, 3.51))              # Cov -> CRP
    edge((5.80, 1.79), (8.30, 3.46), rad=0.10)    # Cov -> Depression
    edge((3.60, 1.79), (1.55, 3.51), rad=0.10)    # Cov -> DII

    ax.text(8.05, 1.55, "BMI may be a confounder,\nmediator, or collider of the\ndiet $\\rightarrow$ CRP $\\rightarrow$ depression pathway",
            fontsize=8.2, style="italic", color=GREY, ha="center",
            bbox=dict(boxstyle="round,pad=0.35", fc="white", ec=LGREY, lw=0.9))
    fig.savefig(f"{OUT}/DAG_FigureS1.png")
    plt.close(fig)

# =====================================================================
# Figure S2 — participant flow (STROBE style, minor polish)
# =====================================================================
def flow():
    fig, ax = plt.subplots(figsize=(7.2, 6.4))
    ax.set_xlim(0, 10.4); ax.set_ylim(0, 11.2); ax.axis("off")

    BOX_W, BOX_H, BOX_X = 5.6, 1.25, 1.55
    CX = BOX_X + BOX_W / 2

    def box(y_bottom, title, n):
        ax.add_patch(FancyBboxPatch((BOX_X, y_bottom), BOX_W, BOX_H,
                                    boxstyle="round,pad=0.05,rounding_size=0.10",
                                    linewidth=1.3, edgecolor=INK, facecolor="#F7FAFD"))
        ax.text(CX, y_bottom + BOX_H - 0.34, title, ha="center", va="center", fontsize=10)
        ax.text(CX, y_bottom + BOX_H/2 - 0.30, f"n = {n:,}", ha="center",
                va="center", fontsize=12, fontweight="bold")

    def arrow_between(y_top, y_bottom):
        ax.annotate("", xy=(CX, y_bottom), xytext=(CX, y_top),
                    arrowprops=dict(arrowstyle="-|>", color=GREY, lw=1.3))

    def excl(y_label, text):
        ax.annotate("", xy=(CX + 0.16, y_label), xytext=(CX, y_label),
                    arrowprops=dict(arrowstyle="-", color=RED, lw=1.0))
        ax.text(CX + 0.34, y_label, text, ha="left", va="center",
                fontsize=8.4, color=RED)

    y4, y3, y2, y1 = 0.7, 3.4, 6.1, 8.8
    box(y1, "NHANES participants, merged across\n5 hs-CRP cycles", 48213)
    arrow_between(y1, y2 + BOX_H)
    excl((y1 + y2 + BOX_H)/2, "Excluded: age < 18 y\n(n = 19,256)")
    box(y2, "Adults ($\\geq$ 18 y)", 28957)
    arrow_between(y2, y3 + BOX_H)
    excl((y2 + y3 + BOX_H)/2, "Excluded: DII not estimable\n(n = 1,906)")
    box(y3, "Dietary Inflammatory Index\navailable", 27051)
    arrow_between(y3, y4 + BOX_H)
    excl((y3 + y4 + BOX_H)/2, "Excluded: missing hs-CRP,\nPHQ-9, or survey weight\n(n = 3,032)")
    box(y4, "Complete-case analytical sample", 24019)
    fig.tight_layout()
    fig.savefig(f"{OUT}/FigureS2_participant_flow.png")
    plt.close(fig)

# =====================================================================
# Graphical abstract (Elsevier 5:2, 1328x531 min -> render 9.3x3.73 in)
# =====================================================================
def graphical_abstract():
    fig, ax = plt.subplots(figsize=(9.3, 3.73))
    ax.set_xlim(0, 13.3); ax.set_ylim(0, 5.31); ax.axis("off")

    def box(x, y, w, h, text, fc, ec, fs=10):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.05,rounding_size=0.14",
                                    fc=fc, ec=ec, lw=1.4))
        ax.text(x + w/2, y + h/2, text, ha="center", va="center", fontsize=fs,
                fontweight="bold", color=INK)

    def arrow(p1, p2, color=BLUE, lw=2.2, ls="-", rad=0.0):
        ax.add_patch(FancyArrowPatch(p1, p2, arrowstyle="-|>", mutation_scale=16,
                                     color=color, lw=lw, linestyle=ls,
                                     connectionstyle=f"arc3,rad={rad}"))

    # header
    ax.text(6.65, 4.92, "Dietary inflammatory potential, CRP, and depression:",
            ha="center", fontsize=12.5, fontweight="bold", color=INK)
    ax.text(6.65, 4.48, "NHANES observational mediation triangulated with Mendelian randomization",
            ha="center", fontsize=10.5, color=GREY)

    # mediation triangle
    box(0.35, 2.55, 2.30, 1.00, "Pro-inflammatory\ndiet (DII)", "#FDF0E7", "#E8A66B", fs=9.5)
    box(3.85, 2.55, 2.30, 1.00, "CRP\n(systemic\ninflammation)", "#E7F0F8", "#5B93C4", fs=9.5)
    box(7.35, 2.55, 2.30, 1.00, "Depression\n(PHQ-9)", "#FBE9EC", "#D47A84", fs=9.5)
    arrow((2.69, 3.05), (3.81, 3.05))
    arrow((6.19, 3.05), (7.31, 3.05))
    ax.text(3.25, 3.30, "a", ha="center", fontsize=9.5, color=BLUE, fontweight="bold")
    ax.text(6.75, 3.30, "b", ha="center", fontsize=9.5, color=BLUE, fontweight="bold")
    ax.text(5.00, 2.28, "statistical indirect association: 7.3% (attenuated from 15.1% without BMI adjustment)",
            ha="center", fontsize=8.4, color=GREY, style="italic")

    # MR panel
    bx, by, bw, bh = 10.00, 1.55, 3.10, 2.30
    ax.add_patch(FancyBboxPatch((bx, by), bw, bh, boxstyle="round,pad=0.06,rounding_size=0.12",
                                fc="white", ec=GREY, lw=1.2))
    ax.text(bx + bw/2, by + bh - 0.32, "Mendelian randomization", ha="center",
            fontsize=10, fontweight="bold", color=INK)
    mrows = [(RED, "CRP $\\rightarrow$ MDD: null"),
             (ORANGE, "MDD $\\rightarrow$ CRP: hypothesis-generating"),
             (GREY, "Two-step nutrient path:\nnot supported")]
    for i, (c, s) in enumerate(mrows):
        yy = by + bh - 0.66 - i * 0.44
        ax.plot([bx + 0.18], [yy + (0.10 if i == 2 else 0)], marker="o", ms=4, color=c)
        ax.text(bx + 0.34, yy + (0.10 if i == 2 else 0), s, fontsize=7.6, va="center", color=INK)

    # conclusion pill
    ax.add_patch(FancyBboxPatch((0.45, 0.55), 9.20, 0.95,
                                boxstyle="round,pad=0.05,rounding_size=0.16",
                                fc="#EDF4FB", ec=BLUE, lw=1.5))
    ax.text(5.05, 1.02, "No evidence that CRP mediates the diet\u2013depression association",
            ha="center", va="center", fontsize=11, fontweight="bold", color=BLUE)
    fig.savefig(f"{OUT}/Graphical_Abstract.png")
    plt.close(fig)

if __name__ == "__main__":
    fig1(); print("Figure1 done")
    fig2(); print("Figure2 done")
    fig3(); print("Figure3 done")
    fig4(); print("Figure4 done")
    fig5(); print("Figure5 done")
    dag();  print("FigureS1 done")
    flow(); print("FigureS2 done")
    graphical_abstract(); print("GraphicalAbstract done")
    print("ALL DONE")
