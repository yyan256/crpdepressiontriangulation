# -*- coding: utf-8 -*-
"""Regenerate Figure 1 (framework) and Figure 4 (multi-marker) with de novo values,
and render Figure S1 (DAG) as a 600-dpi PNG. Style matches generate_de_novo_figures.py."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np

OUT = r"C:/05_2026秋季学期备课(26-27-1)/workbudy工作空间/9-论文大修/Triangulation_Paper2/figures"

C_DARK, C_LIGHT, C_RED, C_GREY = "#1f4e79", "#7fa8c9", "#b11218", "#404040"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.8,
    "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.05,
})

# ---------------------------------------------------------------- Figure 1
def fig1():
    fig, ax = plt.subplots(figsize=(9.6, 7.0))
    ax.set_xlim(0, 10); ax.set_ylim(-1.05, 7.4); ax.axis("off")

    def box(x, y, w, h, text, fc, ec, fs=10.5, tc="black"):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.08",
                                    fc=fc, ec=ec, lw=1.2))
        ax.text(x + w/2, y + h/2, text, ha="center", va="center",
                fontsize=fs, color=tc, fontweight="bold")

    def arrow(p1, p2, color, lw=1.8, ls="-", rad=0.0):
        ax.add_patch(FancyArrowPatch(p1, p2, arrowstyle="-|>", mutation_scale=14,
                                     color=color, lw=lw, linestyle=ls,
                                     connectionstyle=f"arc3,rad={rad}"))

    box(0.3, 4.9, 2.3, 1.0, "Pro-inflammatory\ndiet (DII$\\uparrow$)", "#fbe5d6", "#e8b48f")
    box(4.0, 4.9, 2.4, 1.0, "Systemic\ninflammation (CRP$\\uparrow$)", "#dbe9f6", "#7fa8c9")
    box(7.5, 5.6, 2.2, 0.95, "Somatic\ndepression", "#f8d7da", "#d98a90")
    box(7.5, 3.9, 2.2, 0.95, "Cognitive\ndepression", "#eeeeee", "#b0b0b0")
    box(2.6, 2.0, 1.7, 0.85, "BMI", "#eeeeee", "#909090")
    box(3.9, 0.35, 2.9, 0.78, "Reverse causation (MDD$\\rightarrow$CRP)", "#e2efda", "#7fa87f", fs=9.5)
    box(7.2, 1.15, 2.6, 1.55, "Two-step MR:\nnutrient$\\rightarrow$CRP$\\rightarrow$MDD\nnot supported\n(fibre not estimable;\nVitD $\\alpha$ p = 0.46)",
        "white", C_GREY, fs=8.4, tc=C_GREY)

    # observational paths (with BMI: a = 0.072, b = 0.057 / 0.053)
    arrow((2.6, 5.4), (4.0, 5.4), C_DARK)
    ax.text(3.3, 5.55, "a = 0.072***", ha="center", fontsize=9.5, color=C_DARK)
    arrow((6.4, 5.6), (7.5, 6.05), C_DARK)
    ax.text(6.9, 6.18, "b = 0.057***", ha="center", fontsize=9.5, color=C_DARK)
    arrow((6.4, 5.1), (7.5, 4.4), C_DARK)
    ax.text(6.9, 4.72, "b = 0.053***", ha="center", fontsize=9.5, color=C_DARK)
    arrow((2.6, 5.05), (7.5, 5.8), C_RED, lw=1.3, ls=(0, (5, 3)), rad=-0.22)
    ax.text(4.9, 4.35, "c$'$ (direct path)", ha="center", fontsize=9.5, color=C_RED)

    # BMI arrows
    arrow((3.6, 2.85), (4.7, 4.85), C_GREY, lw=1.3, ls=(0, (4, 3)))
    arrow((4.3, 2.7), (7.5, 4.15), C_GREY, lw=1.3, ls=(0, (4, 3)), rad=-0.18)
    ax.text(3.45, 1.55, "BMI may act as confounder,\nmediator, or collider",
            fontsize=8.6, color=C_GREY, style="italic", ha="center")
    # reverse causation
    arrow((5.35, 1.17), (5.0, 4.85), "#7fa87f", lw=1.5, ls=(0, (5, 3)), rad=0.22)

    # MR result annotations
    ax.text(1.7, 6.95, "MR: CRP$\\rightarrow$MDD null (p = 0.93)", fontsize=10,
            color=C_RED, fontweight="bold", ha="center",
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=C_RED, lw=1.1))
    ax.text(1.2, 2.9, "MR: MDD$\\rightarrow$CRP\nsuggestive (p = 0.038)", fontsize=9,
            color="#4a7c3f", fontweight="bold", ha="center",
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#7fa87f", lw=1.1))

    # observational indirect-association values
    ax.text(8.6, 6.72, "indirect: 5.5%\n(15.2% without BMI)", fontsize=8.8,
            color=C_DARK, ha="center")
    ax.text(8.6, 3.5, "indirect: 5.1%\n(12.4% without BMI)", fontsize=8.8,
            color=C_DARK, ha="center")

    handles = [
        plt.Line2D([], [], color=C_DARK, lw=2, label="Observational path (estimated)"),
        plt.Line2D([], [], color=C_RED, lw=1.4, ls="--", label="Direct path"),
        plt.Line2D([], [], color=C_GREY, lw=1.3, ls="--", label="BMI (multiple possible roles)"),
        plt.Line2D([], [], color="#7fa87f", lw=1.5, ls="--", label="MR reverse (suggestive)"),
    ]
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.0, -0.02),
              fontsize=8.4, frameon=False, ncol=2)
    ax.set_title("Figure 1. Triangulation framework: DII $\\rightarrow$ CRP $\\rightarrow$ depression pathway",
                 fontsize=12.5, fontweight="bold", pad=14)
    fig.savefig(f"{OUT}/Figure1_triangulation_de_novo.png")
    plt.close(fig)

# ---------------------------------------------------------------- Figure 4
def fig4():
    markers = ["hs-CRP", "WBC", "NLR"]
    no_bmi  = [15.2, 8.4, 4.1]
    w_bmi   = [5.5, 3.7, 1.9]
    ci1 = [(9.1, 21.2), (4.2, 14.1), (1.8, 8.2)]
    ci2 = [(2.1, 8.9), (1.1, 8.9), (0.3, 5.7)]

    x = np.arange(3); w = 0.34
    fig, ax = plt.subplots(figsize=(6.6, 4.8))
    yerr1 = [np.array(no_bmi) - np.array([c[0] for c in ci1]),
             np.array([c[1] for c in ci1]) - np.array(no_bmi)]
    yerr2 = [np.array(w_bmi) - np.array([c[0] for c in ci2]),
             np.array([c[1] for c in ci2]) - np.array(w_bmi)]
    ax.bar(x - w/2, no_bmi, w, yerr=yerr1, capsize=3.5, color=C_DARK,
           label="Without BMI", error_kw=dict(lw=1.0, ecolor=C_GREY))
    ax.bar(x + w/2, w_bmi, w, yerr=yerr2, capsize=3.5, color=C_LIGHT,
           label="With BMI", error_kw=dict(lw=1.0, ecolor=C_GREY))
    for i in range(3):
        ax.text(x[i]-w/2, no_bmi[i]+0.45, f"{no_bmi[i]:.1f}", ha="center",
                fontsize=10, fontweight="bold", color=C_DARK)
        ax.text(x[i]+w/2, w_bmi[i]+0.45, f"{w_bmi[i]:.1f}", ha="center",
                fontsize=10, fontweight="bold", color=C_DARK)
    for i, txt in enumerate(["MR: null (de novo)", "MR: null (cited)", "MR: null (cited)"]):
        ax.text(x[i], 21.3, txt, ha="center", fontsize=8.6, color=C_RED,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=C_RED, lw=0.9))
    ax.set_xticks(x); ax.set_xticklabels(markers)
    ax.set_ylabel("Proportion of the total association (%)")
    ax.set_ylim(0, 23.5)
    ax.legend(frameon=False, fontsize=9.5)
    ax.set_title("Figure 4. Multi-inflammatory marker comparison\n(DII $\\rightarrow$ somatic dimension; MR null for all three markers)",
                 fontsize=11.5, fontweight="bold")
    fig.savefig(f"{OUT}/Figure4_multi_marker_de_novo.png")
    plt.close(fig)

# ---------------------------------------------------------------- Figure S1 (DAG)
def dag():
    fig, ax = plt.subplots(figsize=(8.6, 5.4))
    ax.set_xlim(0, 10); ax.set_ylim(0, 6.4); ax.axis("off")

    def node(x, y, w, h, text, fc, ec):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.08",
                                    fc=fc, ec=ec, lw=1.3))
        ax.text(x + w/2, y + h/2, text, ha="center", va="center",
                fontsize=10.5, fontweight="bold")

    def edge(p1, p2, color=C_GREY, lw=1.5, ls="-", rad=0.0):
        ax.add_patch(FancyArrowPatch(p1, p2, arrowstyle="-|>", mutation_scale=13,
                                     color=color, lw=lw, linestyle=ls,
                                     connectionstyle=f"arc3,rad={rad}"))

    node(0.5, 3.6, 2.0, 0.95, "Diet (DII)", "#fbe5d6", "#e8b48f")
    node(4.1, 5.0, 1.8, 0.85, "BMI", "#eeeeee", "#909090")
    node(4.1, 3.55, 1.8, 0.85, "CRP", "#dbe9f6", "#7fa8c9")
    node(7.7, 3.42, 2.2, 0.95, "Depression\n(PHQ-9 dimensions)", "#f8d7da", "#d98a90")
    node(3.3, 0.9, 3.4, 1.0, "Covariate set\nage, sex, race/ethnicity, education,\nsmoking, alcohol, physical activity,\nsleep, income", "#f2f2f2", "#a0a0a0", )

    edge((2.5, 4.35), (4.1, 5.25), rad=-0.15)          # DII -> BMI
    edge((2.5, 4.05), (4.1, 4.0))                       # DII -> CRP
    edge((2.5, 3.75), (7.7, 3.6), rad=0.3)          # DII -> Depression
    edge((5.0, 4.95), (5.0, 4.42))                      # BMI -> CRP
    edge((5.9, 5.25), (8.7, 4.42), rad=0.18)           # BMI -> Depression
    edge((5.9, 3.97), (7.9, 3.97))                      # CRP -> Depression
    edge((4.3, 1.9), (4.8, 3.5), rad=0.0)              # Cov -> CRP
    edge((5.6, 1.9), (8.4, 3.5), rad=0.12)             # Cov -> Depression
    edge((3.7, 1.9), (1.6, 3.55), rad=0.12)            # Cov -> DII

    ax.text(7.55, 1.85, "BMI may be a confounder,\nmediator, or collider of the\ndiet$\\rightarrow$CRP$\\rightarrow$depression pathway",
            fontsize=8.6, style="italic", color=C_GREY,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=C_GREY, lw=0.9))
    ax.set_title("Figure S1. Directed acyclic graph (DAG) of the hypothesised relationships",
                 fontsize=12, fontweight="bold")
    fig.savefig(f"{OUT}/DAG_FigureS1.png")
    plt.close(fig)

fig1(); fig4(); dag()
print("done")
