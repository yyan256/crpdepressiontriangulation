# -*- coding: utf-8 -*-
"""Regenerate Figure S1 as THREE separate DAGs (panels A/B/C), each representing
a distinct causal assumption for BMI. This addresses Reviewer #1 comment 1:
a single DAG cannot designate BMI as simultaneously confounder/mediator/collider.

Style matches the existing journal figure scripts.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

OUT = r"C:/05_2026秋季学期备课(26-27-1)/workbudy工作空间/9-论文大修/Triangulation_Paper2/figures"

C_DARK, C_GREY, C_DIET, C_CRP, C_DEP, C_BMI = "#1f4e79", "#404040", "#fbe5d6", "#dbe9f6", "#f8d7da", "#eeeeee"
EC_DIET, EC_CRP, EC_DEP, EC_BMI = "#e8b48f", "#7fa8c9", "#d98a90", "#909090"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11,
    "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.05,
})


def draw_panel(ax, title, mode):
    """Draw one DAG panel. mode in {'confounder','mediator','consequence'}."""
    ax.set_xlim(0, 10); ax.set_ylim(0, 6.4); ax.axis("off")

    def node(x, y, w, h, text, fc, ec, fs=10.5):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.08",
                                    fc=fc, ec=ec, lw=1.3))
        ax.text(x + w/2, y + h/2, text, ha="center", va="center",
                fontsize=fs, fontweight="bold")

    def edge(p1, p2, color=C_GREY, lw=1.5, ls="-", rad=0.0):
        ax.add_patch(FancyArrowPatch(p1, p2, arrowstyle="-|>", mutation_scale=13,
                                     color=color, lw=lw, linestyle=ls,
                                     connectionstyle=f"arc3,rad={rad}"))

    # Core nodes (positions shared across panels for comparability)
    node(0.5, 3.9, 2.0, 0.95, "Diet (DII)", C_DIET, EC_DIET)
    node(4.1, 4.05, 1.8, 0.85, "CRP", C_CRP, EC_CRP)
    node(7.7, 3.9, 2.2, 0.95, "Depression\n(PHQ-9 dims.)", C_DEP, EC_DEP)
    node(3.3, 0.7, 3.4, 1.15, "Covariates\nage, sex, race/ethnicity, education, smoking,\nalcohol, physical activity, sleep, income",
         "#f2f2f2", "#a0a0a0", fs=8.6)

    # Diet -> CRP and Diet -> Depression (same in all panels)
    edge((2.5, 4.35), (4.1, 4.5), rad=0.0)          # DII -> CRP
    edge((2.5, 4.05), (7.7, 4.15), rad=0.25)        # DII -> Depression
    # CRP -> Depression
    edge((5.9, 4.45), (7.7, 4.5), rad=0.0)

    if mode == "confounder":
        # BMI is a common cause of Diet, CRP, Depression (confounder)
        node(4.1, 5.55, 1.8, 0.85, "BMI", C_BMI, EC_BMI)
        edge((4.6, 5.55), (4.6, 4.9), rad=0.0)      # BMI -> CRP
        edge((5.9, 6.05), (8.4, 4.85), rad=0.10)    # BMI -> Depression
        edge((4.1, 6.05), (1.6, 4.85), rad=0.10)    # BMI -> Diet
        ax.text(5.1, 1.95, "BMI is a confounder of the\ndiet\u2192CRP and diet\u2192depression\nassociations",
                fontsize=8.8, style="italic", color=C_GREY,
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=C_GREY, lw=0.9))
    elif mode == "mediator":
        # BMI lies on the causal path Diet -> BMI -> CRP / Depression (mediator)
        node(4.1, 5.55, 1.8, 0.85, "BMI", C_BMI, EC_BMI)
        edge((1.7, 4.85), (4.15, 5.7), rad=0.20, color=C_DARK, lw=2.0)  # Diet -> BMI (highlighted)
        edge((4.6, 5.55), (4.6, 4.9), rad=0.0)      # BMI -> CRP
        edge((5.9, 6.05), (8.4, 4.85), rad=0.10)    # BMI -> Depression
        ax.text(5.1, 1.95, "BMI is a mediator of dietary\neffects on CRP and depressive\nsymptoms",
                fontsize=8.8, style="italic", color=C_GREY,
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=C_GREY, lw=0.9))
    elif mode == "consequence":
        # BMI is a consequence of Depression (and a potential collider)
        node(4.1, 5.55, 1.8, 0.85, "BMI", C_BMI, EC_BMI)
        edge((8.6, 4.85), (5.9, 5.85), rad=-0.15)   # Depression -> BMI
        edge((4.6, 5.55), (4.6, 4.9), rad=0.0)      # BMI -> CRP (downstream)
        ax.text(5.1, 1.95, "BMI is a consequence of\ndepressive symptoms (and possibly\na collider on the diet\u2192CRP\u2192depression\npathway)",
                fontsize=8.8, style="italic", color=C_GREY,
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=C_GREY, lw=0.9))

    # Covariates -> nodes (same in all panels)
    edge((4.3, 1.9), (4.9, 4.05), rad=0.0)          # Cov -> CRP
    edge((5.6, 1.9), (8.5, 3.95), rad=0.12)         # Cov -> Depression
    edge((3.7, 1.9), (1.6, 3.85), rad=0.12)         # Cov -> Diet

    ax.set_title(title, fontsize=12, fontweight="bold", pad=8)


fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.6))
draw_panel(axes[0], "A. BMI as confounder", "confounder")
draw_panel(axes[1], "B. BMI as mediator", "mediator")
draw_panel(axes[2], "C. BMI as consequence / collider", "consequence")
fig.suptitle("Figure S1. Alternative causal structures for the role of BMI",
             fontsize=13, fontweight="bold", y=0.99)
fig.tight_layout(rect=[0, 0, 1, 0.95])
fig.savefig(f"{OUT}/FigureS1_three_scenario_DAG.png")
plt.close(fig)
print("done -> FigureS1_three_scenario_DAG.png")
