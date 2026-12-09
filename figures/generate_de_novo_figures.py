# -*- coding: utf-8 -*-
"""Generate publication-quality de novo figures for PSY-D-26-02386 (v3).

Journal-standard: 600 dpi, panel labels, error bars, colour-blind-safe palette.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np

OUT = r"C:/05_2026秋季学期备课(26-27-1)/workbudy工作空间/9-论文大修/Triangulation_Paper2/figures"

# colour-blind-safe, print-friendly palette
C_DARK   = "#1f4e79"   # deep blue (without BMI)
C_LIGHT  = "#7fa8c9"   # light blue (with BMI)
C_RED    = "#b11218"   # emphasis / null estimates
C_GREY   = "#404040"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.8,
    "savefig.dpi": 600,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.05,
})

def _label(ax, s, x=0.0, y=1.02):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=12, fontweight="bold",
            va="bottom", ha="left")

# =====================================================================
# Figure 2 — BMI mediation attenuation (with 95% CI error bars)
# =====================================================================
def fig2():
    groups = ["Somatic\ndimension", "Cognitive\ndimension"]
    no_bmi  = [15.2, 12.4]
    w_bmi   = [5.5, 5.1]
    ci_lo   = [9.2, 5.3]
    ci_hi   = [21.2, 19.6]
    ci_lo_b = [2.1, 0.8]
    ci_hi_b = [8.9, 9.5]

    x = np.arange(2); w = 0.34
    fig, ax = plt.subplots(figsize=(6.0, 4.8))
    yerr1 = [np.array(no_bmi)-np.array(ci_lo), np.array(ci_hi)-np.array(no_bmi)]
    yerr2 = [np.array(w_bmi)-np.array(ci_lo_b), np.array(ci_hi_b)-np.array(w_bmi)]
    ax.bar(x - w/2, no_bmi, w, yerr=yerr1, capsize=3.5, color=C_DARK,
           label="Without BMI", error_kw=dict(lw=1.0, ecolor=C_GREY))
    ax.bar(x + w/2, w_bmi, w, yerr=yerr2, capsize=3.5, color=C_LIGHT,
           label="With BMI", error_kw=dict(lw=1.0, ecolor=C_GREY))
    for i in range(2):
        ax.text(x[i]-w/2, no_bmi[i]+1.0, f"{no_bmi[i]:.1f}", ha="center",
                va="bottom", fontsize=10.5, fontweight="bold", color=C_DARK)
        ax.text(x[i]+w/2, w_bmi[i]+1.0, f"{w_bmi[i]:.1f}", ha="center",
                va="bottom", fontsize=10.5, fontweight="bold", color=C_DARK)
    ax.set_ylabel("Indirect association proportion (%)")
    ax.set_xticks(x); ax.set_xticklabels(groups)
    ax.set_ylim(0, 22)
    ax.legend(frameon=False, loc="upper right", fontsize=10)
    _label(ax, "A")
    fig.tight_layout()
    fig.savefig(f"{OUT}/Figure2_BMI_mediation_de_novo.png")
    plt.close(fig)

# =====================================================================
# Figure 3 — two-step MR (all null), 3 panels
# =====================================================================
def fig3():
    b  = [-0.0651, -0.0013, 8.36e-5]
    se = [0.0877, 0.0148, 9.71e-4]
    p  = [0.458, 0.931, 0.931]
    lo = [b[i]-1.96*se[i] for i in range(3)]
    hi = [b[i]+1.96*se[i] for i in range(3)]
    titles = ["Step 1: Vit. D \u2192 CRP (\u03b1)",
              "Step 2: CRP \u2192 MDD (\u03b2)",
              "Indirect effect (\u03b1 \u00d7 \u03b2)"]

    fig, axes = plt.subplots(1, 3, figsize=(11.0, 3.4))
    for i, ax in enumerate(axes):
        ax.errorbar(b[i], 0, xerr=[[b[i]-lo[i]], [hi[i]-b[i]]],
                    fmt="o", color=C_RED, capsize=4, markersize=6)
        ax.axvline(0, color="black", linewidth=0.9)
        ax.set_yticks([])
        ax.set_title(titles[i], fontsize=10)
        m = max(abs(lo[i]), abs(hi[i])) * 1.18
        ax.set_xlim(-m, m)
        ax.set_xlabel("Effect estimate", fontsize=9)
        ax.text(0.5, 0.80, f"{b[i]:.2g}", transform=ax.transAxes, ha="center",
                fontsize=12, fontweight="bold", color=C_RED)
        ax.text(0.5, 0.58, f"95% CI [{lo[i]:.2g}, {hi[i]:.2g}]",
                transform=ax.transAxes, ha="center", fontsize=8.5, color=C_GREY)
        ax.text(0.5, 0.38, f"p = {p[i]:.3f}", transform=ax.transAxes,
                ha="center", fontsize=9)
        _label(ax, chr(65+i))
    fig.suptitle("Two-step MR: no evidence for a nutrient \u2192 CRP \u2192 MDD pathway "
                 "(fibre intake: no genome-wide-significant instruments \u2014 not estimable)",
                 fontsize=10.5, y=1.06)
    fig.tight_layout()
    fig.savefig(f"{OUT}/Figure3_two_step_MR_de_novo.png")
    plt.close(fig)

# =====================================================================
# Figure 5 — IL6R drug-target MR forest plot
# =====================================================================
def fig5():
    rows = ["rs4129267", "rs6672627", "IVW (fixed effect)"]
    b  = [-0.0548, -0.0377, -0.0533]
    se = [0.0503, 0.1616, 0.0480]
    p  = [0.275, 0.816, 0.267]
    lo = [b[i]-1.96*se[i] for i in range(3)]
    hi = [b[i]+1.96*se[i] for i in range(3)]

    fig, ax = plt.subplots(figsize=(8.8, 3.8))
    y = np.arange(3)[::-1]
    cols = [C_GREY, C_GREY, C_RED]
    for i in range(3):
        ax.errorbar(b[i], y[i], xerr=[[b[i]-lo[i]], [hi[i]-b[i]]],
                    fmt="o", color=cols[i], capsize=4, markersize=6.5)
    ax.axvline(0, color="black", linewidth=0.9)
    ax.set_yticks(y); ax.set_yticklabels(rows, fontsize=10.5)
    ax.set_xlabel("Effect of genetically proxied IL6R inhibition on MDD (\u03b2, log-odds)")
    for i in range(3):
        ax.text(0.30, y[i], f"{b[i]:.3f}  [{lo[i]:.3f}, {hi[i]:.3f}]  p={p[i]:.3f}",
                va="center", fontsize=9.5, color=C_GREY)
    ax.set_xlim(-0.42, 0.68)
    _label(ax, "B")
    fig.tight_layout()
    fig.savefig(f"{OUT}/Figure5_IL6R_forest_de_novo.png")
    plt.close(fig)

# =====================================================================
# Figure S2 — participant flow diagram
# =====================================================================
def flow():
    fig, ax = plt.subplots(figsize=(8.4, 7.6))
    ax.set_xlim(0, 10.4); ax.set_ylim(0, 11.2)
    ax.axis("off")

    BOX_W, BOX_H = 5.6, 1.25
    BOX_X = 1.7
    CX = BOX_X + BOX_W / 2

    def box(y_bottom, title, n):
        p = FancyBboxPatch((BOX_X, y_bottom), BOX_W, BOX_H,
                           boxstyle="round,pad=0.06,rounding_size=0.06",
                           linewidth=1.2, edgecolor="#333333", facecolor="#f5f7fa")
        ax.add_patch(p)
        ax.text(CX, y_bottom + BOX_H - 0.32, title, ha="center", va="center", fontsize=10.5)
        ax.text(CX, y_bottom + BOX_H/2 - 0.28, f"n = {n:,}", ha="center",
                va="center", fontsize=11.5, fontweight="bold")

    def arrow_between(y_top, y_bottom):
        ax.annotate("", xy=(CX, y_bottom), xytext=(CX, y_top),
                    arrowprops=dict(arrowstyle="-|>", color="#555555", lw=1.2))

    def excl(y_label, text):
        ax.annotate("", xy=(CX + 0.18, y_label), xytext=(CX, y_label),
                    arrowprops=dict(arrowstyle="-", color="#b03a2e", lw=1.0))
        ax.text(CX + 0.35, y_label, text, ha="left", va="center",
                fontsize=8.5, color="#b03a2e")

    y4 = 0.7; y3 = 3.4; y2 = 6.1; y1 = 8.8

    box(y1, "NHANES participants, merged across\n5 hs-CRP cycles", 48213)
    arrow_between(y1, y2 + BOX_H)
    excl((y1 + y2 + BOX_H)/2, "Excluded: age < 18 y\n(n = 19,256)")

    box(y2, "Adults (\u2265 18 y)", 28957)
    arrow_between(y2, y3 + BOX_H)
    excl((y2 + y3 + BOX_H)/2, "Excluded: DII not estimable\n(n = 1,906)")

    box(y3, "Dietary Inflammatory Index\navailable", 27051)
    arrow_between(y3, y4 + BOX_H)
    excl((y3 + y4 + BOX_H)/2, "Excluded: missing hs-CRP,\nPHQ-9, or survey weight\n(n = 3,032)")

    box(y4, "Complete-case analytical sample", 24019)

    fig.tight_layout()
    fig.savefig(f"{OUT}/FigureS2_participant_flow.png")
    plt.close(fig)

if __name__ == "__main__":
    fig2(); print("Figure2 done")
    fig3(); print("Figure3 done")
    fig5(); print("Figure5 done")
    flow(); print("Flow done")
    print("ALL DONE")
