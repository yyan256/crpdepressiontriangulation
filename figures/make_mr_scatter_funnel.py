#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generate MR scatter + funnel plots and compute I2GX for the de novo MR analyses.

Inputs: instrument CSVs in crpdepressiontriangulation/instruments/
Outputs: figures (600 dpi PNG) + printed I2GX summary.
"""
import os
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INS = os.path.join(BASE, "crpdepressiontriangulation", "instruments")
OUT = os.path.join(BASE, "figures", "mr_scatter_funnel")
os.makedirs(OUT, exist_ok=True)

# IVW (fixed-effect) helper
def ivw(bx, by, sx, sy):
    w = 1.0 / (sy ** 2)
    b = np.sum(w * by / bx) / np.sum(w) if False else None  # placeholder
    # standard IVW of outcome on exposure: b = sum(w * by*bx) / sum(w * bx^2)
    w = 1.0 / (sy ** 2)
    b = np.sum(w * by * bx) / np.sum(w * bx ** 2)
    se = np.sqrt(1.0 / np.sum(w * bx ** 2))
    p = 2 * (1 - __import__("scipy").stats.norm.cdf(abs(b / se))) if False else None
    return b, se

def compute_i2gx(bx, sx):
    """I2GX = (Q - (k-1)) / Q, Q = sum((bx/se)^2)."""
    z = bx / sx
    Q = np.sum(z ** 2)
    k = len(bx)
    i2gx = (Q - (k - 1)) / Q if Q > 0 else 0.0
    return i2gx, Q, k

def plot_pair(name, xlabel, ylabel):
    df = pd.read_csv(os.path.join(INS, f"instruments_{name}.csv"))
    bx = df["beta_exposure"].values.astype(float)
    by = df["beta_outcome"].values.astype(float)
    sx = df["se_exposure"].values.astype(float)
    sy = df["se_outcome"].values.astype(float)

    # IVW slope (regression through origin of outcome on exposure)
    w = 1.0 / (sy ** 2)
    b = np.sum(w * by * bx) / np.sum(w * bx ** 2)
    se = np.sqrt(1.0 / np.sum(w * bx ** 2))

    # --- scatter ---
    fig, ax = plt.subplots(figsize=(5.5, 5.0), dpi=600)
    ax.errorbar(bx, by, xerr=sx, yerr=sy, fmt="o", ms=4, color="#1f4e79",
                ecolor="#9db8d2", elinewidth=0.8, alpha=0.85, zorder=3)
    xr = np.linspace(min(bx), max(bx), 100)
    ax.plot(xr, b * xr, color="#c00000", lw=1.4, zorder=4)
    ax.axhline(0, color="0.5", lw=0.7)
    ax.axvline(0, color="0.5", lw=0.7)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_title(f"{name.replace('_to_', ' \u2192 ')}: IVW slope = {b:.4f}")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"scatter_{name}.png"))
    plt.close(fig)

    # --- funnel ---
    fig, ax = plt.subplots(figsize=(5.5, 5.0), dpi=600)
    ratio = by / bx
    inv_se = 1.0 / sy
    ax.errorbar(ratio, inv_se, xerr=sx / np.abs(bx), fmt="o", ms=4,
                color="#1f4e79", ecolor="#9db8d2", elinewidth=0.8, alpha=0.85, zorder=3)
    ax.axvline(b, color="#c00000", lw=1.4, zorder=4)
    ax.set_xlabel("IV estimate (per variant, Wald ratio)")
    ax.set_ylabel("1 / SE (precision)")
    ax.set_title(f"{name.replace('_to_', ' \u2192 ')}: funnel")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"funnel_{name}.png"))
    plt.close(fig)

    i2gx, Q, k = compute_i2gx(bx, sx)
    return dict(name=name, k=k, ivw_b=b, ivw_se=se, Q=Q, i2gx=i2gx)

rows = []
rows.append(plot_pair("CRP_to_MDD", "SNP effect on CRP (SD units)",
                      "SNP effect on MDD (log-odds)"))
rows.append(plot_pair("MDD_to_CRP", "SNP effect on MDD (log-odds)",
                      "SNP effect on CRP (SD units)"))
rows.append(plot_pair("VitD_to_CRP", "SNP effect on 25(OH)D (SD units)",
                      "SNP effect on CRP (SD units)"))

for r in rows:
    print(f"{r['name']}: k={r['k']}, IVW b={r['ivw_b']:.4f}, se={r['ivw_se']:.4f}, "
          f"Q={r['Q']:.1f}, I2GX={r['i2gx']:.3f}")

# save I2GX summary
pd.DataFrame(rows).to_csv(os.path.join(OUT, "mr_i2gx_summary.csv"), index=False)
print("done ->", OUT)
