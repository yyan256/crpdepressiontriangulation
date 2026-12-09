#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Compose Figure S3: 2x3 panels (A-C scatter, D-F funnel) at 600 dpi."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(BASE, "figures", "mr_scatter_funnel")
OUT = os.path.join(BASE, "Resubmission_PSY-D-26-02386", "Figures", "FigureS3_MR_scatter_funnel.png")

names = ["CRP_to_MDD", "MDD_to_CRP", "VitD_to_CRP"]
labels_top = ["A", "B", "C"]
labels_bot = ["D", "E", "F"]

fig, axes = plt.subplots(2, 3, figsize=(13.5, 8.6), dpi=600)
for j, n in enumerate(names):
    ax = axes[0][j]
    img = mpimg.imread(os.path.join(SRC, f"scatter_{n}.png"))
    ax.imshow(img)
    ax.axis("off")
    ax.set_title(f"Panel {labels_top[j]}", loc="left", fontsize=11, fontweight="bold")
    ax2 = axes[1][j]
    img2 = mpimg.imread(os.path.join(SRC, f"funnel_{n}.png"))
    ax2.imshow(img2)
    ax2.axis("off")
    ax2.set_title(f"Panel {labels_bot[j]}", loc="left", fontsize=11, fontweight="bold")

fig.suptitle("Figure S3. MR scatter (A-C) and funnel (D-F) plots: CRP\u2192MDD, MDD\u2192CRP, 25(OH)D\u2192CRP",
             fontsize=13, y=0.995)
fig.tight_layout(rect=[0, 0, 1, 0.97])
fig.savefig(OUT, dpi=600, bbox_inches="tight")
print("saved:", OUT)
