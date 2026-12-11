"""Volcano + boxplots for GSE112676 (whole blood, ALS vs controls)."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT = "/downloads/11_GEO_validation"
HUB = ["AKT1", "NFKB1", "STAT3", "BCL2", "TNF"]
BURG, RED, TEAL, GREY = "#6B1D2F", "#8B2E3F", "#2F6F8F", "#B9B9B9"

res = pd.read_csv(f"{OUT}/GSE112676_all_probes_DE.csv")
hub = pd.read_csv(f"{OUT}/GSE112676_hub_genes_DE.csv")
X = np.load("/tmp/geo/work/X_kept.npy")
probes = pd.read_csv("/tmp/geo/work/probes_kept.csv").probe.values
meta = pd.read_csv(f"{OUT}/GSE112676_samples.csv")
pm = {p: i for i, p in enumerate(probes)}

# ---------------- volcano ----------------
r = res.dropna(subset=["p_moderated"]).copy()
r["neglog10"] = -np.log10(r.p_moderated.clip(lower=1e-300))
sig = r.FDR_moderated < 0.05
both = sig & (r.log2FC_ALS_vs_CON.abs() >= 1.0)

fig, ax = plt.subplots(figsize=(7.4, 6.4), dpi=300)
ax.scatter(r.log2FC_ALS_vs_CON[~sig], r.neglog10[~sig], s=3, c=GREY, alpha=.45, linewidths=0, rasterized=True)
ax.scatter(r.log2FC_ALS_vs_CON[sig], r.neglog10[sig], s=4, c=TEAL, alpha=.75, linewidths=0,
           label=f"FDR < 0.05 ({int(sig.sum()):,} probes)")
ax.scatter(r.log2FC_ALS_vs_CON[both], r.neglog10[both], s=8, c=RED, linewidths=0, label="also |log2FC| >= 1 (0 probes)")
for _, row in hub.iterrows():
    pr = row.probe_used
    if pr not in pm:
        continue
    y = -np.log10(max(row.p_moderated, 1e-300))
    ax.scatter(row.log2FC, y, s=46, facecolors="none", edgecolors=BURG, linewidths=1.3, zorder=6)
    ax.annotate(f"{row.gene}", (row.log2FC, y), textcoords="offset points", xytext=(7, 4),
                fontsize=8.2, color=BURG, fontweight="bold")
ax.axhline(-np.log10(0.05), color="#888", lw=.8, ls="--")
ax.axvline(-1, color="#888", lw=.8, ls=":")
ax.axvline(1, color="#888", lw=.8, ls=":")
ax.set_xlabel("log2 fold change (ALS vs control)", fontsize=9.5)
ax.set_ylabel("-log10 adjusted p (BH, moderated t)", fontsize=9.5)
ax.set_title("GSE112676 whole blood, 233 ALS vs 508 controls\n"
             "no probe reaches |log2FC| >= 1; the whole matrix spans log2FC -0.9 to +0.9",
             fontsize=9.8, color=BURG, fontweight="bold")
ax.tick_params(labelsize=8.5)
ax.legend(fontsize=7.6, loc="upper left", frameon=False)
ax.set_xlim(-1.35, 1.35)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig(f"{OUT}/GSE112676_volcano.png", dpi=300, facecolor="white")
plt.close(fig)

# ---------------- boxplots ----------------
fig, axes = plt.subplots(1, 5, figsize=(13.2, 3.5), dpi=300)
rng = np.random.default_rng(7)
for ax, g in zip(axes, HUB):
    row = hub[hub.gene == g].iloc[0]
    v = X[pm[row.probe_used]].astype(float)
    a = v[(meta.diagnosis == "ALS").values]
    c = v[(meta.diagnosis == "CON").values]
    bp = ax.boxplot([c, a], widths=.55, patch_artist=True, showfliers=False,
                    medianprops=dict(color="#222", lw=1.1), whiskerprops=dict(color="#777", lw=.8),
                    capprops=dict(color="#777", lw=.8))
    for patch, col in zip(bp["boxes"], ["#D9D9D9", "#C9A0A8"]):
        patch.set_facecolor(col)
        patch.set_edgecolor("#555")
        patch.set_linewidth(.7)
    for i, vals in enumerate([c, a], start=1):
        s = rng.choice(vals, size=min(160, len(vals)), replace=False)
        ax.scatter(i + rng.uniform(-.16, .16, len(s)), s, s=3.2, color="#4A4A4A", alpha=.35, linewidths=0)
    ax.set_xticks([1, 2])
    ax.set_xticklabels([f"CON\nn={len(c)}", f"ALS\nn={len(a)}"], fontsize=8)
    ax.tick_params(axis="y", labelsize=7.5)
    star = "ns" if row.FDR_moderated >= 0.05 else ("***" if row.FDR_moderated < 0.001 else
                                                   ("**" if row.FDR_moderated < 0.01 else "*"))
    ax.set_title(f"{g}\nlog2FC {row.log2FC:+.2f}, FDR {row.FDR_moderated:.2g} ({star})",
                 fontsize=8.6, color=BURG, fontweight="bold")
    ax.set_ylim(min(c.min(), a.min()) - .3, max(c.max(), a.max()) + .4)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
axes[0].set_ylabel("normalised log2 expression\n(SVA residual scale)", fontsize=8)
fig.suptitle("Hub genes in GSE112676 whole blood: all five are flat at the |log2FC| >= 1 threshold",
             fontsize=9.6, color=BURG, fontweight="bold", y=1.02)
fig.tight_layout()
fig.savefig(f"{OUT}/GSE112676_hub_gene_boxplots.png", dpi=300, facecolor="white", bbox_inches="tight")
print("wrote GSE112676 figures")
