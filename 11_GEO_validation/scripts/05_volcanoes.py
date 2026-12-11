"""Volcano plots with numbered hub-gene callouts and a matching value box."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = "/downloads/11_GEO_validation"
BURG, RED, TEAL, GREY = "#6B1D2F", "#8B2E3F", "#2F6F8F", "#B9B9B9"


def volcano(res, hub, out, title, xlab, xlim, ylim, note, legend_labels, box_xy, legend_loc="upper left"):
    r = res.dropna(subset=["p"]).copy()
    r["nlp"] = -np.log10(r.p.clip(lower=1e-300))
    s = r.p < 0.05
    b = s & (r.lfc.abs() >= 1.0)
    fig, ax = plt.subplots(figsize=(7.4, 6.2), dpi=300)
    ax.scatter(r.lfc[~s], r.nlp[~s], s=3, c=GREY, alpha=.45, linewidths=0, rasterized=True)
    ax.scatter(r.lfc[s], r.nlp[s], s=4, c=TEAL, alpha=.7, linewidths=0, label=legend_labels[0])
    ax.scatter(r.lfc[b], r.nlp[b], s=7, c=RED, alpha=.9, linewidths=0, label=legend_labels[1])

    lines = []
    for i, (_, row) in enumerate(hub.iterrows(), start=1):
        y = -np.log10(max(row.p, 1e-300))
        ax.scatter(row.lfc, y, s=70, facecolors="none", edgecolors=BURG, linewidths=1.6, zorder=6)
        ax.annotate(str(i), (row.lfc, y), textcoords="offset points", xytext=(7, 3),
                    fontsize=8.5, color=BURG, fontweight="bold", zorder=8)
        padj = row.p
        star = "ns" if padj >= 0.05 else ("***" if padj < 1e-3 else ("**" if padj < 1e-2 else "*"))
        lines.append(f"{i}  {row.gene:<6s} log2FC {row.lfc:+.2f}   FDR {padj:.2g} {star}")
    ax.text(box_xy[0], box_xy[1], "\n".join(lines), transform=ax.transAxes, fontsize=7.2,
            family="monospace", va="top", ha="left", color="#333",
            bbox=dict(boxstyle="round,pad=0.45", facecolor="white", edgecolor="#CBB", alpha=.92))

    ax.axhline(-np.log10(0.05), color="#888", lw=.8, ls="--")
    ax.axvline(-1, color="#888", lw=.8, ls=":")
    ax.axvline(1, color="#888", lw=.8, ls=":")
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_xlabel(xlab, fontsize=9.5)
    ax.set_ylabel("-log10 adjusted p", fontsize=9.5)
    ax.set_title(title, fontsize=10, color=BURG, fontweight="bold")
    ax.tick_params(labelsize=8.5)
    ax.legend(fontsize=7.4, loc=legend_loc, frameon=False)
    if note:
        ax.text(0.99, 0.02, note, transform=ax.transAxes, ha="right", va="bottom",
                fontsize=6.8, color="#666")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    print("wrote", out)


# GSE112676 (blood)
res = pd.read_csv(f"{OUT}/GSE112676_all_probes_DE.csv").rename(
    columns={"log2FC_ALS_vs_CON": "lfc", "FDR_moderated": "p"})
hub = pd.read_csv(f"{OUT}/GSE112676_hub_genes_DE.csv").rename(columns={"log2FC": "lfc", "FDR_moderated": "p"})
volcano(res, hub, f"{OUT}/GSE112676_volcano.png",
        "GSE112676 whole blood: 233 ALS vs 508 controls\nnothing reaches |log2FC| >= 1; the whole matrix spans -0.90 to +0.90",
        "log2 fold change (ALS vs control)", (-1.35, 1.35), (0, 16),
        "y axis clipped at 16; the strongest probe reaches 50",
        (f"FDR < 0.05 ({int((res.p.dropna()<0.05).sum()):,} probes)", "FDR < 0.05 and |log2FC| >= 1 (0 probes)"),
        (0.60, 0.80), legend_loc="lower left")

# GSE153960 (spinal cord)
res2 = pd.read_csv(f"{OUT}/GSE153960_all_genes_DE.csv").rename(columns={"log2FoldChange": "lfc", "padj": "p"})
hub2 = pd.read_csv(f"{OUT}/GSE153960_hub_genes_DE.csv").rename(columns={"log2FC": "lfc", "padj": "p"})
volcano(res2, hub2, f"{OUT}/GSE153960_volcano.png",
        "GSE153960 spinal cord, cervical segment\n155 ALS vs 41 non-neurological controls (DESeq2)",
        "log2 fold change (ALS vs control)", (-4, 4), (0, 15),
        None,
        (f"FDR < 0.05 ({int((res2.p.dropna()<0.05).sum()):,} genes)",
         f"FDR < 0.05 and |log2FC| >= 1 ({int(((res2.p<0.05)&(res2.lfc.abs()>=1)).sum()):,} genes)"),
        (0.52, 0.80))
