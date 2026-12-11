"""Tables + figures for GSE153960 (spinal cord cervical, ALS vs non-neurological controls)."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = "/downloads/11_GEO_validation"
BURG, RED, TEAL, GREY = "#6B1D2F", "#8B2E3F", "#2F6F8F", "#B9B9B9"
HUB = {"AKT1": "ENSG00000142208", "NFKB1": "ENSG00000109320", "STAT3": "ENSG00000168610",
       "BCL2": "ENSG00000171791", "TNF": "ENSG00000232810"}   # Ensembl IDs verified by REST lookup

res = pd.read_csv("/tmp/geo/work/gse153960_deseq_results.csv")
res["gid"] = res.ensembl_id.str.split(".").str[0]
h = pd.read_csv("/tmp/geo/hgnc.tsv", sep="\t", low_memory=False, usecols=["symbol", "ensembl_gene_id"])
e2s = dict(zip(h.ensembl_gene_id.dropna(), h.symbol.dropna()))
res["gene_symbol"] = res.gid.map(e2s)

meta = pd.read_csv("/tmp/geo/work/gse153960_used_samples.csv", index_col=0)
genes = pd.read_csv("/tmp/geo/work/gse153960_genes_filtered.csv").ensembl_id.tolist()
normed = np.load("/tmp/geo/work/gse153960_normed.npy")   # samples x genes
print("results", res.shape, "normed", normed.shape)

# ---------------- hub gene table ----------------
hrows = []
for g, gid in HUB.items():
    row = res[res.gid == gid]
    if row.empty:
        hrows.append({"gene": g, "ensembl_id": gid, "in_matrix": False})
        continue
    r = row.iloc[0]
    hrows.append({
        "gene": g, "ensembl_id": gid, "in_matrix": True, "baseMean": r.baseMean,
        "log2FC": r.log2FoldChange, "lfcSE": r.lfcSE, "pvalue": r.pvalue, "padj": r.padj,
        "direction": "up in ALS" if r.log2FoldChange > 0 else "down in ALS",
        "passes_threshold": bool((r.padj < 0.05) and (abs(r.log2FoldChange) >= 1.0)),
    })
hub = pd.DataFrame(hrows)
hub.to_csv(f"{OUT}/GSE153960_hub_genes_DE.csv", index=False)
print(hub.to_string(index=False))

sig = res.padj < 0.05
print("\npadj<0.05:", int(sig.sum()), "of", len(res))
print("padj<0.05 & |log2FC|>=1:", int((sig & (res.log2FoldChange.abs() >= 1)).sum()))

res[["ensembl_id", "gene_symbol", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]] \
    .sort_values("padj").to_csv(f"{OUT}/GSE153960_all_genes_DE.csv", index=False)

samp = meta.reset_index().rename(columns={"index": "sample_id"})
samp["tissue"] = "Spinal Cord Cervical"
samp.to_csv(f"{OUT}/GSE153960_samples.csv", index=False)

# ---------------- volcano ----------------
r = res.dropna(subset=["padj"]).copy()
r["neglog10"] = -np.log10(r.padj.clip(lower=1e-300))
s = r.padj < 0.05
b = s & (r.log2FoldChange.abs() >= 1)
fig, ax = plt.subplots(figsize=(7.4, 6.4), dpi=300)
ax.scatter(r.log2FoldChange[~s], r.neglog10[~s], s=3, c=GREY, alpha=.45, linewidths=0, rasterized=True)
ax.scatter(r.log2FoldChange[s], r.neglog10[s], s=4, c=TEAL, alpha=.7, linewidths=0,
           label=f"FDR < 0.05 ({int(s.sum()):,} genes)")
ax.scatter(r.log2FoldChange[b], r.neglog10[b], s=6, c=RED, alpha=.85, linewidths=0,
           label=f"FDR < 0.05 and |log2FC| >= 1 ({int(b.sum()):,} genes)")
for _, row in hub.iterrows():
    if not row.get("in_matrix", False) or pd.isna(row.padj):
        continue
    y = -np.log10(max(row.padj, 1e-300))
    ax.scatter(row.log2FC, y, s=55, facecolors="none", edgecolors=BURG, linewidths=1.5, zorder=6)
    ax.annotate(row.gene, (row.log2FC, y), textcoords="offset points", xytext=(9, 2),
                fontsize=8.6, color=BURG, fontweight="bold")
ax.axhline(-np.log10(0.05), color="#888", lw=.8, ls="--")
ax.axvline(-1, color="#888", lw=.8, ls=":")
ax.axvline(1, color="#888", lw=.8, ls=":")
ax.set_xlabel("log2 fold change (ALS vs control, DESeq2)", fontsize=9.5)
ax.set_ylabel("-log10 adjusted p (BH)", fontsize=9.5)
ax.set_title("GSE153960 spinal cord, cervical segment\n155 ALS vs 41 non-neurological controls",
             fontsize=10, color=BURG, fontweight="bold")
ax.tick_params(labelsize=8.5)
ax.legend(fontsize=7.6, loc="upper left", frameon=False)
ax.set_xlim(-4, 4)
for sp in ("top", "right"):
    ax.spines[sp].set_visible(False)
fig.tight_layout()
fig.savefig(f"{OUT}/GSE153960_volcano.png", dpi=300, facecolor="white")
plt.close(fig)

# ---------------- boxplots ----------------
gidx = {g.split(".")[0]: i for i, g in enumerate(genes)}
fig, axes = plt.subplots(1, 5, figsize=(13.2, 3.5), dpi=300)
rng = np.random.default_rng(11)
for ax, (g, gid) in zip(axes, HUB.items()):
    row = hub[hub.gene == g].iloc[0]
    v = np.log2(normed[:, gidx[gid]] + 1)
    a = v[(meta.group == "ALS").values]
    c = v[(meta.group == "Control").values]
    bp = ax.boxplot([c, a], widths=.55, patch_artist=True, showfliers=False,
                    medianprops=dict(color="#222", lw=1.1), whiskerprops=dict(color="#777", lw=.8),
                    capprops=dict(color="#777", lw=.8))
    for patch, col in zip(bp["boxes"], ["#D9D9D9", "#C9A0A8"]):
        patch.set_facecolor(col); patch.set_edgecolor("#555"); patch.set_linewidth(.7)
    for i, vals in enumerate([c, a], start=1):
        smp = rng.choice(vals, size=min(120, len(vals)), replace=False)
        ax.scatter(i + rng.uniform(-.16, .16, len(smp)), smp, s=3.4, color="#4A4A4A", alpha=.4, linewidths=0)
    ax.set_xticks([1, 2])
    ax.set_xticklabels([f"CON\nn={len(c)}", f"ALS\nn={len(a)}"], fontsize=8)
    ax.tick_params(axis="y", labelsize=7.5)
    padj = row.padj
    star = "ns" if (pd.isna(padj) or padj >= 0.05) else ("***" if padj < 0.001 else ("**" if padj < 0.01 else "*"))
    ax.set_title(f"{g}\nlog2FC {row.log2FC:+.2f}, FDR {padj:.2g} ({star})", fontsize=8.6,
                 color=BURG, fontweight="bold")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
axes[0].set_ylabel("log2 normalised counts", fontsize=8)
fig.suptitle("Hub genes in GSE153960 spinal cord: small shifts at most, none at the |log2FC| >= 1 threshold",
             fontsize=9.6, color=BURG, fontweight="bold", y=1.02)
fig.tight_layout()
fig.savefig(f"{OUT}/GSE153960_hub_gene_boxplots.png", dpi=300, facecolor="white", bbox_inches="tight")
print("wrote GSE153960 tables and figures")
