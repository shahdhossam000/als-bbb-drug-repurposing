"""Redraws the ALS x neuroinflammation Venn diagram from the two 500-gene lists.
Run from the project root:  python3 09_scripts/make_venn_figure.py
Writes 02_venn_intersection/Venn_ALS_neuroinflammation.png
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

als = set(x.strip() for x in open("01_gene_lists/ALS_genes.txt") if x.strip())
neu = set(x.strip() for x in open("01_gene_lists/Neuroinflammation_genes.txt") if x.strip())
a, n, c = len(als - neu), len(neu - als), len(als & neu)
u = a + n + c

fig, ax = plt.subplots(figsize=(6.4, 5.2), dpi=300)
ax.add_patch(Circle((0.42, 0), 0.42, facecolor="#8f8fe8", alpha=0.85, edgecolor="#333", lw=1.4))
ax.add_patch(Circle((0.98, 0), 0.42, facecolor="#f5f27a", alpha=0.85, edgecolor="#333", lw=1.4))
for x, v in ((0.26, a), (0.70, c), (1.14, n)):
    ax.text(x, 0.0, f"{v}\n({v / u * 100:.1f}%)", ha="center", va="center", fontsize=15, fontweight="bold")
ax.text(0.20, 0.50, "ALS", ha="center", fontsize=15, fontweight="bold", color="#3b3bb0")
ax.text(1.20, 0.50, "Neuroinflammation", ha="center", fontsize=15, fontweight="bold", color="#8a7f00")
ax.set_title("Shared genes between ALS and neuroinflammation\n"
             "(top 500 by relevance score from GeneCards, intersected in Venny 2.1)",
             fontsize=10.5, color="#333", pad=14)
ax.set_xlim(-0.1, 1.5); ax.set_ylim(-0.62, 0.62)
ax.set_aspect("equal"); ax.axis("off")
plt.tight_layout()
plt.savefig("02_venn_intersection/Venn_ALS_neuroinflammation.png", dpi=300, facecolor="white", bbox_inches="tight")
print(f"ALS-only {a}, shared {c}, neuro-only {n}, union {u}")
