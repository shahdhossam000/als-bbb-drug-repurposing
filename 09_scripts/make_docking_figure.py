"""Builds the docking poster figure (pocket view + Vina score bars) from the CB-Dock3 complex.
Run from 06_docking:  python3 ../09_scripts/make_docking_figure.py
Reads complex_4EKL_Trifluoperazine.pdb, writes Fig_docking.png
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

prot, lig = [], []
for line in open("complex_4EKL_Trifluoperazine.pdb"):
    rec = line[:6].strip()
    if rec not in ("ATOM", "HETATM"):
        continue
    try:
        x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
    except ValueError:
        continue
    name = line[12:16].strip()
    el = (line[76:78].strip() or "".join(ch for ch in name if ch.isalpha())[:1]).upper()
    if rec == "ATOM":
        prot.append((name, line[17:20].strip(), int(line[22:26]), x, y, z, el))
    else:
        lig.append((name, "UNL", 1, x, y, z, el))

L = np.array([[l[3], l[4], l[5]] for l in lig])
el = [l[6] for l in lig]
c = L.mean(0)
col = {"C": "#3d3d3d", "N": "#2f4fd0", "O": "#d62728", "S": "#e0a800", "F": "#2fa84f", "CL": "#2fa84f"}
LAB = {156: "L156", 160: "T160", 161: "F161", 162: "G162", 179: "K179",
       227: "M227", 228: "E228", 229: "Y229", 274: "D274", 438: "F438", 439: "D439"}
SIDE = {156, 159, 160, 161, 162, 177, 179, 227, 228, 229, 274, 438, 439, 441}

def sticks(ax, atoms, color, lw, alpha):
    A = np.array([[a[3], a[4], a[5]] for a in atoms])
    for i in range(len(A)):
        for j in range(i + 1, len(A)):
            if np.linalg.norm(A[i] - A[j]) < 1.75:
                ax.plot(*zip(A[i], A[j]), color=color, lw=lw, alpha=alpha, zorder=3, solid_capstyle="round")

fig = plt.figure(figsize=(13.6, 6.6), dpi=300)
fig.patch.set_facecolor("white")
ax = fig.add_subplot(1, 2, 1, projection="3d")
zoom = 9.2
sticks(ax, [a for a in prot if np.linalg.norm(np.array([a[3], a[4], a[5]]) - c) < 13.5], "#ccd6e3", 1.0, 0.7)
sel = [a for a in prot if a[2] in SIDE and np.linalg.norm(np.array([a[3], a[4], a[5]]) - c) < 11.5]
sticks(ax, sel, "#6f7f93", 2.0, 1.0)
ax.scatter([a[3] for a in sel], [a[4] for a in sel], [a[5] for a in sel], s=12, color="#6f7f93", depthshade=False, zorder=4)
sticks(ax, lig, "#111111", 3.8, 1.0)
for i in range(len(L)):
    ax.scatter(*L[i], s=230, color=col.get(el[i], "#888"), edgecolor="#111", linewidth=0.7, zorder=7, depthshade=False)
seen = {}
for a in prot:
    if a[2] in LAB:
        d = np.linalg.norm(np.array([a[3], a[4], a[5]]) - c)
        if a[2] not in seen or d < seen[a[2]][3]:
            seen[a[2]] = (a[3], a[4], a[5], d)
for ri, (x, y, z, d) in seen.items():
    v = np.array([x, y, z]) - c
    u = v / np.linalg.norm(v)
    p = np.array([x, y, z]) + u * 2.9
    ax.plot([x, p[0]], [y, p[1]], [z, p[2]], color="#9aa6b6", lw=0.6, zorder=8)
    ax.text(p[0], p[1], p[2], LAB[ri], fontsize=8.6, color="#6B1D2F", fontweight="bold", ha="center", va="center", zorder=11)
ax.set_xlim(c[0] - zoom, c[0] + zoom); ax.set_ylim(c[1] - zoom, c[1] + zoom); ax.set_zlim(c[2] - zoom, c[2] + zoom)
ax.view_init(elev=10, azim=22)
ax.set_axis_off()
ax.set_title("Trifluoperazine docked into the AKT1 ATP site\nbest pose, Vina -9.2 kcal/mol",
             fontsize=11.5, fontweight="bold", color="#6B1D2F", pad=-10)

ax2 = fig.add_subplot(1, 2, 2)
data = [("Trifluoperazine", 9.2), ("Celecoxib", 8.6), ("Lenalidomide", 7.7),
        ("Rasagiline", 6.8), ("Valproic acid", 5.0), ("Disulfiram", 4.6)]
names = [d[0] for d in data][::-1]; vals = [d[1] for d in data][::-1]
bars = ax2.barh(names, vals, color=["#c9a0a8" if v < 7 else "#8B2E3F" for v in vals],
                edgecolor="#3a3a3a", linewidth=0.5, height=0.6)
for b, v in zip(bars, vals):
    ax2.text(v + 0.15, b.get_y() + b.get_height() / 2, f"-{v:.1f}", va="center", fontsize=10, color="#222", fontweight="bold")
ax2.set_xlabel("Predicted binding affinity |Vina score| (kcal/mol)", fontsize=9.5)
ax2.set_xlim(0, 11); ax2.tick_params(labelsize=10)
ax2.set_title("Blind docking of the seven BBB-positive drugs\nagainst human AKT1 (PDB 4EKL)",
              fontsize=11.5, fontweight="bold", color="#6B1D2F")
for sp in ["top", "right"]:
    ax2.spines[sp].set_visible(False)
ax2.grid(axis="x", ls=":", color="#bbb", alpha=0.7); ax2.set_axisbelow(True)
ax2.text(0.98, 0.02, "Bortezomib: no score (boronic acid failed preparation)",
         transform=ax2.transAxes, ha="right", fontsize=7.6, color="#666", style="italic")
fig.text(0.5, 0.012, "AutoDock Vina 1.2 via CB-Dock3; protein heteroatoms removed; ligand 3D conformers from PubChem.",
         ha="center", fontsize=7.2, color="#666")
plt.tight_layout(rect=[0, 0.03, 1, 1])
plt.savefig("Fig_docking.png", dpi=300, facecolor="white", bbox_inches="tight")
print("wrote Fig_docking.png")
