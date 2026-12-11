"""Combined summary table + positive-control marker check."""
import json
import numpy as np
import pandas as pd

OUT = "/downloads/11_GEO_validation"

b = pd.read_csv(f"{OUT}/GSE112676_hub_genes_DE.csv")
s = pd.read_csv(f"{OUT}/GSE153960_hub_genes_DE.csv")

rows = []
for g in ["AKT1", "NFKB1", "STAT3", "BCL2", "TNF"]:
    rb = b[b.gene == g].iloc[0]
    rs = s[s.gene == g].iloc[0]
    rows.append({
        "gene": g,
        "GSE112676_log2FC": round(float(rb.log2FC), 3),
        "GSE112676_FDR": float(f"{rb.FDR_moderated:.3g}"),
        "GSE112676_direction": rb.direction,
        "GSE112676_passes": bool(rb.passes_threshold),
        "GSE153960_log2FC": round(float(rs.log2FC), 3),
        "GSE153960_FDR": float(f"{rs.padj:.3g}"),
        "GSE153960_direction": rs.direction,
        "GSE153960_passes": bool(rs.passes_threshold),
        "consistent_direction": bool(np.sign(rb.log2FC) == np.sign(rs.log2FC)),
    })
summary = pd.DataFrame(rows)
summary.to_csv(f"{OUT}/GEO_hub_genes_summary.csv", index=False)
print(summary.to_string(index=False))

# positive control panel (authoritative Ensembl IDs from the Ensembl REST lookup)
ids = json.load(open("/tmp/geo/work/marker_ids.json"))
res = pd.read_csv("/tmp/geo/work/gse153960_deseq_results.csv")
res["gid"] = res.ensembl_id.str.split(".").str[0]
keep = ["MNX1", "CHAT", "SLC18A3", "ISL1", "NEFH", "NEFL", "PRPH", "CHIT1", "CHI3L1", "GFAP",
        "CD44", "C3", "SLC1A2", "STMN2", "TARDBP", "SOD1", "AKT1", "NFKB1", "STAT3", "BCL2", "TNF"]
mrows = []
for g in keep:
    gid = ids.get(g)
    if gid is None:
        continue
    r = res[res.gid == gid]
    if r.empty:
        mrows.append({"gene": g, "ensembl_id": gid, "log2FC": None, "padj": None,
                      "baseMean": None, "note": "filtered out of the matrix"})
        continue
    r = r.iloc[0]
    mrows.append({"gene": g, "ensembl_id": gid, "log2FC": round(float(r.log2FoldChange), 3),
                  "padj": float(f"{r.padj:.3g}") if pd.notna(r.padj) else None,
                  "baseMean": round(float(r.baseMean), 1),
                  "note": "known ALS spinal cord marker" if g not in ("AKT1", "NFKB1", "STAT3", "BCL2", "TNF") else "hub gene"})
mk = pd.DataFrame(mrows)
mk.to_csv(f"{OUT}/GSE153960_marker_check.csv", index=False)
print()
print(mk.to_string(index=False))
