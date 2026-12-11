"""GEO validation of the five hub genes in GSE112676 (whole blood, ALS vs controls).

Reads the GEO series matrix + GPL6947 annotation, runs a two-group differential
expression comparison, and writes tables and figures into 11_GEO_validation.
"""
import gzip
import numpy as np
import pandas as pd
from scipy import stats, special

MAT = "/tmp/geo/GSE112676_series_matrix.txt.gz"
ANN = "/tmp/geo/GPL6947.annot.gz"
OUT = "/downloads/11_GEO_validation"
HUB = ["AKT1", "NFKB1", "STAT3", "BCL2", "TNF"]

# ---------------- sample metadata ----------------
rows = {}
with gzip.open(MAT, "rt") as f:
    for line in f:
        if line.startswith("!series_matrix_table_begin"):
            break
        if line.startswith("!Sample_"):
            p = line.rstrip("\n").split("\t")
            rows.setdefault(p[0][1:], []).append([x.strip('"') for x in p[1:]])
gsm = rows["Sample_geo_accession"][0]
diag = sex = None
for v in rows["Sample_characteristics_ch1"]:
    if v[0].startswith("diagnosis:"):
        diag = [x.split(":", 1)[1].strip() for x in v]
    if v[0].startswith("Sex:"):
        sex = [x.split(":", 1)[1].strip() for x in v]

# ---------------- expression matrix ----------------
df = pd.read_csv(MAT, sep="\t", skiprows=79, quotechar='"', index_col=0)
cols = list(df.columns)
X = df.to_numpy(dtype=np.float32)
probes = np.asarray(df.index)
del df
meta = pd.DataFrame({"gsm": gsm, "diagnosis": diag, "sex": sex}).set_index("gsm").loc[cols].reset_index()

keep = ~np.isnan(X).all(1)
X = X[keep]
probes = probes[keep]
if np.isnan(X).any():
    X = np.where(np.isnan(X), np.nanmedian(X, axis=0), X)

als = (meta.diagnosis == "ALS").to_numpy()
con = (meta.diagnosis == "CON").to_numpy()
n1, n2 = int(als.sum()), int(con.sum())
print(f"{X.shape[0]} probes x {X.shape[1]} samples; ALS {n1}, CON {n2}")

# ---------------- probe -> gene symbol ----------------
sym = {}
with gzip.open(ANN, "rt") as f:
    for i, line in enumerate(f):
        if i <= 28:
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) > 2:
            sym[p[0]] = p[2]
symbol = np.array([sym.get(p, "") for p in probes], dtype=object)

# ---------------- differential expression ----------------
Xa, Xc = X[:, als].astype(np.float64), X[:, con].astype(np.float64)
m1, m2 = Xa.mean(1), Xc.mean(1)
v1, v2 = Xa.var(1, ddof=1), Xc.var(1, ddof=1)
lfc = m1 - m2

# Welch
se_w = np.sqrt(v1 / n1 + v2 / n2)
t_w = lfc / se_w
df_w = (v1 / n1 + v2 / n2) ** 2 / ((v1 / n1) ** 2 / (n1 - 1) + (v2 / n2) ** 2 / (n2 - 1))
p_w = 2 * stats.t.sf(np.abs(t_w), df_w)

# pooled variance (limma's lmFit model for a two-group design)
df_p = n1 + n2 - 2
s2 = ((n1 - 1) * v1 + (n2 - 1) * v2) / df_p
t_p = lfc / np.sqrt(s2 * (1 / n1 + 1 / n2))
p_p = 2 * stats.t.sf(np.abs(t_p), df_p)


def fit_f_dist(x, df1):
    """limma::fitFDist without covariate: estimate prior df (d0) and s0^2."""
    x = np.maximum(x, 1e-12)
    z = np.log(x)
    e = z - special.digamma(df1 / 2) + np.log(df1 / 2)
    emean = e.mean()
    evar = e.var(ddof=1) - special.polygamma(1, df1 / 2)
    if evar > 0:
        d0 = 2.0
        for _ in range(200):  # trigammaInverse by Newton iteration
            tri = special.polygamma(1, d0 / 2)
            d0 = d0 - (tri - evar) / (0.5 * special.polygamma(2, d0 / 2))
            if d0 <= 0 or not np.isfinite(d0):
                d0 = np.inf
                break
        s20 = np.exp(emean + special.digamma(d0 / 2) - np.log(d0 / 2)) if np.isfinite(d0) else np.exp(emean)
    else:
        d0, s20 = np.inf, np.exp(emean)
    return d0, s20


d0, s20 = fit_f_dist(s2, df_p)
s2_post = (d0 * s20 + df_p * s2) / (d0 + df_p) if np.isfinite(d0) else s20 * np.ones_like(s2)
t_mod = lfc / np.sqrt(s2_post * (1 / n1 + 1 / n2))
df_mod = df_p + (d0 if np.isfinite(d0) else 0)
p_mod = 2 * stats.t.sf(np.abs(t_mod), df_mod)
print(f"eBayes prior: d0={d0:.3f}, s0={np.sqrt(s20):.4f}")


def bh(p):
    p = np.asarray(p, float)
    n = p.size
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1.0)


res = pd.DataFrame({
    "probe": probes, "gene_symbol": symbol,
    "mean_ALS_log2": m1, "mean_CON_log2": m2, "log2FC_ALS_vs_CON": lfc,
    "t_welch": t_w, "p_welch": p_w, "FDR_welch": bh(p_w),
    "t_pooled": t_p, "p_pooled": p_p,
    "t_moderated": t_mod, "p_moderated": p_mod, "FDR_moderated": bh(p_mod),
})
res["direction"] = np.where(res.log2FC_ALS_vs_CON > 0, "up in ALS", "down in ALS")
res["passes_threshold"] = (res.FDR_moderated < 0.05) & (res.log2FC_ALS_vs_CON.abs() >= 1.0)
res = res.sort_values("FDR_moderated")
res.to_csv(f"{OUT}/GSE112676_all_probes_DE.csv", index=False)
print("probes passing |log2FC|>=1 & FDR<0.05:", int(res.passes_threshold.sum()))
print("agreement Welch vs moderated on FDR<0.05 calls:",
      int(((res.FDR_welch < 0.05) == (res.FDR_moderated < 0.05)).sum()), "/", len(res))

# ---------------- hub gene table ----------------
hrows = []
for g in HUB:
    sub = res[res.gene_symbol == g]
    if sub.empty:
        hrows.append({"gene": g, "probes_on_platform": 0})
        continue
    best = sub.sort_values(["p_moderated", "probe"]).iloc[0]
    hrows.append({
        "gene": g, "probes_on_platform": len(sub), "probe_used": best.probe,
        "mean_ALS_log2": best.mean_ALS_log2, "mean_CON_log2": best.mean_CON_log2,
        "log2FC": best.log2FC_ALS_vs_CON, "p_welch": best.p_welch, "FDR_welch": best.FDR_welch,
        "p_moderated": best.p_moderated, "FDR_moderated": best.FDR_moderated,
        "direction": best.direction, "passes_threshold": bool(best.passes_threshold),
        "probe_FDRs_all": ";".join(f"{r.probe}:{r.FDR_moderated:.3g}" for r in sub.itertuples()),
    })
hub = pd.DataFrame(hrows)
hub.to_csv(f"{OUT}/GSE112676_hub_genes_DE.csv", index=False)
print(hub[["gene", "probes_on_platform", "probe_used", "log2FC", "FDR_moderated", "direction", "passes_threshold"]].to_string(index=False))

pd.DataFrame({"gsm": meta.gsm, "diagnosis": meta.diagnosis, "sex": meta.sex}).to_csv(f"{OUT}/GSE112676_samples.csv", index=False)
np.save("/tmp/geo/work/mask_als.npy", als)
np.save("/tmp/geo/work/X_kept.npy", X)
pd.Series(probes).to_csv("/tmp/geo/work/probes_kept.csv", index=False, header=["probe"])
hub.to_pickle("/tmp/geo/work/hub.pkl")
