"""DESeq2 (PyDESeq2) on GSE153960 spinal cord cervical, ALS vs non-neurological controls."""
import gzip, json, time
import numpy as np
import pandas as pd

t0 = time.time()
COUNTS = "/tmp/geo/counts153960.txt.gz"
meta = pd.read_csv("/tmp/geo/work/gse153960_meta.csv")

with gzip.open(COUNTS, "rt") as f:
    cols = f.readline().rstrip("\n").split("\t")[1:]

sub = meta[(meta.tissue == "Spinal Cord Cervical") &
           meta.group.isin(["ALS Spectrum MND", "Non-Neurological Control"])].copy()
sub = sub[sub.sample_id.isin(cols)].drop_duplicates("subject")
samples = list(sub.sample_id)
print(f"{len(samples)} samples")

cnt = pd.read_csv(COUNTS, sep="\t", usecols=["EnsemblID"] + samples,
                  dtype={s: np.float32 for s in samples}).set_index("EnsemblID")
print("counts loaded", cnt.shape, f"{time.time()-t0:.1f}s")

keep = (cnt.sum(1) >= 10) & ((cnt > 0).sum(1) >= max(5, int(0.2 * len(samples))))
cnt = cnt[keep]
print("genes after filter", cnt.shape)

X = np.rint(cnt.T.to_numpy(dtype=np.float64)).astype(np.int32)          # samples x genes
meta_df = pd.DataFrame({
    "group": ["ALS" if g == "ALS Spectrum MND" else "Control" for g in sub.group],
    "platform": sub.platform.values,
}, index=samples)
print(meta_df.group.value_counts().to_dict())

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

dds = DeseqDataSet(counts=X, metadata=meta_df, design="~platform + group",
                   refit_cooks=True, n_cpus=1, quiet=True)
dds.deseq2()
print("dds fitted", f"{time.time()-t0:.1f}s")
st = DeseqStats(dds, contrast=["group", "ALS", "Control"], n_cpus=1, quiet=True)
st.summary()
res = st.results_df.copy()
print("stats done", f"{time.time()-t0:.1f}s", res.shape)

genes_filtered = list(cnt.index)
res.index = genes_filtered
res.index.name = "ensembl_id"
pd.Series(genes_filtered).to_csv("/tmp/geo/work/gse153960_genes_filtered.csv", index=False, header=["ensembl_id"])
res.to_csv("/tmp/geo/work/gse153960_deseq_results.csv")
np.save("/tmp/geo/work/gse153960_normed.npy", dds.layers["normed_counts"])
pd.Series(cnt.index).to_csv("/tmp/geo/work/gse153960_genes.csv", index=False, header=["ensembl_id"])
meta_df.to_csv("/tmp/geo/work/gse153960_used_samples.csv")
print(res.sort_values("padj").head(8).to_string())
