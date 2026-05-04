import scanpy as sc
import numpy as np
from scipy import sparse

adata = sc.read_h5ad("./data/GSE176031_filtered.h5ad")

# Drop empty cells before QC (avoids divide-by-zero in calculate_qc_metrics)
if sparse.issparse(adata.X):
    total_counts = np.asarray(adata.X.sum(axis=1)).ravel()
else:
    total_counts = np.sum(adata.X, axis=1)

adata = adata[total_counts > 0].copy()

# Calculate standard QC metrics
sc.pp.calculate_qc_metrics(adata, inplace=True)

# Mark mitochondrial genes (human prefix may be MT- or mt-)
adata.var["mt"] = adata.var_names.str.startswith(("MT-", "mt-"))

mt_counts = adata[:, adata.var["mt"]].X.sum(axis=1)
if sparse.issparse(mt_counts):
    mt_counts = np.asarray(mt_counts).ravel()
else:
    mt_counts = np.asarray(mt_counts).ravel()

total_counts = np.asarray(adata.obs["total_counts"]).ravel()
adata.obs["pct_counts_mt"] = np.divide(
    mt_counts,
    total_counts,
    out=np.zeros_like(mt_counts, dtype=float),
    where=total_counts != 0,
) * 100

# Visualize QC metrics
sc.pl.violin(
    adata,
    ["n_genes_by_counts", "total_counts", "pct_counts_mt"],
    jitter=0.4,
    multi_panel=True,
    save="qc_violin_filtered.pdf",
)
sc.pl.scatter(adata, "total_counts", "n_genes_by_counts", color="pct_counts_mt",
              save="qc_scatter_filtered.pdf")