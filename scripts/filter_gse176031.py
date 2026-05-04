import scanpy as sc
import numpy as np

# Load the combined dataset
adata = sc.read_h5ad("./data/GSE176031_combined.h5ad")

print(f"Original dataset: {adata.n_obs} cells x {adata.n_vars} genes")

# Calculate QC metrics
sc.pp.calculate_qc_metrics(adata, inplace=True)

# Identify mitochondrial genes (assuming human: MT- prefix)
adata.var['mt'] = adata.var_names.str.startswith('MT-')
adata.obs['pct_counts_mt'] = np.sum(adata[:, adata.var['mt']].X, axis=1) / np.sum(adata.X, axis=1) * 100

# Define thresholds (adjust based on data)
min_genes = 200
max_genes = 5000
min_counts = 300
max_counts = 30000
max_pct_mt = 20

# Filter cells
adata = adata[
    (adata.obs['n_genes_by_counts'] >= min_genes) &
    (adata.obs['n_genes_by_counts'] <= max_genes) &
    (adata.obs['total_counts'] >= min_counts) &
    (adata.obs['total_counts'] <= max_counts) &
    (adata.obs['pct_counts_mt'] <= max_pct_mt)
]

print(f"Filtered dataset: {adata.n_obs} cells x {adata.n_vars} genes")

# Save filtered dataset
adata.write("./data/GSE176031_filtered.h5ad")
print("Saved as ./data/GSE176031_filtered.h5ad")