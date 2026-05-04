import scanpy as sc
import scrublet as scr

#if you have matrix:
# adata = sc.read_10x_mtx("path/to/filtered_feature_bc_matrix", var_names="gene_symbols", cache=True)

#i already have filtered h5ad file
adata = sc.read_h5ad("./data/GSE176031_filtered.h5ad")

sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

scrub = scr.Scrublet(adata.X)
doublet_scores, predicted_doublets = scrub.scrub_doublets()

adata.obs["doublet_score"] = doublet_scores
adata.obs["predicted_doublet"] = predicted_doublets
print(adata.obs["predicted_doublet"].value_counts())