import GEOparse
import scanpy as sc
import pandas as pd
import os

# Download GSE227116 from GEO
gse = GEOparse.get_GEO(geo="GSE141445", destdir=".")

# Get the sample (assuming one sample for this dataset)
sample = list(gse.gsms.values())[0]

# Extract expression matrix (genes x cells)
expression_df = sample.table

# Create AnnData: X as cells x genes, obs as cells, var as genes
adata = sc.AnnData(
    X=expression_df.values.T,  # Transpose to cells x genes
    obs=pd.DataFrame(index=expression_df.columns),  # Cells as index
    var=pd.DataFrame(index=expression_df.index)     # Genes as index
)

# Optionally add simple metadata (e.g., sample title) to obs if needed
# adata.obs['sample'] = sample.metadata.get('title', 'Unknown')

# Save as HDF5
adata.write("./data/GSE141445.h5ad")
print("Dataset downloaded and saved as GSE141445.h5ad")