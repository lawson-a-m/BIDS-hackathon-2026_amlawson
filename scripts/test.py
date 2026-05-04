import scanpy as sc
import pandas as pd
import os
import gzip

data_dir = "./data/GSE176031_RAW/"

adatas = {}

# List all .txt.gz files
dge_files = [f for f in os.listdir(data_dir) if f.endswith("_dge.txt.gz")]

for filename in dge_files:
    sample_id = filename.split("_")[0]  # e.g., GSM5353214
    path = os.path.join(data_dir, filename)
    
    # Read the DGE file (genes x cells, tab-separated)
    with gzip.open(path, 'rt') as f:
        df = pd.read_csv(f, sep='\t', index_col=0)
    
    # Transpose to cells x genes
    df = df.T
    
    # Create AnnData
    sample_adata = sc.AnnData(X=df.values, obs=pd.DataFrame(index=df.index), var=pd.DataFrame(index=df.columns))
    sample_adata.var_names_make_unique()
    adatas[sample_id] = sample_adata

# Concatenate all samples
adata = sc.concat(adatas, label="sample")
adata.obs_names_make_unique()

print(adata.obs["sample"].value_counts())
print(adata)

# Save the combined AnnData object
adata.write("./data/GSE176031_combined.h5ad")
print("Saved as ./data/GSE176031_combined.h5ad")