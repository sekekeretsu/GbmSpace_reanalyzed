# %% This pyton script reads the H5AD files at a time and generate the counts matrix and features into a 10x compatible 
# %% format. The metadata are also extracted
# %% input: h5ad data ( by GBMspace)
# %% output: feature_barcode_matrix | metadata in CSV files
# working directory on macbook: "~/Desktop/TissueImagingProject/part9_visium_GBspace/GBMmap_Visium_anndata"

import scanpy as sc
import pandas as pd
import gzip
from scipy import sparse
from scipy.io import mmwrite
import os
import numpy as np
from PIL import Image
import json

# %%
# Find all .h5ad files in the current directory
h5ad_files = [f for f in os.listdir(".") if f.endswith(".h5ad")]

for h5ad_file in h5ad_files:
    print(f"Processing {h5ad_file}")

    # Base = filename without .h5ad
    base = os.path.splitext(h5ad_file)[0]

    # Create output directories
    os.makedirs(f"{base}/filtered_feature_bc_matrix", exist_ok=True)
    os.makedirs(f"{base}/spatial", exist_ok=True)

    # Read AnnData
    adata = sc.read_h5ad(h5ad_file)

    # %%
    # Matrix
    X = adata.X
    if not sparse.issparse(X):
        X = sparse.csr_matrix(X)

    with gzip.open(f"{base}/filtered_feature_bc_matrix/matrix.mtx.gz", "wb") as f:
        mmwrite(f, X.T)

    # %%
    # Features
    features = pd.DataFrame({
        "gene_id": adata.var.index,
        "gene_name": adata.var.get("gene_symbols", adata.var.index),
        "feature_type": "Gene Expression"
    })

    with gzip.open(f"{base}/filtered_feature_bc_matrix/features.tsv.gz", "wt") as f:
        features.to_csv(f, sep="\t", index=False, header=False)

    # %%
    # Barcodes
    with gzip.open(f"{base}/filtered_feature_bc_matrix/barcodes.tsv.gz", "wt") as f:
        for bc in adata.obs.index:
            f.write(f"{bc}\n")

    # %%
    # Spatial coordinates
    spatial = adata.obsm["spatial"]

    tissue_positions = pd.DataFrame({
        "barcode": adata.obs.index,
        "in_tissue": adata.obs.get("in_tissue", 1),
        "array_row": adata.obs.get("array_row", np.arange(len(adata))),
        "array_col": adata.obs.get("array_col", np.arange(len(adata))),
        "pxl_row_in_fullres": spatial[:, 1],
        "pxl_col_in_fullres": spatial[:, 0],
    })

    tissue_positions.to_csv(
        f"{base}/spatial/tissue_positions.csv",
        index=False
    )

    # %%
    # Images + scalefactors
    sample_id = list(adata.uns["spatial"].keys())[0]
    images = adata.uns["spatial"][sample_id]["images"]

    Image.fromarray((images["hires"] * 255).astype(np.uint8)) \
        .save(f"{base}/spatial/tissue_hires_image.png")

    Image.fromarray((images["lowres"] * 255).astype(np.uint8)) \
        .save(f"{base}/spatial/tissue_lowres_image.png")

    scalefactors = adata.uns["spatial"][sample_id]["scalefactors"]
    with open(f"{base}/spatial/scalefactors_json.json", "w") as f:
        json.dump(scalefactors, f, indent=2)

    print(f"Finished {h5ad_file}\n")




############################# section 2: metadata extraction #############################

# %%
# 1. Extract and save .obs (cell metadata) to a CSV file
obs_path = os.path.join(base, "cell_metadata.csv")
if not adata.obs.empty:
    adata.obs.to_csv(obs_path)
    print(f"Cell metadata saved to {obs_path}")
else:
    print("AnnData object has no cell metadata (.obs is empty).")

# %%
# 2. Extract and save .var (gene metadata) to a CSV file
var_path = os.path.join(base, "gene_metadata.csv")
if not adata.var.empty:
    adata.var.to_csv(var_path)
    print(f"Gene metadata saved to {var_path}")
else:
    print("AnnData object has no gene metadata (.var is empty).")

# %%
import json

# %%
# 3. Extract and save .uns (unstructured data) to a JSON file
uns_path = os.path.join(base, "unstructured_metadata.json")
if adata.uns:
    # Note: .uns can contain complex objects, so JSON might need careful handling
    try:
        with open(uns_path, 'w') as f:
            json.dump(adata.uns, f, indent=4)
        print(f"Unstructured metadata saved to {uns_path}")
    except TypeError as e:
        print(f"Could not serialize .uns to JSON. It may contain non-standard objects. Error: {e}")
else:
    print("AnnData object has no unstructured metadata (.uns is empty).")

print("Metadata extraction complete.")




# %%
adata[:, adata.var["feature_types"] == "Cell state abundances"].to_df().to_csv(f"{base}/cell_state_abundances.csv")


# %%
adata.var.head()

# %%

adata[:, adata.var["feature_types"] == "Histopath annotation overlap"] \
    .to_df() \
    .to_csv(f"{base}/histopath_annotation_overlap.csv")



# %%
adata[:, adata.var["feature_types"] == "Spatial niche abundances"] \
    .to_df() \
    .to_csv(f"{base}/spatial_niche_abundances.csv")

