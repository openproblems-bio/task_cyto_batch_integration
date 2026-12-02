import sys

import anndata as ad
from sklearn.preprocessing import MinMaxScaler

## VIASH START
par = {
    "input": "resources_test/task_cyto_batch_integration/mouse_spleen_flow_cytometry_subset/censored_split1.h5ad",
    "output": "output.h5ad",
}
meta = {"name": "minmax", "resources_dir": "src/utils"}
## VIASH END

sys.path.append(meta["resources_dir"])
from helper_functions import subset_nocontrols

print("Reading input files", flush=True)
adata = subset_nocontrols(ad.read_h5ad(par["input"]))

adata_df = adata.to_df(layer="preprocessed").astype(float)
markers = adata.var_names[adata.var["to_correct"]]
batch = adata.obs["batch"].astype(str)

print("Scaling each marker within each batch using MinMax scaler", flush=True)

# Fit one scaler per marker per batch, using only the cells from that batch.
for batch_label in batch.unique():
    in_batch = batch == batch_label
    adata_df.loc[in_batch, markers] = MinMaxScaler().fit_transform(
        adata_df.loc[in_batch, markers]
    )

print("Write output AnnData to file", flush=True)
output = ad.AnnData(
    obs=adata.obs[[]],
    var=adata.var[[]],
    layers={"integrated": adata_df.to_numpy()},
    uns={
        "dataset_id": adata.uns["dataset_id"],
        "method_id": meta["name"],
        "parameters": {},
    },
)
output.write_h5ad(par["output"], compression="gzip")
