import sys

import anndata as ad

## VIASH START
par = {
    "input": "resources_test/task_cyto_batch_integration/mouse_spleen_flow_cytometry_subset/censored_split1.h5ad",
    "output": "output.h5ad",
    "q_low": 5.0,
    "q_high": 95.0,
}
meta = {"name": "percentile_normalisation", "resources_dir": "src/utils"}
## VIASH END

sys.path.append(meta["resources_dir"])
from helper_functions import subset_nocontrols

print("Reading input files", flush=True)
adata = subset_nocontrols(ad.read_h5ad(par["input"]))

adata_df = adata.to_df(layer="preprocessed").astype(float)
markers = adata.var_names[adata.var["to_correct"]]
batch = adata.obs["batch"].astype(str)

print(
    f"Scaling each marker within each batch using its {par['q_low']}th and {par['q_high']}th percentiles",
    flush=True,
)

# For each batch, work out the low and high percentile of every marker using only
# the cells from that batch.
# Then run minmax using the low percentile as the min and the high one as the max.
for batch_label in batch.unique():
    in_batch = batch == batch_label
    batch_data = adata_df.loc[in_batch, markers]

    q_low = batch_data.quantile(par["q_low"] / 100)
    q_high = batch_data.quantile(par["q_high"] / 100)

    # If both percentiles are equal, the denominator is zero, and dividing by it
    # would give NaN or infinite values.
    # For those markers, we just don't correct them.
    percentile_diff = q_high - q_low
    is_percentile_diff_zero = percentile_diff == 0

    if is_percentile_diff_zero.any():
        print(
            f"Warning: in batch {batch_label}, these markers have the same value at the "
            f"{par['q_low']}th and {par['q_high']}th percentiles: {list(percentile_diff.index[is_percentile_diff_zero])}. "
            "They cannot be scaled, so their original values are kept for this batch.",
            flush=True,
        )

    markers_to_scale = percentile_diff.index[~is_percentile_diff_zero]
    scaled_data = (
        batch_data[markers_to_scale] - q_low[markers_to_scale]
    ) / percentile_diff[markers_to_scale]
    adata_df.loc[in_batch, markers_to_scale] = scaled_data

print("Write output AnnData to file", flush=True)
output = ad.AnnData(
    obs=adata.obs[[]],
    var=adata.var[[]],
    layers={"integrated": adata_df.to_numpy()},
    uns={
        "dataset_id": adata.uns["dataset_id"],
        "method_id": meta["name"],
        "parameters": {"q_low": par["q_low"], "q_high": par["q_high"]},
    },
)
output.write_h5ad(par["output"], compression="gzip")
