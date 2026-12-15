#!/bin/bash

# get the root of the directory
REPO_ROOT=$(git rev-parse --show-toplevel)

# ensure that the command below is run from the root of the repository
cd "$REPO_ROOT"

set -e

RAW_DIR=resources_raw/lille_spectral_flow_cytometry
DATASET_ID=mouse_spleen_spectral_flow_cytometry
OUTPUT_DIR=resources/datasets_raw/$DATASET_ID/

mkdir -p $OUTPUT_DIR

# create raw dataset files
python << HERE
import anndata as ad

adata = ad.read_h5ad("$RAW_DIR/lille_spectral_flow_cytometry.h5ad")

# make sure batch obs is string
adata.obs["batch"] = adata.obs["batch"].astype(str)

# update dataset name
adata.uns["dataset_name"] = "Mouse Spleen Spectral Flow Cytometry"
adata.uns["dataset_id"] = "$DATASET_ID"

# rename the obs donor so it is "Mouse_1", "Mouse_2", etc. instead of just 1, 2, etc.
adata.obs["donor"] = "Mouse_" + adata.obs["donor"].astype(str)

# make sure group obs is string
adata.obs["group"] = adata.obs["group"].astype(str)

# update clustering parameters
adata.uns["parameter_som_xdim"] = int(20)
adata.uns["parameter_som_ydim"] = int(20)
adata.uns["parameter_num_clusters"] = int(40)

# make sure the output is compressed
adata.write_h5ad("$OUTPUT_DIR/common_dataset.h5ad", compression='gzip')
HERE

cat > $OUTPUT_DIR/state.yaml << HERE
id: $DATASET_ID
output_dataset: !file common_dataset.h5ad
HERE

# only run this if you have access to the openproblems-data bucket
aws s3 sync --profile op \
  resources/datasets_raw/mouse_spleen_spectral_flow_cytometry \
  s3://openproblems-data/resources/task_cyto_batch_integration/datasets_raw/mouse_spleen_spectral_flow_cytometry/ \
  --delete --dryrun
