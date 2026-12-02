#!/bin/bash
#
# Run the benchmark locally on a chosen set of methods and metrics.
# This is useful for testing a method or metric after changing its code.
#
# Edit the settings below, then run this script from anywhere in the repository.
# It rebuilds the components and runs the benchmark workflow in Docker.
# Results are written to output/<run id>/:
#   1. params.yaml, the settings passed to the workflow.
#   2. score_uns.yaml and the other summary files from the workflow.
#   3. h5ad/, the integrated splits, metric outputs and precomputed files made in this run.

# Methods and metrics to run, as names of folders in src/methods, src/control_methods and src/metrics.
METHODS='["harmonypy", "combat"]'
METRICS='["functional_marker_preservation"]'

# Datasets to run on. Change this if you store the full dataset elsewhere.
# Replace the ** with a specific dataset name to run only that dataset.
DATASETS='resources/datasets/**/state.yaml'

REPO_ROOT=$(git rev-parse --show-toplevel)
cd "$REPO_ROOT"

set -e

# Rebuild the components and their Docker images so the run uses the current code.
# The images are built for linux/amd64 because some base images, such as openproblems/base_r, exist only for that platform.
DOCKER_DEFAULT_PLATFORM=linux/amd64 viash ns build --parallel --setup cachedbuild

RUN_ID="run_$(date +%Y-%m-%d_%H-%M-%S)"
OUTPUT_DIR="output/$RUN_ID"
mkdir -p "$OUTPUT_DIR/h5ad"

cat > "$OUTPUT_DIR/params.yaml" << HERE
input_states: $DATASETS
rename_keys: 'input_censored_split1:output_censored_split1;input_censored_split2:output_censored_split2;input_unintegrated:output_unintegrated'
settings: '{"methods_include": $METHODS, "metrics_include": $METRICS}'
output_state: "state.yaml"
publish_dir: "$OUTPUT_DIR"
HERE

nextflow run . \
  -main-script target/nextflow/workflows/run_benchmark/main.nf \
  -profile docker \
  -resume \
  -entry auto \
  -c common/nextflow_helpers/labels_ci.config \
  -params-file "$OUTPUT_DIR/params.yaml"

# The workflow only exposes the summary files, 
# so if you want the h5ad files, they need to be copied from each task's 
# work folder.. which can only be retrieved from the nextflow log.
for task_dir in $(nextflow log last -f workdir); do
  for h5ad_file in "$task_dir"/*.h5ad; do
    [[ -e "$h5ad_file" ]] || continue
    file_name=$(basename "$h5ad_file")
    for split in split1 split2; do
      # if there is censored_split1 input data in the folder, then the output
      # must be from split 1. this is an assumption based on the current workflow, 
      # which only runs one split at a time.
      if [[ -e "$task_dir/_viash_par/input_1/censored_$split.h5ad" ]]; then
        file_name="${file_name%.output.h5ad}.integrated_$split.h5ad"
      fi
    done
    cp "$h5ad_file" "$OUTPUT_DIR/h5ad/$file_name"
  done
done
