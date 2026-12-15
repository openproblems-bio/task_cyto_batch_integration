#!/bin/bash
#
# Run one method on one dataset locally, without metrics or the Nextflow workflow.
# This is useful for checking a method's output after changing its code.
#
# Viash builds the method's Docker image first if it is missing or out of date.
# The integrated splits are written to output/<method>_<dataset>_<date and time>/.
#
# This works for methods in src/methods only.
# Control methods take the unintegrated data and write both splits at once, so they need different arguments.

# Method to run, as the name of a folder in src/methods.
METHOD="percentile_normalisation"

# Extra arguments for the method, if it has any. Leave empty to use its defaults.
# For example, METHOD_ARGS="--controls all --target goal" for cycombine.
METHOD_ARGS=""

# Folder of the dataset to run on. It must contain censored_split1.h5ad and censored_split2.h5ad.
DATASET_DIR="resources/datasets/mouse_spleen_flow_cytometry"

REPO_ROOT=$(git rev-parse --show-toplevel)
cd "$REPO_ROOT"

set -e

OUTPUT_DIR="output/${METHOD}_$(basename "$DATASET_DIR")_$(date +%Y-%m-%d_%H-%M-%S)"
mkdir -p "$OUTPUT_DIR"

# Build the method's Docker image, which holds its dependencies, if it is missing or its dependencies changed.
# The method's script itself is read fresh on every run, so code edits need no rebuild.
# The image is built for linux/amd64 because some base images, such as openproblems/base_r, exist only for that platform.
# The platform is set for the build only, because Docker cannot find older images stored without a platform when it is set for a run.
DOCKER_DEFAULT_PLATFORM=linux/amd64 viash run "src/methods/$METHOD/config.vsh.yaml" -- ---setup cachedbuild

for split in split1 split2; do
  echo "Running $METHOD on censored $split of $DATASET_DIR"

  # METHOD_ARGS is left unquoted on purpose, so each argument in it is passed separately.
  viash run "src/methods/$METHOD/config.vsh.yaml" -- \
    --input "$DATASET_DIR/censored_$split.h5ad" \
    --output "$OUTPUT_DIR/${METHOD}_integrated_$split.h5ad" \
    $METHOD_ARGS
done

echo "Integrated splits written to $OUTPUT_DIR"
