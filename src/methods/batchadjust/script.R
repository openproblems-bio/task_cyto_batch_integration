requireNamespace("anndataR", quietly = TRUE)
library(flowCore)
## VIASH START
par <- list(
  input = "resources_test/task_cyto_batch_integration/mouse_spleen_flow_cytometry_subset/censored_split1.h5ad",
  output = "resources_test/debug/batchadjust/output.h5ad",
  controls = "all",
  percentile = as.integer('80')
)
meta <- list(
  name = "batchadjust",
  temp_dir = "resources_test/tmp_batchadjust",
  resources_dir = "src/methods/batchadjust"
)
source("src/utils/anndata_to_fcs.R")
source("src/utils/helper_functions.R")
## VIASH END

source(paste0(meta$resources_dir, "/utils.R"))
source(paste0(meta$resources_dir, "/BatchAdjust.R"))

# when testing locally, use the 2 source commands in the viash block to source these.
source(paste0(meta$resources_dir, "/anndata_to_fcs.R"))
source(paste0(meta$resources_dir, "/helper_functions.R"))

tmp_dir <- get_temp_dir(meta)
print(paste0("Using temp dir: ", tmp_dir))
on.exit(clean_temp_dir(tmp_dir))

# As it only works with FCS files, the method requires substantial I/O
# the startegy used here is the following:
# 1. Read input AnnData file
# 1.1 Store the original order of cells in the Original_ID column
#     (to ensure that the order is restored after I/O operations)
# 2. Divide control cells and non-control cells
# 3. Write FCS file with control cells (from both groups)
#    (using BJ file naming convention)
# 4. Write FCS files with control cells
#    (using BJ file naming convention)
# 5. Run BatchAdjust on the FCS files
# 6. Read batch corrected FCS files via flowCore
# 7. Restore and check cell ordering via Original_ID column
# 8. Convert the corrected matrix to AnnData


cat("Reading input files\n")
input <- anndataR::read_h5ad(par[["input"]])

# keep only the first control group when using one control
if (par[["controls"]] == "one") {
  input <- subset_onecontrol(input)
}

# use Original_ID column to restore cell order after I/O operations
original_id_in_var <- "Original_ID" %in% input$var_names

input <- add_original_id(input)

cat("Split cells\n")
# Subsetting gives a read-only view, so each subset is turned into its own AnnData object.
# The sample names in obs are changed below, which a view does not allow.
input_controls <- input[input$obs$is_control != 0, ]$as_InMemoryAnnData()
input_no_controls <- input[input$obs$is_control == 0, ]$as_InMemoryAnnData()

print("Cells in control sample:")
print(unique(input_controls$obs$sample))
print(input_controls)
print("Cells in non-control sample:")
print(unique(input_no_controls$obs$sample))
print(input_no_controls)

# avoid NA due to invalid factor level
input_controls$obs$sample <- as.character(input_controls$obs$sample)

# Set sample names for batch-specific control files
input_controls$obs$sample[input_controls$obs$batch == 1] <- "Batch1_anchor"
input_controls$obs$sample[input_controls$obs$batch == 2] <- "Batch2_anchor"

# process non control samples' sample names
input_no_controls$obs$sample <- as.character(input_no_controls$obs$sample)

# the non control sampels also need to have batch in the sample name.. Doh..
non_control_has_batch <- any(grepl("Batch", input_no_controls$obs$sample))

if (!non_control_has_batch) {
  cat(
    "Non control samples do not have batch info in sample names!\n",
    "Sample names before modification: ",
    paste0(unique(input_no_controls$obs$sample), collapse = ", "), "\n",
    "Modifying sample names to include batch info!\n"
  )

  input_no_controls$obs$sample <- paste0(input_no_controls$obs$sample, "_Batch", input_no_controls$obs$batch, "_")

  cat(
    "Sample names after modification:\n",
    paste0(unique(input_no_controls$obs$sample), collapse = ", "),
    "\n"
  )
}

# make sure there is _ after the batch1 or batch2, otherwise batchadjust won't find the fcs files.
input_no_controls$obs$sample <- sapply(input_no_controls$obs$sample, fix_batch_underscore_anynum)

cat("Writing control FCS files\n")
anndata_to_fcs(input_controls, out_dir = tmp_dir)
cat("Writing non-control FCS files\n")
anndata_to_fcs(input_no_controls, out_dir =  tmp_dir)

cat("Writing channels to correct as a text file\n")
markers_to_correct <- as.character(
  input$var$channel[input$var$to_correct == TRUE]
)
writeLines(markers_to_correct,
           con = paste0(tmp_dir, "/to_correct_list.txt"))

cat("Running BatchAdjust\n")
perc <- paste0(as.character(par[["percentile"]]), "p")
output_dir <- paste0(tmp_dir, "/corrected")

BatchAdjust(
  basedir = tmp_dir,
  outdir = output_dir,
  channelsFile = paste0(tmp_dir, "/to_correct_list.txt"),
  anchorKeyword = "anchor",
  batchKeyword = "Batch", #skip 'b' to make it robust to upper/lowercase
  method = perc,
  transformation = FALSE,
  addExt = NULL,
  plotDiagnostics = FALSE
)

print("Corrected files:")
print(list.files(output_dir))

cat("Reading FCS files\n")
fs <- read.flowSet(path = output_dir, pattern = "*.fcs")
fs_all <- as(fs, "flowFrame")
corrected_matrix <- as.matrix(exprs(fs_all))
# Remove column created when converting to flowframe
corrected_matrix <- corrected_matrix[, colnames(corrected_matrix) != "Original", drop = FALSE]
colnames(corrected_matrix) <- input$var_names

cat("Converting to Anndata + ordering check\n")
# Sort cells and check order
corrected_matrix <- corrected_matrix[order(corrected_matrix[, "Original_ID"]), , drop = FALSE]
order_check <- corrected_matrix[, "Original_ID"] == input$layers[['preprocessed']][, 'Original_ID']
if (FALSE %in% order_check) {
  stop("Failed in restoring indexing")
}

# rownames of the matrix have to be the same as the obs_names of the input adata
# otherwise the anndataR creation will fail with mismatch obs_names and layer rownames
rownames(corrected_matrix) <- input$obs_names

# Remove Original_ID if it was not there in the beginning
# Note, there is a function in the beginning which add original id if it 
# does not exist in the input data. hence this is needed to clean up.
if (!original_id_in_var) {
    corrected_matrix <- corrected_matrix[, colnames(corrected_matrix) != "Original_ID", drop = FALSE]
}

cat("Creating output AnnData\n")
output <- anndataR::AnnData(
  obs = input$obs[, integer(0)],
  var = input$var[colnames(corrected_matrix), integer(0)],
  layers = list(integrated = corrected_matrix),
  uns = list(
    dataset_id = input$uns$dataset_id,
    method_id = meta$name,
    parameters = list(
      controls = par[["controls"]],
      percentile = par[["percentile"]]
    )
  )
)

cat("Write output AnnData to file\n")
output$write_h5ad(par[["output"]], compression = "gzip")

cat("Written anndata of shape ", dim(output), " to file: ", par[["output"]], "\n")
