library(flowCore)
requireNamespace("anndataR", quietly = TRUE)
library(flowStats)

## VIASH START
par <- list(
  input = "resources_test/task_cyto_batch_integration/mouse_spleen_flow_cytometry_subset/censored_split1.h5ad",
  output = "output.h5ad"
)
meta <- list(
  name = "gaussnorm",
  temp_dir = "/tmp",
  resources_dir = "src/utils"
)
## VIASH END

source(paste0(meta$resources_dir, "/helper_functions.R"))
source(paste0(meta$resources_dir, "/anndata_to_fcs.R"))

tmp_path <- get_temp_dir(meta)
print(paste0("Using temp dir: ", tmp_path))
on.exit(clean_temp_dir(tmp_path))

cat("Reading input files\n")
adata <- anndataR::read_h5ad(par[["input"]]) |> 
  subset_nocontrols()
markers_to_correct <- as.vector(adata$var$channel[adata$var$to_correct])

cat("Creating FlowSet from Anndata\n")
fset <- anndata_to_fcs(adata)

cat("Run gaussNorm\n")
for(marker in markers_to_correct){
  cat("Correcting marker: ", marker, "\n")
  pass<- tryCatch({
    fset <- gaussNorm(fset, channel.names = marker)$flowset},
    error = function(e) {FALSE})
  
  if(isFALSE(pass)){
    print(paste0("Reducing n. of landmarks for ",marker))
    fset <- gaussNorm(fset, channel.names = marker, max.lms = 1)$flowset
  }
}
# Concatenate all flowFrames in a FlowSet
integrated_matrix <- fsApply(fset,exprs)

# Need to match the colnames of the integrated matrix to the original adata.var_names
# as otherwise anndataR will complain
channel_to_colname_map <- setNames(adata$var_names, adata$var$channel)
colnames(integrated_matrix) <- unname(channel_to_colname_map[colnames(integrated_matrix)])

cat("Write output AnnData to file\n")
output <- anndataR::AnnData(
  obs = adata$obs[,integer(0)],
  var = adata$var[adata$var_names, integer(0)],
  layers = list(integrated = integrated_matrix),
  uns = list(
    dataset_id = adata$uns$dataset_id,
    method_id = meta$name,
    parameters = list()
  )
)

output$write_h5ad(par[["output"]], compression = "gzip")

cat("Written anndata of shape ", dim(output), " to file: ", par[["output"]], "\n")
