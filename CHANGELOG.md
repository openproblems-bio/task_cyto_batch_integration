# task_cyto_batch_integration x.y.z

## BREAKING CHANGES

* Updated the dataset metadata in the `scripts/create_resources` scripts:
  * All three datasets now use a 20 x 20 FlowSOM grid and 40 clusters (`parameter_som_xdim`, `parameter_som_ydim`, `parameter_num_clusters`).
  * `batch` is stored as a string in all three datasets. In the Lille dataset, `group` is also stored as a string, and donors are labelled `Mouse_1`, `Mouse_2`, etc.
  * Renamed the Lille dataset id from `lille_spectral_flow_cytometry` to `mouse_spleen_spectral_flow_cytometry`, and its  dataset name to "Mouse Spleen Spectral Flow Cytometry".

* Renamed `methods/harmonypy` to `methods/harmony`, increase the resource to `midcpu` to leverage new c++ multithreading implementation,

* Renamed three metric ids to drop the `_ct` suffix: `average_batch_r2_ct` is now `average_batch_r2`, `emd_mean_ct_horiz` is now `emd_mean_horiz`, and `emd_mean_ct_vert` is now `emd_mean_vert`. The `r2_collection_ct` entry in the `average_batch_r2` output `uns` is now `r2_collection`.

* Merged the method variant components into parameterised components (PR #142):
  - `methods/cycombine`, `methods/cytonorm` (with `--controls` and `--target` arguments), `methods/batchadjust` (with `--controls`) and `methods/rpca` (with `--target`) replace the 16 `*_all_controls*`/`*_no_controls*`/`*_one_control*`/`*_to_goal`/`*_to_mid` variant components.
  - `workflows/run_benchmark` now runs each parameterised method once per named paramset and tags every score with `paramset_name` and `paramset` (`null` for non-parameterised methods), matching the results_v4 schema. The paramsets default to the `info.variants` in the method configs and can be overridden with the new `--paramsets` yaml file argument.
  - `--methods_include`/`--methods_exclude` can target a single paramset as `<method_id>.<paramset_name>`.

* Updated the file schemas (PR #94):
  - `src/api`: The common dataset is now split into two censored datasets: `censored_split1` and `censored_split2`. The method component should now be run twice, once for each split. The control methods return both splits at once. The metrics now receive both splits as input.
  - `src/control_methods`: Control methods now need to return both `integrated_split1` and `integrated_split2`.
  - `src/metrics`: Metrics now receive both `integrated_split1` and `integrated_split2` as input.
  - `src/workflows`: Update the workflows accordingly.

## NEW FUNCTIONALITY

* Added `methods/cyto_anchor_spline` component: AnchorSpline-EB cytometry batch integration combining smooth anchor PCHIP spline pre-alignment with marker-role-aware hierarchical soft-cluster Empirical-Bayes alignment.

* Initialised repository with API files, readme, and a few test resources.

* Added `methods/harmonypy` component (PR #3).

* Added `methods/limma_remove_batch_effect` component (PR #7).

* Added three negative control methods (PR #8):
  - `control_methods/shuffle_integration`
  - `control_methods/shuffle_integration_by_batch`
  - `control_methods/shuffle_integration_by_cell_type`

* Added `metrics/emd_per_samples` component (PR #9).

* Added `methods/combat` component (PR #25).

* Added `control_methods/no_integration ` (PR #26).

* Added `metrics/n_inconsistent_peaks` + some new helper functions (PR #31).

* Added `methods/cycombine_nocontrol` (PR #35).

* Added `metrics/average_batch_r2` + helper function (PR #36).

* Added `methods/gaussnorm` (PR #45).

* Added `methods/cytornom_controls` (PR #50).

* Added processing scripts for datasets (PR #55).

* Added `metrics/flowsom_mapping_similarity` (PR #59).

* Added `methods/mnn` (PR #75).

* Updated cyCombine (PR #78):
  * Added cyCombine with all controls (`methods/cycombine_all_controls`) 
  * Added cyCombine with one control - samples from only one condition (`methods/cycombine_one_control`).
  * Added parameters to tune cyCombine.

* Added `metrics/cms` (PR #79).

* Added `methods/batchadjust_one_control` and `methods/batchadjust_all_controls` (PR #82).

* Updated CytoNorm methods (PR #84):
  * Added CytoNorm with one control - samples from only one condition (`methods/cytonorm_one_control`)
  * Added CytoNorm with aggregate of samples as controls (`methods/cytonorm_no_controls`).
  * Added parameters to tune CytoNorm.

* Added CytoNorm correction to a goal batch (PR #92).
* Added cyCombine correction to a reference batch (PR #90).
* Added `metrics/bras` (PR #91).

* Added Seurat rPCA (PR #95).

* Added processing scripts for CLL dataset (PR #106).

* Added new metric `ratio_inconsistent_peaks` (PR #114).

* Added processing scripts for Lille dataset and remove ones for CLL dataset (PR #118).

* Added config and run scripts for running the benchmark on WEHI HPC (PR #119). 

* Added utility scripts to pull intermediate files (PR #119). 

* Added `scripts/fetch_intermediate_files.py`, a single script that consolidates the previous two-step process of parsing a Nextflow log and copying out intermediate files (PR #126):
  * Auto-detects whether the log is from a SLURM or AWS Batch run.
  * For SLURM runs, copies `.h5ad` files directly from the local work directory.
  * For AWS Batch runs, downloads files via `common/scripts/fetch_task_run` and skips files that are already present.
  * Organises output under `<dataset>/method_out/` and `<dataset>/metric_out/`.
  * Accepts the log file as a positional argument; output directory and optional CSV dump are configurable via flags.

* Added `metrics/functional_marker_preservation` component (PR #126):
  * `functional_marker_preservation_wilcoxon`: proportion of biologically significant functional marker group differences (e.g. WT vs KO) preserved after batch integration. A two-sided Wilcoxon rank-sum test compares the two biological groups on per-sample mean expression for each (marker, cell type) pair. A pair enters the unintegrated baseline if significant (p ≤ 0.1) in both batches, and is counted as preserved if significant in both integrated splits.
  * `functional_marker_preservation_cohens_d`: mean absolute change in Cohen's d effect size for every (marker, cell type) pair significant in the unintegrated baseline. Cohen's d is computed per batch on the unintegrated data and averaged, then computed separately per integrated split; the metric is the mean absolute deviation of each split's Cohen's d from the unintegrated ground truth, so drift is tracked even for pairs that lost significance after integration.

* Added `scripts/adhoc_runs/run_metric_adhoc.py` and `run_metric_adhoc.sh` for re-running a single metric against existing pipeline output during development, without re-running the full Nextflow pipeline. Patches the metric script's VIASH block with the given input/output paths and runs it as a subprocess; discovers `(dataset, method)` pairs from `<input-dir>/<dataset>/method_out/<method>_split1.h5ad` and supports skipping datasets/methods already processed (PR #126).

* Added metric precompute components that precompute some information needed by some metrics from the unintegrated data (PR #144):
  - `src/api`: Added `comp_precompute.yaml` for precompute components, and the file formats `file_precomputed_python_metric.yaml` and `file_precomputed_r_metric.yaml`. Metrics now require two new inputs: `--input_precomputed_python_metric` and `--input_precomputed_r_metric`.
  - `src/data_processors`: Added `precompute_python_metric` (for `functional_marker_preservation` and `ratio_consistent_peaks`, one precompute module per metric) and `precompute_r_metric` (for `abundance_preservation`).
  - `src/metrics`: `functional_marker_preservation`, `ratio_consistent_peaks` and `abundance_preservation` now read their unintegrated results from the precomputed files. 
  Any uns that are only used for diagnostics and computed from unintegrated are now stored
  in the precomputed files rather than the metric output.
  - `src/workflows`: `run_benchmark` runs both precompute components for each dataset and passes both files to every metric. The metric then chooses whether to use it or not.
  - `scripts/adhoc_runs`: The ad-hoc metric runners run the precompute once per dataset before running the metric.

* Added `ratio_multiplication` (PR #153)  

* Added `minmax`, which scales each marker to the range 0 to 1 separately within each batch, `percentile_normalisation` which scales each marker based on each batch's 5th and 95th percentile, and `zscore`, which transforms each marker using z-scores normalisation (mean 0, standard deviation 1) (PR #154).
* Replaced the ad-hoc metric runners in `scripts/adhoc_runs` with `scripts/run_benchmark/run_subset_local.sh`. It runs the benchmark workflow locally on the methods and metrics listed at the top of the script.
* Added `ratio_multiplication` (PR #153)  

## MAJOR CHANGES

* Removed `methods/cytovi` from the benchmark. The implementation is preserved in the `add-cytovi-implementation` branch to be revisited in the near future (PR #124).

* Updated `metrics/lisi` (PR #126):
  * iLISI is still computed globally across all cells per split (not per group), but is now skipped and returns NaN for a split if batch is confounded by group in any group (i.e. a group whose cells all come from a single batch, so cross-batch mixing can't be assessed).
  * Moved the iLISI/cLISI computation out of `script.py` into a new `helper.py` (`compute_ilisi`, `compute_clisi`, `_check_batch_group_confounding`), and expanded the output `uns` to include per-cell iLISI/cLISI values and cell IDs for each split.

* Updated `methods/harmonypy` to use the PyTorch GPU backend (harmonypy>=0.2.0) (PR #126):
  * Switched Docker image to `openproblems/base_pytorch_nvidia:1.0.0`.
  * Added `device=None` to `run_harmony` for automatic GPU detection (CUDA -> MPS -> CPU).
  * Removed epsilon workaround as numerical stability is now handled internally by harmonypy.
  * Updated Nextflow label to `lowcpu, gpu`.

* Updated file schema (PR #18): 
  * Add is_control obs to indicate whether a cell should be used as control when correcting batch effect.
  * Removed donor_id obs from unintegrated censored.
  * Removed to_correct var from everything except common_dataset. 
  All datasets now will only contain markers that need to be corrected.

* Reupdated the file schema (PR #19):
  * Included changes in PR #21: data Processor component partitions cells between unintegrated(censored) 
  and validation.
  * Add back to_correct var to every file except integrated to reflect the real world 
  batch correction workflow better.
  * Reverted PR #18 to retain only the 1st two changes (add is_control and remove 
  donor_id from unintegrated_censored).

* Changed emd to emd_mean and emd_max (PR #27).

* Updated output anndata for methods to return all vars - corrected or not (PR #28).

* Added positive control (PR #30).

* Rewrote EMD metric so it no longer relies on implementation in cytonormpy (PR #48):
  * EMD is now calculated for all cell types as well.
  * Returned values are average and max across all cell types (exclude the one calculated agnostic of cell types),
  average and max across all donors (mean and max of values computed agnostic of cell types).

* Bump Viash version to 0.9.4 (PR #61, PR #62).

* Added EMD vertical global metric and split perfect integration into horizontal and vertical 
  for computing horizontal and vertical metrics (PR #63).

* Fix problems identified during a full run (PR #99).

* Update CytoVI (PR #114).

* Update CytoVI to normalise using minmax scaler fitted on batch 1 post correction (PR #119).

* Update batchadjust, cytonorm to use HPC temp dir if the environment variable is set or else
  default to what is set by viash. This is to prevent collision in temp files when the jobs are running (PR #119).  

* Update ratio inconsistent peaks to handle edge cases where methods return only zero values
  for a marker/cell type/donor combination, causing sd to be zero and division by zero (PR #119).

* One control and no control method will only get either samples from one control plus non-control samples or just no control samples. 
  They will no longer be given access to other samples to correct or to train the model. 
  Notably, the included control samples may still be corrected (PR #119).

* Change temp folder for methods which rely on writing out FCS files. 
  Temp folders are now created by a new helper function which will create a subdirectory under `meta[["temp_dir"]]`. 
  This will be used as the temp directory (PR #119).

* Change inconsistent peaks metrics to consistent peaks (PR #119).

* Migrate every R method, metric and the `precompute_r_metric` processor from the `anndata` R package to `anndataR`.
  This is needed because `openproblems/base_r:1` image no longer includes `anndata` in the image (it is now using `anndataR`) (PR #155)

* Replaced the ad-hoc metric runners in `scripts/adhoc_runs` with `scripts/run_benchmark/run_subset_local.sh`.
  It runs the benchmark workflow locally on the methods and metrics listed at the top of the script (PR #155).

## MINOR CHANGES

* Enabled unit tests (PR #2).

* Added integrated test resource (PR #5).

* Updated file description in yaml file (PR #15).

* Updated scripts to enable running benchmark on seqera (PR #29).

* Updated project description (PR #42).

* Implemented function for writing FCS files from an anndata object (PR #49).

* Changed cytonorm and cycombine clustering to use lineage markers (PR #54).

* The metric `flowsom_mapping_similarity` now works at the cluster level (PR #68).

* Updated vertical EMD (PR #70):
  * Metric is computed in group (condition) specific manner. 
  * Split the metric into global and per cell type.
  * Refactored horizontal EMD.

* Updated `metrics/flowsom_mapping_similarity` to compute mapping similarity bidirectionally (split1→split2 and split2→split1) and to export per-donor cluster×cell_type absolute-difference matrices in the output AnnData `uns` (PR #126).

* Schema defined in `src\api` has been modified to include dataset specific parameters (PR #71).

* Disabled parallelization of `metrics/cms` + cms distributions are now kept in the output AnnData object (PR #83).

* Add arguments for including/excluding methods and metrics in the benchmarking workflow (PR #100).

* Removed EMD max from calculation (PR #113).

* Tune the resource requirement for each method (PR #119).
  * Low time, mem, cpu for control methods.
  * Mid time, mem, cpu for most methods, except below.
  * High (or very high) time, mem, cpu for computationally expensive methods like rPCA.

* `run_benchmark`: write the commit the workflow ran from and the launch time into
  `task_info.yaml`, instead of publishing `_viash.yaml` verbatim (PR #136).

* Remove `metrics/bras` , `metrics/n_inconsitent_peaks` and `control_methods/shuffle_by_cell_type` and `control_methods/batch`

* Switch to `sva::` implementation for `methods/combat` (PR #149)

* `control_methods/shuffle_integration_globally` now shuffles with a fixed seed (42), so its output is the same on every run.

* Corrected some metric descriptions to match implementation (`lisi`, `ratio_consistent_peaks`, `emd_mean_horiz`, `average_batch_r2`).

## BUG FIXES

* Change n_inconsistent_peaks output to float and add R2 to main.nf (PR #40).

* Changed naming 'gaussNorm' to 'gaussnorm' (PR #47).

* Fixed cyCombine so it now batch correct unnormalised data rather than normalised data (PR #58). 

* Fixed FlowSOM mapping similarity metric (PR #64).

* Fixed get_obs_var_for_integrated function in helper.R giving out error in mac (PR #65).

* Remove unlabelled cells when computing n_inconsistent_peaks metric (PR #69).

* Fix vertical EMD (PR #76):
  * Return NA if there are less than 2 samples per group in the data.
  * Refactoring and introduced "global" variable for output.

* Add MNN to run script (PR #77).

* Added `argument_groups` field in `methods/mnn` config file (PR #81).

* Fix unparseable characters in EMD metrics (PR #87).

* Fix missing anndata in yaml file and set the base_r docker image version to 1 instead of 1.0.0 (PR #89).

* Fix bug in control methods (PR #107, #108, #109).
  * All control methods are updated to cater the new schema.
  * All control methods are re-enabled. Selectively disable them when running the pipeline using method exclude.

* Fix bug in EMD where nan cannot be written out and added sklearn dependency for cytovi (PR #110). 

* Fix bug in EMD vertical where sample combination was malformed (PR #113)

* Fix lisi inconsistent naming (PR #117) for issue #116.

* Fix bug in perfect integration where if batch is str (not int), it only returns control samples (PR #119).

* Fix bug in batchadjust needing "Batch_" in the sample names for non-control samples (PR #119). 

* Fix bug in cytonorm to mid where recompute was set to FALSE. It is now set to TRUE (PR #119).

* Remove transpose in harmonypy as new updates to harmonypy no longer need the transpose (PR #119). 

* Fix bug in get_obs_var_for_integrated to handle the cases where batch column in obs is str
  and thus can't be directly overriden (new values given by get_donor_batch_map is int) (PR #119).

* Update flowsom mapping similarity so we subset to just markers to correct, and lisi to remove control samples
  and unlabelled cells (PR #119).

* Update the `ratio_consistent_peaks` description to match the implemented peak calling
  (standardisation step, `height` 0.1 and `prominence` 0.01), and remove the unused
  `persistent_peak_count()` helper together with the `scikit-tda` dependency (PR #132).
* Point `scripts/run_benchmark/wehi_hpc/run_full_hpc.sh` at `build/main` instead of
  `build/update_ilisi`, and label the seqera full run as `full` instead of `test_subset` (PR #129).

* Fix `average_batch_r2` and `flowsom_mapping_similarity` writing `metric_ids` and `metric_values`
  as scalars instead of lists, as required by `file_score.yaml` (PR #130).

* Clean up stale mock parameters and dead code (PR #133).

* Fix bug in `average_batch_r2` where the R2 was computed on all cell types of a donor at once
  instead of on each cell type separately (PR #127).


* Fix check cell_type_in_both to > 0 (instead of 1) and some spelling mistakes in print.

* Updated anndata version to 0.12 in lisi metric to support NULL writing (PR #139)

* Fix bug in the lille create resources script where the upload folder was not following dataset id (PR #158)
