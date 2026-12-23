# Package index

## Vertex-wise analysis

- [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md)
  : Run vertex-wise linear model

- [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)
  :

  Run vertex-wise linear mixed model using
  [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html)

- [`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
  : Run a vertex-wise linear mixed model in closed form (fast)

- [`run_vw_slowlmm()`](https://seredef.github.io/verywise/reference/run_vw_slowlmm.md)
  :

  Run vertex-wise linear mixed model using
  [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) (without
  refitting)

## Multi-site analysis

- [`run_vw_meta()`](https://seredef.github.io/verywise/reference/run_vw_meta.md)
  : Vertex-wise Random-Effects Meta-Analysis Across Studies
- [`run_vw_fed_local()`](https://seredef.github.io/verywise/reference/run_vw_fed_local.md)
  : Run vertex-wise linear model on local site data
- [`compress_local()`](https://seredef.github.io/verywise/reference/compress_local.md)
  : Compress a site's results into a tar.gz archive
- [`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md)
  : Run federated aggregation for vertex-wise distributed LMM

## Voxel-wise analysis (experimental)

- [`run_voxw_lmm()`](https://seredef.github.io/verywise/reference/run_voxw_lmm.md)
  :

  Run voxel-wise linear mixed model using
  [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html)

## Model and correction settings

- [`lambda_search_control()`](https://seredef.github.io/verywise/reference/lambda_search_control.md)
  : Settings for the variance-ratio search
- [`tfce_control()`](https://seredef.github.io/verywise/reference/tfce_control.md)
  : Settings for threshold-free cluster enhancement

## Prepare brain and phenotype data

- [`build_supersubject()`](https://seredef.github.io/verywise/reference/build_supersubject.md)
  : Build "supersubject" by stacking all vertex data in one large
  file-backed matrix with dimensions n_subjects x n_vertices.
- [`subset_supersubject()`](https://seredef.github.io/verywise/reference/subset_supersubject.md)
  : Subset an existing supersubject matrix by matching folder IDs
- [`imp2list()`](https://seredef.github.io/verywise/reference/imp2list.md)
  : Convert imputation object to a list of dataframes

## Read and write MGH files

- [`load_mgh()`](https://seredef.github.io/verywise/reference/load_mgh.md)
  : Load an MGH file into memory
- [`write_mgh()`](https://seredef.github.io/verywise/reference/write_mgh.md)
  : Save an MGH file from memory
- [`as_mgh()`](https://seredef.github.io/verywise/reference/as_mgh.md) :
  Create an object structured like an MGH object

## Inspect and compare results

- [`summarize_results()`](https://seredef.github.io/verywise/reference/summarize_results.md)
  : Overview of the results in a folder
- [`get_maps()`](https://seredef.github.io/verywise/reference/get_maps.md)
  : Find result maps across models
- [`vw_diff()`](https://seredef.github.io/verywise/reference/vw_diff.md)
  : Compute vertex-wise differences between two maps
- [`vw_corr()`](https://seredef.github.io/verywise/reference/vw_corr.md)
  : Spatial correlation between two maps
- [`vw_overlap()`](https://seredef.github.io/verywise/reference/vw_overlap.md)
  : Overlap between two cluster maps
- [`compare_fit()`](https://seredef.github.io/verywise/reference/compare_fit.md)
  : Compare the fit of two models, vertex by vertex
- [`vw_contrast()`](https://seredef.github.io/verywise/reference/vw_contrast.md)
  : Test the difference between two terms of one model
- [`vw_tfce_threshold()`](https://seredef.github.io/verywise/reference/vw_tfce_threshold.md)
  : Re-threshold a TFCE result at a different p-value
- [`extract_cluster_values()`](https://seredef.github.io/verywise/reference/extract_cluster_values.md)
  : Extract each observation's average value in every significant
  cluster
- [`generate_gitignore()`](https://seredef.github.io/verywise/reference/generate_gitignore.md)
  : Share results with git, without the individual-level data

## Visualize

- [`plot_vw_map()`](https://seredef.github.io/verywise/reference/plot_vw_map.md)
  : Plot vertex-wise coefficient maps on a 3D cortical surface
- [`plot_vw_surf()`](https://seredef.github.io/verywise/reference/plot_vw_surf.md)
  : Plot vertex-wise maps on brain surfaces
- [`plot_vw_diff()`](https://seredef.github.io/verywise/reference/plot_vw_diff.md)
  : Plot the vertex-wise difference between two scalar maps
- [`plot_sitrep()`](https://seredef.github.io/verywise/reference/plot_sitrep.md)
  : Print a plotting environment sit-rep

## Surface templates and regions

- [`count_vertices()`](https://seredef.github.io/verywise/reference/count_vertices.md)
  : Count Vertices for a FreeSurfer Template Surface
- [`locate_roi()`](https://seredef.github.io/verywise/reference/locate_roi.md)
  : Locate vertices belonging to specific cortical ROIs
- [`get_mesh_edges()`](https://seredef.github.io/verywise/reference/get_mesh_edges.md)
  : Vertex adjacency (edge list) of a FreeSurfer surface template

## Multiple testing building blocks

Low-level tools the pipelines use; for advanced use.

- [`estimate_fwhm()`](https://seredef.github.io/verywise/reference/estimate_fwhm.md)
  : Estimate full-width half maximum (FWHM)
- [`compute_clusters()`](https://seredef.github.io/verywise/reference/compute_clusters.md)
  : Compute significant clusters of vertices
- [`vw_clusters()`](https://seredef.github.io/verywise/reference/vw_clusters.md)
  : Find connected clusters of vertices on a surface mesh
- [`vw_tfce()`](https://seredef.github.io/verywise/reference/vw_tfce.md)
  : Threshold-free cluster enhancement of a statistic map

## Simulate data

- [`simulate_distrib_dataset()`](https://seredef.github.io/verywise/reference/simulate_distrib_dataset.md)
  : Simulate a distributed (multi-site) cross-sectional brain surface
  dataset
- [`simulate_freesurfer_data()`](https://seredef.github.io/verywise/reference/simulate_freesurfer_data.md)
  : Simulate longitudinal FreeSurfer vertex-wise surface data
- [`simulate_long_pheno_data()`](https://seredef.github.io/verywise/reference/simulate_long_pheno_data.md)
  : Simulate longitudinal phenotype data
- [`simulate_longit_dataset()`](https://seredef.github.io/verywise/reference/simulate_longit_dataset.md)
  : Simulate a complete longitudinal brain surface dataset
