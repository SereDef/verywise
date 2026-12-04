# Apply cluster-wise correction to every result stack

Runs
[`compute_clusters()`](https://seredef.github.io/verywise/reference/compute_clusters.md)
(FreeSurfer's `mri_surfcluster`) on each stack of p-values and collects
the output cluster numbers into a single file-backed matrix with one row
per stack.

## Usage

``` r
vw_correct_clusters(
  result_path,
  stack_paths,
  hemi,
  fwhm,
  FS_HOME,
  mcz_thr,
  cwp_thr,
  fs_template,
  n_verts,
  method = c("mcz", "rft"),
  save_optional_cluster_info = FALSE,
  mask = NULL,
  clust_name = NULL,
  fs_verbose = FALSE,
  verbose = TRUE
)
```

## Arguments

- result_path:

  Base path of the output files.

- stack_paths:

  Character vector of stack paths to correct (one per model term).

- hemi, fs_template:

  Hemisphere and FreeSurfer template.

- fwhm:

  Smoothness estimate, see
  [`vw_estimate_smoothness()`](https://seredef.github.io/verywise/reference/vw_estimate_smoothness.md).

- FS_HOME:

  FreeSurfer home directory.

- mcz_thr, cwp_thr:

  Cluster-forming and cluster-wise p-value thresholds.

- n_verts:

  Number of vertices in the template.

- method:

  Which cluster-wise correction to apply: `"mcz"` (FreeSurfer Monte
  Carlo simulations) or `"rft"` (Gaussian random field theory), see
  [`compute_clusters()`](https://seredef.github.io/verywise/reference/compute_clusters.md).

- save_optional_cluster_info:

  Logical, see
  [`compute_clusters()`](https://seredef.github.io/verywise/reference/compute_clusters.md).

- mask:

  Optional mask file passed to `mri_surfcluster`.

- clust_name:

  Suffix used for the cluster output container. Defaults to the
  method-specific name in `MTC_CLUST_NAMES`, so that several methods can
  be applied in one run without overwriting each other.

- fs_verbose:

  Logical, verbosity of the FreeSurfer calls.

- verbose:

  Logical.

## Value

A
[bigstatsr::FBM](https://privefl.github.io/bigstatsr/reference/FBM-class.html)
of cluster numbers (one row per stack), or `NULL` if the clusters could
not be computed.

## Author

Serena Defina, 2026.
