# Apply every requested cluster-wise correction and summarize the results

The post-processing step shared by all `run_*` pipelines. `mtc` may
request several cluster-wise methods (currently `"mcz"` and `"rft"`);
this estimates the residual smoothness **once**, runs each method into
its own output container, prints and collects a per-method summary, and
returns the list of intermediate files the caller should delete on exit.

When no cluster-wise method is requested (e.g. `mtc = "fdr"`), it falls
back to `vw_summarize_model_est()` and returns empty clean-up
information.

## Usage

``` r
vw_correct_and_summarize(
  out,
  mtc,
  result_path,
  outp_dir,
  term_names,
  stack_paths,
  hemi,
  fs_template,
  n_verts,
  fwhm = NULL,
  good_verts = NULL,
  FS_HOME = Sys.getenv("FREESURFER_HOME"),
  mcz_thr = 30,
  cwp_thr = 0.025,
  save_optional_cluster_info = FALSE,
  clust_names = MTC_CLUST_NAMES,
  mask = NULL,
  remove_clust_bk = TRUE,
  remove_masks = !save_optional_cluster_info,
  extra_info = NULL,
  fs_verbose = FALSE,
  verbose = TRUE
)
```

## Arguments

- out:

  The named list of result containers, see
  [`vw_build_output_fbms()`](https://seredef.github.io/verywise/reference/vw_build_output_fbms.md).
  Cluster containers are added to it under the names in `clust_names`.

- mtc:

  Character vector of correction strategies, see
  [`check_mtc()`](https://seredef.github.io/verywise/reference/check_mtc.md).

- result_path:

  Base path of the output files.

- outp_dir:

  Output directory of the analysis.

- term_names:

  Character vector of model term names (for the summary).

- stack_paths:

  Character vector of stack paths to correct.

- hemi, fs_template:

  Hemisphere and FreeSurfer template.

- n_verts:

  Number of vertices in the template.

- fwhm:

  Smoothness estimate. If `NULL` (default) it is estimated from the
  model residuals with
  [`vw_estimate_smoothness()`](https://seredef.github.io/verywise/reference/vw_estimate_smoothness.md);
  pass a value when it comes from elsewhere (as in
  [`run_vw_meta()`](https://seredef.github.io/verywise/reference/run_vw_meta.md),
  which averages the input studies).

- good_verts:

  Vertices to use when estimating the smoothness. Only needed when
  `fwhm` is `NULL`.

- FS_HOME:

  FreeSurfer home directory.

- mcz_thr, cwp_thr:

  Cluster-forming and cluster-wise p-value thresholds.

- save_optional_cluster_info:

  Logical, see
  [`compute_clusters()`](https://seredef.github.io/verywise/reference/compute_clusters.md).

- clust_names:

  Named character vector mapping method to output container name.
  Defaults to `MTC_CLUST_NAMES`.

- mask:

  Optional mask file passed to `mri_surfcluster`.

- remove_clust_bk:

  Logical, whether the cluster backing files should be listed for
  deletion. `FALSE` in
  [`run_vw_meta()`](https://seredef.github.io/verywise/reference/run_vw_meta.md),
  which keeps them.

- remove_masks:

  Logical, whether to also delete the mask files. Defaults to
  `!save_optional_cluster_info`.

- extra_info:

  Optional named list spliced into each method's entry of the returned
  `cluster_correction` information.

- fs_verbose:

  Logical, verbosity of the FreeSurfer calls.

- verbose:

  Logical.

## Value

A `list` with

- `out`:

  the input `out`, with one cluster container added per method that
  succeeded.

- `results`:

  the model results summary, for the yaml output.

- `cluster_correction`:

  per-method correction settings, for the yaml output, or `""` when no
  cluster-wise correction was applied.

- `fwhm`:

  the smoothness actually used (estimated or supplied).

- `mtc`:

  the corrections actually applied, which is the request with any
  unavailable cluster method substituted (see above). The callers put
  this in the yaml summary, so it records what ran rather than what was
  asked for.

- `methods`:

  the methods that produced clusters.

- `files_to_remove`:

  character vector for the caller to pass to
  [`vw_remove_files()`](https://seredef.github.io/verywise/reference/vw_remove_files.md)
  in an [`on.exit()`](https://rdrr.io/r/base/on.exit.html) call.

## Author

Serena Defina, 2026.
