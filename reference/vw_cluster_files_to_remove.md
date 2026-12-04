# List the intermediate cluster-correction files to delete

Collects the paths of the (large) intermediate files produced by the
cluster-wise correction, so that the caller can remove them on exit.

## Usage

``` r
vw_cluster_files_to_remove(
  result_path,
  outp_dir,
  clust_name = MTC_CLUST_NAMES,
  masks = FALSE
)
```

## Arguments

- result_path:

  Base path of the output files.

- outp_dir:

  Output directory of the analysis.

- clust_name:

  Suffix(es) of the cluster container(s) whose backing file should be
  removed, or `NULL` to keep them. Accepts a vector, so that a run
  applying several cluster-wise methods can clean up after all of them.

- masks:

  Logical, whether to also remove the input / final mask files.

## Value

A character vector of file paths.

## Author

Serena Defina, 2026.
