# List the intermediate cluster-correction files to delete

Collects the paths of the (large) intermediate files produced by the
cluster-wise correction, so that the caller can remove them on exit.

## Usage

``` r
vw_cluster_files_to_remove(
  result_path,
  outp_dir,
  clust_name = "clust",
  masks = FALSE
)
```

## Arguments

- result_path:

  Base path of the output files.

- outp_dir:

  Output directory of the analysis.

- clust_name:

  Suffix of the cluster container whose backing file should be removed,
  or `NULL` to keep it.

- masks:

  Logical, whether to also remove the input / final mask files.

## Value

A character vector of file paths.

## Author

Serena Defina, 2026.
