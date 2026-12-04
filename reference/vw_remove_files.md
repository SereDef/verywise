# Delete files, ignoring the ones that are not there

[`file.remove()`](https://rdrr.io/r/base/files.html) warns for every
path that does not exist. The clean-up lists built by
[`vw_cluster_files_to_remove()`](https://seredef.github.io/verywise/reference/vw_cluster_files_to_remove.md)
are *candidates*: which of them were actually produced depends on the
correction methods requested, so missing entries are expected rather
than exceptional.

## Usage

``` r
vw_remove_files(paths)
```

## Arguments

- paths:

  Character vector of file paths.

## Value

Invisibly, a logical vector saying which files were removed.

## Author

Serena Defina, 2026.
