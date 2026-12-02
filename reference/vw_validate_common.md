# Validate the settings shared by all vertex-wise pipelines

Checks the numeric parameters that every `run_*` function accepts and,
when Monte Carlo cluster correction is requested, the FreeSurfer set-up.

## Usage

``` r
vw_validate_common(
  seed,
  chunk_size,
  n_cores,
  mtc = "fdr",
  fwhm = NULL,
  mcz_thr = 30,
  cwp_thr = 0.025,
  FS_HOME = Sys.getenv("FREESURFER_HOME"),
  verbose = TRUE
)
```

## Arguments

- seed:

  Integer random seed.

- chunk_size:

  Number of vertices processed per chunk.

- n_cores:

  Number of CPU cores requested.

- mtc:

  Multiple testing correction strategy, already resolved with
  [`match.arg()`](https://rdrr.io/r/base/match.arg.html) by the caller.

- fwhm:

  Smoothing kernel full-width half-maximum, or `NULL` to skip the check
  (e.g. in
  [`run_vw_meta()`](https://seredef.github.io/verywise/reference/run_vw_meta.md),
  where it is read from the input studies).

- mcz_thr, cwp_thr:

  Monte Carlo and cluster-wise p-value thresholds.

- FS_HOME:

  FreeSurfer home directory.

- verbose:

  Logical.

## Value

The (possibly reduced) number of cores to use, see `check_cores()`.

## Author

Serena Defina, 2026.
