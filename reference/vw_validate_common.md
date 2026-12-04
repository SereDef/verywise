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

  Multiple testing correction strategies, already resolved with
  [`check_mtc()`](https://seredef.github.io/verywise/reference/check_mtc.md)
  by the caller. Any of `"mcz"`, `"rft"`, `"fdr"` (and `"tfce"`, which
  needs no validation here), see Details. Default: `"mcz"`.

- fwhm:

  Smoothing kernel full-width half-maximum, or `NULL` to skip the check
  (e.g. in
  [`run_vw_meta()`](https://seredef.github.io/verywise/reference/run_vw_meta.md),
  where it is read from the input studies).

- mcz_thr, cwp_thr:

  Cluster-forming and cluster-wise p-value thresholds.

- FS_HOME:

  FreeSurfer home directory.

- verbose:

  Logical.

## Value

The (possibly reduced) number of cores to use, see `check_cores()`.

## Details

`mcz_thr` is validated differently depending on the method(s) requested.
`"mcz"` can only use the thresholds FreeSurfer ships Monte Carlo
simulation tables for, so it is restricted to that set. `"rft"` passes
the threshold straight to `mri_surfcluster --thmin` as a continuous
\\-\log\_{10}(p)\\ value, so any value in \[10, 50\] is allowed there.

## Author

Serena Defina, 2026.
