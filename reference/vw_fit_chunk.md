# Fit one chunk of vertices, one model at a time

The inner loop shared by the "one model per vertex" pipelines
([`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md),
[`run_vw_slowlmm()`](https://seredef.github.io/verywise/reference/run_vw_slowlmm.md)
and
[`run_voxw_lmm()`](https://seredef.github.io/verywise/reference/run_voxw_lmm.md)):
for every vertex in `chunk` it extracts the brain data, fits the
model(s) through `fit_fun`, pools the results across imputed datasets
with
[`vw_pool()`](https://seredef.github.io/verywise/reference/vw_pool.md),
logs any errors or warnings and writes the statistics into their
file-backed containers.

Vertices whose model failed are logged and skipped, so they keep the
initial values of the output containers (`NA` for estimates, 1 for
p-values).

## Usage

``` r
vw_fit_chunk(
  chunk,
  chunk_seq,
  brain_data,
  fit_fun,
  fbms,
  m,
  n_terms,
  cov_eff = NULL,
  log_file,
  progress_file,
  verbose = TRUE
)
```

## Arguments

- chunk:

  Integer vector of vertex indices, an element of `chunk_seq`.

- chunk_seq:

  The full list of chunks, see
  [`make_chunk_sequence()`](https://seredef.github.io/verywise/reference/make_chunk_sequence.md).

- brain_data:

  An
  [bigstatsr::FBM](https://privefl.github.io/bigstatsr/reference/FBM-class.html)
  with one column per vertex.

- fit_fun:

  A function of a single argument (the vertex data) returning a list of
  per-dataset model outputs, i.e. the `out_stats` input of
  [`vw_pool()`](https://seredef.github.io/verywise/reference/vw_pool.md).

- fbms:

  The output containers, see
  [`vw_build_output_fbms()`](https://seredef.github.io/verywise/reference/vw_build_output_fbms.md).

- m:

  Number of (imputed) datasets.

- n_terms:

  Number of (fixed effect) model terms.

- cov_eff:

  Optional pair of term indices whose covariance is extracted.

- log_file:

  Path of the file collecting model fitting issues.

- progress_file:

  Path of the file collecting progress updates.

- verbose:

  Logical.

## Value

`NULL`, invisibly. Called for its side effects on `fbms`.

## Author

Serena Defina, 2026.
