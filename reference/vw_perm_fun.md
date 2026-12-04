# Build the function that produces permuted t-maps for a chunk

Returns a closure `function(Y, chunk)` giving the t-statistic of the
tested term under every permutation, for one chunk of vertices. This is
the only part of the TFCE machinery that depends on the model, so
[`vw_tfce_correct()`](https://seredef.github.io/verywise/reference/vw_tfce_correct.md)
takes it as an argument rather than branching on the model type itself
(the same pattern as `fit_fun` in
[`vw_fit_chunk()`](https://seredef.github.io/verywise/reference/vw_fit_chunk.md)).

## Usage

``` r
vw_perm_fun(template, k, perm, mfit = NULL, ...)
```

## Arguments

- template:

  A `vw_lm_template` or `vw_fastlmm_template`.

- k:

  Integer index of the design-matrix column being tested.

- perm:

  The output of
  [`vw_perm_matrix()`](https://seredef.github.io/verywise/reference/vw_perm_matrix.md)
  or
  [`vw_perm_blocks()`](https://seredef.github.io/verywise/reference/vw_perm_blocks.md).

- mfit:

  The model fit statistics container, used by the mixed model to read
  the unpermuted variance ratio of each vertex.

- ...:

  Passed to the methods.

## Value

A function of `(Y, chunk)` returning an `nperm` x `ncol(Y)` matrix of
t-statistics.

## Author

Serena Defina, 2026.
