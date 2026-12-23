# Spatial correlation between two maps

How similar two maps are, vertex by vertex: the correlation of their
values over the vertices where both are finite, per hemisphere and over
both. Use it to ask, for example, whether a term has the same spatial
pattern in two models or two samples.

## Usage

``` r
vw_corr(
  a,
  b,
  method = c("pearson", "spearman"),
  mask = c("cortex", "none"),
  label_a = "a",
  label_b = "b",
  verbose = TRUE
)
```

## Arguments

- a, b:

  The two maps. Each is a `list(lh = , rh = )` whose elements are
  numeric vectors or paths of `.mgh` files (e.g. one element of
  [`get_maps()`](https://seredef.github.io/verywise/reference/get_maps.md)),
  or a single vector or path. A single path is assigned to the
  hemisphere its file name starts with; a single vector is treated as
  one hemisphere.

- method:

  `"pearson"` (default) or `"spearman"`.

- mask:

  `"cortex"` (default) leaves out the vertices of the medial wall, which
  are not analysed and would otherwise count as matching values;
  `"none"` uses every vertex. With `"cortex"` the hemisphere of each map
  must be known: give the maps as `list(lh = , rh = )` or as `lh.`/`rh.`
  file paths.

- label_a, label_b:

  Names of the two maps in the printed summary.

- verbose:

  Logical. Print the summary (default `TRUE`).

## Value

A named numeric vector, the correlation for `lh`, `rh` and `both` (`NA`
where a hemisphere is missing), with attribute `n`, the number of
vertices each is computed over.

## Details

There is no p-value on purpose. Neighbouring vertices are not
independent (the maps are smooth), so the usual test of a correlation,
which assumes as many independent observations as vertices, would make
almost any correlation "significant". A spatial permutation ("spin")
test is needed for that.

## See also

[`vw_overlap()`](https://seredef.github.io/verywise/reference/vw_overlap.md)
for cluster maps, and `vignette("08-inspect-results")`.

## Examples

``` r
if (FALSE) { # dir.exists("path/to/results")
b <- get_maps("path/to/results", "coef", term = "age",
              model = c("agesqr", "sexint"), measure = "area")
vw_corr(b$`agesqr/age`, b$`sexint/age`)
}
```
