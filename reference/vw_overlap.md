# Overlap between two cluster maps

How much two sets of significant clusters overlap, as the Dice
coefficient (2\|A ∩ B\| / (\|A\| + \|B\|): 0 when they share no vertex,
1 when they are the same vertices), per hemisphere and over both. Any
non-zero value counts as "in a cluster", so it works with any
`.sig.ocn.mgh` cluster map, from any correction, or with a logical mask.

## Usage

``` r
vw_overlap(a, b, label_a = "a", label_b = "b", verbose = TRUE)
```

## Arguments

- a, b:

  The two maps. Each is a `list(lh = , rh = )` whose elements are
  numeric vectors or paths of `.mgh` files (e.g. one element of
  [`get_maps()`](https://seredef.github.io/verywise/reference/get_maps.md)),
  or a single vector or path. A single path is assigned to the
  hemisphere its file name starts with; a single vector is treated as
  one hemisphere.

- label_a, label_b:

  Names of the two maps in the printed summary.

- verbose:

  Logical. Print the summary (default `TRUE`).

## Value

A named numeric vector, the Dice coefficient for `lh`, `rh` and `both`
(`NA` where a hemisphere is missing, or neither map has any cluster),
with attributes `jaccard` (\|A ∩ B\| / \|A ∪ B\|, likewise) and
`counts`, a matrix of the number of vertices in `a`, in `b` and in both.

## See also

[`vw_corr()`](https://seredef.github.io/verywise/reference/vw_corr.md)
for maps of values, and `vignette("08-inspect-results")`.

## Examples

``` r
if (FALSE) { # dir.exists("path/to/results")
cl <- get_maps("path/to/results", "mcz.clusters", term = "age",
               model = c("agesqr", "sexint"), measure = "area")
vw_overlap(cl$`agesqr/age`, cl$`sexint/age`)
}
```
