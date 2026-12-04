# Family-wise error p-values from a permutation null

Compares an observed map against the distribution of the maximum
statistic across permutations, giving a family-wise error corrected
p-value per vertex.

## Usage

``` r
vw_perm_pvalue(observed, null_max)
```

## Arguments

- observed:

  Numeric vector of observed statistics, one per vertex.

- null_max:

  Numeric vector of length `nperm`: the maximum (absolute) statistic in
  each permuted map.

## Value

A numeric vector of p-values, one per vertex.

## Details

Uses the \\(1 + r) / (1 + n)\\ convention: a vertex more extreme than
every permutation gets \\1 / (nperm + 1)\\, never exactly 0. Dividing
the plain count by `nperm` instead would report p = 0, claiming more
confidence than `nperm` permutations can support.

## References

Phipson, B. and Smyth, G.K. (2010). Permutation p-values should never be
zero. *Statistical Applications in Genetics and Molecular Biology*,
9(1).

## Author

Serena Defina, 2026.
