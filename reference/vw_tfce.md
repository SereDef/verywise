# Threshold-free cluster enhancement of a statistic map

Computes the TFCE statistic at every vertex: the cluster-extent support
for that vertex, integrated over all thresholds, rather than evaluated
at one arbitrary cluster-forming threshold.

\$\$TFCE(v) = \int e(h)^E \\ h^H \\ dh\$\$

where \\e(h)\\ is the size of the cluster containing vertex \\v\\ when
the map is thresholded at height \\h\\. The size is a number of
vertices, not a surface area (PALM uses the area). This does not affect
the validity of the permutation test, but it makes clusters in densely
sampled regions of the template mesh count a little more.

## Usage

``` r
vw_tfce(
  stat,
  edges,
  n_verts = length(stat),
  E = 1,
  H = 2,
  dh = NULL,
  n_steps = 100,
  tail = 2
)
```

## Arguments

- stat:

  Numeric vector of vertex-wise statistics (typically t-values).

- edges:

  Two-column integer matrix of mesh edges, see
  [`get_mesh_edges()`](https://seredef.github.io/verywise/reference/get_mesh_edges.md).

- n_verts:

  Total number of vertices. Defaults to `length(stat)`.

- E:

  Cluster-extent exponent. Default: 1.

- H:

  Height exponent. Default: 2.

- dh:

  Integration step (threshold increment). `NULL` (default) uses
  `max(abs(stat)) / n_steps` of the map itself, as PALM does.
  Alternatively, a fixed positive number. Either way, apply the same
  *rule* to the observed map and to every permuted map: the permutation
  maxima are then exchangeable and the test is exact.

- n_steps:

  Number of integration steps when `dh = NULL`. Default: 100.

- tail:

  `2` for a two-sided statistic (default), `1` for positive only, `-1`
  for negative only.

## Value

A numeric vector of length `n_verts`.

## Details

The defaults `E = 1, H = 2` are the convention for surface
(2-dimensional) data, as opposed to `E = 0.5, H = 2` for 3-dimensional
volumes.

The default `dh` scales with the map, so TFCE values from different maps
are integrated over different grids. This is valid for permutation
inference (the same rule is applied to every map), and the error it adds
to each map's integral is small with 100 steps.

The `dh` factor is included in the sum, making the result an actual
approximation of the integral above, so TFCE values are comparable
across runs. Omitting it (as some implementations do) only rescales the
map, which is harmless for ranking vertices within one analysis but
makes the numbers meaningless on their own.

With `tail = 2`, positive and negative excursions are enhanced
separately and the signed results added, so the output keeps the sign of
the input and a two-sided null uses `max|TFCE|`.

Non-finite statistics are treated as "not in any cluster".

## References

Smith, S.M. and Nichols, T.E. (2009). Threshold-free cluster
enhancement: addressing problems of smoothing, threshold dependence and
localisation in cluster inference. *NeuroImage*, 44(1), 83-98.

## See also

[`vw_clusters()`](https://seredef.github.io/verywise/reference/vw_clusters.md),
[`tfce_control()`](https://seredef.github.io/verywise/reference/tfce_control.md),
[`vw_tfce_threshold()`](https://seredef.github.io/verywise/reference/vw_tfce_threshold.md).

## Author

Serena Defina, 2026.

## Examples

``` r
edges <- get_mesh_edges("fsaverage3", "lh", verbose = FALSE)
set.seed(1)
tmap <- rnorm(642)
tfce <- vw_tfce(tmap, edges)
range(tfce)
#> [1] -16.95459  20.31048
```
