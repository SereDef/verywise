# Find connected clusters of vertices on a surface mesh

Labels the connected components formed by the non-zero entries of `x`,
given the mesh adjacency in `edges`. This is the one place in `verywise`
where cluster labelling happens, so that the implementation can be
swapped without touching the statistics built on top of it.

## Usage

``` r
vw_clusters(x, edges, n_verts = length(x))
```

## Arguments

- x:

  Numeric or logical vector, one value per vertex. Non-zero (and
  non-`NA`) entries are "in the mask" and can form clusters.

- edges:

  Two-column integer matrix of mesh edges, see
  [`get_mesh_edges()`](https://seredef.github.io/verywise/reference/get_mesh_edges.md).

- n_verts:

  Total number of vertices. Defaults to `length(x)`.

## Value

A `list` with

- `label`:

  Integer vector of length `n_verts`: the cluster number of each vertex,
  or `0` for vertices not in any cluster.

- `size`:

  Integer vector of cluster sizes (in vertices), indexed by cluster
  number.

- `edges`:

  The subset of `edges` with both endpoints in the mask. Because masks
  shrink as a threshold rises, this can be fed back in as `edges` at the
  next, higher threshold, which is what makes
  [`vw_tfce()`](https://seredef.github.io/verywise/reference/vw_tfce.md)
  progressively cheaper.

## Details

Uses
[`igraph::components()`](https://r.igraph.org/reference/components.html),
which is why igraph is a suggested dependency.

The graph is built with an explicit vertex count, so vertices with an
index above the highest surviving edge still get a label. Building it
from the edge list alone silently truncates the labelling, which is a
nasty failure mode: it depends on the data (which edges happen to
survive) rather than on the mesh, so it comes and goes between
thresholds.

Vertices outside the mask are isolated before labelling, so a returned
cluster never mixes masked and unmasked vertices, and `size` counts only
in-mask vertices.

## See also

[`vw_tfce()`](https://seredef.github.io/verywise/reference/vw_tfce.md),
[`get_mesh_edges()`](https://seredef.github.io/verywise/reference/get_mesh_edges.md).

## Author

Serena Defina, 2026.

## Examples

``` r
# A tiny mesh: 1-2-3 form a triangle, 5-6 are joined, 4 and 7 are isolated
edges <- cbind(c(1L, 2L, 1L, 5L), c(2L, 3L, 3L, 6L))
cl <- vw_clusters(c(1, 1, 1, 0, 1, 1, 1), edges, n_verts = 7)
cl$label # 1 1 1 0 2 2 3
#> [1] 1 1 1 0 2 2 3
cl$size  # 3 2 1
#> [1] 3 2 1
```
