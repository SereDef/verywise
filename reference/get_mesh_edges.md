# Vertex adjacency (edge list) of a FreeSurfer surface template

Returns the unique edges of a FreeSurfer surface mesh, i.e. which pairs
of vertices are direct neighbours. This is what
[`vw_clusters()`](https://seredef.github.io/verywise/reference/vw_clusters.md)
needs to find connected clusters of vertices, and hence what drives
threshold-free cluster enhancement (see
[`vw_tfce()`](https://seredef.github.io/verywise/reference/vw_tfce.md)).

The edge list only depends on the template and hemisphere, never on the
data, so the first call per template parses the FreeSurfer surface file
and caches the result; later calls (and later R sessions) read the
cache.

## Usage

``` r
get_mesh_edges(
  fs_template = "fsaverage",
  hemi = c("lh", "rh"),
  FS_HOME = Sys.getenv("FREESURFER_HOME"),
  surf = "white",
  cache_dir = tools::R_user_dir("verywise", "cache"),
  verbose = TRUE
)
```

## Arguments

- fs_template:

  Character string specifying the FreeSurfer template, see
  [`count_vertices()`](https://seredef.github.io/verywise/reference/count_vertices.md).
  Default: `"fsaverage"`.

- hemi:

  Character string: `"lh"` or `"rh"`.

- FS_HOME:

  Character string specifying the FreeSurfer home directory. Defaults to
  the `FREESURFER_HOME` environment variable.

- surf:

  Character string naming the surface file to read the topology from.
  Default: `"white"`. Note that *any* surface of the same template has
  the same topology, so this only matters if `white` is missing.

- cache_dir:

  Directory used to cache the parsed edge list. Default:
  `tools::R_user_dir("verywise", "cache")`. Pass `NULL` to disable
  caching.

- verbose:

  Logical. Default: `TRUE`.

## Value

An integer matrix with two columns and one row per edge, holding 1-based
vertex indices.

## Details

Edges are derived from the mesh faces: every triangle contributes three
edges, which are then de-duplicated (each edge is shared by two
triangles). Each row is sorted so that the lower vertex index comes
first, and the rows are sorted, which makes the result deterministic.

Reading FreeSurfer's binary surface format needs the freesurferformats
package, which is only a *suggested* dependency: edge lists for the
small `fsaverage3` template are shipped with `verywise` (in
`inst/extdata`) and are returned without needing either FreeSurfer or
`freesurferformats`.

## Caching

Every other template is parsed on **first use** and then cached, as
`<cache_dir>/<hemi>.<fs_template>.edges.rds`. With the default
`cache_dir` that is

    tools::R_user_dir("verywise", "cache")

which is a per-user, per-machine directory that persists across R
sessions. So the first TFCE run at a given template pays a one-off delay
(a few seconds for `fsaverage`, reading ~327k faces) and later runs do
not.

The cache holds nothing but mesh topology, which depends only on the
template and hemisphere, so it is **safe to delete** at any time – it is
simply rebuilt. Pass `cache_dir = NULL` to skip it entirely (useful on a
read-only filesystem), or a path of your own to put it elsewhere, e.g.
somewhere shared between users of the same cluster.

## See also

[`vw_clusters()`](https://seredef.github.io/verywise/reference/vw_clusters.md),
[`vw_tfce()`](https://seredef.github.io/verywise/reference/vw_tfce.md).

## Author

Serena Defina, 2026.

## Examples

``` r
# fsaverage3 edge lists ship with the package, so this needs no FreeSurfer
edges <- get_mesh_edges("fsaverage3", "lh", verbose = FALSE)
head(edges)
#>      [,1] [,2]
#> [1,]    1  163
#> [2,]    1  165
#> [3,]    1  193
#> [4,]    1  219
#> [5,]    1  245
#> [6,]    2  229
nrow(edges) # 1920 edges for 642 vertices
#> [1] 1920
```
