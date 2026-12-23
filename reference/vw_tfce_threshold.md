# Re-threshold a TFCE result at a different p-value

Rebuilds the TFCE cluster map at a new family-wise error threshold from
the corrected p-value map of the original run (`.tfce.p.mgh`). No models
are refitted and no permutations are redrawn, so this is immediate.

## Usage

``` r
vw_tfce_threshold(
  res_dir,
  hemi,
  measure,
  term,
  p = 0.025,
  fs_template = "fsaverage",
  FS_HOME = Sys.getenv("FREESURFER_HOME"),
  write = TRUE,
  verbose = TRUE
)
```

## Arguments

- res_dir:

  Directory holding the results, i.e. the `outp_dir` of the original
  analysis.

- hemi:

  Hemisphere: `"lh"` or `"rh"`.

- measure:

  Brain surface measure, e.g. `"thickness"`.

- term:

  Name of the corrected model term.

- p:

  New family-wise error threshold. Default: 0.025 (0.05 across two
  hemispheres, see
  [`tfce_control()`](https://seredef.github.io/verywise/reference/tfce_control.md)).

- fs_template, FS_HOME:

  Needed to load the mesh adjacency, see
  [`get_mesh_edges()`](https://seredef.github.io/verywise/reference/get_mesh_edges.md).

- write:

  Logical. Whether to overwrite the `.tfce.sig.ocn.mgh` cluster map on
  disk. Default: `TRUE`.

- verbose:

  Logical. Default: `TRUE`.

## Value

Invisibly, a `list` with the new cluster `label` vector and a
per-cluster summary.

## Details

Only the cluster map depends on `p`: the TFCE statistic and its
corrected p-value per vertex are properties of the permutation null, not
of the threshold. So re-thresholding is just "which vertices have
`tfce.p <= p`, and how do they group into clusters". The cluster summary
is built as in the model summary (peak at the largest \|t\|, and the
number of vertices with `maxt.p <= p`), from the `.coef.mgh`, `.se.mgh`
and `.maxt.p.mgh` maps. The saved permutation null (`.tfce.perm.rds`,
written with `save_optional_cluster_info = TRUE`) is not needed.

## See also

[`tfce_control()`](https://seredef.github.io/verywise/reference/tfce_control.md),
[`vw_tfce()`](https://seredef.github.io/verywise/reference/vw_tfce.md).

## Author

Serena Defina, 2026.

## Examples

``` r
if (FALSE) {
# After a run with mtc = "tfce" and tfce_control(terms = "age")
vw_tfce_threshold(res_dir = "path/to/results", hemi = "lh",
                  measure = "thickness", term = "age", p = 0.01)
}
```
