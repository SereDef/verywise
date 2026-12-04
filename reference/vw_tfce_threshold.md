# Re-threshold a TFCE result at a different p-value

Rebuilds the TFCE cluster map at a new family-wise error threshold,
using the permutation null saved by the original run. No models are
refitted and no permutations are redrawn, so this is immediate.

## Usage

``` r
vw_tfce_threshold(
  res_dir,
  hemi,
  measure,
  term,
  p = 0.05,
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

  New family-wise error threshold. Default: 0.05.

- fs_template, FS_HOME:

  Needed to load the mesh adjacency, see
  [`vw_mesh_edges()`](https://seredef.github.io/verywise/reference/vw_mesh_edges.md).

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
`tfce_p <= p`, and how do they group into clusters".

## See also

[`vw_tfce_correct()`](https://seredef.github.io/verywise/reference/vw_tfce_correct.md),
[`vw_tfce_control()`](https://seredef.github.io/verywise/reference/vw_tfce_control.md).

## Author

Serena Defina, 2026.

## Examples

``` r
if (FALSE) {
# After a run with mtc = "tfce" and vw_tfce_control(terms = "age")
vw_tfce_threshold(res_dir = "path/to/results", hemi = "lh",
                  measure = "thickness", term = "age", p = 0.01)
}
```
