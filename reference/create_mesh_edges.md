# Save the mesh edge list of a FreeSurfer template

Generator for the edge lists distributed with `verywise` in
`inst/extdata/mesh_edges`. This is the companion of
[`create_cortex_mask()`](https://seredef.github.io/verywise/reference/create_cortex_mask.md):
it is not called at run time, only when the shipped files need
regenerating (e.g. for a new template, or a new FreeSurfer release).

## Usage

``` r
create_mesh_edges(
  freesurfer_home = "",
  fs_template = "fsaverage3",
  hemi = c("lh", "rh"),
  surf = "white",
  outp_path = getwd()
)
```

## Arguments

- freesurfer_home:

  Path to the FreeSurfer installation.

- fs_template:

  One of `"fsaverage"` (163842 vertices), `"fsaverage6"` (40962),
  `"fsaverage5"` (10242), `"fsaverage4"` (2562), `"fsaverage3"` (642).

- hemi:

  `"lh"` or `"rh"`.

- surf:

  Surface to take the topology from. Default `"white"`; any surface of
  the same template has the same topology.

- outp_path:

  Directory to write the `.rds` file into.

## Value

Invisibly, the path written.

## Details

Edges are derived from the mesh faces and de-duplicated, see
`.faces_to_edges()`. The Euler characteristic is checked as a sanity
test: a closed triangulated surface must satisfy \\V - E + F = 2\\,
which catches a mis-parsed or non-manifold mesh.

## See also

[`vw_mesh_edges()`](https://seredef.github.io/verywise/reference/vw_mesh_edges.md),
which reads these files.

## Author

Serena Defina, 2026.
