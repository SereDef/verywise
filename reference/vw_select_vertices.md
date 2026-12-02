# Select the vertices to analyze and split them into chunks

Combines the cortical mask (see
[`mask_cortex()`](https://seredef.github.io/verywise/reference/mask_cortex.md))
with a check for vertices that contain 0 values (see
[`fbm_col_has_0()`](https://seredef.github.io/verywise/reference/fbm_col_has_0.md)),
then splits the surviving vertices into chunks for (parallel)
processing.

## Usage

``` r
vw_select_vertices(
  ss,
  hemi,
  fs_template,
  apply_cortical_mask = TRUE,
  chunk_size = 1000,
  verbose = TRUE
)
```

## Arguments

- ss:

  The super-subject
  [bigstatsr::FBM](https://privefl.github.io/bigstatsr/reference/FBM-class.html).

- hemi, fs_template:

  Hemisphere and FreeSurfer template.

- apply_cortical_mask:

  Logical, whether to exclude non-cortical vertices.

- chunk_size:

  Number of vertices per chunk.

- verbose:

  Logical.

## Value

A `list` with the `good_verts` indices, the `chunk_seq` list of chunks
(see
[`make_chunk_sequence()`](https://seredef.github.io/verywise/reference/make_chunk_sequence.md))
and the total number of vertices `n_verts` in the template.

## Author

Serena Defina, 2026.
