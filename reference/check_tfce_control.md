# Validate the TFCE settings before a long run starts

Checks that a `tfce_control` object is usable *before* the models are
fitted: that the terms were named, and that the two suggested packages
and the mesh adjacency a permutation run needs are actually available.

Failing here costs seconds. Failing after the model fitting step would
throw away however long that took.

## Usage

``` r
check_tfce_control(
  tfce_control,
  fs_template,
  hemi,
  FS_HOME = Sys.getenv("FREESURFER_HOME"),
  verbose = TRUE
)
```

## Arguments

- tfce_control:

  A `vw_tfce_control` object, see
  [`vw_tfce_control()`](https://seredef.github.io/verywise/reference/vw_tfce_control.md),
  or `NULL`.

- fs_template, hemi, FS_HOME:

  Passed to
  [`vw_mesh_edges()`](https://seredef.github.io/verywise/reference/vw_mesh_edges.md)
  to confirm the mesh can be read (and to warm its cache).

- verbose:

  Logical.

## Value

The validated `vw_tfce_control` object.

## Author

Serena Defina, 2026.
