# Apply threshold-free cluster enhancement to a fitted model

The TFCE post-processing step of
[`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md).
For each requested term it builds a permutation null, enhances the
observed statistic map, and writes family-wise error corrected p-value
maps and a cluster map.

## Usage

``` r
vw_tfce_correct(
  out,
  ss,
  model_template,
  fixed_terms,
  control,
  good_verts,
  chunk_seq,
  edges,
  result_path,
  n_verts,
  n_cores = 1,
  seed = 3108,
  verbose = TRUE
)
```

## Arguments

- out:

  The named list of result containers, see
  [`vw_build_output_fbms()`](https://seredef.github.io/verywise/reference/vw_build_output_fbms.md).

- ss:

  The super-subject
  [bigstatsr::FBM](https://privefl.github.io/bigstatsr/reference/FBM-class.html).

- model_template:

  A `vw_lm_template`, see
  [`precompile_lm()`](https://seredef.github.io/verywise/reference/precompile_lm.md).

- fixed_terms:

  Character vector of design-matrix column names.

- control:

  A `vw_tfce_control` object, see
  [`vw_tfce_control()`](https://seredef.github.io/verywise/reference/vw_tfce_control.md).

- good_verts:

  Integer vector of the vertices that were analysed.

- chunk_seq:

  List of vertex chunks, see
  [`make_chunk_sequence()`](https://seredef.github.io/verywise/reference/make_chunk_sequence.md).

- edges:

  Mesh adjacency, see
  [`vw_mesh_edges()`](https://seredef.github.io/verywise/reference/vw_mesh_edges.md).

- result_path:

  Base path of the output files.

- n_verts:

  Number of vertices in the template.

- n_cores, seed:

  Parallel processing settings.

- verbose:

  Logical.

## Value

A `list` with the updated `out`, a per-term `results` summary and the
`info` actually used (for the yaml output).

## Details

Per term, in order:

1.  draw `nperm` permutations and pre-compute the Freedman-Lane reduced
    model
    ([`vw_fl_reduced()`](https://seredef.github.io/verywise/reference/vw_fl_reduced.md));

2.  sweep the super-subject matrix **once**, filling a transient `nperm`
    x `n_verts` file-backed matrix of permuted t-maps
    ([`vw_perm_tmaps()`](https://seredef.github.io/verywise/reference/vw_perm_tmaps.md));

3.  enhance each permuted map and keep only its maximum, giving the null
    distributions of `max|TFCE|` and `max|t|`;

4.  compare the observed maps against those nulls
    ([`vw_perm_pvalue()`](https://seredef.github.io/verywise/reference/vw_perm_pvalue.md)).

The permuted t-maps are buffered on disk because TFCE needs a *whole*
map before it can cluster anything, while the model is solved chunk by
chunk to keep memory bounded. Buffering costs `nperm * n_verts * 4`
bytes (about 650 MB at `nperm = 1000` on `fsaverage`) and is removed on
exit. The alternative, re-reading the brain data once per permutation,
would multiply disk traffic by `nperm`.

The same permutations also give a `max|t|` null essentially for free, so
a vertex-wise family-wise error map is written alongside the TFCE one.
It needs no cluster assumptions at all, but is less sensitive to
spatially extended effects.

## See also

[`vw_tfce()`](https://seredef.github.io/verywise/reference/vw_tfce.md),
[`vw_tfce_control()`](https://seredef.github.io/verywise/reference/vw_tfce_control.md),
[`vw_tfce_threshold()`](https://seredef.github.io/verywise/reference/vw_tfce_threshold.md).

## Author

Serena Defina, 2026.
