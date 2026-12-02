# Build (or re-use) the super-subject matrix

Dispatches to
[`build_supersubject()`](https://seredef.github.io/verywise/reference/build_supersubject.md)
when no super-subject file was found in `subj_dir`, and to
[`subset_supersubject()`](https://seredef.github.io/verywise/reference/subset_supersubject.md)
when one was (see `check_ss_exists()`).

## Usage

``` r
vw_get_supersubject(
  subj_dir,
  ss_file,
  folder_ids,
  ss_dir,
  save_ss,
  measure,
  hemi,
  fs_template,
  n_cores,
  fwhm,
  tolerate_surf_not_found,
  verbose = TRUE
)
```

## Arguments

- subj_dir:

  FreeSurfer (or super-subject) data directory.

- ss_file:

  Name of an existing super-subject `.rds` file, or `NULL`.

- folder_ids:

  Character vector of subject directory names.

- ss_dir, save_ss:

  Where to put the matrix and whether to keep it, see
  [`vw_resolve_ss_dir()`](https://seredef.github.io/verywise/reference/vw_resolve_ss_dir.md).

- measure, hemi, fs_template:

  Brain surface measure, hemisphere and template.

- n_cores:

  Number of CPU cores.

- fwhm:

  Smoothing kernel of the input surface files.

- tolerate_surf_not_found:

  Number of missing surface files tolerated.

- verbose:

  Logical.

## Value

A
[bigstatsr::FBM](https://privefl.github.io/bigstatsr/reference/FBM-class.html)
with one row per observation and one column per vertex.

## Author

Serena Defina, 2026.
