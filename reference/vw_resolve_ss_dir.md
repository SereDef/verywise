# Resolve where the super-subject matrix should live

Implements the `save_ss` argument of the `run_*` functions: `TRUE` keeps
the matrix in `<outp_dir>/ss`, a character string is treated as a
(created if needed) directory, and `FALSE` keeps it in `<outp_dir>/ss`
only for the duration of the analysis.

## Usage

``` r
vw_resolve_ss_dir(save_ss, outp_dir)
```

## Arguments

- save_ss:

  Logical or character, see
  [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md).

- outp_dir:

  Output directory of the analysis.

## Value

A `list` with the `dir` to use and a logical `save` telling the caller
whether the directory should be kept (if not, the caller is responsible
for deleting it on exit).

## Author

Serena Defina, 2026.
