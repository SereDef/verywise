# Load the phenotype data and transform it into a list of data.frames

Reads the phenotype from file (when `pheno` is a path), normalizes
single and multiply imputed inputs into a `list` of `data.frame`s (see
[`imp2list()`](https://seredef.github.io/verywise/reference/imp2list.md))
and validates it against the model formula.

## Usage

``` r
vw_load_pheno(pheno, formula, folder_id = "folder_id", verbose = TRUE)
```

## Arguments

- pheno:

  A `data.frame`, a (list of) imputed dataset(s), or a file path.

- formula:

  The model formula.

- folder_id:

  Name of the column holding the subject directory names, or `NULL` to
  skip the `check_data_list()` validation (used by pipelines that do not
  read FreeSurfer directories).

- verbose:

  Logical.

## Value

A `list` of `data.frame`s.

## Author

Serena Defina, 2026.
