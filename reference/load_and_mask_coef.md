# Load and threshold coefficient maps

Loads a vertex-wise coefficient map from a specified results directory
and generates a significance mask based on a threshold method (e.g.,
Cluster-Wise Significance, FDR, uncorrected p-values, or an absolute
numeric threshold).

## Usage

``` r
load_and_mask_coef(hemi, measure, stack, res_dir, threshold)
```

## Arguments

- hemi:

  Hemisphere identifier (`"lh"` or `"rh"`).

- measure:

  The morphological measure (e.g., `"thickness"`, `"area"`).

- stack:

  The stack or contrast identifier.

- res_dir:

  Path to the directory containing the `.mgh` results files.

- threshold:

  The threshold criteria. Can be:

  - `"cws"` for cluster-wise significance, using whichever cluster map
    is present in `res_dir`;

  - `"cws_mcz"` or `"cws_rft"` to select a specific cluster-wise
    correction method, when a run produced several (see the `mtc`
    argument of
    [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md));

  - a string expression like `"fdr < 0.05"` or `"p < 0.01"`;

  - `"tfce < 0.05"` or `"maxt < 0.05"` for the permutation-based
    family-wise error maps written by `mtc = "tfce"`;

  - a numeric absolute value;

  - `NULL` for no thresholding.

## Value

A named list containing:

- `coef`: The numeric vector of loaded coefficients.

- `mask`: A logical vector indicating significant vertices, or `NULL`.
