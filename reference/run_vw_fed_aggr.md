# Run federated aggregation for vertex-wise distributed LMM

Performs the aggregation step of a privacy-preserving federated linear
mixed model (LMM) on vertex-wise neuroimaging data. This function never
sees raw participant data — it operates entirely on pre-computed
sufficient statistics (site payloads) uploaded by each site. It fits a
random-intercept LMM with a single shared variance component ratio
\\\lambda = \sigma_b^2 / \sigma\_\varepsilon^2\\, selected via a 1-D
profile likelihood grid search (rather than iterative site
communication).

## Usage

``` r
run_vw_fed_aggr(
  site_names,
  formula,
  inpt_dir,
  outp_dir = NULL,
  hemi = c("lh", "rh"),
  fs_template = "fsaverage",
  seed = 3108,
  n_cores = 1,
  chunk_size = 1000,
  REML = TRUE,
  mtc = "fdr",
  lambda_search = NULL,
  chol_tol = 1e-12,
  ridge = 0,
  verbose = TRUE
)
```

## Arguments

- site_names:

  Character vector of site identifiers. Each site must have a
  corresponding `<site>.tar.gz` archive in `inpt_dir`.

- formula:

  A two-sided [`formula`](https://rdrr.io/r/stats/formula.html)
  specifying the fixed effects. The LHS names the surface measure (e.g.
  `thickness ~ age + sex`).

- inpt_dir:

  Character. Directory containing the site payload archives.

- outp_dir:

  Character or `NULL`. Directory for output FBM backing files. Defaults
  to `inpt_dir` if `NULL`.

- hemi:

  Character. Hemisphere: `"lh"` (default) or `"rh"`.

- fs_template:

  Character. FreeSurfer template surface used for the cortical mask
  (e.g. `"fsaverage"`, `"fsaverage5"`). Default: `"fsaverage"`.

- seed:

  Integer. Random seed passed to the parallel backend for
  reproducibility. Default: `3108`.

- n_cores:

  Integer. Number of parallel workers. `1` (default) runs sequentially;
  values `> 1` use doParallel.

- chunk_size:

  Integer. Number of vertices processed per parallel job. Larger values
  are faster but use more memory. Default: `1000`.

- REML:

  Logical. If `TRUE` (default), use restricted maximum likelihood
  (REML); otherwise use ML.

- mtc:

  Character vector: multiple testing correction strategy. Only `"fdr"`
  (the default) is available here, see Details.

- lambda_search:

  Settings for the variance-ratio (\\\lambda = \tau^2/\sigma^2\\)
  search: a
  [`vw_lambda_search`](https://seredef.github.io/verywise/reference/vw_lambda_search.md)
  object, a named `list` of its arguments (`grid`, `n_refine`,
  `n_refine_rounds`), or `NULL` (default) for the defaults. See Details.

- chol_tol:

  Numeric. Minimum diagonal pivot in the Cholesky factor below which a
  \\\lambda\\ value is rejected as numerically singular. Default:
  `1e-12`.

- ridge:

  Numeric. Ridge penalty added to the diagonal of \\A(\lambda)\\ before
  factorisation. Use a small positive value (e.g. `1e-6`) when
  predictors are near-collinear. Default: `0` (no regularisation).

- verbose:

  Logical. Whether to print progress messages. Default: `TRUE`.

## Value

A named list of four
[`FBM`](https://privefl.github.io/bigstatsr/reference/FBM-class.html)
objects. Columns are vertices throughout.

- `coef`:

  \\p \times V\\ matrix of fixed-effect estimates \\\hat\beta\\.

- `se`:

  \\p \times V\\ matrix of standard errors.

- `p`:

  \\p \times V\\ matrix of two-sided p-values (t-distribution, `df`
  degrees of freedom).

- `mfit`:

  Fit statistics, one row per entry of `FASTLMM_FIT_STATS`: the variance
  ratio \\\hat\lambda\\, the ICC, \\\hat\sigma^2\_\varepsilon\\,
  \\\hat\tau^2\\ and the AIC. The same five statistics
  [`run_vw_fastlmm`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
  reports.

The maps are also written as `.mgh` files in `outp_dir`, alongside
`<hemi>.<measure>.model.summary.yml`.

## Details

**Model structure.** The covariance matrix is assumed to follow \$\$V =
\sigma\_\varepsilon^2 (I + \lambda Z Z^\top)\$\$ where \\Z\\ is a
block-diagonal indicator of site membership. Under this structure, the
Sherman–Morrison–Woodbury identity reduces the \\N \times N\\ inverse to
site-level rank-1 updates, making the algorithm \\O(K p^2)\\ rather than
\\O(N^3)\\.

**Grid search.** For each candidate \\\lambda\\, the function
reconstructs the global Hessian \\A(\lambda) = X^\top V^{-1} X\\ and its
Cholesky factor, then computes the profile (RE)ML log-likelihood per
vertex in chunks. The \\\lambda\\ that maximises the log-likelihood is
selected independently for each vertex, and then **refined off the
grid**: the winner is bracketed between its two neighbours and the
bracket narrowed. Without this step the variance components carry the
discretisation error of the grid, which is what happened before version
1.3.10.

**Tuning the variance-ratio search.** The defaults need no attention in
normal use. `lambda_search` groups the three knobs that change them:


    # Grid only, no refinement (the behaviour before version 1.3.10)
    lambda_search = vw_lambda_search(n_refine_rounds = 0)

    # A plain named list works too, and is completed with the defaults
    lambda_search = list(grid = seq(0, 5, by = 0.01))

`grid` is the coarse pass that locates the optimum; `n_refine` is how
many points each refinement round places inside the winning bracket, and
`n_refine_rounds` how many times that narrowing repeats. Precision is
multiplicative in the rounds while the cost is only additive, which is
why both are exposed rather than one. See
[`vw_lambda_search`](https://seredef.github.io/verywise/reference/vw_lambda_search.md).

Note that this is the *same* search
[`run_vw_fastlmm`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
uses, only grouped by site rather than by participant, so the two
pipelines take the same `lambda_search` settings and agree to machine
precision on equivalent data.

**Why `ridge` and `chol_tol` are separate arguments.** They are not part
of `lambda_search` because they govern the Cholesky factorisation of
\\A(\lambda)\\ at a *given* \\\lambda\\, which also happens where
nothing is being searched for (the final refit at the chosen
\\\lambda\\). They describe the conditioning of the pooled design
matrix, not the search. They matter more here than elsewhere: the
aggregator only ever sees \\X^\top X\\ summed over sites, so
near-collinearity cannot be inspected directly and has to be handled
numerically.

**Chunked processing.** Vertices are processed in chunks of size
`chunk_size` to keep memory usage bounded regardless of surface
resolution. Results are written directly to memory-mapped bigstatsr FBM
files on disk.

## See also

[`chunk_dlmm`](https://seredef.github.io/verywise/reference/chunk_dlmm.md),
[`decompress_site_payloads`](https://seredef.github.io/verywise/reference/decompress_site_payloads.md),
[`vw_logLL`](https://seredef.github.io/verywise/reference/vw_logLL.md)

## Author

Serena Defina, 2026.
