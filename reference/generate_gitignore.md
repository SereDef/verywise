# Share results with git, without the individual-level data

Prints the lines to add to a `.gitignore` so that a git repository holds
the group-level results of a project (the maps and summaries that
[`summarize_results()`](https://seredef.github.io/verywise/reference/summarize_results.md),
[`get_maps()`](https://seredef.github.io/verywise/reference/get_maps.md),
the plotting functions and the
[verywiseWIZard](https://github.com/SereDef/verywise-wizard) read) and
nothing else: no super-subject matrices, lists of observation IDs,
residuals or other data of individual participants, and none of the
large intermediate files (file-backed matrices, TFCE permutations,
logs).

The lines work as a whitelist: they ignore everything in `res_dir`, then
let through only the files listed below. A file `verywise` does not
recognise therefore stays out of the repository.

## Usage

``` r
generate_gitignore(
  res_dir,
  fit = c("aic", "r2", "r2adj", "r2c", "r2m", "icc"),
  include = NULL,
  verbose = TRUE
)
```

## Arguments

- res_dir:

  Path to the results folder: one model's output directory, or a folder
  that contains several of them (in sub-folders).

- fit:

  The model fit maps to keep: any of `"aic"`, `"r2"`, `"r2adj"`,
  `"sigma"`
  ([`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md));
  `"r2c"`, `"r2m"`, `"icc"` (all the ICC maps, `icc1`, `icc2`, ...),
  `"singular"`
  ([`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md));
  `"lambda"`
  ([`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md));
  and `"sigma2"`, `"tau2"` of runs before 1.4.0. The default keeps those
  the results wizard shows first:
  `c("aic", "r2", "r2adj", "r2c", "r2m", "icc")`. `NULL` keeps none.

- include:

  Other per-term maps to keep, beyond the coefficients and the cluster
  maps: any of `"se"`, `"p"`, `"fdr"`, `"tfce.p"`, `"maxt.p"` and
  `"cov"` (the covariance saved with `save_cov`).
  [`vw_contrast()`](https://seredef.github.io/verywise/reference/vw_contrast.md)
  needs `c("se", "cov")`. Default `NULL`.

- verbose:

  Logical. Print the lines and what they keep (default `TRUE`).

## Value

Invisibly, the lines, as a character vector. Write them to a file with
e.g. `cat(lines, file = ".gitignore", sep = "\n", append = TRUE)`.

## Details

Always kept, in every folder below `res_dir`:

- the summary files, `*.model.summary.yml` and `*.meta.summary.yml`, and
  `stack_names.txt`;

- the coefficient maps, `*.coef.mgh`;

- the cluster maps of every correction, `*.sig.ocn.mgh`;

- the `<site>.tar.gz` files made by
  [`compress_local()`](https://seredef.github.io/verywise/reference/compress_local.md),
  once checked to hold only the site-level sums
  [`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md)
  reads (they are listed by name, so run `generate_gitignore()` again
  after adding one);

- any other `.gitignore`.

The maps are matched by their name, so results added later are covered
too, as long as they are inside `res_dir`.

When `res_dir` is inside a git repository, the lines are written for the
`.gitignore` at the root of the repository (the patterns start with the
path of `res_dir` in it). Otherwise they are written for a `.gitignore`
placed in `res_dir` itself.

With `verbose = TRUE`, the files now in `res_dir` are sorted by these
rules, and a summary says how many are kept and what is left out (e.g.
the super-subject matrices), so that you can check before committing.

## See also

`vignette("08-inspect-results")`.

## Examples

``` r
if (FALSE) { # dir.exists("path/to/results")
generate_gitignore("path/to/results")
# With the p-value maps, and what vw_contrast() needs
generate_gitignore("path/to/results", include = c("p", "se", "cov"))
}
```
