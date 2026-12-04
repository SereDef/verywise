# Running vertex-wise federated analyses and meta-analyses

Quite commonly, the data we want to analyze is annoyingly scattered
around. For example, multiple sites/hospitals collect sensitive
individual-level data that cannot be shared publicly due to privacy
concerns.

We generally strive towards integrating such *distributed* data because
it would increase **statistical power** and **generalizability**, and
therefore lead to more robust inferences.

![Example of a verywise analysis types.](img/06-meta-mega-fed.png)

The core `verywise` [linear mixed model
functionality](https://seredef.github.io/verywise/articles/03-run-vw-lmm.md)
allows you to account for “multi-site” settings quite flexibly
(e.g. using random intercepts `(1 | site)` and even slopes
`(age | site)`). However this “mega-analysis” approach is only possible
when you have direct access to the entire dataset (all sites).

If you do not have access to the entire dataset, there are 2 options to
consider.

## 1. (traditional) meta-analysis

`verywise` implements vertex-wise meta-analysis via the `metafor`
package.

``` r

# Run a meta-analysis
run_vw_meta(
  term = "age", # Which "term" / predictor / effect to pool
  hemi = "lh", # (default) or "rh": which hemisphere to run
  measure = "area", # (default) or any available FreeSurfer metric.
  study_names = c("Study1", "Study2"),
  study_weights = c(sample_size1, sample_size2), # Or leave NULL for no weighting
  res_dirs = c("/path/to/study1/results", "/path/to/study2/results"),
  outp_dir = "/path/to/metaanalysis/results",
  n_cores = 4  # parallel processing
)
```

\[TODO: expand with more details\]

## 2. Federated / distributed analysis

`verywise` implements a lossless algorithm (i.e. results are identical
to running the model on the entire dataset, as in a *mega-analysis*, but
privacy preserving).

\[TODO: expand with more details\]

#### STEP 1: at each local site

``` r

s1_res = run_vw_fed_local( 
  site_name = "site1",
  formula = vw_area ~ sex + age,
  pheno = pheno_site1,
  subj_dir = "/path/to/site1/local/data",
  outp_dir = "/path/to/site1/partial/results",
  hemi = "lh",
  fs_template = "fsaverage", 
  n_cores = 1)

# [...] Run other models, e.g. rh, thickness... once done: 
compress_local("/path/to/site1/partial/results", "site1")

# Send the "site1.tar.gz" the the aggregating center
```

#### STEP 2: at the aggregating center

``` r

tot_res <- run_vw_fed_aggr(
  site_names = c('site1', 'site2', 'site3'),
  formula = vw_area ~ sex + age,
  inpt_dir = "/path/to/tarred/partial/results",
  outp_dir = "/path/to/final/results",
  hemi = "lh",
  fs_template = "fsaverage",
  n_cores = 1)
```

This writes `.mgh` maps, FDR-adjusted p-values (`mtc = "fdr"`, the only
correction available here — see [Choosing a multiple testing
correction](https://seredef.github.io/verywise/articles/09-multiple-testing-correction.md))
and a `<hemi>.<measure>.model.summary.yml` recording every site, its
number of observations, and the `verywise` version its payload was built
with.

#### Tuning the variance-ratio search

**You can skip this section.** The defaults are fine for essentially any
dataset.

The aggregator fits a random-intercept model with **sites as the
grouping factor**, which is exactly the model
[`run_vw_fastlmm`](https://seredef.github.io/verywise/articles/03-run-vw-lmm.html#run_vw_fastlmm)
fits with participants as groups — the same code, so the two agree to
machine precision on equivalent data. In particular, both take the same
`lambda_search` argument controlling how the variance ratio
$`\lambda = \tau^2/\sigma^2`$ (here: between-site over residual
variance) is estimated at each vertex:

``` r

tot_res <- run_vw_fed_aggr(
  ...,
  # Grid only, no off-grid refinement (the behaviour before verywise 1.3.10)
  lambda_search = list(n_refine_rounds = 0))
```

See [the `run_vw_fastlmm`
section](https://seredef.github.io/verywise/articles/03-run-vw-lmm.html#tuning-the-variance-ratio-search)
for what the three knobs (`grid`, `n_refine`, `n_refine_rounds`) do and
when changing them is worth it, or
[`?vw_lambda_search`](https://seredef.github.io/verywise/reference/vw_lambda_search.md).
Two notes specific to the federated case:

- **Sites are few.** $`\hat\lambda`$ has a sampling standard error of
  order $`\sqrt{2/K}`$ with $`K`$ groups, and $`K`$ here is a handful of
  sites rather than hundreds of participants. With 3 sites
  $`\hat\tau^2`$ is a very noisy quantity whatever the search does, so
  resist the temptation to refine harder: the limit is your design, not
  the grid.
- **`chol_tol` and `ridge` are separate arguments**, not part of
  `lambda_search`. They govern the Cholesky factorisation of
  $`A(\lambda)`$ at a *given* $`\lambda`$ — i.e. how near-collinearity
  in the pooled design is handled — rather than how $`\lambda`$ is
  searched for. They matter more here than anywhere else, because the
  aggregator only ever sees $`X^\top X`$ summed over sites and so cannot
  inspect collinearity directly. If a run reports that the aggregate
  design is not positive-definite under any $`\lambda`$, try
  `ridge = 1e-6`.
