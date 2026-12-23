# Running vertex-wise linear models

Not every study needs a *multilevel* model. If you have one brain scan
per participant, and no clustering you need to account for
(e.g. different sites, scanners or sub-populations), a plain **linear
model** is the right tool. And it is a *lot* faster :)

This article shows you how to fit linear models with `run_vw_lm`, where
the brain surface metric is either the outcome (aka independent
variable) or an exposure (dependent variable) in the model. As always,
you’ll need the package loaded first:

``` r

library(verywise)
```

## Run a vertex-wise linear model

``` r

# Run a vertex-wise linear model
run_vw_lm(
  formula = vw_thickness ~ sex * age + site,  # model formula
  pheno = "path/to/phenotype/data.csv",       # or an R object already in memory
  subj_dir = "/path/to/freesurfer/subjects",  # Pre-processed brain data location
  outp_dir = "/path/to/output",               # Where you want to store results
  hemi = "lh",                                # (default) or "rh": which hemisphere
  n_cores = 4                                 # number of cores for parallel processing
)
```

The syntax and the pipeline is very similar to its mixed-model big
brother
[`run_vw_lmm`](https://seredef.github.io/verywise/articles/03-run-vw-lmm.md):
inputs are validated, the super-subject matrix is built, non-cortical
and empty vertices are dropped, and results are written to `outp_dir` as
`.mgh` files (see [Output](#verywise-output) below).

#### Main arguments

##### `formula`

A model formula, using standard R formula syntax (as in
[`lm`](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/formula.html)).
This is an extremely flexible and powerful way of describing your model.
E.g., you can add interactions (`sex * age`), polynomials
(`poly(age, 2)`), transformations (`log(icv)`) and so on.

The brain metric can be included as the outcome
(e.g. `vw_thickness ~ age + wisdom`) or as a predictor
(e.g. `wisdom ~ vw_thickness + age`) but it must be one of FreeSurfer
surface metrics, prefixed by `vw_`:

| Metric              | Description                             |
|---------------------|-----------------------------------------|
| `vw_thickness`      | Cortical thickness                      |
| `vw_area`           | Cortical surface area (white surface)   |
| `vw_area.pial`      | Cortical surface area (pial surface)    |
| `vw_curv`           | Mean curvature                          |
| `vw_jacobian_white` | Jacobian determinant (white surface)    |
| `vw_pial`           | Pial surface coordinates                |
| `vw_pial_lgi`       | Local gyrification index (pial surface) |
| `vw_sulc`           | Sulcal depth                            |
| `vw_volume`         | Gray matter volume                      |
| `vw_w_g.pct`        | White/gray matter intensity ratio       |
| `vw_white.H`        | Mean curvature (white surface)          |
| `vw_white.K`        | Gaussian curvature (white surface)      |

##### `pheno`

The data must contain one row per observation (i.e. one row per
`folder_id`), all variables in `formula`, and the `folder_id` column
itself. See the [Data format
article](https://seredef.github.io/verywise/articles/01-format-data.md).

> *Note*
>
> : rows with missing values in any model variable are dropped, exactly
> as `lm` would. `run_vw_lm` tells you how many, and errors out if the
> missing-data pattern differs between imputed datasets.

##### `pheno` and `folder_id`

The phenotype data. This is either:

- an R **object** already loaded in your environment (pass the object
  name directly), or
- a string containing the **path** to a data file, that will then be
  read into memory for you. Supported file extensions: `rds`, `csv`,
  `txt` and `sav`.

Both **single datasets** (e.g. a `data.frame`) and **multiply imputed
datasets** (i.e. a `mids` object or a list of data frames) are
supported. Either way, the data must contain all variables in `formula`
plus a `folder_id` column (see below).

More details on format requirements can be found in the [data format
article](https://seredef.github.io/verywise/articles/01-format-data.md).
For information on how multiple imputation results are pooled, see the
[note on *p*-values](#a-note-on-p-values) below.

##### `subj_dir` (and `folder_id`)

Together, these arguments help `verywise` find the (right) input
neuro-imaging files. They are, respectively, the path to the FreeSurfer
data directory[^1] and the name of the column in `pheno` that contains
subject directory names inside `subj_dir` (e.g. `"sub-001_ses-baseline"`
or `"site1/sub-010_ses-F1"`). Default: `"folder_id"`.

##### `hemi`

Hemisphere to analyse. Options: `"lh"` (left hemisphere; default) or
`"rh"` (right hemisphere). For whole-brain analysis, you should run this
function *twice*. See the [previous
article](https://seredef.github.io/verywise/articles/04-run-slurm-array.md)
for reasons and tips to automate this process.

##### `outp_dir`

The path where results are written (see [below](#verywise-output)). If
`outp_dir` is left `NULL` (default), the function creates a
“verywise_results” sub-directory in the current working directory (but
this is not recommended for tidiness reasons).

#### Other arguments

These arguments are all optional, but you may want to tweak them
depending on your analysis:

- **`mtc`**: the multiple testing correction strategies you wish to
  apply. Choose one (or many) from `"mcz"` (default), `"rft"`, `"tfce"`
  (which also needs `tfce_control`), and/or `"fdr"`. See the
  [multiple-testing correction
  article](https://seredef.github.io/verywise/articles/11-multiple-testing-correction.md)
  for more details.

- **`fs_template`**: which FreeSurfer template to use for vertex
  registration. Options:

  - `"fsaverage"` (default) = 163842 vertices (highest resolution),
  - `"fsaverage6"` = 40962 vertices,
  - `"fsaverage5"` = 10242 vertices,
  - `"fsaverage4"` = 2562 vertices,
  - `"fsaverage3"` = 642 vertices

Lower resolutions are useful for testing model specifications because
they cut computation time. `verywise` will downsample into lower
resolutions for you, however we recommend **running the final analyses
using the template that the data was registered to**. Also note that
FreeSurfer’s Monte Carlo cluster correction (`mtc = "mcz"`) only ships
simulation files for `fsaverage`: at the other templates `verywise`
falls back to random field theory (`"rft"`) instead (see the [multiple
testing correction
article](https://seredef.github.io/verywise/articles/11-multiple-testing-correction.html#mcz-fallback)).

- **`n_cores`**: Number of CPU cores for parallel processing. Default:
  `1`. The value you provide will be checked against the number of
  available CPU cores on your machine.

- **`weights`**: a string (column name in `pheno`) or numeric vector of
  observation weights. This turns the fit into a *weighted* least
  squares. Weights must be strictly positive. Careful with
  **inverse-probability (sampling) weights**: the estimates will be
  unbiased, but the default standard errors are not unless you use
  `se_type = "robust"` (see [below](#robust-standard-errors)).

- **`seed`**: Random seed for reproducibility. Default: `3108`.

- **`save_ss`**: Whether to save the super-subject matrix as an `.rds`
  file for reuse in future analyses. Can also be a path string. When
  `TRUE`, saved to `<outp_dir>/ss`. Default: `FALSE`.

- **`save_cov`**: a pair of fixed-effect term names,
  e.g. `c("age", "sexMale")`, to also save their covariance per vertex:
  that is what you need to compute simple slopes and/or run
  `vw_contrast` afterwards.

- **`pvalue_method`**: How *p*-values are computed. `"t"` (default):
  uses a *t*-distribution based on the the **exact** residual degrees of
  freedom of the model ((n - p)). With multiply imputed data, the
  Barnard-Rubin adjustment is applied on top. The alternative,
  `"t-as-z"` is the normal approximation (what you would get with
  infinite degrees of freedom). This is here mostly for legacy reasons
  (to match the output of `QDECR`), as it is known to be
  anti-conservative especially in small samples.

And more advanced settings that you find in the function documentation.

## The brain as a predictor / exposure

You can model a brain metric as a main effect
(e.g. `wisdom ~ vw_area + age`) or in interactions
(e.g. `wisdom ~ vw_thickness * sex + age`), but *only linearly*:
`log(vw_thickness)` or `poly(vw_thickness, 2)` will be rejected.

> `QDECR` and FreeSurfer’s `mri_glmfit` only support the brain as
> outcome ([Lamballais and Muetzel 2021](#ref-lamballais2021)).

#### How does cluster-wise correction work?

With a single brain term, the *t*-statistic of `vw_area` in
`wisdom ~ vw_area + age + sex` is *identical* to the *t*-statistic of
`wisdom` in `vw_area ~ wisdom + age + sex`. By the Frisch–Waugh–Lovell
theorem ([Frisch and Waugh 1933](#ref-frisch1933); [Lovell
1963](#ref-lovell1963)), both coefficients reduce to the association
between `wisdom` and `vw_area` after removing age and sex, so their
*t*-test is the test of that partial correlation ([Cohen et al.
2003](#ref-cohen2003)).

So the *t*-map is an ordinary brain-as-outcome map. `verywise` estimates
its smoothness from the brain measure residualised on the covariates
(under the null hypothesis, these are the residuals of the swapped
model).

With brain interactions the equivalence no longer holds exactly, and the
smoothness estimate is a (reasonable) approximation.

#### Other differences worth knowing about

Note that a few things work differently compared to the brain-as-outcome
models:

- **Measurement error.** FreeSurfer measures are noisy. When the brain
  is the outcome, that noise only makes the estimates less precise. When
  the brain is a predictor, it also biases its coefficient towards zero
  (“regression dilution”): roughly, the estimate is the true effect
  times the reliability of the measure (after adjusting for the
  covariates). The *t*-test of the brain term is still valid (no
  inflated false positives, just less power), but the coefficient
  underestimates the effect of the *true* brain measure, and the
  covariate coefficients can be slightly biased too.

- **Missing data.** the outcome (e.g. `bmi`) is now a column in `pheno`,
  that can have missing values and can be multiply imputed (like any
  other covariate). The brain term can’t be imputed (still), because it
  comes from the FreeSurfer files and is identical in every imputed
  dataset.

- **TFCE** can only correct the brain term, in a model without brain
  interactions.

## Robust standard errors

By default, `run_vw_lm` computes the usual model-based standard errors,
as `summary(lm())` does. These assume that the observations are
independent and that the error variance is constant (or, with `weights`,
inversely proportional to the weights).

That last part matters when you use **sampling or inverse-probability
weights** (IPW). Like [`lm()`](https://rdrr.io/r/stats/lm.html) (and
`QDECR`), `run_vw_lm` treats `weights` as *precision* weights by
default: an observation with weight 5 is treated as five times more
*precise* than one with weight 1. An IPW of 5 means something else
entirely: that person *stands in* for five people like them. Their
measurement is no more precise than anybody else’s. The weighted
coefficients are still the population estimates you want, but the
model-based standard errors are wrong ([Solon et al.
2015](#ref-solon2015); [Lumley 2010](#ref-lumley2010)). Usually they are
too small. For a weighted mean, the true variance is larger than the
model-based one by Kish’s design effect $`1 + CV^2(w)`$([Kish
1965](#ref-kish1965)), where $`CV(w)`$ is the coefficient of variation
of the weights. So for example, with $`CV(w) = 1`$ your standard errors
would be about 30% too small.

`se_type = "robust"` replaces them with heteroskedasticity-robust
(sandwich, HC1) standard errors ([White 1980](#ref-white1980)), which do
not rely on the weights describing the error variance:

``` r

run_vw_lm(
  formula = vw_thickness ~ age * sex + site,
  ...,
  weights = "ipw",
  se_type = "robust"   # HC1 sandwich, as sandwich::vcovHC(type = "HC1")
)
```

Use them whenever your weights are sampling or inverse-probability
weights. Without weights, they also protect you against a non-constant
error variance (heteroskedasticity). The sandwich ignores that the
weights were themselves estimated, which usually makes it slightly
conservative ([Seaman and White 2013](#ref-seaman2013)).

Robust standard errors work with both brain roles, with multiple
imputation (Rubin’s rules) and with `"mcz"`, `"rft"` and `"fdr"`. They
do not work with `"tfce"`, because its permutation null is built from
model-based standard errors.

> *Note*
>
> : robust standard errors still assume **independent observations**,
> i.e. one row per participant. `run_vw_lm` has no option for clustered
> (e.g. repeated) observations. Modelling them is what the mixed models
> are for: use
> [`run_vw_fastlmm`](https://seredef.github.io/verywise/articles/03-run-vw-lmm.html#run-a-vertex-wise-linear-mixed-model)
> or
> [`run_vw_lmm`](https://seredef.github.io/verywise/articles/03-run-vw-lmm.md).
> For longitudinal data with participant-level weights (e.g. the inverse
> probability of taking part), `run_vw_fastlmm(weights = )` gives you
> cluster-robust standard errors automatically. When to weight at all,
> and what to do about dropout, is covered in the [weights and missing
> data
> article](https://seredef.github.io/verywise/articles/12-weights-missing-data.md).

## Multiple imputation

Just like `run_vw_lmm`, `run_vw_lm` detects multiply imputed data (a
`mids` object or a list of data frames) and pools the per-dataset
estimates with **Rubin’s rules** ([Rubin 1987](#ref-rubin1987)). The
pooling happens vertex-wise and is vectorized across each chunk, so
analysing *m* imputed datasets costs roughly *m* times the matrix
algebra and nothing more.

Because a single-level model has a known complete-data degrees of
freedom, the pooled *t*-statistics also get the **Barnard-Rubin**
small-sample adjustment ([Barnard and Rubin 1999](#ref-barnard1999))
(with `pvalue_method = "t"`), so your *p*-values account both for the
uncertainty added by imputation and for the size of your sample.
Residuals and model fit statistics are averaged across imputations (on
comparing models with imputed data, see the [model fit
article](https://seredef.github.io/verywise/articles/10-model-fit-comparison.html#with-multiple-imputation)).

> *Note*
>
> : the missing-data pattern must be the same in every imputed dataset
> (it should be, if they came from the same imputation model).
> `run_vw_lm` stops with an error rather than silently pooling models
> fitted to different numbers of observations.

## `verywise` output

Once `run_vw_lm` has done its thing, you should find a series of files
in your `outp_dir`, more or less looking like this:

![Example of a verywise output directory after running
run_vw_lm.](img/output-structure-lm.png)

This is similar to the [mixed-model
output](https://seredef.github.io/verywise/articles/03-run-vw-lmm.html#verywise-output).

The `<hemi>.<measure>.model.summary.yml` file contains information about
the model settings and results (model type, sample sizes, summaries of
fit, number of significant clusters, their size, location, average beta
and more).

Then you get as series of **model fit** maps:

| File | Statistic |
|----|----|
| `<hemi>.<measure>.r2.mgh` | R², the proportion of variance explained |
| `<hemi>.<measure>.r2adj.mgh` | Adjusted R², penalized for the number of terms |
| `<hemi>.<measure>.sigma.mgh` | Residual standard deviation |
| `<hemi>.<measure>.aic.mgh` | AIC, for comparing model specifications |

And one set of `.mgh` maps per term (`coef`, `se`, `p` and the
significant clusters).

You can plot all of those with the [plotting
functions](https://seredef.github.io/verywise/articles/09-visualize-results.md).

## *The more you know*

In a single-level model the design matrix `X` is *identical at every
vertex*, only the outcome changes. So instead of (re)fitting one model
per vertex, `run_vw_lm` solves the normal equations in closed form,
computing the expensive part (`(X'WX)^-1 X'W`) just *once*, and
obtaining coefficients for a whole chunk of vertices with a single
matrix product.

There is no optimizer, no convergence to worry about, and no per-vertex
model object to build and throw away.

This makes the model fitting itself roughly two orders of magnitude
faster than `run_vw_lmm`. On a test dataset of 100 observations and
~2500 vertices, fitting takes ~0.16 seconds.

### Comparison with `QDECR`

`run_vw_lm` is a re-implementation of `QDECR::qdecr_fastlm` ([Lamballais
and Muetzel 2021](#ref-lamballais2021)), aka it uses the same
closed-form least squares strategy.

On a simulated dataset of 100 participants and ~150,000 cortical
vertices, both functions selected exactly the same vertices and yield
identical coefficients and SEs (and t-values). However, *the
**P-values** (and consequently the clusters) will differ slightly*.

This is because `qdecr_fastlm` hard-codes a complete-data degrees of
freedom of `1e7` regardless of your actual sample size(so, without
imputation, effectively a normal approximation). This is (slightly)
anti-conservative (gives p-values that are too small), so `run_vw_lm`
uses the exact residual df instead. This is identical to the approach
used by [`mice::pool()`](https://amices.org/mice/reference/pool.html)
(for MI datasets).

With very large sample sizes or setting `pvalue_method = "t-as-z"` in
`run_vw_lm` the gap between the two packages will be minimal.

One more difference in the p-value maps is that `verywise` floors *p* at
`2^-149` to keep -log10(*p*) finite, `QDECR` does not. This affects only
vertices that are already significant beyond any threshold you would
use.

`run_vw_lm` is about 1.8x faster end-to-end (median of **~16s** against
**~29s** on a 100 samples, single core test).

## References

Barnard, John, and Donald B. Rubin. 1999. “Small-Sample Degrees of
Freedom with Multiple Imputation.” *Biometrika* 86 (4): 948–55.
<https://doi.org/10.1093/biomet/86.4.948>.

Cohen, Jacob, Patricia Cohen, Stephen G. West, and Leona S. Aiken. 2003.
*Applied Multiple Regression/Correlation Analysis for the Behavioral
Sciences*. 3rd ed. Lawrence Erlbaum Associates.
<https://doi.org/10.4324/9780203774441>.

Frisch, Ragnar, and Frederick V. Waugh. 1933. “Partial Time Regressions
as Compared with Individual Trends.” *Econometrica* 1 (4): 387–401.
<https://doi.org/10.2307/1907330>.

Kish, Leslie. 1965. *Survey Sampling*. John Wiley & Sons.

Lamballais, Sander, and Ryan L. Muetzel. 2021. “QDECR: A Flexible,
Extensible Vertex-Wise Analysis Framework in R.” *Frontiers in
Neuroinformatics* 15: 561689.
<https://doi.org/10.3389/fninf.2021.561689>.

Lovell, Michael C. 1963. “Seasonal Adjustment of Economic Time Series
and Multiple Regression Analysis.” *Journal of the American Statistical
Association* 58 (304): 993–1010.
<https://doi.org/10.1080/01621459.1963.10480682>.

Lumley, Thomas. 2010. *Complex Surveys: A Guide to Analysis Using R*.
John Wiley & Sons. <https://doi.org/10.1002/9780470580066>.

Rubin, Donald B. 1987. *Multiple Imputation for Nonresponse in Surveys*.
Wiley. <https://doi.org/10.1002/9780470316696>.

Seaman, Shaun R., and Ian R. White. 2013. “Review of Inverse Probability
Weighting for Dealing with Missing Data.” *Statistical Methods in
Medical Research* 22 (3): 278–95.
<https://doi.org/10.1177/0962280210395740>.

Solon, Gary, Steven J. Haider, and Jeffrey M. Wooldridge. 2015. “What
Are We Weighting For?” *Journal of Human Resources* 50 (2): 301–16.
<https://doi.org/10.3368/jhr.50.2.301>.

White, Halbert. 1980. “A Heteroskedasticity-Consistent Covariance Matrix
Estimator and a Direct Test for Heteroskedasticity.” *Econometrica* 48
(4): 817–38. <https://doi.org/10.2307/1912934>.

------------------------------------------------------------------------

Next article: [Mediation analyses (coming
soon)](https://seredef.github.io/verywise/articles/06-run-vw-med.md)

Related articles: [Inspect and compare
results](https://seredef.github.io/verywise/articles/08-inspect-results.md)
· [Visualize verywise
results](https://seredef.github.io/verywise/articles/09-visualize-results.md)
· [Model fit and model
comparisons](https://seredef.github.io/verywise/articles/10-model-fit-comparison.md)
· [Running vertex-wise linear mixed
models](https://seredef.github.io/verywise/articles/03-run-vw-lmm.md)

[^1]: See the [Data format
    article](https://seredef.github.io/verywise/articles/01-format-data.md).
