# Running vertex-wise linear mixed models

> **Warning**
>
> `verywise` lets you run vertex-wise analyses however you want to. For
> example, you can add interactions and splines / polynomials to your
> models, as many random intercept and slopes as your heart desires…,
> you can use liberal thresholds and test as many hypothesis as you have
> time for. Remember: this software is just a tool, and it is up to you
> to use it sensibly.

With your set-up and data ready[^1], it is finally time to use some
`verywise` functionality. In this article we’ll cover the superstar of
this package: **linear mixed models**

## *Wait, what is a linear mixed model again?*

A linear mixed model (LMM) is a **multilevel** regression technique,
that is especially useful when observations are *clustered* (e.g. across
neuroimaging sites) or *repeated* (across time).

In a nutshell, an LMM includes both ***fixed effects*** (parameters
associated with the entire population) and ***random effects***
(parameters that vary across groups, such as subjects or sites).

Later in this tutorial, a few important considerations for building and
interpreting LMMs are highlighted. For a gentle introduction to the
theory, Clark ([n.d.](#ref-clark_mixedmodels)), Hajduk
([2017](#ref-hajduk2017)) or Hall ([2022](#ref-hall2022)) are very nice
resources; for the full story, see Pinheiro and Bates
([2000](#ref-pinheiro2000)), Bates et al. ([2015](#ref-bates2015)) and
the Bolker et al. ([n.d.](#ref-bolker_glmmfaq)) (more specific to
`lme4`).

## Run a vertex-wise linear mixed model

`verywise` provides three functions that fit a linear mixed model to
each vertex on a brain surface. These are three engines for the same
model: two of them are very close cousins, the third one trades
flexibility for speed.

| function | how it fits | random effects | `mtc = "tfce"`[^2] |
|----|----|----|----|
| `run_vw_slowlmm` | [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) per vertex (built from scratch each time) | anything `lme4` accepts | no |
| `run_vw_lmm` | a [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) model is set up once, and “refitted” at each vertex | anything `lme4` accepts | no |
| `run_vw_fastlmm` | closed form, vectorized over vertices | **1 random intercept only** | **yes** |

> Note: `run_vw_lmm` also has a small brother `run_voxw_lmm` for running
> the same model on an arbitrary matrix of datapoints (e.g. voxel data;
> experimental).

> **Which engine should I use?**
>
> - **One random intercept?** `run_vw_fastlmm`. It is much quicker, and
>   agrees with `lme4` to acceptable precision (see [their
>   comparison](#lmm-engine-comparison) below), and is the only
>   mixed-model pipeline that offers threshold-free cluster enhancement
>   (TFCE).
> - **Random slopes, or nested / crossed effects?** `run_vw_lmm`.
> - **A vertex (or a whole run) looks odd?** Double-check with
>   `run_vw_slowlmm`, the reference implementation.

Let’s demonstrate a simple (and probably most common) example of a mixed
model, , but first, you’ll need to load the package into your R session:

``` r

library(verywise)
```

- `run_vw_lmm` (or `run_vw_slowlmm`)
- `run_vw_fastlmm`

``` r

run_vw_lmm(  # or run_vw_slowlmm(
  formula = vw_thickness ~ sex * age + (1 | id/site), # model formula
  pheno = "path/to/phenotype/data.rds",        # or an R object already in memory
  subj_dir = "/path/to/freesurfer/subjects",   # pre-processed brain data location
  outp_dir = "/path/to/output",                # where you want to store results
  hemi = "lh",                                 # (default) or "rh": which hemisphere
  n_cores = 4,                                 # number of cores for parallel processing
  mtc = "mcz"                                  # multiple testing correction = FreeSurfer MonteCarlo
)
```

The two fit **the same model**, with the same optimizer and
`lmm_control` settings. But `run_vw_slowlmm` calls
[`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) at every
vertex, whereas `run_vw_lmm` builds the model (formula parsing, design
and random-effect matrices) **once**, and at each vertex only swaps in
the new outcome and re-runs the optimizer, starting from the variance
parameters of the first fit.

The speed-up is largest for random intercepts and smaller for random
slopes or in very large samples, where the optimizer dominates the cost.
The two agree to numerical precision at almost every vertex (see
comparison [below](#lmm-engine-comparison)). Places (aka vertices) where
the two differ, are usually ill-conditioned fits (e.g. a nearly flat
likelihood or a singular fit), where different starting points land in
(slightly) different places. `run_vw_slowlmm`, with `lmer()`’s standard
start, is then the reference: use it to double-check a vertex (or a run)
that looks odd.

``` r
run_vw_fastlmm(
  formula = vw_thickness ~ sex * age + wisdom + (1 | id), # model formula
  pheno = "path/to/phenotype/data.rds",        # or an R object already in memory
  subj_dir = "/path/to/freesurfer/subjects",   # pre-processed brain data location
  outp_dir = "/path/to/output",                # where you want to store results
  hemi = "lh",                                 # (default) or "rh": which hemisphere
  n_cores = 4                                  # number of cores for parallel processing
  mtc = "tfce",                                # multiple testing correction = TFCE
  tfce_control = list(wisdom)
)
```

Simpler models with a **single random intercept** (e.g. classic
longitudinal `(1 | id)` or simple multi-site `(1 | site)` designs) can
be solved in *closed form* rather than by using an optimizer. In a
nutshell, this can be done (much) **faster** (see
[below](#agreement-and-benchmarking)).

The main drawback is that `run_vw_fastlmm` *cannot* handle random slopes
(e.g. `(age | id)`), nested (`(1 | site/id)`) or crossed
(`(1 | id) + (1 | site)`) random intercepts.

Under the hood, a *variance ratio* ($`\lambda`$ = between-group variance
/ residual variance) is profiled out of the likelihood ([Lippert et al.
2011](#ref-lippert2011)), so the whole fit at a given ratio is a handful
of matrix products over all vertices in a chunk (see `lambda_search`
section).

The function first validates all inputs, then (re)fits the model at
every vertex *in the selected hemisphere*.

#### Main arguments

##### `formula`

A model formula object. Use this to specify the LMM you wish to run,
using `lme4` syntax ([Bates et al. 2015, sec. 2](#ref-bates2015)), for
example: `vw_area ~ sex * age + site + (1 | id/site)`. See
[below](#a-little-more-theory-constructing-the-right-model) for some
advice, cheatsheets and references on model specification.

The **outcome** variable must be one of the supported brain surface
metrics computed by FreeSurfer, prefixed by `vw_`:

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

In the mixed-model pipelines the brain metric is always the outcome. To
use it as a *predictor* (e.g. `bmi ~ vw_thickness + age`), see
`run_vw_lm` in the [linear model
article](https://seredef.github.io/verywise/articles/05-run-vw-lm.html#brain-as-exposure).

##### `pheno`

The phenotype data. This is either:

- an R **object** already loaded in your environment (pass the object
  name directly), or
- a string containing the **path** to a data file, that will then be
  read into memory for you. Supported file extensions: `rds`, `csv`,
  `txt` and `sav`.

Both **single datasets** (e.g. a `data.frame`) and **multiply imputed
datasets** (i.e. a `mids` object or a list of data frames) are
supported. Either way, the data must be in **long format** and it must
contain all variables in `formula` plus a `folder_id` column (see
below).

More details on format requirements can be found in the [data format
article](https://seredef.github.io/verywise/articles/01-format-data.md).
For information on how multiple imputation results are pooled, see the
[note on *p*-values](#a-note-on-p-values) below.

##### `subj_dir` (and `folder_id`)

Together, these arguments help `verywise` find the (right) input
neuro-imaging files. They are, respectively, the path to the FreeSurfer
data directory[^3] and the name of the column in `pheno` that contains
subject directory names inside `subj_dir` (e.g. `"sub-001_ses-baseline"`
or `"site1/sub-010_ses-F1"`). Default: `"folder_id"`.

##### `hemi`

Hemisphere to analyse. Options: `"lh"` (left hemisphere; default) or
`"rh"` (right hemisphere). For whole-brain analysis, you should run this
function *twice*. See the [next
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

- `run_vw_lmm` (or `run_vw_slowlmm`)
- `run_vw_fastlmm`

- **`mtc`**: the multiple testing correction strategies you wish to
  apply. Choose one (or many) from `"mcz"` (default), `"rft"` and/or
  `"fdr"`. See the [multiple-testing correction
  article](https://seredef.github.io/verywise/articles/11-multiple-testing-correction.md)
  for more details.

- **`mtc`**: the multiple testing correction strategies you wish to
  apply. Choose one (or many) from `"mcz"` (default), `"rft"`, `"tfce"`
  (as in the example above), and/or `"fdr"`. See the [multiple-testing
  correction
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

- `run_vw_lmm` (or `run_vw_slowlmm`)
- `run_vw_fastlmm`

- **`weights`**: A string (column name in `pheno`) or numeric vector of
  observation weights, passed to `lme4` as they are. Careful: these are
  used as *precision weights* (an observation with weight 2 has half the
  residual variance), *not* sampling weights. Using inverse-probability
  weights here does not give you weighted (population) estimates. See
  the [weights and missing data
  article](https://seredef.github.io/verywise/articles/12-weights-missing-data.md)
  for more information. Default: `NULL`.

- **`weights`**: A string (column name in `pheno`) or numeric vector of
  observation weights. These are used as **participant-level** sampling
  weights, fitted by weighted pseudo-likelihood with robust standard
  errors. These can be inverse-probability weights for example, but they
  must be the same for all visits of a participant, and need
  `REML = FALSE`. SSee the [weights and missing data
  article](https://seredef.github.io/verywise/articles/12-weights-missing-data.md)
  for more information.

- **`seed`**: Random seed for reproducibility. Default: `3108`.

- **`save_ss`**: Whether to save the super-subject matrix as an `.rds`
  file for reuse in future analyses. Can also be a path string. When
  `TRUE`, saved to `<outp_dir>/ss`. Default: `FALSE`.

- **`save_cov`**: a pair of fixed-effect term names,
  e.g. `c("age", "sexMale")`, to also save their covariance per vertex:
  that is what you need to compute simple slopes and/or run
  `vw_contrast` afterwards.

#### Even more arguments (fine-grained control)

These are more advanced arguments that you typically won’t need, but you
may want to tweak depending on your analytical (and control) needs:

- `run_vw_lmm` (or `run_vw_slowlmm`)
- `run_vw_fastlmm`

##### `lmm_control`

A list of control parameters passed to `lme4` (e.g. optimizer choice,
`optCtrl = list(maxfun = ...)`, convergence checks). Must result from
`lmerControl()`. Default: `lmerControl(calc.derivs = FALSE)`, which
skips the (slow) finite-difference gradient and Hessian checks after the
optimizer is done. This does not change the estimates or their standard
errors (these do not use that Hessian), and optimizer warnings and
singular fits are still flagged; you only lose the derivative-based
convergence warnings. See the [model fit
article](https://seredef.github.io/verywise/articles/10-model-fit-comparison.html#other-convergence-warnings).

##### `lambda_search`: tuning the variance-ratio search

> *You can skip this section.* The defaults are fine for most dataset
> and this is mostly here to explain where `run_vw_fastlmm`’s one
> approximation comes from.

The closed form needs only one unknown that we must search for: the
**variance ratio** $`\lambda = \tau^2/\sigma^2`$, the between-group
variance relative to the residual variance (note: equivalently the ICC,
$`\lambda/(1+\lambda)`$). Everything else follows from it. `verywise`
finds it per vertex in two stages:

1.  Find the right basin using a coarse **grid**. The default grid is
    $`0`$ + 40 log-spaced values from $`10^{-6}`$ to $`10^{2}`$ (i.e. an
    ICC from 0 to 0.99). So, every vertex tries 41 fixed values of
    $`\lambda`$ and keeps the best one. The true best value lies
    somewhere between that winner and its two neighbours on the grid.
    That interval is the *bracket*.
2.  **Refinement**: inside the bracket, we then try `n_refine` more
    values and keep the best. This process can be then repeated
    `n_refine_rounds` times, each time with a narrower the bracket.

[`lambda_search_control()`](https://seredef.github.io/verywise/reference/lambda_search_control.md)
groups these three knobs:

``` r

run_vw_fastlmm(
  ...,
  lambda_search = lambda_search_control(
    grid = NULL,          # NULL = the default grid above
    n_refine = 8,         # new values tried inside the bracket, per round
    n_refine_rounds = 2   # how many times to narrow it
  )
)
```

Now why is that a smart-pants thing to do? Glad you asked: because
precision is multiplicative while the cost grows additively across
rounds. So my advice is to *just don’t touch it.* but if you want to
touch it, you can do this with a plain named list too, for example:

``` r

# Grid only, no refinement
run_vw_fastlmm(..., lambda_search = list(n_refine_rounds = 0))
```

`n_refine_rounds = 0` turns refinement off and takes $`\hat\lambda`$
straight from the grid. It is faster, but the small disagreement with
`run_vw_lmm` ([below](#agreement-and-benchmarking)) will grow to a few
percent on $`\hat\tau^2`$. This is still fine if you care only about
fixed effects (that are less sensitive than the variance components).

Raising is almost never worth it. $`\hat\lambda`$ is an estimate, with a
sampling standard error, refining further than that resolves noise, not
signal.

Whatever settings you use is recorded under `lambda_search` in
`<hemi>.<measure>.model.summary.yml`.

- **`REML`**: Whether to use Restricted Maximum Likelihood for fitting
  the linear mixed model. Default: `TRUE`.

- **`chunk_size`**: Number of vertices processed per chunk in parallel
  operations. Larger values use more memory but may be faster. Default:
  `1000`.

- **`apply_cortical_mask`**: Whether to exclude non-cortical vertices.
  Default: `TRUE` (recommended).

- **`tolerate_surf_not_found`**: Maximum number of missing or corrupted
  surface files tolerated before execution stops. Default: `20`.

- **`FS_HOME`**: Path to the FreeSurfer home directory. Defaults to the
  `$FREESURFER_HOME` environment variable if set during installation
  (see [Set-up
  article](https://seredef.github.io/verywise/articles/00-installation-sys-requirements.md)).

- **`fwhm`**: Full-width half-maximum for the smoothing kernel. Default:
  `10`.

- **`mcz_thr`**: the cluster-forming threshold for `mtc = "mcz"`, as
  $`-10 \log_{10}(p)`$. Accepted values (equivalent forms separated by
  `/`):

  - `13 / 1.3 / 0.05`
  - `20 / 2.0 / 0.01`
  - `23 / 2.3 / 0.005`
  - `30 / 3.0 / 0.001` (default)
  - `33 / 3.3 / 0.0005`
  - `40 / 4.0 / 0.0001`

  Which one is safe depends on the measure: for surface area and volume
  in particular, use a strict threshold (see
  [here](https://seredef.github.io/verywise/articles/11-multiple-testing-correction.html#is-mcz-safe-for-my-measure)).

- **`cwp_thr`**: Cluster-wise p-value threshold. Set to `0.025` by
  default (i.e. accounting for two hemispheres). Adjust this according
  to the number of analyses you are running.

- **`save_optional_cluster_info`**: Whether to save additional output
  from the `mri_surfcluster` call. Default: `FALSE`.

- **`save_residuals`**: Whether to save a `residuals.mgh` file. These
  are the *marginal* residuals ($`y - X\hat\beta`$, random effects not
  subtracted), which is what the smoothness estimate for cluster-wise
  correction uses (see
  [here](https://seredef.github.io/verywise/articles/11-multiple-testing-correction.html#smoothness-mixed-models)).
  Default: `FALSE` (recommended, as these files can be large).

- **`verbose`**: Whether to display progress messages. Default: `TRUE`.

## A little more theory: constructing the right model

Model specification is probably the most important step when running a
LMM (or any model really). A poorly specified model can lead to biased
estimates, incorrect inferences, and misleading conclusions. And… since
you are fitting hundreds of thousands of models (one per vertex),
getting this right from the start (and ideally consistently across the
brain), will save you a good deal of time.

### Is my variable a fixed or a random effect?

In many cases, the same variables could be considered either a random or
a fixed effect (and sometimes even both at the same time, though I
wouldn’t get too excited about that). The difference between these two
modeling choices has little to do with the variables themselves, and a
lot more to do with your study design / research question.

In broad terms, *fixed effects* are variables you are interested in, you
want to know about their association with the brain metric of choice.
Random effects are *grouping factors* (i.e. categorical variables) that
you are not specifically interested in, but you know are likely to
influence such brain measures (e.g. scanner, site, subject ID).

> *Note*
>
> : Random effects may *not* be appropriate when the number of factor
> levels is very low (a commonly reported rule of thumb is \< 5), or
> when you would not assume that your factor levels come from a common
> distribution (e.g. treating male and female as two draws from an
> infinite population of sexes, which has a mean that makes a sense).
> Read more about this topic in Gomes ([2022](#ref-gomes2022)),
> [here](https://bookdown.org/steve_midway/DAR/random-effects.html), and
> in the [GLMM
> FAQ](https://bbolker.github.io/mixedmodels-misc/glmmFAQ.html#should-i-treat-factor-xxx-as-fixed-or-random)
> ([Bolker et al., n.d.](#ref-bolker_glmmfaq)).

### Random structure specification

The clustering patterns that can be modeled using random effects can
take many forms. The `lme4` formula syntax is very flexible. Almost *too
flexible*, so it can be tricky to get your head around all the available
options. Here is a quick cheatsheet adapted ( / stolen) from
StackOverflow (RIP) and the [GLMM
FAQ](https://bbolker.github.io/mixedmodels-misc/glmmFAQ.html#model-specification)
([Bolker et al., n.d.](#ref-bolker_glmmfaq)). For worked examples of
two- and three-level longitudinal models, see Magnusson
([2015](#ref-magnusson2015)).

| **formula** | **meaning** |
|----|----|
| `(1 | group)` | random group intercept |
| `(x | group)` = `(1 + x | group)` | random slope of `x` within group - with correlated intercept |
| `(0 + x | group)` | random slope of `x` within group - no variation in intercept |
| `(1 | group) + (0 + x | group)` | *uncorrelated* random intercept and random slope within group |
| `(1 | site/id)` = `(1 | site) + (1 | site:id)` | intercept varying among sites and among people within sites (*nested random effects*) |
| `site + (1 | site:id)` | fixed effect of sites plus random variation in intercept among people within sites |
| `(x | site/id)` = `(x | site) + (x | site:id)` | slope and intercept varying among sites and among people within sites |
| `(x1 | site) + (x2 | id)` | two different effects, varying at different levels |
| `(1 | group1) + (1 | group2)` | intercept varying among *crossed random effects* (e.g. site, year) |

#### Nested vs. crossed random effects

Clustering in longitudinal neuroimaging data is often *hierarchical*:
repeated brain observations are nested within individuals, individuals
are nested within sites, sites within cohorts, and so on. These can be
modelled as **nested random effects** (e.g. `(1 | site/id)`).

In other cases, there is no nesting structure. For example, if
participants complete multiple tasks (or questionnaires or image
acquisition protocol…) and observations are clustered both by individual
and by task type, this would be a **crossed random effects** structure:
one level of a random effect appears in combination with more than one
level of another (e.g. `(1 | id) + (1 | site)` in a design were people
move across sites).

Read more about nested vs. crossed designs
[here](https://www.muscardinus.be/statistics/nested.html) and
[here](https://bbolker.github.io/mixedmodels-misc/glmmFAQ.html#nested-or-crossed).

## `verywise` output

Once `run_vw_*lmm` has done its thing, you should find a series of files
in your `outp_dir`, more or less looking like this:

- `run_vw_lmm` (or `run_vw_slowlmm`)
- `run_vw_fastlmm`

![Example of a verywise output directory after running
run_vw_lmm.](img/03-output-structure-lmm.png)

![Example of a verywise output directory after running
run_vw_fastlmm.](img/03-output-structure.png)

See the [model fit comparison
article](https://seredef.github.io/verywise/articles/10-model-fit-comparison.html#model-fit-statistics)
for more info on the interpretation of the reported fit statistics.

The `<hemi>.<measure>.model.summary.yml` file is your best friend it
contains information about the model settings and results (model type,
sample sizes, summaries of fit, number of significant clusters, their
size, location, average beta and more).

Each fixed effect term you have included in the model will get its set
of vertex-wise coefficients, SEs, p-values and (optionally) significant
clusters. Depending on the (set of) cluster correction strategy
selected, you will see different files:

These are all `mgh` files that you can read using FreeSurfer or
`verywise` itself (with
[`load_mgh()`](https://seredef.github.io/verywise/reference/load_mgh.md)).

> Note: a “compressed version” of this output is on its way! If you
> would like something else to be outputted, let us know!

### A note on *P*-values

*P*-values for fixed effects in LMMs are a tricky business. In
unbalanced or nested designs the effective degrees of freedom for each
parameter are not straightforward to compute, which is why `lme4` does
not report them (more on this
[here](https://bbolker.github.io/mixedmodels-misc/glmmFAQ.html#why-doesnt-lme4-display-denominator-degrees-of-freedomp-values-what-other-options-do-i-have)).

`verywise` uses the **Wald *t*-test** with the model’s residual degrees
of freedom, i.e. the number of observations minus the number of
estimated parameters
([`df.residual()`](https://rdrr.io/r/stats/df.residual.html) of the
fitted model). With multiply imputed data these are combined with the
Barnard-Rubin adjustment ([Barnard and Rubin 1999](#ref-barnard1999)).
This is exactly what
[`mice::pool()`](https://amices.org/mice/reference/pool.html) does for
an `lmer` fit, so pooled results match what you would get from `mice` at
a single vertex.

How good is this? These degrees of freedom count *observations*, not
participants. That is about right for **within-subject** terms
(e.g. time) without a random slope. For **between-subject** terms
(e.g. sex), or terms with a random slope, the “real” information is
closer to the number of participants, so with *few* participants the
test is somewhat liberal (i.e. *p*-values are a little too small). With
a few hundred participants or more, the difference is negligible. With a
small study, check your key results at a peak vertex or region with
`lmerTest` ([Kuznetsova et al. 2017](#ref-kuznetsova2017)): its
Satterthwaite and Kenward-Roger approximations keep the type I error
closer to nominal ([Luke 2017](#ref-luke2017)).

(The exception is `run_vw_fastlmm` with `weights`: its robust tests
already use the number of participants minus one.)

## Agreement between engines and benchmarking

We fitted the same model with all three engines on simulated data (setup
below) and compared the results vertex by vertex:

| comparison | largest coefficient difference, in units of its own SE | agreement on *p* \< 0.05 |
|----|----|----|
| `run_vw_lmm` vs `run_vw_slowlmm` | 2.5e-04 | 100% |
| `run_vw_lmm` vs `run_vw_fastlmm` | 7.0e-03 | 100% |

The first pair agree to numerical precision (as they should).
`run_vw_fastlmm` agrees to within the resolution of its variance-ratio
search (aka the approximation it makes).

*What?* At worst, a coefficient differs by 0.007 of its standard error,
i.e. a disagreement more than 100 times smaller than the uncertainty you
already have on that coefficient. Inference is unaffected (the two agree
on every vertex at *p* \< 0.05).

*How much faster?* Model fitting time (plus writing the output maps), on
a single core:

| engine | `fsaverage4` (2,562 vertices) | `fsaverage5` (10,242 vertices) |
|----|----|----|
| `run_vw_slowlmm` | 7.4 s | 27.0 s |
| `run_vw_lmm` | 2.9 s | 10.2 s |
| `run_vw_fastlmm` | 0.8 s | 2.0 s |

> **Benchmark setup**
>
> - **Data:** simulated with
>   [`simulate_longit_dataset()`](https://seredef.github.io/verywise/reference/simulate_longit_dataset.md):
>   one site, 500 participants × 3 sessions (1,500 observations), left
>   hemisphere surface area, with a planted age effect in the precentral
>   gyrus.
> - **Model:** `vw_area ~ age + sex + (1 | id)`, `mtc = "fdr"`,
>   `n_cores = 1` (the default), everything else at its default.
> - **Timing:** the super-subject matrix was built once per template
>   (2–4 s) and reused by all three engines, so the times above do not
>   include reading the surface files. One run per engine.
> - **Software:** `verywise` 1.4.0, `lme4` 2.1.0, R 4.5.1, on a 2.4 GHz
>   Intel Core i9 (macOS).
>
> See
> [`dev/benchmarks/benchmark_lmm_engines.R`](https://github.com/SereDef/verywise/blob/main/dev/benchmarks/benchmark_lmm_engines.R)
> for details.

The gap widens at higher resolutions, with larger samples (an optimizer
run per vertex gets more expensive as *n* grows, while the closed form
stays vectorized) and with multiple imputation.

## References

Barnard, John, and Donald B. Rubin. 1999. “Small-Sample Degrees of
Freedom with Multiple Imputation.” *Biometrika* 86 (4): 948–55.
<https://doi.org/10.1093/biomet/86.4.948>.

Bates, Douglas, Martin Mächler, Ben Bolker, and Steve Walker. 2015.
“Fitting Linear Mixed-Effects Models Using lme4.” *Journal of
Statistical Software* 67 (1): 1–48.
<https://doi.org/10.18637/jss.v067.i01>.

Bolker, Ben et al. n.d. *GLMM FAQ*. Online.
<https://bbolker.github.io/mixedmodels-misc/glmmFAQ.html>.

Clark, Michael. n.d. *Mixed Models with R: Getting Started with Random
Effects*. Online book. <https://m-clark.github.io/mixed-models-with-R/>.

Gomes, Dylan G. E. 2022. “Should I Use Fixed Effects or Random Effects
When I Have Fewer Than Five Levels of a Grouping Factor in a
Mixed-Effects Model?” *PeerJ* 10: e12794.
<https://doi.org/10.7717/peerj.12794>.

Hajduk, Gabriela K. 2017. *Introduction to Linear Mixed Models*. Coding
Club tutorial.
<https://ourcodingclub.github.io/tutorials/mixed-models/>.

Hall, Meghan. 2022. *A Beginner’s Introduction to Mixed Effects Models*.
<https://meghan.rbind.io/blog/2022-06-28-a-beginners-guide-to-mixed-effects-models/>.

Kuznetsova, Alexandra, Per B. Brockhoff, and Rune H. B. Christensen.
2017. “lmerTest Package: Tests in Linear Mixed Effects Models.” *Journal
of Statistical Software* 82 (13): 1–26.
<https://doi.org/10.18637/jss.v082.i13>.

Lippert, Christoph, Jennifer Listgarten, Ying Liu, Carl M. Kadie, Robert
I. Davidson, and David Heckerman. 2011. “FaST Linear Mixed Models for
Genome-Wide Association Studies.” *Nature Methods* 8 (10): 833–35.
<https://doi.org/10.1038/nmeth.1681>.

Luke, Steven G. 2017. “Evaluating Significance in Linear Mixed-Effects
Models in R.” *Behavior Research Methods* 49 (4): 1494–502.
<https://doi.org/10.3758/s13428-016-0809-y>.

Magnusson, Kristoffer. 2015. *Using R and Lme/Lmer to Fit Different Two-
and Three-Level Longitudinal Models*. R Psychologist.
<https://rpsychologist.com/r-guide-longitudinal-lme-lmer>.

Pinheiro, José C., and Douglas M. Bates. 2000. *Mixed-Effects Models in
S and S-PLUS*. Springer. <https://doi.org/10.1007/b98882>.

------------------------------------------------------------------------

Next article: [Run *many* vertex-wise linear mixed
models](https://seredef.github.io/verywise/articles/04-run-slurm-array.md)

[^1]: Check the [installation and system
    requirements](https://seredef.github.io/verywise/articles/00-installation-sys-requirements.md)
    and the [data
    format](https://seredef.github.io/verywise/articles/01-format-data.md)
    requirements.

[^2]: Threshold-free cluster enhancement needs the model to be refitted
    hundreds of times, which is only affordable in closed form: see the
    [multiple testing correction
    article](https://seredef.github.io/verywise/articles/11-multiple-testing-correction.html#which-models-can-be-permuted).

[^3]: See the [Data format
    article](https://seredef.github.io/verywise/articles/01-format-data.md).
