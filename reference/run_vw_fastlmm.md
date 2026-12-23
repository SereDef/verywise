# Run a vertex-wise linear mixed model in closed form (fast)

Fits a vertex-wise linear mixed model with **one random intercept**,
solving it in closed form and vectorized over vertices rather than
calling [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) once
per vertex. For the common `vw_thickness ~ ... + (1 | id)` design this
makes it dramatically faster than
[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md),
and it is the only mixed-model pipeline that can offer permutation-based
correction (`mtc = "tfce"`).

The price is generality: random slopes, nested and crossed random
effects are **not** supported and are rejected rather than approximated.
Use
[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)
for those.

## Usage

``` r
run_vw_fastlmm(
  formula,
  pheno,
  subj_dir,
  outp_dir = NULL,
  hemi = c("lh", "rh"),
  fs_template = "fsaverage",
  apply_cortical_mask = TRUE,
  folder_id = "folder_id",
  tolerate_surf_not_found = 20,
  REML = TRUE,
  weights = NULL,
  lambda_search = NULL,
  seed = 3108,
  n_cores = 1,
  chunk_size = 1000,
  mtc = "mcz",
  tfce_control = NULL,
  FS_HOME = Sys.getenv("FREESURFER_HOME"),
  fwhm = 10,
  mcz_thr = 30,
  cwp_thr = 0.025,
  save_optional_cluster_info = FALSE,
  save_ss = FALSE,
  save_residuals = FALSE,
  verbose = TRUE
)
```

## Arguments

- formula:

  A model formula with exactly one random intercept, in `lme4` syntax.
  The outcome should be a supported brain surface metric (see
  [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)).
  Example: `vw_thickness ~ age * sex + site + (1 | id)`.

- pheno:

  A `data.frame`/`tibble` with the phenotype data (in **long** format),
  a (list of) imputed dataset(s), or a path to a file. See
  [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md).

- subj_dir:

  Character string: path to the FreeSurfer data directory.

- outp_dir:

  Character string: output directory for results.

- hemi:

  Character string: `"lh"` (default) or `"rh"`.

- fs_template:

  Character string specifying the FreeSurfer template, see
  [`count_vertices()`](https://seredef.github.io/verywise/reference/count_vertices.md).
  Default: `"fsaverage"`.

- apply_cortical_mask:

  Logical, whether to exclude non-cortical vertices. Default: `TRUE`.

- folder_id:

  Character string naming the column in `pheno` holding the subject
  directory names. Default: `"folder_id"`.

- tolerate_surf_not_found:

  Integer: how many missing surface files to tolerate. Default: `20L`.

- REML:

  Logical. Optimize the restricted likelihood (`TRUE`, default) or the
  likelihood. Use `REML = FALSE` if you intend to compare models by AIC.
  Must be `FALSE` with `weights`.

- weights:

  Optional **participant-level** weights, e.g. inverse probability of
  participation weights: the name of a column in the phenotype data or a
  numeric vector with one value per row. They must be the same for all
  rows (visits) of a participant. The model is then fitted by weighted
  pseudo-likelihood and standard errors are cluster-robust; see
  "Weights" in Details. Default: `NULL` (no weights).

- lambda_search:

  Settings for the variance-ratio (\\\lambda = \tau^2/\sigma^2\\)
  search: a
  [`lambda_search_control()`](https://seredef.github.io/verywise/reference/lambda_search_control.md)
  object, a named `list` of its arguments (`grid`, `n_refine`,
  `n_refine_rounds`), or `NULL` (default) for the defaults. See Details.

- seed:

  Integer random seed. Default: 3108.

- n_cores:

  Integer number of CPU cores. Default: 1.

- chunk_size:

  Integer number of vertices per chunk. Default: 1000.

- mtc:

  Character vector: multiple testing correction strategy (or
  strategies), see the section below. Unlike the other mixed-model
  pipelines this one **does** support `"tfce"`. Default: `"mcz"`.

- tfce_control:

  Settings for `mtc = "tfce"`, built with
  [`tfce_control()`](https://seredef.github.io/verywise/reference/tfce_control.md).
  Required when `"tfce" %in% mtc`.

- FS_HOME:

  Character string: the FreeSurfer home directory.

- fwhm:

  Numeric smoothing kernel full-width half-maximum of the input
  surfaces. Default: 10.

- mcz_thr:

  Numeric cluster-forming threshold, as \\-10 \times \log\_{10}(p)\\.
  Default: 30 (i.e. p \< 0.001).

- cwp_thr:

  Numeric cluster-wise p-value threshold, in \[0, 0.05\]. Default:
  0.025.

- save_optional_cluster_info:

  Logical. Save additional output from the `mri_surfcluster` call (see
  [`compute_clusters()`](https://seredef.github.io/verywise/reference/compute_clusters.md))
  and, with `mtc = "tfce"`, the permutation null of each corrected term
  (`.tfce.perm.rds`). Default: `FALSE`.

- save_ss:

  Logical or character: whether (and where) to keep the super-subject
  matrix. Default: `FALSE`.

- save_residuals:

  Logical, whether to save the residual matrix. Default: `FALSE`.

- verbose:

  Logical. Default: `TRUE`.

## Value

A named `list` of
[bigstatsr::FBM](https://privefl.github.io/bigstatsr/reference/FBM-class.html)
objects: pooled `coef`, `se`, `p`, the fit statistics `mfit` (variance
ratio, ICC, conditional and marginal \\R^2\\, as in
[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md),
and AIC) and `resid`, plus one container per requested correction.
Results are also written to disk in `.mgh` format.

## Details

**How it works.** With a single random intercept the marginal covariance
is block diagonal, \\V = \sigma^2 (I + \lambda ZZ')\\, and its inverse
has the same shape. The whole fit at a given \\\lambda\\ then reduces to
*group sufficient statistics* of the design and the brain data, so a
chunk of vertices is solved with a handful of matrix products. Only the
single variance ratio \\\lambda\\ has to be searched for, which is done
on a grid and then refined by bracket narrowing (see
[`lambda_search_control()`](https://seredef.github.io/verywise/reference/lambda_search_control.md)).

This is the same algebra that powers the federated pipeline
([`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md)),
generalized from study sites to arbitrary grouping factors.

**Tuning the variance-ratio search.** The defaults need no attention in
normal use. `lambda_search` groups the three knobs that change them:

    # Grid only, no refinement: faster, but leaves a few percent of
    # discretisation error on the variance components
    lambda_search = lambda_search_control(n_refine_rounds = 0)

    # A plain named list works too, and is completed with the defaults
    lambda_search = list(grid = seq(0, 5, by = 0.01))

`grid` is the coarse pass that locates the optimum; `n_refine` is how
many points each refinement round places inside the winning bracket, and
`n_refine_rounds` how many times that narrowing repeats. Precision is
multiplicative in the rounds while the cost is only additive, which is
why both are exposed rather than one.
[`lambda_search_control()`](https://seredef.github.io/verywise/reference/lambda_search_control.md)
has the full account, including when changing them is worth it (rarely)
and when the grid itself needs widening.

**Agreement with `lme4`.** Fixed effects and their standard errors agree
with
[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)
to within a few tenths of a percent, and the variance components to
about one percent, which is orders of magnitude inside their own
sampling uncertainty. The residual difference is the discretization of
\\\lambda\\; raise `n_refine_rounds` in `lambda_search` if you need
more, though see
[`lambda_search_control()`](https://seredef.github.io/verywise/reference/lambda_search_control.md)
for why that is unlikely to matter.

**p-values.** Wald *t*-tests with \\n - p\\ residual degrees of freedom
(with `REML = TRUE` or `FALSE` alike), as in
[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md).
\\n - p\\ counts observations, not participants, so for between-subject
terms it is liberal when there are few participants (the
"between-within" rule would give roughly the number of participants
minus the number of between-subject terms; Pinheiro & Bates, 2000,
section 2.4.2). This is negligible at typical cohort sizes.

**Weights.** `weights` are participant-level sampling weights, such as
the inverse probability of taking part, used to generalise the estimates
to a target population. Each participant's log-likelihood contribution
is multiplied by their weight (pseudo-likelihood with level-2 weights;
Pfeffermann et al., 1998; Rabe-Hesketh & Skrondal, 2006), with maximum
likelihood (`REML = FALSE`), and the standard errors are cluster-robust
(sandwich over participants, with a \\K/(K-1)\\ factor and \\K - 1\\
degrees of freedom for \\K\\ participants). The estimates match
`WeMix::mix()` with level-2 weights. The weights are scale invariant
(multiplying all of them by a constant changes nothing), and the AIC is
not reported, since it is not defined for a pseudo-likelihood. TFCE is
not available with weights: its permutation null is built from
model-based standard errors.

Weights that differ between visits of the same participant (e.g. inverse
probability of attrition at each wave) are not supported, because in a
mixed model they would have to be split into a participant and a
conditional visit part. If dropout is explained by observed variables
(missing at random), include them in the model (with their interactions,
if they modify the effects of interest) and fit it without weights: the
mixed model is then unbiased. `lme4` weights
([`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md))
are precision weights and not a substitute.

**Not supported.** Any random-effect structure other than a single
intercept is rejected with a pointer to
[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md).

## Multiple testing correction

Not every pipeline supports every strategy:

|  |  |  |  |
|----|----|----|----|
| **function** | **model** | **`mtc` options** | **default** |
| [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md) | single-level linear model | `"mcz"`, `"rft"`, `"fdr"`, `"tfce"` | `"mcz"` |
| `run_vw_fastlmm()` | linear mixed model, one random intercept, closed form | `"mcz"`, `"rft"`, `"fdr"`, `"tfce"` | `"mcz"` |
| [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md) | linear mixed model, any `lme4` structure | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
| [`run_vw_slowlmm()`](https://seredef.github.io/verywise/reference/run_vw_slowlmm.md) | linear mixed model, no template refit | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
| [`run_vw_meta()`](https://seredef.github.io/verywise/reference/run_vw_meta.md) | random-effects meta-analysis | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
| [`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md) | federated / distributed linear mixed model | `"fdr"`, and `"mcz"`/`"rft"` with a supplied `fwhm` | `"fdr"` |
| [`run_voxw_lmm()`](https://seredef.github.io/verywise/reference/run_voxw_lmm.md) | voxel-wise linear mixed model | `"fdr"` only, not configurable | `"fdr"` |

`mtc` accepts a **vector**, so several strategies can be combined in one
run (e.g. `mtc = c("mcz", "rft")`); each writes its own output maps.

**Why only some pipelines offer `"tfce"`.** It needs a permutation null,
i.e. the whole statistic map refitted hundreds of times, which is only
affordable where the model is solved in closed form and vectorized over
vertices:
[`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md)
and `run_vw_fastlmm()`. The
[`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html)-based pipelines
fit one model per vertex, so the same null would mean hundreds of
thousands of optimizer runs per permutation.

For repeated measures, observations are also not freely exchangeable.
`run_vw_fastlmm()` handles that with restricted permutation, shuffling
within and between the exchangeability blocks its grouping factor
induces.

**Why the cluster-wise methods are restricted in two pipelines.**
[`run_voxw_lmm()`](https://seredef.github.io/verywise/reference/run_voxw_lmm.md)
works on volumes, while the machinery here is surface-based (`mris_fwhm`
and `mri_surfcluster`), so they are unavailable there.
[`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md)
only ever sees per-site sufficient statistics, never individual-level
data, so it cannot *estimate* a smoothness: no site fits a model
locally, so the residuals `mris_fwhm` measures are never computed
anywhere. It accepts one through its `fwhm` argument instead, and then
corrects clusters normally. Nothing can be permuted there either way,
which is why `"tfce"` stays out.

**Why `"mcz"` is not always available in practice.** It needs the Monte
Carlo simulation tables that FreeSurfer only ships for `fsaverage`. At a
lower-resolution `fs_template` there is nothing to look up, so
`verywise` falls back to `"rft"`, which tests the same cluster-wise
hypothesis with a Gaussian random field approximation instead of a
simulation. The approximation needs a smoothness (FWHM) well above the
vertex spacing (about 0.7 mm at `fsaverage`, 1.5 at `fsaverage6`, 2.9 at
`fsaverage5`, 5.7 at `fsaverage4` and 10.6 at `fsaverage3`), so results
on the coarsest templates are exploratory. The substitution is reported
at runtime, and the outputs name the method that actually ran
(`rft_clust`, `*.grf.*`, and `multiple_testing_correction` in the model
summary).

**Choosing the cluster-forming threshold.** The Monte Carlo and random
field methods assume a Gaussian spatial autocorrelation. In Greve &
Fischl (2018) they kept the false positive rate near 5% for thickness
and volume with a cluster-forming threshold of p \< 0.001
(`mcz_thr = 30`), or p \< 0.005 with FWHM \> 10 mm. For surface area
they needed both p \< 0.001 and FWHM \> 10 mm; at more liberal
thresholds the rate rose to 20-30%. Permutation-based correction
(`"tfce"`) makes no such assumption.

**Smoothness of mixed models.** The smoothness is estimated from the
marginal residuals, \\y - X\hat\beta\\, which keep the (smooth)
subject-level deviations. This is what drives the statistic of
between-subject terms; for within-subject terms it overestimates the
smoothness, which is conservative.

**Two hemispheres.** Each call analyses one hemisphere. The default
cluster-wise threshold (`cwp_thr = 0.025`) and the default TFCE
threshold (`tfce_control(p = 0.025)`) are 0.05 Bonferroni-corrected for
the two hemispheres. The FDR correction counts the vertices of the
template's cortex mask, so the number of tests is the same for every
model.

**What is recorded.** Each correction writes its own maps (see
`vignette("11-multiple-testing-correction")` for the file names). TFCE
writes `.tfce.p.mgh`, `.maxt.p.mgh` and `.tfce.sig.ocn.mgh` for the
terms in `tfce_control(terms = )`, plus the permutation null
(`.tfce.perm.rds`) with `save_optional_cluster_info = TRUE`. The
`.model.summary.yml` file reports:

- `multiple_testing_correction`: the corrections actually applied;

- `cluster_correction`: the settings of each cluster-forming method that
  ran (`mcz`, `rft`, `tfce`);

- `results`: one entry per term, with `coef_summary` and, for each
  cluster-forming method that ran on that term, `n_<method>_clusters`
  and (when there are clusters) `<method>_cluster_summary`, one row per
  cluster. The TFCE rows give the vertex with the largest \|t\| as
  `peak_id`, and the number of the cluster's vertices that are
  significant on their own (`maxt.p <= p`) as `n_maxt_sig`. `peak_id` is
  numbered from 0, as in FreeSurfer, for every method.

See `vignette("11-multiple-testing-correction")` for how to choose
between them.

Greve, D.N. & Fischl, B. (2018). False positive rates in surface-based
anatomical analysis. *NeuroImage*, 171, 6-14.
[doi:10.1016/j.neuroimage.2017.12.072](https://doi.org/10.1016/j.neuroimage.2017.12.072)

## References

Pfeffermann, D., Skinner, C.J., Holmes, D.J., Goldstein, H. & Rasbash,
J. (1998). Weighting for unequal selection probabilities in multilevel
models. *Journal of the Royal Statistical Society: Series B*, 60(1),
23-40.
[doi:10.1111/1467-9868.00106](https://doi.org/10.1111/1467-9868.00106)

Pinheiro, J.C. & Bates, D.M. (2000). *Mixed-Effects Models in S and
S-PLUS*. Springer. [doi:10.1007/b98882](https://doi.org/10.1007/b98882)

Rabe-Hesketh, S. & Skrondal, A. (2006). Multilevel modelling of complex
survey data. *Journal of the Royal Statistical Society: Series A*,
169(4), 805-827.
[doi:10.1111/j.1467-985X.2006.00426.x](https://doi.org/10.1111/j.1467-985X.2006.00426.x)

## See also

[`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)
for the general (`lme4`) mixed model,
[`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md)
for single-level models, and
`vignette("11-multiple-testing-correction")`.

## Author

Serena Defina, 2026.
