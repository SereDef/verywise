# Model fit and model comparisons

Running a vertex-wise analysis with `verywise` means fitting a model
hundreds of thousands of times. It better be a good model. So in this
article we go over some considerations around estimation method,
convergence, and model fit that are particularly important to ensure the
best model.

We talk about:

- what convergence warnings mean and when to act on them,
- the choice between REML and ML estimation,
- how to interpret per-vertex model fit statistics,
- how to compare model specifications vertex-wise.

## Convergence

### Singular fits

A singular model is one where one or more random-effect variance
components are estimated at (or near) zero, or where random effects are
perfectly correlated.

This may happen at vertices with very low signal, and is not necessarily
cause for alarm. However, if singular fits affect many of your vertices
(e.g. \> 30%), the random structure you specified is likely too complex
for the data and should be simplified (e.g. remove a random slope or
switch from correlated to uncorrelated random effects).

Singular fits are also sometimes caused by too few random-effect levels
(e.g. \< 5 groups; see more info
[here](https://bbolker.github.io/mixedmodels-misc/glmmFAQ.html#singular-fits)).

`run_vw_lmm` and `run_vw_slowlmm` flag singular fits per vertex in
`<hemi>.<measure>.singular.mgh` (1 = singular; with multiple imputation,
the proportion of imputed datasets in which the fit was singular), and
print the overall percentage at the end of the run. In `run_vw_fastlmm`
the equivalent is a variance ratio of exactly 0 (see
`<hemi>.<measure>.lambda.mgh`), also counted in the run summary.

### Other convergence warnings

Any other warnings emitted by `lme4` during a vertex-wise run are logged
in `<hemi>.<measure>.issues.log`. The most common ones are failed
convergence warnings: the optimizer did not reach a satisfactory
solution. They come in a variety of flavours, but you can resolve most
of them using `lmm_control` (e.g. a different optimizer, or more
iterations with `optCtrl = list(maxfun = 1e5)`).

> Note: do not dismiss failed convergence warnings, parameter estimates
> are unreliable when the models do not converge.

The default `lmm_control = lmerControl(calc.derivs = FALSE)` skips the
finite-difference gradient and Hessian that `lme4` computes *after*
optimization to double-check convergence. This speeds up fitting without
changing the estimates or standard errors, and optimizer warnings and
singular fits are still logged. What you lose are the derivative-based
convergence warnings (which, in large samples, are often false alarms
anyway). While tuning your model, use `lmm_control = lmerControl()` to
get them back.

## Model fit statistics

Each pipeline writes its own fit statistics, one map per statistic. With
multiple imputation, each is averaged over the imputed datasets.

| pipeline | file suffix | statistic |
|----|----|----|
| `run_vw_lmm`, `run_vw_slowlmm` | `.singular.mgh` | singular fit flag (see above) |
|  | `.aic.mgh` | AIC |
|  | `.r2c.mgh` | conditional $`R^2`$ |
|  | `.r2m.mgh` | marginal $`R^2`$ |
|  | `.icc1.mgh`, `.icc2.mgh`, … | ICC, one per grouping factor, numbered in the order listed under `model_fit: ICC` in the model summary |
| `run_vw_fastlmm` | `.lambda.mgh` | variance ratio $`\lambda = \tau^2/\sigma^2`$ |
|  | `.icc.mgh` | ICC, $`\lambda/(1+\lambda)`$ |
|  | `.r2c.mgh` | conditional $`R^2`$ (as in `run_vw_lmm`) |
|  | `.r2m.mgh` | marginal $`R^2`$ (as in `run_vw_lmm`) |
|  | `.aic.mgh` | AIC (not with `weights`) |
| `run_vw_lm` | `.r2.mgh`, `.r2adj.mgh` | $`R^2`$ and adjusted $`R^2`$ |
|  | `.sigma.mgh` | residual standard deviation |
|  | `.aic.mgh` | AIC |

All files are prefixed with `<hemi>.<measure>`,
e.g. `lh.thickness.r2m.mgh`.

### ICC, marginal and conditional R²

For the mixed models, three complementary statistics help you get a more
complete picture of the model ([Nakagawa and Schielzeth
2013](#ref-nakagawa2013); [Nakagawa et al. 2017](#ref-nakagawa2017)):

- The **marginal $`R^2`$** captures the variance explained by the fixed
  effects alone, relative to the total variance (fixed + random +
  residual).
- The **conditional $`R^2`$** captures the variance explained by the
  fixed and random effects together (i.e. the full model).
- The **intra-class correlation** (ICC) of a grouping factor is the
  share of the *non-fixed* variance (random + residual) that is due to
  that factor: how much participants (or sites) differ from each other,
  beyond what the predictors explain. A high ICC confirms that the
  random effect captures meaningful clustering.

> ICC close to 1: people differ a lot and each person’s visits agree
> closely. The measure is reliable over time, which is typical of good
> structural data. ICC close to 0: visits of the same person are about
> as different as visits from different people. Either noise dominates
> at that vertex (poor registration, edge of cortex, artefacts) or
> there’s little real difference between people there. At 0 the random
> intercept does nothing and the model reduces to an ordinary regression
> (which `lme4` would call a singular fit).

For example, in a longitudinal study, a large ICC with a small marginal
$`R^2`$ suggests that most of the variance comes from stable
inter-individual differences that your predictors do not explain.

**With random slopes** the variance a random effect contributes depends
on the slope variable, so it is averaged over your observations
([Johnson 2014](#ref-johnson2014)). Two consequences: the values depend
on how the slope variable is centred (centre it at a meaningful value,
e.g. baseline age), and the ICC is an *average* ICC over the observed
values of that variable, not a single correlation.

Using the [plotting
functions](https://seredef.github.io/verywise/articles/09-visualize-results.md)
you can visualize spatial patterns in these maps (find them with
[`get_maps()`](https://seredef.github.io/verywise/reference/get_maps.md),
e.g. `get_maps(res_dir, "r2m", measure = "area")`), revealing for
example which cortical regions are most strongly associated with the
fixed-effect predictors (marginal $`R^2`$).

## Model comparison

The vertex-wise `.aic.mgh` maps are useful for *comparing model
specifications*, for example, when deciding whether to include a fixed
or random term. They are not interpretable as standalone global fit
metrics. More on AIC for mixed models
[here](https://bbolker.github.io/mixedmodels-misc/glmmFAQ.html#can-i-use-aic-for-mixed-models-how-do-i-count-the-number-of-degrees-of-freedom-for-a-random-effect).

Two models can only be compared on the **same measure, hemisphere and
observations**: an AIC of `thickness` and one of `area`, or of two
samples, are on different scales. AIC values have no meaning on their
own, only their differences do.

### Comparing two models with `compare_fit()`

[`compare_fit()`](https://seredef.github.io/verywise/reference/compare_fit.md)
finds the fit maps of two models in your results folder (with
[`get_maps()`](https://seredef.github.io/verywise/reference/get_maps.md),
see [Inspect and compare
results](https://seredef.github.io/verywise/articles/08-inspect-results.md)),
takes their difference vertex by vertex and summarises it:

``` r

cf <- compare_fit(
  res_dir = "path/to/results",
  model = c("agesqr", "sexint"),  # difference: agesqr - sexint
  measure = "area",
  map = "aic"                     # or any fit map both models have, e.g. "r2m"
)
cf  # one row per hemisphere and cut-off
```

It prints the distribution of the difference and, for each cut-off, the
percentage of vertices where the first model is lower
(`agesqr << sexint`) or higher than the second by more than the cut-off.
For the AIC the default cut-offs are `c(0, 2)`: lower is better, and a
difference of more than 2 is the usual rule of thumb for one that
matters. Pass your own with `cutoffs =`. For other maps (e.g. `"r2m"`,
where *higher* is better) the default is `0`.

[`compare_fit()`](https://seredef.github.io/verywise/reference/compare_fit.md)
reads the model summaries too, and **warns** when the comparison is not
valid: when the two models were fitted to a different number of
observations, when one was fitted by REML and the other by maximum
likelihood, or when both were fitted by REML but have different fixed
effects (see below).

To see *where* in the brain one specification fits better, plot the same
difference with
[`plot_vw_diff()`](https://seredef.github.io/verywise/reference/plot_vw_diff.md):

``` r

aic <- get_maps("path/to/results", "aic", model = c("agesqr", "sexint"), measure = "area")
plot_vw_diff(aic$agesqr, aic$sexint, label_a = "agesqr", label_b = "sexint")
```

### REML vs. ML

The mixed-model pipelines take a `REML` argument (***Restricted maximum
likelihood***). It is `TRUE` by default, which gives less biased
estimates of the variance components.

However, when comparing models with ***different fixed-effects terms***
via AIC, you should fit them using ML (`REML = FALSE`): REML likelihoods
of models with different fixed effects are not comparable. Models
differing only in their random-effects structure can be compared using
REML fits. The REML setting of each run is recorded in its model
summary, and
[`compare_fit()`](https://seredef.github.io/verywise/reference/compare_fit.md)
warns when it rules the comparison out.

### With multiple imputation

With imputed data, the AIC map is the *average* over the imputed
datasets. That is a fine descriptive summary, but not a formal
comparison: its penalty does not account for the information lost to
missing data ([Claeskens and Consentino 2008](#ref-claeskens2008)). For
a formal comparison of a few candidate models, use pooled tests on a
region of interest or a peak vertex, outside `verywise`:

- **nested models**: the pooled Wald test (D1, Li et al.
  ([1991](#ref-li1991))) or the pooled likelihood-ratio test (D3, Meng
  and Rubin ([1992](#ref-meng1992))),
  e.g. [`mice::D1()`](https://amices.org/mice/reference/D1.html) and
  [`mice::D3()`](https://amices.org/mice/reference/D3.html);
- **variable selection**: Wald tests on the pooled estimates (Rubin’s
  rules) are a good default ([Wood et al. 2008](#ref-wood2008)).

### A simple workflow

1.  **Tune at low resolution.** Fit the candidate models at
    `fs_template = "fsaverage4"` or `"fsaverage5"` with `REML = FALSE`
    (only if they differ in fixed effects) and `mtc = "fdr"`: this is
    fast, and nothing here is final.
2.  **Compare.** Look at
    [`compare_fit()`](https://seredef.github.io/verywise/reference/compare_fit.md)
    and
    [`plot_vw_diff()`](https://seredef.github.io/verywise/reference/plot_vw_diff.md)
    of the AIC maps, at the percentage of singular fits
    ([`summarize_results()`](https://seredef.github.io/verywise/reference/summarize_results.md)
    shows it for every model), and at the `issues.log`. Prefer the
    simpler model unless the more complex one fits clearly better over
    large parts of the cortex.
3.  **Check formally where it matters.** With imputed data, confirm the
    choice with D1/D3 at a few regions of interest.
4.  **Fit the final model** at `fsaverage`, with `REML = TRUE` (unless
    you need its AIC) and your correction of choice.

## References

Claeskens, Gerda, and Fabrizio Consentino. 2008. “Variable Selection
with Incomplete Covariate Data.” *Biometrics* 64 (4): 1062–69.
<https://doi.org/10.1111/j.1541-0420.2008.01003.x>.

Johnson, Paul C. D. 2014. “Extension of Nakagawa & Schielzeth’s
R$`^2_{GLMM}`$ to Random Slopes Models.” *Methods in Ecology and
Evolution* 5 (9): 944–46. <https://doi.org/10.1111/2041-210X.12225>.

Li, Kim-Hung, Trivellore E. Raghunathan, and Donald B. Rubin. 1991.
“Large-Sample Significance Levels from Multiply Imputed Data Using
Moment-Based Statistics and an F Reference Distribution.” *Journal of
the American Statistical Association* 86 (416): 1065–73.
<https://doi.org/10.1080/01621459.1991.10475152>.

Meng, Xiao-Li, and Donald B. Rubin. 1992. “Performing Likelihood Ratio
Tests with Multiply-Imputed Data Sets.” *Biometrika* 79 (1): 103–11.
<https://doi.org/10.1093/biomet/79.1.103>.

Nakagawa, Shinichi, Paul C. D. Johnson, and Holger Schielzeth. 2017.
“The Coefficient of Determination R$`^2`$ and Intra-Class Correlation
Coefficient from Generalized Linear Mixed-Effects Models Revisited and
Expanded.” *Journal of the Royal Society Interface* 14 (134): 20170213.
<https://doi.org/10.1098/rsif.2017.0213>.

Nakagawa, Shinichi, and Holger Schielzeth. 2013. “A General and Simple
Method for Obtaining R$`^2`$ from Generalized Linear Mixed-Effects
Models.” *Methods in Ecology and Evolution* 4 (2): 133–42.
<https://doi.org/10.1111/j.2041-210x.2012.00261.x>.

Wood, Angela M., Ian R. White, and Patrick Royston. 2008. “How Should
Variable Selection Be Performed with Multiply Imputed Data?” *Statistics
in Medicine* 27 (17): 3227–46. <https://doi.org/10.1002/sim.3177>.
