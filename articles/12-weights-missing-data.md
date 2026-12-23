# Weights, selection and dropout

Cohort studies lose people. Some never take part, others drop out after
the first scan, and the ones who stay are rarely a random subset. A
common fix is **inverse probability weighting** (IPW): give more weight
to the participants who resemble the ones you lost.

This article covers when you need weights at all, and which `verywise`
function does what with them. Short version:

| situation | what to do |
|----|----|
| dropout that observed variables explain (missing at random) | **no weights**: an unweighted mixed model with those variables in it |
| selection *into* the study (participant-level weights) | `run_vw_fastlmm(weights = )` |
| cross-sectional data (one scan per participant) with IPW | `run_vw_lm(weights = , se_type = "robust")` |
| visit-level dropout weights | not supported: use the unweighted mixed model above |
| time-varying confounding | not supported (needs visit-level IPW, see below) |
| `lme4` weights (`run_vw_lmm(weights = )`) with IPW | **don’t** |

## Do I need weights at all?

Often not. Under **missing at random** (MAR), i.e. when whether someone
drops out depends only on things you observed, a likelihood-based mixed
model is already unbiased without any weights ([Laird
1988](#ref-laird1988); [Little and Rubin 2019](#ref-little2019)). Every
observed visit of a participant stays in the model, so dropout explained
by their *earlier* data is handled automatically. What the model needs
is the variables that predict dropout. So the default recommendation is:

> **Fit an unweighted mixed model that includes the variables that
> predict dropout.**

Three conditions make this work:

1.  **Effect modifiers.** If the effect you care about may *differ* by a
    dropout predictor (e.g. the age effect differs by SES, and low-SES
    participants drop out more), include the interaction, with the
    predictor centred at the baseline (or target population) mean:
    `vw_thickness ~ (age + sex) * ses_c + (1 | id)`. Centring keeps the
    main coefficient the population-average effect. A main effect alone
    is not enough in that case.
2.  **No lagged outcomes.** Don’t add the previous measurement of the
    outcome as a covariate. The model already conditions on it (all of a
    person’s visits are in there), and adding it plus a random intercept
    changes both the model and the estimand. In vertex-wise analyses,
    dropout is driven by phenotypes anyway, not by that vertex’s earlier
    thickness.
3.  **No covariates affected by the exposure.** Use baseline
    (pre-exposure) variables. If a time-varying dropout predictor is
    itself affected by earlier exposure (time-varying confounding),
    adjusting for it blocks part of the effect: that case needs
    visit-level IPW ([Robins et al. 2000](#ref-robins2000)), which
    `verywise` does not support.

Note that the estimate is now *conditional* on the covariates you added.
In a linear model without interactions this is the same number as the
marginal effect (unless the covariate is a confounder); with
interactions, the centring takes care of it.

What this does **not** fix is **selection into the study**: people who
never took part have no data at all. To generalise to a target
population you need participant-level weights, or adjustment plus
standardisation to that population. That is what weights are for. For a
gentle overview of IPW vs. likelihood and multiple imputation, see
Seaman and White ([2013](#ref-seaman2013)).

## Which weights, where

### Participant-level weights: `run_vw_fastlmm()`

Weights that are constant within a participant (e.g. the inverse
probability of taking part) belong at the *participant level* of the
mixed model ([Pfeffermann et al. 1998](#ref-pfeffermann1998);
[Rabe-Hesketh and Skrondal 2006](#ref-rabehesketh2006)).
[`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
fits exactly that: each participant’s likelihood contribution is
multiplied by their weight (pseudo-likelihood, the same estimator as
`WeMix::mix()` with level-2 weights), with cluster-robust standard
errors.

``` r

run_vw_fastlmm(
  vw_thickness ~ age * sex + site + (1 | id),
  pheno = pheno,
  subj_dir = "/path/to/freesurfer/subjects",
  REML = FALSE,        # required: pseudo-likelihood is ML only
  weights = "ipw",     # one value per participant, repeated on each row
  mtc = "mcz"          # "tfce" is not available with weights
)
```

The weights must be the same on every row of a participant (otherwise
you get an error), and multiplying them all by a constant changes
nothing. The AIC is not reported, since a pseudo-likelihood has none.

### Visit-level weights: not supported

Some weights change from visit to visit, e.g. the inverse probability of
still being in the study at each wave. These cannot simply go into a
mixed model. They would have to be split into a participant part and a
conditional visit part, and with few visits per participant the visit
part makes the estimates (mostly of the variance components) depend on
how the weights are scaled ([Pfeffermann et al.
1998](#ref-pfeffermann1998); [Rabe-Hesketh and Skrondal
2006](#ref-rabehesketh2006)). Outside mixed models, the standard
approach is weighted estimating equations (a weighted GEE with an
independence working correlation and a cluster-robust sandwich) ([Robins
et al. 1995](#ref-robins1995)).

`verywise` does not offer either.
[`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
stops with an error if the weights are not constant within a
participant.
[`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md)
is a single-level model for one observation per participant, so its
standard errors (even with `se_type = "robust"`) would ignore that
visits of the same person are correlated, and they would be too small.

In practice you rarely need visit-level weights. When dropout is
explained by variables you observed, the unweighted mixed model with
those variables (and, where they modify the effects, their centred
interactions) is unbiased, as the simulation below shows. The exception
is time-varying confounding ([Robins et al. 2000](#ref-robins2000)),
which needs dedicated software.

### Why not `lme4` weights?

`run_vw_lmm(weights = )` passes the weights to `lme4`, which treats them
as **precision weights** (an observation with weight 2 has half the
residual variance). That is a different thing. In a mixed model, a
participant’s influence then grows with their weight only until the
random-intercept variance takes over, so heavily under-represented
participants are not up-weighted enough. Adding cluster-robust standard
errors (e.g. `clubSandwich`) fixes the standard errors, not this bias in
the estimate.

## A small simulation

To make this concrete: 300 simulated cohorts with 3 visits each. The
effects of a between-subject exposure $`x`$ (true population effect 0.5)
and of time $`t`$ (0.3) both depend on an auxiliary variable $`A`$ that
drives selection or dropout. Mean estimates over the replicates (Monte
Carlo SE ≤ 0.005):

| scenario | estimator | $`x`$ (0.5) | $`t`$ (0.3) |
|----|----|----|----|
| **selection into the study** on $`A`$ | unweighted LMM | 1.002 | 0.602 |
|  | `lmer(weights = ipw)` | 0.869 | 0.301 |
|  | weighted GEE (not in `verywise`) | 0.506 | 0.301 |
|  | participant-level pseudo-likelihood (`run_vw_fastlmm`) | 0.506 | 0.301 |
| **visit-level dropout** on $`A`$ | unweighted LMM | 0.458 | 0.151 |
|  | `lmer(weights = ipw)` | 0.466 | 0.212 |
|  | weighted GEE (not in `verywise`) | 0.501 | 0.297 |
|  | unweighted LMM, $`A`$ as a main effect | 0.454 | 0.191 |
|  | unweighted LMM, interactions with centred $`A`$ | **0.498** | **0.298** |

Three take-aways:

- `lmer(weights = ipw)` removes only part of the bias for the
  between-subject effect, and with visit-level weights it is biased for
  both. It is only right for within-subject terms with
  participant-constant weights.
- Under selection into the study, participant-level pseudo-likelihood
  (`run_vw_fastlmm`) recovers the population effects, like the weighted
  GEE. Its robust confidence intervals also had nominal (95%) coverage
  in a separate check.
- Under dropout, the unweighted mixed model works as well as the
  weighted GEE *once the dropout predictor and its interactions are in
  the model*. As a main effect only, it doesn’t.

All of this assumes the effects differ by the selection variable. If
they don’t, the unweighted model is unbiased and weighting only adds
variance.

## References

Laird, Nan M. 1988. “Missing Data in Longitudinal Studies.” *Statistics
in Medicine* 7 (1–2): 305–15. <https://doi.org/10.1002/sim.4780070131>.

Little, Roderick J. A., and Donald B. Rubin. 2019. *Statistical Analysis
with Missing Data*. 3rd ed. Wiley.
<https://doi.org/10.1002/9781119482260>.

Pfeffermann, Danny, Chris J. Skinner, David J. Holmes, Harvey Goldstein,
and Jon Rasbash. 1998. “Weighting for Unequal Selection Probabilities in
Multilevel Models.” *Journal of the Royal Statistical Society: Series B
(Statistical Methodology)* 60 (1): 23–40.
<https://doi.org/10.1111/1467-9868.00106>.

Rabe-Hesketh, Sophia, and Anders Skrondal. 2006. “Multilevel Modelling
of Complex Survey Data.” *Journal of the Royal Statistical Society:
Series A (Statistics in Society)* 169 (4): 805–27.
<https://doi.org/10.1111/j.1467-985X.2006.00426.x>.

Robins, James M., Miguel Ángel Hernán, and Babette Brumback. 2000.
“Marginal Structural Models and Causal Inference in Epidemiology.”
*Epidemiology* 11 (5): 550–60.
<https://doi.org/10.1097/00001648-200009000-00011>.

Robins, James M., Andrea Rotnitzky, and Lue Ping Zhao. 1995. “Analysis
of Semiparametric Regression Models for Repeated Outcomes in the
Presence of Missing Data.” *Journal of the American Statistical
Association* 90 (429): 106–21.
<https://doi.org/10.1080/01621459.1995.10476493>.

Seaman, Shaun R., and Ian R. White. 2013. “Review of Inverse Probability
Weighting for Dealing with Missing Data.” *Statistical Methods in
Medical Research* 22 (3): 278–95.
<https://doi.org/10.1177/0962280210395740>.
