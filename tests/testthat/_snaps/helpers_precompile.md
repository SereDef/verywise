# precompile_fastlmm rejects degenerate groupings

    Code
      precompile_fastlmm(y ~ age + (1 | id), list(one), verbose = FALSE)
    Condition
      Error in `precompile_fastlmm()`:
      x "id" has only 1 level.
      > A random intercept needs at least 2 groups; use `run_vw_lm()` if there is no clustering.

---

    Code
      precompile_fastlmm(y ~ age + (1 | nope), list(dat), verbose = FALSE)
    Condition
      Error in `precompile_fastlmm()`:
      ! Grouping variable "nope" is not in the phenotype data.

# precompile_fastlmm requires a consistent grouping across imputations

    Code
      precompile_fastlmm(y ~ age + (1 | id), list(a, b), verbose = FALSE)
    Condition
      Error in `precompile_fastlmm()`:
      x The grouping variable "id" differs across imputed datasets.
      i Random-effect groupings should not be imputed.

# precompile_fastlmm rejects unsuitable participant weights

    Code
      precompile_fastlmm(y ~ age + (1 | id), list(dat), weights = "wp", verbose = FALSE)
    Condition
      Error in `precompile_fastlmm()`:
      x Participant weights need `REML = FALSE`.
      i The weighted pseudo-likelihood has no restricted (REML) version.
    Code
      precompile_fastlmm(y ~ age + (1 | id), list(dat), REML = FALSE, weights = "w",
      verbose = FALSE)
    Condition
      Error in `precompile_fastlmm()`:
      x `weights` are not constant within "id".
      i `run_vw_fastlmm()` takes participant-level weights (e.g. the inverse probability of taking part). Weights that differ between visits (e.g. for dropout) are not supported: include the variables that predict dropout in the model instead, and fit it without weights. See the article "Weights, selection and dropout" on the package website.

# precompile_fastlmm rejects a rank-deficient design

    Code
      precompile_fastlmm(y ~ age + dup + (1 | id), list(dat), verbose = FALSE)
    Condition
      Error in `precompile_fastlmm()`:
      x The design matrix is rank deficient (rank 2 < 3 terms).
      > Check for collinear or constant predictors in your model: "(Intercept)", "age", or "dup".

# the brain must enter the model linearly

    Code
      precompile_lm(f, list(d), verbose = FALSE)
    Condition
      Error:
      x The brain measure "vw_thickness" must enter `formula` linearly.
      i Main effects and interactions (e.g. `vw_thickness * sex`) are supported; transformations such as `log()`, `poly()`, `I(x^2)` or `scale()` are not.
      > Transform the brain data before the analysis instead.

---

    Code
      precompile_lm(f, list(d), verbose = FALSE)
    Condition
      Error:
      x The brain measure "vw_thickness" must enter `formula` linearly.
      i Main effects and interactions (e.g. `vw_thickness * sex`) are supported; transformations such as `log()`, `poly()`, `I(x^2)` or `scale()` are not.
      > Transform the brain data before the analysis instead.

---

    Code
      precompile_lm(f, list(d), verbose = FALSE)
    Condition
      Error:
      x The brain measure "vw_thickness" must enter `formula` linearly.
      i Main effects and interactions (e.g. `vw_thickness * sex`) are supported; transformations such as `log()`, `poly()`, `I(x^2)` or `scale()` are not.
      > Transform the brain data before the analysis instead.

---

    Code
      precompile_lm(f, list(d), verbose = FALSE)
    Condition
      Error:
      x The brain measure "vw_thickness" must enter `formula` linearly.
      i Main effects and interactions (e.g. `vw_thickness * sex`) are supported; transformations such as `log()`, `poly()`, `I(x^2)` or `scale()` are not.
      > Transform the brain data before the analysis instead.

# the outcome must be numeric

    Code
      precompile_lm(sex ~ vw_thickness + age, list(d), verbose = FALSE)
    Condition
      Error in `FUN()`:
      x The outcome in `formula` must be a single numeric variable.
      i Got <factor>.

# precompile_lm refuses mixed model formulas

    Code
      precompile_lm(vw_thickness ~ age + (1 | id), list(d), verbose = FALSE)
    Condition
      Error in `precompile_lm()`:
      x `formula` contains random-effect terms.
      > Use `run_vw_lmm()` for (multi-level) mixed models.

# precompile_lm catches rank deficient and inconsistent designs

    Code
      precompile_lm(vw_thickness ~ age + age2, list(d), verbose = FALSE)
    Condition
      Error in `precompile_lm()`:
      x The design matrix is rank deficient (rank 2 < 3 terms).
      > Check for collinear or constant predictors in your model: "(Intercept)", "age", or "age2".

---

    Code
      precompile_lm(vw_thickness ~ age + sex, list(d1, d2), verbose = FALSE)
    Condition
      Error in `build_model_frames()`:
      ! Missing pattern is inconsistent across imputations.

---

    Code
      precompile_lm(vw_thickness ~ age, list(d3), weights = "w", verbose = FALSE)
    Condition
      Error in `build_model_frames()`:
      ! `weights` must be strictly positive and finite.

