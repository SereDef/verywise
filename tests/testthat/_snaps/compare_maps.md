# vw_diff(a, b) is the same as one hemisphere at a time

    Code
      vw_diff(1:3, 3:1, lh_a = 1:3)
    Condition
      Error in `vw_diff()`:
      ! Give the maps either as `a` and `b`, or one hemisphere at a time (`lh_a`, `lh_b`, ...), not both.

# vw_corr ignores non-finite vertices and needs a hemisphere

    Code
      vw_corr(x, y)
    Condition
      Error in `vw_corr()`:
      ! Which hemisphere is `a`?
      i Pass `list(lh = ...)` or `list(rh = ...)`, or the path of a file whose name starts with "lh." or "rh.".

---

    Code
      vw_corr(x, y, mask = "none", label_a = "x", label_b = "y")
    Message
      i Correlation (pearson) between x and y
      * lh:   r = 1.000 (3 vertices)
    Output
        lh   rh both 
         1   NA    1 
      attr(,"n")
        lh   rh both 
         3    0    3 

# vw_overlap counts the shared cluster vertices

    Code
      vw_overlap(a, b, label_a = "m1", label_b = "m2")
    Message
      i Cluster overlap between m1 and m2
      * lh:   Dice = 0.667 (2 shared of 3 and 3 vertices)
      * rh:   Dice =   NA (0 shared of 0 and 0 vertices)
      * both: Dice = 0.667 (2 shared of 3 and 3 vertices)
    Output
             lh        rh      both 
      0.6666667        NA 0.6666667 
      attr(,"jaccard")
        lh   rh both 
       0.5   NA  0.5 
      attr(,"counts")
           a b both
      lh   3 3    2
      rh   0 0    0
      both 3 3    2

# compare_fit summarises the AIC difference with default cutoffs

    Code
      cf <- compare_fit(root, model = c("m1", "m2"), measure = "area")
    Condition
      Warning:
      One model was fitted by REML and the other by maximum likelihood.
      i Their AIC values are not comparable: refit both with `REML = FALSE`.
    Message
      i Difference map: m1 - m2 (1284 vertices)
             Min      Q1  Median    Mean      Q3     Max
          -3.000  -3.000  -3.000  -3.000  -3.000  -3.000
      * m1 < m2 in 1284 vertices (100%)
      * m1 > m2 in 0 vertices (0%)
      * m1 << m2 in 1284 vertices (100%) [cut-off: -2]
      * m1 >> m2 in 0 vertices (0%) [cut-off: 2]
      i Lower AIC is better: m1 < m2 counts the vertices where "m1" fits better.

# compare_fit takes other maps and cutoffs

    Code
      compare_fit(root, model = c("m1", "m2"), measure = "area", map = "r2c")
    Message
      i No "r2c" map for "m2"; left out.
    Condition
      Error in `compare_fit()`:
      ! Found a "r2c" map for only 1 of the two models.

# compare_fit warns when REML AICs compare different fixed effects

    Code
      invisible(compare_fit(root, c("m1", "m2"), "area", verbose = FALSE))
    Condition
      Warning:
      One model was fitted by REML and the other by maximum likelihood.
      i Their AIC values are not comparable: refit both with `REML = FALSE`.

---

    Code
      invisible(compare_fit(root, c("m1", "fast"), "area", hemi = "lh", verbose = FALSE))
    Condition
      Warning:
      "m1" and "fast" have different fixed effects but were fitted by REML.
      i REML AIC values cannot compare fixed effects: refit both with `REML = FALSE`.

# compare_fit warns when the models saw different observations

    Code
      invisible(compare_fit(root, c("m1", "fast"), "area", hemi = "lh", verbose = FALSE))
    Condition
      Warning:
      "m1" and "fast" were fitted to different numbers of observations (200 and 150).
      i AIC values are only comparable on the same observations.
      Warning:
      "m1" and "fast" have different fixed effects but were fitted by REML.
      i REML AIC values cannot compare fixed effects: refit both with `REML = FALSE`.

# compare_fit skips what old summaries did not record

    Code
      invisible(compare_fit(root, c("m1", "fast"), "area", hemi = "lh", verbose = FALSE))
    Condition
      Warning:
      "m1" and "fast" have different fixed effects but were fitted by REML.
      i REML AIC values cannot compare fixed effects: refit both with `REML = FALSE`.

# vw_contrast errors without the right covariance

    Code
      vw_contrast(root, model = "m1", term = c("age", "(Intercept)"), measure = "area")
    Condition
      Error in `vw_contrast()`:
      ! The covariance saved for "m1" is between "age" and "sex", not "age" and "(Intercept)".
      i Re-run with `save_cov = c("age", "(Intercept)")`.

---

    Code
      vw_contrast(root, model = "m2", term = c("age", "sex"), measure = "area")
    Message
      i No "se" map for "m2/age" and "m2/sex"; left out.
    Condition
      Error in `vw_contrast()`:
      ! No covariance between "age" and "sex" was saved for "m2" (lh).
      i Re-run `run_vw_lm()` with `save_cov = c("age", "sex")`.

---

    Code
      vw_contrast(root, term = c("age", "sex"), measure = "area")
    Condition
      Error in `vw_contrast()`:
      ! '<root>' holds several models: choose one with `model`.
      i Available: "fast", "main/m1", or "main/m2".

