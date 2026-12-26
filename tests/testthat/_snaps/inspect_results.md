# index_results errors on a folder without results

    Code
      index_results(withr::local_tempdir())
    Condition
      Error:
      ! No verywise result maps found in '<dir>'.
      i Is this the `outp_dir` of a verywise run?

# get_maps leaves out, with a message, what does not exist

    Code
      b <- get_maps(root, "aic", model = c("m1", "m2", "fast"), measure = "area",
      hemi = "rh")
    Message
      i No "aic" map for "fast"; left out.

# get_maps errors helpfully

    Code
      get_maps(root, "foo", measure = "area")
    Condition
      Error in `get_maps()`:
      ! No "foo" maps for measure "area".
      i Available maps: "aic", "cache.th30.abs.sig.ocn", "coef", "cov", "lambda", "mcz.clusters", "r2", "r2c", "se", "tfce.clusters", and "tfce.sig.ocn".

---

    Code
      get_maps(root, "aic", measure = "volume")
    Condition
      Error in `get_maps()`:
      ! No results for measure "volume" in '<root>'.
      i Available: "area" or "w_g.pct".

---

    Code
      get_maps(root, "aic", model = "m3", measure = "area")
    Condition
      Error in `get_maps()`:
      ! No model "m3" in '<root>'.
      i Available: "fast", "main/m1", or "main/m2".

---

    Code
      get_maps(root, "coef", model = c("m1", "m2", "fast"), term = c("a", "b"),
      measure = "area")
    Condition
      Error in `get_maps()`:
      ! `model` (3) and `term` (2) must have the same length, or one of them length 1.
      i They are paired element by element. For every combination, use `expand.grid(model = ..., term = ...)` and pass its columns.

---

    Code
      get_maps(root, "aic")
    Condition
      Error in `get_maps()`:
      ! Choose one `measure`.
      i Available: "area" or "w_g.pct".

# summarize_results prints an overview of every model

    Code
      smry <- summarize_results(root)
    Message
      i Results in:
        '<root>'
      
      -- fast ------------------------------------------------------ run_vw_fastlmm --
        `~ age + (1 | id)`
        200 observations
        area lh: 642 of 642 vertices analysed (low-resolution template) · correction: mcz
      i MCZ clusters
      * age: 1 clusters  |  10.0% of surface | 1.0000 [1.0000, 1.0000] * median coef [range]
      i TFCE clusters
      * age: 0 clusters  |   0.0% of surface |
      i Model fit
      * Variance ratio λ: 1.0000 [1.0000, 1.0000] * median [range]
      * sigma2:           2.0000 [2.0000, 2.0000]
      * AIC:              99.0000 [99.0000, 99.0000]
      * Zero random variance: 6 (1%)
      
      -- main/m1 ------------------------------------------------------- run_vw_lmm --
        `~ age + sex + (1 | id)`
        200 observations
        area lh: 592 of 642 vertices analysed (low-resolution template) · correction: mcz, tfce
      i MCZ clusters
      * (Intercept): 0 clusters  |   0.0% of surface |
      * age:         1 clusters  |   7.8% of surface | -0.0259 [-2.9931, 3.2291] * median coef [range]
      * sex:         0 clusters  |   0.0% of surface |
      i TFCE clusters
      * age:         1 clusters  |   6.2% of surface | -0.0259 [-2.9931, 3.2291] * median coef [range]
      i Model fit
      * Singular model fits: 3 (1%)
      * AIC: 100.0000 [100.0000, 100.0000] * median [range]
      * Conditional R²: 0.5000 [0.5000, 0.5000]
      * Marginal R²:    0.1000 [0.1000, 0.1000]
      * ICC id:         0.4000 [0.4000, 0.4000]
        area rh: 592 of 642 vertices analysed (low-resolution template) · correction: mcz, tfce
      i MCZ clusters
      * (Intercept): 0 clusters  |   0.0% of surface |
      * age:         1 clusters  |   7.8% of surface | 0.0063 [-3.3717, 3.4953] * median coef [range]
      * sex:         0 clusters  |   0.0% of surface |
      i TFCE clusters
      * age:         1 clusters  |   6.2% of surface | 0.0063 [-3.3717, 3.4953] * median coef [range]
      i Model fit
      * Singular model fits: 3 (1%)
      * AIC: 100.0000 [100.0000, 100.0000] * median [range]
      * Conditional R²: 0.5000 [0.5000, 0.5000]
      * Marginal R²:    0.1000 [0.1000, 0.1000]
      * ICC id:         0.4000 [0.4000, 0.4000]
      
      -- main/m2 -------------------------------------------------------- run_vw_lm --
        `~ sex + age`
        200 observations
        area lh: 592 of 642 vertices analysed (low-resolution template) · correction: mcz
      i MCZ clusters
      * sex: 0 clusters  |   0.0% of surface |
      * age: 1 clusters  |   7.8% of surface | 1.0000 [1.0000, 1.0000] * median coef [range]
      i Model fit
      * R²:          0.3000 [0.3000, 0.3000] * median [range]
      * Adjusted R²: 0.2800 [0.2800, 0.2800]
      * Residual SD: 1.0000 [1.0000, 1.0000]
      * AIC:         103.0000 [103.0000, 103.0000]
        area rh: 592 of 642 vertices analysed (low-resolution template) · correction: mcz
      i MCZ clusters
      * sex: 0 clusters  |   0.0% of surface |
      * age: 1 clusters  |   7.8% of surface | 1.0000 [1.0000, 1.0000] * median coef [range]
      i Model fit
      * R²:          0.3000 [0.3000, 0.3000] * median [range]
      * Adjusted R²: 0.2800 [0.2800, 0.2800]
      * Residual SD: 1.0000 [1.0000, 1.0000]
      * AIC:         103.0000 [103.0000, 103.0000]

# summarize_results prints a correction that found no clusters

    Code
      summarize_results(root, model = "m1", hemi = "lh")
    Message
      i Results in:
        '<root>'
      
      -- m1 ------------------------------------------------------------ run_vw_lmm --
        `~ age + sex + (1 | id)`
        200 observations
        area lh: 592 of 642 vertices analysed (low-resolution template) · correction: mcz, tfce
      i MCZ clusters
      * (Intercept): 0 clusters  |   0.0% of surface |
      * age:         0 clusters  |   0.0% of surface |
      * sex:         0 clusters  |   0.0% of surface |
      i TFCE clusters
      * age:         0 clusters  |   0.0% of surface |
      i Model fit
      * Singular model fits: 3 (1%)
      * AIC: 100.0000 [100.0000, 100.0000] * median [range]
      * Conditional R²: 0.5000 [0.5000, 0.5000]
      * Marginal R²:    0.1000 [0.1000, 0.1000]
      * ICC id:         0.4000 [0.4000, 0.4000]

# summarize_results filters models, measures and hemispheres

    Code
      summarize_results(root, measure = "volume")
    Condition
      Error in `summarize_results()`:
      ! No results for measure "volume".
      i Available: "area".

