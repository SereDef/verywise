# permutations refuse non-brain terms and brain interactions

    Code
      make_perm_fun(tpl, k = 3L, perm = pm)
    Condition
      Error in `make_perm_fun()`:
      x With the brain as exposure, TFCE can only test the brain term, in a model without brain interactions.
      i Tested: "age"; brain terms: "vw_thickness".

---

    Code
      make_perm_fun(tpl2, k = 2L, perm = pm)
    Condition
      Error in `make_perm_fun()`:
      x With the brain as exposure, TFCE can only test the brain term, in a model without brain interactions.
      i Tested: "vw_thickness"; brain terms: "vw_thickness" and "vw_thickness:sexM".

# fit_reduced_lm rejects an out-of-range column

    Code
      fit_reduced_lm(template, k = 0, perm_inv = pm$inv)
    Condition
      Error in `fit_reduced_lm()`:
      ! Tested column 0 is outside the design matrix (3 columns).

---

    Code
      fit_reduced_lm(template, k = 4, perm_inv = pm$inv)
    Condition
      Error in `fit_reduced_lm()`:
      ! Tested column 4 is outside the design matrix (3 columns).

