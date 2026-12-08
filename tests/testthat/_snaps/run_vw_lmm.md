# the other pipelines reject the brain as exposure

    Code
      run_vw_lmm(formula = wisdom ~ vw_area + age + (1 | id), pheno = fs3_pheno,
      subj_dir = fs3_dir, outp_dir = withr::local_tempdir(), verbose = FALSE)
    Message
      -- Linear mixed model --- verywise <version> --
    Condition
      Error in `check_formula()`:
      x The brain measure "vw_area" is on the right-hand side of `formula`.
      i Brain measures as exposure are only supported by `run_vw_lm()`.
      > Here, the brain measure must be the outcome, e.g. `vw_thickness ~ age + sex`.

# run_vw_lmm rejects save_cov with non-existent or wrong number of terms

    Code
      run_vw_lmm(formula = test_formula, pheno = pheno, subj_dir = subj_dir,
        outp_dir = outp_dir, hemi = "lh", save_cov = "age", verbose = FALSE)
    Message
      -- Linear mixed model --- verywise <version> --
    Condition
      Error in `check_cov_spec()`:
      ! Only one covariance can be extracted at the moment, specify 2 terms.

---

    Code
      run_vw_lmm(formula = test_formula, pheno = pheno, subj_dir = subj_dir,
        outp_dir = outp_dir, hemi = "lh", save_cov = c("age", "not_a_real_term"),
        verbose = FALSE)
    Message
      -- Linear mixed model --- verywise <version> --
    Condition
      Error in `check_cov_spec()`:
      ! Term "not_a_real_term" not present in the model.
      i Available terms: "(Intercept)", "sexMale", "age", or "wisdom"

