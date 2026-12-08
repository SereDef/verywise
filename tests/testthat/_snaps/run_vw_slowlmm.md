# run_vw_slowlmm rejects a formula without random effects

    Code
      run_vw_slowlmm(formula = vw_area ~ sex + age, pheno = fs3_pheno, subj_dir = fs3_dir,
      outp_dir = withr::local_tempdir(), fs_template = "fsaverage3", verbose = FALSE)
    Message
      -- Linear mixed model --- verywise <version> --
    Condition
      Error in `run_vw_slowlmm()`:
      x `formula` has no random effects, e.g. `(1 | id)`.
      i Use `run_vw_lm()` for single-level models.

