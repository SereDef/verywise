# run_vw_lm refuses TFCE on covariates with the brain as exposure

    Code
      run_vw_lm(formula = wisdom ~ vw_area + age + sex, pheno = fs3_pheno, subj_dir = fs3_dir,
      outp_dir = withr::local_tempdir(), hemi = "lh", fs_template = "fsaverage3",
      mtc = "tfce", tfce_control = tfce_control(terms = "age", nperm = 50), FS_HOME = "",
      verbose = FALSE)
    Message
      -- Linear model --- verywise <version> --
      \ Build (lh, area) super-subject matrix
      v Build (lh, area) super-subject matrix [<time>]
      
      \ Populate super-subject matrix
      v Populate super-subject matrix [<time>]
      
    Condition
      Error in `run_vw_lm()`:
      x With the brain as exposure, "tfce" can only correct the brain term, in a model without brain interactions.
      i Requested: "age"; brain term: "vw_area".
      > Use "fdr", "mcz" or "rft" for the other terms.

# run_vw_lm rejects mixed model formulas

    Code
      run_vw_lm(formula = vw_area ~ sex + age + (1 | id), pheno = pheno, subj_dir = subj_dir,
      outp_dir = withr::local_tempdir(), hemi = "lh", verbose = FALSE)
    Message
      -- Linear model --- verywise <version> --
    Condition
      Error in `run_vw_lm()`:
      x `formula` contains random-effect terms: ~ sex + age + (1 | id)
      > Use `run_vw_lmm()` for (multi-level) mixed models.

# run_vw_lm rejects save_cov with non-existent or wrong number of terms

    Code
      run_vw_lm(formula = test_formula, pheno = pheno, subj_dir = subj_dir, outp_dir = outp_dir,
        hemi = "lh", save_cov = "age", verbose = FALSE)
    Message
      -- Linear model --- verywise <version> --
    Condition
      Error in `check_cov_spec()`:
      ! Only one covariance can be extracted at the moment, specify 2 terms.

---

    Code
      run_vw_lm(formula = test_formula, pheno = pheno, subj_dir = subj_dir, outp_dir = outp_dir,
        hemi = "lh", save_cov = c("age", "not_a_real_term"), verbose = FALSE)
    Message
      -- Linear model --- verywise <version> --
    Condition
      Error in `check_cov_spec()`:
      ! Term "not_a_real_term" not present in the model.
      i Available terms: "(Intercept)", "sexMale", "age", or "wisdom"

# run_vw_lm rejects unknown corrections

    Code
      run_vw_lm(formula = test_formula, pheno = pheno, subj_dir = subj_dir, outp_dir = withr::local_tempdir(),
      mtc = "bogus", verbose = FALSE)
    Message
      -- Linear model --- verywise <version> --
    Condition
      Error in `check_mtc()`:
      x Unknown multiple testing correction: "bogus".
      i Choose one or more of: "mcz", "rft", "fdr", or "tfce".

# tfce is accepted here but rejected by the lme4-based pipelines

    Code
      run_vw_lm(formula = test_formula, pheno = pheno, subj_dir = subj_dir, outp_dir = withr::local_tempdir(),
      mtc = "tfce", verbose = FALSE)
    Message
      -- Linear model --- verywise <version> --
    Condition
      Error in `check_tfce_control()`:
      x `mtc` includes "tfce", but no `tfce_control` was given.
      > TFCE needs a permutation run per term, so the term(s) to correct must be named: `tfce_control = tfce_control(terms = "age")`.

---

    Code
      check_mtc("tfce", call_fn = "run_vw_lmm")
    Condition
      Error in `check_mtc()`:
      x "tfce" is not available in `run_vw_lmm()`.
      i Threshold-free cluster enhancement needs a permutation null, which is only affordable for models solved in closed form. `run_vw_lmm()` fits one model per vertex, so the same null would mean hundreds of thousands of optimizer runs per permutation.
      > Use `run_vw_lm()` for single-level models or `run_vw_fastlmm()` for a single random intercept, or choose "mcz", "rft", or "fdr" here.

# vw_tfce_threshold errors informatively on bad input

    Code
      vw_tfce_threshold(empty, "lh", "area", "age", fs_template = "fsaverage3",
        FS_HOME = "", verbose = FALSE)
    Condition
      Error in `vw_tfce_threshold()`:
      x Cannot find 'stack_names.txt' in '<tmp>/<dir>'.
      i Is this a verywise results directory?

---

    Code
      vw_tfce_threshold(outp_dir, "lh", "area", "age", fs_template = "fsaverage3",
        FS_HOME = "", verbose = FALSE)
    Condition
      Error in `vw_tfce_threshold()`:
      x No saved TFCE permutation null for "age".
      i Looked for '<tmp>/<dir>/lh.area.stack3.tfce.perm.rds'.
      > Re-run with `mtc = "tfce"` and `tfce_control(terms = "age")`.

---

    Code
      vw_tfce_threshold(outp_dir, "lh", "area", "nonexistent_term", fs_template = "fsaverage3",
        FS_HOME = "", verbose = FALSE)
    Condition
      Error in `vw_tfce_threshold()`:
      x Term "nonexistent_term" is not in 'stack_names.txt'.
      i Available terms: "(Intercept)", "sexMale", or "age".

# TFCE requires tfce_control naming valid terms

    Code
      run_vw_lm(vw_area ~ sex + age, fs3_pheno, subj_dir = fs3_dir, outp_dir = outp_dir,
      hemi = "lh", fs_template = "fsaverage3", mtc = "tfce", FS_HOME = "", verbose = FALSE)
    Message
      -- Linear model --- verywise <version> --
    Condition
      Error in `check_tfce_control()`:
      x `mtc` includes "tfce", but no `tfce_control` was given.
      > TFCE needs a permutation run per term, so the term(s) to correct must be named: `tfce_control = tfce_control(terms = "age")`.

---

    Code
      run_vw_lm(vw_area ~ sex + age, fs3_pheno, subj_dir = fs3_dir, outp_dir = outp_dir,
      hemi = "lh", fs_template = "fsaverage3", mtc = "tfce", tfce_control = tfce_control(),
      FS_HOME = "", verbose = FALSE)
    Message
      -- Linear model --- verywise <version> --
    Condition
      Error in `check_tfce_control()`:
      x `tfce_control` does not name any term to correct.
      > Set `tfce_control(terms = ...)` using the names in the 'stack_names.txt' output file.

---

    Code
      run_vw_lm(vw_area ~ sex + age, fs3_pheno, subj_dir = fs3_dir, outp_dir = outp_dir,
      hemi = "lh", fs_template = "fsaverage3", mtc = "tfce", tfce_control = tfce_control(
        terms = "iq"), FS_HOME = "", verbose = FALSE)
    Message
      -- Linear model --- verywise <version> --
      \ Build (lh, area) super-subject matrix
      v Build (lh, area) super-subject matrix [<time>]
      
      \ Populate super-subject matrix
      v Populate super-subject matrix [<time>]
      
    Condition
      Error in `correct_tfce()`:
      x Cannot correct unknown term: "iq".
      i This model's terms are: "(Intercept)", "sexMale", or "age".
      > These are the names in the 'stack_names.txt' output file.

