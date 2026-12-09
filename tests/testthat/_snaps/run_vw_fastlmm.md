# run_vw_fastlmm rejects formulas it cannot solve in closed form

    Code
      bad(vw_area ~ sex + age)
    Message
      -- Fast linear mixed model --- verywise <version> --
    Condition
      Error in `unpack_fastlmm_formula()`:
      x `formula` has no random effect.
      > Add a random intercept, e.g. `+ (1 | id)`, or use `run_vw_lm()` for a single-level model.

---

    Code
      bad(vw_area ~ age + (age | id))
    Message
      -- Fast linear mixed model --- verywise <version> --
    Condition
      Error in `unpack_fastlmm_formula()`:
      x `formula` has a random slope: `(age | id)`.
      i `run_vw_fastlmm()` only supports a random intercept, `(1 | group)`.
      > Use `run_vw_lmm()` for random slopes.

---

    Code
      bad(vw_area ~ age + (1 | id) + (1 | site))
    Message
      -- Fast linear mixed model --- verywise <version> --
    Condition
      Error in `unpack_fastlmm_formula()`:
      x `formula` has 2 random-effect terms.
      i `run_vw_fastlmm()` solves a single random intercept in closed form, which needs exactly one grouping factor.
      > Use `run_vw_lmm()` for crossed or nested random effects.

---

    Code
      bad(vw_area ~ age + (1 | site:id))
    Message
      -- Fast linear mixed model --- verywise <version> --
    Condition
      Error in `unpack_fastlmm_formula()`:
      x `formula` groups by `site:id`, which is not a single variable.
      i `run_vw_fastlmm()` needs one grouping factor; nested (`a/b`) and interaction (`a:b`) groupings are not supported.
      > Use `run_vw_lmm()`, or precompute the grouping as one column.

# run_vw_fastlmm fits participant weights by pseudo-likelihood

    Code
      run(mtc = "tfce")
    Message
      -- Fast linear mixed model --- verywise <version> --
    Condition
      Error in `run_vw_fastlmm()`:
      x "tfce" cannot be combined with `weights`.
      i Its permutation null is built from model-based standard errors, while weighted fits use cluster-robust ones.
      > Use "fdr", "mcz" or "rft".
    Code
      run(REML = TRUE)
    Message
      -- Fast linear mixed model --- verywise <version> --
    Condition
      Error in `run_vw_fastlmm()`:
      x Participant weights need `REML = FALSE`.
      i The weighted pseudo-likelihood has no restricted (REML) version.

# run_vw_fastlmm is reproducible and rejects bad input

    Code
      run_vw_fastlmm(test_formula, fs3_pheno, subj_dir = fs3_dir, outp_dir = withr::local_tempdir(),
      hemi = "lh", fs_template = "fsaverage3", mtc = "bogus", FS_HOME = "", verbose = FALSE)
    Message
      -- Fast linear mixed model --- verywise <version> --
    Condition
      Error in `check_mtc()`:
      x Unknown multiple testing correction: "bogus".
      i Choose one or more of: "mcz", "rft", "fdr", or "tfce".

---

    Code
      run_vw_fastlmm(test_formula, fs3_pheno, subj_dir = fs3_dir, outp_dir = withr::local_tempdir(),
      hemi = "lh", fs_template = "fsaverage3", mtc = "tfce", FS_HOME = "", verbose = FALSE)
    Message
      -- Fast linear mixed model --- verywise <version> --
    Condition
      Error in `check_tfce_control()`:
      x `mtc` includes "tfce", but no `tfce_control` was given.
      > TFCE needs a permutation run per term, so the term(s) to correct must be named: `tfce_control = tfce_control(terms = "age")`.

