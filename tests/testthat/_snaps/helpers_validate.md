# check_lambda_search rejects typos rather than ignoring them

    Code
      check_lambda_search(list(n_refine_round = 0L))
    Condition
      Error in `check_lambda_search()`:
      x Unknown `lambda_search` element: n_refine_round.
      i Expected grid, n_refine, or n_refine_rounds.
      > See `lambda_search_control()`.

---

    Code
      check_lambda_search(list(0L))
    Condition
      Error in `check_lambda_search()`:
      x Every element of `lambda_search` must be named.
      i Expected grid, n_refine, or n_refine_rounds.

---

    Code
      check_lambda_search(c(0, 1, 2))
    Condition
      Error in `check_lambda_search()`:
      x `lambda_search` must be built with `lambda_search_control()`, or be a named list of its arguments.
      i Got <numeric>.
      > A bare grid now goes in the grid element: `lambda_search = list(grid = ...)`.

# check_formula only allows the brain as exposure when asked

    Code
      check_formula(bmi ~ vw_thickness + age)
    Condition
      Error in `check_formula()`:
      x The brain measure "vw_thickness" is on the right-hand side of `formula`.
      i Brain measures as exposure are only supported by `run_vw_lm()`.
      > Here, the brain measure must be the outcome, e.g. `vw_thickness ~ age + sex`.

---

    Code
      check_formula(bmi ~ vw_banana + age, allow_exposure = TRUE)
    Condition
      Error in `check_measure()`:
      x "banana" is not a brain surface measure.
      i Use one of "thickness", "area", "area.pial", "curv", "jacobian_white", "pial", "pial_lgi", "sulc", "volume", "w_g.pct", "white.H", or "white.K", e.g. `vw_thickness ~ age`.

---

    Code
      check_pheno_data(d, "folder_id", iq ~ vw_thickness + age)
    Condition
      Error in `check_pheno_data()`:
      ! Variable "iq" is specified in the formula but not present in the data.

# check_hemi errors on nonexistent files

    Code
      check_hemi("nonexistent_file.mgh", "fsaverage")
    Condition
      Error in `check_hemi()`:
      ! "nonexistent_file.mgh" file not found: 'nonexistent_file.mgh'

# check_hemi errors if vector length < declared fsaverage

    Code
      res <- check_hemi(short_vec, "fsaverage")
    Condition
      Error in `check_hemi()`:
      ! short_vec vector length (100) does not match fsaverage template (163842), set `fs_template` to the correct resolution.

# check_hemi warns on mismatched vector lengths

    Code
      res <- check_hemi(long_vec, "fsaverage3")
    Message
      ! long_vec vector length (10000) does not match fsaverage3 template (642), I
        will try to subset it.

# check_mask validates logical inputs

    Code
      check_mask(c(1, 2, 3), "fsaverage")
    Condition
      Error in `check_mask()`:
      ! `c(1, 2, 3)` must be a logical vector or NULL.

# check_tfce_control rejects missing or malformed settings

    Code
      check_tfce_control(NULL, fs_template = "fsaverage3", hemi = "lh", verbose = FALSE)
    Condition
      Error in `check_tfce_control()`:
      x `mtc` includes "tfce", but no `tfce_control` was given.
      > TFCE needs a permutation run per term, so the term(s) to correct must be named: `tfce_control = tfce_control(terms = "age")`.

---

    Code
      check_tfce_control(list(terms = "age"), fs_template = "fsaverage3", hemi = "lh",
      verbose = FALSE)
    Condition
      Error in `check_tfce_control()`:
      x `tfce_control` must be built with `tfce_control()`.
      i Got <list>.

---

    Code
      check_tfce_control(tfce_control(), fs_template = "fsaverage3", hemi = "lh",
      verbose = FALSE)
    Condition
      Error in `check_tfce_control()`:
      x `tfce_control` does not name any term to correct.
      > Set `tfce_control(terms = ...)` using the names in the 'stack_names.txt' output file.

# check_formula works with valid and invalid input

    Code
      check_formula(bad_formula)
    Condition
      Error in `check_formula()`:
      ! `formula` must be a formula, e.g. `vw_thickness ~ age`.

---

    Code
      check_formula(bad_metric)
    Condition
      Error in `check_measure()`:
      x "charliexcx" is not a brain surface measure.
      i Use one of "thickness", "area", "area.pial", "curv", "jacobian_white", "pial", "pial_lgi", "sulc", "volume", "w_g.pct", "white.H", or "white.K", e.g. `vw_thickness ~ age`.

# check_measure rejects invalid metrics

    Code
      check_measure(invalid_metric)
    Condition
      Error in `check_measure()`:
      x "charliexcx" is not a brain surface measure.
      i Use one of "thickness", "area", "area.pial", "curv", "jacobian_white", "pial", "pial_lgi", "sulc", "volume", "w_g.pct", "white.H", or "white.K", e.g. `vw_thickness ~ age`.

# check_data_list validates structure and contents

    Code
      check_data_list(list(), "folder_id", good_formula)
    Condition
      Error in `check_data_list()`:
      ! `data_list` must be a non-empty list of data frames.

---

    Code
      check_data_list(bad_data_list, "folder_id", good_formula)
    Condition
      Error in `check_data_list()`:
      ! The (imputed) datasets must have the same rows and columns.

---

    Code
      check_data_list(shuffled_data_list, "folder_id", good_formula)
    Condition
      Error in `check_data_list()`:
      ! The (imputed) datasets must have the same rows and columns.

---

    Code
      check_data_list(bad_data_list, "folder_id", good_formula)
    Condition
      Error in `check_pheno_data()`:
      ! Folder ID "folder_id" not found in data.

---

    Code
      check_data_list(bad_data_list, "folder_id", good_formula)
    Condition
      Error in `check_pheno_data()`:
      ! Folder ID "folder_id" contains missing values. This is not allowed, please remove any NAs.

---

    Code
      check_data_list(bad_data_list, "folder_id", good_formula)
    Condition
      Error in `check_pheno_data()`:
      ! Folder IDs must be unique. "folder_id" contains duplicates.

---

    Code
      check_data_list(bad_data_list, "folder_id", good_formula)
    Condition
      Error in `check_pheno_data()`:
      ! Variable "sex" is specified in the formula but not present in the data.

# check_weights validates weight input correctly

    Code
      check_weights("missing_weight", df)
    Condition
      Error in `check_weights()`:
      ! Weights column "missing_weight" is not in the phenotype data.

---

    Code
      check_weights(short_weight_vector, df)
    Condition
      Error in `check_weights()`:
      ! `weights` must have one value per row of the phenotype data (4), not 2.

---

    Code
      check_weights(bad_weight_format1, df)
    Condition
      Error in `check_weights()`:
      ! `weights` must be a column name or a numeric vector, not <character>.

---

    Code
      check_weights(bad_weight_format2, df)
    Condition
      Error in `check_weights()`:
      ! `weights` must be a column name or a numeric vector, not <list>.

# check_cores adjusts the number of cores and warns

    Code
      check_cores(0)
    Condition
      Error in `check_cores()`:
      ! `n_cores` should be an integer that is 1 or higher.

# check_numeric_param: non-numeric errors

    Code
      check_numeric_param(x)
    Condition
      Error in `check_numeric_param()`:
      ! x must be a single numeric value.

# check_numeric_param: non-scalar errors

    Code
      check_numeric_param(x)
    Condition
      Error in `check_numeric_param()`:
      ! x must be a single numeric value.

# check_numeric_param: integer constraint errors

    Code
      check_numeric_param(x, integer = TRUE)
    Condition
      Error in `check_numeric_param()`:
      ! x must be an integer.

# check_numeric_param: range constraint errors

    Code
      check_numeric_param(x, lower = 1, upper = 10)
    Condition
      Error in `check_numeric_param()`:
      ! x must be between: 1 and 10.

---

    Code
      check_numeric_param(y, lower = 1, upper = 10)
    Condition
      Error in `check_numeric_param()`:
      ! y must be between: 1 and 10.

# check_numeric_param: set membership errors

    Code
      check_numeric_param(x, set = c(2, 3, 4))
    Condition
      Error in `check_numeric_param()`:
      ! x must be one of: 2, 3, or 4.

# check_mtc rejects unknown strategies

    Code
      check_mtc("nonsense")
    Condition
      Error in `check_mtc()`:
      x Unknown multiple testing correction: "nonsense".
      i Choose one or more of: "mcz", "rft", "fdr", or "tfce".

---

    Code
      check_mtc(c("fdr", "bogus"))
    Condition
      Error in `check_mtc()`:
      x Unknown multiple testing correction: "bogus".
      i Choose one or more of: "mcz", "rft", "fdr", or "tfce".

# check_mtc rejects non-character and empty input

    Code
      check_mtc(42)
    Condition
      Error in `check_mtc()`:
      x `mtc` must be a character vector.
      i Choose one or more of: "mcz", "rft", "fdr", or "tfce".

---

    Code
      check_mtc(character(0))
    Condition
      Error in `check_mtc()`:
      x `mtc` must be a character vector.
      i Choose one or more of: "mcz", "rft", "fdr", or "tfce".

---

    Code
      check_mtc(NULL)
    Condition
      Error in `check_mtc()`:
      x `mtc` must be a character vector.
      i Choose one or more of: "mcz", "rft", "fdr", or "tfce".

# check_mtc gates tfce on the pipeline

    Code
      check_mtc("tfce", call_fn = "run_vw_lmm")
    Condition
      Error in `check_mtc()`:
      x "tfce" is not available in `run_vw_lmm()`.
      i Threshold-free cluster enhancement needs a permutation null, which is only affordable for models solved in closed form. `run_vw_lmm()` fits one model per vertex, so the same null would mean hundreds of thousands of optimizer runs per permutation.
      > Use `run_vw_lm()` for single-level models or `run_vw_fastlmm()` for a single random intercept, or choose "mcz", "rft", or "fdr" here.

---

    Code
      check_mtc("tfce")
    Condition
      Error in `check_mtc()`:
      x "tfce" is not available in `run_vw_lmm()`.
      i Threshold-free cluster enhancement needs a permutation null, which is only affordable for models solved in closed form. `run_vw_lmm()` fits one model per vertex, so the same null would mean hundreds of thousands of optimizer runs per permutation.
      > Use `run_vw_lm()` for single-level models or `run_vw_fastlmm()` for a single random intercept, or choose "mcz", "rft", or "fdr" here.

# check_mtc gives the registered reason for refusing tfce

    Code
      check_mtc("tfce", call_fn = "run_vw_lmm")
    Condition
      Error in `check_mtc()`:
      x "tfce" is not available in `run_vw_lmm()`.
      i Threshold-free cluster enhancement needs a permutation null, which is only affordable for models solved in closed form. `run_vw_lmm()` fits one model per vertex, so the same null would mean hundreds of thousands of optimizer runs per permutation.
      > Use `run_vw_lm()` for single-level models or `run_vw_fastlmm()` for a single random intercept, or choose "mcz", "rft", or "fdr" here.

---

    Code
      check_mtc("tfce", call_fn = fn)
    Condition
      Error in `check_mtc()`:
      x "tfce" is not available in `run_vw_meta()`.
      i Threshold-free cluster enhancement needs a permutation null, i.e. the model refitted under many relabellings of the individual-level data. `run_vw_meta()` never sees that data, only summary statistics, so there is nothing to permute at any price.
      > Choose "mcz", "rft", or "fdr" here, or run each site's own data through `run_vw_fastlmm()`, which permutes within exchangeability blocks.

---

    Code
      check_mtc("tfce", call_fn = fn)
    Condition
      Error in `check_mtc()`:
      x "tfce" is not available in `run_vw_fed_aggr()`.
      i Threshold-free cluster enhancement needs a permutation null, i.e. the model refitted under many relabellings of the individual-level data. `run_vw_fed_aggr()` never sees that data, only summary statistics, so there is nothing to permute at any price.
      > Choose "mcz", "rft", or "fdr" here, or run each site's own data through `run_vw_fastlmm()`, which permutes within exchangeability blocks.

---

    Code
      check_mtc("fdr", call_fn = "run_vw_notapipeline")
    Condition
      Error in `check_mtc()`:
      x `run_vw_notapipeline()` is not registered in `MTC_TFCE_SUPPORT`.
      i Whether a pipeline accepts "tfce" is recorded there, so that the decision is not spelled out at each call site.
      > Add an entry for it, see 'R/mtc_correct.R'.

# check_random_effects requires a random-effect term

    Code
      check_random_effects(vw_area ~ age)
    Condition
      Error:
      x `formula` has no random effects, e.g. `(1 | id)`.
      i Use `run_vw_lm()` for single-level models.

# check_se_type() validates the robust standard error settings

    Code
      check_se_type("model", "id", d, mtc = "mcz")
    Condition
      Error in `check_se_type()`:
      x `se_cluster` is only used with robust standard errors.
      > Set `se_type = "robust"`.

---

    Code
      check_se_type("robust", "nope", d, mtc = "mcz")
    Condition
      Error in `check_se_type()`:
      ! The `se_cluster` column "nope" is not in the phenotype data.

---

    Code
      check_se_type("robust", NULL, d, mtc = "tfce")
    Condition
      Error in `check_se_type()`:
      x "tfce" cannot be combined with robust standard errors.
      i Its permutation null is built from model-based standard errors, and permuting observations freely ignores the clusters.
      > Use "fdr", "mcz" or "rft".

