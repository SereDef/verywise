# unpack_fastlmm_formula rejects crossed and nested groupings

    Code
      unpack_fastlmm_formula(vw_area ~ age + (1 | id) + (1 | site))
    Condition
      Error in `unpack_fastlmm_formula()`:
      x `formula` has 2 random-effect terms.
      i `run_vw_fastlmm()` solves a single random intercept in closed form, which needs exactly one grouping factor.
      > Use `run_vw_lmm()` for crossed or nested random effects.

---

    Code
      unpack_fastlmm_formula(vw_area ~ age + (1 | site / id))
    Condition
      Error in `unpack_fastlmm_formula()`:
      x `formula` has 2 random-effect terms.
      i `run_vw_fastlmm()` solves a single random intercept in closed form, which needs exactly one grouping factor.
      > Use `run_vw_lmm()` for crossed or nested random effects.

---

    Code
      unpack_fastlmm_formula(vw_area ~ age + (1 | site:id))
    Condition
      Error in `unpack_fastlmm_formula()`:
      x `formula` groups by `site:id`, which is not a single variable.
      i `run_vw_fastlmm()` needs one grouping factor; nested (`a/b`) and interaction (`a:b`) groupings are not supported.
      > Use `run_vw_lmm()`, or precompute the grouping as one column.

# the brain can be found on either side of the formula

    Code
      get_brain_role(vw_area ~ vw_thickness + age)
    Condition
      Error in `get_brain_role()`:
      x Brain measures found on both sides of `formula`: "vw_area" and "vw_thickness".
      i Only one brain measure per model is supported, either as the outcome or as the exposure.

---

    Code
      get_brain_role(bmi ~ vw_area + vw_thickness)
    Condition
      Error in `get_brain_role()`:
      x More than one brain measure on the right-hand side of `formula`: "vw_area" and "vw_thickness".
      i Only one brain measure per model is supported.

---

    Code
      get_brain_role(bmi + age ~ vw_area)
    Condition
      Error in `get_brain_role()`:
      x When the brain measure is the exposure, `formula` needs a single (phenotype) outcome variable on its left-hand side.
      i For example: `bmi ~ vw_area + age + sex`.

# unpack_fastlmm_formula rejects a model with no random effect

    Code
      unpack_fastlmm_formula(vw_area ~ age + sex)
    Condition
      Error in `unpack_fastlmm_formula()`:
      x `formula` has no random effect.
      > Add a random intercept, e.g. `+ (1 | id)`, or use `run_vw_lm()` for a single-level model.

---

    Code
      unpack_fastlmm_formula(vw_area ~ age)
    Condition
      Error in `unpack_fastlmm_formula()`:
      x `formula` has no random effect.
      > Add a random intercept, e.g. `+ (1 | id)`, or use `run_vw_lm()` for a single-level model.

# unpack_fastlmm_formula rejects random slopes

    Code
      unpack_fastlmm_formula(vw_area ~ age + (age | id))
    Condition
      Error in `unpack_fastlmm_formula()`:
      x `formula` has a random slope: `(age | id)`.
      i `run_vw_fastlmm()` only supports a random intercept, `(1 | group)`.
      > Use `run_vw_lmm()` for random slopes.

---

    Code
      unpack_fastlmm_formula(vw_area ~ age + (1 + age | id))
    Condition
      Error in `unpack_fastlmm_formula()`:
      x `formula` has a random slope: `(1 + age | id)`.
      i `run_vw_fastlmm()` only supports a random intercept, `(1 | group)`.
      > Use `run_vw_lmm()` for random slopes.

---

    Code
      unpack_fastlmm_formula(vw_area ~ age + (age | id))
    Condition
      Error in `unpack_fastlmm_formula()`:
      x `formula` has a random slope: `(age | id)`.
      i `run_vw_fastlmm()` only supports a random intercept, `(1 | group)`.
      > Use `run_vw_lmm()` for random slopes.

