# compute_tfce_dh errors on a degenerate map

    Code
      compute_tfce_dh(rep(0, 10))
    Condition
      Error in `compute_tfce_dh()`:
      x The statistic map is empty or constant, so TFCE has nothing to integrate over.
      i Check the '.issues.log' file: did any vertex fit?

---

    Code
      compute_tfce_dh(rep(NA_real_, 10))
    Condition
      Error in `compute_tfce_dh()`:
      x The statistic map is empty or constant, so TFCE has nothing to integrate over.
      i Check the '.issues.log' file: did any vertex fit?

# vw_tfce requires an explicit, positive dh

    Code
      vw_tfce(c(1, 1, 1), tri, n_verts = 3)
    Condition
      Error in `vw_tfce()`:
      x `dh` must be a single positive number.
      > Use `compute_tfce_dh()` on the observed map, and reuse that value for every permutation.

---

    Code
      vw_tfce(c(1, 1, 1), tri, n_verts = 3, dh = 0)
    Condition
      Error in `vw_tfce()`:
      x `dh` must be a single positive number.
      > Use `compute_tfce_dh()` on the observed map, and reuse that value for every permutation.

---

    Code
      vw_tfce(c(1, 1, 1), tri, n_verts = 3, dh = -1)
    Condition
      Error in `vw_tfce()`:
      x `dh` must be a single positive number.
      > Use `compute_tfce_dh()` on the observed map, and reuse that value for every permutation.

# vw_tfce rejects an invalid tail

    Code
      vw_tfce(c(1, 1, 1), tri, n_verts = 3, dh = 1, tail = 0)
    Condition
      Error in `vw_tfce()`:
      ! `tail` must be "2", "1" or "-1".

# tfce_control validates its arguments

    Code
      tfce_control(terms = 1)
    Condition
      Error in `tfce_control()`:
      x `terms` must be a character vector of model term names.
      i These are listed in the 'stack_names.txt' output file.

---

    Code
      tfce_control(terms = character(0))
    Condition
      Error in `tfce_control()`:
      x `terms` must be a character vector of model term names.
      i These are listed in the 'stack_names.txt' output file.

---

    Code
      tfce_control(terms = NA_character_)
    Condition
      Error in `tfce_control()`:
      x `terms` must be a character vector of model term names.
      i These are listed in the 'stack_names.txt' output file.

---

    Code
      tfce_control(terms = "a", nperm = 0)
    Condition
      Error in `check_numeric_param()`:
      ! nperm must be between: 1 and 1e+06.

---

    Code
      tfce_control(terms = "a", nperm = 10.5)
    Condition
      Error in `check_numeric_param()`:
      ! nperm must be an integer.

---

    Code
      tfce_control(terms = "a", tail = 3)
    Condition
      Error in `check_numeric_param()`:
      ! tail must be one of: -1, 1, or 2.

---

    Code
      tfce_control(terms = "a", n_steps = 1)
    Condition
      Error in `check_numeric_param()`:
      ! n_steps must be between: 2 and 1000.

---

    Code
      tfce_control(terms = "a", p = 1.5)
    Condition
      Error in `check_numeric_param()`:
      ! p must be between: 0 and 1.

