# vw_tfce rejects a non-positive dh

    Code
      vw_tfce(c(1, 1, 1), tri, n_verts = 3, dh = 0)
    Condition
      Error in `vw_tfce()`:
      x `dh` must be `NULL` or a single positive number.
      i With `NULL`, the step is `max(abs(stat)) / n_steps`.

---

    Code
      vw_tfce(c(1, 1, 1), tri, n_verts = 3, dh = -1)
    Condition
      Error in `vw_tfce()`:
      x `dh` must be `NULL` or a single positive number.
      i With `NULL`, the step is `max(abs(stat)) / n_steps`.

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

