# lambda_search_control sorts, de-duplicates and validates the grid

    Code
      lambda_search_control(grid = c(0, -1))
    Condition
      Error in `check_lambda_grid()`:
      x `grid` must be finite and non-negative.
      i See `lambda_search_control()`.

---

    Code
      lambda_search_control(grid = c(0, NA))
    Condition
      Error in `check_lambda_grid()`:
      x `grid` must be finite and non-negative.
      i See `lambda_search_control()`.

---

    Code
      lambda_search_control(grid = numeric(0))
    Condition
      Error in `check_lambda_grid()`:
      x `grid` must be finite and non-negative.
      i See `lambda_search_control()`.

---

    Code
      lambda_search_control(n_refine = -1)
    Condition
      Error in `check_numeric_param()`:
      ! n_refine must be between: 0 and 1000.

---

    Code
      lambda_search_control(n_refine_rounds = 2.5)
    Condition
      Error in `check_numeric_param()`:
      ! n_refine_rounds must be an integer.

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

