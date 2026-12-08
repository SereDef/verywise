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

