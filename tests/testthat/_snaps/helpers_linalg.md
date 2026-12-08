# sum_rows_by_group errors on a non-contiguous group index

    Code
      verywise:::sum_rows_by_group(X, c(1L, 1L, 3L, 3L), 3L)
    Condition
      Error in `verywise:::sum_rows_by_group()`:
      ! Group index is not contiguous: expected 3 groups, found 2.

