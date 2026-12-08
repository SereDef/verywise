# as_mgh builds an MGH-like list and rejects non-vectors

    Code
      as_mgh(matrix(1:4, 2))
    Condition
      Error in `as_mgh()`:
      ! `x` must be a vector, not <matrix/array>.

