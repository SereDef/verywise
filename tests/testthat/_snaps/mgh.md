# as_mgh builds an MGH-like list and rejects non-vectors

    Code
      as_mgh(matrix(1:4, 2))
    Condition
      Error in `as_mgh()`:
      ! as_mgh only support objects of class `vector` right now.

