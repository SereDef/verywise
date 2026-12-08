# vw_tfce rejects an invalid tail

    Code
      vw_tfce(c(1, 1, 1), tri, n_verts = 3, dh = 1, tail = 0)
    Condition
      Error in `vw_tfce()`:
      ! `tail` must be "2", "1" or "-1".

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

