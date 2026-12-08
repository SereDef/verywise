# imp2list() validates column names of a list of datasets

    Code
      imp2list(list(a, data.frame(z = 1)))
    Condition
      Error in `imp2list()`:
      ! The supplied datasets (in the list) do not share column names.

---

    Code
      imp2list(list(a, matrix(1:2, 1)))
    Condition
      Error in `imp2list()`:
      ! Some provided datasets (in the list) do not have column names.

---

    Code
      imp2list(list(matrix(1:2, 1), matrix(1:2, 1)))
    Condition
      Error in `imp2list()`:
      ! The provided datasets (in the list) do not have column names.

