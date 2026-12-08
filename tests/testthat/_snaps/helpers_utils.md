# ensure_dir creates or checks path correctly

    Code
      ensure_dir(tmp)
    Condition
      Error in `ensure_dir()`:
      ! `tmp` specified ('<tmp>/<dir>/nonexistent_subdir') does not exist.

# write_stack_names writes or validates stack_names.txt

    Code
      write_stack_names(fixed_terms, tmp)
    Condition
      Error in `write_stack_names()`:
      x '<tmp>/<dir>' already has a 'stack_names.txt' file, with other terms than the model formula.
      i Results are never overwritten by mistake: use a different output directory for each model.
      > If you meant to overwrite them, delete the existing 'stack_names.txt' file first.

# find_stack looks a term up in stack_names.txt

    Code
      find_stack(dir, "sex")
    Condition
      Error:
      x Term "sex" is not in 'stack_names.txt'.
      i Available terms: "(Intercept)" or "age".

---

    Code
      find_stack(withr::local_tempdir(), "age")
    Condition
      Error:
      x Cannot find 'stack_names.txt' in '<tmp>/<dir>'.
      i Is this a verywise results directory?

