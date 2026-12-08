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
      ! A `stack_names.txt` file already exists in `<tmp>/<dir>` but its content looks different than expected from your formula. This is not allowed to avoid overwriting results by mistake. Please use different output directories for different models. If overwriting was intentional, please manually delete the existing `stack_names.txt` file.

