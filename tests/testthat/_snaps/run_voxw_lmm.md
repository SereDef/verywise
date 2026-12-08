# run_voxw_lmm errors on invalid inputs

    Code
      run_voxw_lmm(formula = vw_value ~ age + sex + (1 | participant_id), pheno = bad_pheno,
      ss_file = ss_file, brain_template = 3, outp_dir = out_dir, n_cores = 1,
      verbose = FALSE)
    Message
      -- Linear mixed model --- verywise <version> --
    Condition
      Error:
      ! object 'age' not found

---

    Code
      run_voxw_lmm(formula = voxel_value ~ age + sex + (1 | participant_id), , pheno = pheno,
      ss_file = ss_file, outp_dir = out_dir, chunk_size = 0, n_cores = 1, verbose = FALSE)
    Message
      -- Linear mixed model --- verywise <version> --
    Condition
      Error in `check_numeric_param()`:
      ! brain_template must be a single numeric value.

