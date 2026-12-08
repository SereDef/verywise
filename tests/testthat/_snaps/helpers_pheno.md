# read_pheno_file throws error for unsupported extensions

    Code
      read_pheno_file(pheno_file)
    Condition
      Error in `read_pheno_file()`:
      x Cannot read 'lh.area.fwhm10.fsaverage3.mgh': unsupported file type "mgh".
      i Use a '.rds', '.csv', '.sav' or '.txt' file, or read the data into R yourself.

# read_pheno_file throws error if file is not found

    Code
      read_pheno_file("non_existent_file.txt")
    Condition
      Error in `read_pheno_file()`:
      ! 'non_existent_file.txt' does not exist.

# load_pheno can refuse imputed data

    Code
      load_pheno(data_list, formula = vw_area ~ age, folder_id = NULL, allow_imputed = FALSE,
      verbose = FALSE)
    Condition
      Error in `load_pheno()`:
      x `pheno` contains 2 (imputed) datasets, but this pipeline takes a single one.
      i Pool or select the imputed datasets before running it.

