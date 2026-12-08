# read_pheno_file throws error for unsupported extensions

    Code
      read_pheno_file(pheno_file)
    Condition
      Error in `read_pheno_file()`:
      ! Unsupported file extension. Please either provide one of: .rds, .csv, .sav, or .txt, or read the file in yourself.

# read_pheno_file throws error if file is not found

    Code
      read_pheno_file("non_existent_file.txt")
    Condition
      Error in `read_pheno_file()`:
      ! non_existent_file.txt file not found.

