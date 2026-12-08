# =============================================================================
# Phenotype loading: read a phenotype file or object (including multiply
# imputed data) and check it.
#
# Internal:
#   read_pheno_file()
#   load_pheno()
# =============================================================================

#' @title
#' Load "phenotype" file into R based on its extension
#'
#' @description
#' Takes a path to a file and reads it into memory.
#'
#' @details
#' The function checks if the file exists, identifies the file extension, and
#' loads the data accordingly. Supported file types: .csv, .rds, .sav, and .txt.
#'
#' @param pheno_str A character string specifying the file path.
#' @param verbose (default = TRUE).
#'
#' @return A data frame containing the loaded data
#' @noRd
read_pheno_file <- function(pheno_str, verbose=TRUE) {

  # Check that specified file exists
  if (!file.exists(pheno_str)) stop(paste0(pheno_str, " file not found."))

  # Extract file extension
  get_extension <- function(file) {
    file_name_vect <- strsplit(basename(file), split="\\.")[[1]] # split by "."
    file_extension <- file_name_vect[length(file_name_vect)] # pick last element
    return(file_extension)
  }
  file_extension <- get_extension(pheno_str)

  # Load the file based on its extension
  if (file_extension == "csv") {
    data <- utils::read.csv(pheno_str)
  } else if (file_extension == "rds") {
    data <- readRDS(pheno_str)
  } else if (file_extension == "sav") {
    if (!requireNamespace("haven", quietly = TRUE)) {
      stop("You need the 'haven' package to read .sav files.")
    }
    data <- haven::read_sav(pheno_str)
  } else if (file_extension == "txt") {
    data <- utils::read.table(pheno_str, header = TRUE, sep = "\t")
  } else {
    stop("Unsupported file extension. Please either provide one of: .rds, .csv, .sav, or .txt, or read the file in yourself.")
  }

  # Return the loaded data
  return(data)
}


#' @title Load the phenotype data and transform it into a list of data.frames
#'
#' @description
#' Reads the phenotype from file (when `pheno` is a path), normalizes single
#' and multiply imputed inputs into a `list` of `data.frame`s (see
#' [imp2list()]) and validates it against the model formula.
#'
#' @param pheno A `data.frame`, a (list of) imputed dataset(s), or a file path.
#' @param formula The model formula.
#' @param folder_id Name of the column holding the subject directory names, or
#'   `NULL` to skip the `check_data_list()` validation (used by pipelines that
#'   do not read FreeSurfer directories).
#' @param verbose Logical.
#'
#' @returns A `list` of `data.frame`s.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
load_pheno <- function(pheno, formula, folder_id = "folder_id", verbose = TRUE) {

  if (verbose) cli::cli_progress_step('Load and transform phenotype', spinner = TRUE)

  if (is.character(pheno)) pheno <- read_pheno_file(pheno)

  # Transform to list of dataframes (imputed and single datasets alike)
  data_list <- imp2list(pheno)

  # Check that the data_list is not empty, it contains data.frames of the same
  # dims, and that `folder_id` and all variables specified in the formula are
  # present in the data
  if (!is.null(folder_id)) check_data_list(data_list, folder_id, formula)

  if (verbose) cli::cli_progress_done()

  data1 <- data_list[[1]]

  vw_message(" * Phenotype: {.val {length(data_list)}} dataset{?s} of dimensions
             {.val2 { nrow(data1) }} x {.val2 { ncol(data1) }}.", verbose = verbose)

  data_list
}
