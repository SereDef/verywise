# =============================================================================
# Phenotype loading: read a phenotype file or object (including multiply
# imputed data) and check it.
#
# Internal:
#   read_pheno_file()
#   load_pheno()
# =============================================================================

#' Read a phenotype file, by its extension
#'
#' @param path Path of a `.csv`, `.rds`, `.sav` (needs the haven package) or
#'   tab-separated `.txt` file.
#'
#' @returns The data read from `path`.
#' @noRd
read_pheno_file <- function(path) {
  if (!file.exists(path)) {
    vw_error("{.file {path}} does not exist.")
  }

  ext <- tolower(sub(".*\\.", "", basename(path)))

  switch(
    ext,
    csv = utils::read.csv(path),
    rds = readRDS(path),
    txt = utils::read.table(path, header = TRUE, sep = "\t"),
    sav = {
      require_packages("haven", call_fn = "read_pheno_file")
      haven::read_sav(path)
    },
    vw_error(c(
      "x" = "Cannot read {.file {basename(path)}}: unsupported file
                      type {.val {ext}}.",
      "i" = "Use a {.file .rds}, {.file .csv}, {.file .sav} or
                      {.file .txt} file, or read the data into R yourself."
    ))
  )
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
#' @param allow_imputed Logical. `FALSE` for pipelines that take a single
#'   dataset ([run_vw_fed_local()]): multiply imputed data is then an error.
#' @param verbose Logical.
#'
#' @returns A `list` of `data.frame`s (of length 1 when `allow_imputed` is
#'   `FALSE`).
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
load_pheno <- function(
  pheno,
  formula,
  folder_id = "folder_id",
  allow_imputed = TRUE,
  verbose = TRUE
) {
  if (verbose) {
    cli::cli_progress_step('Load and transform phenotype', spinner = TRUE)
  }

  if (is.character(pheno)) {
    pheno <- read_pheno_file(pheno)
  }

  # Transform to list of dataframes (imputed and single datasets alike)
  data_list <- imp2list(pheno)

  if (!allow_imputed && length(data_list) > 1L) {
    vw_error(c(
      "x" = "{.arg pheno} contains {.val {length(data_list)}} (imputed)
                      datasets, but this pipeline takes a single one.",
      "i" = "Pool or select the imputed datasets before running it."
    ))
  }

  # Check that the data_list is not empty, it contains data.frames of the same
  # dims, and that `folder_id` and all variables specified in the formula are
  # present in the data
  if (!is.null(folder_id)) {
    check_data_list(data_list, folder_id, formula)
  }

  if (verbose) {
    cli::cli_progress_done()
  }

  data1 <- data_list[[1]]

  vw_message(
    " * Phenotype: {.val {length(data_list)}} dataset{?s} of dimensions
             {.val2 { nrow(data1) }} x {.val2 { ncol(data1) }}.",
    verbose = verbose
  )

  data_list
}
