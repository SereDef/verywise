# =============================================================================
# Shared building blocks of the `run_vw_*` / `run_voxw_*` pipelines.
#
# Every analysis pipeline in `verywise` follows the same skeleton:
#
#   validate input -> load phenotype -> get brain data -> select vertices ->
#   create output containers -> fit models in parallel chunks -> post-process
#
# Only the "fit models" step really differs between pipelines, so the other
# steps live in the `helpers_*.R` files (grouped by what they do) and are shared,
# rather than copied into each `run_*` function. This file holds the pieces that
# glue the steps together.
# =============================================================================


check_stack_file <- function(fixed_terms, outp_dir) {

  stack_ids <- data.frame("stack_number" = seq_along(fixed_terms),
                          "stack_name" = as.character(fixed_terms),
                          stringsAsFactors = FALSE)

  stack_file <- file.path(outp_dir, "stack_names.txt")

  if (file.exists(stack_file)) {
    # Read existing file
    existing_stack_ids <- utils::read.table(stack_file,
                                            header = TRUE,
                                            sep = "\t",
                                            stringsAsFactors = FALSE)
    # Compare with new stacks
    if (!identical(existing_stack_ids, stack_ids)) {
      stop(sprintf("A `stack_names.txt` file already exists in `%s`", outp_dir),
           " but its content looks different than expected from your formula. ",
           "This is not allowed to avoid overwriting results by mistake. ",
           "Please use different output directories for different models. ",
           "If overwriting was intentional, please manually delete the existing",
           " `stack_names.txt` file.")
    }
  } else {
    # Write it
    utils::write.table(stack_ids, stack_file, sep = "\t", row.names = FALSE)
  }
}


#' Describe the observation weights used in a model fit
#'
#' Builds a short, human-readable description of the observation weights, for
#' the console log and the `.model.summary.yml` output. Without this, a weighted
#' run is indistinguishable from an unweighted one in the saved results.
#'
#' @param weights The `weights` argument as supplied by the user: `NULL`, a
#'   single character string naming a column in the phenotype data, or a numeric
#'   vector of one weight per observation.
#' @param w Optional numeric vector of the weights actually used in the fit,
#'   i.e. after incomplete observations have been dropped. When supplied, the
#'   description also reports their sum and range.
#'
#' @return A single character string. `"none"` when `weights` is `NULL`,
#'   otherwise the source of the weights, followed by their effective sum and
#'   range when `w` is given.
#'
#' @keywords internal
vw_describe_weights <- function(weights, w = NULL) {

  if (is.null(weights)) return("none")

  desc <- if (is.character(weights)) {
    paste0("column '", weights, "'")
  } else {
    paste0("numeric vector (", length(weights), " value",
           if (length(weights) == 1) "" else "s", ")")
  }

  w <- suppressWarnings(as.numeric(w))
  w <- w[is.finite(w)]

  if (!length(w)) return(desc)

  paste0(desc, ", sum = ", signif(sum(w), 6),
         ", range = [", signif(min(w), 4), ", ", signif(max(w), 4), "]")
}
