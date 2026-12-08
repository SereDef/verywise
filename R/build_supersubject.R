# =============================================================================
# Build the super-subject matrix: stack every subject's vertex-wise surface
# data into one file-backed matrix (FBM), or take a subset of an existing one.
#
# Exported:
#   build_supersubject()
#   subset_supersubject()
# Internal:
#   report_missing_inputs()
# =============================================================================

#' @title
#' Build "supersubject" by stacking all vertex data in one large file-backed
#' matrix with dimensions n_subjects x n_vertices.
#'
#' @param subj_dir : path to the FreeSurfer data, this expects a verywise structure.
#' @param folder_ids : the vector of observations to include. This holds the relative
#' path (from `subj_dir`) to the FreeSurfer data folder (e.g. "site1/sub-1_ses-01").
#' @param supsubj_dir : output path, where logs, backing files and the matrix itself
#' (if `save_rds == TRUE`) will be stored.
#' @param measure : vertex-wise measure, used to identify files.
#' @param hemi : hemisphere, used to identify files.
#' @param n_cores : number of cores to use for parallel processing.
#' @param fwhmc : (default = "fwhm10") full-width half maximum value, used to identify files.
#' @param fs_template : (default = "fsaverage") template on which to register vertex-wise data.
#' The following values are accepted:
#'  * fsaverage (default) = 163842 vertices (highest resolution),
#'  * fsaverage6 = 40962 vertices,
#'  * fsaverage5 = 10242 vertices,
#'  * fsaverage4 = 2562 vertices,
#'  * fsaverage3 = 642 vertices
#' Note that, at the moment, these are only used to downsample the brain map, for faster
#' model tuning. The final analyses should be run using `fs_template = "fsaverage"`
#' to avoid (small) imprecisions in vertex registration and smoothing.
#' @param backing : (default = `supsubj_dir`) location to save the matrix `backingfile`.
#' @param error_cutoff : (default = 20) how many missing directories or brain surface files
#' for the function to stop with an error. If < `error_cutoff` directories/files are not
#' found a warning is thrown and missing files are registered in the `issues.log` file.
#' @param save_rds : (default = FALSE) save the supersubject file metadata for re-use
#' in other sessions.
#' @param verbose : (default = TRUE)
#'
#' @return A Filebacked Big Matrix with vertex data for all subjects (dimensions:
#' n_subjects x n_vertices)
#'
#' @importFrom foreach %dopar%
#'
#' @author Serena Defina, 2024.
#' @export
#'
build_supersubject <- function(subj_dir,
                               folder_ids,
                               supsubj_dir,
                               measure,
                               hemi,
                               n_cores,
                               fwhmc = "fwhm10",
                               fs_template = "fsaverage",
                               backing,
                               error_cutoff = 20,
                               save_rds = FALSE,
                               verbose = TRUE) {

  cli::cli_progress_step('Build ({hemi}, {measure}) super-subject matrix', spinner=TRUE)

  # Identify brain surface files to load ---------------------------------------
  # vw_message(" * retrieving ", length(folder_ids), " brain surface files...",
  #            verbose = verbose)

  folder_list <- file.path(subj_dir, folder_ids)
  if(!dir.exists(supsubj_dir)) dir.create(supsubj_dir, showWarnings = FALSE)

  log_file <- file.path(supsubj_dir, paste0(hemi,".", measure,".issues.log"))
  # A (re)build starts from an empty log: the steps below append to it, so
  # issues found at different stages of the same build are all kept
  if (file.exists(log_file)) file.remove(log_file)

  # Check that the locations in phenotype exist ----------------
  folders_found <- folder_list[dir.exists(folder_list)]

  # If many observations are missing, the folder id may be mispecified
  report_missing_inputs(
    missing_items = setdiff(folder_list, folders_found),
    log_file = log_file,
    header = "observations specified in phenotype were not found:",
    warn_message = "observations specified in phenotype were not found in `subj_dir`.",
    error_hint = "Is your `folder_id` correctly specified?",
    error_cutoff = error_cutoff,
    mangle_spaces = TRUE)

  # FreeSurfer output "w-g.pct" needs special treatment:
  if(measure == "w_g.pct") measure_file <- "w-g.pct.mgh" else measure_file <- measure

  # Note evaluate available fs template and smoothing based on 1st folder!
  data_resolution <- probe_data_resolution(
    subj_surf_dir = file.path(folders_found[1L], "surf"),
    hemi = hemi, measure_file = measure_file,
    fwhmc = fwhmc, fs_template = fs_template)

  mgh_file_name <- paste0(
    hemi, ".", measure_file, ".",
    data_resolution$fwhmc, data_resolution$fs_template, ".mgh")

  mgh_files <- file.path(folders_found, "surf", mgh_file_name)

  # Check that the files exist ------------------------------
  files_found <- mgh_files[file.exists(mgh_files)]

  # If many files are missing, something may have gone wrong in the pre-processing
  report_missing_inputs(
    missing_items = setdiff(mgh_files, files_found),
    log_file = log_file,
    header = "files were corrupt or missing:",
    warn_message = "brain surface files were corrupt or missing.",
    error_message = "specified brain surface files were not found in `subj_dir`.",
    error_hint = "Are you sure the FreeSurfer pre-processing ran successfully?",
    error_cutoff = error_cutoff)

  vw_message("{.val { length(files_found) }}/{.val2 { length(folder_ids) }} surf files found.",
        verbose = verbose, type='note')

  # Build empty large matrix to store all vertex and subjects ------------------

  # Get dimensions
  n_files <- length(files_found) # Number of observations / subjects
  n_verts <- count_vertices(fs_template)

  # Define backing file for matrix
  if (missing(backing)) {
    backing <- file.path(supsubj_dir,
                         paste(hemi, measure, fs_template, "supersubject.bk",
                               sep="."))
  }
  if (file.exists(backing)) file.remove(backing) # TODO: warn the user

  # Initiate File-backed Big Matrix
  # Dimensions are set so I later access the data column by column and not row by row
  ss <- bigstatsr::FBM(
    nrow = n_files,
    ncol = n_verts,
    type = "float",
    backingfile = gsub(".bk$", "", backing),
    create_bk = !file.exists(backing)
  )

  cli::cli_progress_step('Populate super-subject matrix', spinner=TRUE)
  
  # with_parallel helper handles cluster setup and cleanup
  with_parallel(
   n_cores = n_cores,
   seed = 3108, # should not be needed here actually
   verbose = verbose,
   expr = {
     failed_to_load <- foreach::foreach(
      i = seq_along(files_found), .combine = "c", .export = "load_mgh"
     ) %dopar% {
       
       file_path <- files_found[i]
       failure_log <- character(0)

       tryCatch({
         if (fs_template != data_resolution$fs_template) {
           ss[i, ] <- load_mgh(file_path)[1:n_verts]
         } else {  # avoid sub-setting if not necessary
           ss[i, ] <- load_mgh(file_path)
         }
       }, error = function(e) {
         # Track failed observations
         failure_log <<- c(failure_log, paste(file_path, e$message, '\n'))
         # Fill with NA to maintain shape
         ss[i, ] <- NA_real_
       })

       return(failure_log)

     }
   })

  # Write combined logs from main process (doing this outside parallel process
  # to avoid race conditions)
  if (length(failed_to_load) > 0) {
    cat(c(paste('Error:', length(failed_to_load),
                'observations failed to load! Replacing with NA.'),
          failed_to_load, ""),
        file = log_file, sep = "\n", append = TRUE)
  }

  # Save row index names (i.e. observations) to ensure matching
  ss_rownames <- folder_ids[
    vapply(folder_ids,
           function(id) any(grepl(paste0("/", id, "/"), files_found, fixed = TRUE)),
           logical(1))
    ]

  utils::write.table(ss_rownames,
                     file = file.path(supsubj_dir,
                                      paste(hemi, measure, 'ss.rownames.csv',
                                            sep = '.')),
                     row.names = FALSE, col.names = FALSE, quote = FALSE,
                     sep = ",")

  # Save output
  if (save_rds) {
    vw_message(" * saving supersubject matrix to .rds file.", verbose = verbose)
    ss$save()
  }

  return(ss)
}

#' @title
#' Subset an existing supersubject matrix by matching folder IDs
#'
#' @description
#' This function subsets a \link[bigstatsr]{FBM} supersubject matrix that was
#' created using [build_supersubject()], retaining only the rows that
#' correspond to a set of folder (or row) IDs.
#' It reads row names from an associated \code{.csv} file, checks for missing IDs,
#' and writes logs if any are not found. The new subsetted matrix can be saved
#' for future use.
#'
#' @param supsubj_dir Character string indicating the path to the directory
#'   containing the supersubject files (i.e the supersubject matrix itself as a
#'   \code{.rds} file, and the associated \code{.bk} and \code{.rownames.csv}
#'   files).
#' @param supsubj_file Character string indicating the name of the supersubject
#'   \code{.rds} file. Must follow the naming pattern
#'   \code{"<hemi>.<measure>.<fs_template>.supersubject.rds"}.
#' @param folder_ids Character vector of folder IDs to retain in the new ss
#'   matrix. This should also be a column in the phenotype dataset.
#' @param error_cutoff Integer indicating the maximum number of missing IDs that
#'   is allowed before the function throws an error. If the number of missing IDs
#'   is \code{ <= error_cutoff }, a warning is issued instead.
#'   Default: 20.
#' @param fs_template : (default = "fsaverage") template on which to register vertex-wise data.
#' The following values are accepted:
#'  * fsaverage (default) = 163842 vertices (highest resolution),
#'  * fsaverage6 = 40962 vertices,
#'  * fsaverage5 = 10242 vertices,
#'  * fsaverage4 = 2562 vertices,
#'  * fsaverage3 = 642 vertices
#' Note that, at the moment, these are only used to downsample the brain map, for faster
#' model tuning. The final analyses should be run using `fs_template = "fsaverage"`
#' to avoid (small) imprecisions in vertex registration and smoothing.
#' @param new_supsubj_dir Character string indicating the path to the directory
#'   where the new supersubject files should be stored (either temporarily or
#'   permanently if \code{ save_rds == TRUE }. Created if it does not exist.
#' @param n_cores Integer indicating the number of cores to use for parallel
#'   processing.
#' @param save_rds Logical. If \code{TRUE}, the new ss is also saved to a
#'   \code{.rds} file inside \code{new_supsubj_dir}.
#' @param verbose Logical. Default: \code{TRUE}.
#'
#' @return
#' A \link[bigstatsr]{FBM} object containing the subsetted supersubject matrix.
#'
#' @details
#' The function performs the following steps:
#' 1. Reads row names from the supersubject's `.csv` file.
#' 2. Checks whether all `folder_ids` exist in the supersubject.
#' 3. Logs missing IDs to `issues.log` in `new_supsubj_dir`.
#' 4. If the number of missing IDs exceeds `error_cutoff`, stops with an error.
#' 5. Creates a new FBM with only the matching rows, writing it blockwise to
#'    avoid excessive RAM usage.
#' 6. Writes the filtered row names to `ss.rownames.csv` in `new_supsubj_dir`.
#'
#' @examples
#' \dontrun{
#' # Subset a supersubject to a small set of IDs
#' subset_supersubject(
#'   supsubj_dir = "path/to/original/ss/",
#'   supsubj_file = "<hemi>.<measure>.<fsaverage>.supersubject.rds",
#'   folder_ids = pheno_data[, "folder_id"],
#'   error_cutoff = 20,
#'   new_supsubj_dir = "path/to/subsetted/ss/",
#'   save_rds = TRUE
#' }
#'
#' @seealso \link{build_supersubject}
#'
#' @export
#'
subset_supersubject <- function(supsubj_dir,
                                supsubj_file,
                                folder_ids,
                                error_cutoff = 20,
                                fs_template = 'fsaverage',
                                new_supsubj_dir,
                                n_cores = 1,
                                save_rds = FALSE,
                                verbose = TRUE) {

  # -- 1. Read super-subject -------------------------------------------------
  if (verbose) cli::cli_progress_step(
    'Read super-subject file from: {.file {supsubj_dir}}', spinner=TRUE)

  rownames_file <- file.path(supsubj_dir,
                             sub('\\.fsaverage\\d*\\.supersubject\\.rds$',
                                 '.ss.rownames.csv', supsubj_file))

  ss_rownames <- scan(file = rownames_file, what = character(), sep = "\n",
                      quiet = TRUE)

  # -- 2. Validate row IDs ---------------------------------------------------
  # If many observations are missing, the folder id may be misspecified
  subset_log_file <- file.path(new_supsubj_dir,
                               sub('\\.fsaverage\\d*\\.supersubject\\.rds$',
                                   '.issues.log', supsubj_file))
  if (file.exists(subset_log_file)) file.remove(subset_log_file)

  report_missing_inputs(
    missing_items = setdiff(folder_ids, ss_rownames),
    log_file = subset_log_file,
    header = "observations specified in phenotype were not found:",
    warn_message = "observations specified in phenotype were not found in `subj_dir`.",
    error_hint = "Is your `folder_id` correctly specified?",
    error_cutoff = error_cutoff)

  # -- 3. Define output FBM --------------------------------------------------
  ss <- bigstatsr::big_attach(file.path(supsubj_dir, supsubj_file))

  rows_to_keep <- which(ss_rownames %in% folder_ids)
  ncol_to_keep <- count_vertices(fs_template)

  need_row_subset <- length(rows_to_keep) < ss$nrow
  need_col_subset <- ncol_to_keep < ss$ncol

  if (!need_row_subset && !need_col_subset) {
    return(ss)
  }

  if (ncol_to_keep > ss$ncol) {
    vw_error('Cannot subset {.val {fs_template}} from {.file {supsubj_file}}')
  }

  n_col <- ncol_to_keep # Number of vertices
  n_row <- length(rows_to_keep) # New number of rows

  # Define backing file for matrix
  if (!dir.exists(new_supsubj_dir)) dir.create(new_supsubj_dir, showWarnings = FALSE)

  new_supsubj_bk <- gsub("fsaverage\\d*\\.supersubject.rds",
                         paste0(fs_template, ".supersubject.bk"),
                         supsubj_file)
  backing <- file.path(new_supsubj_dir, new_supsubj_bk)
  if (file.exists(backing)) file.remove(backing)

  new_ss <- bigstatsr::FBM(nrow = n_row, ncol = n_col, type = "float",
                           backingfile = gsub(".bk$", "", backing),
                           create_bk = !file.exists(backing))

  cli::cli_progress_step('Subset super-subject matrix', spinner=TRUE)

  if (need_row_subset) {
    vw_message("{.val { n_row }} / {.val {ss$nrow}} ss rows matching phenotype.",
              verbose = verbose, type = 'note')
  }
  if (need_col_subset) {
    vw_message("{.val { n_col }} / {.val {ss$ncol}} ss vertices matching fs_template.",
              verbose = verbose, type = 'note')
    vw_message(c(
      "!" = "Downsampling is useful for model tuning, but it introduces (small)
      registration errors. We recommend using {.field fsaverage} in your final analysis.",
      " " = "If you want cluster-wise pvalues for this template you will need to
      run {.code mri_glmfit --sim} to obtain the correct CDS files."),
      verbose = verbose)
  }

    # Fill new ss matrix in chunks
  bigstatsr::big_apply(
      X = new_ss,
      a.FUN = function(X, ind, ss, rows_to_keep, cols_to_keep) {
        X[, ind] <- ss[rows_to_keep, cols_to_keep[ind], drop = FALSE]
        invisible(NULL)
      },
      ind = seq_len(n_col),
      rows_to_keep = rows_to_keep,
      cols_to_keep = seq_len(ncol_to_keep),
      ss = ss,
      block.size = 1000L,
      ncores = n_cores
  )

   # -- 4. Write output --------------------------------------------------
  utils::write.table(ss_rownames[rows_to_keep],
                     file = file.path(new_supsubj_dir, basename(rownames_file)),
                     row.names = FALSE, col.names = FALSE, quote = FALSE,
                     sep = ",")

  if (save_rds) {
    vw_message("New supersubject matrix saved to {.file {new_supsubj_dir}}",
                verbose = verbose, type = 'note')
    new_ss$save()
  }

  new_ss

  }


#' @title Log missing input files or observations, then warn or stop
#'
#' @description
#' Shared error handling of [build_supersubject()] and
#' [subset_supersubject()]: writes the missing items to the `issues.log` file
#' and then either stops (when more than `error_cutoff` items are missing,
#' which usually means something is misspecified) or warns and carries on.
#'
#' @param missing_items Character vector of missing paths / IDs. Nothing happens
#'   if it is empty.
#' @param log_file Path of the log file to write.
#' @param header Text completing the "Attention: N ..." line of the log file.
#' @param warn_message Text completing the "N ..." warning shown to the user.
#' @param error_message Text completing the "N ..." error, when it differs from
#'   `warn_message` (defaults to `warn_message`).
#' @param error_hint Extra line appended to the error, hinting at the likely
#'   cause.
#' @param error_cutoff Number of missing items tolerated before stopping.
#' @param mangle_spaces Logical, whether to replace spaces with `"^"` in the
#'   logged items (to keep paths copy-pasteable).
#'
#' @returns Invisibly, the number of missing items.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
report_missing_inputs <- function(missing_items,
                                  log_file,
                                  header,
                                  warn_message,
                                  error_message = warn_message,
                                  error_hint = NULL,
                                  error_cutoff = 20,
                                  mangle_spaces = FALSE) {

  n_missing <- length(missing_items)

  if (n_missing == 0L) return(invisible(0L))

  if (mangle_spaces) missing_items <- gsub(" ", "^", missing_items)

  cat(c(paste("Attention:", n_missing, header), missing_items, "\n"),
      file = log_file, sep = "\n", append = TRUE)

  if (n_missing > error_cutoff) {
    vw_error(c("x" = "{n_missing} {error_message}",
               "i" = error_hint,
               "i" = "See the {.file {basename(log_file)}} file for details."),
             call = NULL)
  }

  # If not many items are missing, notify the user but keep at it
  cli::cli_warn(c("!" = "{n_missing} {warn_message}",
                  "i" = "See the {.file {basename(log_file)}} file for details."))

  invisible(n_missing)
}
