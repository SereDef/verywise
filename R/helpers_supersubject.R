# =============================================================================
# Brain data for the pipelines: locate or build the super-subject matrix, check
# its resolution, select the vertices to fit and match its rows to the
# phenotype data.
#
# Internal:
#   resolve_ss_dir()
#   get_supersubject()
#   probe_data_resolution()
#   select_vertices()
#   load_brain_data()
#   match_rows()
# =============================================================================

#' @title Resolve where the super-subject matrix should live
#'
#' @description
#' Implements the `save_ss` argument of the `run_*` functions: `TRUE` keeps the
#' matrix in `<outp_dir>/ss`, a character string is treated as a (created if
#' needed) directory, and `FALSE` keeps it in `<outp_dir>/ss` only for the
#' duration of the analysis.
#'
#' @param save_ss Logical or character, see [run_vw_lmm()].
#' @param outp_dir Output directory of the analysis.
#'
#' @returns A `list` with the `dir` to use and a logical `save` telling the
#'   caller whether the directory should be kept (if not, the caller is
#'   responsible for deleting it on exit).
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
resolve_ss_dir <- function(save_ss, outp_dir) {

  if (is.character(save_ss)) {
    list(dir = ensure_dir(save_ss, create_if_not = TRUE), save = TRUE)
  } else {
    list(dir = file.path(outp_dir, 'ss'), save = isTRUE(save_ss))
  }
}


#' @title Build (or re-use) the super-subject matrix
#'
#' @description
#' Dispatches to [build_supersubject()] when no super-subject file was found in
#' `subj_dir`, and to [subset_supersubject()] when one was (see
#' `check_ss_exists()`).
#'
#' @param subj_dir FreeSurfer (or super-subject) data directory.
#' @param ss_file Name of an existing super-subject `.rds` file, or `NULL`.
#' @param folder_ids Character vector of subject directory names.
#' @param ss_dir,save_ss Where to put the matrix and whether to keep it, see
#'   [resolve_ss_dir()].
#' @param measure,hemi,fs_template Brain surface measure, hemisphere and
#'   template.
#' @param n_cores Number of CPU cores.
#' @param fwhm Smoothing kernel of the input surface files.
#' @param tolerate_surf_not_found Number of missing surface files tolerated.
#' @param verbose Logical.
#'
#' @returns A [bigstatsr::FBM] with one row per observation and one column per
#'   vertex.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
get_supersubject <- function(subj_dir, ss_file, folder_ids, ss_dir, save_ss,
                                measure, hemi, fs_template, n_cores, fwhm,
                                tolerate_surf_not_found, verbose = TRUE) {

  if (is.null(ss_file)) {

    build_supersubject(
      subj_dir = subj_dir,
      folder_ids = folder_ids,
      supsubj_dir = ss_dir,
      measure = measure,
      hemi = hemi,
      fs_template = fs_template,
      n_cores = n_cores,
      fwhmc = paste0("fwhm", fwhm),
      save_rds = save_ss,
      error_cutoff = tolerate_surf_not_found,
      verbose = verbose)

  } else {

    subset_supersubject(
      supsubj_dir = subj_dir,
      supsubj_file = ss_file,
      folder_ids = folder_ids,
      new_supsubj_dir = ss_dir,
      fs_template = fs_template,
      n_cores = n_cores,
      save_rds = save_ss,
      error_cutoff = tolerate_surf_not_found,
      verbose = verbose)
  }
}


probe_data_resolution <- function(subj_surf_dir,
                                  hemi,
                                  measure_file,
                                  fwhmc,
                                  fs_template) {

  mgh_file_pattern <- paste0("^", hemi, "\\.", measure_file,
                             ".*\\.fsaverage.*\\.mgh$")
  hits <- list.files(subj_surf_dir, pattern = mgh_file_pattern)

  if (length(hits) == 0L) {
    vw_error(c("x" = "No {.file fsaverage*.mgh} surface files found in
                      {.path {subj_surf_dir}}.",
               ">" = "Check your {.arg measure}, {.arg hemi} and {.arg fwhm}
                      settings."))
  }

  # Extract template (fsaverageX) and fwhm tags
  found_templates <- sub(".*\\.(fsaverage[^.]*)\\.mgh$", "\\1", hits)
  found_fwhm <- ifelse(
    grepl("fwhm[0-9]+", hits),
    sub(".*(fwhm[0-9]+).*", "\\1", hits),
    NA_character_
  )

  # Template selection ---------------------------------------------------------
  if (fs_template %in% found_templates) {
    tmpl <- fs_template
  } else {
    # Define resolution ranking (lower index = higher resolution)
    tmpl_order <- paste0('fsaverage', c('', 6:3))
    rank_tmpl <- function(x) match(x, tmpl_order)

    req_rank <- rank_tmpl(fs_template)

    found_ranks <- rank_tmpl(found_templates)
    non_na <- !is.na(found_ranks)

    # If requested is known and all found are lower-res (higher rank number)
    if (!is.na(req_rank) && any(non_na)) {
      min_found_rank <- min(found_ranks[non_na])

      if (req_rank < min_found_rank) {
        cli::cli_abort(c(
          "Could not find requested {.field {fs_template}} template in (some of) the files in:",
          " " = "{.path {dirname(dirname(subj_surf_dir))}}",
          " " = "Only lower-resolution templates {.pkg {unique(found_templates)}} found.",
          ">" = "Please either:",
          " " = "- Resample with {.code mri_surf2surf}",
          " " = "- Rerun FreeSurfer with {.field {fs_template}}",
          " " = "- Adjust {.arg fs_template} to one of the available templates"))
      }
    }

    # Otherwise, fall back to first available
    tmpl <- found_templates[1L]

    cli::cli_warn(c(
      "Data was not processed using requested {.field {fs_template}} template.",
      "i" = "Downsampling from {.field {tmpl}} instead. Note:",
      "!" = "This is fine for model tuning, but it introduces (small) registration
      errors. We therefore recommend using {.field fsaverage} in your final analysis.",
      "!" = "If you want cluster-wise pvalues for this template you will need to
      run {.code mri_glmfit --sim} to obtain the correct CDS files."))
    }

  # Restrict hits to chosen template
  idx_tmpl   <- found_templates == tmpl
  tmpl_hits  <- hits[idx_tmpl]
  tmpl_fwhm  <- found_fwhm[idx_tmpl]

  # FWHM selection ------------------------------------------------------------
  fh <- fwhmc
  available_fwhm <- unique(stats::na.omit(tmpl_fwhm))

  if (length(available_fwhm) == 0L) {
    if (!is.null(fwhmc) && nzchar(fwhmc)) {
      cli::cli_warn("No fwhm tag found for template {.val {tmpl}}, ignoring
                     the requested {.val {fwhmc}}.")
    }
    fh <- ""
  } else {
    if (!is.null(fwhmc) && nzchar(fwhmc) && fwhmc %in% tmpl_fwhm) {
      fh <- fwhmc
    } else {
      fh <- available_fwhm[1L]
      if (!is.null(fwhmc) && nzchar(fwhmc) && fwhmc != fh) {
        cli::cli_warn("Requested fwhm {.val {fwhmc}} not found, using
                       {.val {fh}} instead.")
      }
    }
  }
  list(fs_template = tmpl, fwhmc = paste0(fh,'.'))
}


#' @title Select the vertices to analyze and split them into chunks
#'
#' @description
#' Combines the cortical mask (see [mask_cortex()]) with a check for vertices
#' that have no usable data, then splits the surviving vertices into chunks for
#' (parallel) processing.
#'
#' @param ss The super-subject [bigstatsr::FBM].
#' @param hemi,fs_template Hemisphere and FreeSurfer template.
#' @param problem_verts Logical vector flagging the vertices without usable
#'   data. Default: those of `ss` that contain 0 values (see
#'   [flag_cols_with_zero()]). The pipelines that never see a super-subject
#'   ([run_vw_meta()], [run_vw_fed_aggr()]) pass their own, with `ss = NULL`.
#' @param step Progress message shown while selecting, or `NULL` for none.
#' @param apply_cortical_mask Logical, whether to exclude non-cortical vertices.
#' @param chunk_size Number of vertices per chunk.
#' @param verbose Logical.
#'
#' @returns A `list` with the `good_verts` indices, the `chunk_seq` list of
#'   chunks (see [make_chunk_sequence()]) and the total number of vertices
#'   `n_verts` in the template.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
select_vertices <- function(ss, hemi, fs_template,
                            apply_cortical_mask = TRUE,
                            chunk_size = 1000,
                            problem_verts = flag_cols_with_zero(ss, n_cores = 1L,
                                                                verbose = verbose),
                            step = 'Clean and chunk super-subject matrix',
                            verbose = TRUE) {

  show_step <- verbose && !is.null(step)
  if (show_step) cli::cli_progress_step(step, spinner = TRUE)

  # Cortical mask
  is_cortex <- if (apply_cortical_mask) {
    mask_cortex(hemi = hemi, fs_template = fs_template)
  } else {
    rep(TRUE, as.integer(count_vertices(fs_template)))
  }

  good_verts <- which(!problem_verts & is_cortex)

  if (show_step) cli::cli_progress_done()

  list(good_verts = good_verts,
       chunk_seq = make_chunk_sequence(good_verts, chunk_size = chunk_size),
       n_verts = length(is_cortex))
}


#' Get the brain data of a pipeline, ready for model fitting
#'
#' The "Brain data processing" step shared by the FreeSurfer pipelines: gets
#' (or builds) the super-subject matrix, selects the vertices to fit, splits
#' them into chunks and puts the phenotype rows in the order of the matrix.
#'
#' @param data_list List of phenotype data frames, see [load_pheno()].
#' @param folder_ids Character vector of the subject folders, one per row.
#' @param env Environment of the pipeline: a temporary super-subject is
#'   removed when it exits.
#' @inheritParams get_supersubject
#' @inheritParams select_vertices
#'
#' @returns A `list` with the super-subject FBM `ss`, the `good_verts` to fit,
#'   their `chunk_seq`, the total number of vertices `n_verts`, and the
#'   reordered `data_list`.
#'
#' @noRd
load_brain_data <- function(data_list, folder_ids, subj_dir, ss_file,
                            outp_dir, save_ss, measure, hemi, fs_template,
                            n_cores, fwhm, tolerate_surf_not_found,
                            apply_cortical_mask, chunk_size, verbose = TRUE,
                            env = parent.frame()) {

  vw_message("Brain data processing", type = 'step', verbose = verbose)

  ss_loc <- resolve_ss_dir(save_ss, outp_dir)
  if (!ss_loc$save) defer(unlink(ss_loc$dir, recursive = TRUE), envir = env)

  ss <- get_supersubject(
    subj_dir = subj_dir,
    ss_file = ss_file,
    folder_ids = folder_ids,
    ss_dir = ss_loc$dir,
    save_ss = ss_loc$save,
    measure = measure,
    hemi = hemi,
    fs_template = fs_template,
    n_cores = n_cores,
    fwhm = fwhm,
    tolerate_surf_not_found = tolerate_surf_not_found,
    verbose = verbose)

  verts <- select_vertices(ss, hemi = hemi, fs_template = fs_template,
    apply_cortical_mask = apply_cortical_mask, chunk_size = chunk_size,
    verbose = verbose)

  # Ensure phenotype and super-subject row order match
  data_list <- match_rows(ss_file = ss$bk, pheno = data_list,
                          folder_ids = folder_ids)

  vw_message(c(">" = "Ready to run {.val {length(verts$good_verts)}} models
                     (split in {.val2 {length(verts$chunk_seq)}} chunks)."),
             verbose = verbose)

  c(list(ss = ss), verts, list(data_list = data_list))
}


match_rows <- function(ss_file, pheno, folder_ids) {

  rownames_file <- sub('\\.fsaverage\\d*\\.supersubject\\.bk$',
                       '.ss.rownames.csv', ss_file)

  ss_rownames <- scan(file = rownames_file,
                      what = character(), sep = "\n", quiet = TRUE)

  if (!identical(ss_rownames, folder_ids)) {

    vw_message(' * matching phenotype with brain surface data')

    # There should be no NA in match(ss_rownames, folder_ids) because
    # there should be no ss_rownames that are not in folder_id
    # (see build_supersubject and subset_supersubject functions)
    matching_key <- match(ss_rownames, folder_ids)
    if (anyNA(matching_key)) {
      vw_error("Some rows of the super-subject matrix are not in
                {.arg folder_id}.")
    }
    
    # Match the row names in ss
    if (inherits(pheno, "data.frame")) {
       pheno <- pheno[matching_key, ]
    } else {
      # folder_id should be identical in all dfs (see check_data_list)
      pheno <- lapply(pheno, function(df) { return(df[matching_key, ])})
    }

    # Note the user was already notified and an error should have already occurred
    # if the drop was above the cutoff
    obs_drop <- length(folder_ids) - length(matching_key)
    if (obs_drop > 0) {
      vw_message('   ', obs_drop, ' observations were dropped from phenotype.')
    }
  }

  return(pheno)
}
