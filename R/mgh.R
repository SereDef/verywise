# =============================================================================
# Read and write FreeSurfer .mgh files, and convert result FBMs to .mgh maps.
#
# Exported:
#   load_mgh()
#   write_mgh()
#   as_mgh()
# Internal:
#   resolve_map()
#   resolve_hemi_maps()
#   open_mgh()
#   write_mask_mgh()
#   fbm2mgh()
#   convert_to_mgh()
# Constants:
#   MGH_HEADER_BYTES
# =============================================================================

#' @title Load an MGH file into memory
#'
#' @param file_path The (full) path to the mgh file.
#' @param as_vector Logical. Return the entire object or just the vertex values
#'   as a vector.
#'
#' @author Heath Perdoe, 2013.
#' @return A mgh object with data and various header elements
#' @export
load_mgh <- function(file_path, as_vector = TRUE) {
  con <- file(file_path, "rb")
  on.exit(close(con))

  # version, ndim1, ndim2, ndim3, nframes, type, dof
  hdr <- readBin(con, integer(), n = 7L, endian = "big")
  # The rest of the fixed-size header is not used
  readBin(con, raw(), n = MGH_HEADER_BYTES - 7L * 4L)

  x <- readBin(con, double(), size = 4, n = hdr[2] * hdr[5], endian = "big")

  if (as_vector) {
    x
  } else {
    list(
      x = x,
      v = hdr[1],
      ndim1 = hdr[2],
      ndim2 = hdr[3],
      ndim3 = hdr[4],
      nframes = hdr[5],
      type = hdr[6],
      dof = hdr[7]
    )
  }
}


# Size of the .mgh header, in bytes: 7 integers, a 2-byte flag and unused space
MGH_HEADER_BYTES <- 284L


#' @title Resolve a map given as a path or a vector
#'
#' @description
#' The functions that take maps ([vw_diff()], [vw_corr()], [vw_overlap()],
#' [plot_vw_diff()]) accept either the values or the path of an `.mgh` file.
#'
#' `resolve_map()` resolves one hemisphere. `resolve_hemi_maps()` resolves a
#' whole map: a `list(lh = , rh = )` whose elements are paths or vectors (or
#' `NULL`), such as one element of [get_maps()], or a single path or vector.
#' A single path is assigned to the hemisphere its file name starts with
#' (`lh.` or `rh.`); a single vector to `default_hemi`, when there is one.
#'
#' @param x The map.
#' @param default_hemi Hemisphere of a single vector (or of a path that does
#'   not name one), or `NULL` to require it to be named.
#' @param arg Name of the argument, for error messages.
#'
#' @returns `resolve_map()`: a numeric vector, or `NULL`.
#'   `resolve_hemi_maps()`: a list with elements `lh` and `rh`, each a numeric
#'   vector or `NULL`.
#'
#' @noRd
resolve_map <- function(x, arg = rlang::caller_arg(x)) {
  if (is.character(x) && length(x) == 1L) {
    if (!file.exists(x)) {
      vw_error("{.arg {arg}}: cannot find {.path {x}}.")
    }
    return(load_mgh(x))
  }
  if (is.null(x) || is.numeric(x)) {
    return(x)
  }
  if (is.logical(x)) {
    return(as.numeric(x))
  }
  vw_error(
    "{.arg {arg}} must be a numeric vector or a file path, not {.cls {class(x)}}."
  )
}


#' @rdname resolve_map
#' @noRd
resolve_hemi_maps <- function(
  x,
  default_hemi = NULL,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  if (is.list(x) && !is.data.frame(x)) {
    if (is.null(names(x)) || !all(names(x) %in% c("lh", "rh"))) {
      vw_error(
        c(
          "{.arg {arg}} must be a list named {.val lh} and/or {.val rh}.",
          "i" = "e.g. one element of {.fn get_maps}, or
                 {.code list(lh = ..., rh = ...)}."
        ),
        call = call
      )
    }
    return(list(
      lh = resolve_map(x[["lh"]], arg = paste0(arg, "$lh")),
      rh = resolve_map(x[["rh"]], arg = paste0(arg, "$rh"))
    ))
  }

  if (is.null(x)) {
    return(list(lh = NULL, rh = NULL))
  }

  hemi <- default_hemi
  if (is.character(x) && length(x) == 1L) {
    from_name <- regmatches(
      basename(x),
      regexpr("^[lr]h(?=\\.)", basename(x), perl = TRUE)
    )
    if (length(from_name)) hemi <- from_name
  }

  if (is.null(hemi)) {
    vw_error(
      c(
        "Which hemisphere is {.arg {arg}}?",
        "i" = "Pass {.code list(lh = ...)} or {.code list(rh = ...)}, or the
               path of a file whose name starts with {.val lh.} or
               {.val rh.}."
      ),
      call = call
    )
  }

  out <- list(lh = NULL, rh = NULL)
  out[[hemi]] <- resolve_map(x, arg = arg)
  out
}


#' Open a .mgh file for writing and write its header
#'
#' Single precision (`MRI_FLOAT`) data, without the optional RAS information.
#'
#' @param file_name Path of the file.
#' @param width Number of vertices (`ndim1`).
#' @param nframes Number of frames.
#'
#' @returns The open connection, to write the data to (and then close).
#'
#' @noRd
open_mgh <- function(file_name, width, nframes = 1L) {
  fid <- file(file_name, open = "wb", blocking = TRUE)
  # version, ndim1 (width), ndim2 (height), ndim3 (depth), nframes,
  # type (3 = MRI_FLOAT), dof
  writeBin(
    as.integer(c(1L, width, 1L, 1L, nframes, 3L, 1L)),
    fid,
    size = 4,
    endian = "big"
  )
  writeBin(0L, fid, size = 2, endian = "big") # ras_good_flag = 0
  writeBin(raw(MGH_HEADER_BYTES - 7L * 4L - 2L), fid)
  fid
}


#' @title
#' Save an MGH file from memory
#'
#' @description
#' R translation of save_mgh.m (by Heath Pardoe, 09/12/2013)
#'
#' @param vol The MGH object (as from load_mgh)
#' @param file_name File name to be used to save out the data
#'
#' @author Sander Lamballais, 2018.
#' @export
write_mgh <- function(vol, file_name) {
  fid <- open_mgh(file_name, width = vol$ndim1, nframes = vol$nframes)
  on.exit(close(fid))
  writeBin(as.numeric(vol$x), fid, size = 4, endian = "big")
}


#' @title
#' Create an object structured like an MGH object

#' @param x The vertex-wise values
#' @param version Version (default = 1)
#' @param ndim1 Width / 1st dimension (default = length(x))
#' @param ndim2 Height / 2nd dimension (default = 1)
#' @param ndim3 Depth / 3rd dimension (default = 1)
#' @param nframes Number of scalar components (default = 1)
#' @param type Data type, can be UCHAR (0), SHORT (4), INT (1) or FLOAT (3) (default = 3)
#' @param dof Degrees of freedom (default = 0)
#'
#' @author Sander Lamballais, 2018.
#' @return A mgh object with data and various header elements
#' @export
as_mgh <- function(
  x,
  version = 1L,
  ndim1 = as.integer(length(x)),
  ndim2 = 1L,
  ndim3 = 1L,
  nframes = 1L,
  type = 3L,
  dof = 0L
) {
  if (!is.vector(x)) {
    vw_error("{.arg x} must be a vector, not {.cls {class(x)}}.")
  }
  list(
    x = x,
    v = version,
    ndim1 = ndim1,
    ndim2 = ndim2,
    ndim3 = ndim3,
    nframes = nframes,
    type = type,
    dof = dof
  )
}


write_mask_mgh <- function(vertex_idx, fs_template = 'fsaverage', file_name) {
  n_verts <- count_vertices(fs_template)

  mask_vec <- rep(0, n_verts)
  mask_vec[vertex_idx] <- 1

  fid <- open_mgh(file_name, width = n_verts)
  on.exit(close(fid))
  writeBin(mask_vec, fid, size = 4, endian = "big")
}


#' @title
#' Save file backed matrix (FBM) to MGH file
#'
#' @author Serena Defina, 2025.
#' Modified version of save_mgh.m (by Heath Pardoe, 09/12/2013)
#'
#' @param fbm a file backed matrix
#' @param fnames file name to be used to save out the data
#' @param mode "1row.1file" or "allrows.1file"
#' @noRd
fbm2mgh <- function(fbm, fnames, mode = '1row.1file') {
  one_file <- mode == '1row.1file'

  if (one_file && fbm$nrow != length(fnames)) {
    vw_error(
      "{.arg fnames} must have one name per row of {.arg fbm}
              ({.val {fbm$nrow}}), not {.val {length(fnames)}}."
    )
  }

  nframes <- if (one_file) 1L else fbm$nrow

  write_one <- function(f) {
    fid <- open_mgh(fnames[f], width = fbm$ncol, nframes = nframes)
    on.exit(close(fid))

    if (one_file) {
      writeBin(fbm[f, ], fid, size = 4, endian = "big")
    } else {
      # Memory safe: a batch of frames at a time (sequentially, so that the
      # connection is written in order)
      batch_size <- 1500
      for (start in seq(1, nframes, by = batch_size)) {
        end <- min(start + batch_size - 1, nframes)
        chunk <- fbm[start:end, , drop = FALSE]
        writeBin(as.vector(t(chunk)), fid, size = 4, endian = "big")
      }
    }
  }

  for (f in seq_along(fnames)) {
    write_one(f)
  }

  invisible(NULL)
}


#' @title
#' Convert statistical result FBMs to FreeSurfer `.mgh` format
#'
#' @description
#' This function takes a list of [bigstatsr::FBM] objects storing statistical
#' results and writes them to FreeSurfer-compatible `.mgh` files.
#' It supports coefficient, standard error, p-value, and residual maps, with
#' optional on-the-fly \eqn{-\log_{10}} transformation of p-values.
#'
#' @param vw_results A named list of [bigstatsr::FBM] objects containing the
#'   statistical results.
#' @param result_path Character string indicating the base output path where the
#'   `.mgh` files will be written.
#' @param fixed_terms Vector of fixed term names to be included in output filenames
#'   (as "stack1", "stack2"...).
#' @param random_terms Vector of random term names used to label ICC statistics.
#' @param mfit_names Optional character vector naming the rows of the `"mfit"`
#'   matrix (one `.mgh` file per row). If `NULL` (default), the linear mixed
#'   model layout is assumed:
#'   `c("singular", "aic", "r2c", "r2m", "icc1", ... )`.
#' @param stat_names Character vector of statistic names to process.
#'   Default: `c("coef", "se","p", "-log10p","resid")`.
#'   The special names: `"-log10p"` and `"fdr"` trigger the on-the-fly p-value
#'   transformations.
#' @param save_resid Logical. Keep the backing around to then save residuals as fbm.
#'   Default: `FALSE`.
#' @param hemi,fs_template Hemisphere and template of the analysis. When given,
#'   the `"fdr"` correction counts only the vertices of the template's cortex
#'   mask (see `get_fdr_mask()`). Default: `NULL` (all vertices, e.g. voxels).
#' @param verbose Logical. Default:`TRUE`
#'
#' @return Invisibly, a character vector with the backing files of the result
#'   FBMs that were converted (excluding the residuals if `save_resid = TRUE`).
#'   These are *not* deleted here, because the returned FBMs may still be
#'   needed after conversion (e.g. by the TFCE permutations, which re-open them
#'   in parallel workers). The caller should remove them on exit, e.g.
#'   `on.exit(remove_files(bk), add = TRUE)`. Scratch FBMs created here for
#'   the `"-log10p"` and `"fdr"` maps are removed straight away.
#'   Side effects: `.mgh` files are written to disk.
#'
#' @details
#' For residuals, all rows are written into a single `.mgh` file. For other
#' stats, data is written to one file per row (i.e. term).
#' Note, by default, the p vector is cast down to float (single precision, 32‑bit),
#' meaning about 7 significant decimal digits are stored (accurately). This is done
#' to cut disk space needed for the results in half.
#'
#' When computing \eqn{-\log_{10}(p)} values, the transformation is applied
#' **in chunks of columns** to avoid loading the full FBM into memory.
#' @noRd
convert_to_mgh <- function(
  vw_results,
  result_path,
  fixed_terms = NULL,
  random_terms = NULL,
  mfit_names = NULL,
  stat_names = c("coef", "se", "p", "-log10p", "resid"),
  save_resid = FALSE,
  hemi = NULL,
  fs_template = NULL,
  verbose = TRUE
) {
  if (verbose) {
    cli::cli_progress_step(
      "Convert coefficients, SEs, and p-values to .mgh format"
    )
  }

  to_remove <- lapply(stat_names, function(stat_name) {
    mode <- "1row.1file"
    rm_backing <- TRUE
    scratch <- FALSE

    if (stat_name == "resid") {
      stat_mgh_paths <- paste(result_path, "residuals.mgh", sep = ".")
      mode <- "allrows.1file"
      rm_backing <- !save_resid
    } else if (stat_name == 'mfit') {
      mfit_labels <- mfit_names %||%
        c(
          'singular',
          'aic',
          'r2c',
          'r2m',
          paste0('icc', seq_along(random_terms))
        )
      stat_mgh_paths <- paste(result_path, mfit_labels, "mgh", sep = ".")
    } else if (stat_name == "cov" | is.null(fixed_terms)) {
      stat_mgh_paths <- paste(result_path, stat_name, "mgh", sep = ".")
    } else {
      stat_mgh_paths <- paste(
        result_path,
        paste0("stack", seq_along(fixed_terms)),
        stat_name,
        "mgh",
        sep = "."
      )
    }

    # Apply -log10 transformation
    if (stat_name == "-log10p") {
      vw_p <- vw_results[["p"]]
      fbm <- bigstatsr::FBM(
        nrow = vw_p$nrow,
        ncol = vw_p$ncol,
        type = vw_p$type_chr,
        backingfile = sub("\\.p\\.bk$", ".-log10p", vw_p$backingfile)
      )
      scratch <- TRUE

      # Memory safe transformation
      bigstatsr::big_apply(
        X = vw_p,
        a.FUN = function(X, ind) {
          fbm[, ind] <- -1 * log10(X[, ind])
          invisible(NULL)
        },
        ind = seq_len(vw_p$ncol),
        block.size = 1000
      )
    } else if (stat_name == "fdr") {
      if (verbose) {
        cli::cli_progress_step("FDR correction", spinner = TRUE)
      }

      vw_p <- vw_results[["p"]]
      fbm <- bigstatsr::FBM(
        nrow = vw_p$nrow,
        ncol = vw_p$ncol,
        type = vw_p$type_chr,
        backingfile = sub("\\.p\\.bk$", ".fdr", vw_p$backingfile)
      )
      scratch <- TRUE

      # BH correction per term / stack, over the cortex mask, so the number of
      # tests is the same for every model on this template. Vertices outside
      # it are not tested (q = 1)
      fdr_mask <- get_fdr_mask(hemi, fs_template, n_verts = vw_p$ncol)
      for (term in seq_len(vw_p$nrow)) {
        q <- rep(1, vw_p$ncol)
        q[fdr_mask] <- stats::p.adjust(vw_p[term, fdr_mask], method = "BH")
        fbm[term, ] <- q
      }

      if (verbose) cli::cli_progress_done()
    } else {
      fbm <- vw_results[[stat_name]]
    }
    # Transform to .mgh
    fbm2mgh(fbm = fbm, fnames = stat_mgh_paths, mode = mode)

    # Scratch FBMs are not returned, so remove them now. The backing files of
    # the result FBMs are handed back to the caller instead (see @return)
    if (scratch) {
      file.remove(fbm$backingfile)
      return(NULL)
    }
    if (rm_backing) fbm$backingfile else NULL
  })

  invisible(unlist(to_remove))
}
