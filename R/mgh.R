# =============================================================================
# Read and write FreeSurfer .mgh files, and convert result FBMs to .mgh maps.
#
# Exported:
#   load_mgh()
#   write_mgh()
#   as_mgh()
# Internal:
#   write_mask_mgh()
#   fbm2mgh()
#   convert_to_mgh()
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
  to_read <- file(file_path, "rb")
  v <- readBin(to_read, integer(), endian = "big")
  ndim1 <- readBin(to_read, integer(), endian = "big")
  ndim2 <- readBin(to_read, integer(), endian = "big")
  ndim3 <- readBin(to_read, integer(), endian = "big")
  nframes <- readBin(to_read, integer(), endian = "big")
  type <- readBin(to_read, integer(), endian = "big")
  dof <- readBin(to_read, integer(), endian = "big")
  close(to_read)

  to_read <- file(file_path, "rb")
  dump <- readBin(to_read, double(), size = 4, n = 71, endian = "big")
  x <- readBin(to_read, double(), size = 4, n = ndim1 * nframes, endian = "big")
  close(to_read)

  if (as_vector) { x } else {
    list(x = x, v = v, ndim1 = ndim1, ndim2 = ndim2, ndim3 = ndim3, 
         nframes = nframes, type = type, dof = dof)
  }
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
  MRI.UCHAR <- 0
  MRI.INT <- 1
  MRI.LONG <- 2
  MRI.FLOAT <- 3
  MRI.SHORT <- 4
  MRI.BITMAP <- 5
  MRI.TENSOR <- 6
  slices <- c(1:256)

  fid <- file(file_name, open = "wb", blocking = TRUE)
  on.exit(close(fid))

  width <- vol$ndim1
  height <- vol$ndim2
  depth <- vol$ndim3
  nframes <- vol$nframes

  writeBin(as.integer(1), fid, size = 4, endian = "big")
  writeBin(as.integer(width), fid, size = 4, endian = "big")
  writeBin(as.integer(height), fid, size = 4, endian = "big")
  writeBin(as.integer(depth), fid, size = 4, endian = "big")
  writeBin(as.integer(nframes), fid, size = 4, endian = "big")
  writeBin(as.integer(MRI.FLOAT), fid, size = 4, endian = "big")
  writeBin(as.integer(1), fid, size = 4, endian = "big")
  UNUSED.SPACE.SIZE <- 256
  USED.SPACE.SIZE <- (3 * 4 + 4 * 3 * 4)
  unused.space.size <- UNUSED.SPACE.SIZE - 2
  writeBin(as.integer(0), fid, size = 2, endian = "big")
  writeBin(as.integer(rep.int(0, unused.space.size)), fid, size = 1)
  bpv <- 4
  nelts <- width * height

  writeBin(vol$x, fid, size = 4, endian = "big")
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
as_mgh <- function(x, version = 1L,
                   ndim1 = as.integer(length(x)),
                   ndim2 = 1L,
                   ndim3 = 1L, nframes = 1L, type = 3L, dof = 0L) {
  if (!is.vector(x)) {
    stop("as_mgh only support objects of class `vector` right now.")
  } else {
    out <- list(
      x = x, v = version,
      ndim1 = ndim1,
      ndim2 = ndim2,
      ndim3 = ndim3,
      nframes = nframes,
      type = type,
      dof = dof
    )
    return(out)
  }
}


write_mask_mgh <- function(vertex_idx, fs_template = 'fsaverage', file_name) {

  n_verts = count_vertices(fs_template)
  
  mask_vec <- rep(0, n_verts)
  mask_vec[vertex_idx] <- 1
  
  fid <- file(file_name, open = "wb", blocking = TRUE)
  on.exit(close(fid))
  
  writeBin(as.integer(1),       fid, size = 4, endian = "big")  # version
  writeBin(as.integer(n_verts), fid, size = 4, endian = "big")  # ndim1
  writeBin(as.integer(1),       fid, size = 4, endian = "big")  # ndim2 (height)
  writeBin(as.integer(1),       fid, size = 4, endian = "big")  # ndim3 (depth)
  writeBin(as.integer(1),       fid, size = 4, endian = "big")  # nframes
  writeBin(as.integer(3),       fid, size = 4, endian = "big")  # MRI.FLOAT
  writeBin(as.integer(1),       fid, size = 4, endian = "big")  # dof
  
  UNUSED.SPACE.SIZE <- 256
  unused.space.size <- UNUSED.SPACE.SIZE - 2
  writeBin(as.integer(0), fid, size = 2, endian = "big") # ras_good_flag = 0
  writeBin(as.integer(rep.int(0, unused.space.size)), fid, size = 1)
  
  writeBin(as.numeric(mask_vec), fid, size = 4, endian = "big")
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
fbm2mgh <-function(fbm, fnames, mode = '1row.1file') {

  MRI.UCHAR <-  0
  MRI.INT <-    1
  MRI.LONG <-   2
  MRI.FLOAT <-  3
  MRI.SHORT <-  4
  MRI.BITMAP <- 5
  MRI.TENSOR <- 6
  slices <- c(1:256)

  width <- fbm$ncol
  height <- 1
  depth <- 1

  if (mode == '1row.1file') {
    stopifnot(fbm$nrow == length(fnames))
    nframes <- 1
  } else {
    nframes <- fbm$nrow
  }

  for (f in seq_along(fnames)) {
    # Create .mgh file
    fid <- file(fnames[f], open = "wb", blocking = TRUE)

    # Populate it
    writeBin(as.integer(1), fid, size = 4, endian = "big")
    writeBin(as.integer(width), fid, size = 4, endian = "big")
    writeBin(as.integer(height), fid, size = 4, endian = "big")
    writeBin(as.integer(depth), fid, size = 4, endian = "big")
    writeBin(as.integer(nframes), fid, size = 4, endian = "big")
    writeBin(as.integer(MRI.FLOAT), fid, size = 4, endian = "big")
    writeBin(as.integer(1), fid, size = 4, endian = "big")
    UNUSED.SPACE.SIZE <- 256
    USED.SPACE.SIZE <- (3 * 4 + 4 * 3 * 4)
    unused.space.size <- UNUSED.SPACE.SIZE - 2
    writeBin(as.integer(0), fid, size = 2, endian = "big")
    writeBin(as.integer(rep.int(0, unused.space.size)), fid, size = 1)
    bpv <- 4
    nelts <- width * height

    if (mode == '1row.1file') {
      writeBin(fbm[f, ], fid, size = 4, endian = "big")
    } else {
      # memory safe writing
      batch_size <- 1500
      for (start in seq(1, nframes, by = batch_size)) {
        end <- min(start + batch_size - 1, nframes)
        chunk <- fbm[start:end, , drop = FALSE]
        writeBin(as.vector(t(chunk)), fid, size = 4, endian = "big")
      } # make sure it runs sequentially so fid connection is not broken

    }

    close(fid)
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
convert_to_mgh <- function(vw_results,
                           result_path,
                           fixed_terms = NULL,
                           random_terms = NULL,
                           mfit_names = NULL,
                           stat_names = c("coef", "se", "p", "-log10p", "resid"),
                           save_resid = FALSE,
                           verbose = TRUE){
  
  if (verbose) cli::cli_progress_step(
    "Convert coefficients, SEs, and p-values to .mgh format")

  to_remove <- lapply(stat_names, function(stat_name) {

    mode <- "1row.1file"
    rm_backing <- TRUE
    scratch <- FALSE

    if (stat_name == "resid") {
      stat_mgh_paths <- paste(result_path, "residuals.mgh", sep = ".")
      mode <- "allrows.1file"
      rm_backing <- !save_resid
      
    } else if (stat_name == 'mfit') {
      mfit_labels <- mfit_names %||% c('singular', 'aic', 'r2c', 'r2m',
        paste0('icc', seq_along(random_terms)))
      stat_mgh_paths <- paste(result_path, mfit_labels, "mgh", sep = ".")

    } else if (stat_name == "cov" | is.null(fixed_terms)) {
      stat_mgh_paths <- paste(result_path, stat_name, "mgh", sep = ".")

    } else {
      stat_mgh_paths <- paste(result_path, 
        paste0("stack", seq_along(fixed_terms)), stat_name, "mgh", sep = ".")
    }

    # Apply -log10 transformation
    if (stat_name == "-log10p") {

      vw_p <- vw_results[["p"]]
      fbm <- bigstatsr::FBM(nrow = vw_p$nrow,
                            ncol = vw_p$ncol,
                            type = vw_p$type_chr,
                            backingfile = sub("\\.p\\.bk$", ".-log10p",
                                              vw_p$backingfile))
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

     if (verbose) cli::cli_progress_step("FDR correction", spinner=TRUE)

      vw_p <- vw_results[["p"]]
      fbm <- bigstatsr::FBM(nrow = vw_p$nrow,
                            ncol = vw_p$ncol,
                            type = vw_p$type_chr,
                            backingfile = sub("\\.p\\.bk$", ".fdr",
                                              vw_p$backingfile))
      scratch <- TRUE

      # BH correction per term / stack
      for (term in seq_len(vw_p$nrow)) {
        fbm[term, ] <- stats::p.adjust(vw_p[term, ], method = "BH")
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
