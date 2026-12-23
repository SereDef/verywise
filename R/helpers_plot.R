# =============================================================================
# Plotting internals: resolve the surface mesh, load and mask result maps, read
# threshold files and initialise the Python plotting environment.
#
# Internal:
#   resolve_mesh()
#   load_and_mask_coef()
#   load_threshold_file()
#   init_surf_python()
# Constants:
#   surf_py_env
# =============================================================================

#' Resolve FreeSurfer surface mesh location
#'
#' @description
#' Determines whether to use a local FreeSurfer installation for surface meshes
#' or fall back to `nilearn`'s automatic download and caching mechanism.
#'
#' @param fs_template A character string specifying the template (e.g., `"fsaverage"`).
#' @param fs_home A character string specifying the local `FREESURFER_HOME` path,
#'   or `NULL` to read from environment variables.
#' @param verbose Logical. Whether to print informational messages. Default `TRUE`.
#'
#' @return The FreeSurfer home path when the template is found locally,
#'   or `NULL` to signal Python to use the `nilearn` download+cache path (via fetch_surf_fsaverage)
#'
#' @noRd
resolve_mesh <- function(fs_template, fs_home, verbose = TRUE) {
  if (is.null(fs_home)) {
    fs_home <- Sys.getenv("FREESURFER_HOME")
  }

  if (nzchar(fs_home)) {
    surf_dir <- file.path(fs_home, "subjects", fs_template, "surf")
    if (dir.exists(surf_dir)) {
      vw_message(
        "Using local FreeSurfer mesh from {fs_home}",
        verbose = verbose,
        type = 'note'
      )
      return(fs_home)
    }
    vw_message(
      "{fs_template} surface mesh not found in {.path $FREESURFER_HOME/subjects/}
         {cli::symbol$arrow_right} falling back to nilearn."
    )
  }

  # Warn only when the template is not yet cached
  cache <- file.path(path.expand("~"), "nilearn_data", fs_template)
  if (!dir.exists(cache) || length(list.files(cache, recursive = TRUE)) == 0L) {
    vw_message(c(
      "i" = "Will download {fs_template} surface mesh. This may take up to a minute on the first run.",
      " " = "Meshes will be then cached in {.path ~/nilearn_data/{fs_template}}",
      " " = "Alternatively, provide a path to FreeSurfer (via `fs_home` argument or environment variables)"
    ))
  }

  NULL
}


#' Load and threshold coefficient maps
#'
#' @description
#' Loads a vertex-wise coefficient map from a specified results directory and
#' generates a significance mask based on a threshold method (e.g., Cluster-Wise
#' Significance, FDR, uncorrected p-values, or an absolute numeric threshold).
#'
#' @param hemi Hemisphere identifier (`"lh"` or `"rh"`).
#' @param measure The morphological measure (e.g., `"thickness"`, `"area"`).
#' @param stack The stack or contrast identifier.
#' @param res_dir Path to the directory containing the `.mgh` results files.
#' @param threshold The threshold criteria. Can be:
#'   \itemize{
#'     \item `"cws"` for cluster-wise significance, using whichever cluster map
#'       is present in `res_dir`;
#'     \item `"cws_mcz"` or `"cws_rft"` to select a specific cluster-wise
#'       correction method, when a run produced several (see the `mtc` argument
#'       of [run_vw_lm()]);
#'     \item a string expression like `"fdr < 0.05"` or `"p < 0.01"`;
#'     \item `"tfce < 0.05"` or `"maxt < 0.05"` for the permutation-based
#'       family-wise error maps written by `mtc = "tfce"`;
#'     \item a numeric absolute value;
#'     \item `NULL` for no thresholding.
#'   }
#'
#' @return A named list containing:
#'   * `coef`: The numeric vector of loaded coefficients.
#'   * `mask`: A logical vector indicating significant vertices, or `NULL`.
#' @noRd
load_and_mask_coef <- function(hemi, measure, stack, res_dir, threshold) {
  coef_file <- file.path(
    res_dir,
    paste(hemi, measure, stack, "coef.mgh", sep = ".")
  )

  if (!file.exists(coef_file)) {
    vw_message(c(
      "!" = "Coefficient file not found for {hemi}, skipping: {.file {coef_file}}"
    ))
    return(list(coef = NULL, mask = NULL))
  }

  coef <- load_mgh(coef_file)

  if (is.null(threshold)) {
    return(list(coef = coef, mask = NULL))
  }

  # "cws" = any cluster map; "cws_mcz" / "cws_rft" = that method's cluster map
  cws_methods <- paste0("cws_", names(MTC_FILE_INFIX))

  mask <- if (identical(threshold, "cws") || threshold %in% cws_methods) {
    method <- if (identical(threshold, "cws")) {
      NULL
    } else {
      sub("^cws_", "", threshold)
    }

    ocn <- load_threshold_file(
      type = 'OCN',
      res_dir = res_dir,
      hemi = hemi,
      measure = measure,
      stack = stack,
      method = method
    )

    # keep only vertices belonging to a significant cluster (ocn is a
    # positive integer label; non-significant vertices are 0) # coef[ocn==0] <- NA

    if (!is.null(ocn)) ocn != 0 else NULL
  } else if (is.character(threshold)) {
    if (startsWith(threshold, "fdr")) {
      fdr <- load_threshold_file(
        type = 'FDR',
        res_dir = res_dir,
        hemi = hemi,
        measure = measure,
        stack = stack
      )
      if (!is.null(fdr)) eval(str2lang(threshold)) else NULL
    } else if (startsWith(threshold, "tfce")) {
      tfce <- load_threshold_file(
        type = 'TFCE',
        res_dir = res_dir,
        hemi = hemi,
        measure = measure,
        stack = stack
      )
      if (!is.null(tfce)) eval(str2lang(threshold)) else NULL
    } else if (startsWith(threshold, "maxt")) {
      maxt <- load_threshold_file(
        type = 'MAXT',
        res_dir = res_dir,
        hemi = hemi,
        measure = measure,
        stack = stack
      )
      if (!is.null(maxt)) eval(str2lang(threshold)) else NULL
    } else if (startsWith(threshold, "p")) {
      p <- load_threshold_file(
        type = 'P',
        res_dir = res_dir,
        hemi = hemi,
        measure = measure,
        stack = stack
      )
      if (!is.null(p)) eval(str2lang(threshold)) else NULL
    } else {
      vw_message(
        "Invalid threshold specified: {threshold}. We currently support
                 {.or {.val {c('cws', cws_methods)}}}, or fdr-, tfce-, maxt- and
                 p-based thresholds. No mask will be applied."
      )
      NULL
    }
  } else if (is.numeric(threshold)) {
    abs(coef) >= threshold
  } else {
    vw_message(
      'Invalid threshold specified: {threshold}. No mask will be applied.'
    )
    NULL
  }

  list(coef = coef, mask = mask)
}


#' Load threshold significance maps
#'
#' Internal helper to locate and load specific threshold `.mgh` files
#' (OCN, FDR, or P-value maps).
#'
#' @param type One of `"OCN"` (cluster numbers), `"FDR"`, `"P"`, `"TFCE"`
#'   (TFCE family-wise error p-values) or `"MAXT"` (max-statistic family-wise
#'   error p-values).
#' @param res_dir,hemi,measure,stack Where to look and what for.
#' @param method For `type = "OCN"` only: restrict the search to one
#'   cluster-wise correction method (`"mcz"` or `"rft"`). `NULL` (default)
#'   matches any method.
#'
#' @noRd
load_threshold_file <- function(
  type,
  res_dir,
  hemi,
  measure,
  stack,
  method = NULL
) {
  # Cluster maps are tagged with the method that produced them, see
  # `MTC_FILE_INFIX`. With no `method` given, accept any of them.
  ocn_infix <- if (is.null(method)) {
    paste(MTC_FILE_INFIX, collapse = "|")
  } else if (method %in% names(MTC_FILE_INFIX)) {
    MTC_FILE_INFIX[[method]]
  } else {
    vw_message(c(
      "!" = "Unknown cluster correction method {.val {method}}.",
      "i" = "Expected {.or {.val {names(MTC_FILE_INFIX)}}}."
    ))
    return(NULL)
  }

  file_type <- switch(
    type,
    OCN = paste0("\\.(", ocn_infix, ")\\..*\\.sig\\.ocn\\.mgh$"),
    FDR = "\\.fdr\\.mgh$",
    P = "\\.p\\.mgh$",
    # Permutation-based family-wise error maps, written by `correct_tfce()`.
    # The `P` pattern above does not match these: the regex is anchored right
    # after `stack<i>`, so it only finds `stack<i>.p.mgh`.
    TFCE = "\\.tfce\\.p\\.mgh$",
    MAXT = "\\.maxt\\.p\\.mgh$"
  )

  file <- list.files(
    res_dir,
    pattern = paste0("^", hemi, "\\.", measure, "\\.", stack, file_type),
    full.names = TRUE
  )

  if (length(file) == 0) {
    label <- if (is.null(method)) type else paste(type, method)
    vw_message(c(
      "!" = "No {label} file found for {hemi}.",
      "i" = "Plotting unmasked coefficients."
    ))
    return(NULL)
  }

  if (length(file) > 1) {
    vw_message(c(
      "!" = "Multiple {type} files found for {hemi}, using:
                        {.file {basename(file[1])}}",
      "i" = "Use {.code threshold = \"cws_mcz\"} or
                        {.code \"cws_rft\"} to pick a specific method."
    ))
    file <- file[1]
  }

  return(load_mgh(file))
}


# Session-level init flag
# Avoids querying reticulate::py (which is NULL before first Python call).
surf_py_env <- new.env(parent = emptyenv())


surf_py_env$ready <- FALSE


init_surf_python <- function() {
  if (isTRUE(surf_py_env$ready)) {
    return(invisible(NULL))
  }

  # Ensure reticulate is available
  require_packages('reticulate', call_fn = 'plot_vw_surf')

  req_pkgs <- c(
    "nilearn",
    "numpy",
    "matplotlib",
    "plotly",
    "kaleido",
    "choreographer",
    "logistro"
  )

  # Declare requirements
  reticulate::py_require(req_pkgs)

  missing_pkgs <- Filter(
    function(x) !reticulate::py_module_available(x),
    req_pkgs
  )

  if (length(missing_pkgs) > 0) {
    vw_error(c(
      "Surface plotting requires Python packages that are not available:",
      "i" = "Missing: {.pkg {missing_pkgs}}",
      "i" = "{.pkg verywise} tries to auto-configure these, but this fails if you are using a custom Python setup (e.g., on an HPC cluster) or have {.envvar RETICULATE_PYTHON} set.",
      " " = "To fix this, choose one of the following options:",
      "*" = "Unset {.envvar RETICULATE_PYTHON} in your {.file .Renviron} and restart R to let {.pkg verywise} manage the environment.",
      "*" = "Install the missing packages in your active Python environment via the terminal:",
      " " = " {.code pip install {paste(missing_pkgs, collapse = ' ')}}",
      " " = " Then ensure your {.file .Renviron} points directly to that environment's Python:",
      " " = " {.code RETICULATE_PYTHON=/path/to/your/venv/bin/python}"
    ))
  }

  patch_file <- system.file("python", "patch_kaleido.py", package = "verywise")
  main_file <- system.file("python", "plot_vw_surf.py", package = "verywise")

  if (!nzchar(main_file)) {
    vw_error(
      c(
        "x" = "Cannot find {.file inst/python/plot_vw_surf.py}.",
        ">" = "Try reinstalling {.pkg verywise}."
      ),
      call = NULL
    )
  }

  # Apply the kaleido/orjson patch before loading the renderer
  reticulate::py_run_string(
    paste(readLines(patch_file), collapse = "\n")
  )

  py_code <- paste(readLines(main_file), collapse = "\n")

  tryCatch(
    reticulate::py_run_string(py_code),
    # reticulate::source_python(py_file),
    error = function(e) {
      vw_error(
        c(
          "x" = "Failed to load the Python brain-plot renderer.",
          "i" = "Ensure nilearn, matplotlib and numpy are installed.",
          "i" = "Original error: {conditionMessage(e)}"
        ),
        call = NULL
      )
    }
  )

  surf_py_env$ready <- TRUE
  invisible(NULL)
}
