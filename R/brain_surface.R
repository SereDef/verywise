# =============================================================================
# FreeSurfer surface templates (fsaverage, fsaverage3-6): vertex counts,
# region-of-interest lookup, cortex masks, mesh edges and readable names for
# surface measures. The create_*() functions are developer tools that build the
# masks and edges stored in R/sysdata.rda.
#
# Exported:
#   count_vertices()
#   locate_roi()
#   get_mesh_edges()
# Internal:
#   detect_template()
#   get_outcome_name()
#   mask_cortex()
#   get_fdr_mask()
#   create_cortex_mask()
#   convert_faces_to_edges()
#   create_mesh_edges()
# =============================================================================

#' Count Vertices for a FreeSurfer Template Surface
#'
#' Returns the number of vertices per hemisphere for a given FreeSurfer
#' fsaverage surface template. Templates are icosphere subdivisions of the
#' fsaverage standard surface, with vertex counts decreasing at lower
#' resolutions.
#'
#' @param fs_template A character string specifying the FreeSurfer template.
#'   Must be one of:
#'   \describe{
#'     \item{\code{"fsaverage"}}{Full-resolution standard template (163,842 vertices per hemisphere).}
#'     \item{\code{"fsaverage6"}}{Medium-resolution template (40,962 vertices per hemisphere).}
#'     \item{\code{"fsaverage5"}}{Low-resolution template (10,242 vertices per hemisphere).}
#'     \item{\code{"fsaverage4"}}{Very low-resolution template (2,562 vertices per hemisphere).}
#'     \item{\code{"fsaverage3"}}{Minimal-resolution template (642 vertices per hemisphere).}
#'     \item{\code{"fsmicro"}}{Micro test template (100 vertices per hemisphere).}
#'   }
#'
#' @return An integer giving the number of vertices per hemisphere for the
#'   specified template. Returns \code{NULL} invisibly if \code{fs_template}
#'   does not match any known template.
#'
#' @examples
#' count_vertices("fsaverage")   # 163842
#' count_vertices("fsaverage5")  # 10242
#' count_vertices("fsmicro")     # 100
#'
#' @export
#'
count_vertices <- function(fs_template) {
  n_verts <- switch(
    fs_template,
    fsmicro = 100,
    fsaverage = 163842,
    fsaverage6 = 40962,
    fsaverage5 = 10242,
    fsaverage4 = 2562,
    fsaverage3 = 642
  )
  return(n_verts)
}


#' @title The surface template a map is on, from its number of vertices
#'
#' @param n_verts Number of vertices of the map.
#'
#' @returns The template name (e.g. `"fsaverage5"`), or `NULL` if no template
#'   has that many vertices.
#'
#' @noRd
detect_template <- function(n_verts) {
  templates <- c(
    "fsaverage",
    "fsaverage6",
    "fsaverage5",
    "fsaverage4",
    "fsaverage3",
    "fsmicro"
  )
  n <- vapply(templates, count_vertices, numeric(1))
  hit <- templates[n == n_verts]
  if (length(hit)) hit[1] else NULL
}


#' @title
#' Locate vertices belonging to specific cortical ROIs
#'
#' @description
#' This function identifies which vertices in a cortical surface mesh correspond
#' to one or more specified regions of interest (ROIs), based on the 36 regions of
#' the Desikan-Killiany atlas distributed with FreeSurfer (\code{aparc.annot}).
#' If no ROIs are specified, it returns a full lookup table of all ROIs with vertex
#' counts, proportions, and lobe assignments.
#'
#' @param rois Optional character vector of ROI names to locate (e.g.,
#'   \code{c("insula", "precentral")}). If \code{NULL} (default), the function
#'   returns a full ROI lookup table.
#' @param n_verts Integer. Total number of surface vertices to consider
#'   (default: \code{163842} "fsaverage").
#' @param hemi String: "lh" or "rh". Used to point to the hemisphere-specific
#'   aparc annotation file.
#' @param verbose Logical (default: \code{TRUE}).
#'
#' @return
#' \itemize{
#'   \item If \code{rois} is \code{NULL}, returns a \code{data.frame} with:
#'     \itemize{
#'       \item \code{roi_id}: ROI numeric ID
#'       \item \code{roi_label}: ROI name
#'       \item \code{vw_count}: Number of vertices in the ROI
#'       \item \code{vw_prop}: Proportion of total vertices in the ROI
#'       \item \code{roi_lobe}: Anatomical lobe classification
#'       \item \code{lobe_count}: Total number of vertices in the lobe
#'       \item \code{lobe_prop}: Proportion of vertices in the lobe
#'     }
#'   \item If \code{rois} is provided, returns a logical vector of length
#'     \code{n_verts}, where \code{TRUE} indicates the vertex belongs to one of
#'     the selected ROIs.
#' }
#'
#' @examples
#' # Get the full ROI lookup table
#' roi_table <- locate_roi()
#'
#' # Get a logical vector of vertices in the insula
#' insula_mask <- locate_roi(rois = "insula")
#'
#' @export
#'
locate_roi <- function(
  rois = NULL,
  n_verts = 163842,
  hemi = c('lh', 'rh'),
  verbose = TRUE
) {
  # using Desikan-Killiany 36 regions

  hemi <- match.arg(hemi)
  annot <- aparc.annot[[hemi]]

  all_rois <- annot$label_codes[1:n_verts]
  roi_counts <- as.data.frame(table(all_rois))
  names(roi_counts) <- c('roi_id', 'vw_count')
  roi_counts['vw_prop'] <- round(roi_counts[, 'vw_count'] / n_verts, 3)

  notations <- annot$colortable_df[, c(
    'struct_name',
    'code',
    'hex_color_string_rgb'
  )]
  names(notations) <- c('roi_label', 'roi_id', 'roi_color')

  roi_lookup <- merge(
    notations,
    roi_counts,
    by = 'roi_id',
    all.x = FALSE,
    all.y = TRUE
  )
  roi_lookup <- roi_lookup[order(-roi_lookup$vw_prop), ]

  # Group by lobe (vertex count noted next to each region)
  lobe_map <- list(
    frontal = c(
      'superiorfrontal', # 12.179
      'precentral', # 10.740
      'rostralmiddlefrontal', #  7.243
      'lateralorbitofrontal', #  4.188
      'caudalmiddlefrontal', #  3.736
      'paracentral', #  3.294
      'parsopercularis', #  3.119
      'medialorbitofrontal', #  2.653
      'parstriangularis', #  2.046
      'parsorbitalis', #    956
      'frontalpole'
    ), #    272
    parietal = c(
      'superiorparietal', # 10.456
      'postcentral', #  9.519
      'supramarginal', #  8.600
      'inferiorparietal', #  7.871
      'precuneus'
    ), #  7.308
    temporal = c(
      'superiortemporal', # 7.271
      'fusiform', # 4.714
      'middletemporal', # 4.452
      'inferiortemporal', # 4.415
      'bankssts', # 2.137
      'parahippocampal', # 1.838
      'entorhinal', # 1.102
      'transversetemporal', # 1.064
      'temporalpole'
    ), #   839
    occipital = c(
      'lateraloccipital', # 6.379
      'lingual', # 4.205
      'pericalcarine', # 1.912
      'cuneus'
    ), # 1.630
    cingulate = c(
      'posteriorcingulate', # 3.266  # (Parietal)
      'isthmuscingulate', # 2.531  # (Parietal)
      'caudalanteriorcingulate', # 1.439  # (Frontal)
      'rostralanteriorcingulate'
    ), # 1.350. # (Frontal)
    insula = c("insula") # 5.229
  )

  # Named lookup vector: roi_label -> lobe
  roi_to_lobe <- stats::setNames(
    rep(names(lobe_map), lengths(lobe_map)),
    unlist(lobe_map, use.names = FALSE)
  )

  roi_lookup$roi_lobe <- roi_to_lobe[roi_lookup$roi_label]
  roi_lookup$roi_lobe[is.na(roi_lookup$roi_lobe)] <- "none"

  lobe_stats <- stats::aggregate(
    cbind(lobe_count = vw_count, lobe_prop = vw_prop) ~ roi_lobe,
    data = roi_lookup,
    FUN = sum
  )

  # If no input ROIs are provided just return the entire lookup
  if (is.null(rois)) {
    return(roi_lookup)
  }

  # If only one ROI is provided make sure this is a vector
  rois <- as.vector(rois, mode = "character")

  selected_rois <- roi_lookup[roi_lookup[, 'roi_label'] %in% rois, ]
  vw_message(
    c(
      "i" = "Selected {.val {sum(selected_rois$vw_count)}} vertices ({sum(selected_rois$vw_prop)*100}%) 
      from {length(rois)} region{?s}: {.val2 {selected_rois$roi_label}}"
    ),
    verbose = verbose
  )

  roi_ids <- selected_rois[, 'roi_id']

  roi_locs <- all_rois %in% as.integer(roi_ids)

  return(roi_locs)
}


#' Format a Human-Readable Outcome Label
#'
#' Constructs a descriptive label for a FreeSurfer surface-based morphometric
#' outcome by combining hemisphere and measure names. Intended for use in
#' plot titles, model output tables, and report generation.
#'
#' @param hemi A character string specifying the hemisphere. Must be one of
#'   \code{"lh"} (left hemisphere) or \code{"rh"} (right hemisphere).
#'
#' @param measure A character string specifying the FreeSurfer surface measure.
#'   Must be one of:
#'   \describe{
#'     \item{\code{"thickness"}}{Cortical thickness.}
#'     \item{\code{"area"}}{Cortical surface area (white surface).}
#'     \item{\code{"area.pial"}}{Cortical surface area (pial surface).}
#'     \item{\code{"curv"}}{Mean curvature.}
#'     \item{\code{"jacobian_white"}}{Jacobian determinant of the white surface
#'       deformation field, reflecting distortion applied during spherical
#'       registration (\code{-surfreg}).}
#'     \item{\code{"pial"}}{Pial surface coordinates.}
#'     \item{\code{"pial_lgi"}}{Local gyrification index (pial surface).}
#'     \item{\code{"sulc"}}{Sulcal depth.}
#'     \item{\code{"volume"}}{Cortical gray matter volume.}
#'     \item{\code{"w_g.pct"}}{White/gray matter intensity ratio.}
#'     \item{\code{"white.H"}}{Mean curvature of the white surface.}
#'     \item{\code{"white.K"}}{Gaussian curvature of the white surface.}
#'   }
#'
#' @param sep A character string used to separate the hemisphere label from
#'   the measure name. Defaults to \code{" - "}.
#'
#' @return A single character string combining the hemisphere and measure
#'   labels, e.g. \code{"Left hemisphere - Cortical thickness"}.
#'   Returns a string with \code{NA} as the measure component if
#'   \code{measure} does not match any known value (due to \code{switch()}
#'   returning \code{NULL}, coerced by \code{paste0}).
#'
#' @details
#' Hemisphere labels map \code{"lh"} -> \code{"Left"} and
#' \code{"rh"} -> \code{"Right"}. Measure labels follow FreeSurfer's
#' naming conventions as produced by \code{mris_preproc} and
#' \code{mrisurf_thickness}. The \code{sep} argument allows flexible
#' formatting for different output contexts (e.g., \code{sep = ": "}
#' for axis labels, \code{sep = "\n"} for multi-line plot titles).
#'
#' @seealso \code{\link{count_vertices}} for template resolution lookup.
#'
#' @examples
#' get_outcome_name("lh", "thickness")
#' # "Left hemisphere - Cortical thickness"
#'
#' get_outcome_name("rh", "sulc", sep = ": ")
#' # "Right hemisphere: Sulcal depth"
#' @noRd
get_outcome_name <- function(hemi, measure, sep = ' - ') {
  hemi_name <- if (hemi == "lh") "Left" else "Right"

  meas_name <- switch(
    measure,
    thickness = 'Cortical thickness',
    area = 'Cortical surface area (white surface)',
    area.pial = 'Cortical surface area (pial surface)',
    curv = 'Mean curvature',
    jacobian_white = 'Jacobian determinant (white surface)', # how much the white surface was distorted in order to register to the spherical atlas during the -surfreg step
    pial = 'Pial surface coordinates',
    pial_lgi = 'Local gyrification index (pial surface)', # not in QDECR?
    sulc = 'Sulcal depth',
    volume = 'Cortical gray matter volume',
    w_g.pct = 'White/gray matter intensity ratio',
    white.H = 'Mean curvature (white surface)',
    white.K = 'Gaussian curvature (white surface)'
  )

  paste0(hemi_name, ' hemisphere', sep, meas_name)
}


#' @title Clean out vertices that are not on the cortex
#' @description
#' Clean the super-subject matrix of the vertices that have 0 value or are not
#' located on the cortex, according to FreeSurfer `*cortical.mask.mgh` file
#' distributed in `inst/extdata`. This function is used in
#' [build_supersubject()].
#'
#' @param hemi (default = "lh") hemisphere ("lh" or "rh")
#' @param fs_template (default = "fsaverage")
#'
#' @return A (large) logical vector for cortical (or technical, i.e. vertex = 0) mask.
#'
#' @noRd
mask_cortex <- function(hemi = "lh", fs_template = "fsaverage") {
  # Load mask file
  mask_file <- file.path(
    system.file("extdata", package = "verywise"),
    "cortex_mask",
    # paste0(hemi, ".", fs_template, ".cortex.mask.mgh")
    paste0(hemi, ".", fs_template, ".cortex.mask.rds")
  )
  mask <- readRDS(mask_file)
}


#' @title Vertices counted by the false discovery rate correction
#'
#' @description
#' The Benjamini-Hochberg correction depends on the number of tests. To keep
#' it the same for every model on a template, whatever vertices were dropped
#' (zero variance, a region of interest, ...), `verywise` counts the vertices
#' of the template's cortex mask. Cortex vertices that were not analysed keep
#' p = 1 and still count; vertices outside the mask are not counted (and get
#' q = 1).
#'
#' @param hemi,fs_template Hemisphere and FreeSurfer template, or `NULL`.
#' @param n_verts Number of vertices (or voxels) in the result maps.
#'
#' @returns A logical vector of length `n_verts`: the cortex mask when one is
#'   shipped for `fs_template` and matches `n_verts`, otherwise all `TRUE`
#'   (e.g. voxel-wise results or a template without a mask).
#'
#' @noRd
get_fdr_mask <- function(hemi, fs_template, n_verts) {
  all_verts <- rep(TRUE, n_verts)
  if (is.null(hemi) || is.null(fs_template)) {
    return(all_verts)
  }
  mask_file <- system.file(
    "extdata",
    "cortex_mask",
    paste0(hemi, ".", fs_template, ".cortex.mask.rds"),
    package = "verywise"
  )
  if (!nzchar(mask_file)) {
    return(all_verts)
  }
  mask <- readRDS(mask_file)
  if (length(mask) != n_verts) all_verts else as.logical(mask)
}


#' @title Save logical cortex mask from FreeSurfer cortex.label files
#'
#' @param freesurfer_home : path to freesurfer home
#' @param fsaverage_template : one of "fsaverage" (163842 vertices),
#' "fsaverage6" (40962), "fsaverage5" (10242), "fsaverage4" (2562),
#' "fsaverage3" (642)
#' @param hemi : "lh" of "rh"
#' @param outp_path : path where to save the logical mask
#'
#' @noRd
create_cortex_mask <- function(
  freesurfer_home = '',
  fsaverage_template = 'fsaverage',
  hemi = 'lh',
  outp_path = getwd()
) {
  # Expecting FreeSurfer subject folder structure
  label_file <- file.path(
    freesurfer_home,
    'subjects',
    fsaverage_template,
    'label',
    paste0(hemi, '.cortex.label')
  )

  tot_verts <- switch(
    fsaverage_template,
    fsaverage = 163842,
    fsaverage6 = 40962,
    fsaverage5 = 10242,
    fsaverage4 = 2562,
    fsaverage3 = 642,
    vw_error("Unknown template {.val {fsaverage_template}}.")
  )

  # The first line is a comment, and the 2nd one contains a single number: the number of vertex lines following.
  n_cortex_verts = utils::read.table(
    label_file,
    skip = 1L,
    nrows = 1L,
    col.names = c('num_verts'),
    colClasses = c("integer")
  )$num_verts[1]

  cortex_verts = utils::read.table(
    label_file,
    skip = 2L,
    col.names = c('vertex_index', 'coord1', 'coord2', 'coord3', 'value'),
    colClasses = c("integer", "numeric", "numeric", "numeric", "numeric")
  )

  cortex_verts_idx = cortex_verts$vertex_index

  # Check input
  if (length(cortex_verts_idx) != n_cortex_verts) {
    vw_error(
      "{.file {label_file}} should have {.val {n_cortex_verts}} vertex
              rows (from its header), not {.val {length(cortex_verts_idx)}}."
    )
  }
  if (n_cortex_verts > tot_verts) {
    vw_error(
      "{.val {fsaverage_template}} has {.val {tot_verts}} vertices, but
              the label file lists {.val {n_cortex_verts}}."
    )
  }

  # Create the binary mask
  cortex_mask <- logical(tot_verts)
  # NOTE: FreeSurfer 0-based index --> R 1-based indexing
  cortex_mask[cortex_verts_idx + 1L] <- TRUE

  print(stats::addmargins(table(cortex_mask)))

  saveRDS(
    cortex_mask,
    file.path(
      outp_path,
      paste0(hemi, '.', fsaverage_template, '.cortex.mask.rds')
    )
  )

  NULL
}


# =============================================================================
# Surface mesh topology.
#
# Cluster-based statistics need to know which vertices are neighbours. The
# cortical masks shipped in `inst/extdata/cortex_mask` say *which* vertices to
# analyse, but nothing about how they are connected, so the mesh edge list is
# derived from the FreeSurfer surface files (and cached, because parsing the
# full `fsaverage` mesh is not free).
# =============================================================================

#' @title Vertex adjacency (edge list) of a FreeSurfer surface template
#'
#' @description
#' Returns the unique edges of a FreeSurfer surface mesh, i.e. which pairs of
#' vertices are direct neighbours. This is what [vw_clusters()] needs to find
#' connected clusters of vertices, and hence what drives threshold-free cluster
#' enhancement (see [vw_tfce()]).
#'
#' The edge list only depends on the template and hemisphere, never on the data,
#' so the first call per template parses the FreeSurfer surface file and caches
#' the result; later calls (and later R sessions) read the cache.
#'
#' @param fs_template Character string specifying the FreeSurfer template, see
#'   [count_vertices()]. Default: `"fsaverage"`.
#' @param hemi Character string: `"lh"` or `"rh"`.
#' @param FS_HOME Character string specifying the FreeSurfer home directory.
#'   Defaults to the `FREESURFER_HOME` environment variable.
#' @param surf Character string naming the surface file to read the topology
#'   from. Default: `"white"`. Note that *any* surface of the same template has
#'   the same topology, so this only matters if `white` is missing.
#' @param cache_dir Directory used to cache the parsed edge list. Default:
#'   `tools::R_user_dir("verywise", "cache")`. Pass `NULL` to disable caching.
#' @param verbose Logical. Default: `TRUE`.
#'
#' @details
#' Edges are derived from the mesh faces: every triangle contributes three
#' edges, which are then de-duplicated (each edge is shared by two triangles).
#' Each row is sorted so that the lower vertex index comes first, and the rows
#' are sorted, which makes the result deterministic.
#'
#' Reading FreeSurfer's binary surface format needs the \pkg{freesurferformats}
#' package, which is only a *suggested* dependency: edge lists for the small
#' `fsaverage3` template are shipped with `verywise` (in `inst/extdata`) and are
#' returned without needing either FreeSurfer or `freesurferformats`.
#'
#' @section Caching:
#' Every other template is parsed on **first use** and then cached, as
#' `<cache_dir>/<hemi>.<fs_template>.edges.rds`. With the default `cache_dir`
#' that is
#'
#' ```
#' tools::R_user_dir("verywise", "cache")
#' ```
#'
#' which is a per-user, per-machine directory that persists across R sessions.
#' So the first TFCE run at a given template pays a one-off delay (a few seconds
#' for `fsaverage`, reading ~327k faces) and later runs do not.
#'
#' The cache holds nothing but mesh topology, which depends only on the template
#' and hemisphere, so it is **safe to delete** at any time -- it is simply
#' rebuilt. Pass `cache_dir = NULL` to skip it entirely (useful on a read-only
#' filesystem), or a path of your own to put it elsewhere, e.g. somewhere shared
#' between users of the same cluster.
#'
#' @returns An integer matrix with two columns and one row per edge, holding
#'   1-based vertex indices.
#'
#' @seealso [vw_clusters()], [vw_tfce()].
#'
#' @examples
#' # fsaverage3 edge lists ship with the package, so this needs no FreeSurfer
#' edges <- get_mesh_edges("fsaverage3", "lh", verbose = FALSE)
#' head(edges)
#' nrow(edges) # 1920 edges for 642 vertices
#'
#' @author Serena Defina, 2026.
#' @export
get_mesh_edges <- function(
  fs_template = "fsaverage",
  hemi = c("lh", "rh"),
  FS_HOME = Sys.getenv("FREESURFER_HOME"),
  surf = "white",
  cache_dir = tools::R_user_dir("verywise", "cache"),
  verbose = TRUE
) {
  hemi <- match.arg(hemi)

  n_verts <- count_vertices(fs_template)

  if (is.null(n_verts)) {
    vw_error(c(
      "x" = "Unknown FreeSurfer template: {.val {fs_template}}.",
      "i" = "See {.fn count_vertices} for the supported templates."
    ))
  }

  file_name <- paste(hemi, fs_template, "edges.rds", sep = ".")

  # 1. Edge lists shipped with the package (small templates only) -------------
  shipped <- file.path(
    system.file("extdata", package = "verywise"),
    "mesh_edges",
    file_name
  )

  if (file.exists(shipped)) {
    return(readRDS(shipped))
  }

  # 2. Previously cached ------------------------------------------------------
  cached <- if (is.null(cache_dir)) NULL else file.path(cache_dir, file_name)

  if (!is.null(cached) && file.exists(cached)) {
    edges <- readRDS(cached)
    vw_message(
      "Using cached {fs_template} {hemi} mesh: {.file {cached}}",
      type = "note",
      verbose = verbose
    )
    return(edges)
  }

  # 3. Parse the FreeSurfer surface -------------------------------------------
  require_packages('freesurferformats', call_fn = 'get_mesh_edges')

  surf_file <- file.path(
    FS_HOME,
    "subjects",
    fs_template,
    "surf",
    paste(hemi, surf, sep = ".")
  )

  if (!file.exists(surf_file)) {
    vw_error(c(
      "x" = "Could not find the {.field {fs_template}} {.field {hemi}} surface.",
      "i" = "Looked for {.file {surf_file}}.",
      ">" = "Check that FreeSurfer is installed and {.envvar FREESURFER_HOME}
             is set, or pass {.arg FS_HOME} explicitly."
    ))
  }

  if (verbose) {
    cli::cli_progress_step(
      "Read {fs_template} {hemi} mesh topology",
      spinner = TRUE
    )
  }

  mesh <- freesurferformats::read.fs.surface(surf_file)

  # `read.fs.surface()` returns 1-based faces (it adds 1 to FreeSurfer's
  # 0-based indices), so these line up with R's indexing already
  faces <- mesh$faces

  if (nrow(mesh$vertices) != n_verts) {
    vw_error(c(
      "x" = "{.file {basename(surf_file)}} has {.val {nrow(mesh$vertices)}}
             vertices, but {.field {fs_template}} should have
             {.val {as.integer(n_verts)}}.",
      ">" = "Is {.arg fs_template} correct?"
    ))
  }

  edges <- convert_faces_to_edges(faces)

  if (verbose) {
    cli::cli_progress_done()
  }

  vw_message(
    " * {.val {nrow(edges)}} edges between {.val {as.integer(n_verts)}} vertices",
    verbose = verbose
  )

  # 4. Cache for next time ----------------------------------------------------
  if (!is.null(cached)) {
    ok <- tryCatch(
      {
        dir.create(dirname(cached), recursive = TRUE, showWarnings = FALSE)
        saveRDS(edges, cached)
        TRUE
      },
      error = function(e) FALSE
    )

    if (ok) {
      vw_message(
        "Mesh cached in {.file {cached}}",
        type = "note",
        verbose = verbose
      )
    } else {
      vw_message(
        c(
          "!" = "Could not write the mesh cache to {.file {cached}}.",
          "i" = "The mesh will be re-read next time."
        ),
        verbose = verbose
      )
    }
  }

  edges
}


#' @title Unique undirected edges of a triangular mesh
#'
#' @param faces An `n_faces` x 3 integer matrix of 1-based vertex indices.
#'
#' @returns An integer matrix with two columns, one row per unique edge, with
#'   `edges[, 1] < edges[, 2]` and rows in ascending order.
#'
#' @noRd
convert_faces_to_edges <- function(faces) {
  # Every triangle (a, b, c) contributes the edges a-b, b-c and c-a
  e <- rbind(faces[, c(1L, 2L)], faces[, c(2L, 3L)], faces[, c(3L, 1L)])

  # Undirected: orient every edge low -> high so that duplicates match, then
  # drop the duplicates (each interior edge is shared by two triangles)
  edges <- cbind(pmin.int(e[, 1L], e[, 2L]), pmax.int(e[, 1L], e[, 2L]))

  edges <- unique(edges)

  # Deterministic order, so that the cached file is reproducible
  edges <- edges[order(edges[, 1L], edges[, 2L]), , drop = FALSE]

  storage.mode(edges) <- "integer"
  dimnames(edges) <- NULL

  edges
}


#' @title Save the mesh edge list of a FreeSurfer template
#'
#' @description
#' Generator for the edge lists distributed with `verywise` in
#' `inst/extdata/mesh_edges`. This is the companion of
#' `create_cortex_mask()`: it is not called at run time, only when the shipped
#' files need regenerating (e.g. for a new template, or a new FreeSurfer
#' release).
#'
#' @param freesurfer_home Path to the FreeSurfer installation.
#' @param fs_template One of `"fsaverage"` (163842 vertices), `"fsaverage6"`
#'   (40962), `"fsaverage5"` (10242), `"fsaverage4"` (2562), `"fsaverage3"`
#'   (642).
#' @param hemi `"lh"` or `"rh"`.
#' @param surf Surface to take the topology from. Default `"white"`; any
#'   surface of the same template has the same topology.
#' @param outp_path Directory to write the `.rds` file into.
#'
#' @details
#' Edges are derived from the mesh faces and de-duplicated, see
#' `convert_faces_to_edges()`. The Euler characteristic is checked as a sanity test:
#' a closed triangulated surface must satisfy \eqn{V - E + F = 2}, which catches
#' a mis-parsed or non-manifold mesh.
#'
#' @returns Invisibly, the path written.
#'
#' @seealso [get_mesh_edges()], which reads these files.
#'
#' @author Serena Defina, 2026.
#'
#'
#' @noRd
create_mesh_edges <- function(
  freesurfer_home = '',
  fs_template = 'fsaverage3',
  hemi = c('lh', 'rh'),
  surf = 'white',
  outp_path = getwd()
) {
  hemi <- match.arg(hemi)

  require_packages('freesurferformats', call_fn = 'create_mesh_edges')

  n_verts <- count_vertices(fs_template)

  if (is.null(n_verts)) {
    vw_error("Unknown FreeSurfer template: {.val {fs_template}}.")
  }

  surf_file <- file.path(
    freesurfer_home,
    'subjects',
    fs_template,
    'surf',
    paste(hemi, surf, sep = '.')
  )

  if (!file.exists(surf_file)) {
    vw_error(c(
      "x" = "Surface not found: {.file {surf_file}}",
      ">" = "Check {.arg freesurfer_home}."
    ))
  }

  mesh <- freesurferformats::read.fs.surface(surf_file)

  if (nrow(mesh$vertices) != n_verts) {
    vw_error(
      "{.file {basename(surf_file)}} has {.val {nrow(mesh$vertices)}}
             vertices, but {.field {fs_template}} should have
             {.val {as.integer(n_verts)}}."
    )
  }

  edges <- convert_faces_to_edges(mesh$faces)

  # A closed triangulated surface has V - E + F = 2
  euler <- nrow(mesh$vertices) - nrow(edges) + nrow(mesh$faces)

  if (euler != 2L) {
    vw_error(c(
      "x" = "Euler characteristic is {.val {euler}}, expected
                      {.val {2L}}.",
      "i" = "V = {nrow(mesh$vertices)}, E = {nrow(edges)},
                      F = {nrow(mesh$faces)}",
      ">" = "The mesh may be non-manifold or mis-parsed."
    ))
  }

  out_file <- file.path(
    outp_path,
    paste(hemi, fs_template, 'edges.rds', sep = '.')
  )

  saveRDS(edges, out_file)

  vw_message(c(
    "v" = "{nrow(edges)} edges between {nrow(mesh$vertices)}
                      vertices (V - E + F = 2 {cli::symbol$tick})",
    "i" = "Written to {.file {out_file}}"
  ))

  invisible(out_file)
}
