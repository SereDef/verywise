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
#' edges <- vw_mesh_edges("fsaverage3", "lh", verbose = FALSE)
#' head(edges)
#' nrow(edges) # 1920 edges for 642 vertices
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#' @export
#'
vw_mesh_edges <- function(fs_template = "fsaverage",
                          hemi = c("lh", "rh"),
                          FS_HOME = Sys.getenv("FREESURFER_HOME"),
                          surf = "white",
                          cache_dir = tools::R_user_dir("verywise", "cache"),
                          verbose = TRUE) {

  hemi <- match.arg(hemi)

  n_verts <- count_vertices(fs_template)

  if (is.null(n_verts)) {
    vw_error(c("x" = "Unknown FreeSurfer template: {.val {fs_template}}.",
               "i" = "See {.fn count_vertices} for the supported templates."))
  }

  file_name <- paste(hemi, fs_template, "edges.rds", sep = ".")

  # 1. Edge lists shipped with the package (small templates only) -------------
  shipped <- file.path(system.file("extdata", package = "verywise"),
                       "mesh_edges", file_name)

  if (file.exists(shipped)) return(readRDS(shipped))

  # 2. Previously cached ------------------------------------------------------
  cached <- if (is.null(cache_dir)) NULL else file.path(cache_dir, file_name)

  if (!is.null(cached) && file.exists(cached)) {
    edges <- readRDS(cached)
    vw_message("Using cached {fs_template} {hemi} mesh: {.file {cached}}",
               type = "note", verbose = verbose)
    return(edges)
  }

  # 3. Parse the FreeSurfer surface -------------------------------------------
  require_packages('freesurferformats', call_fn = 'vw_mesh_edges')

  surf_file <- file.path(FS_HOME, "subjects", fs_template, "surf",
                         paste(hemi, surf, sep = "."))

  if (!file.exists(surf_file)) {
    vw_error(c(
      "x" = "Could not find the {.field {fs_template}} {.field {hemi}} surface.",
      "i" = "Looked for {.file {surf_file}}.",
      ">" = "Check that FreeSurfer is installed and {.envvar FREESURFER_HOME}
             is set, or pass {.arg FS_HOME} explicitly."))
  }

  if (verbose) {
    cli::cli_progress_step("Read {fs_template} {hemi} mesh topology",
                           spinner = TRUE)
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
      ">" = "Is {.arg fs_template} correct?"))
  }

  edges <- .faces_to_edges(faces)

  if (verbose) cli::cli_progress_done()

  vw_message(" * {.val {nrow(edges)}} edges between {.val {as.integer(n_verts)}} vertices",
             verbose = verbose)

  # 4. Cache for next time ----------------------------------------------------
  if (!is.null(cached)) {
    ok <- tryCatch({
      dir.create(dirname(cached), recursive = TRUE, showWarnings = FALSE)
      saveRDS(edges, cached)
      TRUE
    }, error = function(e) FALSE)

    if (ok) {
      vw_message("Mesh cached in {.file {cached}}", type = "note", verbose = verbose)
    } else {
      vw_message(c("!" = "Could not write the mesh cache to {.file {cached}}.",
                   "i" = "The mesh will be re-read next time."), verbose = verbose)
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
#' @keywords internal
#' @noRd
.faces_to_edges <- function(faces) {

  # Every triangle (a, b, c) contributes the edges a-b, b-c and c-a
  e <- rbind(faces[, c(1L, 2L)],
             faces[, c(2L, 3L)],
             faces[, c(3L, 1L)])

  # Undirected: orient every edge low -> high so that duplicates match, then
  # drop the duplicates (each interior edge is shared by two triangles)
  edges <- cbind(pmin.int(e[, 1L], e[, 2L]),
                 pmax.int(e[, 1L], e[, 2L]))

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
#' [create_cortex_mask()]: it is not called at run time, only when the shipped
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
#' `.faces_to_edges()`. The Euler characteristic is checked as a sanity test:
#' a closed triangulated surface must satisfy \eqn{V - E + F = 2}, which catches
#' a mis-parsed or non-manifold mesh.
#'
#' @returns Invisibly, the path written.
#'
#' @seealso [vw_mesh_edges()], which reads these files.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
create_mesh_edges <- function(freesurfer_home = '',
                              fs_template = 'fsaverage3',
                              hemi = c('lh', 'rh'),
                              surf = 'white',
                              outp_path = getwd()) {

  hemi <- match.arg(hemi)

  require_packages('freesurferformats', call_fn = 'create_mesh_edges')

  n_verts <- count_vertices(fs_template)

  if (is.null(n_verts)) {
    vw_error("Unknown FreeSurfer template: {.val {fs_template}}.")
  }

  surf_file <- file.path(freesurfer_home, 'subjects', fs_template, 'surf',
                         paste(hemi, surf, sep = '.'))

  if (!file.exists(surf_file)) {
    vw_error(c("x" = "Surface not found: {.file {surf_file}}",
               ">" = "Check {.arg freesurfer_home}."))
  }

  mesh <- freesurferformats::read.fs.surface(surf_file)

  if (nrow(mesh$vertices) != n_verts) {
    vw_error("{.file {basename(surf_file)}} has {.val {nrow(mesh$vertices)}}
             vertices, but {.field {fs_template}} should have
             {.val {as.integer(n_verts)}}.")
  }

  edges <- .faces_to_edges(mesh$faces)

  # A closed triangulated surface has V - E + F = 2
  euler <- nrow(mesh$vertices) - nrow(edges) + nrow(mesh$faces)

  if (euler != 2L) {
    vw_error(c("x" = "Euler characteristic is {.val {euler}}, expected
                      {.val {2L}}.",
               "i" = "V = {nrow(mesh$vertices)}, E = {nrow(edges)},
                      F = {nrow(mesh$faces)}",
               ">" = "The mesh may be non-manifold or mis-parsed."))
  }

  out_file <- file.path(outp_path,
                        paste(hemi, fs_template, 'edges.rds', sep = '.'))

  saveRDS(edges, out_file)

  vw_message(c("v" = "{nrow(edges)} edges between {nrow(mesh$vertices)}
                      vertices (V - E + F = 2 {cli::symbol$tick})",
               "i" = "Written to {.file {out_file}}"))

  invisible(out_file)
}
