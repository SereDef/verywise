# =============================================================================
# Threshold-free cluster enhancement (TFCE): settings, the TFCE transform,
# permutation-based correction and cluster reports.
#
#
# Cluster-extent correction (`mtc = "mcz"` / `"rft"`) asks a single question:
# "which blobs survive at one arbitrary cluster-forming threshold?". TFCE
# instead integrates cluster support over *all* thresholds, so a vertex earns
# credit for sitting in a large cluster at a low threshold or a small cluster at
# a high one. Inference is then vertex-wise (you can point at a vertex, unlike
# cluster-extent methods) with family-wise error control, using a permutation
# null built from the data rather than an assumed random field.
#
# See `helpers_permute.R` for how the permuted statistic maps are generated, and
# `vignette("11-multiple-testing-correction")` for how this compares to the
# other strategies.
#
# Exported:
#   tfce_control()
#   print.tfce_control()
#   vw_clusters()
#   vw_tfce()
#   vw_tfce_threshold()
# Internal:
#   correct_tfce()
#   run_tfce()
#   merge_tfce_summary()
#   compute_perm_pvalue()
#   report_perm_clusters()
# =============================================================================

#' @title Settings for threshold-free cluster enhancement
#'
#' @description
#' Collects the TFCE settings into a single validated object, so that the
#' `run_*` functions take one `tfce_control` argument rather than a handful of
#' loose ones. This mirrors how `lmm_control` wraps [lme4::lmerControl()].
#'
#' @param terms Character vector naming the model term(s) to correct, as they
#'   appear in the `stack_names.txt` output file. **Required** when
#'   `mtc` includes `"tfce"`: unlike the other corrections, TFCE costs a full
#'   permutation run *per term*, so the choice is explicit rather than implied.
#' @param nperm Number of permutations per term. Default: 1000. The smallest
#'   p-value obtainable is `1 / (nperm + 1)`, so `nperm` should be comfortably
#'   larger than `1 / p`.
#' @param tail `2` for a two-sided test (default), `1` or `-1` for one-sided.
#' @param E,H Cluster-extent and height exponents, see [vw_tfce()].
#'   Defaults: `E = 1`, `H = 2` (the convention for surface data).
#' @param n_steps Number of threshold steps to integrate over. Default: 100.
#' @param p Family-wise error threshold used to build the output cluster map
#'   (`.tfce.sig.ocn.mgh`). Default: 0.025, i.e. 0.05 Bonferroni-corrected for
#'   the two hemispheres, which are analysed in separate runs (the same
#'   convention as `cwp_thr` and FreeSurfer's `--2spaces`). Use 0.05 when only
#'   one hemisphere is analysed. The corrected p-value maps (`.tfce.p.mgh`,
#'   `.maxt.p.mgh`) do not depend on `p`: they are family-wise error p-values
#'   *within* the hemisphere. Without this correction, the family-wise error
#'   rate over both hemispheres would be up to \eqn{1 - 0.95^2 \approx 0.0975}.
#' @param perm_type Permutation scheme, used only by the mixed-model pipeline
#'   [run_vw_fastlmm()], where observations are not freely exchangeable. One of
#'   `"within_between"` (default: shuffle observations within each group,
#'   then swap whole groups of equal size), `"within"` (only within groups),
#'   `"between"` (only whole groups of equal size) or `"free"` (unrestricted,
#'   for comparison only). Ignored by [run_vw_lm()], which permutes freely because
#'   it has no grouping factor.
#'
#' @returns An object of class `tfce_control`: a validated `list` with one
#'   element per argument.
#'
#' @seealso [run_vw_lm()], [vw_tfce()], [vw_tfce_threshold()].
#'
#' @examples
#' # Correct a single term with the defaults
#' tfce_control(terms = "age")
#'
#' # A cheaper configuration, e.g. while tuning a model
#' tfce_control(terms = c("age", "sexMale"), nperm = 200, n_steps = 50)
#'
#' @author Serena Defina, 2026.
#'
#' @export
#'
tfce_control <- function(
  terms = NULL,
  nperm = 1000,
  tail = 2,
  E = 1,
  H = 2,
  n_steps = 100,
  p = 0.025,
  perm_type = c("within_between", "within", "between", "free")
) {
  perm_type <- match.arg(perm_type)

  if (!is.null(terms)) {
    if (!is.character(terms) || !length(terms) || anyNA(terms)) {
      vw_error(c(
        "x" = "{.arg terms} must be a character vector of model term names.",
        "i" = "These are listed in the {.file stack_names.txt} output file."
      ))
    }
    terms <- unique(terms)
  }

  check_numeric_param(nperm, integer = TRUE, lower = 1, upper = 1e6)
  check_numeric_param(tail, set = c(-1, 1, 2))
  check_numeric_param(E, lower = 0, upper = 10)
  check_numeric_param(H, lower = 0, upper = 10)
  check_numeric_param(n_steps, integer = TRUE, lower = 2, upper = 1000)
  check_numeric_param(p, lower = 0, upper = 1)

  if (p < 1 / (nperm + 1)) {
    vw_message(c(
      "!" = "{.arg nperm} = {.val {nperm}} cannot resolve a threshold of
             {.arg p} = {.val {p}}.",
      "i" = "The smallest p-value {.val {nperm}} permutations can produce is
             {.val {signif(1 / (nperm + 1), 3)}}.",
      ">" = "Increase {.arg nperm} to at least {.val {ceiling(1 / p) - 1}}."
    ))
  }

  structure(
    list(
      terms = terms,
      nperm = as.integer(nperm),
      tail = as.integer(tail),
      E = E,
      H = H,
      n_steps = as.integer(n_steps),
      p = p,
      perm_type = perm_type
    ),
    class = "tfce_control"
  )
}


#' @export
print.tfce_control <- function(x, ...) {
  cli::cli_text("{.cls tfce_control}")
  cli::cli_bullets(c(
    "*" = paste0(
      "terms:   ",
      if (is.null(x$terms)) "<none>" else paste(x$terms, collapse = ", ")
    ),
    "*" = paste0("nperm:   ", x$nperm),
    "*" = paste0("tail:    ", x$tail),
    "*" = paste0("E, H:    ", x$E, ", ", x$H),
    "*" = paste0("n_steps: ", x$n_steps),
    "*" = paste0("p:       ", x$p),
    "*" = paste0("perm:    ", x$perm_type)
  ))
  invisible(x)
}


#' @title Apply threshold-free cluster enhancement to a fitted model
#'
#' @description
#' The TFCE post-processing step of [run_vw_lm()]. For each requested term it
#' builds a permutation null, enhances the observed statistic map, and writes
#' family-wise error corrected p-value maps and a cluster map.
#'
#' @param out The named list of result containers, see `build_output_fbms()`.
#' @param ss The super-subject [bigstatsr::FBM].
#' @param model_template A `vw_lm_template`, see `precompile_lm()`.
#' @param fixed_terms Character vector of design-matrix column names.
#' @param control A `tfce_control` object, see [tfce_control()].
#' @param good_verts Integer vector of the vertices that were analysed.
#' @param chunk_seq List of vertex chunks, see `make_chunk_sequence()`.
#' @param edges Mesh adjacency, see [get_mesh_edges()].
#' @param result_path Base path of the output files.
#' @param n_verts Number of vertices in the template.
#' @param save_optional_cluster_info Logical. Also save the permutation null
#'   (`.tfce.perm.rds`). Default: `FALSE`.
#' @param n_cores,seed Parallel processing settings.
#' @param verbose Logical.
#'
#' @details
#' Per term, in order:
#' \enumerate{
#'   \item draw `nperm` permutations and pre-compute the Freedman-Lane reduced
#'     model (`fit_reduced_lm()`);
#'   \item sweep the super-subject matrix **once**, filling a transient
#'     `nperm` x `n_verts` file-backed matrix of permuted t-maps
#'     (`compute_perm_tmaps()`);
#'   \item enhance each permuted map and keep only its maximum, giving the null
#'     distributions of `max|TFCE|` and `max|t|`;
#'   \item compare the observed maps against those nulls
#'     (`compute_perm_pvalue()`).
#' }
#'
#' The permuted t-maps are buffered on disk because TFCE needs a *whole* map
#' before it can cluster anything, while the model is solved chunk by chunk to
#' keep memory bounded. Buffering costs `nperm * n_verts * 4` bytes (about
#' 650 MB at `nperm = 1000` on `fsaverage`) and is removed on exit. The
#' alternative, re-reading the brain data once per permutation, would multiply
#' disk traffic by `nperm`.
#'
#' The same permutations also give a `max|t|` null essentially for free, so a
#' vertex-wise family-wise error map is written alongside the TFCE one. It needs
#' no cluster assumptions at all, but is less sensitive to spatially extended
#' effects.
#'
#' @returns A `list` with the updated `out`, a per-term `results` summary and
#'   the `info` actually used (for the yaml output).
#'
#' @seealso [vw_tfce()], [tfce_control()], [vw_tfce_threshold()].
#'
#' @author Serena Defina, 2026.
#'
#'
#' @noRd
correct_tfce <- function(
  out,
  ss,
  model_template,
  fixed_terms,
  control,
  good_verts,
  chunk_seq,
  edges,
  result_path,
  n_verts,
  save_optional_cluster_info = FALSE,
  n_cores = 1,
  seed = 3108,
  verbose = TRUE
) {
  # Resolve the requested term names to design-matrix columns
  term_idx <- match(control$terms, fixed_terms)

  if (anyNA(term_idx)) {
    vw_error(c(
      "x" = "Cannot correct unknown term{?s}: {.val {control$terms[is.na(term_idx)]}}.",
      "i" = "This model's terms are: {.or {.val {fixed_terms}}}.",
      ">" = "These are the names in the {.file stack_names.txt} output file."
    ))
  }

  keep_rows <- model_template$keep
  m <- model_template$m

  # One row per model term, so these line up with `coef` / `se` / `p`. Rows of
  # terms that were not corrected keep their initial values.
  containers <- c("tfce", "tfce_p", "maxt_p", "tfce_clust")

  for (nm in containers) {
    out[[nm]] <- build_output_fbm(
      result_path,
      nm,
      nrow = length(fixed_terms),
      ncol = n_verts
    )
  }

  # Vertices outside the analysis mask must not join clusters
  in_mask <- logical(n_verts)
  in_mask[good_verts] <- TRUE

  results <- list()

  for (j in seq_along(term_idx)) {
    k <- term_idx[j]
    term <- control$terms[j]
    stack_path <- paste0(result_path, ".stack", k)

    vw_message(
      "\nTFCE correction for {.strong {term}}
               ({.val {control$nperm}} permutations)",
      type = 'note',
      verbose = verbose
    )

    # ---- 1. Permutations and the reduced (nuisance only) model -------------
    # Single-level models permute freely; a mixed model has to respect the
    # exchangeability blocks its grouping factor induces
    # Drawn from a fixed, term-specific seed: otherwise they would depend on
    # the state the RNG was left in by the earlier (parallel) steps, which
    # differs with `n_cores`, and results would not be reproducible
    perm <- with_seed(seed + k, {
      if (inherits(model_template, "vw_fastlmm_template")) {
        make_perm_blocks(
          model_template$group,
          control$nperm,
          type = control$perm_type
        )
      } else {
        make_perm_matrix(model_template$n_obs, control$nperm)
      }
    })

    # Only the per-permutation statistic depends on the model, so it is built
    # once here and called per chunk below
    perm_fun <- make_perm_fun(
      model_template,
      k = k,
      perm = perm,
      mfit = out$mfit
    )

    # ---- 2. Permuted t-maps, one sweep of the brain data -------------------
    tperm <- build_output_fbm(
      result_path,
      paste0("stack", k, ".tperm"),
      nrow = control$nperm,
      ncol = n_verts
    )

    # Freed at the end of this term's iteration, so several corrected terms do
    # not each leave a ~650 MB buffer behind. The `on.exit()` is the safety net
    # for an error partway through.
    tperm_bk <- tperm$backingfile
    on.exit(remove_files(tperm_bk), add = TRUE)

    if (verbose) {
      cli::cli_progress_step(
        "Fit permuted models... this may take some time",
        spinner = TRUE
      )
    }

    with_parallel(n_cores = n_cores, seed = seed, verbose = FALSE, expr = {
      foreach::foreach(
        chunk = chunk_seq,
        .packages = c("bigstatsr"),
        .export = c(
          "compute_perm_tmaps",
          "pool_chunk",
          "compute_barnard_rubin_df",
          "solve_chol",
          "compute_chol"
        )
      ) %dopar%
        {
          Y <- ss[keep_rows, chunk, drop = FALSE]
          ok <- is.finite(colSums(Y))
          if (any(ok)) {
            tperm[, chunk[ok]] <- perm_fun(Y[, ok, drop = FALSE], chunk[ok])
          }
          NULL
        }
    })

    if (verbose) {
      cli::cli_progress_done()
    }

    # ---- 3. Observed maps --------------------------------------------------
    t_obs <- out$coef[k, ] / out$se[k, ]
    t_obs[!is.finite(t_obs) | !in_mask] <- 0

    if (!any(t_obs != 0)) {
      vw_error(c(
        "x" = "The statistic map of {.val {term}} is empty or constant, so
               TFCE has nothing to integrate over.",
        "i" = "Check the {.file .issues.log} file: did any vertex fit?"
      ))
    }

    # The integration step is max|t| / n_steps of *each* map (observed and
    # permuted alike), as in PALM: one fixed rule applied to every map keeps
    # the maxima exchangeable, so the permutation test is exact
    tfce_obs <- vw_tfce(
      t_obs,
      edges,
      n_verts = n_verts,
      E = control$E,
      H = control$H,
      n_steps = control$n_steps,
      tail = control$tail
    )

    # ---- 4. Null distributions of the maximum statistic --------------------
    if (verbose) {
      cli::cli_progress_step(
        "Enhance {control$nperm} permuted maps",
        spinner = TRUE
      )
    }

    nulls <- NULL

    with_parallel(n_cores = n_cores, seed = seed, verbose = FALSE, expr = {
      nulls <- foreach::foreach(
        pp = seq_len(control$nperm),
        .combine = "rbind",
        .packages = c("bigstatsr"),
        .export = c("vw_tfce", "vw_clusters")
      ) %dopar%
        {
          tp <- tperm[pp, ]
          tp[!is.finite(tp) | !in_mask] <- 0
          tf <- vw_tfce(
            tp,
            edges,
            n_verts = n_verts,
            E = control$E,
            H = control$H,
            n_steps = control$n_steps,
            tail = control$tail
          )
          c(max(abs(tf)), max(abs(tp)))
        }
    })

    if (verbose) {
      cli::cli_progress_done()
    }

    null_tfce <- nulls[, 1]
    null_maxt <- nulls[, 2]

    # ---- 5. Family-wise error corrected p-values --------------------------
    p_tfce <- compute_perm_pvalue(tfce_obs, null_tfce)
    p_maxt <- compute_perm_pvalue(t_obs, null_maxt)

    # Outside the mask nothing was tested
    p_tfce[!in_mask] <- 1
    p_maxt[!in_mask] <- 1

    out$tfce[k, ] <- tfce_obs
    out$tfce_p[k, ] <- p_tfce
    out$maxt_p[k, ] <- p_maxt

    # ---- 6. Cluster map at the requested threshold -------------------------
    sig <- in_mask & p_tfce <= control$p

    clust <- vw_clusters(sig, edges, n_verts = n_verts)

    # Number clusters by descending size, as `mri_surfcluster` does
    label <- integer(n_verts)
    if (length(clust$size)) {
      rank_by_size <- order(order(clust$size, decreasing = TRUE))
      inside <- clust$label > 0L
      label[inside] <- rank_by_size[clust$label[inside]]
    }

    out$tfce_clust[k, ] <- label

    # ---- 7. Write the maps (and, optionally, the null) --------------------
    # The TFCE statistic itself is not written: its scale is arbitrary and
    # `tfce.p` is a monotone transform of it
    write_mgh(as_mgh(p_tfce), paste0(stack_path, ".tfce.p.mgh"))
    write_mgh(as_mgh(p_maxt), paste0(stack_path, ".maxt.p.mgh"))
    write_mgh(as_mgh(label), paste0(stack_path, ".tfce.sig.ocn.mgh"))

    if (save_optional_cluster_info) {
      saveRDS(
        list(
          term = term,
          stack = k,
          control = control,
          null_tfce = null_tfce,
          null_maxt = null_maxt,
          in_mask = in_mask
        ),
        paste0(stack_path, ".tfce.perm.rds")
      )
    }

    results[[term]] <- report_perm_clusters(
      label = label,
      coef = out$coef[k, ],
      t_map = t_obs,
      p_map = p_tfce,
      maxt_p = p_maxt,
      p = control$p,
      nperm = control$nperm,
      name = term,
      verbose = verbose
    )

    # Release this term's permuted-t buffer before starting the next one
    rm(tperm)
    remove_files(tperm_bk)
  }

  list(
    out = out,
    results = results,
    info = list(
      'terms' = control$terms,
      'nperm' = control$nperm,
      'tail' = control$tail,
      'E' = control$E,
      'H' = control$H,
      'n_steps' = control$n_steps,
      'p_threshold' = control$p
    )
  )
}


#' Apply TFCE when `mtc` asks for it
#'
#' The pipeline step around `correct_tfce()`: a no-op unless `"tfce"` is in
#' `mtc`, otherwise it loads the mesh edges and runs the correction.
#'
#' @returns The `list` of `correct_tfce()`; without TFCE, `out` unchanged and
#'   empty `info` and `results`.
#'
#' @noRd
run_tfce <- function(
  out,
  mtc,
  control,
  ss,
  model_template,
  fixed_terms,
  good_verts,
  chunk_seq,
  hemi,
  fs_template,
  FS_HOME,
  result_path,
  n_verts,
  save_optional_cluster_info = FALSE,
  n_cores = 1,
  seed = 3108,
  verbose = TRUE
) {
  if (!"tfce" %in% mtc) {
    return(list(out = out, info = '', results = ''))
  }

  correct_tfce(
    out = out,
    ss = ss,
    model_template = model_template,
    fixed_terms = fixed_terms,
    control = control,
    good_verts = good_verts,
    chunk_seq = chunk_seq,
    edges = get_mesh_edges(
      fs_template = fs_template,
      hemi = hemi,
      FS_HOME = FS_HOME,
      verbose = FALSE
    ),
    result_path = result_path,
    n_verts = n_verts,
    save_optional_cluster_info = save_optional_cluster_info,
    n_cores = n_cores,
    seed = seed,
    verbose = verbose
  )
}


#' Fold the TFCE results into the model summary fields
#'
#' TFCE runs after `correct_and_summarize()`, and is reported alongside the
#' cluster-wise methods: its clusters go under each corrected term in `results`
#' (`n_tfce_clusters`, `tfce_cluster_summary`, see `add_cluster_results()`),
#' its settings under `cluster_correction$tfce`.
#'
#' @param corrected The output of `correct_and_summarize()`.
#' @param tfce The output of `run_tfce()`.
#'
#' @returns A `list` with the `results` and `cluster_correction` fields of the
#'   model summary.
#'
#' @noRd
merge_tfce_summary <- function(corrected, tfce) {
  cluster_correction <- corrected$cluster_correction

  if (identical(tfce$info, '')) {
    return(list(
      results = corrected$results,
      cluster_correction = cluster_correction
    ))
  }

  if (identical(cluster_correction, '')) {
    cluster_correction <- list()
  }

  list(
    results = add_cluster_results(corrected$results, tfce$results, "tfce"),
    cluster_correction = c(cluster_correction, list(tfce = tfce$info))
  )
}


#' @title Find connected clusters of vertices on a surface mesh
#'
#' @description
#' Labels the connected components formed by the non-zero entries of `x`, given
#' the mesh adjacency in `edges`. This is the one place in `verywise` where
#' cluster labelling happens, so that the implementation can be swapped without
#' touching the statistics built on top of it.
#'
#' @param x Numeric or logical vector, one value per vertex. Non-zero (and
#'   non-`NA`) entries are "in the mask" and can form clusters.
#' @param edges Two-column integer matrix of mesh edges, see [get_mesh_edges()].
#' @param n_verts Total number of vertices. Defaults to `length(x)`.
#'
#' @details
#' Uses `igraph::components()`, which is why \pkg{igraph} is a suggested
#' dependency.
#'
#' The graph is built with an explicit vertex count, so vertices with an index
#' above the highest surviving edge still get a label. Building it from the edge
#' list alone silently truncates the labelling, which is a nasty failure mode:
#' it depends on the data (which edges happen to survive) rather than on the
#' mesh, so it comes and goes between thresholds.
#'
#' Vertices outside the mask are isolated before labelling, so a returned
#' cluster never mixes masked and unmasked vertices, and `size` counts only
#' in-mask vertices.
#'
#' @returns A `list` with
#' \describe{
#'   \item{`label`}{Integer vector of length `n_verts`: the cluster number of
#'     each vertex, or `0` for vertices not in any cluster.}
#'   \item{`size`}{Integer vector of cluster sizes (in vertices), indexed by
#'     cluster number.}
#'   \item{`edges`}{The subset of `edges` with both endpoints in the mask.
#'     Because masks shrink as a threshold rises, this can be fed back in as
#'     `edges` at the next, higher threshold, which is what makes [vw_tfce()]
#'     progressively cheaper.}
#' }
#'
#' @seealso [vw_tfce()], [get_mesh_edges()].
#'
#' @examplesIf requireNamespace("igraph", quietly = TRUE)
#' # A tiny mesh: 1-2-3 form a triangle, 5-6 are joined, 4 and 7 are isolated
#' edges <- cbind(c(1L, 2L, 1L, 5L), c(2L, 3L, 3L, 6L))
#' cl <- vw_clusters(c(1, 1, 1, 0, 1, 1, 1), edges, n_verts = 7)
#' cl$label # 1 1 1 0 2 2 3
#' cl$size  # 3 2 1
#'
#' @author Serena Defina, 2026.
#' @export
vw_clusters <- function(x, edges, n_verts = length(x)) {
  keep <- !is.na(x) & x != 0

  label <- integer(n_verts)

  if (!any(keep)) {
    return(list(
      label = label,
      size = integer(0),
      edges = edges[0L, , drop = FALSE]
    ))
  }

  # Only edges with *both* endpoints in the mask can join vertices into a
  # cluster. Dropping the others also isolates every out-of-mask vertex.
  surviving <- edges[keep[edges[, 1L]] & keep[edges[, 2L]], , drop = FALSE]

  if (!nrow(surviving)) {
    # No edges left: every in-mask vertex is its own cluster of size 1
    n_keep <- sum(keep)
    label[keep] <- seq_len(n_keep)
    return(list(label = label, size = rep.int(1L, n_keep), edges = surviving))
  }

  require_packages('igraph', call_fn = 'vw_clusters')

  # NOTE: `n = n_verts` is essential. Without it igraph only knows about
  # vertices up to `max(surviving)`, so any vertex above that is dropped from
  # the membership vector and silently mislabelled.
  graph <- igraph::make_graph(
    as.vector(t(surviving)),
    n = n_verts,
    directed = FALSE
  )

  comp <- igraph::components(graph)

  # Out-of-mask vertices are isolated, so each appears as its own component;
  # keep only the components that contain in-mask vertices and renumber them
  # 1..n_clusters
  kept_comps <- sort(unique(comp$membership[keep]))

  label[keep] <- match(comp$membership[keep], kept_comps)

  list(
    label = label,
    size = as.integer(comp$csize[kept_comps]),
    edges = surviving
  )
}


#' @title Threshold-free cluster enhancement of a statistic map
#'
#' @description
#' Computes the TFCE statistic at every vertex: the cluster-extent support for
#' that vertex, integrated over all thresholds, rather than evaluated at one
#' arbitrary cluster-forming threshold.
#'
#' \deqn{TFCE(v) = \int e(h)^E \, h^H \, dh}
#'
#' where \eqn{e(h)} is the size of the cluster containing vertex \eqn{v} when
#' the map is thresholded at height \eqn{h}. The size is a number of
#' vertices, not a surface area (PALM uses the area). This does not affect the
#' validity of the permutation test, but it makes clusters in densely sampled
#' regions of the template mesh count a little more.
#'
#' @param stat Numeric vector of vertex-wise statistics (typically t-values).
#' @param edges Two-column integer matrix of mesh edges, see [get_mesh_edges()].
#' @param n_verts Total number of vertices. Defaults to `length(stat)`.
#' @param E Cluster-extent exponent. Default: 1.
#' @param H Height exponent. Default: 2.
#' @param dh Integration step (threshold increment). `NULL` (default) uses
#'   `max(abs(stat)) / n_steps` of the map itself, as PALM does. Alternatively,
#'   a fixed positive number. Either way, apply the same *rule* to the observed
#'   map and to every permuted map: the permutation maxima are then
#'   exchangeable and the test is exact.
#' @param n_steps Number of integration steps when `dh = NULL`. Default: 100.
#' @param tail `2` for a two-sided statistic (default), `1` for positive only,
#'   `-1` for negative only.
#'
#' @details
#' The defaults `E = 1, H = 2` are the convention for surface (2-dimensional)
#' data, as opposed to `E = 0.5, H = 2` for 3-dimensional volumes.
#'
#' The default `dh` scales with the map, so TFCE values from different maps
#' are integrated over different grids. This is valid for permutation
#' inference (the same rule is applied to every map), and the error it adds
#' to each map's integral is small with 100 steps.
#'
#' The `dh` factor is included in the sum, making the result an actual
#' approximation of the integral above, so TFCE values are comparable across
#' runs. Omitting it (as some implementations do) only rescales the map, which
#' is harmless for ranking vertices within one analysis but makes the numbers
#' meaningless on their own.
#'
#' With `tail = 2`, positive and negative excursions are enhanced separately and
#' the signed results added, so the output keeps the sign of the input and a
#' two-sided null uses `max|TFCE|`.
#'
#' Non-finite statistics are treated as "not in any cluster".
#'
#' @returns A numeric vector of length `n_verts`.
#'
#' @seealso [vw_clusters()], [tfce_control()], [vw_tfce_threshold()].
#'
#' @references
#' Smith, S.M. and Nichols, T.E. (2009). Threshold-free cluster enhancement:
#' addressing problems of smoothing, threshold dependence and localisation in
#' cluster inference. *NeuroImage*, 44(1), 83-98.
#'
#' @examplesIf requireNamespace("igraph", quietly = TRUE)
#' edges <- get_mesh_edges("fsaverage3", "lh", verbose = FALSE)
#' set.seed(1)
#' tmap <- rnorm(642)
#' tfce <- vw_tfce(tmap, edges)
#' range(tfce)
#'
#' @author Serena Defina, 2026.
#' @export
vw_tfce <- function(
  stat,
  edges,
  n_verts = length(stat),
  E = 1,
  H = 2,
  dh = NULL,
  n_steps = 100,
  tail = 2
) {
  if (is.null(dh)) {
    max_abs <- suppressWarnings(max(abs(stat[is.finite(stat)])))
    if (!is.finite(max_abs) || max_abs <= 0) {
      # Nothing above zero: no cluster at any threshold
      return(numeric(n_verts))
    }
    dh <- max_abs / n_steps
  } else if (length(dh) != 1L || !is.finite(dh) || dh <= 0) {
    vw_error(c(
      "x" = "{.arg dh} must be {.code NULL} or a single positive number.",
      "i" = "With {.code NULL}, the step is {.code max(abs(stat)) / n_steps}."
    ))
  }

  signs <- switch(
    as.character(tail),
    "2" = c(1, -1),
    "1" = 1,
    "-1" = -1,
    vw_error("{.arg tail} must be {.val 2}, {.val 1} or {.val -1}.")
  )

  out <- numeric(n_verts)

  stat[!is.finite(stat)] <- 0

  for (sgn in signs) {
    x <- stat * sgn

    max_score <- max(x)
    if (!is.finite(max_score) || max_score < dh) {
      next
    }

    # Thresholds dh, 2*dh, ... up to the largest one that fits under the peak.
    # NOTE: computed by multiplication rather than by accumulating `h + dh`.
    # Repeated addition drifts, so the *number* of steps could come out one
    # larger or smaller purely from round-off, changing the TFCE value by a
    # whole step. The small relative tolerance does the same job at the top of
    # the range, where `max_score / dh` is an exact integer in theory (that is
    # how the default `dh` is picked) but not always in floating point.
    n_h <- floor(max_score / dh + sqrt(.Machine$double.eps))

    if (n_h < 1L) {
      next
    }

    # As the threshold rises the surviving set can only shrink, so each step
    # re-uses the edges that survived the previous one
    surviving <- edges

    for (step in seq_len(n_h)) {
      h <- step * dh

      above <- x >= h

      if (!any(above)) {
        break
      }

      cl <- vw_clusters(above, surviving, n_verts = n_verts)

      surviving <- cl$edges

      inside <- cl$label > 0L

      if (any(inside)) {
        out[inside] <- out[inside] +
          sgn * (cl$size[cl$label[inside]]^E) * (h^H) * dh
      }
    }
  }

  out
}


#' @title Family-wise error p-values from a permutation null
#'
#' @description
#' Compares an observed map against the distribution of the maximum statistic
#' across permutations, giving a family-wise error corrected p-value per vertex.
#'
#' @param observed Numeric vector of observed statistics, one per vertex.
#' @param null_max Numeric vector of length `nperm`: the maximum (absolute)
#'   statistic in each permuted map.
#'
#' @details
#' Uses the \eqn{(1 + r) / (1 + n)} convention: a vertex more extreme than every
#' permutation gets \eqn{1 / (nperm + 1)}, never exactly 0. Dividing the plain
#' count by `nperm` instead would report p = 0, claiming more confidence than
#' `nperm` permutations can support.
#'
#' @returns A numeric vector of p-values, one per vertex.
#'
#' @references
#' Phipson, B. and Smyth, G.K. (2010). Permutation p-values should never be
#' zero. *Statistical Applications in Genetics and Molecular Biology*, 9(1).
#'
#' @author Serena Defina, 2026.
#'
#'
#' @noRd
compute_perm_pvalue <- function(observed, null_max) {
  nperm <- length(null_max)

  obs <- abs(observed)
  obs[!is.finite(obs)] <- 0

  # Number of permutations reaching at least the observed value, per vertex.
  # `findInterval` on the sorted null turns this into one O(n log m) pass
  # instead of a loop over vertices.
  null_sorted <- sort(null_max)
  n_below <- findInterval(obs, null_sorted, left.open = TRUE)

  (1 + (nperm - n_below)) / (1 + nperm)
}


#' @title Summarize the clusters found by a permutation correction
#'
#' @param label Integer cluster numbers, one per vertex (0 = none).
#' @param coef Coefficient map, one value per vertex.
#' @param t_map Test statistic map (coef / se), one value per vertex.
#' @param p_map Corrected (TFCE) p-value map, one value per vertex.
#' @param maxt_p Max-statistic corrected p-value map, one value per vertex.
#' @param p The family-wise error threshold the clusters were formed at, also
#'   used to count the vertices with `maxt_p <= p`.
#' @param nperm Number of permutations (sets the smallest reportable p-value),
#'   or `NA` when unknown.
#' @param name Term name, for the printed line.
#' @param verbose Logical.
#'
#' @returns A `list` with the cluster count `n_clusters` and, when there are
#'   clusters, a per-cluster `cluster_summary` `data.frame` with columns
#'   `cluster_id`, `cluster_size` (vertices), `cluster_p` (smallest TFCE p in
#'   the cluster), `peak_id` (the vertex with the largest |t|, as
#'   `mri_surfcluster` defines the peak, numbered from 0 as in FreeSurfer),
#'   `n_maxt_sig` (vertices with
#'   `maxt_p <= p`, i.e. significant on their own) and `min_coef`,
#'   `median_coef`, `max_coef`.
#'
#' @noRd
report_perm_clusters <- function(
  label,
  coef,
  t_map,
  p_map,
  maxt_p,
  p,
  nperm,
  name = '',
  verbose = TRUE
) {
  n_clusters <- max(label, na.rm = TRUE)

  out <- list(n_clusters = as.integer(n_clusters))

  if (n_clusters > 0L) {
    rows <- lapply(seq_len(n_clusters), function(cl) {
      idx <- which(label == cl)
      betas <- coef[idx]
      # The peak is the vertex with the largest |t|, as in `mri_surfcluster`.
      # Not the smallest TFCE p: that is often tied at 1 / (nperm + 1) across
      # many vertices, which would make the choice arbitrary
      peak <- idx[which.max(abs(t_map[idx]))]
      data.frame(
        cluster_id = cl,
        cluster_size = length(idx),
        cluster_p = signif(min(p_map[idx], na.rm = TRUE), 3),
        # 0-based, as FreeSurfer numbers vertices (and as the `peak_id` of
        # the mcz / rft clusters, which comes from `mri_surfcluster`)
        peak_id = peak - 1L,
        n_maxt_sig = sum(maxt_p[idx] <= p, na.rm = TRUE),
        min_coef = min(betas, na.rm = TRUE),
        median_coef = stats::median(betas, na.rm = TRUE),
        max_coef = max(betas, na.rm = TRUE)
      )
    })

    out[['cluster_summary']] <- do.call(rbind, rows)
  }

  if (verbose) {
    if (n_clusters > 0L) {
      n_sig <- sum(label > 0L)
      vw_message(
        "* {.strong {name}}: {.val {n_clusters}} cluster{?s},
                 {.val {n_sig}} vertices",
        verbose = TRUE
      )
    } else {
      # Report how close it came, and whether `nperm` was the binding limit
      smallest <- signif(min(p_map, na.rm = TRUE), 3)
      if (is.na(nperm)) {
        vw_message(
          "* {.strong {name}}: no significant clusters
                   (smallest p = {.val {smallest}})",
          verbose = TRUE
        )
      } else {
        limit <- signif(1 / (nperm + 1), 3)
        vw_message(
          "* {.strong {name}}: no significant clusters
                   (smallest p = {.val {smallest}}, resolution limit
                   {.val {limit}})",
          verbose = TRUE
        )
      }
    }
  }

  out
}


#' @title Re-threshold a TFCE result at a different p-value
#'
#' @description
#' Rebuilds the TFCE cluster map at a new family-wise error threshold from the
#' corrected p-value map of the original run (`.tfce.p.mgh`). No models are
#' refitted and no permutations are redrawn, so this is immediate.
#'
#' @param res_dir Directory holding the results, i.e. the `outp_dir` of the
#'   original analysis.
#' @param hemi Hemisphere: `"lh"` or `"rh"`.
#' @param measure Brain surface measure, e.g. `"thickness"`.
#' @param term Name of the corrected model term.
#' @param p New family-wise error threshold. Default: 0.025 (0.05 across two
#'   hemispheres, see [tfce_control()]).
#' @param fs_template,FS_HOME Needed to load the mesh adjacency, see
#'   [get_mesh_edges()].
#' @param write Logical. Whether to overwrite the `.tfce.sig.ocn.mgh` cluster
#'   map on disk. Default: `TRUE`.
#' @param verbose Logical. Default: `TRUE`.
#'
#' @details
#' Only the cluster map depends on `p`: the TFCE statistic and its corrected
#' p-value per vertex are properties of the permutation null, not of the
#' threshold. So re-thresholding is just "which vertices have
#' `tfce.p <= p`, and how do they group into clusters". The cluster summary is
#' built as in the model summary (peak at the largest |t|, and the number of
#' vertices with `maxt.p <= p`), from the `.coef.mgh`, `.se.mgh` and
#' `.maxt.p.mgh` maps. The saved permutation null (`.tfce.perm.rds`, written
#' with `save_optional_cluster_info = TRUE`) is not needed.
#'
#' @returns Invisibly, a `list` with the new cluster `label` vector and a
#'   per-cluster summary.
#'
#' @examplesIf FALSE
#' # After a run with mtc = "tfce" and tfce_control(terms = "age")
#' vw_tfce_threshold(res_dir = "path/to/results", hemi = "lh",
#'                   measure = "thickness", term = "age", p = 0.01)
#'
#' @seealso [tfce_control()], [vw_tfce()].
#'
#' @author Serena Defina, 2026.
#'
#' @export
#'
vw_tfce_threshold <- function(
  res_dir,
  hemi,
  measure,
  term,
  p = 0.025,
  fs_template = "fsaverage",
  FS_HOME = Sys.getenv("FREESURFER_HOME"),
  write = TRUE,
  verbose = TRUE
) {
  check_numeric_param(p, lower = 0, upper = 1)

  result_path <- file.path(res_dir, paste(hemi, measure, sep = "."))

  # Which stack does this term live in?
  stack_path <- paste(result_path, find_stack(res_dir, term), sep = ".")

  p_file <- paste0(stack_path, ".tfce.p.mgh")

  if (!file.exists(p_file)) {
    vw_error(c(
      "x" = "Cannot find the TFCE p-value map {.file {p_file}}.",
      ">" = "Re-run with {.code mtc = \"tfce\"} and
             {.code tfce_control(terms = \"{term}\")}."
    ))
  }

  p_tfce <- load_mgh(p_file)

  n_verts <- length(p_tfce)

  # Maps the cluster summary needs; missing ones are reported as NA
  load_or_na <- function(suffix) {
    file <- paste0(stack_path, suffix)
    if (file.exists(file)) load_mgh(file) else rep(NA_real_, n_verts)
  }
  coef <- load_or_na(".coef.mgh")
  t_map <- coef / load_or_na(".se.mgh")
  maxt_p <- load_or_na(".maxt.p.mgh")

  # The number of permutations only sets the resolution limit in the message
  nperm <- NA_real_
  yml_file <- paste0(result_path, ".model.summary.yml")
  if (file.exists(yml_file)) {
    nperm <- yaml::read_yaml(yml_file)$cluster_correction$tfce$nperm %||%
      NA_real_
  }

  edges <- get_mesh_edges(
    fs_template = fs_template,
    hemi = hemi,
    FS_HOME = FS_HOME,
    verbose = verbose
  )

  # Vertices outside the analysis mask have p = 1, so never pass a threshold
  # below 1
  sig <- p_tfce <= p & p_tfce < 1

  clust <- vw_clusters(sig, edges, n_verts = n_verts)

  label <- integer(n_verts)
  if (length(clust$size)) {
    rank_by_size <- order(order(clust$size, decreasing = TRUE))
    inside <- clust$label > 0L
    label[inside] <- rank_by_size[clust$label[inside]]
  }

  summary <- report_perm_clusters(
    label = label,
    coef = coef,
    t_map = t_map,
    p_map = p_tfce,
    maxt_p = maxt_p,
    p = p,
    nperm = nperm,
    name = term,
    verbose = verbose
  )

  if (write) {
    ocn_file <- paste0(stack_path, ".tfce.sig.ocn.mgh")
    write_mgh(as_mgh(label), ocn_file)
    vw_message(
      "Cluster map written to {.file {basename(ocn_file)}}",
      type = 'note',
      verbose = verbose
    )
  }

  invisible(c(list(label = label, p = p), summary))
}
