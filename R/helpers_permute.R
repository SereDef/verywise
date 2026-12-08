# =============================================================================
# Permutation machinery for the closed-form pipelines: the single-level linear
# model (brain as outcome or as predictor) and the fast LMM.
#
# A permutation test needs the whole statistic map refitted hundreds of times.
# Done naively that is `nperm` x `n_vertices` model fits, which is hopeless at
# 163,842 vertices. For a single-level model it collapses into a handful of
# matrix products: see `compute_perm_tmaps()` for the derivation.
#
# The nuisance-adjustment strategy is Freedman-Lane, as used by FSL's
# `randomise`: fit the model *without* the tested term, permute its residuals,
# add the fitted values back, and refit the full model.
#
# Internal:
#   make_perm_matrix()
#   make_perm_blocks()
#   make_perm_fun()
#   make_perm_fun.default()
#   make_perm_fun.vw_lm_outcome()
#   make_perm_fun.vw_lm_predictor()
#   make_perm_fun.vw_fastlmm_template()
#   fit_reduced_lm()
#   compute_perm_tmaps()
#   drop_fastlmm_column()
#   compute_perm_tmaps_fastlmm()
# =============================================================================


#' @title Permutation index matrix
#'
#' @description
#' Draws `nperm` independent permutations of `n_obs` observations, and their
#' inverses (which is what [compute_perm_tmaps()] actually indexes with).
#'
#' @param n_obs Number of observations.
#' @param nperm Number of permutations.
#'
#' @details
#' Uses the session RNG, which the `run_*` functions have already seeded
#' reproducibly via `prepare_session()`.
#'
#' @returns A `list` with the `nperm` x `n_obs` integer matrices `perm` (each
#'   row a permutation) and `inv` (each row its inverse).
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
make_perm_matrix <- function(n_obs, nperm) {

  perm <- matrix(NA_integer_, nrow = nperm, ncol = n_obs)

  for (i in seq_len(nperm)) perm[i, ] <- sample.int(n_obs)

  # The algebra below needs the *inverse* permutation: permuting the residual
  # rows by `perm` is the same as re-indexing the (fixed) design vectors by
  # `order(perm)`.
  inv <- matrix(NA_integer_, nrow = nperm, ncol = n_obs)

  for (i in seq_len(nperm)) inv[i, ] <- order(perm[i, ])

  list(perm = perm, inv = inv)
}


# ── Restricted permutation (exchangeability blocks) ───────────────────────────
#
# Unrestricted permutation assumes every observation is exchangeable under the
# null, which repeated measures break: two scans of the same participant are
# correlated, so swapping them with scans of a different participant changes the
# covariance structure and inflates the error rate.
#
# Restricted permutation fixes this by only shuffling within, or between,
# exchangeability blocks (Winkler et al., 2014). For a single random intercept
# the marginal covariance is compound-symmetric within each group, which makes
# two moves valid:
#
#   * within  - reorder observations inside a group. The group's own mean is
#               untouched, so the between-group structure is preserved.
#   * between - swap whole groups. Only legitimate between groups of the *same
#               size*, since differently sized blocks are not exchangeable.
#
# Both can be combined, which is the default.


#' @title Draw restricted permutations respecting exchangeability blocks
#'
#' @description
#' Generates permutations that preserve the dependence induced by a grouping
#' factor (e.g. repeated measures of the same participant).
#'
#' @param group Integer vector of group indices, one per observation, with
#'   values in `1:n_groups`.
#' @param nperm Number of permutations to draw.
#' @param type Permutation scheme:
#'   \itemize{
#'     \item `"within_between"` (default) - shuffle observations within each
#'       group, then swap whole groups of equal size.
#'     \item `"within"` - only shuffle within groups.
#'     \item `"between"` - only swap whole groups of equal size, keeping the
#'       order inside each group.
#'     \item `"free"` - unrestricted. Only valid when there is no clustering to
#'       respect, and provided mainly for comparison.
#'   }
#'
#' @details
#' Groups are addressed by the contiguous integer index that
#' [precompile_fastlmm()] builds, never by label or by position in a
#' `table()`. That matters: identifiers in this package are arbitrary strings
#' (`folder_id`, participant IDs), and indexing by table position silently
#' mismatches groups unless the labels happen to be `1:K` in order.
#'
#' Groups whose size is unique cannot be swapped with anything, so under
#' `"between"` they stay in place; under `"within_between"` their own
#' observations are still shuffled.
#'
#' @returns A `list` with the `nperm` x `n_obs` integer matrices `perm` (each
#'   row a permutation of `1:n_obs`) and `inv` (each row its inverse).
#'
#' @references
#' Winkler, A.M., Ridgway, G.R., Webster, M.A., Smith, S.M. and Nichols, T.E.
#' (2014). Permutation inference for the general linear model. *NeuroImage*,
#' 92, 381-397.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
make_perm_blocks <- function(group, nperm,
                           type = c("within_between", "within", "between", "free")) {

  type <- match.arg(type)

  n <- length(group)

  if (type == "free") return(make_perm_matrix(n, nperm))

  # Row positions of each group, and how many observations it has
  pos <- split(seq_len(n), group)
  sizes <- lengths(pos)

  # Which groups may be swapped with which: only equal-size ones
  swap_sets <- split(seq_along(sizes), sizes)
  swap_sets <- swap_sets[lengths(swap_sets) > 1L]

  shuffle_within <- type %in% c("within", "within_between")
  shuffle_between <- type %in% c("between", "within_between")

  if (shuffle_between && !length(swap_sets)) {
    vw_message(c(
      "!" = "No two groups have the same number of observations, so whole
             groups cannot be exchanged.",
      "i" = "Only within-group shuffling will be applied."), verbose = TRUE)
  }

  perm <- matrix(NA_integer_, nrow = nperm, ncol = n)

  for (i in seq_len(nperm)) {

    # Each group draws its observations from a donor group of the same size
    donor <- seq_along(sizes)

    if (shuffle_between) {
      for (set in swap_sets) donor[set] <- sample(set)
    }

    p <- integer(n)

    for (k in seq_along(pos)) {
      src <- pos[[donor[k]]]
      if (shuffle_within && length(src) > 1L) src <- sample(src)
      p[pos[[k]]] <- src
    }

    perm[i, ] <- p
  }

  inv <- matrix(NA_integer_, nrow = nperm, ncol = n)
  for (i in seq_len(nperm)) inv[i, ] <- order(perm[i, ])

  list(perm = perm, inv = inv)
}


# ── Per-permutation t-maps, by model type ─────────────────────────────────────

#' @title Build the function that produces permuted t-maps for a chunk
#'
#' @description
#' Returns a closure `function(Y, chunk)` giving the t-statistic of the tested
#' term under every permutation, for one chunk of vertices. This is the only
#' part of the TFCE machinery that depends on the model, so
#' [correct_tfce()] takes it as an argument rather than branching on the
#' model type itself (the same pattern as `fit_fun` in [fit_chunk_lmer()]).
#'
#' @param template A `vw_lm_template` or `vw_fastlmm_template`.
#' @param k Integer index of the design-matrix column being tested.
#' @param perm The output of [make_perm_matrix()] or [make_perm_blocks()].
#' @param mfit The model fit statistics container, used by the mixed model to
#'   read the unpermuted variance ratio of each vertex.
#' @param ... Passed to the methods.
#'
#' @returns A function of `(Y, chunk)` returning an `nperm` x `ncol(Y)` matrix
#'   of t-statistics.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
make_perm_fun <- function(template, k, perm, mfit = NULL, ...) {
  UseMethod("make_perm_fun")
}


#' @export
#' @keywords internal
make_perm_fun.default <- function(template, k, perm, mfit = NULL, ...) {
  vw_error("Permutation testing is not implemented for
           {.cls {class(template)[1]}} models.")
}


#' @export
#' @keywords internal
make_perm_fun.vw_lm_outcome <- function(template, k, perm, mfit = NULL, ...) {

  prep <- fit_reduced_lm(template, k = k, perm_inv = perm$inv)
  m <- template$m

  function(Y, chunk) compute_perm_tmaps(Y, prep, m = m)
}


#' @export
#' @keywords internal
make_perm_fun.vw_lm_predictor <- function(template, k, perm, mfit = NULL, ...) {

  # Freedman-Lane with the brain as exposure. When the tested column is the
  # *only* brain-dependent one, the reduced ("nuisance only") model is y ~ Z:
  # the same at every vertex. So each permutation is a single shuffled outcome
  # shared by all vertices (which preserves their spatial dependence), and
  # the whole permuted map is one matrix product per chunk:
  #
  #   y*  = Z g + P ytil                       (permuted reduced residuals)
  #   b*  = xt'W y* / S = xt'W u / S,          u = M_Z P ytil
  #   rss = u'W u - (xt'W u)^2 / S
  #
  # where xt is the brain data residualised on Z and S = xt'W xt. The u's do
  # not depend on the brain, so they are computed once here.
  if (!(k %in% template$brain_cols) || template$q != 1L) {
    vw_error(c(
      "x" = "With the brain as exposure, TFCE can only test the brain term,
             in a model without brain interactions.",
      "i" = "Tested: {.val {template$terms[k]}}; brain terms:
             {.val {template$terms[template$brain_cols]}}."))
  }

  m <- template$m
  df <- template$df

  prep <- lapply(seq_len(m), function(i) {

    Z <- template$Z[[i]]
    H <- template$H[[i]]
    w <- template$w[[i]]
    wv <- if (is.null(w)) 1 else w

    # One permuted residual vector per column (n x nperm)
    U <- apply(perm$perm, 1L, function(p) template$ytil[[i]][p])
    U <- U - Z %*% (H %*% U)

    list(Z = Z, H = H, D = template$D[[i]][, 1L], wv = wv,
         U = U, uu = colSums(wv * U * U))
  })

  function(Y, chunk) {

    qhat <- se <- vector("list", m)

    for (i in seq_len(m)) {

      pi_ <- prep[[i]]

      B <- Y * pi_$D
      Bt <- B - pi_$Z %*% (pi_$H %*% B)
      WBt <- pi_$wv * Bt
      S <- colSums(WBt * Bt)
      S[!(S > 1e-8 * colSums(pi_$wv * B * B))] <- NA_real_

      C <- crossprod(pi_$U, WBt)                       # nperm x n_vert
      S_rep <- rep(S, each = nrow(C))

      rss <- pi_$uu - C * C / S_rep
      rss[!(is.finite(rss) & rss > 0)] <- NA_real_

      qhat[[i]] <- C / S_rep
      se[[i]] <- sqrt(rss / df / S_rep)
    }

    tmap <- pool_chunk(qhat = qhat, se = se, m = m, df_com = df,
                         pvalue_method = "t")$t
    tmap[!is.finite(tmap)] <- 0
    tmap
  }
}


#' @export
#' @keywords internal
make_perm_fun.vw_fastlmm_template <- function(template, k, perm, mfit = NULL,
                                            icc_resolution = 0.01, ...) {

  if (is.null(mfit)) {
    vw_error("The mixed model needs {.arg mfit} to read each vertex's
             variance ratio.")
  }

  # Reduced ("nuisance only") design: the tested column dropped, the random
  # intercept kept
  reduced <- drop_fastlmm_column(template, k)

  function(Y, chunk) {
    compute_perm_tmaps_fastlmm(Y = Y,
                        lambda = mfit[1, chunk],
                        template = template,
                        reduced = reduced,
                        k = k,
                        perm = perm$perm,
                        icc_resolution = icc_resolution)
  }
}


#' @title Pre-compute everything a Freedman-Lane permutation run needs
#'
#' @description
#' Prepares the reduced ("nuisance only") model for testing one term, plus the
#' permutation-indexed design vectors that [compute_perm_tmaps()] multiplies the
#' brain data by.
#'
#' Nothing here depends on the brain data, so this is computed once per tested
#' term rather than once per chunk of vertices.
#'
#' @param template A `vw_lm_outcome` template, see [precompile_lm()].
#' @param k Integer index of the design-matrix **column** being tested.
#' @param perm_inv The `inv` matrix from [make_perm_matrix()].
#'
#' @details
#' The tested term is identified by its column in the design matrix, not by a
#' formula term. These are not interchangeable: a factor with three levels
#' contributes two design columns, neither of which is a formula term on its
#' own, so the reduced model is built by dropping a *column* of \eqn{X}.
#'
#' \strong{On weights.} The weights are folded into the fixed design vectors
#' (`hk`, `Q`, `w` itself) *before* they are re-indexed by the inverse
#' permutation. This is not interchangeable with whitening the residuals and
#' then permuting them: \eqn{\sqrt{w}} belongs to an observation *row*, while a
#' permutation moves residuals between rows, so
#' \eqn{D_{\sqrt w} P R_0 \neq P D_{\sqrt w} R_0}. Getting this the wrong way
#' round leaves unweighted runs correct and weighted runs quietly wrong.
#'
#' @returns A `list` with one element per imputed dataset, each holding the
#'   reduced design `Xr` and projection `Hr`, the permutation-indexed matrices
#'   `G` (for the coefficient) and `Gw` (for the residual norm), the
#'   weight-scaled orthonormal basis `Qsw`, and the scalars needed to turn those
#'   into a t-statistic.
#'
#' @seealso [compute_perm_tmaps()], [precompile_lm()].
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
fit_reduced_lm <- function(template, k, perm_inv) {

  p <- template$n_terms

  if (k < 1L || k > p) {
    vw_error("Tested column {.val {k}} is outside the design matrix
             ({.val {p}} columns).")
  }

  lapply(seq_len(template$m), function(i) {

    X <- template$X[[i]]
    w <- template$w[[i]]
    n <- template$n_obs

    # Unweighted models are just w = 1 throughout
    wi <- if (is.null(w)) rep.int(1, n) else w
    sw <- sqrt(wi)

    # ---- Reduced ("nuisance only") model: drop the tested column ------------
    Xr <- X[, -k, drop = FALSE]

    Hr <- if (ncol(Xr) == 0L) {
      # Testing the only column: the reduced model is empty, so the nuisance
      # fitted values are 0 and the residuals are the data itself
      NULL
    } else {
      XrtXi <- chol2inv(chol(crossprod(Xr * sw)))
      tcrossprod(XrtXi, Xr) * rep(wi, each = ncol(Xr))
    }

    # ---- Permutation-indexed design vectors --------------------------------
    # Row k of the full projection H. Note H %*% X = I, so this row annihilates
    # every *other* column of X, which is why the nuisance fitted values drop
    # out of the permuted coefficient entirely (see `compute_perm_tmaps()`).
    hk <- template$H[[i]][k, ]

    # Orthonormal basis of the column space of the whitened design, scaled by
    # sqrt(w) *before* permutation (see Details)
    Q <- qr.Q(qr(X * sw))

    list(Xr = Xr,
         Hr = Hr,
         G  = matrix(hk[perm_inv], nrow = nrow(perm_inv)),   # nperm x n
         Gw = matrix(wi[perm_inv], nrow = nrow(perm_inv)),   # nperm x n
         Qsw = Q * sw,                                       # n x p
         inv = perm_inv,
         dXtX_k = template$XtX_inv[[i]][k, k],
         df = template$df,
         p = p,
         n = n)
  })
}


#' @title Permuted t-statistic maps for a chunk of vertices
#'
#' @description
#' Returns the t-statistic of the tested term under every permutation, for a
#' whole chunk of vertices at once, without ever refitting a model.
#'
#' @param Y Numeric matrix of brain data: one **row per observation** (already
#'   restricted and ordered to `template$keep`) and one **column per vertex**.
#' @param prep The output of [fit_reduced_lm()].
#' @param m Number of (imputed) datasets.
#' @param perm_block Number of permutations handled per matrix product. Trades
#'   memory for speed, see Details. Default: 250.
#'
#' @details
#' \strong{Why this is fast.} Freedman-Lane builds the permuted data as
#' \eqn{Y^*_\pi = F_0 + P_\pi R_0}, where \eqn{F_0} and \eqn{R_0} are the fitted
#' values and residuals of the reduced model. Refitting the full model then
#' gives, for the tested column \eqn{k},
#'
#' \deqn{\hat\beta_{k,\pi} = h_k^\top (F_0 + P_\pi R_0) = h_k^\top P_\pi R_0}
#'
#' because \eqn{H X = I} makes \eqn{h_k} orthogonal to every column of the
#' reduced design, so \eqn{h_k^\top F_0 = 0}. Re-indexing \eqn{h_k} by the
#' inverse permutation turns *all* permuted coefficients into a single matrix
#' product. The residual sums of squares follow the same way, using
#' \eqn{\lVert (I - QQ^\top) v \rVert^2 = \lVert v \rVert^2 - \lVert Q^\top v
#' \rVert^2}.
#'
#' So each chunk of vertices costs a couple of matrix products rather than
#' `nperm` model fits, and the brain data is read once.
#'
#' \strong{`perm_block`.} The residual-norm term needs an
#' `nperm * p` x `n_obs` matrix, which can get large. Permutations are therefore
#' processed in blocks, bounding that at `perm_block * p` x `n_obs` while
#' keeping the products big enough for BLAS to be worth it.
#'
#' Results are pooled across imputed datasets with Rubin's rules, exactly as the
#' unpermuted fit is (see [pool_chunk()]).
#'
#' @returns A numeric matrix of t-statistics with one row per permutation and
#'   one column per vertex in the chunk.
#'
#' @seealso [fit_reduced_lm()], [correct_tfce()].
#'
#' @references
#' Freedman, D. and Lane, D. (1983). A nonstochastic interpretation of reported
#' significance levels. *Journal of Business and Economic Statistics*, 1, 292-298.
#'
#' Winkler, A.M., Ridgway, G.R., Webster, M.A., Smith, S.M. and Nichols, T.E.
#' (2014). Permutation inference for the general linear model. *NeuroImage*,
#' 92, 381-397.
#'
#' @author Serena Defina, 2026.
#'
#' @keywords internal
#'
compute_perm_tmaps <- function(Y, prep, m = length(prep), perm_block = 250L) {

  nperm <- nrow(prep[[1]]$G)
  n_vert <- ncol(Y)

  qhat <- vector("list", m)
  se <- vector("list", m)

  for (i in seq_len(m)) {

    pi_ <- prep[[i]]
    p <- pi_$p

    # ---- Reduced model fitted values and residuals -------------------------
    R0 <- if (is.null(pi_$Hr)) {
      Y
    } else {
      Y - pi_$Xr %*% (pi_$Hr %*% Y)
    }

    # ---- Permuted coefficient of the tested term: one matrix product -------
    b_k <- pi_$G %*% R0                       # nperm x n_vert

    # ---- Permuted residual sums of squares ---------------------------------
    # ||D_sqrt(w) P R0||^2, permutation-invariant only when unweighted, so the
    # weights are re-indexed along with everything else
    rss <- pi_$Gw %*% (R0 * R0)               # nperm x n_vert

    # ... minus the part explained by the full design
    for (start in seq.int(1L, nperm, by = perm_block)) {

      idx <- seq.int(start, min(start + perm_block - 1L, nperm))

      # Stack t(Qsw[inv, ]) for each permutation in this block
      Gq <- do.call(rbind, lapply(idx, function(pp) {
        t(pi_$Qsw[pi_$inv[pp, ], , drop = FALSE])
      }))                                     # (length(idx) * p) x n

      QtR <- Gq %*% R0                        # (length(idx) * p) x n_vert

      for (j in seq_along(idx)) {
        rows <- ((j - 1L) * p + 1L):(j * p)
        rss[idx[j], ] <- rss[idx[j], ] - colSums(QtR[rows, , drop = FALSE]^2)
      }
    }

    # Numerical safety: a tiny negative value here is round-off on a
    # near-perfect fit
    rss[rss <= 0] <- NA_real_

    qhat[[i]] <- b_k
    se[[i]] <- sqrt(pi_$dXtX_k * rss / pi_$df)
  }

  # Pool over imputed datasets with Rubin's rules, as the unpermuted fit does
  pooled <- pool_chunk(qhat = qhat, se = se, m = m, df_com = prep[[1]]$df,
                         pvalue_method = "t")

  tmap <- pooled$t
  tmap[!is.finite(tmap)] <- 0

  tmap
}


#' @title Drop one design column from a fast LMM template
#'
#' @param template A `vw_fastlmm_template`.
#' @param k Integer column index to drop.
#'
#' @returns A `list` with, per imputed dataset, the reduced design `X`, its
#'   group sums `G` and cross-product `XtX`.
#'
#' @keywords internal
#' @noRd
drop_fastlmm_column <- function(template, k) {

  lapply(template$fits, function(fit) {
    Xr <- fit$X[, -k, drop = FALSE]
    list(X = Xr,
         G = fit$G[-k, , drop = FALSE],
         XtX = crossprod(Xr))
  })
}


#' @title Permuted t-maps for the closed-form mixed model
#'
#' @description
#' Freedman-Lane for a single random intercept: fit the model without the tested
#' term, permute its **marginal** residuals within and between exchangeability
#' blocks, add the fitted values back, and refit.
#'
#' @param Y Numeric matrix of brain data (observations x vertices).
#' @param lambda Numeric vector: the unpermuted variance ratio of each vertex.
#' @param template The full `vw_fastlmm_template`.
#' @param reduced The reduced design, see `drop_fastlmm_column()`.
#' @param k Integer index of the tested design column.
#' @param perm The `nperm` x `n_obs` permutation matrix.
#' @param icc_resolution Numeric. Vertices whose intraclass correlation agrees
#'   to this resolution share their variance structure, see Details.
#'
#' @details
#' \strong{The variance ratio is held fixed} at its unpermuted, per-vertex
#' estimate rather than re-estimated inside every permutation. The null
#' hypothesis concerns the fixed effect, not the variance components, so the
#' covariance structure is a nuisance parameter: estimating it once from the
#' data and conditioning on it is both standard in permutation testing and what
#' makes this affordable. Re-profiling \eqn{\lambda} for every permutation would
#' multiply the cost by the size of the search.
#'
#' \strong{Vertices are grouped by their intraclass correlation}, rounded to
#' `icc_resolution`, so that the (vertex-independent) Cholesky factor and group
#' weights are formed once per group instead of once per vertex. Without this
#' the refined \eqn{\lambda} is effectively continuous and every vertex would
#' need its own linear algebra. SurfStat and BrainStat use the same device,
#' grouping at a resolution of 0.1 standard errors of the variance ratio.
#'
#' Residuals are **marginal** (\eqn{y - X_r\hat\beta_r}), i.e. they retain the
#' random-intercept contribution, which is what the block permutation schemes
#' are designed to shuffle.
#'
#' @returns An `nperm` x `ncol(Y)` matrix of t-statistics.
#'
#' @keywords internal
#' @noRd
compute_perm_tmaps_fastlmm <- function(Y, lambda, template, reduced, k, perm,
                                icc_resolution = 0.01) {

  nperm <- nrow(perm)
  n_vert <- ncol(Y)
  n <- template$n_obs
  p <- template$n_terms
  K <- template$n_groups
  df <- template$df
  group <- template$group
  m <- template$m

  qhat <- vector("list", m)
  se_l <- vector("list", m)

  # Group vertices whose variance structure is indistinguishable at this
  # resolution, using the ICC (bounded in [0, 1]) rather than lambda itself
  icc <- lambda / (1 + lambda)
  icc[!is.finite(icc)] <- NA_real_
  bin <- round(icc / icc_resolution)

  for (i in seq_len(m)) {

    fit <- template$fits[[i]]
    red <- reduced[[i]]

    b_k <- matrix(NA_real_, nperm, n_vert)
    se_k <- matrix(NA_real_, nperm, n_vert)

    for (b in sort(unique(stats::na.omit(bin)))) {

      sel <- which(!is.na(bin) & bin == b)
      if (!length(sel)) next

      # One representative variance ratio for the whole group
      lam <- mean(lambda[sel], na.rm = TRUE)
      if (!is.finite(lam)) next

      lp_full <- compute_lambda_profile(lam, XtX = fit$XtX, G = fit$G,
                                         n_per_group = template$n_per_group,
                                         ridge = template$ridge,
                                         chol_tol = template$chol_tol)
      lp_red <- compute_lambda_profile(lam, XtX = red$XtX, G = red$G,
                                        n_per_group = template$n_per_group,
                                        ridge = template$ridge,
                                        chol_tol = template$chol_tol)

      if (is.null(lp_full) || is.null(lp_red)) next

      Ys <- Y[, sel, drop = FALSE]

      # ---- Reduced model: marginal fitted values and residuals -------------
      S_r <- sum_rows_by_group(Ys, group, K)
      B_r <- crossprod(red$X, Ys) - lp_red$GW %*% S_r
      beta_r <- solve_chol(lp_red$R, B_r)

      F0 <- red$X %*% beta_r
      R0 <- Ys - F0

      # ---- Refit the full model on each permuted outcome -------------------
      for (pp in seq_len(nperm)) {

        Ystar <- F0 + R0[perm[pp, ], , drop = FALSE]

        S_s <- sum_rows_by_group(Ystar, group, K)
        Bmat <- crossprod(fit$X, Ystar) - lp_full$GW %*% S_s
        beta <- solve_chol(lp_full$R, Bmat)

        Cvec <- colSums(Ystar * Ystar) - colSums(lp_full$w * S_s * S_s)
        Q <- Cvec - colSums(beta * Bmat)
        Q[Q <= 0 | !is.finite(Q)] <- NA_real_

        b_k[pp, sel] <- beta[k, ]
        se_k[pp, sel] <- sqrt(lp_full$Ainv_diag[k] * Q / df)
      }
    }

    qhat[[i]] <- b_k
    se_l[[i]] <- se_k
  }

  pooled <- pool_chunk(qhat = qhat, se = se_l, m = m, df_com = df,
                         pvalue_method = "t")

  tmap <- pooled$t
  tmap[!is.finite(tmap)] <- 0

  tmap
}
