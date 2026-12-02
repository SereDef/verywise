# =============================================================================
# verywise::run_vw_lm()  vs  QDECR::qdecr_fastlm()
#
# Checks that the two implementations agree vertex by vertex on simulated
# single-timepoint data, and benchmarks them against each other.
#
# Both fit the same (single-level) model with the same closed-form OLS strategy,
# so the estimates should agree to numerical precision. See the note on
# p-values at the bottom of this script.
#
# Run from the package root:
#   Rscript inst/benchmark_lm_vs_qdecr.R
#
# If QDECR is installed outside this project's renv library, bypass the
# autoloader so that the system library is used instead:
#   RENV_CONFIG_AUTOLOADER_ENABLED=FALSE Rscript inst/benchmark_lm_vs_qdecr.R
#
# Requirements: FreeSurfer (FREESURFER_HOME), QDECR
#   (install from https://github.com/slamballais/QDECR)
# =============================================================================

# ---- Settings ---------------------------------------------------------------

N_SUBJECTS <- 100L        # one observation each (single timepoint)
HEMI       <- "lh"
MEASURE    <- "thickness"
N_CORES    <- 1L
CHUNK_SIZE <- 1000L
MCZ_THR    <- 30          # == 0.001, QDECR accepts either spelling
CWP_THR    <- 0.025
SEED       <- 3108L
TIMES      <- 3L          # benchmark repetitions per function

FS_HOME <- Sys.getenv("FREESURFER_HOME")
if (!nzchar(FS_HOME) && dir.exists("/Applications/freesurfer/7.4.1")) {
  FS_HOME <- "/Applications/freesurfer/7.4.1"   # mac fallback
  Sys.setenv(FREESURFER_HOME = FS_HOME)
}
stopifnot(dir.exists(FS_HOME))

# QDECR shells out to `mris_fwhm` / `mri_surfcluster` without extending the
# PATH itself (verywise does that in check_freesurfer_setup), so set it up here
# rather than relying on the verywise call having run first.
if (!grepl(file.path(FS_HOME, "bin"), Sys.getenv("PATH"), fixed = TRUE)) {
  Sys.setenv(PATH = paste(Sys.getenv("PATH"), file.path(FS_HOME, "bin"), sep = ":"))
}
if (!nzchar(Sys.getenv("SUBJECTS_DIR"))) {
  Sys.setenv(SUBJECTS_DIR = file.path(FS_HOME, "subjects"))
}

# ---- Dependencies -----------------------------------------------------------

if (!requireNamespace("QDECR", quietly = TRUE)) {
  stop("QDECR not found in ", paste(.libPaths(), collapse = ", "), "\n",
       "  Install it with remotes::install_github('slamballais/QDECR'), or, if it\n",
       "  is installed outside this project's renv library, re-run with\n",
       "  RENV_CONFIG_AUTOLOADER_ENABLED=FALSE")
}
if (!requireNamespace("microbenchmark", quietly = TRUE)) {
  stop("Please install the 'microbenchmark' package.")
}

# Development version of verywise (run this from the package root)
if (requireNamespace("pkgload", quietly = TRUE) && file.exists("DESCRIPTION")) {
  suppressMessages(pkgload::load_all(".", quiet = TRUE))
} else {
  library(verywise)
}

options(bigstatsr.downcast.warning = FALSE)

# QDECR attaches itself and masks these: bind the verywise ones up front
vw_load_mgh <- verywise::load.mgh

cat("\n== Simulating data ===========================================\n")

# ---- 1. Simulate a single-timepoint dataset ---------------------------------

work_dir <- file.path(tempdir(), "vw_vs_qdecr")
unlink(work_dir, recursive = TRUE)
sim_dir <- file.path(work_dir, "sim")
dir.create(sim_dir, recursive = TRUE)

simulate_longit_dataset(
  path = sim_dir,
  # a single session == a single observation per subject
  data_structure = list(cohort1 = list(sessions = "01",
                                       n_subjects = N_SUBJECTS)),
  dropout = NULL,
  # give every cortical vertex data, not just the 3 "signal" ROIs
  simulate_other_rois = TRUE,
  hemi = HEMI,
  measure = MEASURE,
  fs_template = "fsaverage",
  fwhmc = "fwhm10",
  seed = SEED,
  verbose = FALSE)

pheno <- utils::read.csv(file.path(sim_dir, "phenotype.csv"),
                         stringsAsFactors = TRUE)

cat("* ", nrow(pheno), " observations x ", ncol(pheno), " columns\n", sep = "")

# ---- 2. A flat subject tree for QDECR --------------------------------------
# verywise takes nested, relative `folder_id` paths; QDECR needs every subject
# directory (and the fsaverage template) to sit directly inside `dir_subj`.
# Symlinks keep the two pipelines reading byte-identical input files.

qdecr_subj <- file.path(work_dir, "qdecr_subj")
dir.create(qdecr_subj, recursive = TRUE)

pheno$qdecr_id <- basename(as.character(pheno$folder_id))

invisible(file.symlink(
  normalizePath(file.path(sim_dir, as.character(pheno$folder_id))),
  file.path(qdecr_subj, pheno$qdecr_id)))

invisible(file.symlink(file.path(FS_HOME, "subjects", "fsaverage"),
                       file.path(qdecr_subj, "fsaverage")))

# ---- 3. The two calls -------------------------------------------------------

vw_formula <- stats::as.formula(paste0("vw_", MEASURE, " ~ age + sex + wisdom"))
qd_formula <- stats::as.formula(paste0("qdecr_", MEASURE, " ~ age + sex + wisdom"))

# A new output directory per call: QDECR refuses to overwrite one
# (`clobber = FALSE`), and verywise would warn about existing backing files.
# NOTE: not RNG-based -- both functions call set.seed() internally, so random
# names would repeat and collide.
fresh_dir <- function(prefix) {
  d <- tempfile(pattern = paste0(prefix, "_"), tmpdir = work_dir)
  dir.create(d, recursive = TRUE)
  d
}

# Both pipelines are chatty on stdout even when quiet (QDECR draws a progress
# bar); keep the benchmark output readable.
quietly <- function(expr) {
  out <- NULL
  invisible(utils::capture.output(
    out <- suppressWarnings(suppressMessages(expr)),
    file = nullfile()))
  out
}

run_verywise <- function(outp_dir = fresh_dir("vw_out")) {
  quietly(run_vw_lm(
    formula = vw_formula,
    pheno = pheno,
    subj_dir = sim_dir,
    outp_dir = outp_dir,
    hemi = HEMI,
    fs_template = "fsaverage",
    folder_id = "folder_id",
    mtc = "mcz",
    FS_HOME = FS_HOME,
    fwhm = 10,
    mcz_thr = MCZ_THR,
    cwp_thr = CWP_THR,
    seed = SEED,
    n_cores = N_CORES,
    chunk_size = CHUNK_SIZE,
    verbose = FALSE))
  outp_dir
}

run_qdecr <- function(dir_out = fresh_dir("qd_out")) {
  res <- quietly(QDECR::qdecr_fastlm(
    formula = qd_formula,
    data = pheno,
    id = "qdecr_id",
    hemi = HEMI,
    dir_subj = qdecr_subj,
    dir_out = dir_out,
    dir_fshome = FS_HOME,
    project = "bench",
    target = "fsaverage",
    fwhm = 10,
    mcz_thr = MCZ_THR,
    cwp_thr = CWP_THR,
    n_cores = N_CORES,
    chunk_size = CHUNK_SIZE,
    verbose = FALSE,
    save = FALSE,       # do not write the (large) .rds
    save_data = FALSE))
  res
}

# ---- 4. Do the results agree? ----------------------------------------------

cat("\n== Running both pipelines once ===============================\n")

vw_out <- run_verywise()
qd <- run_qdecr()

vw_path <- file.path(vw_out, paste(HEMI, MEASURE, sep = "."))

# Model terms, in stack order
terms <- utils::read.table(file.path(vw_out, "stack_names.txt"),
                           header = TRUE, sep = "\t",
                           stringsAsFactors = FALSE)$stack_name

stopifnot(identical(terms, unname(qd$stack$names)))

cat("* terms:", paste(terms, collapse = ", "), "\n")

# Both write FreeSurfer .mgh stacks: compare those, i.e. the actual deliverable
read_maps <- function(stack_n, term) {
  list(
    vw = list(
      coef = vw_load_mgh(paste0(vw_path, ".stack", stack_n, ".coef.mgh")),
      se   = vw_load_mgh(paste0(vw_path, ".stack", stack_n, ".se.mgh")),
      p    = vw_load_mgh(paste0(vw_path, ".stack", stack_n, ".p.mgh"))
    ),
    qd = list(
      coef = vw_load_mgh(qd$stack$coef[[term]]),
      se   = vw_load_mgh(qd$stack$se[[term]]),
      t    = vw_load_mgh(qd$stack$t[[term]]),
      # NOTE: QDECR stores p already as -log10(p)
      logp = vw_load_mgh(qd$stack$p[[term]])
    )
  )
}

fmt <- function(x) formatC(x, format = "e", digits = 2)

cat("\n-- Agreement per term (on the vertices both pipelines fitted) --\n")
cat(sprintf("%-14s %9s %12s %12s %12s\n",
            "term", "n_vertex", "max|d coef|", "max|d se|", "max|d t|"))

all_ok <- TRUE

for (i in seq_along(terms)) {

  m <- read_maps(i, terms[i])

  # verywise leaves unfitted vertices as NA, QDECR leaves them at 0
  fitted <- !is.na(m$vw$coef) & m$qd$coef != 0

  d_coef <- abs(m$vw$coef[fitted] - m$qd$coef[fitted])
  d_se   <- abs(m$vw$se[fitted]   - m$qd$se[fitted])
  # verywise does not write a t map: t = coef / se
  d_t    <- abs(m$vw$coef[fitted] / m$vw$se[fitted] - m$qd$t[fitted])

  cat(sprintf("%-14s %9d %12s %12s %12s\n", terms[i], sum(fitted),
              fmt(max(d_coef)), fmt(max(d_se)), fmt(max(d_t))))

  # .mgh is single precision (~7 significant digits)
  tol <- 1e-5
  rel <- function(d, x) max(d / pmax(abs(x), .Machine$double.eps))
  if (rel(d_coef, m$qd$coef[fitted]) > tol ||
      rel(d_se,   m$qd$se[fitted])   > tol ||
      rel(d_t,    m$qd$t[fitted])    > tol) all_ok <- FALSE

  if (i == 1L) {
    # Vertex sets analyzed by each pipeline
    cat(sprintf("\n  vertices fitted: verywise %d | QDECR %d | both %d\n",
                sum(!is.na(m$vw$coef)), sum(m$qd$coef != 0), sum(fitted)))

    # p-values: QDECR always routes through the Rubin/Barnard-Rubin degrees of
    # freedom machinery (even for a single dataset, where it hard-codes
    # dfcom = 1e7), so its p-values are effectively a normal approximation.
    # run_vw_lm uses the exact residual df by default.
    vw_logp <- -log10(m$vw$p[fitted])
    cat(sprintf("  max|d -log10(p)|: %s  (run_vw_lm default: exact t df)\n",
                fmt(max(abs(vw_logp - m$qd$logp[fitted])))))

    tval <- m$qd$t[fitted]
    n_obs <- nrow(pheno); n_terms <- length(terms)
    p_exact <- 2 * stats::pt(-abs(tval), df = n_obs - n_terms)
    p_asz   <- 2 * stats::pnorm(-abs(tval))
    cat(sprintf("  QDECR p vs exact t(df=%d): %s | vs normal approx: %s\n",
                n_obs - n_terms,
                fmt(max(abs(-log10(p_exact) - m$qd$logp[fitted]))),
                fmt(max(abs(-log10(p_asz)   - m$qd$logp[fitted])))))
  }
}

cat("\n", if (all_ok) "=> estimates, SEs and t-values agree within float precision"
         else "=> MISMATCH: see the table above", "\n", sep = "")

# ---- 4b. Same check, with multiply imputed phenotypes -----------------------
# Both packages pool with Rubin's rules and apply the Barnard-Rubin degrees of
# freedom adjustment -- but that adjustment needs the complete-data df, which
# QDECR hard-codes at 1e7 (see the note at the bottom of this script). So the
# estimates should still agree exactly while the p-values drift further apart.

if (!requireNamespace("mice", quietly = TRUE)) {

  cat("\n(skipping the multiple-imputation check: 'mice' is not installed)\n")

} else {

  cat("\n== Multiple imputation (m = 5) ===============================\n")

  M <- 5L
  miss <- pheno[, all.vars(vw_formula)[-1]]
  set.seed(SEED)
  miss$wisdom[sample(nrow(miss), round(0.3 * nrow(miss)))] <- NA   # 30% MCAR
  mi <- mice::mice(miss, m = M, printFlag = FALSE, seed = SEED)

  pheno_mi <- lapply(seq_len(M), function(i) {
    x <- mice::complete(mi, i)
    x$folder_id <- pheno$folder_id
    x$qdecr_id  <- pheno$qdecr_id
    x
  })

  run_vw_mi <- function(method) {
    o <- fresh_dir(paste0("vw_mi_", method))
    quietly(run_vw_lm(
      formula = vw_formula, pheno = pheno_mi, subj_dir = sim_dir, outp_dir = o,
      hemi = HEMI, mtc = "fdr", pvalue_method = method, seed = SEED,
      n_cores = N_CORES, chunk_size = CHUNK_SIZE, verbose = FALSE))
    file.path(o, paste(HEMI, MEASURE, sep = "."))
  }

  vw_mi_t <- run_vw_mi("t")
  vw_mi_z <- run_vw_mi("t-as-z")

  qd_mi <- quietly(QDECR::qdecr_fastlm(
    formula = qd_formula, data = pheno_mi, id = "qdecr_id", hemi = HEMI,
    dir_subj = qdecr_subj, dir_out = fresh_dir("qd_mi"), dir_fshome = FS_HOME,
    project = "bench_mi", target = "fsaverage", fwhm = 10,
    mcz_thr = MCZ_THR, cwp_thr = CWP_THR, n_cores = N_CORES,
    chunk_size = CHUNK_SIZE, verbose = FALSE, save = FALSE, save_data = FALSE))

  cat(sprintf("%-14s %12s %12s %16s %16s\n", "term", "max|d coef|",
              "max|d se|", "max|dlog10p| t", "max|dlog10p| t-as-z"))

  for (i in seq_along(terms)) {
    vwc <- vw_load_mgh(paste0(vw_mi_t, ".stack", i, ".coef.mgh"))
    vws <- vw_load_mgh(paste0(vw_mi_t, ".stack", i, ".se.mgh"))
    vwp <- vw_load_mgh(paste0(vw_mi_t, ".stack", i, ".p.mgh"))
    vwz <- vw_load_mgh(paste0(vw_mi_z, ".stack", i, ".p.mgh"))
    qdc <- vw_load_mgh(qd_mi$stack$coef[[terms[i]]])
    qds <- vw_load_mgh(qd_mi$stack$se[[terms[i]]])
    qdl <- vw_load_mgh(qd_mi$stack$p[[terms[i]]])  # already -log10(p)

    ok <- !is.na(vwc) & qdc != 0

    cat(sprintf("%-14s %12s %12s %16s %16s\n", terms[i],
                fmt(max(abs(vwc[ok] - qdc[ok]))),
                fmt(max(abs(vws[ok] - qds[ok]))),
                fmt(max(abs(-log10(vwp[ok]) - qdl[ok]))),
                fmt(max(abs(-log10(vwz[ok]) - qdl[ok])))))
  }

  # Degrees of freedom actually used, backed out of (t, p) for the imputed term
  wis <- which(terms == "wisdom")
  if (length(wis) == 1L) {
    vwc <- vw_load_mgh(paste0(vw_mi_t, ".stack", wis, ".coef.mgh"))
    vws <- vw_load_mgh(paste0(vw_mi_t, ".stack", wis, ".se.mgh"))
    vwp <- vw_load_mgh(paste0(vw_mi_t, ".stack", wis, ".p.mgh"))
    qdl <- vw_load_mgh(qd_mi$stack$p[[terms[wis]]])

    set.seed(SEED)
    s <- sample(which(!is.na(vwc) & vws > 0), 2000)
    tv <- vwc[s] / vws[s]

    implied_df <- function(p) vapply(seq_along(p), function(j) {
      f <- function(dd) 2 * stats::pt(-abs(tv[j]), df = dd) - p[j]
      if (f(1) * f(1e7) > 0) return(NA_real_)
      stats::uniroot(f, c(1, 1e7))$root
    }, numeric(1))

    df_vw <- implied_df(vwp[s])
    df_qd <- implied_df(10^(-qdl[s]))

    cat(sprintf("\n  df implied for 'wisdom' (the imputed term, 2000 vertices):\n"))
    cat(sprintf("    run_vw_lm : median %6.0f  [%.0f, %.0f]\n",
                stats::median(df_vw, na.rm = TRUE),
                min(df_vw, na.rm = TRUE), max(df_vw, na.rm = TRUE)))
    cat(sprintf("    QDECR     : median %6.0f  [%.0f, %.0f]\n",
                stats::median(df_qd, na.rm = TRUE),
                min(df_qd, na.rm = TRUE), max(df_qd, na.rm = TRUE)))
    cat(sprintf("    complete-data df (n - p) = %d\n",
                nrow(pheno) - length(terms)))
  }
}

# ---- 5. Benchmark -----------------------------------------------------------

cat("\n== Benchmark (", TIMES, " runs each, n_cores = ", N_CORES, ") =========\n",
    sep = "")

bm <- microbenchmark::microbenchmark(
  run_vw_lm    = run_verywise(),
  qdecr_fastlm = run_qdecr(),
  times = TIMES,
  unit = "s")

print(summary(bm))

med <- tapply(bm$time, bm$expr, stats::median)
fastest <- names(which.min(med))
ratio <- max(med) / min(med)

cat(sprintf("\n=> %s is faster: %.2fx (median %.1fs vs %.1fs)\n",
            fastest, ratio, min(med) / 1e9, max(med) / 1e9))

# How much of those totals is FreeSurfer? Both pipelines shell out to
# `mris_fwhm` + one `mri_surfcluster` per model term, which is the same work in
# both. run_vw_lm can skip it (`mtc = "fdr"`); qdecr_fastlm has no such switch,
# so this measures the shared floor rather than comparing the two.
run_verywise_nofs <- function(outp_dir = fresh_dir("vw_fdr")) {
  quietly(run_vw_lm(
    formula = vw_formula, pheno = pheno, subj_dir = sim_dir,
    outp_dir = outp_dir, hemi = HEMI, fs_template = "fsaverage",
    folder_id = "folder_id", mtc = "fdr", seed = SEED,
    n_cores = N_CORES, chunk_size = CHUNK_SIZE, verbose = FALSE))
  outp_dir
}

bm2 <- microbenchmark::microbenchmark(
  `run_vw_lm (mtc='fdr')` = run_verywise_nofs(),
  times = TIMES, unit = "s")

fs_free <- stats::median(bm2$time)

cat(sprintf("\n-- Where the time goes ---------------------------------------\n"))
cat(sprintf("run_vw_lm without cluster correction : %5.1fs\n", fs_free / 1e9))
cat(sprintf("=> FreeSurfer (mris_fwhm + mri_surfcluster x %d terms): ~%.1fs,\n",
            length(terms), (min(med) - fs_free) / 1e9))
cat(sprintf("   i.e. the same external cost is inside both totals above.\n"))

# ---- 6. Clean up ------------------------------------------------------------

unlink(work_dir, recursive = TRUE)

# =============================================================================
# Note on p-values
# -----------------------------------------------------------------------------
# Coefficients, standard errors and t-values are computed identically by both
# packages (same closed-form weighted least squares solution), and agree to
# float precision -- with a single dataset and with multiple imputation alike.
#
# The p-value maps differ by construction:
#   * QDECR::qdecr_fastlm feeds every analysis through its multiple-imputation
#     pooling function, which hard-codes a complete-data df of 1e7. With a
#     single dataset that leaves df ~ 1e4 (effectively a normal approximation);
#     with m > 1 it means the Barnard-Rubin adjustment is not bounded by the
#     sample size, so the implied df can run far above n - p.
#   * run_vw_lm() uses the exact residual degrees of freedom (n - p) by default
#     (`pvalue_method = "t"`), including as the dfcom of the Barnard-Rubin
#     adjustment, and offers `pvalue_method = "t-as-z"` for the normal
#     approximation used elsewhere in verywise.
# For a single-level linear model the exact t distribution is the correct
# reference, so run_vw_lm is the more conservative of the two. `"t-as-z"` gets
# close to QDECR for a single dataset, but NOT for m > 1 (see section 4b).
#
# Finally, verywise floors p at 2^-149 so that -log10(p) stays finite (it
# saturates at 44.85); QDECR does not floor it. This only affects vertices that
# are significant far beyond any threshold in use.
# =============================================================================
