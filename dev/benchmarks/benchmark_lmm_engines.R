# =============================================================================
# The three vertex-wise linear mixed model engines, compared
#
#   run_vw_lmm()      lme4::lmer() per vertex, refitted from a pre-compiled
#                     model template with stats::update()
#   run_vw_slowlmm()     lme4::lmer() per vertex, built from scratch each time
#   run_vw_fastlmm()  closed form, vectorized over vertices (single random
#                     intercept only)
#
# All three fit the same model, so the fixed effects should agree. This script
# checks that they do, vertex by vertex, and times them against each other.
#
# Run from the package root:
#   Rscript dev/benchmarks/benchmark_lmm_engines.R
#
# Requirements: FreeSurfer (FREESURFER_HOME) to simulate surfaces and, if
#   CORRECTION is left at "mcz", to run the cluster correction.
# =============================================================================

# ---- Settings ---------------------------------------------------------------

N_SUBJECTS  <- 60L            # participants
N_SESSIONS  <- 3L             # observations each
FS_TEMPLATE <- "fsaverage4"   # 2562 vertices: big enough to be meaningful,
                              # small enough that lmer-per-vertex finishes
HEMI        <- "lh"
MEASURE     <- "area"
N_CORES     <- 1L             # 1 to time the engines, not the parallel backend
CHUNK_SIZE  <- 1000L
CORRECTION  <- "fdr"          # "fdr" needs no FreeSurfer call; use "mcz"/"rft"
                              # to include the correction in the timing
SEED        <- 3108L

FS_HOME <- Sys.getenv("FREESURFER_HOME")
if (!nzchar(FS_HOME) && dir.exists("/Applications/freesurfer/7.4.1")) {
  FS_HOME <- "/Applications/freesurfer/7.4.1"   # mac fallback
  Sys.setenv(FREESURFER_HOME = FS_HOME)
}

library(verywise)

cat("verywise", as.character(packageVersion("verywise")),
    "| lme4", as.character(packageVersion("lme4")), "\n")
cat(sprintf("%s (%d vertices), %d subjects x %d sessions = %d observations\n\n",
            FS_TEMPLATE, count_vertices(FS_TEMPLATE), N_SUBJECTS, N_SESSIONS,
            N_SUBJECTS * N_SESSIONS))

# ---- Simulate a longitudinal dataset ----------------------------------------

set.seed(SEED)

subj_dir <- file.path(tempdir(), "bench_lmm_engines")
if (dir.exists(subj_dir)) unlink(subj_dir, recursive = TRUE)
dir.create(subj_dir, recursive = TRUE)

simulate_longit_dataset(
  path = subj_dir,
  data_structure = list(site1 = list(
    sessions = sprintf("%02d", seq_len(N_SESSIONS)),
    n_subjects = N_SUBJECTS)),
  # A real effect in one region, so the maps are not pure noise
  roi_associations = list(precentral = c(age = 1.2)),
  hemi = HEMI,
  measure = MEASURE,
  fs_template = FS_TEMPLATE,
  fwhmc = "fwhm10",
  vw_mean = 6.5,
  vw_sd = 0.5,
  verbose = FALSE)

pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))

# One random intercept, which is the only structure all three engines share
formula <- stats::as.formula(
  paste0("vw_", MEASURE, " ~ age + sex + (1 | id)"))

cat("model:", deparse(formula), "\n\n")

# ---- Run each engine --------------------------------------------------------

engines <- list(
  run_vw_lmm     = run_vw_lmm,
  run_vw_slowlmm    = run_vw_slowlmm,
  run_vw_fastlmm = run_vw_fastlmm
)

results <- list()
timings <- list()

for (nm in names(engines)) {

  outp_dir <- file.path(tempdir(), paste0("bench_", nm))
  if (dir.exists(outp_dir)) unlink(outp_dir, recursive = TRUE)
  dir.create(outp_dir, recursive = TRUE)

  cat("running", nm, "... ")

  elapsed <- system.time({
    res <- engines[[nm]](
      formula = formula,
      pheno = pheno,
      subj_dir = subj_dir,
      outp_dir = outp_dir,
      hemi = HEMI,
      fs_template = FS_TEMPLATE,
      mtc = CORRECTION,
      FS_HOME = FS_HOME,
      n_cores = N_CORES,
      chunk_size = CHUNK_SIZE,
      seed = SEED,
      verbose = FALSE)
  })

  # Pull the maps into memory while the backing files are still alive
  results[[nm]] <- list(
    coef = res$coef[, ],
    se   = res$se[, ],
    p    = res$p[, ],
    terms = utils::read.table(file.path(outp_dir, "stack_names.txt"),
                              header = TRUE, sep = "\t")$stack_name)

  timings[[nm]] <- elapsed

  cat(sprintf("%.1f s\n", elapsed[["elapsed"]]))
}

# ---- Runtime ----------------------------------------------------------------

cat("\n", strrep("=", 70), "\n", sep = "")
cat("RUNTIME\n")
cat(strrep("=", 70), "\n", sep = "")

secs <- vapply(timings, function(t) t[["elapsed"]], numeric(1))
baseline <- secs[["run_vw_lmm"]]

timing_tbl <- data.frame(
  engine = names(secs),
  elapsed_s = round(secs, 2),
  vs_run_vw_lmm = sprintf("%.2fx", baseline / secs),
  # Extrapolated, assuming runtime is linear in the number of vertices
  fsaverage_min = round(secs * count_vertices("fsaverage") /
                          count_vertices(FS_TEMPLATE) / 60, 1),
  row.names = NULL)

print(timing_tbl, row.names = FALSE)

cat("\nNote: `fsaverage_min` extrapolates linearly from", FS_TEMPLATE,
    "to a full\n  fsaverage hemisphere, per hemisphere, at n_cores =",
    N_CORES, ".\n")

# ---- Agreement --------------------------------------------------------------

cat("\n", strrep("=", 70), "\n", sep = "")
cat("AGREEMENT\n")
cat(strrep("=", 70), "\n", sep = "")

terms <- results[[1]]$terms

compare <- function(a, b, label_a, label_b) {

  cat("\n", label_a, " vs ", label_b, "\n", sep = "")

  rows <- lapply(seq_along(terms), function(j) {

    ca <- a$coef[j, ]; cb <- b$coef[j, ]
    sa <- a$se[j, ];   sb <- b$se[j, ]
    pa <- a$p[j, ];    pb <- b$p[j, ]

    ok <- is.finite(ca) & is.finite(cb) & is.finite(sb) & sb > 0

    data.frame(
      term = terms[j],
      # The coefficient difference in units of its own standard error: the
      # only scale on which "do these agree" has an inferential meaning
      coef_diff_over_se = signif(max(abs(ca[ok] - cb[ok]) / sb[ok]), 3),
      se_rel_diff = signif(max(abs(sa[ok] - sb[ok]) / sb[ok]), 3),
      p_max_diff = signif(max(abs(pa[ok] - pb[ok])), 3),
      agree_p05 = sprintf("%.1f%%", 100 * mean((pa[ok] < 0.05) == (pb[ok] < 0.05))),
      correlation = signif(cor(ca[ok], cb[ok]), 7))
  })

  print(do.call(rbind, rows), row.names = FALSE)
}

compare(results$run_vw_lmm, results$run_vw_slowlmm, "run_vw_lmm", "run_vw_slowlmm")
compare(results$run_vw_lmm, results$run_vw_fastlmm, "run_vw_lmm", "run_vw_fastlmm")

cat("\n", strrep("=", 70), "\n", sep = "")
cat("Interpretation\n")
cat(strrep("=", 70), "\n", sep = "")
cat(
"* run_vw_lmm and run_vw_slowlmm use the same optimizer and should agree to\n",
"  numerical precision: they differ only in whether each vertex is refitted\n",
"  from a template or built from scratch.\n",
"* run_vw_fastlmm solves the model in closed form and selects the variance\n",
"  ratio from a refined grid, so it agrees to within that resolution rather\n",
"  than exactly. Judge it on `coef_diff_over_se`: values far below 1 are\n",
"  inferentially irrelevant.\n",
"* Only run_vw_fastlmm supports mtc = \"tfce\", and only it accepts a single\n",
"  random intercept. Random slopes or nested/crossed effects need run_vw_lmm.\n",
sep = "")

unlink(subj_dir, recursive = TRUE)
