# =============================================================================
# The three vertex-wise linear mixed model engines, compared
#
#   run_vw_lmm()      lme4 per vertex: the model is set up once and only the
#                     outcome is swapped at each vertex
#   run_vw_slowlmm()  lme4::lmer() per vertex, built from scratch each time
#   run_vw_fastlmm()  closed form, vectorized over vertices (single random
#                     intercept only)
#
# All three fit the same model, so the fixed effects should agree. This script
# checks that they do, vertex by vertex, and times them against each other.
# The super-subject matrix is built once per template, before the timing, and
# reused by all three engines: the timings are model fitting (plus writing the
# output maps), not reading the surface files.
#
# Run from the package root:
#   Rscript dev/benchmarks/benchmark_lmm_engines.R
#
# Results are reported in vignettes/articles/03-run-vw-lmm.qmd
# ("Agreement and benchmarking"): update the article when you re-run this.
#
# Requirements: FreeSurfer (FREESURFER_HOME) to simulate the surfaces.
# =============================================================================

# ---- Settings ---------------------------------------------------------------

N_SUBJECTS   <- 500L           # participants
N_SESSIONS   <- 3L             # observations each
FS_TEMPLATES <- c("fsaverage4", "fsaverage5") # 2,562 and 10,242 vertices
HEMI         <- "lh"
MEASURE      <- "area"
N_CORES      <- 1L             # 1 to time the engines, not the parallel backend
CHUNK_SIZE   <- 1000L
CORRECTION   <- "fdr"          # "fdr" needs no FreeSurfer call
N_REPS       <- 1L             # timed runs per engine (the median is reported)
SEED         <- 3108L

FS_HOME <- Sys.getenv("FREESURFER_HOME")
if (!nzchar(FS_HOME) && dir.exists("/Applications/freesurfer/7.4.1")) {
  FS_HOME <- "/Applications/freesurfer/7.4.1" # mac fallback
  Sys.setenv(FREESURFER_HOME = FS_HOME)
}

library(verywise)

cat(
  "verywise", as.character(packageVersion("verywise")),
  "| lme4", as.character(packageVersion("lme4")),
  "| R", as.character(getRversion()), "\n"
)

formula <- stats::as.formula(paste0("vw_", MEASURE, " ~ age + sex + (1 | id)"))
cat("model:", deparse(formula), "\n")
cat(sprintf(
  "%d participants x %d sessions = %d observations, %s, %s, n_cores = %d\n",
  N_SUBJECTS, N_SESSIONS, N_SUBJECTS * N_SESSIONS, HEMI, MEASURE, N_CORES
))

engines <- list(
  run_vw_slowlmm = run_vw_slowlmm,
  run_vw_lmm = run_vw_lmm,
  run_vw_fastlmm = run_vw_fastlmm
)

# ---- Agreement helper -------------------------------------------------------

compare <- function(a, b, terms) {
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
      correlation = signif(cor(ca[ok], cb[ok]), 7)
    )
  })
  do.call(rbind, rows)
}

timing <- list()

for (tpl in FS_TEMPLATES) {
  cat("\n", strrep("=", 70), "\n", sep = "")
  cat(sprintf("%s (%d vertices)\n", tpl, count_vertices(tpl)))
  cat(strrep("=", 70), "\n", sep = "")

  # ---- Simulate a longitudinal dataset --------------------------------------

  set.seed(SEED)

  subj_dir <- file.path(tempdir(), "bench_lmm_engines", tpl)
  if (dir.exists(subj_dir)) unlink(subj_dir, recursive = TRUE)
  dir.create(subj_dir, recursive = TRUE)

  simulate_longit_dataset(
    path = subj_dir,
    data_structure = list(site1 = list(
      sessions = sprintf("%02d", seq_len(N_SESSIONS)),
      n_subjects = N_SUBJECTS
    )),
    # A real effect in one region, so the maps are not pure noise
    roi_associations = list(precentral = c(age = 1.0)),
    hemi = HEMI,
    measure = MEASURE,
    fs_template = tpl,
    verbose = FALSE
  )

  pheno <- read.csv(file.path(subj_dir, "phenotype.csv"))

  # ---- Build the super-subject matrix once ----------------------------------
  # Saved with its .rds and row names, so the run_* functions find it in
  # `ss_dir` and attach it instead of re-reading the surface files.

  ss_dir <- file.path(tempdir(), "bench_lmm_engines", paste0(tpl, "_ss"))
  if (dir.exists(ss_dir)) unlink(ss_dir, recursive = TRUE)
  dir.create(ss_dir, recursive = TRUE)

  ss_time <- system.time(
    build_supersubject(
      subj_dir = subj_dir,
      folder_ids = pheno$folder_id,
      supsubj_dir = ss_dir,
      measure = MEASURE,
      hemi = HEMI,
      fs_template = tpl,
      n_cores = N_CORES,
      save_rds = TRUE,
      verbose = FALSE
    )
  )[["elapsed"]]
  cat(sprintf("super-subject matrix built in %.1f s (not included below)\n\n", ss_time))

  # ---- Run each engine ------------------------------------------------------

  results <- list()
  secs <- c()

  for (nm in names(engines)) {
    reps <- numeric(N_REPS)
    for (r in seq_len(N_REPS)) {
      outp_dir <- file.path(tempdir(), "bench_lmm_engines", paste0(tpl, "_", nm))
      if (dir.exists(outp_dir)) unlink(outp_dir, recursive = TRUE)
      dir.create(outp_dir, recursive = TRUE)

      reps[r] <- system.time({
        res <- engines[[nm]](
          formula = formula,
          pheno = pheno,
          subj_dir = ss_dir,
          outp_dir = outp_dir,
          hemi = HEMI,
          fs_template = tpl,
          mtc = CORRECTION,
          FS_HOME = FS_HOME,
          n_cores = N_CORES,
          chunk_size = CHUNK_SIZE,
          seed = SEED,
          verbose = FALSE
        )
      })[["elapsed"]]
    }
    secs[[nm]] <- stats::median(reps)
    cat(sprintf("%-15s %6.1f s  (runs: %s)\n", nm, secs[[nm]],
                paste(sprintf("%.1f", reps), collapse = ", ")))

    # Pull the maps into memory while the backing files are still alive
    results[[nm]] <- list(
      coef = res$coef[, ],
      se = res$se[, ],
      p = res$p[, ],
      terms = utils::read.table(file.path(outp_dir, "stack_names.txt"),
                                header = TRUE, sep = "\t")$stack_name
    )
  }
  timing[[tpl]] <- unlist(secs)

  # ---- Agreement ------------------------------------------------------------

  terms <- results$run_vw_lmm$terms
  cat("\nrun_vw_lmm vs run_vw_slowlmm\n")
  print(compare(results$run_vw_lmm, results$run_vw_slowlmm, terms), row.names = FALSE)
  cat("\nrun_vw_lmm vs run_vw_fastlmm\n")
  print(compare(results$run_vw_lmm, results$run_vw_fastlmm, terms), row.names = FALSE)

  unlink(file.path(tempdir(), "bench_lmm_engines"), recursive = TRUE)
}

# ---- Runtime summary --------------------------------------------------------

cat("\n", strrep("=", 70), "\n", sep = "")
cat(sprintf("RUNTIME (median elapsed seconds over %d run(s), n_cores = %d)\n",
            N_REPS, N_CORES))
cat(strrep("=", 70), "\n", sep = "")
print(round(do.call(cbind, timing), 1))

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
  sep = ""
)
