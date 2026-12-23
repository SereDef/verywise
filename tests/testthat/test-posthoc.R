# Unit tests for the extract_cluster_values function
test_that("extract_cluster_values handles invalid directories", {
  subj_dir <- test_path("fixtures", "fs7")

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    extract_cluster_values(
      "invalid_ss_dir",
      file.path(subj_dir, 'results'),
      "wisdom",
      "area",
      "lh"
    )
  )

  expect_snapshot(
    error = TRUE,
    transform = scrub_snapshot,
    extract_cluster_values(
      file.path(subj_dir, 'ss'),
      "invalid_res_dir",
      "wisdom",
      "thickness",
      "rh"
    )
  )
})

test_that("We extract_cluster_values with missing stack_names.txt", {
  subj_dir <- test_path("fixtures", "fs7")

  expect_snapshot(
    error = TRUE,
    extract_cluster_values(
      file.path(subj_dir, 'ss'),
      file.path(subj_dir),
      "wisdom",
      "area",
      "lh"
    ),
    transform = \(x) gsub(subj_dir, "<fs7>", x, fixed = TRUE)
  )
})

test_that("extract_cluster_values with invalid term", {
  subj_dir <- test_path("fixtures", "fs7")

  expect_snapshot(
    error = TRUE,
    extract_cluster_values(
      file.path(subj_dir, 'ss'),
      file.path(subj_dir, 'results'),
      "invalid_term",
      "thickness",
      "lh"
    )
  )
})

test_that("extract_cluster_values works when clusters are found", {
  subj_dir <- test_path("fixtures", "fs7")

  med_area = extract_cluster_values(
    fun = 'median',
    ss_dir = file.path(subj_dir, 'ss'),
    res_dir = file.path(subj_dir, 'results'),
    term = 'wisdom',
    hemi = 'lh',
    measure = 'area'
  )

  expect_s3_class(med_area, "data.frame")
  expect_gt(nrow(med_area), 0) # there's at least one row
  expect_gt(ncol(med_area), 1) # there are multiple columns
})

test_that("extract_cluster_values works when clusters are not found", {
  subj_dir <- test_path("fixtures", "fs7")

  med_area = extract_cluster_values(
    fun = 'median',
    ss_dir = file.path(subj_dir, 'ss'),
    res_dir = file.path(subj_dir, 'results'),
    term = 'sexMale',
    hemi = 'lh',
    measure = 'area'
  )

  expect_null(med_area) # No significant clusters should return NULL
})

test_that("extract_cluster_values finds the cluster map of the requested mtc", {
  subj_dir <- test_path("fixtures", "fs7")
  res_dir <- withr::local_tempdir()
  file.copy(
    list.files(file.path(subj_dir, "results"), full.names = TRUE),
    res_dir
  )

  # No random field theory map yet
  expect_snapshot(
    error = TRUE,
    extract_cluster_values(
      file.path(subj_dir, "ss"),
      res_dir,
      term = "wisdom",
      measure = "area",
      hemi = "lh",
      mtc = "rft"
    ),
    transform = \(x) gsub(res_dir, "<res_dir>", x, fixed = TRUE)
  )

  # Rename the Monte Carlo maps as if they came from `mtc = "rft"`
  mcz_maps <- list.files(res_dir, pattern = "cache", full.names = TRUE)
  file.rename(mcz_maps, sub("cache", "grf", mcz_maps))

  from_rft <- extract_cluster_values(
    file.path(subj_dir, "ss"),
    res_dir,
    term = "wisdom",
    measure = "area",
    hemi = "lh",
    mtc = "rft"
  )
  from_mcz <- extract_cluster_values(
    file.path(subj_dir, "ss"),
    file.path(subj_dir, "results"),
    term = "wisdom",
    measure = "area",
    hemi = "lh"
  )
  expect_equal(from_rft, from_mcz)
})


# ── generate_gitignore() ──────────────────────────────────────────────────────

# A results folder with the files a run writes, and individual-level data
local_results_folder <- function(dir) {
  files <- c(
    "m1/lh.area.model.summary.yml",
    "m1/stack_names.txt",
    "m1/lh.area.stack2.coef.mgh",
    "m1/lh.area.stack2.se.mgh",
    "m1/lh.area.stack2.p.mgh",
    "m1/lh.area.stack2.tfce.p.mgh",
    "m1/lh.area.stack2.cache.th30.abs.sig.ocn.mgh",
    "m1/lh.area.stack2.tfce.sig.ocn.mgh",
    "m1/lh.area.aic.mgh",
    "m1/lh.area.icc2.mgh",
    "m1/lh.area.singular.mgh",
    "m1/lh.area.residuals.mgh",
    "m1/lh.area.coef.bk",
    "m1/lh.area.issues.log",
    "m1/lh.area.stack2.tfce.perm.rds",
    "meta/lh.w_g.pct.age.coef.mgh",
    "meta/lh.w_g.pct.age.meta.summary.yml",
    "ss/lh.area.fsaverage.supersubject.bk",
    "ss/lh.area.ss.rownames.csv",
    "ss/phenotype.csv"
  )
  for (f in file.path(dir, files)) {
    dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
    writeLines("x", f)
  }

  site <- withr::local_tempdir()
  for (f in c("A.lh.area.XtY.bk", "A.lh.area.static.rds")) {
    writeLines("x", file.path(site, f))
  }
  dir.create(file.path(dir, "fed"))
  withr::with_dir(
    site,
    utils::tar(
      file.path(dir, "fed", "A.tar.gz"),
      list.files(),
      compression = "gzip"
    )
  )
  withr::with_dir(
    file.path(dir, "ss"),
    utils::tar(
      file.path(dir, "fed", "B.tar.gz"),
      "phenotype.csv",
      compression = "gzip"
    )
  )
  invisible(dir)
}

# The files git would add to the repository
git_would_add <- function(repo, sub = "") {
  out <- system2(
    "git",
    c("-C", repo, "ls-files", "--others", "--exclude-standard"),
    stdout = TRUE
  )
  out <- sub('^"(.*)"$', "\\1", out)
  if (nzchar(sub)) {
    out <- sub(
      paste0("^", sub, "/"),
      "",
      out[startsWith(out, paste0(sub, "/"))]
    )
  }
  sort(out)
}

test_that("generate_gitignore lets git add the group-level results only", {
  skip_if(!nzchar(Sys.which("git")), "git is not installed")
  repo <- withr::local_tempdir()
  system2("git", c("-C", repo, "init", "-q"))
  writeLines("x", file.path(repo, "analysis.R"))
  res_dir <- local_results_folder(file.path(repo, "my results"))

  lines <- generate_gitignore(res_dir, include = "p", verbose = FALSE)
  writeLines(lines, file.path(repo, ".gitignore"))

  expect_identical(
    git_would_add(repo, "my results"),
    sort(c(
      "fed/A.tar.gz",
      "m1/lh.area.aic.mgh",
      "m1/lh.area.icc2.mgh",
      "m1/lh.area.model.summary.yml",
      "m1/lh.area.stack2.cache.th30.abs.sig.ocn.mgh",
      "m1/lh.area.stack2.coef.mgh",
      "m1/lh.area.stack2.p.mgh",
      "m1/lh.area.stack2.tfce.sig.ocn.mgh",
      "m1/stack_names.txt",
      "meta/lh.w_g.pct.age.coef.mgh",
      "meta/lh.w_g.pct.age.meta.summary.yml"
    ))
  )
  # The rest of the repository is untouched
  expect_contains(git_would_add(repo), c(".gitignore", "analysis.R"))
})

test_that("generate_gitignore writes for the results folder outside a repo", {
  skip_if(!nzchar(Sys.which("git")), "git is not installed")
  res_dir <- local_results_folder(withr::local_tempdir())
  skip_if(!is.null(find_git_root(res_dir)), "the temporary folder is in a repo")

  lines <- generate_gitignore(
    res_dir,
    fit = "singular",
    include = c("se", "tfce.p"),
    verbose = FALSE
  )
  expect_identical(lines[2], "/**")
  writeLines(lines, file.path(res_dir, ".gitignore"))
  system2("git", c("-C", res_dir, "init", "-q"))

  expect_identical(
    git_would_add(res_dir),
    sort(c(
      ".gitignore",
      "fed/A.tar.gz",
      "m1/lh.area.model.summary.yml",
      "m1/lh.area.singular.mgh",
      "m1/lh.area.stack2.cache.th30.abs.sig.ocn.mgh",
      "m1/lh.area.stack2.coef.mgh",
      "m1/lh.area.stack2.se.mgh",
      "m1/lh.area.stack2.tfce.p.mgh",
      "m1/lh.area.stack2.tfce.sig.ocn.mgh",
      "m1/stack_names.txt",
      "meta/lh.w_g.pct.age.coef.mgh",
      "meta/lh.w_g.pct.age.meta.summary.yml"
    ))
  )
})

test_that("generate_gitignore says what it keeps and leaves out", {
  res_dir <- local_results_folder(withr::local_tempdir())
  withr::local_options(width = 100)
  expect_snapshot(
    generate_gitignore(res_dir),
    transform = \(x) {
      x <- gsub(normalizePath(res_dir), "<res_dir>", x, fixed = TRUE)
      # The size of the archive varies with what gzip records
      sub("Keeps (\\d+) files \\(.*\\)", "Keeps \\1 files (<size>)", x)
    }
  )
})

test_that("generate_gitignore escapes paths and checks its arguments", {
  expect_identical(escape_gitignore("a b/[x]*!#"), "a b/\\[x]\\*\\!\\#")
  expect_identical(escape_gitignore("trailing  "), "trailing\\  ")

  res_dir <- withr::local_tempdir()
  expect_snapshot(error = TRUE, generate_gitignore(res_dir, fit = "rsq"))
  expect_snapshot(error = TRUE, generate_gitignore(res_dir, include = "coef"))
})
