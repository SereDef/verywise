# `dev/`

Developer-only scripts. **Nothing here ships with the package** — `dev/` is listed
in `.Rbuildignore`, so it is excluded from the package tarball and is never
installed on a user's machine.

This is the place for anything useful to maintain `verywise` but not needed at
runtime. (Contrast with `inst/`, which *is* installed: everything in `inst/`
lands in every user's library, so only files loaded via `system.file()` belong
there.)

## Contents

| Path | What it is |
|------|------------|
| `benchmarks/benchmark_lm_vs_qdecr.R` | Benchmarks `run_vw_lm()` against `QDECR::qdecr_fastlm()` on a simulated single-timepoint dataset, and checks that the two agree on coefficients and standard errors. Needs `QDECR` and a working FreeSurfer install. |
| `benchmarks/benchmark_lmm_engines.R` | Compares the timings of the mixed-model pipelines (`run_vw_lmm()`, `run_vw_slowlmm()`, `run_vw_fastlmm()`). |
| `benchmarks/profile_test_run.R` | Profiles a small end-to-end run, to find hot spots. |
| `dependency_checks.R` | Scratch helpers for auditing the dependency tree (reverse dependencies, `renv::snapshot()` reminders). |
| `plot_testing.py` | Manual smoke-test for the plotly/kaleido surface rendering. Contains a hard-coded path to the package checkout, so edit before use. |
| `update_file_headers.R` | Regenerates the function/constant lists in the header box at the top of every `R/*.R` file. Run it after `devtools::document()` whenever a function is added, moved or removed; `Rscript dev/update_file_headers.R --check` only reports stale headers. |
| `logo/verywise_hexlogo.png` | Full-resolution source of the hex logo. The web/README copy is the downscaled `man/figures/logo.png`. |
| `legacy/` | Superseded code, kept for reference only. Not sourced by anything. |

## `legacy/`

| File | Superseded by |
|------|---------------|
| `lmm_internals.R` | The `fast_llm()` experiment, an attempt at a trimmed-down `lme4::lmer()`. The closed-form approach in `R/helpers_precompile.R` / `R/helpers_fit_chunk.R` covers the single-level case; mixed models still go through `lme4`. |
| `simulate_longit_dataset_old.R` | `R/simulate_longit_dataset.R` |
| `utils-pipe.R` | The re-exported `magrittr` pipe. `magrittr` is no longer a dependency, and the package now uses no pipe operator at all. |
| `plot_vw_surf_r.R` | `R/plot_vw_surf.R` (an earlier, fully commented-out R-only surface plotter). |
| `tmp_stack_fix.R` | One-off repair for `stack_names.txt` files written by an older version. |

Anything in `legacy/` can be deleted outright — it is all recoverable from git
history.
