# run_vw_fed_aggr refuses the corrections it cannot compute

    Code
      aggr(m)
    Condition
      Error in `run_vw_fed_aggr()`:
      x "mcz" needs `fwhm` in `run_vw_fed_aggr()`.
      i Cluster-wise correction needs the smoothness of the model residuals. No site ever fits a model locally, so the residuals `mris_fwhm` would measure are never computed anywhere, and the aggregator only receives per-vertex summary statistics.
      > Pass `fwhm` directly (the smoothness is a single scalar, so it discloses essentially nothing), or use `mtc = "fdr"`.

---

    Code
      aggr(m)
    Condition
      Error in `run_vw_fed_aggr()`:
      x "rft" needs `fwhm` in `run_vw_fed_aggr()`.
      i Cluster-wise correction needs the smoothness of the model residuals. No site ever fits a model locally, so the residuals `mris_fwhm` would measure are never computed anywhere, and the aggregator only receives per-vertex summary statistics.
      > Pass `fwhm` directly (the smoothness is a single scalar, so it discloses essentially nothing), or use `mtc = "fdr"`.

---

    Code
      aggr("rft")
    Condition
      Error in `run_vw_fed_aggr()`:
      x "rft" needs `fwhm` in `run_vw_fed_aggr()`.
      i Cluster-wise correction needs the smoothness of the model residuals. No site ever fits a model locally, so the residuals `mris_fwhm` would measure are never computed anywhere, and the aggregator only receives per-vertex summary statistics.
      > Pass `fwhm` directly (the smoothness is a single scalar, so it discloses essentially nothing), or use `mtc = "fdr"`.

---

    Code
      aggr("rft", fwhm = 99)
    Condition
      Error in `check_numeric_param()`:
      ! fwhm must be between: 1 and 30.

---

    Code
      aggr("tfce")
    Condition
      Error in `check_mtc()`:
      x "tfce" is not available in `run_vw_fed_aggr()`.
      i Threshold-free cluster enhancement needs a permutation null, i.e. the model refitted under many relabellings of the individual-level data. `run_vw_fed_aggr()` never sees that data, only summary statistics, so there is nothing to permute at any price.
      > Choose "mcz", "rft", or "fdr" here, or run each site's own data through `run_vw_fastlmm()`, which permutes within exchangeability blocks.

---

    Code
      aggr("tfce", fwhm = 8)
    Condition
      Error in `check_mtc()`:
      x "tfce" is not available in `run_vw_fed_aggr()`.
      i Threshold-free cluster enhancement needs a permutation null, i.e. the model refitted under many relabellings of the individual-level data. `run_vw_fed_aggr()` never sees that data, only summary statistics, so there is nothing to permute at any price.
      > Choose "mcz", "rft", or "fdr" here, or run each site's own data through `run_vw_fastlmm()`, which permutes within exchangeability blocks.

---

    Code
      aggr("bogus")
    Condition
      Error in `check_mtc()`:
      x Unknown multiple testing correction: "bogus".
      i Choose one or more of: "mcz", "rft", "fdr", or "tfce".

