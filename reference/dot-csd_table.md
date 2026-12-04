# Locate the Monte Carlo simulation table for a correction

Builds the path of the FreeSurfer Cluster Simulation Data (CSD) file
that `mri_surfcluster --csd` needs, and says whether it exists.

## Usage

``` r
.csd_table(FS_HOME, fs_template, hemi, fwhm, csd_sign = "abs", mcz_thr = 30)
```

## Arguments

- FS_HOME:

  FreeSurfer home directory.

- fs_template, hemi:

  Template and hemisphere.

- fwhm:

  Smoothness estimate, in mm.

- csd_sign:

  One of `"abs"`, `"pos"`, `"neg"`.

- mcz_thr:

  Cluster-forming threshold, as \\-10 \times \log\_{10}(p)\\.

## Value

A `list` with the `file` path and a logical `available`.

## Details

These tables are produced by `mri_glmfit --sim` and FreeSurfer only
distributes them for `fsaverage`, at integer smoothness values 1 to 30.
The path encodes every one of those choices, which is why availability
can only be established once the smoothness has been estimated.

Pulled out of
[`compute_clusters()`](https://seredef.github.io/verywise/reference/compute_clusters.md)
so that the pipelines can ask the question *before* committing to a
method, and fall back to `"rft"` when the answer is no (see
[`vw_correct_and_summarize()`](https://seredef.github.io/verywise/reference/vw_correct_and_summarize.md)).

## Author

Serena Defina, 2026.
