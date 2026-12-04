# Compute significant clusters of vertices

This function is a wrapper for the FreeSurfer command `mri_surfcluster`.
It computes the clusters of significant vertices, and their cluster-wise
p-values, either from FreeSurfer's pre-computed Monte Carlo simulations
(`method = "mcz"`) or from Gaussian random field theory
(`method = "rft"`).

## Usage

``` r
compute_clusters(
  stack_path,
  hemi,
  fwhm,
  FS_HOME,
  fs_template = "fsaverage",
  method = c("mcz", "rft"),
  cwp_thr = 0.025,
  mcz_thr = 30,
  csd_sign = "abs",
  full_surfcluster_output = FALSE,
  mask = NULL,
  verbose = FALSE
)
```

## Arguments

- stack_path:

  : path where this term's p values are stored and where results are
  generated.

- hemi:

  : hemisphere.

- fwhm:

  : full-width half maximum estimate of data smoothness.

- FS_HOME:

  : FreeSurfer directory, i.e. `$FREESURFER_HOME`

- fs_template:

  : (default = "fsaverage") data template.

- method:

  : (default = "mcz") how the cluster-wise p-values are obtained:

  - `"mcz"`: FreeSurfer's pre-computed **M**onte **C**arlo
    **Z**-simulation tables (`--csd`). Only available for templates that
    ship Cluster Simulation Data, i.e. `fsaverage` (see Details).

  - `"rft"`: closed-form Gaussian **r**andom **f**ield **t**heory
    (`--fwhm`). Needs no simulation tables, so it works at any
    `fs_template`.

- cwp_thr:

  : (default = 0.025, when both hemispheres are ran, else 0.05) the
  cluster-wise p-value threshold on top of all corrections. Set to `0`
  to report every cluster without pruning.

- mcz_thr:

  : (default = 30) the cluster-forming threshold, expressed as \\-10
  \times \log\_{10}(p)\\. For `method = "mcz"` any of the following are
  accepted (equivalent values separated by `/`):

  - 13 / 1.3 / 0.05,

  - 20 / 2.0 / 0.01, . \* 23 / 2.3 / 0.005,

  - 30 / 3.0 / 0.001, \\ default

  - 33 / 3.3 / 0.0005,

  - 40 / 4.0 / 0.0001.

  For `method = "rft"` the threshold is continuous, so any value is
  accepted.

- csd_sign:

  : (default = "abs") one of `"abs"`, `"pos"` or `"neg"`.

- full_surfcluster_output:

  : (default = FALSE) whether to save additional files: `.cluster.mgh`:
  a map of cluster-wise significances files: `.voxel.mgh`: a map of
  corrected voxel-wise significance (only for `method = "mcz"`, see
  Details) files: `.ocn.annot`: output clusters as an annotation files:
  `.masked.mgh`: input with non-clusters set to 0

- mask:

  : apply a mask (default = cortical mask + excluding problematic
  vertices)

- verbose:

  : (default = FALSE) verbosity.

## Details

Both methods call the same FreeSurfer tool and write the same set of
output files; only the null distribution of the cluster size differs.
The file names carry an infix that identifies the method (`cache` for
`"mcz"`, FreeSurfer's own convention for the cached simulations, and
`grf` for `"rft"`) so that results from both can coexist in a single
output directory.

`method = "mcz"` needs a `mc-z.csd` table for the exact combination of
template, hemisphere, smoothness and threshold. FreeSurfer only
distributes these for `fsaverage`; for any other template this function
emits a message and returns `NULL` (unless you generate the tables
yourself with `mri_glmfit --sim`). `method = "rft"` has no such
requirement.

Note that `--vwsig` (the corrected vertex-wise significance map) is only
available with `--csd`, so it is silently skipped when `method = "rft"`
and `full_surfcluster_output = TRUE`.
