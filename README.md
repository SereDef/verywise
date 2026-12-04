
# **`verywise`** <a href="https://seredef.github.io/verywise/"><img src="man/figures/logo.png" align="right" height="139" alt="verywise website" /></a>

### vertex-wise, whole-brain linear mixed models

<!-- badges: start -->

[![Lifecycle:
stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
[![Codecov test
coverage](https://codecov.io/gh/SereDef/verywise/graph/badge.svg)](https://app.codecov.io/gh/SereDef/verywise)
[![R-CMD-check](https://github.com/SereDef/verywise/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/SereDef/verywise/actions/workflows/R-CMD-check.yaml)
[![DOI](https://zenodo.org/badge/829478601.svg)](https://doi.org/10.5281/zenodo.18496336)
<!-- badges: end -->

`verywise` is flexible, user-friendly R tool for fitting statistical
models at **every vertex on a cortical brain surface**.

The package is built to handle complex study designs, such as
**longitudinal** (repeated measures, multi-session)\
and **multi-site** studies (including those where data cannot be shared
due to privacy or other concerns).

#### What you can do

|  | function | use it for |
|----|----|----|
| **Linear mixed models (LMM)** | [`run_vw_lmm()`](https://seredef.github.io/verywise/articles/03-run-vw-lmm.html) | any `lme4` random-effect structure: random slopes, nested or crossed terms |
| ***Fast* LMM** | [`run_vw_fastlmm()`](https://seredef.github.io/verywise/articles/03-run-vw-lmm.html) | the classic `(1 | id)` longitudinal design, solved in closed form |
| **Federated analysis** | [`run_vw_fed_local()` + `run_vw_fed_aggr()`](https://seredef.github.io/verywise/articles/06-run-vw-meta-and-fed.html) | multi-site data that **cannot leave each site**: sites exchange only sufficient statistics, and the result is *identical* to a pooled analysis |
| **Meta-analysis** | [`run_vw_meta()`](https://seredef.github.io/verywise/articles/06-run-vw-meta-and-fed.html) | traditional random-intercept meta-analysis, pooling vertex-wise results across studies |
| **Linear models** | [`run_vw_lm()`](https://seredef.github.io/verywise/articles/08-run-vw-lm.html) | for single-level (cross-sectional) data |

All of these models can be easily and flexibly defined using familiar
**R formulas**.

`verywise` was especially designed for brain surface data pre-processed
with [FreeSurfer](https://surfer.nmr.mgh.harvard.edu/), but can also
handle *voxel*-wise mixed models (`run_voxw_lmm()`).

#### What it handles for you

- **Missing data** and **selection bias** by fitting and pooling across
  *multiply imputed* phenotype data (`mice`, `mi`, `amelia` and friends)
  and/or providing *weighted* parameter estimation (e.g. IPW)
- **Multiple testing correction** via four strategies: cluster-wise FWE
  from FreeSurfer’s Monte Carlo simulations (`"mcz"`) or random field
  theory (`"rft"`), vertex-wise FDR (`"fdr"`), and permutation-based
  threshold-free cluster enhancement(`"tfce"`). See [Choosing a multiple
  testing
  correction](https://seredef.github.io/verywise/articles/09-multiple-testing-correction.html).
- **Scale**: *memory-safe* and *efficient* computation, that can be
  easily run in parallel both locally or on HPC. See [Running multiple
  analyses using SLURM
  arrays](https://seredef.github.io/verywise/articles/04-run-slurm-array.html).
- **Reproducibility**: *parallelization-safe* seeds + record of model
  settings, results and software versions into a readable
  `*model.summary.yml` file

> Requirements: Unix or macOS, R \>= 4.1, and (often) a working
> FreeSurfer installation. See [Installation and system
> requirements](https://seredef.github.io/verywise/articles/00-installation-sys-requirements.html).

### Installation

You can install the development version of `verywise` from
[GitHub](https://github.com/) with:

``` r
# install.packages("pak")
pak::pak("SereDef/verywise")

# or 
# install.packages("devtools")
devtools::install_github("SereDef/verywise")
```

### Example analysis

A longitudinal, multi-site model with cluster-wise correction:

``` r
library(verywise)

# Run the model for the left hemisphere
res <- run_vw_lmm(
  formula = vw_thickness ~ sex * age (1 | id/site), # model formula
  pheno = long_format_data, # an R object, or "path/to/phenotype/data"
  subj_dir = "/path/to/freesurfer/subjects", # neuro-imaging data location
  outp_dir = "/path/to/output", # where to store results
  hemi = "lh", # (default) or "rh"
  n_cores = 4  # parallel processing
)

# Plot the coefficients (only from the clusters that survived correction)
plot_vw_map(
  res_dir = "/path/to/output",
  term = "age", # which effect to show
  measure = "thickness",
  hemi = "both", # or a single "lh" / "rh"
  surface = "pial", # or "inflated"
  threshold = "cws" # cluster-wise significant; or e.g. "fdr < 0.05", "tfce < 0.05"
)
```

That’s it :) results, brain maps, cluster tables and a model summary
land in `outp_dir`.

Your phenotype data should be in **long format** with one column of
relative paths to each FreeSurfer directory — see [Preparing your
data](https://seredef.github.io/verywise/articles/01-format-data.html).

No data of your own (yet)? `simulate_longit_dataset()` makes a complete
toy cohort.

#### Distributed / federated analysis

<img src="man/figures/meta-mega-fed.png" style="width:100.0%" />

If you have data tha is distributed (i.e. cannot be shared across
sites/hospitals/countries) you have two options:

- meta-analyse site specific results with `run_vw_meta()`, or
- run a **federated** analysis, where each site computes sufficient
  statistics locally, and the “aggregating centre” combines them into a
  result that is *identical* to a mega-analysis, without
  participant-level data ever moving.

See [Federated analyses and
meta-analyses](https://seredef.github.io/verywise/articles/06-run-vw-meta-and-fed.html).

### Visualization

To inspect and plot your results interactively using our web
application,
[verywiseWIZard](https://github.com/SereDef/verywise-wizard). You can
run it locally on your laptop or [use the
browser](https://seredef-verywise-wizard.share.connect.posit.cloud/).

Or stay in R with `plot_vw_map()` (brain maps, thresholded by any of the
corrections), and its friends `plot_vw_surf()` (full control) and
`plot_vw_diff()` (differences between two maps).

<figure>
<img src="man/figures/example-brain-map.png" style="width:100.0%"
alt="Eight views of the cortical surface showing a negative association between surface area and ADHD symptoms, with non-significant vertices in grey." />
<figcaption aria-hidden="true">Eight views of the cortical surface
showing a negative association between surface area and ADHD symptoms,
with non-significant vertices in grey.</figcaption>
</figure>

One `plot_vw_map()` call gives you all eight views at once, ready for a
manuscript — or an interactive 3D brain you can rotate and hover over,
vertex by vertex.

See [Extracting and visualizing
results](https://seredef.github.io/verywise/articles/05-visualize-results.html).

### Tutorials and documentation

Full **tutorials** and a function reference live on the [package
website](https://seredef.github.io/verywise/index.html):

- [Get ready, step 1: installation and system
  requirements](https://seredef.github.io/verywise/articles/00-installation-sys-requirements.html)
- [Get ready, step 2: preparing your
  data](https://seredef.github.io/verywise/articles/01-format-data.html)
- [Optional: simulating
  data](https://seredef.github.io/verywise/articles/02-simulate-data.html)
- [Running vertex-wise linear mixed
  models](https://seredef.github.io/verywise/articles/03-run-vw-lmm.html)
- [Running *many* analyses in parallel (on
  SLURM)](https://seredef.github.io/verywise/articles/04-run-slurm-array.html)
- [Extracting and visualizing
  results](https://seredef.github.io/verywise/articles/05-visualize-results.html)
- [Running federated analyses and
  meta-analyses](https://seredef.github.io/verywise/articles/06-run-vw-meta-and-fed.html)
- [Model fit and model
  comparisons](https://seredef.github.io/verywise/articles/07-model-fit-comparison.html)
- [Running vertex-wise linear
  models](https://seredef.github.io/verywise/articles/08-run-vw-lm.html)
- [Choosing a multiple testing
  correction](https://seredef.github.io/verywise/articles/09-multiple-testing-correction.html)

## License and credits

`verywise` is open-source and free to use under the
[Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0.txt). license.

This is a spin-off of the [`QDECR`](https://www.qdecr.com/) package,
which handles linear regression models.

## Contributing

If you spot a bug or you have a question, please let us know on the
[GitHub issues page](https://github.com/SereDef/verywise/issues).

We are always happy to get suggestions, ideas and help!

## Funders

<img src="man/figures/funders.png" align="right" height="100" alt="Funders" />

This work was supported by the *FLAG-ERA* grant
[**Infant2Adult**](https://www.infant2adult.com/home) and by The
Netherlands Organization for Health Research and Development (ZonMw,
grant number 16080606).
