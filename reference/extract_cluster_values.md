# Extract each observation's average value in every significant cluster

For follow-up analyses of the significant clusters of one term: for
every observation (every row of the super-subject matrix, i.e. every
participant and time point), the mean (or median) of the brain measure
over the vertices of each cluster. These are the observations' own data,
not model estimates, so they can go into any further model, plot or
table.

## Usage

``` r
extract_cluster_values(
  ss_dir,
  res_dir,
  term,
  measure,
  hemi,
  mtc = c("mcz", "rft", "tfce"),
  mcz_thr = 30,
  fun = c("mean", "median")
)
```

## Arguments

- ss_dir:

  Directory containing the super-subject matrix (the `save_ss` folder of
  the run).

- res_dir:

  Directory containing the results of the run (its `outp_dir`), with
  `stack_names.txt` and the cluster maps.

- term:

  The model term whose clusters are used, as in `stack_names.txt`.

- measure:

  The brain measure (e.g. `"thickness"`, `"area"`).

- hemi:

  The hemisphere: `"lh"` or `"rh"`.

- mtc:

  Which multiple testing correction produced the clusters: `"mcz"`
  (Monte Carlo simulation, default), `"rft"` (random field theory) or
  `"tfce"`.

- mcz_thr:

  The cluster-forming threshold used in the analysis (ignored for
  `"tfce"`). Default: `30`.

- fun:

  How to summarise the vertices of a cluster: `"mean"` (default) or
  `"median"`.

## Value

A data frame with one row per observation: `folder_id`, then one column
per cluster, named `<fun>_<hemi>_<measure>_<stack>_cluster<k>`. `NULL`
(with a message) when the term has no significant cluster.

## Examples

``` r
if (FALSE) { # dir.exists("path/to/ss_dir")
vals <- extract_cluster_values(
  ss_dir = "path/to/ss_dir",
  res_dir = "path/to/res_dir",
  term = "age",
  measure = "thickness",
  hemi = "lh"
)
}
```
