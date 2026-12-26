# verywise: vertex-wise statistical analysis of neuroimaging data

Fits a statistical model at every vertex (or voxel) of the brain, for
data pre-processed with FreeSurfer. Longitudinal and multi-site designs
are supported through linear mixed models, meta-analysis and federated
analysis, as is multiply imputed phenotype data.

## Where to start

- Analyses:
  [`run_vw_lm()`](https://seredef.github.io/verywise/reference/run_vw_lm.md)
  (single-level linear models),
  [`run_vw_lmm()`](https://seredef.github.io/verywise/reference/run_vw_lmm.md)
  (linear mixed models),
  [`run_vw_fastlmm()`](https://seredef.github.io/verywise/reference/run_vw_fastlmm.md)
  (closed-form random-intercept models),
  [`run_vw_meta()`](https://seredef.github.io/verywise/reference/run_vw_meta.md)
  and
  [`run_vw_fed_local()`](https://seredef.github.io/verywise/reference/run_vw_fed_local.md)
  /
  [`run_vw_fed_aggr()`](https://seredef.github.io/verywise/reference/run_vw_fed_aggr.md)
  (multi-site).

- Inspecting and plotting results:
  [`summarize_results()`](https://seredef.github.io/verywise/reference/summarize_results.md),
  [`extract_cluster_values()`](https://seredef.github.io/verywise/reference/extract_cluster_values.md),
  [`plot_vw_map()`](https://seredef.github.io/verywise/reference/plot_vw_map.md).

- Articles: `vignette("03-run-vw-lmm", package = "verywise")` and the
  website, <https://seredef.github.io/verywise/>.

## See also

Useful links:

- <https://seredef.github.io/verywise/>

- <https://github.com/SereDef/verywise>

- Report bugs at <https://github.com/SereDef/verywise/issues>

## Author

**Maintainer**: Serena Defina <s.defina@erasmusmc.nl>
([ORCID](https://orcid.org/0000-0003-3344-6597))

Authors:

- Serena Defina <s.defina@erasmusmc.nl>
  ([ORCID](https://orcid.org/0000-0003-3344-6597))

Other contributors:

- Sander Lamballais <s.lamballaistessensohn@erasmusmc.nl>
  \[contributor\]

- Bing Xu <b.xu@erasmusmc.nl> \[contributor\]

- Annet Dijkzeul <j.dijkzeul@erasmusmc.nl> \[contributor\]

- Ryan Muetzel <r.muetzel@erasmusmc.nl> \[contributor, funder\]
