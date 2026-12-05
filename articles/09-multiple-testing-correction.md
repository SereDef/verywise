# Choosing a multiple testing correction

A whole-brain analysis fits one model per vertex. At `fsaverage`
resolution that is 163,842 tests per hemisphere, so at an uncorrected
$`\alpha`$ = 0.05 you would expect thousands of “significant” vertices
in pure noise. Correcting for that is not optional.

`verywise` offers 4 strategies through the `mtc` argument: each strategy
differs in what they promise, what they assume, and what you are allowed
to say about the result.

|  | unit of inference | error rate | null distribution | main assumption |
|----|----|----|----|----|
| **`"mcz"`** | cluster | FWE | Monte Carlo simulation of a smooth Gaussian field | smoothness matches the simulated FWHM, and is uniform |
| **`"rft"`** | cluster | FWE | closed-form Gaussian random field theory | high threshold, sufficient and uniform smoothness |
| **`"fdr"`** | vertex | FDR | parametric, per vertex | p-values are valid |
| **`"tfce"`** | vertex | FWE | permutation of your own data | observations are exchangeable under the null |

### FWE vs. FDR: different promises

**Family-wise error** (FWE) bounds the probability of *even one* false
positive anywhere in the map.

**False discovery rate** (FDR) bounds the *expected proportion* of false
positives among the vertices you declare significant. If you report 100
vertices at FDR 0.05, you expect about 5 of them to be wrong.

FDR is more sensitive, and it gives you vertex-level statements, but it
does not let you say “this map probably contains no false positives at
all”.

### Cluster vs. vertex-level findings

Repeat after me: *clusters do not localize*. This one is easy to
overlook.

A significant `"mcz"` or `"rft"` cluster licenses only the claim: “there
is some signal *somewhere* in this blob”. It does not say which vertex,
and with a liberal cluster-forming threshold a blob can span several
anatomical regions, at which point the claim carries very little
information (Woo, Krishnan & Wager, 2014).

That is why `mcz_thr = 30` (p \< 0.001) is set as default here rather
than something more permissive.

It is also the reason `"tfce"` exists: it is the only option that gives
you vertex-level localization *and* family-wise control.

## How to use different corrections

You can generally use the `mtc` argument to request one *or more*
corrections. Simply supply a vector
(e.g. `mtc = c("mcz", "rft", "fdr")`), to compute several corrections in
one run and compare their output maps.

Note, however that not every analysis function offers all strategies:

| function | model | `mtc` options | default |
|----|----|----|----|
| [`run_vw_lm`](https://seredef.github.io/verywise/articles/08-run-vw-lm.md) | single-level linear model | `"mcz"`, `"rft"`, `"fdr"`, `"tfce"` | `"mcz"` |
| [`run_vw_lmm`](https://seredef.github.io/verywise/articles/03-run-vw-lmm.md) | linear mixed model, any `lme4` structure | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
| `run_vw_fastlmm` | linear mixed model with 1 random intercept, closed form | `"mcz"`, `"rft"`, `"fdr"`, `"tfce"` | `"mcz"` |
| `run_vw_slowlmm` | linear mixed model, no template refit | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
| [`run_vw_meta`](https://seredef.github.io/verywise/articles/06-run-vw-meta-and-fed.md) | random-effects meta-analysis | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
| [`run_vw_fed_aggr`](https://seredef.github.io/verywise/articles/06-run-vw-meta-and-fed.md) | federated / distributed linear mixed model | `"fdr"` only | `"fdr"` |
| `run_voxw_lmm` | voxel-wise linear mixed model | `"fdr"` only — no `mtc` argument | `"fdr"` |

Three things to take from this table.

**`"tfce"` needs a model solved in closed form.** Only `run_vw_lm` and
`run_vw_fastlmm` can produce a permutation null at a sensible cost — see
[below](#which-models-can-be-permuted).

**`"mcz"` is the default almost everywhere, but it is not always
usable.** It depends on simulation tables that FreeSurfer only ships for
`fsaverage`, so at a lower-resolution template it cannot run and `"rft"`
is used instead — see [below](#mcz-fallback).

**Two pipelines offer `"fdr"` only, for different reasons.**
`run_voxw_lmm` works on volumes, and the cluster-wise machinery here is
surface-based (`mris_fwhm` and `mri_surfcluster`), so it applies FDR and
takes no `mtc` argument at all. `run_vw_fed_aggr` never sees
individual-level data: each site sends only sufficient statistics
($`X'X`$, $`X'Y`$, $`Y'Y`$ and group sums), which leaves no residuals to
estimate a smoothness from and nothing to permute. Both would need work
beyond the aggregation step itself; see
`vignette("06-run-vw-meta-and-fed")`.

## `"mcz"` — FreeSurfer Monte Carlo simulations

The default. Cluster-extent inference, where the null distribution of
cluster size comes from FreeSurfer’s pre-computed simulations of smooth
Gaussian noise on the cortical surface (Hagler, Saygin & Sereno, 2006;
Greve & Fischl, 2018).

``` r

run_vw_lm(..., mtc = "mcz", mcz_thr = 30, cwp_thr = 0.025)
```

- `mcz_thr` is the cluster-forming threshold as $`-10 \log_{10}(p)`$, so
  `30` means p \< 0.001. Only the values FreeSurfer ships tables for are
  accepted.
- `cwp_thr` is the cluster-wise p-value threshold. Use `0.025` when you
  analyze both hemispheres (a Bonferroni correction for the two tests).
  Anything in \[0, 0.05\] is accepted; `0` reports every cluster,
  unpruned.
- **Needs the simulation tables, which FreeSurfer only distributes for
  `fsaverage`.** At any other template it falls back to `"rft"`, see
  below.
- Outputs are saved in
  `<hemi>.<measure>.stack<i>.cache.th30.abs.sig.mgh` (`cache` is
  FreeSurfer’s own name for the cached simulations). See [Output
  files](#output-files).

### When there is no simulation table

The tables live under
`$FREESURFER_HOME/average/mult-comp-cor/<fs_template>/<hemi>/cortex/fwhmNN/<sign>/thNN/mc-z.csd`,
and FreeSurfer ships them for `fsaverage` only (at integer FWHM 1-30 and
the six thresholds above). So a run at `fsaverage5`, or at a smoothness
outside that range, has nothing to look up.

Rather than quietly skipping the correction you asked for, `verywise`
**substitutes `"rft"`**, which needs no tables and answers the same
cluster-level question. You get a message when it happens:

    ! No Monte Carlo simulation table for fsaverage5 at smoothness 7, so "mcz"
      cannot run.
    i Looked for '.../fsaverage5/lh/cortex/fwhm07/abs/th30/mc-z.csd'
    > Using "rft" instead: it derives the same cluster-wise correction from the
      estimated smoothness and needs no tables. Results are written as '*.grf.*'
      and reported under `rft`.

and the substitution is visible afterwards in three places: the
container returned is named `rft_clust` rather than `mcz_clust`, the
files carry the `grf` infix rather than `cache`, and
`<hemi>.<measure>.model.summary.yml` lists under
`multiple_testing_correction` the corrections that were *actually*
applied. There is no argument to opt out: asking for `"mcz"` means
asking for cluster-wise FWE control, and this is how that request gets
honoured.

If you would rather have MCZ specifically, pre-compute the tables for
your template with FreeSurfer’s `csdbase`/`mri_mcsim` and drop them in
the path above; the lookup will find them.

## `"rft"` — random field theory

The same cluster-level inference, but the null distribution of cluster
size is derived analytically from the estimated smoothness (Worsley et
al., 1996) rather than simulated.

``` r

# Works at fsaverage5, where "mcz" cannot
run_vw_lm(..., fs_template = "fsaverage5", mtc = "rft")
```

The practical difference is portability:

- It is the only cluster-wise correction (readily) available when you
  downsample for speed.
- `mcz_thr` becomes continuous, so any threshold in \[10, 50\] is
  allowed — it is passed straight to `mri_surfcluster --thmin`, which
  does not need it to be one of the simulated values.
- Outputs are saved in `<hemi>.<measure>.stack<i>.grf.th30.abs.sig.mgh`,
  i.e. the same names `"mcz"` uses with `grf` in place of `cache`, so
  both can sit in one output directory. See [Output
  files](#output-files).

> RFT is a **convenience and portability** win over `"mcz"`, not an
> accuracy one: both assume Gaussianity and *stationary* (uniform)
> smoothness. Cortical surfaces are not stationary. Also, the
> approximation is known to run **anti-conservative at low smoothness**,
> so if `mris_fwhm` reports a small FWHM, treat RFT clusters with more
> suspicion than MCZ ones.

## `"fdr"` — false discovery rate

Benjamini-Hochberg (Benjamini & Hochberg, 1995), applied across all
analysed vertices.

``` r

run_vw_lm(..., mtc = "fdr")
```

- Needs nothing external: no FreeSurfer, no smoothness estimate.
- Works at every `fs_template`.
- Writes `<hemi>.<measure>.stack<i>.fdr.mgh`, which you can threshold
  directly.

Reach for it when you want vertex-level results and can live with the
FDR guarantee, or as a cheap sanity check alongside something stricter.

## `"tfce"` — threshold-free cluster enhancement

Every cluster-extent method forces you to pick one cluster-forming
threshold, and then shows you only what survives it. TFCE (Smith &
Nichols, 2009) removes that choice: it integrates cluster support over
*all* thresholds, so a vertex earns credit for sitting in a large
cluster at a low threshold **or** a small cluster at a high one.

``` math
TFCE(v) = \int e(h)^E \, h^H \, dh
```

where $`e(h)`$ is the size of the cluster containing vertex $`v`$ at
height $`h`$.

How to use it:

``` r

run_vw_lm(
  formula = vw_thickness ~ age + sex + site,
  ...,
  mtc = c("mcz", "tfce"),
  tfce_control = vw_tfce_control(terms = "age", nperm = 1000)
)
```

What you get:

- **Vertex-level localisation with FWE control.** You can point at a
  vertex, which `"mcz"` and `"rft"` do not let you do.
- **Sensitivity to broad, weak effects.** If a real effect is spatially
  extensive but never crosses the cluster-forming threshold,
  cluster-extent methods find *nothing at all*. This is the gap TFCE
  fills.
- **A null from your data, not from an assumed field.** This matters:
  parametric cluster inference has been shown to inflate the family-wise
  error rate substantially in some settings, while permutation stayed at
  the nominal level (Eklund, Nichols & Knutsson, 2016; Hayasaka &
  Nichols, 2003).

What you pay:

This thing takes time. Unlike the other corrections, TFCE costs a **full
permutation run per term**, so `verywise` does not do it for all terms
by default. Name the ones you care about:

``` r

vw_tfce_control(terms = c("age", "sexMale"))
```

The names are the model terms as they appear in the `stack_names.txt`
output file, which means design-matrix columns (aka a three-level factor
contributes two terms (`educationMid`, `educationHigh`), not one).

### Other settings

``` r

vw_tfce_control(
  terms   = "age",  # required: which term(s) to correct
  nperm   = 1000,   # permutations per term
  tail    = 2,      # 2 = two-sided, 1 / -1 = one-sided
  E       = 1,      # cluster-extent exponent
  H       = 2,      # height exponent
  n_steps = 100,    # integration steps
  p       = 0.05,   # FWE threshold for the output cluster map
  perm_type = "within_between"   # mixed models only, see below
)
```

`nperm` sets a floor on the p-values you can observe: with `nperm`
permutations the smallest possible p-value is $`1/(nperm+1)`$. So
`nperm = 1000` resolves p = 0.05 comfortably, while `nperm = 20` cannot
([`vw_tfce_control()`](https://seredef.github.io/verywise/reference/vw_tfce_control.md)
warns if you ask for the impossible).

The defaults `E = 1, H = 2` are the convention for surface
(2-dimensional) data, as opposed to `E = 0.5, H = 2` for 3-dimensional
volumes.

### Re-thresholding without re-permuting

The permutation null is saved, so changing the threshold is instant:

``` r

vw_tfce_threshold(
  res_dir = "/path/to/output",
  hemi = "lh", measure = "thickness", term = "age",
  p = 0.01
)
```

Only the cluster map depends on `p`. The TFCE statistic and its
corrected p-value per vertex are properties of the permutation null, not
of the threshold.

### Runtime

Two stages: solving the permuted models, and enhancing the permuted
maps. Both parallelize over `n_cores`. Measured per term at
`nperm = 1000`, single core:

| `fs_template` | vertices | enhancing the maps |
|---------------|----------|--------------------|
| `fsaverage5`  | 10,242   | ~8 min             |
| `fsaverage6`  | 40,962   | ~24 min            |
| `fsaverage`   | 163,842  | ~1.6 h             |

So TFCE is cheap while you are tuning a model at `fsaverage5` or
`fsaverage6`, and an overnight-ish job at full resolution. Model fitting
adds roughly 5-25 minutes per term depending on sample size.

One extra, one-off cost on the **first** TFCE run at a given template:
TFCE needs to know which vertices are neighbours, and that mesh topology
is read from the FreeSurfer surface file (a few seconds at `fsaverage`,
which has ~327k triangles). The result depends only on the template and
hemisphere, never on your data, so it is cached under

``` r

tools::R_user_dir("verywise", "cache")
```

and later runs — including later R sessions — read the cache instead. It
is safe to delete at any time; it will just be rebuilt. Reading
FreeSurfer’s binary surface format uses the suggested
`freesurferformats` package, except at `fsaverage3`, whose edge list
ships with `verywise`. See
[`?vw_mesh_edges`](https://seredef.github.io/verywise/reference/vw_mesh_edges.md).

### Which models can be permuted

TFCE needs a permutation null, which means refitting the whole statistic
map hundreds of times. That is affordable only where the model is solved
in closed form and vectorized over vertices:

- **`run_vw_lm`** — a single-level model. Because `H X = I`, the
  nuisance fitted values drop out of the permuted coefficient entirely,
  so *all* permutations collapse into a couple of matrix products per
  chunk of vertices.
- **`run_vw_fastlmm`** — one random intercept. The marginal covariance
  is block diagonal, so the fit at a given variance ratio also reduces
  to matrix products.

`run_vw_lmm` and `run_vw_slowlmm` call
[`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) once per
vertex, so the same null would mean hundreds of thousands of optimizer
runs per permutation. They raise an error pointing at `run_vw_fastlmm`.

#### Repeated measures are not freely exchangeable

A permutation test assumes that, under the null, the observations can be
relabelled without changing the distribution. Two scans of the same
participant are correlated, so swapping one of them with a scan of a
*different* participant changes the covariance structure and inflates
the error rate.

`run_vw_fastlmm` handles this with **restricted permutation**: it only
makes moves that preserve the dependence its grouping factor induces
(Winkler et al., 2014).

``` r

vw_tfce_control(terms = "age", perm_type = "within_between")
```

| `perm_type` | what it shuffles |
|----|----|
| `"within_between"` (default) | reorders observations inside each participant, then swaps whole participants |
| `"within"` | only reorders inside each participant |
| `"between"` | only swaps whole participants, keeping their internal order |
| `"free"` | unrestricted — only valid when there is no clustering |

Whole participants are only ever exchanged with participants who have
the **same number of observations**, since blocks of different sizes are
not exchangeable. A participant whose number of visits is unique
therefore stays in place under `"between"` (its own observations are
still reordered under `"within_between"`).

#### One approximation worth knowing about

For the mixed model the variance ratio is estimated once, from the real
data, and then held fixed across permutations rather than re-estimated
inside each one. The null hypothesis concerns the fixed effect, so the
covariance structure is a nuisance parameter: conditioning on its
estimate is both standard in permutation testing and what keeps the cost
manageable.

## Output files, and how to read them

Every correction writes its own files, so a run with
`mtc = c("mcz", "rft", "fdr", "tfce")` leaves four sets side by side and
you can compare them without re-running anything. The naming is always

    <hemi>.<measure>.stack<i>.<what>.mgh

where `stack<i>` is the model term, numbered as in `stack_names.txt`.
(The exception is `run_vw_meta`, which estimates a single term and names
it directly: `lh.area.age.coef.mgh`.)

### Always written

| what | file | how to read it |
|----|----|----|
| coefficient | `...stack<i>.coef.mgh` | the effect size — the map you plot |
| standard error | `...stack<i>.se.mgh` |  |
| uncorrected p | `...stack<i>.p.mgh` | *before* correction; not for reporting |
| uncorrected p, $`-\log_{10}`$ | `...stack<i>.-log10p.mgh` | the same map, FreeView-style. This is also what the cluster-wise corrections take as *input* |

### `"fdr"`

| what       | file                  | how to read it                       |
|------------|-----------------------|--------------------------------------|
| adjusted p | `...stack<i>.fdr.mgh` | threshold it directly, e.g. `< 0.05` |

Per-vertex and self-contained: a vertex at 0.04 is a vertex you may
name.

### `"mcz"` and `"rft"`

The two differ only in the infix — `cache` for `"mcz"` (FreeSurfer’s
name for its cached simulations), `grf` for `"rft"`:

| what | file | how to read it |
|----|----|----|
| cluster labels | `...stack<i>.cache.th30.abs.sig.ocn.mgh` | integer labels: `0` = not in a surviving cluster, `1, 2, 3, …` = cluster number, ordered by size |
| cluster table | `...stack<i>.cache.th30.abs.sig.cluster.summary` | one row per surviving cluster: size in mm², peak vertex and its $`-\log_{10} p`$, Talairach coordinates, cluster-wise p-value, and the Desikan-Killiany label of the peak |
|  | `...stack<i>.grf.th30.abs.sig.ocn.mgh` | as above, from random field theory |
|  | `...stack<i>.grf.th30.abs.sig.cluster.summary` | same table; the p-value column is named `GRFCWP` rather than `CWP`, and there are no confidence bounds on it |

`th30` and `abs` in the name record the settings used (`mcz_thr = 30`,
two-sided), so a directory containing runs at two thresholds does not
overwrite itself.

**The `.ocn.mgh` carries no per-vertex significance.** A label on a
vertex means “this vertex belongs to a cluster that survived”, and
nothing more. It does not say the vertex itself is significant, and the
surviving cluster can easily span several anatomical regions. This is
exactly the localisation limit discussed [above](#cluster-vs-vertex):
the unit of inference is the cluster, so the claim you are licensed to
make is about the blob, not its parts.

### `"tfce"`

| what | file | how to read it |
|----|----|----|
| TFCE statistic | `...stack<i>.tfce.mgh` | the enhanced map. A **statistic, not evidence** — see below |
| FWE p | `...stack<i>.tfce_p.mgh` | **this is the one to threshold** |
| FWE p, $`-\log_{10}`$ | `...stack<i>.tfce_-log10p.mgh` | the same, for FreeView-style display |
| max-statistic FWE p | `...stack<i>.maxt_p.mgh` | vertex-wise FWE with no cluster assumptions at all |
| cluster labels | `...stack<i>.tfce.sig.ocn.mgh` | connected components of `tfce_p <= p`, numbered by descending size. Purely a convenience for reporting |
| permutation null | `...stack<i>.tfce.perm.rds` | the saved null distribution; input to [`vw_tfce_threshold()`](https://seredef.github.io/verywise/reference/vw_tfce_threshold.md) |

Four things worth stating, because each is a plausible misreading:

**`.tfce.mgh` is not a p-value, and not comparable between runs.** Its
scale depends on `E`, `H` and `n_steps`, and on the number of
integration steps the observed maximum happened to produce. Do not
threshold it, and do not report it as an effect size. Threshold
`.tfce_p.mgh` and plot `.coef.mgh`.

**`tfce_p` cannot go below $`1/(nperm+1)`$.** With `nperm = 1000` the
floor is 0.000999. A map whose significant vertices all sit at *exactly*
that value is telling you `nperm` was the binding constraint, not that
the effect is overwhelming. Raise `nperm` if you need to resolve
further.

**`maxt_p` vs `tfce_p`.** Both control FWE at the vertex level, from the
same permutations, so reporting both is free. `maxt_p` assumes nothing
whatsoever about spatial structure, which makes it the more conservative
and the more defensible of the two — but also far less sensitive to
effects that are weak and spatially extended, which is precisely the
case TFCE was designed for. If they disagree, the disagreement is
informative: `tfce_p` significant and `maxt_p` not means the evidence is
in the extent, not in any single vertex.

**Only the cluster map depends on the threshold.** The statistic and its
corrected p-value are properties of the permutation null, so
re-thresholding re-reads the saved `.tfce.perm.rds` and rewrites
`.tfce.sig.ocn.mgh` alone:

``` r

vw_tfce_threshold(res_dir, hemi = "lh", measure = "thickness",
                  term = "age", p = 0.01)
```

### Which file the plotting functions read

[`plot_vw_map()`](https://seredef.github.io/verywise/reference/plot_vw_map.md)
always plots `.coef.mgh` and uses the correction only to decide which
vertices to *show*:

``` r

threshold = "cws"          # any *.sig.ocn.mgh present (cluster-wise)
threshold = "cws_mcz"      # specifically *.cache.th30.abs.sig.ocn.mgh
threshold = "cws_rft"      # specifically *.grf.th30.abs.sig.ocn.mgh
threshold = "fdr < 0.05"   # *.fdr.mgh
threshold = "tfce < 0.05"  # *.tfce_p.mgh
```

See [Visualizing
results](https://seredef.github.io/verywise/articles/05-visualize-results.md)
for the full argument.

### And the run’s own record

`<hemi>.<measure>.model.summary.yml` lists, under
`multiple_testing_correction`, the corrections that were actually
applied (not merely requested — see the [`"mcz"`
fallback](#mcz-fallback)), alongside the smoothness estimate, the
thresholds, and per-cluster or per-term summaries. It is the file to
check when you come back to an output directory months later.

## Which should I use?

A short decision guide, in rough order of how often it applies:

1.  **Longitudinal or multi-site data?** If a single random intercept
    describes your clustering (`+ (1 | id)`), use `run_vw_fastlmm`: it
    is far faster than `run_vw_lmm` and the only mixed-model pipeline
    that offers `"tfce"`. For random slopes or nested/crossed effects
    you need `run_vw_lmm`, where the options are `"mcz"`, `"rft"` and
    `"fdr"`.
2.  **Need to name specific vertices or regions?** `"tfce"`, via
    `run_vw_lm` or `run_vw_fastlmm`. It is the only option combining
    localisation with FWE control.
3.  **Expecting a broad, diffuse effect?** `"tfce"`. Cluster-extent
    methods are structurally blind to effects that never cross their
    threshold.
4.  **Downsampling to tune a model?** `"rft"` (cluster-wise) or `"fdr"`,
    since `"mcz"` has no tables below `fsaverage`.
5.  **Want the most sensitive option and can accept the weaker
    guarantee?** `"fdr"`.

And whatever you pick, report it. All settings actually used are written
to `<hemi>.<measure>.model.summary.yml`, including the correction
methods, the smoothness estimate and the thresholds, so the run
documents itself.

## Plotting thresholded maps

The plotting functions take a `threshold` argument that matches these
corrections:

``` r

# Cluster-wise significance, whichever method is present
plot_vw_map(res_dir, measure = "thickness", stack = "age", threshold = "cws")

# ... or a specific method, when a run produced several
plot_vw_map(res_dir, measure = "thickness", stack = "age",
            threshold = "cws_rft")

# Vertex-level thresholds
plot_vw_map(res_dir, measure = "thickness", stack = "age",
            threshold = "fdr < 0.05")

plot_vw_map(res_dir, measure = "thickness", stack = "age",
            threshold = "tfce < 0.05")
```

Note that in every case what gets *plotted* is the coefficient map; the
correction only decides which vertices are shown. See [Output
files](#output-files) for which file each `threshold` reads.

## References

Benjamini, Y. & Hochberg, Y. (1995). Controlling the false discovery
rate: a practical and powerful approach to multiple testing. *Journal of
the Royal Statistical Society B*, 57(1), 289-300.

Eklund, A., Nichols, T.E. & Knutsson, H. (2016). Cluster failure: why
fMRI inferences for spatial extent have inflated false-positive rates.
*PNAS*, 113(28), 7900-7905.

Greve, D.N. & Fischl, B. (2018). False positive rates in surface-based
anatomical analysis. *NeuroImage*, 171, 6-14.

Hagler, D.J., Saygin, A.P. & Sereno, M.I. (2006). Smoothing and cluster
thresholding for cortical surface-based group analysis of fMRI data.
*NeuroImage*, 33(4), 1093-1103.

Hayasaka, S. & Nichols, T.E. (2003). Validating cluster size inference:
random field and permutation methods. *NeuroImage*, 20(4), 2343-2356.

Smith, S.M. & Nichols, T.E. (2009). Threshold-free cluster enhancement:
addressing problems of smoothing, threshold dependence and localisation
in cluster inference. *NeuroImage*, 44(1), 83-98.

Winkler, A.M., Ridgway, G.R., Webster, M.A., Smith, S.M. & Nichols, T.E.
(2014). Permutation inference for the general linear model.
*NeuroImage*, 92, 381-397.

Woo, C.-W., Krishnan, A. & Wager, T.D. (2014). Cluster-extent based
thresholding in fMRI analyses: pitfalls and recommendations.
*NeuroImage*, 91, 412-419.

Worsley, K.J., Marrett, S., Neelin, P., Vandal, A.C., Friston, K.J. &
Evans, A.C. (1996). A unified statistical approach for determining
significant signals in images of cerebral activation. *Human Brain
Mapping*, 4(1), 58-73.
