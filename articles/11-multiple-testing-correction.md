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
| **`"mcz"`** | cluster | FWE | Monte Carlo simulation of a smooth Gaussian field | Gaussian spatial autocorrelation, uniform smoothness, matching the estimated FWHM |
| **`"rft"`** | cluster | FWE | Gaussian random field approximation | as `"mcz"`, plus a high enough threshold and smoothness for the approximation |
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
information ([Woo et al. 2014](#ref-woo2014)).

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
| [`run_vw_lm`](https://seredef.github.io/verywise/articles/05-run-vw-lm.md) | single-level linear model | `"mcz"`, `"rft"`, `"fdr"`, `"tfce"`¹ | `"mcz"` |
| [`run_vw_lmm`](https://seredef.github.io/verywise/articles/03-run-vw-lmm.md) | linear mixed model, any `lme4` structure | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
| [`run_vw_fastlmm`](https://seredef.github.io/verywise/articles/03-run-vw-lmm.html#run-a-vertex-wise-linear-mixed-model) | linear mixed model with 1 random intercept, closed form | `"mcz"`, `"rft"`, `"fdr"`, `"tfce"`¹ | `"mcz"` |
| `run_vw_slowlmm` | linear mixed model, `lmer()` from scratch at every vertex | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
| [`run_vw_meta`](https://seredef.github.io/verywise/articles/07-run-vw-meta-and-fed.md) | random-effects meta-analysis | `"mcz"`, `"rft"`, `"fdr"` | `"mcz"` |
| [`run_vw_fed_aggr`](https://seredef.github.io/verywise/articles/07-run-vw-meta-and-fed.md) | federated / distributed linear mixed model | `"fdr"`; `"mcz"`, `"rft"` only if you supply `fwhm` | `"fdr"` |
| `run_voxw_lmm` | voxel-wise linear mixed model | `"fdr"` only — no `mtc` argument | `"fdr"` |

¹ Not with robust standard errors (`run_vw_lm(se_type = "robust")`) or
participant weights (`run_vw_fastlmm(weights = )`).

Three things to take from this table.

**`"tfce"` needs a model solved in closed form.** Only `run_vw_lm` and
`run_vw_fastlmm` can produce a permutation null at a sensible cost — see
[below](#which-models-can-be-permuted).

**`"mcz"` is the default almost everywhere, but it is not always
usable.** It depends on simulation tables that FreeSurfer only ships for
`fsaverage`, so at a lower-resolution template it cannot run and `"rft"`
is used instead — see [below](#mcz-fallback).

**Two pipelines are (mostly) limited to `"fdr"`, for different
reasons.** `run_voxw_lmm` works on volumes, and the cluster-wise
machinery here is surface-based (`mris_fwhm` and `mri_surfcluster`), so
it applies FDR and takes no `mtc` argument at all. `run_vw_fed_aggr`
never sees individual-level data: each site sends only sufficient
statistics ($`X'X`$, $`X'Y`$, $`Y'Y`$ and group sums), which leaves no
residuals to estimate a smoothness from and nothing to permute. If you
know the smoothness (e.g. from a site’s own analysis), pass it as `fwhm`
to enable `"mcz"` and `"rft"`; see the [federated analysis
article](https://seredef.github.io/verywise/articles/07-run-vw-meta-and-fed.md).

## `"mcz"` — FreeSurfer Monte Carlo simulations

The default. Cluster-extent inference, where the null distribution of
cluster size comes from FreeSurfer’s pre-computed simulations of smooth
Gaussian noise on the cortical surface ([Hagler et al.
2006](#ref-hagler2006); [Greve and Fischl 2018](#ref-greve2018)).

``` r

run_vw_lm(..., mtc = "mcz", mcz_thr = 30, cwp_thr = 0.025)
```

- `mcz_thr` is the cluster-forming threshold as $`-10 \log_{10}(p)`$, so
  `30` means p \< 0.001. Only the values FreeSurfer ships tables for are
  accepted. Which ones are safe depends on your measure, see
  [below](#is-mcz-safe-for-my-measure).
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

### Is `"mcz"` safe for my measure?

Greve and Fischl ([2018](#ref-greve2018)) tested FreeSurfer’s
cluster-wise correction on real data with random group labels, where
nothing should be found. With Monte Carlo simulations the family-wise
error rate was about 10% (instead of 5%) for **thickness**, and 20-30%
for **surface area and volume**, with permutation staying close to the
nominal 5%. A cluster-forming threshold of p \< 0.05 was clearly unsafe
(about 20% even for thickness). The cause is that the spatial
autocorrelation of anatomical data has heavier tails than the Gaussian
shape the simulations assume.

Their recommendations, translated to `verywise` arguments:

| measure | safe settings |
|----|----|
| thickness | `mcz_thr = 30` (p \< 0.001), or `mcz_thr = 23` (p \< 0.005) if the estimated FWHM is above 10 mm |
| volume | as thickness, but prefer `"tfce"` |
| surface area | `"tfce"` if your model allows it; otherwise `mcz_thr = 30` **and** an FWHM above 10 mm |

`"tfce"` builds its null by permuting your own data, so it makes no
assumption about the shape of the spatial autocorrelation. It is
available in `run_vw_lm` and `run_vw_fastlmm`. For the `lme4` pipelines,
consider `run_vw_fastlmm` if a single random intercept describes your
design, or use `mcz_thr = 40` (p \< 0.0001). Their study used 20
participants per analysis; the estimated FWHM of your run is in the
model summary.

### When there is no simulation table

The tables live under
`$FREESURFER_HOME/average/mult-comp-cor/<fs_template>/<hemi>/cortex/fwhmNN/<sign>/thNN/mc-z.csd`,
and FreeSurfer ships them for `fsaverage` only (at integer FWHM 1-30 and
the six thresholds above). So a run at any other template (including
`fsaverage6`), or at a smoothness outside that range, has nothing to
look up.

Rather than quietly skipping the correction you asked for, `verywise`
**substitutes `"rft"`**, which needs no tables and approximates the same
cluster-level correction. You get a message when it happens:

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
size comes from a Gaussian random field approximation ([Worsley et al.
1996](#ref-worsley1996)), computed by `mri_surfcluster` from the
estimated smoothness, rather than from simulations. Hagler et al.
([2006](#ref-hagler2006)) validated it against Monte Carlo simulations
on the cortical surface.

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
> accuracy one. Both assume Gaussian, stationary (uniform) smoothness,
> which cortical data do not quite have, so the caveats
> [above](#is-mcz-safe-for-my-measure) apply to it too. On top of that
> it is an approximation: with Gaussian data it tends to be conservative
> at low smoothness, while heavy-tailed data push it the other way.

Coarse templates deserve a word of caution. The approximation treats the
surface as continuous, which works when the smoothness spans several
vertices. Average spacing between neighbouring vertices:

| template     | vertices | spacing |
|--------------|----------|---------|
| `fsaverage`  | 163,842  | 0.7 mm  |
| `fsaverage6` | 40,962   | 1.5 mm  |
| `fsaverage5` | 10,242   | 2.9 mm  |
| `fsaverage4` | 2,562    | 5.7 mm  |
| `fsaverage3` | 642      | 10.6 mm |

With a typical FWHM of 10-15 mm, `fsaverage3` and `fsaverage4` are too
coarse for cluster-wise results to mean much: use them to tune a model,
not to report it.

## `"fdr"` — false discovery rate

Benjamini-Hochberg ([Benjamini and Hochberg 1995](#ref-benjamini1995)),
applied per term and per hemisphere, over the vertices of the template’s
**cortex mask**. Using the cortex rather than “the vertices that were
analysed” keeps the number of tests the same across models and samples,
so the adjusted p-values are comparable between runs. Cortex vertices
that could not be analysed count as p = 1, and vertices outside the
cortex (the medial wall) are written as q = 1, i.e. not significant. FDR
is controlled per hemisphere; if you want a single FDR over both, adjust
the two `.p.mgh` maps together yourself.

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
threshold, and then shows you only what survives it. TFCE ([Smith and
Nichols 2009](#ref-smith2009)) removes that choice: it integrates
cluster support over *all* thresholds, so a vertex earns credit for
sitting in a large cluster at a low threshold **or** a small cluster at
a high one.

``` math
TFCE(v) = \int e(h)^E \, h^H \, dh
```

where $`e(h)`$ is the extent of the cluster containing vertex $`v`$ at
height $`h`$. In `verywise` the extent is the **number of vertices** in
the cluster (not its area in mm²). On the `fsaverage` icosahedron
vertices are spread fairly evenly over the sphere, so the two are
roughly proportional. Positive and negative effects are enhanced
separately, and the integral is a sum over `n_steps` heights from 0 to
the map’s maximum (as in PALM).

How to use it:

``` r

run_vw_lm(
  formula = vw_thickness ~ age + sex + site,
  ...,
  mtc = c("mcz", "tfce"),
  tfce_control = tfce_control(terms = "age", nperm = 1000)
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
  the nominal level ([Eklund et al. 2016](#ref-eklund2016); [Hayasaka
  and Nichols 2003](#ref-hayasaka2003); [Greve and Fischl
  2018](#ref-greve2018)).

What you pay:

This thing takes time. Unlike the other corrections, TFCE costs a **full
permutation run per term**, so `verywise` does not do it for all terms
by default. Name the ones you care about:

``` r

tfce_control(terms = c("age", "sexMale"))
```

The names are the model terms as they appear in the `stack_names.txt`
output file, which means design-matrix columns (aka a three-level factor
contributes two terms (`educationMid`, `educationHigh`), not one).

### Other settings

``` r

tfce_control(
  terms   = "age",  # required: which term(s) to correct
  nperm   = 1000,   # permutations per term
  tail    = 2,      # 2 = two-sided, 1 / -1 = one-sided
  E       = 1,      # cluster-extent exponent
  H       = 2,      # height exponent
  n_steps = 100,    # integration steps
  p       = 0.025,  # FWE threshold for the output cluster map (see below)
  perm_type = "within_between"   # mixed models only, see below
)
```

`nperm` sets a floor on the p-values you can observe: with `nperm`
permutations the smallest possible p-value is $`1/(nperm+1)`$([Phipson
and Smyth 2010](#ref-phipson2010)). So `nperm = 1000` resolves p = 0.025
comfortably, while `nperm = 20` cannot
([`tfce_control()`](https://seredef.github.io/verywise/reference/tfce_control.md)
warns if you ask for the impossible).

**Why `p = 0.025`?** Each hemisphere is a separate run with its own
permutation null, so the FWE is controlled per hemisphere. The default
0.025 is the Bonferroni correction for the two hemispheres, which keeps
the whole-brain FWE at or below 0.05 (just like `cwp_thr = 0.025` for
the cluster-wise methods). Use `p = 0.05` if you only analyse one
hemisphere. Only the cluster map uses `p`: the `tfce.p` and `maxt.p`
maps are per-hemisphere FWE p-values, whatever `p` is.

The defaults `E = 1, H = 2` are the convention for surface
(2-dimensional) data, as opposed to `E = 0.5, H = 2` for 3-dimensional
volumes.

### Re-thresholding without re-permuting

Changing the threshold only needs the corrected p-value map
(`.tfce.p.mgh`), so it is instant:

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
[`vw_tfce_threshold()`](https://seredef.github.io/verywise/reference/vw_tfce_threshold.md)
rebuilds the clusters of `tfce.p <= p` and their summary (as in the
model summary, see [below](#run-record)), and with `write = TRUE`
overwrites `.tfce.sig.ocn.mgh`.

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
[`?get_mesh_edges`](https://seredef.github.io/verywise/reference/get_mesh_edges.md).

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
([Winkler et al. 2015](#ref-winkler2015)). Residuals of the reduced
model are permuted, following the Freedman-Lane scheme that `run_vw_lm`
uses too ([Winkler et al. 2014](#ref-winkler2014)).

``` r

tfce_control(terms = "age", perm_type = "within_between")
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
manageable. (To be exact, permuted maps use the variance ratio rounded
to a small set of bins, which makes no practical difference.) For
between-subject terms with very unbalanced numbers of visits, few
whole-participant swaps are possible, so the null distribution is
coarser.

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

The cluster-wise corrections also write a $`-\log_{10} p`$ map
(`...stack<i>.-log10p.mgh`) as their input, and FreeSurfer’s cluster
tables (`.cluster.summary`). Both are deleted at the end of the run: the
cluster tables are copied into the model summary ([below](#run-record)).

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
|  | `...stack<i>.grf.th30.abs.sig.ocn.mgh` | as above, from random field theory |

The table of surviving clusters (size, peak vertex and its region,
cluster-wise p-value) is in the model summary, see [below](#run-record).
With `save_optional_cluster_info = TRUE`, the other outputs of
`mri_surfcluster` are kept too: per term `.sig.cluster.mgh`,
`.sig.masked.mgh`, `.sig.ocn.annot` (and `.sig.voxel.mgh` for `"mcz"`),
and once per run `finalMask.mgh` and `inputMask.mgh`.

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

Only for the terms named in `tfce_control(terms = )`:

| what | file | how to read it |
|----|----|----|
| FWE p | `...stack<i>.tfce.p.mgh` | **this is the one to threshold** |
| max-statistic FWE p | `...stack<i>.maxt.p.mgh` | vertex-wise FWE with no cluster assumptions at all |
| cluster labels | `...stack<i>.tfce.sig.ocn.mgh` | connected components of `tfce.p <= p`, numbered by descending size |
| permutation null | `...stack<i>.tfce.perm.rds` | only with `save_optional_cluster_info = TRUE`: the maximum TFCE and $`|t|`$ of every permutation, e.g. to plot the null distribution |

The TFCE statistic itself is not written. Its scale depends on `E`, `H`,
the step size (the map’s maximum divided by `n_steps`) and the mesh, so
it is not comparable between runs and is not an effect size, and
`tfce.p` already holds everything it says about significance. Threshold
`.tfce.p.mgh` and plot `.coef.mgh`.

Three things worth stating, because each is a plausible misreading:

**`tfce.p` cannot go below $`1/(nperm+1)`$.** With `nperm = 1000` the
floor is 0.000999. A map whose significant vertices all sit at *exactly*
that value is telling you `nperm` was the binding constraint, not that
the effect is overwhelming. Raise `nperm` if you need to resolve
further.

**`maxt.p` vs `tfce.p`.** Both control FWE at the vertex level, from the
same permutations. `maxt.p` assumes nothing whatsoever about spatial
structure, which makes it the more conservative of the two, but also far
less sensitive to effects that are weak and spatially extended, which is
precisely the case TFCE was designed for. Use it *inside* the TFCE
clusters, to see which of their vertices are significant on their own
(the model summary counts them, as `n_maxt_sig`). Using it to *add*
findings outside the TFCE clusters is a second test on the same data, so
the family-wise error over both is no longer `p`: decide on one before
looking, or halve `p` for each.

**Only the cluster map depends on the threshold.** The statistic and its
corrected p-value are properties of the permutation null, so
re-thresholding re-reads `.tfce.p.mgh` and rewrites `.tfce.sig.ocn.mgh`
alone:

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
threshold = "tfce < 0.05"  # *.tfce.p.mgh
threshold = "maxt < 0.05"  # *.maxt.p.mgh
```

See [Visualizing
results](https://seredef.github.io/verywise/articles/09-visualize-results.md)
for the full argument.

### And the run’s own record

`<hemi>.<measure>.model.summary.yml` is the file to check when you come
back to an output directory months later. Three of its fields are about
multiple testing:

- `multiple_testing_correction`: the corrections that were actually
  applied (not merely requested — see the [`"mcz"`
  fallback](#mcz-fallback)).
- `cluster_correction`: the settings of each cluster-forming correction
  that ran, one entry per method: `mcz` and `rft` (`fwhm`,
  `cluster_forming_threshold`, `cwp_threshold`), `tfce` (`terms`,
  `nperm`, `tail`, `E`, `H`, `n_steps`, `p_threshold`).
- `results`: one entry per model term, with the range of its
  coefficients (`coef_summary`) and, for each cluster-forming correction
  that ran on the term, the number of clusters (`n_<method>_clusters`)
  and, if there are any, one row per cluster
  (`<method>_cluster_summary`). TFCE only appears under the terms it
  corrected.

For example, with `mtc = c("rft", "fdr", "tfce")` and
`tfce_control(terms = "age")`:

``` yaml
multiple_testing_correction: [rft, fdr, tfce]
results:
  sexMale:
    coef_summary: {min: -0.35, median: -0.002, max: 0.39}
    n_rft_clusters: 0
  age:
    coef_summary: {min: -0.057, median: -0.030, max: 0.020}
    n_rft_clusters: 0
    n_tfce_clusters: 1
    tfce_cluster_summary:
    - cluster_id: 1
      cluster_size: 41
      cluster_p: 0.004
      peak_id: 259
      n_maxt_sig: 3
      min_coef: -0.057
      median_coef: -0.041
      max_coef: -0.029
cluster_correction:
  rft: {fwhm: 6.3, cluster_forming_threshold: 30, cwp_threshold: 0.025}
  tfce: {terms: age, nperm: 1000, tail: 2, E: 1, H: 2, n_steps: 100, p_threshold: 0.025}
```

The cluster rows of `"mcz"` and `"rft"` come from FreeSurfer’s
`mri_surfcluster`: `cluster_size` (vertices), `cluster_area` (mm²),
`cluster_p` (cluster-wise p), `peak_id` and `peak_ROI` (the vertex with
the largest statistic, and its Desikan-Killiany region), and the range
of the coefficients in the cluster. The TFCE rows have `cluster_size`,
`cluster_p` (the smallest `tfce.p` in the cluster), `peak_id` (the
vertex with the largest $`|t|`$, the same definition), `n_maxt_sig` (how
many vertices of the cluster have `maxt.p <= p`, i.e. are significant on
their own) and the coefficient range. `"fdr"` forms no clusters, so it
adds nothing here.

`peak_id` is numbered from 0 for every method, as FreeSurfer and
FreeView number vertices. To look the peak up in a map loaded into R,
add 1: `load_mgh(".../lh.thickness.stack2.coef.mgh")[peak_id + 1]`.

## Smoothness for mixed models

`"mcz"` and `"rft"` need the smoothness (FWHM) of the noise behind your
statistic, which `verywise` estimates from the model residuals with
`mris_fwhm`. For mixed models there are two kinds of noise: a
participant’s stable, person-specific anatomy (smooth, spread over large
areas) and the visit-to-visit noise (much less smooth).

- A **between-subject** term (e.g. sex) is estimated by comparing
  people, so both kinds of noise drive it.
- A **within-subject** term (e.g. change with age) is estimated by
  comparing visits of the same person, so the stable part cancels out.

Smoothness is estimated once per model, so one choice has to serve all
terms. `verywise` uses the **marginal** residuals ($`y - X\hat\beta`$,
i.e. without subtracting the random effects): right for between-subject
terms, and an overestimate of the smoothness for within-subject terms.
Overestimating the smoothness asks for larger clusters, so it is
conservative. (The alternative, conditional residuals, would
underestimate the smoothness for between-subject terms and make clusters
look more surprising than they are.)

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
4.  **Surface area or volume?** `"tfce"` where available, otherwise a
    strict cluster-forming threshold ([see
    above](#is-mcz-safe-for-my-measure)).
5.  **Downsampling to tune a model?** `"rft"` (cluster-wise) or `"fdr"`,
    since `"mcz"` has no tables below `fsaverage`.
6.  **Want the most sensitive option and can accept the weaker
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
plot_vw_map(res_dir, measure = "thickness", term = "age", threshold = "cws")

# ... or a specific method, when a run produced several
plot_vw_map(res_dir, measure = "thickness", term = "age",
            threshold = "cws_rft")

# Vertex-level thresholds
plot_vw_map(res_dir, measure = "thickness", term = "age",
            threshold = "fdr < 0.05")

plot_vw_map(res_dir, measure = "thickness", term = "age",
            threshold = "tfce < 0.05")
```

Note that in every case what gets *plotted* is the coefficient map; the
correction only decides which vertices are shown. See [Output
files](#output-files) for which file each `threshold` reads.

## References

Benjamini, Yoav, and Yosef Hochberg. 1995. “Controlling the False
Discovery Rate: A Practical and Powerful Approach to Multiple Testing.”
*Journal of the Royal Statistical Society: Series B (Methodological)* 57
(1): 289–300. <https://doi.org/10.1111/j.2517-6161.1995.tb02031.x>.

Eklund, Anders, Thomas E. Nichols, and Hans Knutsson. 2016. “Cluster
Failure: Why fMRI Inferences for Spatial Extent Have Inflated
False-Positive Rates.” *Proceedings of the National Academy of Sciences*
113 (28): 7900–7905. <https://doi.org/10.1073/pnas.1602413113>.

Greve, Douglas N., and Bruce Fischl. 2018. “False Positive Rates in
Surface-Based Anatomical Analysis.” *NeuroImage* 171: 6–14.
<https://doi.org/10.1016/j.neuroimage.2017.12.072>.

Hagler, Donald J., Ayse Pinar Saygin, and Martin I. Sereno. 2006.
“Smoothing and Cluster Thresholding for Cortical Surface-Based Group
Analysis of fMRI Data.” *NeuroImage* 33 (4): 1093–103.
<https://doi.org/10.1016/j.neuroimage.2006.07.036>.

Hayasaka, Satoru, and Thomas E. Nichols. 2003. “Validating Cluster Size
Inference: Random Field and Permutation Methods.” *NeuroImage* 20 (4):
2343–56. <https://doi.org/10.1016/j.neuroimage.2003.08.003>.

Phipson, Belinda, and Gordon K. Smyth. 2010. “Permutation P-Values
Should Never Be Zero: Calculating Exact P-Values When Permutations Are
Randomly Drawn.” *Statistical Applications in Genetics and Molecular
Biology* 9 (1): Article 39. <https://doi.org/10.2202/1544-6115.1585>.

Smith, Stephen M., and Thomas E. Nichols. 2009. “Threshold-Free Cluster
Enhancement: Addressing Problems of Smoothing, Threshold Dependence and
Localisation in Cluster Inference.” *NeuroImage* 44 (1): 83–98.
<https://doi.org/10.1016/j.neuroimage.2008.03.061>.

Winkler, Anderson M., Gerard R. Ridgway, Matthew A. Webster, Stephen M.
Smith, and Thomas E. Nichols. 2014. “Permutation Inference for the
General Linear Model.” *NeuroImage* 92: 381–97.
<https://doi.org/10.1016/j.neuroimage.2014.01.060>.

Winkler, Anderson M., Matthew A. Webster, Diego Vidaurre, Thomas E.
Nichols, and Stephen M. Smith. 2015. “Multi-Level Block Permutation.”
*NeuroImage* 123: 253–68.
<https://doi.org/10.1016/j.neuroimage.2015.05.092>.

Woo, Choong-Wan, Anjali Krishnan, and Tor D. Wager. 2014.
“Cluster-Extent Based Thresholding in fMRI Analyses: Pitfalls and
Recommendations.” *NeuroImage* 91: 412–19.
<https://doi.org/10.1016/j.neuroimage.2013.12.058>.

Worsley, Keith J., Sean Marrett, Peter Neelin, Alain C. Vandal, Karl J.
Friston, and Alan C. Evans. 1996. “A Unified Statistical Approach for
Determining Significant Signals in Images of Cerebral Activation.”
*Human Brain Mapping* 4 (1): 58–73.
<https://doi.org/10.1002/(SICI)1097-0193(1996)4:1%3C58::AID-HBM4%3E3.0.CO;2-O>.
