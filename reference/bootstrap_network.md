# Bootstrap a network estimate

`bootstrap_network()` resamples the cases used to estimate a network,
re-estimates the network on each resample with the same method and
settings, and reports each edge's bootstrap mean, standard deviation,
confidence interval, and p-value, together with a pruned network of
passing edges. It accepts any network from
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
built-in or registered estimators, grouped networks (an `mcml`
included), and mixed window networks from
[`wtna()`](https://pak.dynasite.org/Nestimate/reference/wtna.md).
Resampling draws sequences for transition networks (or actors and
sessions for one-hot data), rows for other networks, and whole actors
when `actor` is set.

Two tests produce the p-value. Under `inference = "stability"`, the test
counts replicates outside a consistency range around the original weight
(default `0.75` to `1.25`), so a significant edge is one that resamples
reproduce within that band. Under `inference = "threshold"`, the test
counts replicates whose absolute weight falls below `edge_threshold`, so
a significant edge stays above it. In both tests, the p-value is
`(count + 1) / (replicates + 1)`, so it can never be `0` and cannot fall
below `1 / (iter + 1)`. Edges with a p-value below `ci_level` stay in
the pruned network. The stability test asks whether a weight is
reproduced within a range, not whether it differs from zero. Because the
stability band scales with the original weight, a weak edge must match
within a narrow range, so read the confidence interval beside the
p-value. Bootstrap measures variation within one sample; use
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
to compare groups.

## Usage

``` r
bootstrap_network(
  x,
  iter = 1000L,
  ci_level = 0.05,
  inference = "stability",
  consistency_range = c(0.75, 1.25),
  edge_threshold = NULL,
  seed = NULL,
  boundary = c("inclusive", "strict"),
  ci_method = c("percentile", "basic"),
  actor = NULL,
  equal_actors = c("none", "mean")
)

# S3 method for class 'net_bootstrap'
print(x, ...)

# S3 method for class 'net_bootstrap'
summary(object, ...)

# S3 method for class 'net_bootstrap_group'
print(x, ...)

# S3 method for class 'net_bootstrap_group'
summary(object, ...)

# S3 method for class 'wtna_boot_mixed'
print(x, ...)

# S3 method for class 'wtna_boot_mixed'
summary(object, ...)

# S3 method for class 'net_bootstrap'
plot(x, ...)

# S3 method for class 'net_bootstrap_group'
plot(x, ...)
```

## Arguments

- x:

  The network to bootstrap, or the result of `bootstrap_network()` for
  [`print()`](https://rdrr.io/r/base/print.html) methods. It accepts a
  network with stored data from
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
  a bare network object (converted first), a grouped network (where
  every network is bootstrapped, including the macro and cluster
  networks of an `mcml`), or a mixed window network (where both
  components are bootstrapped). A `tna` model or `group_tna` is first
  rebuilt from its own sequences, and its `actor` metadata must be
  present when `actor` is requested. A network must contain its data,
  have more than one sequence or a valid one-hot grouping, have at least
  one observed transition for sequence networks, and not be built with
  `level`; anything else stops with an error.

- iter:

  The number of bootstrap replicates to draw, at least `2`. The default
  is `1000L`. Increasing `iter` lowers the smallest possible p-value
  (`1 / (iter + 1)`) and tightens quantile estimates.

- ci_level:

  The significance level between `0` and `1`, with default `0.05`.
  Confidence intervals cover `1 - ci_level`, and an edge counts as
  significant when its p-value is below `ci_level`. Lowering `ci_level`
  demands stronger evidence for significance and widens the intervals.

- inference:

  The test used to compute p-values. `"stability"` (the default) counts
  replicates outside the consistency range around the original weight,
  whereas `"threshold"` counts replicates whose absolute weight is below
  `edge_threshold`. Switching to `"threshold"` tests magnitude against a
  cutoff instead of proportional reproduction.

- consistency_range:

  Two multipliers of the original weight that define the consistency
  band for `inference = "stability"`, defaulting to `c(0.75, 1.25)`. For
  negative weights, the bounds swap so the range still runs from lower
  to upper, and `"threshold"` ignores this argument. Setting
  `"adaptive"` (for relative and frequency networks) computes the lower
  bound as `0.51 + 0.44 * N / (N + 4400)` from the number of transitions
  `N` and mirrors it around `1` for the upper bound. The adaptive band
  narrows as `N` grows: `0.51-1.49` for very few transitions,
  `0.59-1.41` at `1,000`, `0.74-1.26` at `5,000`, `0.87-1.13` at
  `20,000`, approaching `0.95-1.05`. A numeric range wider than the
  adaptive band triggers a recommendation message to use `"adaptive"`.

- edge_threshold:

  The minimum absolute weight a replicate must reach under
  `inference = "threshold"`. The default is `NULL`, which uses the 10th
  percentile of non-zero absolute original weights. `"stability"` does
  not use this argument.

- seed:

  A single number that makes resampling reproducible while leaving the
  session's random stream unchanged. For grouped networks, each network
  uses the same seed unless the groups share one scale
  (`scaling_scope = "all"`), where one stream runs over all groups; for
  mixed window networks, the seed is set once before both components.
  The default is `NULL`.

- boundary:

  Controls whether a replicate landing exactly on a consistency-range
  bound counts as outside under `inference = "stability"`. `"inclusive"`
  (the default) counts boundary hits as outside (`<=` or `>=`), while
  `"strict"` counts only strictly outside values (`<` or `>`).

- ci_method:

  The method used to build confidence intervals for edge weights.
  `"percentile"` (the default) uses empirical bootstrap quantiles
  (Efron), while `"basic"` reflects those quantiles around the observed
  weight as
  `(2 * theta_hat - q_{1 - alpha/2}, 2 * theta_hat - q_{alpha/2})`
  (Davison & Hinkley 1997, eq. 5.6). Basic intervals correct first-order
  bootstrap bias but can fall outside natural weight limits, such as
  below `0` near a boundary.

- actor:

  One or more column names identifying the actor for each sequence
  (outermost first for nested levels, such as `c("Group", "Student")`),
  looked up in metadata or wide sequence data. Supplying `actor`
  resamples whole actors with replacement instead of individual
  sequences, and for nested columns only the outermost level is
  resampled and reported for actor count, ICC, and design effect. The
  default is `NULL` (sequence-level resampling). It applies to fast-path
  transition networks (`"relative"`, `"frequency"`, `"co_occurrence"`),
  and columns must exist, have no missing values, name distinct levels
  nested outermost first with at least two outermost actors, and map one
  actor per sequence.

- equal_actors:

  Controls whether every group in a grouped network is resampled at the
  same actor count. `"none"` (the default) resamples each group's own
  actors, whereas `"mean"` draws as many whole actors with replacement
  in every replicate as the smallest group has. Under `"mean"`,
  intervals describe a common actor count, design-effect references are
  omitted, and the actors are those of `actor`, or of the column the
  network was built with when `actor` is `NULL`. Under `actor_weight`
  they must be the weighting actors. This option applies only to grouped
  networks counted from sequences; a single network or another method
  stops with an error.

- ...:

  Extra arguments ignored by
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html), or forwarded to
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
  and
  [`cograph::plot_net_bootstrap_group()`](https://sonsoles.me/cograph/reference/plot-results.html)
  by [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- object:

  The result of `bootstrap_network()`, passed to
  [`summary()`](https://rdrr.io/r/base/summary.html) methods.

## Value

Returns the bootstrap result.
[`print()`](https://rdrr.io/r/base/print.html) lists up to five
strongest significant edges by absolute bootstrap mean with their
intervals, iterations, significant-to-total edge counts, interval level,
test settings, and (when present) equal-actor counts and outermost
nesting metrics. [`summary()`](https://rdrr.io/r/base/summary.html)
returns the per-edge `summary` table,
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
network with
[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
(it needs the cograph package) and returns `x` invisibly, and
`net_prune(..., method = "bootstrap")` removes non-significant edges.

- `original`: The original network object.

- `mean`, `sd`: Matrices of bootstrap means and standard deviations for
  each edge weight.

- `p_values`: Matrix of bootstrap p-values.

- `significant`: Matrix of original weights where `p_value < ci_level`,
  and `0` elsewhere (including self-loops).

- `ci_lower`, `ci_upper`: Matrices of lower and upper
  confidence-interval bounds.

- `cr_lower`, `cr_upper`: Matrices of consistency-range bounds (used by
  `"stability"` only).

- `summary`: Data frame with one row per non-zero original edge (or
  unordered pair when undirected) and columns `from`, `to`, `weight`,
  `mean`, `sd`, `p_value`, `sig`, `ci_lower`, `ci_upper`, plus
  `cr_lower` and `cr_upper` under `"stability"`.

- `model`: Pruned network object whose weights equal `significant`
  (setting non-significant edges and self-loops to `0`, unlike
  [`net_prune()`](https://pak.dynasite.org/Nestimate/reference/net_prune.md)
  which keeps self-loops).

- `method`, `params`, `iter`, `ci_level`, `inference`, `ci_method`:
  Stored estimation and bootstrap settings.

- `consistency_range`, `edge_threshold`: Stored test settings.

- `actor`, `n_actors`: The `actor` column names (outermost first) and
  outermost actor count, or `NULL` when no actors are resampled.

- `equal_actors`: Present only with `equal_actors = "mean"`, a list
  containing `n_actors` drawn in every replicate of every group.

- `latency_cap`: Present only for latency networks, `"resolved"` if
  re-resolved per replicate or `"held"` if kept fixed.

- `meta`: Drawing defaults for
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html),
  including state colors and latency edge-width rules.

- `clustering`: Present only with `actor` and without `equal_actors`, a
  one-row data frame with `n_sequences`, `n_actors`, `icc`,
  `icc_ci_lower`, `icc_ci_upper`, and `deff_edges`.

- `clustering_edges`: Present only with `actor` and without
  `equal_actors`, a data frame with one row per `summary` edge and
  columns `from`, `to`, `icc`, `sd_actor`, `sd_sequence`, and `deff`.

Grouped networks, an `mcml` included, return a named list of such
results; [`print()`](https://rdrr.io/r/base/print.html) reports
per-group counts, nesting metrics, and shared significant edges when
edge spaces overlap, [`summary()`](https://rdrr.io/r/base/summary.html)
returns the stacked table with a leading `group` column (stored in the
`"summary"` attribute), and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) calls
[`cograph::plot_net_bootstrap_group()`](https://sonsoles.me/cograph/reference/plot-results.html).
Mixed window networks return an object holding `transition` and
`cooccurrence` results, and
[`summary()`](https://rdrr.io/r/base/summary.html) returns a list of
their two tables. [`print()`](https://rdrr.io/r/base/print.html) methods
return their input invisibly.

## Details

### How to read a bootstrap result

Start with the pruned network and the per-edge table together. The
p-value shows whether replicates stayed inside the consistency band or
above the threshold, and the confidence interval shows the plausible
range of the weight.

### Nested data and actor resampling

The two tests and the inclusive boundary rule follow
[`tna::bootstrap()`](https://sonsoles.me/tna/reference/bootstrap.html).
When sequences are nested inside actors (such as sessions in students or
students in teams), setting `actor` resamples whole actors with
replacement so all of an actor's sequences stay together (Davison &
Hinkley, 1997, section 3.8; Field & Welsh, 2007). A replicate can
contain an actor twice or not at all. The number of sequences per
replicate then varies across replicates.

With nested actor columns (`actor = c("Group", "Student")`), every
column is checked, but only the outermost level is resampled. Resampling
inside already drawn clusters would double-count within-cluster
variation and inflate uncertainty. Reporting therefore reflects the
outermost level.

With `actor`, the output also summarizes nesting:

- Intraclass correlation (ICC) measures the share of total variance
  lying between actors (Shrout & Fleiss, 1979), near `0` when nesting is
  weak. It is computed as in
  [`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md).

- Design effect is the ratio of nested-resample variance to independent
  sequence-resample variance (Kish, 1965), both drawn in the same run,
  reported as the median across edges.

Choose `actor` when you want results to generalize beyond the observed
actors rather than only describe their sequences. Even a small ICC can
widen intervals when clusters are large, following Kish's approximation
`1 + (m - 1) * ICC` for clusters of `m` equally informative units. In
one dataset of student sessions, within-student transition correlation
was about `0.01` with roughly `59` transitions per student
(size-weighted mean; Rao-Scott design effect of the transition table
about `1.5`, see
[`mosaic_test()`](https://pak.dynasite.org/Nestimate/reference/mosaic_test.md)),
and the printed sequence-level values were ICC `0.05` and design effect
`1.24`; actor resampling widened intervals by about a quarter and left
`18` significant edges instead of `22`.

### Latency networks

Latency networks resample sequences and recompute edge weights from the
drawn sequences' replies. A percentile cap resolved from replies is
re-resolved in each replicate, whereas a cap in seconds or pooled across
groups stays fixed. A replicate whose resolved cap is `0` seconds stops
resampling; supply the cap in seconds instead. Per-unit caps
(`latency_scope` other than `"global"`) and `actor` are not supported
for latency resampling; to resample within groups, build the network
with `group` and bootstrap the group.

With the default `aggregate = "mean"`, stability testing uses the speed
score `(weight - floor) / (1 - floor)`, which runs from `0` (replies at
or past the cap) to `1` (instant replies), because raw mean bands pass
almost every edge. Edges with replies from fewer than `5` sequences
receive a p-value of `1`. Summaries add `n_replies`, `n_sequences`, and
`cv` (coefficient of variation of resampled speed scores). Latency
bootstrapping is experimental, and every call says so in a message (once
for a group of networks). In simulation against known speeds with a
percentile cap, the 95% intervals covered `0.91-0.95` of the true
weights from `30` sequences onward, and an edge called stable was within
`25%` of its true score in `97-100%` of datasets from `300` sequences
onward.

### Estimation paths and edge lists

Transition networks (`"relative"`, `"frequency"`, `"co_occurrence"`, and
`wtna`) use a fast path that computes per-sequence counts once, sums
drawn sequences per replicate, and reapplies normalization, scaling, and
thresholding. Under `params = list(concat = k)`, merged blocks of up to
`k` rows are resampled with internal joins preserved, and with `actor`
each merged block must belong to one actor. Other estimators
(association methods, `"attention"`, `"ngram"`, `"gap"`, `"reverse"`,
and registered estimators) re-estimate from scratch on resampled rows.
Replicates that fail estimation or drop a node are omitted from p-values
with a count warning, and remaining replicates supply the statistics
(all p-values become `1` if every replicate fails).

Networks built from edge lists lack sequences, so resampling treats each
transition as independent and warns with alternatives (rebuilding
sequences for
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md),
case-dropping, centrality stability, or
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)).
For `mcml` networks using a non-`"sum"` method (such as `"mean"` or
`"max"`), each replicate re-applies that method to resampled rows and
does not support `actor`.

## References

Davison, A. C., & Hinkley, D. V. (1997). *Bootstrap Methods and Their
Application*. Cambridge University Press.

Field, C. A., & Welsh, A. H. (2007). Bootstrapping clustered data.
*Journal of the Royal Statistical Society: Series B*, 69(3), 369-390.

Kish, L. (1965). *Survey Sampling*. Wiley.

Shrout, P. E., & Fleiss, J. L. (1979). Intraclass correlations: Uses in
assessing rater reliability. *Psychological Bulletin*, 86(2), 420-428.

## See also

`bayes_certainty` for the closed-form Bayesian counterpart (same result
layout, no resampling); `build_network`.

## Examples

``` r
net <- build_network(data.frame(V1 = c("A","B","C"), V2 = c("B","C","A")),
  method = "relative")
boot <- bootstrap_network(net, iter = 10)
# \donttest{
set.seed(1)
seqs <- data.frame(
  V1 = sample(LETTERS[1:4], 30, TRUE), V2 = sample(LETTERS[1:4], 30, TRUE),
  V3 = sample(LETTERS[1:4], 30, TRUE), V4 = sample(LETTERS[1:4], 30, TRUE)
)
net <- build_network(seqs, method = "relative")
boot <- bootstrap_network(net, iter = 20)
print(boot)
#> Bootstrap Network  [Transition Network (relative) | directed]
#>   Iterations : 20  |  Nodes : 4
#>   Edges      : 0 significant / 16 total
#>   CI         : 95%  |  Inference: stability  |  CR [0.75, 1.25]
summary(boot)
#>    from to    weight      mean         sd   p_value   sig   ci_lower  ci_upper
#> 1     A  A 0.1304348 0.1297305 0.07133158 0.6190476 FALSE 0.01759259 0.2400000
#> 2     A  B 0.3043478 0.3259057 0.08222511 0.3333333 FALSE 0.19275000 0.4679091
#> 3     A  C 0.1304348 0.1460403 0.08825357 0.7619048 FALSE 0.00000000 0.3000000
#> 4     A  D 0.4347826 0.3983235 0.07417239 0.1904762 FALSE 0.27434615 0.5138158
#> 5     B  A 0.1724138 0.1684285 0.06061560 0.5714286 FALSE 0.09522727 0.2937353
#> 6     B  B 0.4137931 0.4099438 0.08906994 0.2380952 FALSE 0.24966667 0.5617759
#> 7     B  C 0.2068966 0.2321093 0.07205804 0.6190476 FALSE 0.11255208 0.3420833
#> 8     B  D 0.2068966 0.1895184 0.07979913 0.4761905 FALSE 0.06543040 0.3320513
#> 9     C  A 0.4000000 0.4054543 0.08641272 0.3809524 FALSE 0.27329060 0.5488095
#> 10    C  B 0.2000000 0.1645655 0.07307166 0.7142857 FALSE 0.05402047 0.2932143
#> 11    C  C 0.1500000 0.1547167 0.06311232 0.7142857 FALSE 0.05402047 0.2544414
#> 12    C  D 0.2500000 0.2752635 0.08933792 0.6190476 FALSE 0.14285714 0.4180556
#> 13    D  A 0.1666667 0.1685830 0.07063025 0.4761905 FALSE 0.07599432 0.3102163
#> 14    D  B 0.2222222 0.2256292 0.13134741 0.7619048 FALSE 0.00000000 0.4000000
#> 15    D  C 0.4444444 0.4462158 0.14844535 0.2857143 FALSE 0.19500000 0.7496528
#> 16    D  D 0.1666667 0.1595720 0.12504572 0.8095238 FALSE 0.00000000 0.3781250
#>      cr_lower  cr_upper
#> 1  0.09782609 0.1630435
#> 2  0.22826087 0.3804348
#> 3  0.09782609 0.1630435
#> 4  0.32608696 0.5434783
#> 5  0.12931034 0.2155172
#> 6  0.31034483 0.5172414
#> 7  0.15517241 0.2586207
#> 8  0.15517241 0.2586207
#> 9  0.30000000 0.5000000
#> 10 0.15000000 0.2500000
#> 11 0.11250000 0.1875000
#> 12 0.18750000 0.3125000
#> 13 0.12500000 0.2083333
#> 14 0.16666667 0.2777778
#> 15 0.33333333 0.5555556
#> 16 0.12500000 0.2083333

# Students nested in teams: resample whole teams
teams <- build_network(group_regulation_long, method = "relative",
                       actor = "Actor", action = "Action", time = "Time",
                       group = "Achiever")
bootstrap_network(teams, iter = 20, actor = "Group", seed = 1)
#> bootstrap_network(): with 12,721 transitions the adaptive consistency range is [0.84, 1.16], narrower than the range in use [0.75, 1.25]. `consistency_range = "adaptive"` is recommended for a dataset of this size.
#>   Edge                    High      Low     
#>   --------------------------------------------
#>   synthesis→consensus     0.571     0.386   
#>   cohesion→consensus      0.536     0.449   
#>   adapt→consensus         0.515     0.458   
#>   consensus→plan          0.363     0.431   
#>   discuss→consensus       0.427     0.216   
#>   ... and 30 more shared significant edges
#> 
#> Grouped Bootstrap  [2 groups | 20 iterations | 95% CI]
#>   High                  40 sig / 76 total  |  Group: 100 actors, ICC -0.003, design effect 1.14
#>   Low                   42 sig / 75 total  |  Group: 100 actors, ICC -0.001, design effect 0.99
#>   Shared (all groups)   35 edges
# }
```
