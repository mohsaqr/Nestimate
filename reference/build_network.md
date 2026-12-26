# Estimate a network

`build_network()` estimates a network from sequences, an event log,
one-hot codes, or numeric variables. It uses the estimator named by
`method` and returns a network object that every other Nestimate verb
reads, including
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md),
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md),
[`net_centrality()`](https://pak.dynasite.org/Nestimate/reference/net_centrality.md),
clustering, and plotting. Each estimator's own arguments live on its own
page and are passed by name, as in
`build_network(df, method = "relative", actor = "id")`.

The function reads column roles from the arguments you declare, never
from column names or values. Input that matches none of the supported
layouts is rejected. Because the returned weights are point estimates,
use
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
to see how far they shift under resampling and
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
to compare groups.

## Usage

``` r
build_network(
  data,
  method,
  ...,
  group = NULL,
  scaling = NULL,
  scaling_scope = c("group", "all"),
  threshold = 0,
  labels = NULL,
  inherit = FALSE,
  actor_weight = c("pooled", "icc", "sqrt", "equal")
)

# S3 method for class 'netobject'
print(x, n = 10L, ...)

# S3 method for class 'netobject_group'
print(x, digits = 3L, ...)

# S3 method for class 'netobject_ml'
print(x, ...)

# S3 method for class 'netobject'
plot(x, ...)

# S3 method for class 'netobject_group'
plot(x, ...)

# S3 method for class 'netobject_ml'
plot(x, ...)

# S3 method for class 'netobject'
summary(object, ...)

# S3 method for class 'netobject_group'
summary(object, combined = TRUE, format = c("long", "wide"), ...)

# S3 method for class 'summary.netobject'
print(x, ...)

# S3 method for class 'summary.netobject_group'
x[i, j, ...]

# S3 method for class 'summary.netobject_group'
print(x, ...)
```

## Arguments

- data:

  The input data expected by the chosen estimator, or a fitted
  clustering from
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)
  or
  [`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md)
  to build one network per cluster with that clustering's method.
  Per-cluster `"latency"` networks are unavailable because clustering
  keeps sequences rather than event times.

- method:

  The estimator to fit. It is required except when `data` is a fitted
  clustering whose own method is used. Names are matched exactly,
  including case, and
  [`list_estimators()`](https://pak.dynasite.org/Nestimate/reference/list_estimators.md)
  lists registered names rather than aliases. Estimators added with
  [`register_estimator()`](https://pak.dynasite.org/Nestimate/reference/register_estimator.md)
  are called by their registered name.

  - `"relative"`, for sequences and event logs: transition network
    analysis (TNA), see
    [`build_tna()`](https://pak.dynasite.org/Nestimate/reference/build_tna.md).

  - `"frequency"`, for sequences and event logs: frequency transition
    network analysis (FTNA), see
    [`build_ftna()`](https://pak.dynasite.org/Nestimate/reference/build_ftna.md).

  - `"attention"`, for sequences and event logs: attention transition
    network analysis (ATNA), see
    [`build_atna()`](https://pak.dynasite.org/Nestimate/reference/build_atna.md).

  - `"co_occurrence"`, for sequences and event logs: co-occurrence
    network analysis (CNA), see
    [`build_cna()`](https://pak.dynasite.org/Nestimate/reference/build_cna.md).

  - `"ngram"`, for sequences and event logs: n-gram transition network
    analysis, see
    [`build_ngram()`](https://pak.dynasite.org/Nestimate/reference/build_ngram.md).

  - `"gap"`, for sequences and event logs: gap transition network
    analysis, see
    [`build_gap()`](https://pak.dynasite.org/Nestimate/reference/build_gap.md).

  - `"reverse"`, for sequences and event logs: reverse (reply)
    transition network analysis, see
    [`build_reverse()`](https://pak.dynasite.org/Nestimate/reference/build_reverse.md).

  - `"latency"`, for message logs: latency network analysis, see
    [`build_latency()`](https://pak.dynasite.org/Nestimate/reference/build_latency.md).

  - `"wtna"`, for one-hot codes: window transition network analysis
    (WTNA), see
    [`build_wtna()`](https://pak.dynasite.org/Nestimate/reference/build_wtna.md).

  - `"wtna_cooccurrence"`, for one-hot codes: window co-occurrence
    network analysis, see
    [`wtna()`](https://pak.dynasite.org/Nestimate/reference/wtna.md).

  - `"cor"`, for numeric variables: correlation network, see
    [`build_cor()`](https://pak.dynasite.org/Nestimate/reference/build_cor.md).

  - `"pcor"`, for numeric variables: partial correlation network, see
    [`build_pcor()`](https://pak.dynasite.org/Nestimate/reference/build_pcor.md).

  - `"glasso"`, for numeric variables: EBIC graphical lasso network, see
    [`build_glasso()`](https://pak.dynasite.org/Nestimate/reference/build_glasso.md).

  - `"ising"`, for numeric variables: Ising model, see
    [`build_ising()`](https://pak.dynasite.org/Nestimate/reference/build_ising.md).

  - `"mgm"`, for numeric variables: mixed graphical model (MGM), see
    [`build_mgm()`](https://pak.dynasite.org/Nestimate/reference/build_mgm.md).

  - Aliases resolved before reading the registry: `"tna"` and
    `"transition"` to `"relative"`, `"ftna"` and `"counts"` to
    `"frequency"`, `"atna"` to `"attention"`, `"cna"`, `"wcna"`, and
    `"co-occurrence"` to `"co_occurrence"`, `"n-gram"` and `"n_gram"` to
    `"ngram"`, `"wtna_transition"` to `"wtna"`, `"corr"` and
    `"correlation"` to `"cor"`, `"partial"` to `"pcor"`, `"ebicglasso"`
    and `"regularized"` to `"glasso"`, `"isingfit"` to `"ising"`, and
    `"mixed"` and `"mixed_graphical"` to `"mgm"`.

- ...:

  Estimator-specific arguments passed by name, such as `actor`,
  `action`, `start`, or `lambda`. The
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) methods ignore
  extra arguments. The
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods
  forward extra arguments to
  [`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html),
  [`cograph::plot_netobject_group()`](https://sonsoles.me/cograph/reference/plot-results.html),
  or
  [`cograph::plot_netobject_ml()`](https://sonsoles.me/cograph/reference/plot-results.html).

- group:

  One or more column names used to split the data into one network per
  value, or per combination of values, returned as a grouped network
  object. The default is `NULL`.

- scaling:

  Post-estimation rescaling applied in the order given, with `NULL` as
  the default for no rescaling. Zero weights remain zero under every
  option, and options can be combined such as `c("rank", "minmax")`.

  - `"minmax"`: Rescales weights to `[0, 1]` across all cells for
    transition estimators, so the smallest weight becomes `0` when no
    cell is zero, or across non-zero weights into `(0, 1]` for other
    estimators.

  - `"max"`: Divides weights by the largest absolute weight while
    keeping signs.

  - `"rank"`: Replaces non-zero weights by their ranks, assigning `1` to
    the smallest and average ranks to ties.

  - `"normalize"`: Scales each row's absolute weights to sum to `1`
    while keeping signs, which can make the matrix of an undirected
    network asymmetric. The network then becomes directed and keeps both
    values of a pair as edges.

  - Sign handling: `"minmax"` and `"rank"` read signed weights, so
    negative edges on `"cor"`, `"pcor"`, `"glasso"`, `"ising"`, and
    `"mgm"` become positive and the most negative edge receives the
    lowest value.

- scaling_scope:

  With `group`, controls whether `scaling` uses each group's own scale
  (`"group"`, the default) or a shared scale across all groups
  (`"all"`), so a weight means the same in every group. Under `"all"`,
  `"max"` divides by the largest absolute weight across groups,
  `"minmax"` uses the global range, and `"rank"` ranks all groups
  together, whereas `"normalize"` is row-wise and unchanged. A shared
  scale is not available for latency networks, for the networks of a
  mixture model, or together with `inherit = TRUE`.

- threshold:

  Sets weights whose absolute value is below this cutoff to zero after
  `scaling`. For example, `scaling = "max"` with `threshold = 0.5`
  removes edges below half the largest weight. The default is `0`.

- labels:

  Replacement display labels applied after estimation as a two-column
  data frame (`name` and `label`), a named character vector, or a named
  list. It updates `nodes$label`, weight matrix dimension names, states
  in `data`, and names of `initial`, while `nodes$name` keeps original
  names and unlisted nodes stay unchanged. The default is `NULL`.

- inherit:

  Applies only when `data` is a fitted clustering of a network and
  controls whether per-cluster networks reuse its `threshold`,
  `scaling`, and estimator settings. With `FALSE` (the default),
  clusters use the arguments passed here; with `TRUE`, arguments not
  given here take that network's settings when the clusters are built
  with its method. Relative networks from a mixture model are its fitted
  chains and take only `threshold` and `scaling`.

- actor_weight:

  Controls how strongly each actor's transitions count for sequence
  estimators `"relative"`, `"frequency"`, and `"co_occurrence"` when
  `actor` is supplied. `"pooled"` (the default) counts every transition
  once. The other rules rescale each actor's counts to weights and
  normalize back to the original total, leaving initial probabilities
  pooled. In the rules below, `n` is the actor's number of transitions
  and `rho` is the intraclass correlation of the actors' transitions.

  - `"icc"`: Uses Kish effective size `n / (1 + (n - 1) * rho)`, bounded
    above by `1 / rho` (Kish, 1965).

  - `"sqrt"`: Uses `sqrt(n)`.

  - `"equal"`: Gives every actor the same weight.

  - Scope and limits: Not available with `weighted = TRUE`, for
    multilevel networks, for clustering or mixture-model networks, or
    combined with `inherit = TRUE`. Under `actor_weight` other than
    `"pooled"`,
    [`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
    resamples whole actors, or blocks that contain them, and needs at
    least two.
    [`casedrop_reliability()`](https://pak.dynasite.org/Nestimate/reference/casedrop_reliability.md),
    [`centrality_stability()`](https://pak.dynasite.org/Nestimate/reference/centrality_stability.md),
    [`network_reliability()`](https://pak.dynasite.org/Nestimate/reference/network_reliability.md),
    [`bayes_compare()`](https://pak.dynasite.org/Nestimate/reference/bayes_compare.md),
    [`bayes_certainty()`](https://pak.dynasite.org/Nestimate/reference/bayes_certainty.md),
    [`mosaic_test()`](https://pak.dynasite.org/Nestimate/reference/mosaic_test.md),
    and
    [`entropy_bayes()`](https://pak.dynasite.org/Nestimate/reference/entropy_bayes.md)
    refuse the network.

- x:

  The network object, grouped network object, multilevel network object,
  or summary object passed to
  [`print()`](https://rdrr.io/r/base/print.html) or
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- n:

  Number of strongest edges shown when printing a single network,
  including self-loops. The default is `10`, and `Inf` shows all edges,
  matching
  [`extract_edges()`](https://pak.dynasite.org/Nestimate/reference/extract_edges.md)
  with `include_self = TRUE`.

- digits:

  Decimal places used for the weight range when printing a grouped
  network. The default is `3`.

- object:

  A single or grouped network object passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

- combined:

  For [`summary()`](https://rdrr.io/r/base/summary.html) on a grouped
  network, `TRUE` (the default) merges group metrics into one table, and
  `FALSE` returns a named list of per-group tables.

- format:

  For a combined grouped summary, `"long"` (the default) puts one row
  per metric and group (`metric`, `group`, `value`), while `"wide"`
  places groups in separate columns. Both print as a metric-by-group
  grid.

- i, j:

  Row and column indices for subsetting a grouped summary, returning a
  plain data frame when the result is a data frame.

## Value

A network object, or a grouped or multilevel network object when
`group`, clustering input, or multilevel decomposition is used. Printing
returns the input invisibly.
[`extract_edges()`](https://pak.dynasite.org/Nestimate/reference/extract_edges.md)
returns one row per edge,
[`extract_transition_matrix()`](https://pak.dynasite.org/Nestimate/reference/extract_transition_matrix.md)
returns the weight matrix,
[`extract_initial_probs()`](https://pak.dynasite.org/Nestimate/reference/extract_initial_probs.md)
returns initial probabilities, and
[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
draws the network. [`summary()`](https://rdrr.io/r/base/summary.html)
returns a data frame with `metric` and `value` columns for a single
network, and adds `group` for a combined grouped network. The
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods draw
with `cograph` and return `x` invisibly.

Fields on a single network object:

- `data`: Cleaned input data, such as a state or code data frame for the
  sequence and one-hot methods, a numeric matrix over complete rows for
  `"cor"`, `"pcor"`, `"glasso"`, and `"ising"`, or a data frame for
  `"mgm"`.

- `metadata`: Non-state columns of the cleaned input (and per-sequence
  metadata for long input), or `NULL`; association methods drop
  non-variable columns.

- `event_metadata`: For event logs, the other columns of every event,
  which `periods` in
  [`landscape_trend()`](https://pak.dynasite.org/Nestimate/reference/landscape_trend.md)
  and
  [`sequence_plot()`](https://pak.dynasite.org/Nestimate/reference/sequence_plot.md)
  reads. `.row` and `.position` give the event's cell in `data`. Text
  columns whose values mostly occur once are left out.

- `weights`: Estimated weight matrix.

- `nodes`: Data frame with `id` (the node's row and column in
  `weights`), `label` (after `labels`), and `name` (original name).

- `edges`: Data frame of non-zero edges with `from` and `to` (integer
  node ids) and `weight`.

- `directed`: Logical flag for directedness.

- `method`: Resolved estimator name.

- `params`: Parameters used for reproducibility.

- `scaling`: Applied scaling options, or `NULL`.

- `actor_weight`: Present when `actor_weight` is not `"pooled"`, holding
  `rule`, `actor` column(s), and, under `"icc"`, `icc` (one per state
  for a relative network) with the network's `group` and the group
  `tables` for re-estimating `rho`.

- `shared_scale`: Present with `scaling_scope = "all"` (except
  `"normalize"` alone), holding `group` and unscaled per-group weights;
  grouped objects also record `scaling_scope`.

- `threshold`: Applied threshold.

- `n_nodes`: Number of nodes.

- `n_edges`: Number of non-zero edges.

- `level`: Decomposition level or `NULL`, or per-variable category
  counts for un-decomposed `"mgm"`.

- `build_args`: Resolved column and format arguments (`actor`, `action`,
  `time`, `session`, `order`, `codes`, `format`, `window_size`, `mode`).

- `meta`: Metadata and drawing defaults for `cograph`.

- `node_groups`: Node grouping data frame, or `NULL`.

- `predictability`: Named numeric vector of R-squared values for
  `"cor"`, `"pcor"`, and `"glasso"` when `predictability = TRUE`,
  otherwise `NULL`.

Estimator-specific fields sit beside these entries, depending on the
method. For example:

- `frequency_matrix` and `initial`: For `"relative"`, `"frequency"`,
  `"ngram"`, `"gap"`, and `"reverse"`. `"attention"` keeps only
  `initial`, and `"co_occurrence"` keeps neither.

- `cor_matrix` and `n` (the sample size): For `"cor"`, `"pcor"`, and
  `"glasso"`.

- `precision_matrix`: For `"pcor"` and `"glasso"`.

- `lambda_selected`: For `"glasso"`.

- `initial`, `n_replies` and `median_latency` (matrices laid out as the
  weights): For `"latency"`.

- `latency_cap_seconds` (the global cap) and `latency_unit_caps` (the
  caps per unit of a non-global `latency_scope`): For `"latency"`, also
  in `params`.

- `latency_time` (the event times in seconds, one row per row of
  `data`): For `"latency"`. With the `"actor"` and `"session"` scopes it
  also holds each sequence's unit.

Multilevel fits with `level = "both"` return the `between` and `within`
network objects and the `method`, while `"between"` or `"within"`
returns one network object. Grouped fits return a named list with one
network object per group and record the grouping column in the
`group_col` attribute.

## Details

### Rescaling and shared scales

Signed correlation and graphical models can produce negative edges, so
`"minmax"` and `"rank"` can turn a negative edge into a small positive
weight. When comparing groups with `scaling_scope = "all"`,
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
and
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
place shuffled or resampled networks on the same shared scale. Any group
not redrawn in a test enters at its observed weights, and compared
networks must come from the same build.

### Actor weighting and intraclass correlation

In `"relative"` networks, actor weighting runs row by row using each
actor's outgoing transitions from a state and that state's intraclass
correlation. In `"co_occurrence"` networks, an actor's data are counted
in unordered pairs. The intraclass correlation `rho` is estimated by
moments from actor counts (Brier, 1980) within groups against each
group's own proportions, so group differences are not mistaken for actor
clustering.
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md)
and
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
re-estimate `rho` on every shuffle or resample.

### Network summaries and printing

Printing a single network reports its type, sample size when present,
weight range, positive and negative edge counts for association methods
or mean weight otherwise, strongest edges, predictability bars when
present, method tuning values, and any actor weighting, scaling, or
threshold. Printing a grouped network shows a header for its source
(clustering, mixture model, clustering via
[`cluster_network()`](https://pak.dynasite.org/Nestimate/reference/cluster_network.md),
or group split) plus a table of node counts, edge counts, weight ranges,
and cluster sizes and shares when available. Printing a multilevel
network shows node, edge, and sample counts for the between-person and
within-person networks.

[`summary()`](https://rdrr.io/r/base/summary.html) computes the
descriptive metrics reported by
[`tna::summary.tna()`](https://sonsoles.me/tna/reference/summary.tna.html):

- Node and edge counts, where a self-loop counts as an edge and an
  undirected edge counts once.

- Density, equal to edge count (including self-loops) divided by
  `n * (n - 1)` for directed networks or `n * (n - 1) / 2` for
  undirected networks, capped at `1`.

- Mean shortest-path distance using absolute edge weights as lengths
  (not inverses) and omitting unreachable pairs, returning `NaN` when no
  pair qualifies.

- Mean and standard deviation of out-strength and in-strength, summing
  absolute weights.

- Mean and standard deviation of out-degree.

- Freeman out-degree and in-degree centralisation, ignoring self-loops.

- Reciprocity, the share of off-diagonal edges with a reverse edge (`1`
  for undirected networks), returning `NaN` when no pair qualifies.

- Printing a summary displays counts as integers and other metrics to
  four significant digits.

## References

Saqr, M., López-Pernas, S., Törmänen, T., Kaliisa, R., Misiejuk, K., &
Tikka, S. (2025). Transition network analysis: A novel framework for
modeling, visualizing, and identifying the temporal patterns of learners
and learning processes. In *Proceedings of the 15th International
Learning Analytics and Knowledge Conference (LAK25)*. ACM.
[doi:10.1145/3706468.3706513](https://doi.org/10.1145/3706468.3706513)

Kish, L. (1965). *Survey Sampling*. Wiley.

Brier, S. S. (1980). Analysis of contingency tables under cluster
sampling. *Biometrika*, 67(3), 591-596.

## See also

[`list_estimators()`](https://pak.dynasite.org/Nestimate/reference/list_estimators.md)
and
[`register_estimator()`](https://pak.dynasite.org/Nestimate/reference/register_estimator.md)
for the estimator registry;
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md),
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md),
and
[`net_centrality()`](https://pak.dynasite.org/Nestimate/reference/net_centrality.md)
for what to do with the network.

## Examples

``` r
build_network(trajectories, method = "relative")
#> Transition Network (relative probabilities) [directed]
#>   Weights: [0.035, 0.698]  |  mean: 0.333
#> 
#>   Strongest edges (9 of 9):
#>    from       to         weight
#>    Active     Active     0.698 
#>    Average    Average    0.610 
#>    Disengaged Disengaged 0.483 
#>    Disengaged Average    0.397 
#>    Active     Average    0.267 
#>    Average    Active     0.204 
#>    Average    Disengaged 0.186 
#>    Disengaged Active     0.120 
#>    Active     Disengaged 0.035  
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.
build_network(group_regulation_long, method = "relative", actor = "Actor",
              action = "Action", time = "Time", group = "Course")
#> Group Networks (3 groups, group_col: Course)
#> 
#>   Group  Nodes  Edges  Weights
#>   A      9      76     [0.002, 0.581]
#>   B      9      76     [0.000, 0.479]
#>   C      9      74     [0.001, 0.440]
build_network(trajectories, method = "attention", lambda = 2)
#> Attention Network (decay-weighted transitions) [directed]
#>   Weights: [44.056, 608.921]  |  mean: 263.021
#> 
#>   Strongest edges (9 of 9):
#>    from       to         weight 
#>    Average    Average    608.921
#>    Active     Active     605.510
#>    Active     Average    255.056
#>    Average    Active     227.679
#>    Disengaged Disengaged 200.905
#>    Average    Disengaged 188.805
#>    Disengaged Average    179.156
#>    Disengaged Active      57.105
#>    Active     Disengaged  44.056 
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.
build_network(srl_strategies, method = "glasso", gamma = 0.25)
#> Partial Correlation Network (EBICglasso) [undirected]
#>   Sample size: 250
#>   Weights: [-0.144, 0.431]  |  +17 / -12 edges
#> 
#>   Strongest edges (10 of 29):
#>    from         to           weight
#>    Time_Mgmt    Effort_Reg   0.431 
#>    Monitoring   Evaluating   0.373 
#>    Elaboration  Organization 0.332 
#>    Planning     Time_Mgmt    0.293 
#>    Evaluating   Organization 0.287 
#>    Planning     Monitoring   0.285 
#>    Evaluating   Effort_Reg   0.222 
#>    Planning     Evaluating   0.217 
#>    Organization Rehearsal    0.216 
#>    Elaboration  Rehearsal    0.198  
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix.
#> 
#>   Predictability (R²):
#>   Evaluating    0.343  ████████████████████████████████████████
#>   Monitoring    0.309  ████████████████████████████████████
#>   Organization  0.283  █████████████████████████████████
#>   Time_Mgmt     0.278  █████████████████████████████████
#>   Planning      0.277  ████████████████████████████████
#>   Effort_Reg    0.247  █████████████████████████████
#>   Elaboration   0.228  ███████████████████████████
#>   Rehearsal     0.157  ██████████████████
#>   Help_Seeking  0.072  ████████
#> 
#>   Gamma: 0.25  |  Lambda: 0.0312
```
