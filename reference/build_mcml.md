# Build an MCML model of cluster and within-cluster transitions

`build_mcml()` builds a Multi-Cluster Multi-Level (MCML) model from
transitions. It recodes every state to its cluster and counts the
transitions that occur. This produces a Markov chain over clusters (the
macro network) and one network per cluster for transitions among its own
states.

The function reads sequences with one row per sequence, event logs with
`action`, and edge lists with `from` and `to`. It also accepts `tna`
models and network objects that carry their data, and it can
re-partition an existing `mcml` through `combine` or `expand`. A weight
matrix has no transitions to count, so `build_mcml()` passes it to
[`cluster_summary()`](https://pak.dynasite.org/Nestimate/reference/cluster_summary.md)
to aggregate the weights instead.

With the defaults (`type = "tna"` and `method = "sum"`), a macro edge is
the probability that the next state lies in cluster j given that the
current state lies in cluster i. Its diagonal is the probability of
staying in a cluster, whether in the same state or a different one. Both
levels depend on the analyst's partition, so compare a few partitions
with `combine` and `expand` rather than reading one. The weights are
point estimates, and
[`as_tna()`](https://pak.dynasite.org/Nestimate/reference/as_tna.md)
turns the levels into networks that carry their sequences so
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
can show edge movement under resampling.

## Usage

``` r
build_mcml(
  x,
  clusters = NULL,
  method = c("sum", "mean", "median", "max", "min", "density", "geomean"),
  type = c("tna", "frequency", "cooccurrence", "raw"),
  directed = TRUE,
  compute_within = TRUE,
  actor = NULL,
  action = NULL,
  time = NULL,
  order = NULL,
  session = NULL,
  time_threshold = 900,
  exclude = NULL,
  trim = NULL,
  end = FALSE,
  end_by = NULL,
  labels = NULL,
  combine = NULL,
  expand = NULL,
  from = NULL,
  to = NULL,
  weight = NULL,
  cols = NULL
)

# S3 method for class 'mcml_layer'
print(x, ...)

# S3 method for class 'mcml'
print(x, ...)

# S3 method for class 'mcml'
summary(object, ...)
```

## Arguments

- x:

  The input data, or an `mcml` or one of its layers for
  [`print()`](https://rdrr.io/r/base/print.html). Accepted forms are:

  - A data frame with `from` and `to` set: an edge list with one row per
    transition and an optional `weight` column.

  - A data frame with `action` set: an event log turned into sequences
    by
    [`prepare()`](https://pak.dynasite.org/Nestimate/reference/prepare.md).

  - A data frame of positions: sequences with one row per sequence and
    one column per time step, either a numbered run such as `T1`, `T2`
    alone or the columns in `cols`. Each adjacent observed pair
    `(t, t + 1)` is a transition, and a missing cell breaks the
    sequence.

  - A `tna` model: its sequences are decoded and counted, or a model
    without data is passed to
    [`cluster_summary()`](https://pak.dynasite.org/Nestimate/reference/cluster_summary.md).

  - A network object: a counting network (`relative`, `frequency`,
    `co_occurrence`, or aliases) with data is recounted; other methods,
    one-hot networks, or objects without data go to
    [`cluster_summary()`](https://pak.dynasite.org/Nestimate/reference/cluster_summary.md).

  - An existing `mcml`: returned unchanged unless `clusters`, `combine`,
    or `expand` changes its partition, in which case it is re-estimated
    from stored sequences.

  - A square numeric matrix: passed to
    [`cluster_summary()`](https://pak.dynasite.org/Nestimate/reference/cluster_summary.md).

  - A non-square or character matrix: read as sequences.

  - A data frame with no declared role, not a numbered run of positions,
    or with only `0` and `1` columns stops with an input error.

- clusters:

  The cluster assignment for each state. Accepted forms are:

  - A named list mapping cluster names to state vectors, such as
    `list(A = c("N1", "N2"), B = c("N3", "N4"))`.

  - A data frame with state names in column one and cluster names in
    column two.

  - A membership vector with one cluster per state, matched
    alphabetically or by name if named.

  - A column name for an edge list only, giving each row's cluster to
    both endpoints; nodes with two clusters stop execution, so pass a
    list or a data frame when edges cross clusters.

  - `NULL` (default): read from a network object's node table
    (`clusters`, `cluster`, `groups`, or `group`) or `node_groups`
    aligned by label. The values are taken in the order of the node
    table, which must list the states as
    [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
    does (alphabetically for sequence data). Other inputs require an
    explicit assignment.

  - Every state, including `end`, must belong to one cluster, and
    sequence and edge-list clusters sort alphabetically.

- method:

  How transitions between or within two clusters combine into one weight
  via
  [`net_aggregate_weights()`](https://pak.dynasite.org/Nestimate/reference/net_aggregate_weights.md).
  Options are `"sum"` (default), `"mean"`, `"median"`, `"max"`, `"min"`,
  `"density"`, and `"geomean"`. On sequences and event logs each
  transition weighs `1`, so only `"sum"` keeps counts; `"mean"`,
  `"median"`, `"max"`, `"min"`, and `"geomean"` return `1` for any pair
  with a transition, and `"density"` divides by `n_i * n_j`.
  Within-cluster networks on sequences and event logs keep counts for
  `"sum"` and `"density"` (not divided by `n_i * n_j`) and return `1`
  for observed pairs otherwise; on an edge list they hold the aggregated
  weights. The methods other than `"sum"` suit weighted edge lists and
  weight matrices, where each row is already a measurement rather than
  one observation.

- type:

  How aggregated counts become weights. Options are `"tna"` (default,
  rows normalized to sum to `1`), `"raw"` (counts as is), `"frequency"`
  (same counts as `"raw"`), and `"cooccurrence"` (mean of the count
  matrix and its transpose, recorded as undirected). `"semi_markov"` is
  not supported and stops execution. For inputs sent to
  [`cluster_summary()`](https://pak.dynasite.org/Nestimate/reference/cluster_summary.md),
  `type` has no effect and triggers a warning when set.

- directed:

  Controls whether transitions are directed; defaults to `TRUE`. Setting
  `FALSE` replaces counts with the mean of the count matrix and its
  transpose before applying `type`.

- compute_within:

  Controls whether within-cluster networks are built; defaults to
  `TRUE`. Setting `FALSE` omits per-cluster sequences, so the model
  cannot be re-partitioned later.

- actor, action, time, order, session, time_threshold:

  Columns and session gap (in seconds, default `900`) passed to
  [`prepare()`](https://pak.dynasite.org/Nestimate/reference/prepare.md)
  for event logs. Setting `action` marks the input as an event log.

- exclude:

  States dropped before counting, such as technical markers; defaults to
  `NULL`. Event logs remove matching events before forming sequences,
  while wide sequences turn matching cells into missing values. Allowed
  only for wide sequences and event logs, as are `trim` and `end`; an
  edge list, a network or a `tna` model stops with an error.

- trim:

  Portion of each sequence kept; `NULL` (default) keeps all steps.
  Fractions in `(0, 1)` keep columns up to that quantile of sequence
  lengths (the last observed position of each row), so `trim = 0.95`
  cuts only the longest 5% of sequences, and values `>= 1` keep that
  many leading columns. Unlike in
  [`sequence_plot()`](https://pak.dynasite.org/Nestimate/reference/sequence_plot.md),
  where `trim` changes only the drawing, trimming alters the underlying
  data and only shortens sequence ends.

- end:

  Terminal state placed after each sequence's last observed state.
  `FALSE` (default) adds none, `TRUE` adds `"End"`, and a string uses
  that label; assign it in `clusters`. Added after `trim`, so trimming
  never removes it.

- end_by:

  Grouping columns for placing `end` only on the sequence holding each
  group's last event; defaults to `NULL` (every sequence). Requires
  `end` and an event log. For example,
  `session = "AttemptID", end = "Conclude", end_by = "SkillID"` closes
  each skill once, not each attempt.

- labels:

  New display labels for within-cluster states after estimation, given
  as a two-column data frame (`name`, `label`), named character vector,
  or named list. Unlisted states keep their names, and labels update
  membership and edge tables while macro cluster names stay unchanged.

- combine, expand:

  Partition changes applied before estimation on new input or by
  re-estimating from the stored sequences of an existing `mcml`.
  `combine` merges clusters (character vector for one group, list for
  several, labelled by its names, default label `"A + B"`), and `expand`
  then splits named clusters or all clusters (`"all"` or `TRUE`) into
  single-state clusters named by the state. A merged cluster lists its
  states in cluster-name order. On an existing `mcml` with none of
  `clusters`, `combine`, or `expand`, the object is returned as is and
  shaping arguments warn and are ignored. Re-partitioning an existing
  `mcml` stops with an error when any of these shaping arguments
  (`actor`, `action`, `time`, `order`, `session`, `time_threshold`,
  `exclude`, `trim`, `end`, `end_by`, `labels`, `from`, `to`, `weight`,
  `cols`) is passed, when `clusters` comes together with `combine` or
  `expand`, or when the `mcml` keeps no sequences, such as one built
  from a matrix or an edge list or with `compute_within = FALSE`.

- from, to, weight:

  Edge-list source, target, and optional non-negative weight columns
  (default weight `1`). Setting `from` and `to` with `action` or `cols`
  stops execution.

- cols:

  Position column names for wide data frames when columns are not a
  numbered run (`T1`, `T2`, ...); defaults to `NULL`.

- ...:

  Unused extra arguments for
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html); any supplied
  argument stops execution.

- object:

  An `mcml` passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

## Value

An `mcml` with the layout used by
[`cluster_summary()`](https://pak.dynasite.org/Nestimate/reference/cluster_summary.md).
Printing it shows its type, method, node and cluster counts, cluster
members, transition counts, and macro weights; printing one layer shows
node and non-zero edge counts, weight range and mean, weight matrix,
initial probabilities, and data size.
[`summary()`](https://rdrr.io/r/base/summary.html) returns a data frame
with one row per cluster and columns `cluster`, `size`, `within_total`,
`between_out`, and `between_in`. `within_total` is the total absolute
weight of the within-cluster network, each observation once as on the
macro diagonal: an undirected edge of a weight matrix once, an
undirected transition count as its two halves. It is `NA` when the
network was not built. `between_out` and `between_in` are the absolute
macro weight leaving and entering the cluster, diagonal excluded. For an
undirected macro network, `between_out` is the total incident weight and
`between_in` is `NA`.

On sequence and edge-list inputs, the returned object includes:

- `edges`: Data frame of observed node-level transitions with columns
  `from`, `to`, `weight`, `cluster_from`, `cluster_to`, and `type`
  (`"within"` or `"between"`).

- `macro`: Cluster-level layer whose `inits` are the cluster shares
  among the first-column states, missing cells left out (or normalized
  column sums for edge lists) and whose `data` holds recoded sequences
  or transition rows.

- `clusters`: Per-cluster layers counting only internal transitions,
  with `inits` from the first-column states in that cluster (or
  normalized column sums for edge lists) and `data` masking other
  clusters as missing (or the within-cluster transitions of an edge
  list).

- `meta`: Metadata with `source = "transitions"`, `type`, and `directed`
  (`FALSE` for `"cooccurrence"`).

Matrix inputs passed to
[`cluster_summary()`](https://pak.dynasite.org/Nestimate/reference/cluster_summary.md)
set `source = "matrix"` in `meta` and omit `edges`.
[`as_tna()`](https://pak.dynasite.org/Nestimate/reference/as_tna.md)
turns the levels into a group of networks,
[`as_htna()`](https://pak.dynasite.org/Nestimate/reference/as_htna.md)
rebuilds the node-level network with its clusters,
[`macro_network()`](https://pak.dynasite.org/Nestimate/reference/macro_network.md)
opens chosen clusters into their states, and
[`sequence_plot()`](https://pak.dynasite.org/Nestimate/reference/sequence_plot.md)
draws the sequences by cluster.
[`print()`](https://rdrr.io/r/base/print.html) returns its input
invisibly.

## Details

### Partitioning and re-estimation

When you pass new input of any form, matrices included, `combine` and
`expand` adjust `clusters` before weights are computed, so
`build_mcml(data, clusters = cl, combine = c("A", "B"))` equals a build
with `A` and `B` merged in `cl`. On an existing `mcml`, changing the
partition re-estimates the macro network, within-cluster networks, and
stored sequences using the original `type`, `method`, and `directed`
settings unless you override them. Passing a new `clusters` does the
same, and an unchanged partition returns an equal object. Any session
split, `exclude`, `trim` or `end` applied at build time is already in
the stored sequences.

[`sequence_plot()`](https://pak.dynasite.org/Nestimate/reference/sequence_plot.md)
takes `combine` and `expand` as display options. Its `combine` draws
what it draws for `build_mcml(x, combine = )`, while its `expand` opens
clusters in the `Summary` panel only and keeps one panel per cluster.

## See also

`cluster_summary` for matrix-based aggregation, `as_tna` to promote the
layers to networks, `macro_network` for the cluster-level network with
one cluster expanded

## Examples

``` r
# Edge list with clusters: its columns are declared
edges <- data.frame(
  source = c("A", "A", "B", "C", "C", "D"),
  target = c("B", "C", "A", "D", "D", "A"),
  count  = c(1, 2, 1, 3, 1, 2)
)
clusters <- list(G1 = c("A", "B"), G2 = c("C", "D"))
build_mcml(edges, clusters, from = "source", to = "target", weight = "count")
#> MCML Network
#> ============
#> Type: tna  | Method: sum 
#> Nodes: 4  | Clusters: 2 
#> Transitions: 6 
#>   Macro: 2  | Per-cluster: 4 
#> 
#> Clusters:
#>   G1 (2): A, B
#>   G2 (2): C, D
#> 
#> Macro (cluster-level) weights:
#>        G1     G2
#> G1 0.5000 0.5000
#> G2 0.3333 0.6667

# Sequence data with clusters
seqs <- data.frame(
  T1 = c("A", "C", "B"),
  T2 = c("B", "D", "A"),
  T3 = c("C", "C", "D"),
  T4 = c("D", "A", "C")
)
cs <- build_mcml(seqs, clusters, type = "raw")
cs
#> MCML Network
#> ============
#> Type: raw  | Method: sum 
#> Nodes: 4  | Clusters: 2 
#> Transitions: 9 
#>   Macro: 3  | Per-cluster: 6 
#> 
#> Clusters:
#>   G1 (2): A, B
#>   G2 (2): C, D
#> 
#> Macro (cluster-level) weights:
#>    G1 G2
#> G1  2  2
#> G2  1  4
summary(cs)
#>   cluster size within_total between_out between_in
#> 1      G1    2            2           2          1
#> 2      G2    2            4           1          2

# Change the partition while building ...
three <- build_mcml(seqs, list(G1 = "A", G2 = "B", G3 = c("C", "D")))
build_mcml(seqs, list(G1 = "A", G2 = "B", G3 = c("C", "D")),
           combine = c("G1", "G2"))
#> MCML Network
#> ============
#> Type: tna  | Method: sum 
#> Nodes: 4  | Clusters: 2 
#> Transitions: 9 
#>   Macro: 3  | Per-cluster: 6 
#> 
#> Clusters:
#>   G1 + G2 (2): A, B
#>   G3 (2): C, D
#> 
#> Macro (cluster-level) weights:
#>         G1 + G2  G3
#> G1 + G2     0.5 0.5
#> G3          0.2 0.8

# ... or re-partition an existing mcml: the model is re-estimated
build_mcml(three, combine = c("G1", "G2"))           # G1 + G2 as one cluster
#> MCML Network
#> ============
#> Type: tna  | Method: sum 
#> Nodes: 4  | Clusters: 2 
#> Transitions: 9 
#>   Macro: 3  | Per-cluster: 6 
#> 
#> Clusters:
#>   G1 + G2 (2): A, B
#>   G3 (2): C, D
#> 
#> Macro (cluster-level) weights:
#>         G1 + G2  G3
#> G1 + G2     0.5 0.5
#> G3          0.2 0.8
build_mcml(three, combine = list(AB = c("G1", "G2"))) # named merge
#> MCML Network
#> ============
#> Type: tna  | Method: sum 
#> Nodes: 4  | Clusters: 2 
#> Transitions: 9 
#>   Macro: 3  | Per-cluster: 6 
#> 
#> Clusters:
#>   AB (2): A, B
#>   G3 (2): C, D
#> 
#> Macro (cluster-level) weights:
#>     AB  G3
#> AB 0.5 0.5
#> G3 0.2 0.8
build_mcml(three, expand = "G3")                      # C and D as clusters
#> MCML Network
#> ============
#> Type: tna  | Method: sum 
#> Nodes: 4  | Clusters: 4 
#> Transitions: 9 
#>   Macro: 9  | Per-cluster: 0 
#> 
#> Clusters:
#>   C (1): C
#>   D (1): D
#>   G1 (1): A
#>   G2 (1): B
#> 
#> Macro (cluster-level) weights:
#>      C      D     G1  G2
#> C  0.0 0.6667 0.3333 0.0
#> D  1.0 0.0000 0.0000 0.0
#> G1 0.0 0.5000 0.0000 0.5
#> G2 0.5 0.0000 0.5000 0.0
```
