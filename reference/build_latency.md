# Estimate a latency network analysis model

`build_latency()`, which is shorthand for
`build_network(method = "latency")`, estimates a latency network
analysis model from a message log. It helps researchers measure how
quickly senders respond to one another in sequences of messages. In the
resulting network, the edge from sender A to sender B holds the average
weight of A's replies to B, where faster replies receive higher weights.
An immediate reply weighs `1`, and the weight falls linearly to `floor`
at `cap` (Templeton et al., 2022).

In
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
the four latency settings are named `latency_floor`, `latency_cap`,
`latency_aggregate`, and `latency_scope`.

## Usage

``` r
build_latency(
  data,
  action,
  time,
  actor = NULL,
  session = NULL,
  order = NULL,
  time_threshold = 900,
  timezone = "UTC",
  floor = 0.5,
  cap = 0.95,
  aggregate = c("mean", "sum"),
  scope = c("global", "actor", "session", "responder"),
  group = NULL,
  scaling = NULL,
  threshold = 0,
  labels = NULL,
  ...
)
```

## Arguments

- data:

  A message log with one row per message, where `action` names the
  sender. It has no default and must be supplied. Changing it changes
  the events used to build the network.

- action:

  The column in `data` that holds each message's sender. It has no
  default and must be supplied. Changing it changes which senders form
  the nodes and edges.

- time:

  The timestamp column used to order events. It has no default and must
  be supplied. Every message needs a timestamp. A gap longer than
  `time_threshold` between consecutive events starts a new sequence.

- actor:

  The column naming who owns each row, such as a person or a team. The
  default is `NULL`. Each actor's events form a sequence that `session`
  or `time_threshold` can split further.

- session:

  The column identifying sessions in an event log. The default is
  `NULL`. Each session forms its own sequence, even when `actor` is
  omitted.

- order:

  The column that breaks ties when events share the same timestamp. The
  default is `NULL`, which keeps tied events in their original row
  order.

- time_threshold:

  The longest gap, in seconds, allowed between two events in the same
  event-log sequence. The default is `900`. Setting it to `FALSE`
  disables gap splitting, so each actor or actor-session stays one
  sequence.

- timezone:

  The Olson time zone applied to timestamps that lack an offset, passed
  to
  [`prepare()`](https://pak.dynasite.org/Nestimate/reference/prepare.md).
  The default is `"UTC"`. Timestamps that already include an offset,
  such as `...Z` or `+02:00`, are converted from that offset instead.

- floor:

  The weight assigned to a reply whose latency is at or above `cap`,
  given as a single number from `0` to `1`. The default is `0.5`.
  Setting `floor` to `1` ignores response time, matching
  [`build_reverse()`](https://pak.dynasite.org/Nestimate/reference/build_reverse.md)
  counts under `aggregate = "sum"`, while `0` gives replies at or past
  the cap zero weight.

- cap:

  The response time at which a reply's weight reaches `floor`. The
  default is `0.95`. A number in `(0, 1]` sets a percentile of reply
  latencies to another sender across `data` (or across every group when
  `group` is set, sharing one cap); a string such as `"120s"` sets a
  fixed cap in seconds, and the resolved cap in seconds is stored on the
  network. A percentile needs at least one reply to another sender and
  must not come out as 0 seconds; otherwise give the cap in seconds.

- aggregate:

  Controls how reply weights for a sender pair are combined into one
  edge weight. The default is `"mean"`, which averages weights to
  reflect typical reply speed. Choosing `"sum"` adds weights so edges
  grow with both speed and reply count.

- scope:

  Controls which units receive their own percentile `cap`. The default
  is `"global"`, which uses one cap for all of `data`. Other options are
  `"actor"` (one cap per `actor` value, which needs `actor`),
  `"session"` (one cap per sequence), and `"responder"` (one cap per
  responding sender); units with fewer than 5 replies to another sender
  fall back to the global cap, and a fixed-second `cap` ignores
  non-global scopes. A message reports both cases.

- group:

  A column used to split the data before estimation. The default is
  `NULL`. Supplying it produces one network per group value as a grouped
  network object.

- scaling:

  Rescaling steps applied to weights after estimation, in the order
  listed. The default is `NULL` (no rescaling), and options can be
  combined such as `c("rank", "minmax")`. Zero weights remain zero under
  every option, and details of each rule appear below.

- threshold:

  A cutoff below which scaled weights are set to zero by absolute value.
  The default is `0` (no thresholding). For example, `scaling = "max"`
  with `threshold = 0.5` removes every edge below half the largest
  weight.

- labels:

  Replacement display labels for nodes, applied after estimation as a
  two-column data frame (`name`, `label`), a named character vector
  `c(name = "label")`, or a named list. The default is `NULL`. It
  updates node display labels, weight-matrix dimension names, states in
  `data`, and names of `initial`, while keeping original names in
  `nodes$name` and leaving unlisted nodes unchanged.

- ...:

  Extra arguments forwarded to
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
  including the time options `unix_time_unit`, `is_unix_time`, and
  `custom_format` from
  [`prepare()`](https://pak.dynasite.org/Nestimate/reference/prepare.md).
  `method`, `start`, `end`, and `params = list(weighted = TRUE)` cannot
  be used.

## Value

The function returns a network object, or a grouped network object when
`group` is supplied, matching
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).
Alongside the weights, it stores the following components:

- `initial`: The initial probabilities.

- `n_replies`: Matrix of reply counts laid out like the weights.

- `median_latency`: Matrix of median reply latencies in seconds laid out
  like the weights.

- `latency_cap_seconds`: The resolved global cap in seconds.

- `latency_unit_caps`: The per-unit caps when `scope` is not `"global"`.

- `latency_time`: Event times in seconds.

[`extract_edges()`](https://pak.dynasite.org/Nestimate/reference/extract_edges.md)
adds each edge's reply count (`n_replies`) and median latency in seconds
(`median_latency`).
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
resamples latency networks by sequence and evaluates stability using the
speed score. The other resampling functions, such as
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md),
refuse a latency network.

## Details

### Reply weights and sequences

The edges come from the directed replies of
[`build_reverse()`](https://pak.dynasite.org/Nestimate/reference/build_reverse.md).
Within each sequence, an event points from its sender (the responder) to
the sender of the preceding event. A sender who posts twice in a row
produces a self-loop on the diagonal using the same rule.

For a reply taking `t` seconds, the weight is
`1 - (1 - f) * min(t / c, 1)`, where `f` is `floor` and `c` is `cap` in
seconds. Shifting all timestamps by a constant leaves weights unchanged.
Changing the time unit also leaves weights unchanged when `cap` is a
percentile.

### Scaling options

- `"minmax"`: Rescales weights to `[0, 1]` over every cell, so with no
  zero cell the smallest weight becomes `0`.

- `"max"`: Divides weights by the largest absolute weight while keeping
  signs.

- `"rank"`: Replaces non-zero weights with their ranks (`1` for the
  smallest; ties share the average rank).

- `"normalize"`: Scales each row so absolute weights sum to `1`, which
  can turn an undirected symmetric matrix into a directed one and keep
  both directions as edges.

## References

Templeton, E. M., Chang, L. J., Reynolds, E. A., Cone LeBeaumont, M. D.,
& Wheatley, T. (2022). Fast response times signal social connection in
conversation. *Proceedings of the National Academy of Sciences*, 119(4),
e2116915119.
[doi:10.1073/pnas.2116915119](https://doi.org/10.1073/pnas.2116915119)

## See also

[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
for every method;
[`build_reverse()`](https://pak.dynasite.org/Nestimate/reference/build_reverse.md)
for the unweighted replies.

## Examples

``` r
build_network(group_regulation_long, method = "latency", actor = "Actor",
              action = "Action", time = "Time")
#> Reply Network (response-latency weighted) [directed]
#>   Weights: [0.694, 0.860]  |  mean: 0.741
#> 
#>   Strongest edges (10 of 78):
#>    from       to        weight
#>    monitor    adapt     0.860 
#>    plan       adapt     0.857 
#>    adapt      cohesion  0.821 
#>    coregulate adapt     0.793 
#>    monitor    synthesis 0.792 
#>    discuss    adapt     0.774 
#>    synthesis  plan      0.770 
#>    adapt      plan      0.769 
#>    coregulate synthesis 0.760 
#>    emotion    synthesis 0.755  
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.
#> 
#>   Latency: weight 1 at 0 s, falling to 0.5 at the cap of 476 s (0.95 percentile)  |  mean per pair  |  25533 replies
build_latency(group_regulation_long, action = "Action", time = "Time",
              actor = "Actor")
#> Reply Network (response-latency weighted) [directed]
#>   Weights: [0.694, 0.860]  |  mean: 0.741
#> 
#>   Strongest edges (10 of 78):
#>    from       to        weight
#>    monitor    adapt     0.860 
#>    plan       adapt     0.857 
#>    adapt      cohesion  0.821 
#>    coregulate adapt     0.793 
#>    monitor    synthesis 0.792 
#>    discuss    adapt     0.774 
#>    synthesis  plan      0.770 
#>    adapt      plan      0.769 
#>    coregulate synthesis 0.760 
#>    emotion    synthesis 0.755  
#> 
#>   extract_edges(include_self = TRUE) lists every edge; extract_transition_matrix() gives the weight matrix;
#>   extract_initial_probs() the initial probabilities.
#> 
#>   Latency: weight 1 at 0 s, falling to 0.5 at the cap of 476 s (0.95 percentile)  |  mean per pair  |  25533 replies
```
