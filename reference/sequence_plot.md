# Draw a sequence index plot, heatmap or distribution plot

`sequence_plot()` draws categorical sequences as one row per sequence
and one coloured cell per time point, or as the share of sequences in
each state at each time point. Three views share one call.

- `type = "heatmap"` (default): a dense carpet with rows ordered by
  `sort` or a dendrogram, using one panel per group (`group`, or the
  groups of a grouped network).

- `type = "index"`: the same layout with optional thin gaps between rows
  and no dendrogram, split into one panel per group (`group`, or the
  clusters of a clustering) on an `ncol` by `nrow` grid.

- `type = "distribution"`: the stacked state distribution over time,
  drawn by
  [`distribution_plot()`](https://pak.dynasite.org/Nestimate/reference/distribution_plot.md).

The function reads wide sequences, event logs (with `action`), networks
built from sequences, clusterings, mixture fits and `tna` models.
`periods` gives one row per actor with the time axis split into days,
weeks or another period. An `mcml` from
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
produces a multichannel figure instead, with a macro `Summary` panel and
one panel per cluster (see Multichannel view of an mcml). That figure
uses ggplot2 and accepts only `type`, `trim`, `state_colors`,
`na_color`, `main`, `time_label` (or `xlab`) and the mcml options
(`normalize`, `na`, `panel`, `expand`, `combine`, `rest`, `rest_label`).
For an `mcml`, `na_color` colours the missing band of the distribution
view only, and the heatmap and index views ignore it. Any other argument
supplied with an `mcml` is ignored with a warning, except `periods`,
which stops with an error. Every other figure uses base graphics.

The plot describes the sequences and does not model them. Row order in a
heatmap comes from `sort` as a display choice, so blocks of similar rows
call for clustering with
[`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)
rather than acting as a clustering on their own. `trim` changes only
what is drawn, never the underlying data.

## Usage

``` r
sequence_plot(
  x,
  type = c("heatmap", "index", "distribution"),
  sort = c("lcs", "frequency", "start", "end", "hamming", "osa", "lv", "dl", "qgram",
    "cosine", "jaccard", "jw"),
  tree = NULL,
  group = NULL,
  periods = NULL,
  period_unit = c("day", "week", "month"),
  fill = c("stretch", "pad"),
  actor = NULL,
  action = NULL,
  time = NULL,
  order = NULL,
  scale = c("proportion", "count"),
  geom = c("area", "bar"),
  na = TRUE,
  normalize = FALSE,
  trim = NULL,
  panel = c("both", "summary", "channels"),
  expand = NULL,
  combine = NULL,
  rest = c("clusters", "pooled", "none"),
  rest_label = "Other states",
  trim_clusterwise = FALSE,
  row_gap = 0,
  dendrogram_width = 1.2,
  k = NULL,
  k_color = "white",
  k_line_width = 2.5,
  state_colors = NULL,
  na_color = "grey90",
  cell_border = NA,
  frame = FALSE,
  width = NULL,
  height = NULL,
  main = NULL,
  show_n = TRUE,
  time_label = "Time",
  xlab = NULL,
  y_label = NULL,
  ylab = NULL,
  tick = NULL,
  ncol = NULL,
  nrow = NULL,
  combined = TRUE,
  legend = NULL,
  legend_size = NULL,
  legend_title = NULL,
  legend_ncol = NULL,
  legend_border = NA,
  legend_bty = "n",
  cols = NULL
)

# S3 method for class 'mcml_sequence_plot'
print(x, ...)
```

## Arguments

- x:

  The sequences to draw, or the multichannel figure of an `mcml` for
  [`print()`](https://rdrr.io/r/base/print.html). Supported inputs for
  `sequence_plot()` are:

  - Event log: A data frame with one row per action and `action` naming
    the action column (with `actor`, `time` and `order` as needed). It
    converts via
    [`prepare()`](https://pak.dynasite.org/Nestimate/reference/prepare.md)
    into one row per actor, or per actor-period with `periods`.

  - Data frame or matrix: One row per sequence and one column per time
    point; for a data frame, `cols` names the position columns when they
    are not a numbered run.

  - Network: A network built from sequences, whose sequence data is
    drawn. A network without sequence data (built from a matrix) stops
    with an error, and a one-hot or association network stops with an
    error.

  - Clustering: Output from
    [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md),
    supplying its sequences, cluster assignments as groups and distance
    matrix as the heatmap dendrogram.

  - Grouped network: Output from
    [`cluster_network()`](https://pak.dynasite.org/Nestimate/reference/cluster_network.md)
    or
    [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
    on a clustering, supplying the full sequences and assignments, or
    for a plain group split, the stacked group sequences labelled by
    group.

  - Mixture fit: Output from
    [`build_mmm()`](https://pak.dynasite.org/Nestimate/reference/build_mmm.md),
    supplying its sequences (or those of its first component model when
    none are stored) with hard assignments as groups.

  - `tna`: A `tna` model whose integer-coded sequences decode to state
    labels. A `group_tna` draws as the group of networks from
    [`as_netobject()`](https://pak.dynasite.org/Nestimate/reference/as_netobject.md),
    one panel per group.

  - `mcml`: Output from
    [`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
    built from sequences (an `mcml` from a matrix stops with an error).
    It draws one panel per cluster plus a macro `Summary` panel. Heatmap
    and index views show each channel's own states solid and other
    clusters as a faded wash; the distribution view draws the stacked
    distribution, and `normalize = TRUE` gives a TraMineR-style
    `seqdplot` where each time point sums to `1`.

- type:

  Selects `"heatmap"` (default), `"index"` or `"distribution"`. Changing
  it switches between a dense row carpet, a gapped/ungapped grouped row
  carpet and a stacked state-share plot.

- sort:

  Controls row ordering in the heatmap and within each index panel.
  `"lcs"` (default) uses Ward (`ward.D2`) clustering on
  longest-common-subsequence distances, and `"hamming"`, `"osa"`,
  `"lv"`, `"dl"`, `"qgram"`, `"cosine"`, `"jaccard"` or `"jw"` do the
  same with that distance. `"frequency"` clusters by state counts, while
  `"start"` and `"end"` sort alphabetically from the first or last time
  point without a dendrogram. In the heatmap, a clustering input uses
  its own distance matrix with its linkage, or `ward.D2` when it was not
  clustered hierarchically (for example with the default `pam`), unless
  `tree` is set.

- tree:

  Supplies an `hclust`, `dendrogram` or `agnes` object with one leaf per
  row to order and draw the heatmap dendrogram, overriding `sort`.
  Default is `NULL`, so `sort` controls ordering.

- group:

  Sets one group label per sequence (`nrow(x)` values) to draw separate
  panels. Default `NULL` uses the groups of a grouped network or
  `group_tna` and the clusters of a clustering or mixture fit, or one
  panel otherwise. With `periods`, it names a column constant within
  actor and gives one panel per value; with an event log, it requires
  `periods`. Panels are titled by their group, and a bare number reads
  `"Cluster <number>"` unless it comes from a `group` column with
  `periods`.

- periods:

  Names a column in the event log or network metadata that splits each
  actor's sequence into period blocks of equal width, with one row per
  actor. Default `NULL` plots sequences as they are; setting it requires
  an event log with `actor` and `action` or an actor-based network, and
  limits `type` to `"heatmap"` or `"index"`.

- period_unit:

  Sets the block length for `periods`: `"day"` (default), `"week"`
  (Monday-labelled) or `"month"` (first-day-labelled). `"day"` keeps the
  column as given, whereas `"week"` and `"month"` require a `Date`, a
  `POSIXct` or `YYYY-MM-DD` text (anything else stops with an error) and
  show a week or month in which nobody acted as an empty block.

- fill:

  Controls how steps fill each block under `periods`: `"stretch"`
  (default) spreads steps across the block, while `"pad"` gives every
  block as many fixed slots as the busiest actor-period, with `NA` in
  unused slots. Repeats merge into one spell unless `cell_border`
  outlines each action, and setting `fill` without `periods` stops with
  an error (an `mcml` warns and ignores it).

- actor, action, time, order:

  Name event-log columns as in
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
  defaulting to `NULL` each. `action` marks `x` as an event log, `actor`
  groups rows by actor, and `time` and `order` order actions (row order
  is used otherwise). Without `periods`, a `time` column also splits an
  actor's actions into sessions at gaps over 15 minutes. `actor`, `time`
  or `order` without `action`, a column that is not in `x`, and a
  missing actor or period stop with an error.

- scale, geom, na:

  Passed to
  [`distribution_plot()`](https://pak.dynasite.org/Nestimate/reference/distribution_plot.md)
  for the distribution view: `scale` (`"proportion"`, the default, or
  `"count"`), `geom` (`"area"`, the default, or `"bar"`) and `na`
  (`TRUE` by default to show missing cells). For an `mcml` distribution,
  `na = FALSE` drops the ended band so active shares stack to 100% (in
  the cluster panels unless `rest = "none"`). A time point where no
  sequence is running stays empty.

- normalize:

  Controls whether an `mcml` distribution rescales each time point to
  sum to `1` within its channel (`TRUE`) or shows prevalence with an
  `NA` band (`FALSE`, default). Changing it to `TRUE` ignores `rest` and
  `na` in the cluster panels.

- trim:

  Cuts the time axis (one number) or both time and rows (two numbers) to
  limit long tails and short rows, defaulting to `NULL`. A fraction in
  `(0, 1)` keeps the busiest time points or period blocks holding that
  share of activity, `>= 1` keeps the first that many, and `NA` leaves
  an axis unchanged. It applies to all three views and to an `mcml`.

- panel:

  Chooses which panels an `mcml` distribution draws: `"both"` (default),
  `"summary"` or `"channels"`. Single-panel modes avoid shared state and
  cluster colours and add a default title; non-`"both"` values fail on
  `mcml` heatmaps and index plots.

- expand:

  Names `mcml` clusters whose member states appear individually in the
  `Summary` panel, or `"all"` / `TRUE` to expand all of them. Default
  `NULL` keys `Summary` by cluster and leaves cluster panels unchanged.

- combine:

  Merges `mcml` clusters into one channel, defaulting to `NULL`. A
  character vector merges one group and a list merges several, labelled
  by their names (by default `"A + B"`). Merged groups act as one
  cluster across panels and keys, and `expand` runs after merging. An
  unknown cluster, a group of fewer than two, or a cluster in two groups
  stops with an error.

- rest:

  Sets how each `mcml` cluster panel shows time spent in other clusters:
  `"clusters"` (default), `"pooled"` or `"none"`. `"none"` also drops
  the `NA` band in distribution views, leaving height equal to the share
  of subjects in that cluster. The `Summary` panel is unaffected.

- rest_label:

  Sets the legend label for other-cluster time in an `mcml`, defaulting
  to `"Other states"`. It cannot match a state name, cluster name or
  `"NA"`, and using `combine`, `expand`, `rest` or `rest_label` on
  non-`mcml` inputs stops with an error.

- trim_clusterwise:

  Decides whether fractional `trim` on a grouped view without `periods`
  uses one pooled cut (`FALSE`, default) or per-group cuts (`TRUE`).
  `FALSE` keeps all panels at the same width with aligned time axes,
  `TRUE` can give panels of different widths, and absolute `trim`
  ignores it.

- row_gap:

  Sets the vertical gap between index-view rows as a fraction of row
  height in `[0, 1)`. Default `0` keeps rows flush; larger values like
  `0.15` add visible dividers.

- dendrogram_width:

  Sets the heatmap dendrogram width against a carpet width of `4`,
  defaulting to `1.2`. It applies only when a dendrogram is drawn.

- k:

  Sets the number of clusters (`2` to `nrow - 1`) used to cut the
  heatmap dendrogram with horizontal lines. Default `NULL` draws no
  cuts, and panels with `k` rows or fewer get no lines. It is ignored
  without a dendrogram and in the other views.

- k_color:

  Sets the colour of the dendrogram cut lines, defaulting to `"white"`.
  Changing it alters separator contrast over the carpet.

- k_line_width:

  Sets the line width of the dendrogram cut lines, defaulting to `2.5`.
  Changing it thickens or thins the separators.

- state_colors:

  Sets fill colours as an unnamed vector in `sort(unique(...))` order or
  a named lookup, defaulting to `NULL` (which reads
  [`set_state_colors()`](https://pak.dynasite.org/Nestimate/reference/set_state_colors.md)
  on `x` if present). Unnamed keys receive Okabe-Ito colours (repeating
  after nine), unused names drop with a message, and `mcml` names can
  target clusters or combined labels.

- na_color:

  Sets the colour for missing cells, defaulting to `"grey90"` (`"white"`
  with `periods` unless supplied). For `mcml` objects, it affects only
  the distribution missing band.

- cell_border:

  Sets the border colour around each cell, defaulting to `NA` (no
  border). Supplying `"white"` outlines discrete steps in `periods`
  views.

- frame:

  Controls whether a border box surrounds each panel (`FALSE` by
  default). Axis ticks and labels still appear when `FALSE`.

- width, height:

  Set graphics device dimensions in inches in interactive sessions,
  defaulting to `NULL`. Supplying either opens a new device (the other
  defaults to `7`); knitr chunks ignore them in favour of `fig.width`
  and `fig.height`.

- main:

  Sets the overall plot title, defaulting to `NULL` (showing only
  `n = N` when `show_n = TRUE`). With multiple groups it appears once
  above the panels, and is omitted when `combined = FALSE`.

- show_n:

  Controls whether `"(n = N)"` is appended to titles (`TRUE` by
  default). Setting `FALSE` removes sample-size suffixes.

- time_label, xlab:

  Set the x-axis label (`xlab` wins when both are given), defaulting to
  `"Time"` or the `periods` column name. Changing them renames the
  horizontal axis.

- y_label, ylab:

  Set the distribution y-axis label (`ylab` wins as an alias),
  defaulting to `NULL` (`"Proportion"` or `"Count"` from `scale`).
  Changing them overrides the default axis text.

- tick:

  Labels every `tick`-th time point on the x-axis. Default `NULL` thins
  labels to about 15.

- ncol, nrow:

  Set the panel grid for grouped views, defaulting to `NULL`. For `G`
  groups, `ncol` is then `ceiling(sqrt(G))` and `nrow` is
  `ceiling(G / ncol)`; with one given, the other follows. `ncol * nrow`
  must be at least `G`, also with `combined = FALSE`, where the grid
  does not affect the layout.

- combined:

  Controls whether grouped views share one figure (`TRUE`, default) or
  draw one page per group (`FALSE`). Single-group figures ignore it.

- legend:

  Sets legend placement to `"right"`, `"bottom"` or `"none"`. Default
  `NULL` resolves to `"right"` for every view.

- legend_size:

  Sets legend text size, defaulting to `NULL` (scaled with device width
  between `0.65` and `1.2`). Supplying a value fixes the text scale.

- legend_title:

  Sets the legend title, defaulting to `NULL` (no title). Changing it
  adds a heading above the swatches.

- legend_ncol:

  Sets the number of legend columns, defaulting to `NULL` (one row at
  bottom, one column at right). Changing it wraps swatches into the
  requested columns.

- legend_border:

  Sets swatch border colours in the legend, defaulting to `NA` (no
  border). Changing it outlines each key box.

- legend_bty:

  Sets the legend box style to `"n"` (no box, default) or `"o"` (boxed).
  Changing it toggles the outer legend frame.

- cols:

  Names position columns for a wide data frame, defaulting to `NULL`. It
  is required when columns are not a numbered run (`T1`, `T2`, ...),
  when a column is named `action`, or when extra columns sit beside
  them. Given for any other input it stops with an error, except for an
  `mcml`, which ignores it with a warning.

- ...:

  Ignored by the [`print()`](https://rdrr.io/r/base/print.html) method.

## Value

For an `mcml`, returns the stacked multichannel figure with one legend
per channel: a `gtable` when more than one channel is drawn, or a
`ggplot` when `panel = "summary"` leaves one channel. Its
[`print()`](https://rdrr.io/r/base/print.html) method draws on a new
page and returns its input invisibly.

For all other inputs, draws with base graphics and invisibly returns a
list whose entries depend on the view:

- Heatmap: `ord` (the row order plotted, as integer indices), `codes`
  (the integer-coded, trimmed sequence matrix), `palette`, `levels` (the
  state labels, parallel to `palette`), `sort_used` (the ordering
  applied, `"net_clustering"` when a clustering dendrogram is used),
  plus `groups` (the panel labels) and `orders` (the row indices of each
  panel) when grouped.

- Index: `codes`, `palette`, `levels`, `orders` (one row order per
  panel, indexing the original rows) and `groups`.

- Periods: `ord` (the row order of the actors), `codes` (one row per
  actor and one column per period slot in the `fill = "pad"` layout,
  named `"<period>.<slot>"`), `palette`, `levels`, `periods` (the period
  labels in plotted order, after `trim`) and `fill`, plus `groups` and
  `orders` when there is one panel per group.

- Distribution: `counts`, `proportions`, `levels`, `palette` and
  `groups` from
  [`distribution_plot()`](https://pak.dynasite.org/Nestimate/reference/distribution_plot.md).

## Details

### Period blocks and inputs

With `periods`, each actor-period pair must contain one sequence, and
missing actor or period values are rejected. A network not built with
`session = periods` has its sequences split by the period of every
event. Ticks mark the period boundaries, each label sits under its
block, and `tick` thins the labels. A `Date` column creates one block
per calendar day from first to last, whole numbers create one block per
integer, factors follow their levels (an unused level is an empty
block), numbered labels like `"day 1"` and `"day 10"` sort numerically,
and other columns are sorted. A day or number on which nobody acted is
an empty block. Under `period_unit = "day"`, `POSIXct` and text columns
keep only observed values without empty gap blocks, so convert them with
[`as.Date()`](https://rdrr.io/r/base/as.Date.html) for calendar days;
`"week"` and `"month"` require date or `"2026-03-05"` text values and
include empty intervals.

With `fill = "stretch"`, one step fills the block and three steps take a
third each, so the cell width differs between actors. With
`fill = "pad"`, a slot is the same step position for every actor, and
minor ticks mark the slots when there are at most 60 in all.

A grouped network, clustering or mixture fit creates one panel per group
or cluster under `periods`, repeating an actor in each panel where they
appear. Heatmap dendrograms order each panel separately. Without
`periods`, a clustering with a distance matrix stays one carpet unless
`group` is supplied. An explicit `tree` always gives one carpet, and
`group` with `tree` is rejected in the heatmap.

### Trimming and palettes

For `trim`, the first value may be a fraction in `(0, 1)` (keeping the
busiest time points or periods that reach that share of observed
activity, ties to the earlier slot) or `>= 1` (keeping the first that
many slots). With a fraction, the other time points are removed wherever
they sit, and the kept ones close up under their own labels. The second
value shortens each row within the kept span without dropping rows:
`>= 1` keeps each row's first that many observed states and a fraction
its first share of them. The rest of the row is drawn as missing. `NA`
leaves an axis untouched.

For `state_colors`, named entries override their matching keys, while an
unnamed vector gives one colour per state in `sort(unique(...))` order.
Any remaining keys receive Okabe-Ito colours in sorted key order,
skipping colours already assigned to named entries, so they can differ
from their default colours. With the states Active, Average and
Disengaged, `c(Active = "red")` gives Average and Disengaged `"#E69F00"`
and `"#56B4E9"`, the default colours of Active and Average. Name every
key whose colour must stay fixed.

For an `mcml`, a cluster name colours its `Summary` band and its faded
band in the other panels, a group merged by `combine` is named by its
label, and `rest_label` is a key too.

### Multichannel view of an mcml

An `mcml` built from sequences stores, for every cluster, the full
sequence matrix with other clusters' states blanked out. Each cluster
acts as a channel in a stacked figure:

- `Summary`: The macro sequence showing each subject's cluster at every
  time point.

- Cluster panels: Each cluster's own states plus time subjects spend in
  other clusters.

Options apply in order so each sees the previous result:

1.  `combine` merges clusters into one channel throughout the figure
    without mutating `x`.

2.  `expand` opens clusters (including merged labels) into member states
    in `Summary` only.

3.  `rest` and `rest_label` control other-cluster bands
    (`"<cluster> (<rest_label>)"`, pooled `rest_label` or none).

4.  `na` (distribution only) keeps (`TRUE`) or drops (`FALSE`) the ended
    `NA` band, and without it every panel stacks to 100% unless
    `rest = "none"`; `normalize = TRUE` rescales cluster panels to their
    own states and ignores `rest` and `na`.

`panel` selects `Summary` or cluster panels alone, and `trim` cuts the
time axis across all panels together.

## See also

`distribution_plot`, `build_clusters`, `build_mcml`

## Examples

``` r
sequence_plot(trajectories)


# \donttest{
sequence_plot(trajectories, type = "index")

sequence_plot(trajectories, type = "distribution")


# One row per student, one block per day; each day's actions fill it.
daily <- data.frame(
  student = rep(c("s1", "s2", "s3"), times = c(5, 9, 6)),
  day     = c("d1", "d2", "d2", "d3", "d3",
              "d1", "d1", "d2", "d2", "d2", "d3", "d3", "d3", "d3",
              "d1", "d1", "d1", "d2", "d3", "d3"),
  action  = c("plan", "read", "write", "read", "plan",
              "read", "read", "plan", "write", "write", "read", "plan",
              "write", "read", "plan", "plan", "write", "read", "write",
              "read"))
sequence_plot(daily, actor = "student", action = "action", periods = "day")

sequence_plot(daily, actor = "student", action = "action", periods = "day",
              fill = "pad", type = "index")


# The same from a network built with the period as its session.
daily_net <- build_network(daily, method = "relative", actor = "student",
                           action = "action", session = "day")
sequence_plot(daily_net, periods = "day")


# A grouped network gives one panel per group.
daily$class <- ifelse(daily$student == "s3", "B", "A")
class_net <- build_network(daily, method = "relative", actor = "student",
                           action = "action", session = "day",
                           group = "class")
sequence_plot(class_net, periods = "day")


# Multichannel MCML view: one channel per cluster + a macro Summary.
fit <- build_mcml(
  group_regulation_long,
  clusters = list(Cognitive  = c("discuss", "synthesis", "consensus", "cohesion"),
                  Regulation = c("plan", "monitor", "adapt", "coregulate"),
                  Affective  = "emotion"),
  actor = "Actor", action = "Action", time = "Time")
sequence_plot(fit)                                          # multichannel carpet


# Shape the multichannel view (see the section above).
sequence_plot(fit, type = "distribution",
              combine = list(Task = c("Cognitive", "Regulation")),
              expand = "Task")                              # merge, then open
#> `state_colors`: 2 of 12 names are not drawn by this plot and were dropped: Cognitive, Regulation.


# Colour by name: one state, one cluster, one combined group. Everything
# not named takes the next free colour.
sequence_plot(fit, type = "distribution",
              combine = list(Task = c("Cognitive", "Regulation")),
              state_colors = c(Task = "#0072B2", Affective = "#D55E00",
                               emotion = "#CC79A7"))

# }
```
