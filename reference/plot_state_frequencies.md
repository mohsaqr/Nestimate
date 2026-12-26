# Plot state frequencies as bars or treemaps

`plot_state_frequencies()` counts how often each state occurs in the
sequences behind a network and draws those shares per group as bars or
treemaps. It returns the chart together with the table of counts. The
function accepts a network object, a grouped network object with one
group per network, a cluster model from
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
with one group per cluster, or an `htna` network with one group per
actor. A single network forms one group named `"all"`, unless it carries
node groups that define the groups. Missing and empty cells are not
counted.

With `style = "stacked"`, which is the default for a single network and
a grouped network, each group appears as one thin bar. States stack by
their share in the same order and colours across every bar. The bars
keep their proportions, so a larger figure does not make them thicker. A
figure height of about 0.6 inch per group plus one inch for the legend
avoids empty space.

With `style = "marimekko"`, which is the default for an `htna` network
and a cluster model, each group forms a treemap whose tile areas match
state shares within that group. Groups in a single or grouped network
appear as panels of one plot with shared state order and colours. Actors
in an `htna` network and clusters in a cluster model usually have their
own states, so each receives a separate treemap and legend when
`legend = "per_facet"`, their default. A cluster model drawn with any
other legend becomes one combined marimekko, with one column per cluster
scaled to its share of all events and its states stacked by their share
within the cluster. With `style = "bars"`, each group becomes a panel of
horizontal bars, one per state.

These shares describe how often states occur, not how they follow one
another. Two groups can share the same state mix yet differ in
transitions. Compare networks for transition differences with
[`permutation()`](https://pak.dynasite.org/Nestimate/reference/permutation.md),
and inspect departures from independence in a grouped network's
group-by-state table with
[`mosaic_plot()`](https://pak.dynasite.org/Nestimate/reference/mosaic_plot.md).

## Usage

``` r
plot_state_frequencies(x, ...)

# S3 method for class 'nestimate_facet_plot'
print(x, ...)

# S3 method for class 'nestimate_facet_list'
print(x, ...)

# S3 method for class 'netobject'
plot_state_frequencies(
  x,
  style = "stacked",
  metric = "prop",
  label = "prop",
  legend = "auto",
  legend_dir = "auto",
  legend_frame = "none",
  sort_states = "frequency",
  colors = NULL,
  label_size = 3.5,
  abbreviate = FALSE,
  include_macro = FALSE,
  combine = "auto",
  ncol = NULL,
  node_groups = NULL,
  state_colors = NULL,
  ...
)

# S3 method for class 'htna'
plot_state_frequencies(
  x,
  style = "marimekko",
  metric = "prop",
  label = "prop",
  legend = "auto",
  legend_dir = "auto",
  legend_frame = "none",
  sort_states = "frequency",
  colors = NULL,
  label_size = 3.5,
  abbreviate = FALSE,
  include_macro = FALSE,
  combine = "auto",
  ncol = NULL,
  node_groups = NULL,
  state_colors = NULL,
  ...
)

# S3 method for class 'mcml'
plot_state_frequencies(
  x,
  style = "marimekko",
  metric = "prop",
  label = "prop",
  legend = "auto",
  legend_dir = "auto",
  legend_frame = "none",
  sort_states = "frequency",
  colors = NULL,
  label_size = 3.5,
  abbreviate = FALSE,
  include_macro = FALSE,
  combine = "auto",
  ncol = NULL,
  node_groups = NULL,
  state_colors = NULL,
  ...
)

# S3 method for class 'netobject_group'
plot_state_frequencies(
  x,
  style = "stacked",
  metric = "prop",
  label = "prop",
  legend = "auto",
  legend_dir = "auto",
  legend_frame = "none",
  sort_states = "frequency",
  colors = NULL,
  label_size = 3.5,
  abbreviate = FALSE,
  include_macro = FALSE,
  combine = "auto",
  ncol = NULL,
  node_groups = NULL,
  state_colors = NULL,
  ...
)

# Default S3 method
plot_state_frequencies(x, ...)

# S3 method for class 'state_freq'
print(x, digits = 1, max_states = 20L, ...)

# S3 method for class 'state_freq'
plot(x, ...)
```

## Arguments

- x:

  The object whose sequence states are counted, such as a single
  network, grouped network, cluster model, or `htna` network built from
  sequences. A `tna` model or `group_tna` from the `tna` package is
  rebuilt as a network from its sequences first; for the print and plot
  methods, `x` is the returned frequency object or a per-panel figure
  object. A network without sequence data raises an error, and so does a
  one-hot or association network. Groups without sequence data are
  omitted in grouped networks and cluster models.

- ...:

  Extra arguments passed to methods. The methods for single, grouped,
  and `htna` networks ignore unused arguments with a warning, whereas
  the cluster model method rejects them; print and plot methods ignore
  them.

- style:

  Controls the chart layout. Use `"stacked"` (default for single and
  grouped networks) for one thin stacked bar per group, `"marimekko"`
  (default for `htna` networks and cluster models) for treemaps or a
  cluster marimekko, or `"bars"` for horizontal bars with the most
  frequent state on top when `sort_states = "frequency"`.

- metric:

  Controls bar length for `style = "bars"`, choosing `"prop"` (default)
  for within-group share or `"freq"` for raw counts. Stacked bars,
  treemaps, and marimekkos always display within-group shares.

- label:

  Controls the single-line text printed on each tile or bar. Accepted
  values are `"prop"` (default, such as `"66.0%"`), `"freq"`
  (`"1,234"`), `"both"` (`"1,234 (66.0%)"`), `"state"` (state name),
  `"all"` (`"Average (66.0%)"`), and `"none"` (no text). In a stacked
  bar, a segment narrower than its text stays unlabelled.

- legend:

  Controls where the colour legend is placed: `"bottom"`, `"top"`,
  `"right"`, `"left"`, `"none"`, or `"per_facet"`. `"auto"` (default)
  chooses `"none"` for bars, `"per_facet"` for `htna` and cluster
  treemaps, and `"bottom"` otherwise. `"per_facet"` draws separate
  treemaps with per-panel legends (on the right with up to two panels,
  at the bottom with more) and restarted colours, falling back to
  `"bottom"` when all groups share the same states or the bars are
  stacked, and to a right legend for `style = "bars"`.

- legend_dir:

  Controls the orientation of legend keys. `"auto"` (default) uses
  horizontal layout for top or bottom legends and vertical layout for
  left or right legends; `"horizontal"` and `"vertical"` force a fixed
  direction.

- legend_frame:

  Controls whether a border surrounds the legend. `"none"` (default)
  leaves it unframed, and `"border"` draws a thin grey rectangle around
  it.

- sort_states:

  Controls state ordering across legends, tiles, and bars. `"frequency"`
  (default) orders states from most to least frequent, `"alpha"` sorts
  alphabetically, and `"none"` keeps first-appearance order from the
  frequency table, which lists each group's states from most to least
  frequent (alphabetically when `abbreviate` or `node_groups` is used).

- colors:

  Deprecated alias for `state_colors` that remains supported with a
  deprecation warning.

- label_size:

  Sets the base text size for tile and bar labels, defaulting to `3.5`.
  When `ggfittext` is installed, this acts as an upper bound because
  labels shrink to fit inside their tiles.

- abbreviate:

  Controls whether state names are shortened with
  [`base::abbreviate()`](https://rdrr.io/r/base/abbreviate.html), which
  drops lowercase vowels and trailing letters while preserving
  distinctness. `FALSE` (default) keeps full names, `TRUE` uses a
  minimum length of three, and a positive integer sets that minimum
  across labels, legends, and the returned table.

- include_macro:

  For cluster models, prepends a `"macro"` group containing state counts
  pooled across all clusters. Defaults to `FALSE` and is ignored for
  other inputs.

- combine:

  Controls layout when per-panel legends are used. `"auto"` (default)
  combines up to three panels into one figure and returns a list for
  four or more panels; `TRUE` always combines them, and `FALSE` always
  returns a list. A combined figure needs `gridExtra` and raises an
  error without it; a list does not.

- ncol:

  Sets the column count for a combined per-panel figure. Defaults to
  `NULL`, which uses one column per panel for up to two panels and two
  columns for more.

- node_groups:

  Maps states to broader categories using a named character vector, such
  as `c(plan = "Regulation", monitor = "Regulation")`. The chart is
  drawn and coloured by those categories while keeping unnamed states as
  themselves, and the returned table keeps one row per state. Defaults
  to `NULL`.

- state_colors:

  Overrides the palette attached to `x` via
  [`set_state_colors()`](https://pak.dynasite.org/Nestimate/reference/set_state_colors.md)
  for this chart only. Accepts an unnamed vector in state order, at
  least one colour per state, or a named lookup such as
  `c(plan = "#0072B2")`, filling unnamed states from the Okabe-Ito
  palette in chart order after skipping named colours. Those states can
  then differ from their usual colours, so name every state whose colour
  must stay fixed. Defaults to `NULL`, which uses the attached palette
  or else Okabe-Ito.

- digits:

  Sets the number of decimal places shown for percentages when printing
  the result, defaulting to `1`.

- max_states:

  Sets the maximum number of states printed per group before folding the
  remainder into a `"(+k more)"` row, defaulting to `20`.

## Value

Returns an object containing the chart, the frequency table (columns
`group`, `state`, `count`, and `proportion`, the share within the
group), and metadata (`style`, `metric`, and source class). The chart is
a `ggplot`, or with per-panel legends a combined figure or a list of
`ggplot`s. Printing it displays per-group event totals and within-group
proportions before drawing the chart, returning the input invisibly;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws only the
chart and returns `NULL` invisibly. Calling
[`state_distribution()`](https://pak.dynasite.org/Nestimate/reference/state_distribution.md)
on the result returns this table, whereas calling it on the network
returns the counts with full state names and, for a cluster model,
without a macro group unless `include_macro = TRUE`. A `tna` model, a
`group_tna`, or a bare network is converted before counting, and any
other class raises an error.

## Details

### Working with the returned object

In a `knitr` document, printing the returned object places the table in
the text and renders the chart at the chunk's size. A list of per-panel
plots produces one figure per panel.

## Examples

``` r
if (requireNamespace("ggplot2", quietly = TRUE)) {
  data(group_regulation_long, package = "Nestimate")
  nw <- build_network(group_regulation_long,
                      method = "relative", format = "long",
                      actor = "Actor", action = "Action",
                      order = "Time", group = "Course")
  res <- plot_state_frequencies(nw)
  print(res)            # tidy frequency table in the console
  plot(res)             # ggplot chart
  head(state_distribution(res))
}
#> State frequencies (style = stacked, source = netobject_group)
#>   Total events: 27,533  |  Groups: 3  |  States: 9
#> 
#> Per-group totals
#>     group  events  share
#>     A      12,390  45.0%
#>     B       9,626  35.0%
#>     C       5,517  20.0% 
#> 
#> Per-state proportions (within group)
#>     group  state       count  share
#>     A      consensus   3,298  26.6%
#>     A      plan        2,805  22.6%
#>     A      discuss     1,960  15.8%
#>     A      emotion     1,517  12.2%
#>     A      cohesion      923  7.4%
#>     A      coregulate    855  6.9%
#>     A      monitor       602  4.9%
#>     A      synthesis     290  2.3%
#>     A      adapt         140  1.1%
#>     B      plan        2,445  25.4%
#>     B      consensus   2,226  23.1%
#>     B      discuss     1,453  15.1%
#>     B      emotion       995  10.3%
#>     B      coregulate    817  8.5%
#>     B      cohesion      590  6.1%
#>     B      monitor       565  5.9%
#>     B      synthesis     274  2.8%
#>     B      adapt         261  2.7%
#>     C      plan        1,373  24.9%
#>     C      consensus   1,273  23.1%
#>     C      discuss       854  15.5%
#>     C      emotion       563  10.2%
#>     C      coregulate    461  8.4%
#>     C      monitor       349  6.3%
#>     C      cohesion      326  5.9%
#>     C      synthesis     165  3.0%
#>     C      adapt         153  2.8% 


#>   group      state count proportion
#> 1     A  consensus  3298 0.26618241
#> 2     A       plan  2805 0.22639225
#> 3     A    discuss  1960 0.15819209
#> 4     A    emotion  1517 0.12243745
#> 5     A   cohesion   923 0.07449556
#> 6     A coregulate   855 0.06900726
```
