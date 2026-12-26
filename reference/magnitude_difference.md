# Measure how far frequency and probability networks disagree

`magnitude_difference()` compares two network summaries built from the
same sequence data: raw transition counts and row-conditional
probabilities. In transition network analysis, the count network (FTNA)
is built with `build_network(method = "frequency")`, and the probability
network (TNA) is built with `build_network(method = "relative")`. The
function places both weight matrices on a common scale and returns the
discrepancy for each edge.

The two views rank edges differently because probability networks divide
each count by the total departures from its source state. A frequent
source state can produce a large count with a modest probability,
whereas a rare source state can produce a high probability from a small
count. Large differences mark edges whose prominence depends on the view
reported. They say nothing about sampling uncertainty, which
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md)
estimates for each view.

## Usage

``` r
magnitude_difference(
  data,
  actor = NULL,
  action = NULL,
  time = NULL,
  metric = c("abs_diff", "chord_dist", "atanh_diff", "geom_norm_diff", "cv_inflation"),
  scale = c("tna_range", "rank_minmax", "minmax", "none"),
  format = c("auto", "long", "wide")
)

# S3 method for class 'magnitude_difference'
print(x, ...)

# S3 method for class 'magnitude_difference'
summary(object, n = NULL, ...)

# S3 method for class 'magnitude_difference'
plot(
  x,
  type = c("stacked", "circular"),
  min_show = 0.01,
  title = NULL,
  state_colors = NULL,
  ...
)
```

## Arguments

- data:

  A data frame containing either a long event log or wide sequences.

- actor:

  Column name for actors in a long event log, passed to
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).
  The default is `NULL`.

- action:

  Column name for actions in a long event log, passed to
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).
  The default is `NULL`, and omitting it with `format = "auto"` treats
  the input as wide sequences. Column names are not read, so a table
  whose roles cannot be told is refused, and so is a name that is not a
  column of `data`.

- time:

  Column name for ordering events within a long event log, passed to
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).
  The default is `NULL`.

- metric:

  Discrepancy metric applied to the two scaled weight vectors. The
  default is `"abs_diff"` (absolute difference). `"chord_dist"` computes
  the absolute difference after scaling each vector to unit length.
  `"atanh_diff"` computes the absolute difference after applying
  [`atanh()`](https://rdrr.io/r/base/Hyperbolic.html), the Fisher z
  transform. It caps values at `1 - 1e-6`, expects weights in `[0, 1)`,
  and is not meaningful with `scale = "none"`. `"geom_norm_diff"`
  divides each vector by the geometric mean of its weights plus `0.001`
  before taking the absolute difference, which allows zeros and
  magnifies small edges. `"cv_inflation"` divides each vector by its
  standard deviation, floored at `0.001`, before taking the absolute
  difference.

- scale:

  Rule used to align the two weight matrices before computing
  differences. The default is `"tna_range"`, which rescales the
  frequency weights linearly into the `[min, max]` range of the
  probability weights while leaving the probability weights unscaled.
  `"rank_minmax"` replaces each matrix's entries with ranks scaled to
  `[0, 1]`. `"minmax"` scales each matrix separately to `[0, 1]`, so the
  two maxima map to the same value although their native ranges differ.
  `"none"` leaves both weight matrices unscaled.

- format:

  Input layout passed to
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).
  The default is `"auto"`, which reads wide sequences when `action` is
  `NULL`, and reads a long event log otherwise. `"long"` requires
  `action`, and `"wide"` forces wide reading.

- x:

  A fitted result passed to
  [`print()`](https://rdrr.io/r/base/print.html) or
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- ...:

  Additional arguments forwarded to the drawing backend in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), and ignored
  by [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html).

  - For `type = "stacked"`: `threshold` (the magnitude marked "small" in
    the colour key, by default 10% of the largest), the radii `r_inner`,
    `r_outer`, and `gap_rad`, and the label settings `label_offset`,
    `label_size`, and `src_label_size`.

  - For `type = "circular"`: `self_loops` (default `TRUE`),
    `label_offset`, and `edge_curve`.

- object:

  A fitted result passed to
  [`summary()`](https://rdrr.io/r/base/summary.html).

- n:

  Maximum number of edges returned by
  [`summary()`](https://rdrr.io/r/base/summary.html), ordered from
  largest to smallest difference. The default is `NULL`, which returns
  all edges.

- type:

  Plot layout for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). The default
  is `"stacked"`, which draws a polar portrait with one sector per
  source state and one wedge per edge, shaded grey up to the smaller
  scaled weight and coloured by the difference up to the larger.
  `"circular"` draws a chord-style diagram of `tna - ftna`, with colour
  for sign and width and opacity for magnitude.

- min_show:

  Fraction of the largest difference below which edges are omitted when
  `type = "circular"`. The default is `0.01`.

- title:

  Plot title for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). The default
  is `NULL`, which names the metric and scaling rule.

- state_colors:

  Source-state colours for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) when
  `type = "stacked"`, used for this figure only and either named, as in
  `c(state = "#0072B2")`, or ordered to match `states`. The default is
  `NULL`, which uses Okabe-Ito colours in alphabetical order.

## Value

A result object containing:

- `edges`: Data frame with one row per ordered pair of states and
  columns `from`, `to`, `ftna`, `tna`, `signed` (`tna - ftna`), and
  `value`. The columns `ftna` and `tna` hold the scaled weights, and
  `value` holds the chosen metric.

- `metric`: Name of the discrepancy metric used.

- `scale`: Name of the scaling rule used.

- `weights_ftna`: Scaled frequency weight matrix.

- `weights_tna`: Scaled probability weight matrix.

- `states`: Character vector of state names.

[`summary()`](https://rdrr.io/r/base/summary.html) returns a data frame
with columns `from`, `to`, `ftna`, `tna`, `signed`, and `value`, sorted
by descending `value` with ties broken by `from` and `to`. Positive
`signed` values indicate edges larger in the probability view than in
the count view. [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
returns a `ggplot` object.

## Details

A single call to `magnitude_difference()` builds both views on the same
data, aligns their weights, and tabulates every ordered pair of states,
including self-transitions and pairs with zero weight.

### Scaling and metrics

`"tna_range"` rescales the frequency matrix into the range of the
probability matrix while keeping the probability matrix unchanged. That
puts the difference in probability units. The other scaling options
transform both matrices by the same rule. A matrix whose weights are all
equal has no range to rescale and maps to the middle of the target
range. That is `0.5`, or the middle of the probability range for
`"tna_range"`.

### Plotting

In `type = "stacked"`, edges whose scaled weight is `0` in both views
are omitted from the drawing. In
[`print()`](https://rdrr.io/r/base/print.html), the console summary
reports the metric, scaling rule, states, edge count, and the minimum,
quartiles, mean, and maximum of `edges$value`, then returns `x`
invisibly.

## See also

[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
[`compare_model()`](https://pak.dynasite.org/Nestimate/reference/compare_model.md)

## Examples

``` r
data(group_regulation_long, package = "Nestimate")
fit <- magnitude_difference(group_regulation_long,
                            actor = "Actor", action = "Action",
                            time = "Time")
print(fit)
#> magnitude_difference object
#>   metric: abs_diff   scale: tna_range 
#>   states (9):  adapt, cohesion, consensus, coregulate, discuss, emotion, monitor, plan, synthesis
#>   edges: 81 
#>   magnitude-difference summary (abs_diff):
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#> 0.00000 0.01143 0.03002 0.06035 0.06894 0.42910 
summary(fit, n = 5)
#>        from        to       ftna       tna    signed     value
#> 1     adapt consensus 0.04830269 0.4774067 0.4291040 0.4291040
#> 2 synthesis consensus 0.06042805 0.4662577 0.4058296 0.4058296
#> 3  cohesion consensus 0.16776736 0.4979351 0.3301677 0.3301677
#> 4   monitor   discuss 0.10694175 0.3754361 0.2684944 0.2684944
#> 5     adapt  cohesion 0.02762993 0.2730845 0.2454545 0.2454545
# \donttest{
# The polar portrait shows which edges row-normalization promotes.
plot(fit)                       # stacked polar portrait

plot(fit, type = "circular")    # chord-style diagram

# }
```
