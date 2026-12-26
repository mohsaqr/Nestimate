# Trace a stability landscape across a sequence measure

`landscape_surface()` traces the cups of
[`stability_landscape()`](https://pak.dynasite.org/Nestimate/reference/stability_landscape.md)
across a second axis. That axis is a per-sequence measure from
[`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md),
such as `longitudinal_entropy`. The function returns the cup depth of
every state at each point along that axis.

At each of `n_grid` values of the measure, the function weights
sequences with a tricube kernel. The weights depend on distance to the
grid value among the `k` nearest sequences (Cleveland, 1979). From the
weighted pooled transitions, it computes each state's cup depth as
`-log(1 - P_ii)`, the log of its expected stay.

With the default measure, `longitudinal_entropy`, moving up the axis
goes from the most stable to the most volatile sequences. For measures
where higher values mean greater stability (self-loop tendency, spell
durations, initial-state persistence, dominant-state share), the
direction reverses. Several measures produce one surface each, and a
grouped network produces one set per group.

Because the measures come from the same sequences as the depths, the
most stable sequences have deep cups by construction. Self-loop tendency
is especially close to the stay probabilities. The surface shows which
cup deepens as stability rises.

A slice's `effective_n`, equal to `(sum w)^2 / sum w^2`, shows how many
sequences support it. A warning flags slices that rest on fewer than
five effective sequences. To track change over time rather than across
sequences, use
[`landscape_trend()`](https://pak.dynasite.org/Nestimate/reference/landscape_trend.md).

## Usage

``` r
landscape_surface(
  x,
  measure = "longitudinal_entropy",
  states = NULL,
  k = 30L,
  n_grid = 25L,
  cols = NULL
)

# S3 method for class 'net_landscape_surface'
summary(object, ends = TRUE, ...)

# S3 method for class 'net_landscape_surface'
print(x, digits = 2, ...)

# S3 method for class 'net_landscape_surface'
plot(x, max_stay = 50, theta = 10, phi = 30, ncol = NULL, ...)
```

## Arguments

- x:

  The network or sequences to trace. For `landscape_surface()`, pass a
  transition network from
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  with method `"relative"` or `"frequency"` (or a cograph network of
  one), a grouped network, a `tna` model, a `group_tna` model, or a wide
  sequence data frame or matrix. Grouped input gives one landscape per
  group. The network must count one-step transitions and carry its
  sequences; a window wider than one position is not accepted, and
  another method such as `"glasso"` is not accepted. For
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), pass a
  fitted surface object.

- measure:

  The per-sequence measures to trace, one surface each. Supply one or
  more numeric column names from
  [`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md);
  the default is `"longitudinal_entropy"`. A non-numeric column name or
  a measure that is constant across sequences is rejected.

- states:

  Every state name, each listed once, in drawing order. The default is
  `NULL`, which uses alphabetical order. Omitting, adding, or repeating
  a state is rejected.

- k:

  The number of nearest sequences weighted in each slice, at least `5`.
  The default is `30`, capped at the number of usable sequences.

- n_grid:

  The number of slices, at least `2`, spaced evenly between the 5th and
  95th percentiles of `measure`. If those percentiles coincide for a
  non-constant measure, the function uses the full range. The default is
  `25`.

- cols:

  For a wide data frame, the columns that hold the sequence positions.
  You need `cols` when the columns are not a numbered run such as `T1`,
  `T2`, or when one column is named `action`; omitting it then raises an
  error. The default is `NULL`.

- object:

  For [`summary()`](https://rdrr.io/r/base/summary.html), the fitted
  surface object to summarize.

- ends:

  Controls what [`summary()`](https://rdrr.io/r/base/summary.html)
  returns. When `TRUE` (the default), it compares the low and high ends
  of each measure; when `FALSE`, it returns every slice.

- ...:

  Ignored arguments.

- digits:

  For [`print()`](https://rdrr.io/r/base/print.html), the number of
  decimal places to display. The default is `2`.

- max_stay:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), the
  longest expected stay drawn, in steps, as a number greater than `1`.
  Cups whose expected stay exceeds `max_stay` (including states never
  left in a slice) are drawn at `log(max_stay)`, which acts only as a
  display floor. The default is `50`.

- theta, phi:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), the
  viewing angles passed to
  [`graphics::persp()`](https://rdrr.io/r/graphics/persp.html). The
  defaults are `10` and `30`.

- ncol:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), the
  number of panels per row. The default is `NULL`, which uses one column
  per measure and one row per network.

## Value

A surface object. [`print()`](https://rdrr.io/r/base/print.html)
displays each state's depth at the low and high ends of each measure and
the range of effective sequences per slice, then returns the input
invisibly. [`summary()`](https://rdrr.io/r/base/summary.html) returns a
data frame: with `ends = TRUE`, one row per network, measure, and state
with `group`, `measure`, `state`, `low_value`, `depth_at_low`,
`high_value`, and `depth_at_high`; with `ends = FALSE`, one row per
network, measure, slice, and state with `group`, `measure`, `value`,
`state`, `depth`, `dwell` (the expected stay in steps), and
`effective_n`. [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
draws one perspective surface per network and measure on a shared depth
scale, placing the most stable end in front (or the low end when no
stability direction is defined) and shading from green (deep) to orange
(shallow), then returns the input invisibly.

The object contains these fields:

- `slices`: Every slice, matching `summary(x, ends = FALSE)`.

- `states`: The states, in drawing order.

- `measure`, `groups`: The traced measures and the network names
  (`"network"` for a single network).

- `k`: The number of nearest sequences per slice.

## Details

Network input replays the network's per-sequence weighting,
concatenation, and boundary markers. Concatenated sequences are weighted
as one unit. Scaled, thresholded, or otherwise modified networks whose
weights no longer match their stored sequences are rejected; pass the
original sequences to estimate a new landscape.

Sequences with fewer than two observed positions, or with a missing
value on `measure`, are excluded. At least five sequences must remain.
The kernel's half-width is the distance to the `k`-th nearest sequence,
with a floor of `1/50` of the measure's range. When the `k` nearest
sequences all sit at that distance, they receive equal weight.

A state with no outgoing transition in a slice has an `NA` depth and
leaves a gap in the surface. A state never left in a slice has an
infinite depth.

## References

Cleveland, W. S. (1979). Robust locally weighted regression and
smoothing scatterplots. *Journal of the American Statistical
Association*, 74, 829-836.

Kramers, H. A. (1940). Brownian motion in a field of force and the
diffusion model of chemical reactions. *Physica*, 7, 284-304.

## See also

[`stability_landscape()`](https://pak.dynasite.org/Nestimate/reference/stability_landscape.md),
[`sequence_metrics()`](https://pak.dynasite.org/Nestimate/reference/sequence_metrics.md).

## Examples

``` r
net <- build_network(trajectories, method = "relative")
surf <- landscape_surface(net, measure = "longitudinal_entropy",
  states = c("Disengaged", "Average", "Active"))
surf
#> Landscape surface: 3 states, 1 network x 1 measure, 30 nearest sequences per slice
#> 
#> Cup depth (log of the expected stay) at the low and the high end of each measure:
#>               measure      state  low depth_at_low high depth_at_high
#>  longitudinal_entropy Disengaged 0.11         1.96 0.96          0.58
#>  longitudinal_entropy    Average 0.11         1.42 0.96          0.57
#>  longitudinal_entropy     Active 0.11         3.03 0.96          0.53
#> 
#> Effective sequences per slice: network 12.9-25.5
# \donttest{
plot(surf)

# }
```
