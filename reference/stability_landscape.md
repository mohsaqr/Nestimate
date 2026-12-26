# Estimate the stability landscape of a transition network

`stability_landscape()` estimates the ball-in-cup landscape (Scheffer et
al. 2009) of a transition network, which
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws as one
cup per state. Each cup's depth measures the stability of that state,
that is, how long the process stays once it enters. A state with stay
probability `P_ii` is left after `1 / (1 - P_ii)` steps on average,
which is its expected stay or dwell time. Its cup depth is the logarithm
of that time, `-log(1 - P_ii)`, so that dwell time equals `exp(depth)`.
This follows the escape-time law of a particle in a potential well
(Kramers 1940). A state that is left at once has depth `0` and no cup.

The function accepts a `"relative"` or `"frequency"` transition network,
a grouped network with one landscape per group on a shared state order,
or wide sequences themselves. It computes a percentile confidence
interval for every depth by resampling whole sequences.

Depth is a property of the state alone. How much time the process spends
in a state is its `share` of the observed time steps, reported beside
the depth. Where the process goes next appears in the exit
probabilities, returned by `summary(x, table = "exits")`. Those one-step
transition probabilities `P_ij` include stays in the denominator, so a
state's exits sum to `1 - P_ii`. The plot writes them under each cup
when there are two or three states.

With three states, the result also reports the net circulation. Net
circulation is the net probability flux `pi_i * P_ij - pi_j * P_ji`
around the cycle, where `pi` is the stationary distribution.
Stationarity makes this flux equal on all three edges (Schnakenberg
1976), and it is zero for a chain whose every transition is as common as
its reverse. The depths pool every sequence and every time step. To see
whether depths change over time or along a covariate, use
[`landscape_trend()`](https://pak.dynasite.org/Nestimate/reference/landscape_trend.md).
To see how long the process takes to move from one state to another, use
[`passage_time()`](https://pak.dynasite.org/Nestimate/reference/passage_time.md).

## Usage

``` r
stability_landscape(
  x,
  states = NULL,
  iter = 1000L,
  ci_level = 0.95,
  seed = NULL,
  cols = NULL
)

# S3 method for class 'net_landscape'
summary(object, table = c("cups", "exits", "circulation"), ...)

# S3 method for class 'net_landscape'
print(x, digits = 2, ...)

# S3 method for class 'net_landscape'
plot(x, state_colors = NULL, ...)
```

## Arguments

- x:

  For `stability_landscape()`, the transition network or sequences to
  analyze. It accepts a network from
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  with method `"relative"` or `"frequency"` (or a bare network of one),
  a grouped network (such as
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  of a
  [`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)
  result), a `tna` model, a `group_tna` model with one landscape per
  group, or a wide sequence data frame or matrix. The network must count
  one-step transitions (a window wider than one position raises an
  error) and carry its sequences. A network of another method, such as
  `"glasso"`, raises an error. For
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), a result of
  `stability_landscape()`.

- states:

  Every state, each named once, in the order used to draw the landscape,
  such as from least to most engaged. The default is `NULL`, which uses
  alphabetical order. A vector that leaves out, adds, or repeats a state
  raises an error. Changing this vector changes the left-to-right order
  of cups in the plot and tables.

- iter:

  The number of bootstrap resamples of sequences used to build the
  intervals, given as a non-negative whole number. The default is
  `1000`. Setting `0` skips resampling and leaves the intervals as `NA`.

- ci_level:

  The confidence level for the intervals, given as a number between `0`
  and `1`. The default is `0.95`. Changing it widens or narrows the
  intervals.

- seed:

  A random seed used only for this call's resampling. The default is
  `NULL`. The session's random state is restored after the call
  finishes.

- cols:

  For a wide data frame, the columns that hold the sequence positions.
  The default is `NULL`. Supply `cols` when the position columns are not
  a numbered run such as `T1`, `T2`, or when one of them is named
  `action`.

- object:

  For [`summary()`](https://rdrr.io/r/base/summary.html), a result of
  `stability_landscape()`.

- table:

  For [`summary()`](https://rdrr.io/r/base/summary.html), which table to
  return. Accepted values are `"cups"` (the default), `"exits"`, and
  `"circulation"`. Net circulation is defined only for three states, and
  asking for it otherwise raises an error.

- ...:

  Ignored extra arguments.

- digits:

  For [`print()`](https://rdrr.io/r/base/print.html), the number of
  decimal places to display. The default is `2`, and net circulation
  prints with two extra decimal places.

- state_colors:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), colours
  for the states in this figure only. The default is `NULL`, which uses
  the network's colours (set with
  [`set_state_colors()`](https://pak.dynasite.org/Nestimate/reference/set_state_colors.md))
  and Okabe-Ito for any remaining states. A named vector such as
  `c(state = "#0072B2")` overrides the named states; an unnamed vector
  assigns one colour per state in `states` order.

## Value

An object with one landscape per network.
[`print()`](https://rdrr.io/r/base/print.html) shows each state's depth
with its interval, expected stay, stay probability, and share, and the
net circulation for three states, and returns its input invisibly.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
`ggplot` with one panel per network, the intervals as bars, the expected
stay and share written under each cup, and, with three states, the net
circulation and its interval at the top of the panel.

[`summary()`](https://rdrr.io/r/base/summary.html) returns a data frame
whose rows depend on `table`:

- `table = "cups"`: One row per network and state, with columns `group`,
  `state`, `depth`, `ci_lower`, `ci_upper`, `dwell` (expected
  consecutive steps in the state), `stay` (`P_ii`), `share` (share of
  observed time steps in the state), `n_from` (transitions out of the
  state, self-transitions included), and `resamples`.

- `table = "exits"`: One row per network and pair of distinct states,
  with columns `group`, `from`, `to`, `probability` (`P_ij`, stays
  included in the denominator), and `count`.

- `table = "circulation"`: One row per network, with columns `group`,
  `cycle` (the direction of the net flow), `current`, `ci_lower`,
  `ci_upper`, and `resamples` (resamples with a unique stationary
  distribution).

The object contains these fields:

- `fits`: One fit per network, named `"network"` for a single network
  and by group for a grouped one, holding the cups, exits, and
  circulation tables plus sequence and transition counts.

- `states`: The states in drawing order.

- `iter`: The number of bootstrap resamples used.

- `ci_level`: The interval level used.

## Details

### Sequence preparation and resampling

When you pass a network, `stability_landscape()` replays its
per-sequence weighting, concatenation, and boundary markers. A `start`
or `end` boundary marker counts as a state of the landscape. The
concatenated sequences serve as the resampling units.

An end state, or any state seen only at the last position of a sequence,
has no outgoing transitions. Its depth, stay, and dwell are `NA`, and
the plot draws it flat at depth `0` without a cup. The `share` column
counts prepared positions without sequence weighting.

### Intervals and plot layout

In a bootstrap resample where a state is never left, its depth is
infinite, so an upper interval limit can be `Inf`. A resample in which a
state never occurs is omitted from that state's interval, and
`resamples` records how many resamples remain.

In [`plot()`](https://rdrr.io/r/graphics/plot.default.html), only the
cup floors carry data. The curve between them is a smooth join, and
every rim sits at `0`. Exit probabilities are printed under each cup
only when the landscape has two or three states.

### Estimation requirements

The input must contain at least two states and one observed transition,
and a state that is never left raises an error. Scaled or thresholded
networks, and networks whose weights do not match their stored
sequences, are rejected; pass the original sequences to estimate a new
landscape. Latency networks, networks built from an edge list, and
layers of a
[`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
model combined by other than a sum are rejected as well. A single
sequence cannot be resampled when `iter > 0`.

## References

Kramers, H. A. (1940). Brownian motion in a field of force and the
diffusion model of chemical reactions. *Physica*, 7, 284-304.

Scheffer, M., Bascompte, J., Brock, W. A., et al. (2009). Early-warning
signals for critical transitions. *Nature*, 461, 53-59.

Schnakenberg, J. (1976). Network theory of microscopic and macroscopic
behavior of master equation systems. *Reviews of Modern Physics*, 48,
571-585.

## See also

`landscape_surface`, `passage_time`, `markov_stability`

## Examples

``` r
net <- build_network(trajectories, method = "relative")
land <- stability_landscape(net,
  states = c("Disengaged", "Average", "Active"), iter = 20, seed = 1)
land
#> Stability landscape: 3 states, 1 network, 20 resamples
#> 
#> Cups (depth = log of the expected stay; deeper = more stable):
#>       state depth ci_lower ci_upper dwell stay share
#>  Disengaged  0.66     0.52     0.85  1.93 0.48  0.19
#>     Average  0.94     0.86     1.04  2.56 0.61  0.43
#>      Active  1.20     1.04     1.36  3.31 0.70  0.38
#> 
#> Net circulation (per step):
#>   Active -> Average -> Disengaged -> Active: 0.0092 [0.0039, 0.0146]
#> 
#> Exit probabilities: summary(x, table = "exits")
summary(land, table = "exits")
#>     group       from         to probability count
#> 1 network Disengaged    Average  0.39692308   129
#> 2 network Disengaged     Active  0.12000000    39
#> 3 network    Average Disengaged  0.18641811   140
#> 4 network    Average     Active  0.20372836   153
#> 5 network     Active Disengaged  0.03495441    23
#> 6 network     Active    Average  0.26747720   176
# \donttest{
plot(land)

# }
```
