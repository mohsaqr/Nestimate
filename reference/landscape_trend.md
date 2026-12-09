# Trace a stability landscape along time, periods or a covariate

`landscape_trend()` traces the landscape of
[`stability_landscape()`](https://pak.dynasite.org/Nestimate/reference/stability_landscape.md)
along a second axis and returns the height of every state, with a
bootstrap interval, at each point of that axis. The axis is either time,
`along = "phase"`: the landscape is estimated from the transitions
inside a window of time steps that slides one step at a time, by default
20% of the sequence length (`window = 0.2`); or a numeric per-sequence
covariate such as a grade, `along = "grade"`: at each value of the
covariate it comes from the `k` nearest sequences, weighted by a tricube
kernel (Cleveland 1979). `periods = "day"` uses the periods in the data
instead: one landscape per day (week, session, ...), from the
transitions inside it. Intervals come from resampling whole sequences
(whole actors with `periods`), and the same resamples serve every
window, slice or period. A grouped network gives one trend per group.

Two heights are available. `depth = "stay"` (default) is the depth of
[`stability_landscape()`](https://pak.dynasite.org/Nestimate/reference/stability_landscape.md),
the log of each state's expected stay, \\-\log(1 - P\_{ii})\\; a window
as long as the sequences gives that function's values.
`depth = "occupancy"` is the quasi-potential \\-\log \pi_i\\ of the
stationary distribution, with ridges at \\-\log\\ of the symmetrised
probability flux \\(\pi_i P\_{ij} + \pi_j P\_{ji}) / 2\\ between
neighbouring states (Wang et al. 2008): a low cup is a state the process
spends much of its time in, a high ridge a switch it rarely makes.

Consecutive windows share all but one step and neighbouring slices most
of their sequences, so neighbouring points are not independent. Along a
covariate, each point describes the sequences with values near it; the
trend is an association with the covariate, not its effect.

## Usage

``` r
landscape_trend(
  x,
  along = "phase",
  depth = c("stay", "occupancy"),
  states = NULL,
  window = 0.2,
  window_limits = c(3, Inf),
  k = 30L,
  n_grid = 20L,
  iter = 500L,
  ci_level = 0.95,
  seed = NULL,
  cols = NULL,
  periods = NULL
)

# S3 method for class 'net_landscape_trend'
summary(object, table = c("heights", "flows", "circulation"), ...)

# S3 method for class 'net_landscape_trend'
print(x, digits = 2, ...)

# S3 method for class 'net_landscape_trend'
plot(
  x,
  type = c("lines", "surface", "circulation", "timeline", "rings", "wheel"),
  theta = NULL,
  phi = 30,
  arrows = c("supported", "all", "none"),
  state_colors = NULL,
  min_share = 0.1,
  ...
)
```

## Arguments

- x:

  The network or sequences: a transition network from
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  with method `"relative"` or `"frequency"` (or a bare `cograph_network`
  of one), a grouped one (`netobject_group`), a `tna` model or a
  `group_tna` (one landscape per group), or a wide sequence data frame.
  A covariate is read from the network's metadata, which
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  fills with the numeric columns of a wide data frame, or from a data
  frame's columns beside the positions. A network must count one-step
  transitions (a window wider than one position raises an error) and
  carry its sequences; a network of another method (for example
  `"glasso"`) raises an error of class `nestimate_not_markov`. For the
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods: a
  `net_landscape_trend` object.

- along:

  The axis: `"phase"` (default), or the name of a numeric per-sequence
  covariate. A name that is not a numeric covariate of the sequences, a
  covariate that is the same for every sequence, or one that varies
  within a concatenated sequence raises an error of class
  `nestimate_bad_input`.

- depth:

  The height: `"stay"` (default) or `"occupancy"`, as described above.

- states:

  Every state, each named once, in drawing order; with
  `depth = "occupancy"` it also sets which states share a ridge. Default
  `NULL`, the alphabetical order. A vector that leaves out, adds or
  repeats a state raises an error of class `nestimate_bad_input`.

- window:

  With `along = "phase"`: the time steps per window. A number between 0
  and 1 is a share of the sequence length (of the shortest group's, for
  a grouped network, so that every group has the same windows), rounded
  half up and kept within `window_limits` and below the length, so that
  at least two windows remain. A whole number of at least 2 is the
  number of time steps itself, used as given. Default `0.2`: 3 steps for
  15, 10 for 50. A window longer than the sequences raises an error of
  class `nestimate_bad_input`. Not used with a covariate, but still
  checked.

- window_limits:

  With a share `window`: the smallest and the largest window, in time
  steps. Default `c(3, Inf)`: at least two transitions per sequence in
  each window, and no upper limit beyond the length minus 1. The
  smallest must be a whole number of at least 2. Not used with a
  whole-number `window`.

- k:

  With a covariate: the number of nearest sequences each slice is
  weighted over, at least 5. Default `30`, capped at the number of
  usable sequences. Not used with `along = "phase"`, but still checked.

- n_grid:

  With a covariate: the number of slices, at least 2, between its 5th
  and 95th percentile, with the full range used if these coincide.
  Default `20`. Not used with `along = "phase"`, but still checked.

- iter:

  The number of bootstrap resamples of sequences, a non-negative whole
  number. Default `500`; `0` leaves the intervals `NA`.

- ci_level:

  The interval level, a number between 0 and 1. Default `0.95`.

- seed:

  A seed for the resampling. It applies to this call only: the session's
  random state is restored afterwards. Default `NULL`.

- cols:

  For a wide data frame: the columns holding the positions. Needed when
  they are not a numbered run (`T1`, `T2`, ...) or one of them is called
  `action`; such a frame without `cols` raises an error of class
  `nestimate_bad_input`. Default `NULL`.

- periods:

  The column that holds the periods (days, weeks, semesters), for a
  network built from an event log with `actor`. The column need not be
  in `session`: each sequence is split by the period of every event, and
  a transition from one period to the next is in neither. A column the
  network does not hold raises an error of class `nestimate_bad_input`.
  Each period in the data is one point and one tick, labelled as in the
  data: numbers and dates at their own place on the axis, factors in
  level order, labels such as `"day 1"`, `"day 10"` by their number,
  other text sorted. An actor's sequences in several periods are
  resampled together. It replaces `along`; giving both raises an error.
  Default `NULL`.

- object:

  For the [`summary()`](https://rdrr.io/r/base/summary.html) method: a
  `net_landscape_trend` object.

- table:

  For the [`summary()`](https://rdrr.io/r/base/summary.html) method:
  `"heights"` (default), the heights described under Value; `"flows"`,
  the net movements between states; `"circulation"`, the net flux of the
  stationary chain.

- ...:

  Ignored.

- digits:

  For the [`print()`](https://rdrr.io/r/base/print.html) method: decimal
  places. Default `2`.

- type:

  For the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  method: `"lines"` (default) draws one line per state with its interval
  band, the states told apart by colour, line type and a label at the
  right (a point with no estimable neighbour is a dot); `"surface"`
  draws a 3D
  [`graphics::persp()`](https://rdrr.io/r/graphics/persp.html) landscape
  with the states across and the second axis in depth, one panel per
  network on a shared height scale, ridges included with
  `depth = "occupancy"`. Four views add the net movements between states
  (the `"flows"` table of
  [`summary()`](https://rdrr.io/r/base/summary.html)), as straight
  arrows that are thick where they start and thin at the tip, blue
  towards the last state of `states`, red towards the first. An arrow's
  width at its start is the size of the net movement, as a share of the
  transitions. `"timeline"` draws one row of blocks per state (the first
  state at the bottom), a block per window or slice as thick as the
  state's height, with the first and last value in a cap at each end;
  `"rings"` draws the same on concentric rings, the first state inside,
  clockwise from the top; `"wheel"` is a circular index plot, each wedge
  a stack of touching blocks in which a block takes its state's share of
  the wedge, with end caps beside the gap; `"circulation"` (an occupancy
  trend only) draws the occupancy surface in grey with each cup's floor
  traced over the second axis and the net circulation (the
  `"circulation"` table) as arrows over the ridges between neighbouring
  states. The block size is the cup depth for `depth = "stay"` and the
  stationary share of time, \\\pi = e^{-\mathrm{potential}}\\, for
  `depth = "occupancy"`. With more than 20 windows along time, the
  timeline, rings and wheel draw at most 12 evenly spaced ones, windows
  that do not overlap when that leaves at least 6, and a note under the
  figure says so.

- theta, phi:

  For `plot(type = "surface")` and `plot(type = "circulation")`: the
  viewing angles. Defaults `10` (`-35` for `"circulation"`) and `30`.

- arrows:

  For the flow views (`"timeline"`, `"rings"`, `"wheel"`,
  `"circulation"`): `"supported"` (default) draws the movements whose
  interval excludes 0, none when `iter = 0`; `"all"` draws every
  movement; `"none"` draws none.

- state_colors:

  For the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  method: colours for the states, for this figure only. Named,
  `c(state = "#0072B2")`, it overrides the states it names; unnamed, it
  gives one colour per state in `states` order. Default `NULL`: the
  colours of the network the result came from (set with
  [`set_state_colors()`](https://pak.dynasite.org/Nestimate/reference/set_state_colors.md)),
  Okabe-Ito for the rest, as every figure of that network draws them.

- min_share:

  For the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  method with `along = "phase"`: windows at the start or the end with
  fewer transitions than this share of the fullest window's (within each
  network) are not drawn, and the figure says how many. When sequences
  differ in length, the last windows rest on the few longest ones.
  Default `0.1`; `0` draws every window.
  [`summary()`](https://rdrr.io/r/base/summary.html) always returns them
  all. A value outside \[0, 1) raises an error of class
  `nestimate_bad_input`.

## Value

A `net_landscape_trend` object.
[`print()`](https://rdrr.io/r/base/print.html) shows each state's height
at the first and the last window or slice and its range, and counts the
points that could not be estimated;
[`summary()`](https://rdrr.io/r/base/summary.html) returns the table
below, or with `table =` the flows or circulation table;
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
`ggplot` with `type = "lines"`, `"timeline"`, `"rings"` and `"wheel"`,
and with `type = "surface"` or `"circulation"` draws the landscape and
returns its input invisibly.
[`print()`](https://rdrr.io/r/base/print.html) returns its input
invisibly.

[`summary()`](https://rdrr.io/r/base/summary.html) returns a data frame
with one row per network, position and feature: `group`, `along` (with
`periods`, its column), `value` (window centre, covariate value, or the
period's place on the axis), `label` (window steps, value or period),
`feature` (`"well"`, or `"ridge"` with `depth = "occupancy"`), `state`
(a state, or two for a ridge), the height (`depth` for `"stay"`,
`potential` for `"occupancy"`), `ci_lower`, `ci_upper`, `n_from`
(transitions out of the state in the window, or their weighted sum in
the slice; wells only) and `dwell` (`"stay"` only).

The object's fields:

- table:

  The table [`summary()`](https://rdrr.io/r/base/summary.html) returns.

- states, groups:

  The states in drawing order and the network names (`"network"` for a
  single one).

- along, periods, depth, window, k, iter, ci_level:

  The settings used (`periods` is `NULL` without periods, and `along`
  its column with); `window` is the number of time steps the windows
  had.

- window_share, n_positions:

  The share `window` was given as (`NA` for a whole number) and the
  sequence length it was taken of.

- flows:

  One row per network, position and pair of states, `from` before `to`
  in `states`: `group`, `along`, `value`, `label`, `from`, `to`, `net`
  (the share of the position's transitions that is net movement from
  `from` to `to`, \\(n\_{ij} - n\_{ji}) / N\\; negative when the
  movement runs the other way), `ci_lower`, `ci_upper` and
  `excludes_zero` (`NA` when there is no interval, as with `iter = 0`)
  and `resamples` (the resamples the interval rests on).
  `summary(x, table = "flows")` returns it.

- circulation:

  The same columns for the net probability flux of the stationary chain,
  \\\pi_i P\_{ij} - \pi_j P\_{ji}\\ (Wang et al. 2008), between
  neighbouring states in `states` order and the last and the first:
  equal on every pair with three states, `NA` when the chain has no
  unique stationary distribution or a state is never left; `resamples`
  counts the resamples with a value, so an interval resting on few of
  them shows. `summary(x, table = "circulation")` returns it.

## Details

Network input replays the network's per-sequence weighting,
concatenation and boundary markers, and the concatenated sequences are
the resampling units. With a covariate, its value must be constant
within each concatenated unit. Scaled, thresholded or otherwise modified
networks whose weights do not match their stored sequences are refused;
pass the original sequences to estimate a new landscape. In a network
built with `params = list(weighted = TRUE)`, the transitions of a phase
window keep the weight of their whole sequence.

With `depth = "stay"`, a window or slice in which a state is never left
gives an infinite depth, and one in which it does not occur gives `NA`.
With `depth = "occupancy"`, ridges join the states next to each other in
`states` order and the last state to the first (one ridge with two
states); a window whose chain has no unique stationary distribution
(more than one closed class of states) is `NA` throughout, a state
outside the closed class (transient) has an infinite potential, and a
ridge never crossed is `NA`. Such points are kept in
[`summary()`](https://rdrr.io/r/base/summary.html), left out of the
lines and the surface, and counted in a note under the plot. Interval
bands are clipped at the panel edge, which is set by the estimates.

Along a covariate, sequences without its value or with fewer than two
observed positions are left out, and the kernel's half-width is the
distance to the `k`-th nearest sequence, but at least 1/50 of the
covariate's range; when the `k` nearest all lie at that distance (a
covariate with few distinct values), they weigh equally.

## Errors

`nestimate_latency_resampling` for a latency network (or a group holding
one); `nestimate_single_sequence` along `"phase"` for a network or data
resting on one sequence, and with `periods` for one resting on one
actor, when `iter > 0`; `nestimate_not_markov` for a network that is not
a transition network; `nestimate_bad_input` for an unknown, non-numeric
or constant covariate, a covariate that varies within a concatenated
sequence, bad `states`, a `window` longer than the sequences, input
without sequences, or a network whose weights cannot be rebuilt from its
sequences (a scaled or thresholded one included);
`nestimate_landscape_unestimable` for fewer than five usable sequences
along a covariate.

## References

Cleveland, W. S. (1979). Robust locally weighted regression and
smoothing scatterplots. *Journal of the American Statistical
Association*, 74, 829–836.

Kramers, H. A. (1940). Brownian motion in a field of force and the
diffusion model of chemical reactions. *Physica*, 7, 284–304.

Wang, J., Xu, L., & Wang, E. (2008). Potential landscape and flux
framework of nonequilibrium networks. *PNAS*, 105, 12271–12276.

## See also

[`stability_landscape`](https://pak.dynasite.org/Nestimate/reference/stability_landscape.md),
[`landscape_surface`](https://pak.dynasite.org/Nestimate/reference/landscape_surface.md)

## Examples

``` r
net <- build_network(trajectories, method = "relative")
trend <- landscape_trend(net, along = "phase",
  states = c("Disengaged", "Average", "Active"), iter = 20, seed = 1)
trend
#> Stability landscape along time (3-step windows, 20% of 15 steps): 3 states, 1 network, 20 resamples
#> 
#> Cup depth (log of the expected stay; higher = more stable) at the two ends and its range:
#>       state first at_first  last at_last  min  max
#>  Disengaged   1-3     0.62 13-15    1.01 0.32 1.89
#>     Average   1-3     0.92 13-15    1.21 0.76 1.40
#>      Active   1-3     1.25 13-15    1.13 1.03 1.45
# \donttest{
plot(trend)

occupancy <- landscape_trend(net, depth = "occupancy",
  states = c("Disengaged", "Average", "Active"), iter = 20, seed = 1)
plot(occupancy, type = "surface")
#> Warning: surface extends beyond the box

summary(trend, table = "flows")
#>      group along value label       from      to          net      ci_lower
#> 1  network phase     2   1-3 Disengaged Average  0.003846154 -0.0193916350
#> 2  network phase     2   1-3 Disengaged  Active -0.011538462 -0.0248944064
#> 3  network phase     2   1-3    Average  Active  0.007692308 -0.0403336830
#> 4  network phase     3   2-4 Disengaged Average -0.007751938 -0.0364452203
#> 5  network phase     3   2-4 Disengaged  Active  0.019379845  0.0056818182
#> 6  network phase     3   2-4    Average  Active -0.007751938 -0.0277392120
#> 7  network phase     4   3-5 Disengaged Average -0.003937008 -0.0313979880
#> 8  network phase     4   3-5 Disengaged  Active  0.007874016 -0.0041081970
#> 9  network phase     4   3-5    Average  Active -0.015748031 -0.0486572859
#> 10 network phase     5   4-6 Disengaged Average -0.040000000 -0.0661157025
#> 11 network phase     5   4-6 Disengaged  Active  0.016000000  0.0019000000
#> 12 network phase     5   4-6    Average  Active -0.032000000 -0.0537216267
#> 13 network phase     6   5-7 Disengaged Average  0.004000000 -0.0366666667
#> 14 network phase     6   5-7 Disengaged  Active  0.008000000 -0.0167270366
#> 15 network phase     6   5-7    Average  Active -0.020000000 -0.0592220280
#> 16 network phase     7   6-8 Disengaged Average  0.024096386 -0.0165243983
#> 17 network phase     7   6-8 Disengaged  Active -0.004016064 -0.0273887712
#> 18 network phase     7   6-8    Average  Active  0.028112450  0.0018129771
#> 19 network phase     8   7-9 Disengaged Average -0.020242915 -0.0527608601
#> 20 network phase     8   7-9 Disengaged  Active -0.012145749 -0.0251282991
#> 21 network phase     8   7-9    Average  Active -0.016194332 -0.0469873744
#> 22 network phase     9  8-10 Disengaged Average -0.020408163 -0.0542988772
#> 23 network phase     9  8-10 Disengaged  Active  0.016326531 -0.0001042168
#> 24 network phase     9  8-10    Average  Active -0.012244898 -0.0410931755
#> 25 network phase    10  9-11 Disengaged Average  0.008196721 -0.0269690860
#> 26 network phase    10  9-11 Disengaged  Active  0.032786885  0.0184206070
#> 27 network phase    10  9-11    Average  Active -0.016393443 -0.0443594545
#> 28 network phase    11 10-12 Disengaged Average -0.004115226 -0.0286265791
#> 29 network phase    11 10-12 Disengaged  Active  0.012345679  0.0000000000
#> 30 network phase    11 10-12    Average  Active  0.012345679 -0.0293785063
#> 31 network phase    12 11-13 Disengaged Average  0.016597510 -0.0166603916
#> 32 network phase    12 11-13 Disengaged  Active  0.008298755  0.0000000000
#> 33 network phase    12 11-13    Average  Active  0.012448133 -0.0235816489
#> 34 network phase    13 12-14 Disengaged Average -0.041666667 -0.0772981366
#> 35 network phase    13 12-14 Disengaged  Active -0.008333333 -0.0256782454
#> 36 network phase    13 12-14    Average  Active -0.054166667 -0.1101421405
#> 37 network phase    14 13-15 Disengaged Average -0.054621849 -0.0884030683
#> 38 network phase    14 13-15 Disengaged  Active  0.033613445  0.0103741078
#> 39 network phase    14 13-15    Average  Active -0.046218487 -0.0770235656
#>         ci_upper excludes_zero resamples
#> 1   0.0363542581         FALSE        20
#> 2  -0.0018129771          TRUE        20
#> 3   0.0472108277         FALSE        20
#> 4   0.0237887597         FALSE        20
#> 5   0.0268254551          TRUE        20
#> 6   0.0172750911         FALSE        20
#> 7   0.0281006911         FALSE        20
#> 8   0.0164202133         FALSE        20
#> 9   0.0079531082         FALSE        20
#> 10 -0.0124956594          TRUE        20
#> 11  0.0395402893          TRUE        20
#> 12 -0.0041832983          TRUE        20
#> 13  0.0209252451         FALSE        20
#> 14  0.0296487603         FALSE        20
#> 15  0.0105540966         FALSE        20
#> 16  0.0588524011         FALSE        20
#> 17  0.0144007829         FALSE        20
#> 18  0.0573177958          TRUE        20
#> 19  0.0104633606         FALSE        20
#> 20  0.0003227596         FALSE        20
#> 21  0.0373752734         FALSE        20
#> 22  0.0272347242         FALSE        20
#> 23  0.0355148883         FALSE        20
#> 24  0.0175526257         FALSE        20
#> 25  0.0508888374         FALSE        20
#> 26  0.0471578664          TRUE        20
#> 27  0.0064769821         FALSE        20
#> 28  0.0231869726         FALSE        20
#> 29  0.0229797718         FALSE        20
#> 30  0.0685372108         FALSE        20
#> 31  0.0379833713         FALSE        20
#> 32  0.0168067227         FALSE        20
#> 33  0.0464285714         FALSE        20
#> 34 -0.0227221074          TRUE        20
#> 35  0.0067048570         FALSE        20
#> 36 -0.0239837398          TRUE        20
#> 37 -0.0273163892          TRUE        20
#> 38  0.0596630342          TRUE        20
#> 39 -0.0109738386          TRUE        20
plot(trend, type = "timeline")


# One landscape per day, resampling students.
daily <- build_network(daily_actions, method = "relative",
  actor = "student", action = "action", session = "day")
plot(landscape_trend(daily, periods = "day", iter = 20, seed = 1))

# }
```
