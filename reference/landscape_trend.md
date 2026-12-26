# Trace a stability landscape along time, periods or a covariate

`landscape_trend()` traces the landscape of
[`stability_landscape()`](https://pak.dynasite.org/Nestimate/reference/stability_landscape.md)
along a second axis. It returns the height of every state, together with
a bootstrap interval, at each point of that axis.

The axis can be time, using `along = "phase"`. In that case, the
function estimates the landscape from transitions inside a sliding
window of time steps that moves one step at a time. By default, the
window covers 20% of the sequence length (`window = 0.2`).

The axis can also be a numeric covariate measured per sequence, such as
`along = "grade"`. At each value of the covariate, the landscape uses
the `k` nearest sequences, weighted by a tricube kernel (Cleveland
1979).

Alternatively, `periods = "day"` uses the periods recorded in the data
instead of `along`. It estimates one landscape per period (such as a
day, week, or session) from the transitions inside that period.
Bootstrap intervals resample whole sequences, or whole actors when
`periods` is used, and the same resamples serve every window, slice, or
period. A grouped network produces one trend per group.

Two heights are available. `depth = "stay"` (the default) is the depth
of
[`stability_landscape()`](https://pak.dynasite.org/Nestimate/reference/stability_landscape.md),
which is `-log(1 - P_ii)`, the log of the state's expected stay. A
window as long as the sequences matches that function's values.
`depth = "occupancy"` is the quasi-potential `-log(pi_i)` of the
stationary distribution. Its ridges sit at
`-log((pi_i * P_ij + pi_j * P_ji) / 2)` between neighbouring states
(Wang et al. 2008). A low cup marks a state where the process spends
much of its time, and a high ridge marks a switch it rarely makes.

Consecutive windows share all but one step, and neighbouring slices
share most of their sequences, so neighbouring points are not
independent. Along a covariate, each point describes the sequences near
that value, so the trend shows an association rather than an effect.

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

  Supplies the network or sequences to trace. It accepts a transition
  network from
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  with method `"relative"` or `"frequency"` (or a bare network of one),
  a grouped network, a `tna` model or `group_tna` (one landscape per
  group), or a wide sequence data frame. A network of another method
  stops with an error. For
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), pass a
  fitted trend object instead. A network must count one-step transitions
  and carry its sequences; scaled, thresholded, or otherwise modified
  networks whose weights do not match their stored sequences are
  rejected.

- along:

  Names the axis to trace, defaulting to `"phase"`. You can pass the
  name of a numeric covariate measured per sequence. The name must refer
  to a numeric covariate that varies across sequences and stays constant
  within each concatenated sequence.

- depth:

  Chooses the height definition: `"stay"` (the default) or
  `"occupancy"`, as described above.

- states:

  Sets the drawing order of all states, each named once; with
  `depth = "occupancy"`, it also decides which states share a ridge. The
  default is `NULL`, which uses alphabetical order. Every state must
  appear once without omissions or extras.

- window:

  Controls the number of time steps per window when `along = "phase"`. A
  number between `0` and `1` sets a share of the sequence length (using
  the shortest group for a grouped network so all groups share the same
  windows), rounded half up, kept within `window_limits`, and kept below
  the length so at least two windows remain. A whole number of at least
  `2` is used directly as the step count, and one longer than the
  sequences stops with an error. The default is `0.2`, which gives `3`
  steps for length `15` and `10` for length `50`. The argument is not
  used with a covariate, but it is still checked.

- window_limits:

  Sets the smallest and largest window sizes, in time steps, when
  `window` is a share. The default is `c(3, Inf)`, meaning at least two
  transitions per sequence in each window and no upper limit beyond the
  sequence length minus `1`. The lower bound must be a whole number of
  at least `2`, and the upper bound must be at least as large. The
  argument is not used with a whole-number `window`.

- k:

  Sets how many nearest sequences are weighted per slice along a
  covariate, at least `5`. The default is `30`, capped at the number of
  usable sequences. The argument is not used with `along = "phase"`, but
  it is still checked.

- n_grid:

  Sets how many slices to evaluate along a covariate, at least `2`. The
  slices span the 5th to 95th percentile of the covariate, or the full
  range if those percentiles coincide. The default is `20`. The argument
  is not used with `along = "phase"`, but it is still checked.

- iter:

  Sets the number of bootstrap resamples of sequences, as a non-negative
  whole number. The default is `500`. Setting `0` leaves the intervals
  as `NA`.

- ci_level:

  Sets the interval level as a number strictly between `0` and `1`. The
  default is `0.95`.

- seed:

  Sets a random seed for resampling during this call only. The session's
  random state is restored afterwards. The default is `NULL`.

- cols:

  Names the columns holding sequence positions in a wide data frame.
  Supply it when the columns are not a numbered run such as `T1`, `T2`,
  or when one column is named `action`; such a frame without `cols`
  stops with an error. The default is `NULL`.

- periods:

  Names the column holding periods (such as days, weeks, or semesters)
  for a network built from an event log with `actor`. The column does
  not need to be in `session`, because each sequence splits by the
  period of every event and transitions across periods belong to
  neither. It replaces `along`, so supplying both is not allowed, and
  the column must exist in the network. Each period becomes one point
  and one tick, ordered as numbers or dates on the axis, by factor
  levels, numerically for labels like `"day 1"` and `"day 10"`, or
  alphabetically for other text. An actor's sequences across periods are
  resampled together. The default is `NULL`.

- object:

  Supplies the fitted trend object to
  [`summary()`](https://rdrr.io/r/base/summary.html).

- table:

  Chooses which table [`summary()`](https://rdrr.io/r/base/summary.html)
  returns: `"heights"` (the default), `"flows"` for net movements
  between states, or `"circulation"` for net flux in the stationary
  chain.

- ...:

  Ignored extra arguments.

- digits:

  Sets the number of decimal places shown by
  [`print()`](https://rdrr.io/r/base/print.html), defaulting to `2`.

- type:

  Chooses the [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  view. `"lines"` (the default) draws one line per state with an
  interval band, using colour, line type, and right-hand labels (with
  dots for isolated estimable points). `"surface"` draws a 3D
  perspective landscape with states across and the second axis in depth,
  one panel per network on a shared height scale, including ridges under
  `depth = "occupancy"`. Four views add net movements from the `"flows"`
  table as straight arrows that start thick and taper to a tip, blue
  toward the last state in `states` and red toward the first, with a
  starting width that shows the net movement as a share of the
  transitions: `"timeline"` draws one row of blocks per state (first
  state at the bottom), one block per window or slice, with the first
  and last value in a cap at each end; `"rings"` draws concentric rings
  (first state inside, clockwise from top) in the same way; `"wheel"`
  draws a circular index plot of stacked wedges, in which each block
  takes its state's share of the wedge, with end caps beside the gap;
  `"circulation"` (for occupancy trends only) draws the grey surface,
  cup floors along the axis, and ridge arrows from the `"circulation"`
  table. Block size is cup depth for `"stay"` and stationary share
  `exp(-potential)` for `"occupancy"`. With more than `20` time windows,
  `"timeline"`, `"rings"`, and `"wheel"` show at most `12` evenly spaced
  windows (non-overlapping when that leaves at least `6`), and a note
  below the figure says so.

- theta, phi:

  Set the viewing angles for `plot(type = "surface")` and
  `plot(type = "circulation")`. `theta` defaults to `10` (`-35` for
  `"circulation"`), and `phi` defaults to `30`.

- arrows:

  Controls arrows in `"timeline"`, `"rings"`, `"wheel"`, and
  `"circulation"`. `"supported"` (the default) draws movements whose
  interval excludes `0` (none when `iter = 0`), `"all"` draws every
  movement, and `"none"` draws none.

- state_colors:

  Sets state colours for this figure only. A named vector overrides the
  named states; an unnamed vector assigns colours in `states` order. The
  default is `NULL`, which keeps the network's colours (set with
  [`set_state_colors()`](https://pak.dynasite.org/Nestimate/reference/set_state_colors.md))
  and fills any remaining states from the Okabe-Ito palette.

- min_share:

  Sets the minimum transition share relative to the fullest window in
  the same network for drawing edge windows in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) with
  `along = "phase"`. Windows below this share are omitted and noted on
  the figure; when sequences have unequal lengths, late windows rely on
  the few longest sequences. The default is `0.1`; `0` draws all
  windows. Values must be in `[0, 1)`.
  [`summary()`](https://rdrr.io/r/base/summary.html) always returns all
  windows.

## Value

The fitted trend. [`print()`](https://rdrr.io/r/base/print.html) shows
each state's height at the first and last window or slice along with its
range, and counts points that could not be estimated; it returns its
input invisibly. [`summary()`](https://rdrr.io/r/base/summary.html)
returns the heights table below, or the flows or circulation table when
requested via `table`.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
`ggplot` for `"lines"`, `"timeline"`, `"rings"`, and `"wheel"`, and
draws the landscape while returning its input invisibly for `"surface"`
and `"circulation"`.

[`summary()`](https://rdrr.io/r/base/summary.html) returns a data frame
with one row per network, position, and feature:

- `group`: Network or group name.

- `along`: Name of the axis, or the `periods` column when periods are
  used.

- `value`: Window centre, covariate value, or period position on the
  axis.

- `label`: Window steps, covariate value, or period label.

- `feature`: `"well"`, or `"ridge"` when `depth = "occupancy"`.

- `state`: State name, or two states joined by `" | "` for a ridge.

- `height`: Named `depth` for `"stay"` and `potential` for
  `"occupancy"`.

- `ci_lower`: Lower bound of the bootstrap interval.

- `ci_upper`: Upper bound of the bootstrap interval.

- `n_from`: Outgoing transitions from the state in the window (or
  weighted sum in the slice) for wells; `NA` for ridges.

- `dwell`: Present for `"stay"` only, equal to `exp(depth)`.

The object's fields are:

- `table`: The heights data frame returned by
  [`summary()`](https://rdrr.io/r/base/summary.html).

- `states`: State names in drawing order.

- `groups`: Network names (`"network"` for a single network).

- `along`: Axis name used (or the `periods` column).

- `periods`: Period column name, or `NULL` when not using periods.

- `depth`: Height metric used (`"stay"` or `"occupancy"`).

- `window`: Resolved window size in time steps.

- `window_share`: Share passed to `window`, or `NA` when given as a
  whole number.

- `n_positions`: Sequence length used to resolve `window`.

- `k`: Number of nearest sequences used for covariate slices.

- `iter`: Number of bootstrap resamples performed.

- `ci_level`: Interval level used.

- `flows`: Data frame of net movements with columns `group`, `along`,
  `value`, `label`, `from`, `to`, `net` (`(n_ij - n_ji) / N`, negative
  for reverse movement), `ci_lower`, `ci_upper`, `excludes_zero` (`NA`
  when no interval exists), and `resamples` (the number the interval
  rests on). One row per network, position and pair of states, `from`
  before `to` in `states`. Returned by `summary(x, table = "flows")`.

- `circulation`: Data frame with the same columns for stationary net
  probability flux `pi_i * P_ij - pi_j * P_ji` (Wang et al. 2008)
  between neighbouring states in `states` order (plus last to first):
  equal across pairs for three states, `NA` when no unique stationary
  distribution exists or a state is never left, and `resamples` counts
  resamples with a value. Returned by
  `summary(x, table = "circulation")`.

## Details

### Network input and covariates

Network input replays the network's per-sequence weighting,
concatenation, and boundary markers, and the concatenated sequences
serve as the resampling units. With a covariate, its value must stay
constant within each concatenated sequence. Scaled, thresholded, or
otherwise modified networks whose weights do not match their stored
sequences are refused; pass the original sequences to estimate a new
landscape. In a weighted network built with
`params = list(weighted = TRUE)`, transitions inside a phase window keep
the weight of their whole sequence.

A covariate is read from the network's metadata (which
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
fills from numeric columns of a wide data frame) or from columns beside
the positions in a data frame. With `periods`, every network must have
more than one actor when `iter > 0`. With `along = "phase"` and
`iter > 0`, single-sequence inputs are refused, and covariate slices
require at least five usable sequences. Latency networks are refused in
every case.

### Estimation and missing states

Under `depth = "stay"`, a window or slice where a state is never left
yields an infinite depth, and one where the state does not occur yields
`NA`. Under `depth = "occupancy"`, ridges connect adjacent states in
`states` order plus the last state to the first (one ridge when there
are two states). A window whose chain lacks a unique stationary
distribution (more than one closed class of states), or in which some
state has no transition out, is `NA` throughout, a transient state
outside the closed class has infinite potential, and an uncrossed ridge
is `NA`. These points stay in
[`summary()`](https://rdrr.io/r/base/summary.html), are omitted from
lines and surfaces, and are counted in a note below the plot. Interval
bands are clipped at the panel edge set by the estimates.

### Covariate kernel

Along a covariate, sequences missing its value or having fewer than two
observed positions are excluded. The kernel half-width is the distance
to the `k`-th nearest sequence, but at least `1/50` of the covariate's
range. When all `k` nearest sequences sit at that distance (as with few
distinct values), they receive equal weight.

## References

Cleveland, W. S. (1979). Robust locally weighted regression and
smoothing scatterplots. *Journal of the American Statistical
Association*, 74, 829-836.

Kramers, H. A. (1940). Brownian motion in a field of force and the
diffusion model of chemical reactions. *Physica*, 7, 284-304.

Wang, J., Xu, L., & Wang, E. (2008). Potential landscape and flux
framework of nonequilibrium networks. *PNAS*, 105, 12271-12276.

## See also

`stability_landscape`, `landscape_surface`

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
