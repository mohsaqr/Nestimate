# Track transition entropy over time in sliding windows

`entropy_trajectory()` tracks transition entropy over time in sliding
windows. It forms transitions within each actor's sequence in an event
log, pools those transitions in time order, and slides a window of fixed
transition count across the stream. Each window yields one entropy
estimate, and a `group` column produces one trajectory per group. This
turns transition entropy from a snapshot into a process measure, as
Krejtz et al. (2025) do when tracking gaze transition entropy across
task phases.

A falling trajectory means transitions become more predictable
(routinisation), while a rising trajectory means they become less
predictable (exploration). A level shift marks a change of phase.
Because each window uses `window` transitions and consecutive windows
overlap by four fifths under the default `step`, neighbouring estimates
are not independent. Read the smoothed trend from
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) rather than
single windows. For a whole-process estimate with credible intervals,
use
[`transition_entropy()`](https://pak.dynasite.org/Nestimate/reference/transition_entropy.md)
and
[`entropy_bayes()`](https://pak.dynasite.org/Nestimate/reference/entropy_bayes.md).

## Usage

``` r
entropy_trajectory(
  data,
  action = NULL,
  actor = NULL,
  time = NULL,
  group = NULL,
  window = 500L,
  step = NULL,
  base = 2
)

# S3 method for class 'net_entropy_trajectory'
print(x, digits = 3, ...)

# S3 method for class 'net_entropy_trajectory'
summary(object, ...)

# S3 method for class 'net_entropy_trajectory'
plot(
  x,
  normalized = FALSE,
  span = 0.4,
  title = "Transition entropy over time",
  iter = 200L,
  ci_level = 0.95,
  seed = NULL,
  ...
)
```

## Arguments

- data:

  Supplies either an event log (one row per event, paired with `action`)
  or sequence data. Sequence inputs include a network built from
  sequences, a grouped network, a tna model, prepared data, or a wide
  table or character matrix with one row per sequence and one column per
  position. Sequence inputs are read in position order, treating each
  row as one actor and each position as time, with the groups of a
  grouped network mapped to `group`. Networks without state sequences,
  such as association or one-hot networks, are rejected.

- action:

  Names the event-log column that holds each event's state. The default
  is `NULL`, which treats `data` as sequence input.

- actor:

  Names the event-log column that identifies sequences so transitions
  connect only consecutive events of the same actor within the same
  group. The default is `NULL`, which treats the entire log as one
  sequence. For sequence input (`action = NULL`), this argument is
  ignored and each sequence is its own actor.

- time:

  Names the timestamp column that orders events within each actor and
  supplies the horizontal axis for windows. The default is `NULL`, which
  preserves row order and uses the row index of the event ending each
  transition. Values must be numeric, `Date`, or `POSIXct` without
  missing entries, so parse character timestamps and handle missing
  times first. For sequence input (`action = NULL`), this argument is
  ignored and position serves as time.

- group:

  Names a column that splits the data into parallel trajectories, such
  as study conditions or achievement levels, each with its own windows.
  The default is `NULL`, which produces one trajectory labelled `"all"`.
  Missing values in this column are not allowed.

- window:

  Sets the number of transitions in each window and must be at least
  `10`. The default is `500L`.

- step:

  Sets the number of transitions between the starts of consecutive
  windows. The default is `NULL`, which uses `max(1L, window %/% 5L)`.

- base:

  Sets the logarithm base and therefore the entropy unit; the default is
  `2` for bits. Any finite number greater than `1` is accepted.

- x:

  Supplies the `entropy_trajectory()` result to
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- digits:

  Sets how many decimal places
  [`print()`](https://rdrr.io/r/base/print.html) displays for entropies.
  The default is `3`.

- ...:

  Unused extra arguments passed to
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), or
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html).

- object:

  Supplies the `entropy_trajectory()` result to
  [`summary()`](https://rdrr.io/r/base/summary.html).

- normalized:

  Controls whether
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
  `entropy_norm` instead of raw `entropy`. The default is `FALSE`.

- span:

  Controls the loess smoothing span of the trend line in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), with default
  `0.4`. A group receives a loess trend when `span * windows` is at
  least `5` (`13` windows at the default); shorter groups or fits that
  trigger a loess warning fall back to connecting their windows with a
  line, and a warning names them.

- title:

  Sets the plot title in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). The default
  is `"Transition entropy over time"`.

- iter:

  Sets the number of actor bootstrap resamples used for each trend's
  confidence band in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html). The default
  is `200L`, and `0` omits the band.

- ci_level:

  Sets the coverage level of the bootstrap confidence band in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html), strictly
  between `0` and `1`. The default is `0.95`.

- seed:

  Sets a random seed for
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html)'s bootstrap
  resampling without altering the session's random state afterward. The
  default is `NULL`.

## Value

Returns a trajectory result.
[`print()`](https://rdrr.io/r/base/print.html) displays each group's
window count along with the mean and range of entropy, and returns `x`
invisibly. [`summary()`](https://rdrr.io/r/base/summary.html) returns a
data frame with one row per group containing `group`, `windows`, `mean`,
`sd`, `min`, `max`, `first`, `last`, and `change` (negative when
transitions become more predictable).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) returns a
`ggplot` object showing each group's loess trend and bootstrap band in
an Okabe-Ito colour not used by any state, with end labels; if more
groups exist than available colours, groups are faceted into separate
panels.

The object contains these fields:

- `trajectory`: Data frame with one row per window.

  - `group`: Group label for the window.

  - `window`: Window index within the group.

  - `time`: Midpoint time of the window, or row index when no `time`
    column is used.

  - `time_start`: Time or row index of the window's first transition.

  - `time_end`: Time or row index of the window's last transition.

  - `n_transitions`: Number of transitions in the window.

  - `n_states`: Number of distinct states in the window.

  - `entropy`: Conditional entropy in `base` units per transition.

  - `entropy_norm`: `entropy` divided by the logarithm (in `base`) of
    the window's state count, floored at `2` states so the ceiling is
    never zero, in `[0, 1]`.

- `window`: Integer window size used.

- `step`: Integer step size used.

- `base`: Logarithm base used.

- `time_col`: Name of the `time` column for event logs (`NULL` when row
  order was used), or `"time"` for sequence input.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) labels its
  axis with it when the times are numbers, and with "Time" or "Date" for
  date-times and dates.

- `states`: Sorted vector of unique states across the log.

- `stream`: List of time-ordered transitions (`from`, `to`, `time`,
  `group`, `actor`, `n_states`) used by
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for actor
  resampling.

- `state_palette`: Named vector of state colours from the input network
  or Okabe-Ito colours over sorted states.
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
  groups in the Okabe-Ito colours these leave.

## Details

### Windowed conditional entropy

To see how a window is scored, suppose a window contains `N` transitions
with counts `n_ij` from state `i` to state `j` and row totals `n_i`. Its
empirical conditional entropy is `-sum((n_ij / N) * log(n_ij / n_i))`,
with the logarithm in `base`, which weights each row by observed
occupancy rather than by the stationary distribution from the
eigenvector. Short windows are often non-ergodic and may contain
absorbing fragments or unvisited states where that eigenvector is
undefined or misleading. This empirical estimator is the standard
windowed choice and approaches the stationary entropy rate over long
stationary stretches.

### Pooling and windowing

Within each group, transitions are ordered by time, with ties broken by
actor and then by input order. A trailing partial window shorter than
`window` is dropped. If an entire group's stream is shorter than
`window`, the function keeps one window covering all transitions in that
group and emits a warning. Fewer than two transitions overall cannot
form a trajectory.

### Bootstrap confidence bands in [`plot()`](https://rdrr.io/r/graphics/plot.default.html)

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) estimates
uncertainty by resampling whole actors with replacement (Davison &
Hinkley, 1997). Each resample rebuilds windows from the drawn actors'
transitions in time order and fits the same loess curve. The band is a
basic bootstrap interval: it reflects the central `ci_level` of
resampled trends around the observed trend so a systematic shift in
resamples is mirrored to the opposite side.

Plug-in transition entropy has a downward bias (Miller, 1955), roughly
`(c - r) / (2 * N * ln(b))` for `c` observed transition types from `r`
states in `N` transitions, where `b` is `base`. Resampling actors
repeats transitions and pulls the resampled entropies further down, so
percentile limits tend to sit below the trend. In a simulation of 40
datasets (100 actors, 20 steps, stationary 4-state chain,
`window = 300`, `step = 100`), the 95% band covered the true mid-study
entropy rate in 38 datasets, missing once on each side.

Whole actors are resampled because overlapping windows (about
`window / step` windows per transition) and within-actor dependence make
loess standard errors too narrow. Resamples that cannot fit a trend are
excluded from the band and counted in a warning; a time reached by fewer
than half of `iter` resamples receives no band. A group with one actor
receives no band.

## References

Krejtz, K., Hughes, C.J., Stasiak, I., Duchowski, A., & Krejtz, I.
(2025). Real-Time Mobile Transition Matrix Entropy Based on Eye and Head
Movements. *ETRA '25*. doi:10.1145/3715669.3723128

Cover, T.M. & Thomas, J.A. (2006). *Elements of Information Theory*, 2nd
ed. Wiley.

Davison, A.C. & Hinkley, D.V. (1997). *Bootstrap Methods and Their
Application*. Cambridge University Press.

Miller, G.A. (1955). Note on the bias of information estimates. In H.
Quastler (Ed.), *Information Theory in Psychology* (pp. 95-100). Free
Press.

## See also

[`transition_entropy()`](https://pak.dynasite.org/Nestimate/reference/transition_entropy.md)
for the whole-process snapshot,
[`entropy_bayes()`](https://pak.dynasite.org/Nestimate/reference/entropy_bayes.md)
for credible intervals on it.

## Examples

``` r
tr <- entropy_trajectory(group_regulation_long,
                         action = "Action", actor = "Actor",
                         time = "Time", group = "Achiever")
tr
#> Entropy Trajectory (9 states; window 500 transitions, step 100)
#> 
#>   High:        123 windows   mean 2.286   range [2.175, 2.394]
#>   Low:         124 windows   mean 2.294   range [2.143, 2.437]
#> 
#> Use plot() for the trajectory, summary() for per-group statistics.
summary(tr)
#>   group windows     mean         sd      min      max    first     last
#> 1  High     123 2.285872 0.04313978 2.175275 2.394429 2.309764 2.301800
#> 2   Low     124 2.294082 0.05803398 2.142537 2.436502 2.233659 2.347734
#>         change
#> 1 -0.007963838
#> 2  0.114074796
plot(tr)


# sequences: the network of the engagement trajectories, by course
net <- build_network(trajectories, method = "relative")
entropy_trajectory(net, window = 300, step = 50)
#> Entropy Trajectory (3 states; window 300 transitions, step 50)
#> 
#>   all:          29 windows   mean 1.212   range [1.034, 1.352]
#> 
#> Use plot() for the trajectory, summary() for per-group statistics.
```
