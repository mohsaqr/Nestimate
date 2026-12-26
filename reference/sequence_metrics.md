# Compute descriptive indices for each sequence

`sequence_metrics()` computes descriptive indices for each sequence in a
dataset: length and missingness, state composition and diversity, spell
durations, transitions, the fate of the initial state, the dominant and
emergent states, periodic recurrence, and structural complexity, plus
the integrative potential of favourable states when `favorable` is
given. It accepts a sequence network or grouped network from
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
a `tna` model, a wide table of positions, or the output of
[`prepare()`](https://pak.dynasite.org/Nestimate/reference/prepare.md)
or
[`extract_sequences()`](https://pak.dynasite.org/Nestimate/reference/extract_sequences.md).
The indices follow `codyna::sequence_indices()` (Saqr, Tikka, &
López-Pernas, 2026).

Each index describes a sequence as observed. Because spell, transition,
and recurrence indices rest on few positions in a short sequence, read
them beside `valid_n`. By default the function returns one row per
sequence for summarising, plotting, or modelling; when groups are
compared, it tests every numeric index across the groups by permutation.
To study recurring subsequences and how they relate to an outcome, see
[`sequence_patterns()`](https://pak.dynasite.org/Nestimate/reference/sequence_patterns.md)
and
[`pattern_outcome()`](https://pak.dynasite.org/Nestimate/reference/pattern_outcome.md).

## Usage

``` r
sequence_metrics(
  x,
  favorable = NULL,
  omega = 1,
  cols = NULL,
  group = NULL,
  indices = NULL,
  iter = 1000L,
  adjust = "BH",
  format = c("long", "wide"),
  burn_in = NULL,
  burn_in_for = c("comparison", "all"),
  ...
)

# S3 method for class 'net_sequence_metrics'
print(x, n = 10L, digits = 2L, ...)

# S3 method for class 'net_sequence_metrics'
summary(object, table = c("comparison", "raw", "meta"), ...)

# S3 method for class 'net_sequence_metrics'
plot(x, ncol = 3L, ...)

# S3 method for class 'net_sequence_metrics'
x[i, j, ...]
```

## Arguments

- x:

  A sequence network or grouped network from
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
  a `tna` model, a wide table of positions, or the output of
  [`prepare()`](https://pak.dynasite.org/Nestimate/reference/prepare.md)
  or
  [`extract_sequences()`](https://pak.dynasite.org/Nestimate/reference/extract_sequences.md).
  For an event log, build the network with
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
  first.

- favorable:

  States treated as favourable; supplying them adds
  `integrative_potential`. States absent from the data are ignored, and
  an error is raised when none of the given states occur. Default
  `NULL`.

- omega:

  A single finite number giving the exponent of the position weights in
  `integrative_potential`. Positive values weight later positions more
  heavily, `0` weights all positions equally, and negative values weight
  earlier positions more heavily. Ignored without `favorable`. Default
  `1`.

- cols:

  The state columns of a wide data frame, as in
  [`extract_sequences()`](https://pak.dynasite.org/Nestimate/reference/extract_sequences.md).
  Default `NULL`.

- group:

  Name of a sequence covariate holding each sequence's group (for
  example `"phase"` after
  [`mark_phases()`](https://pak.dynasite.org/Nestimate/reference/mark_phases.md),
  or a non-state column of a wide table). With `group`, the indices are
  compared across groups instead of listed per sequence. A grouped
  network is compared across its own groups by default;
  `summary(x, table = "raw")` or `x$raw` returns its per-sequence table.
  An unknown column name or fewer than two non-missing groups raises an
  error. Default `NULL`.

- indices:

  Names of the indices to return (for example
  `c("valid_n", "transition_rate")`; `"initial_state"` is also available
  with `burn_in`, and `"integrative_potential"` with `favorable`). An
  unknown name raises an error. Default `NULL` returns all available
  indices.

- iter:

  Number of permutations for a group comparison, a whole number of at
  least `1`. Ignored without a group comparison. Default `1000`.

- adjust:

  Multiple-testing method passed to
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) for a
  group comparison. Ignored without a group comparison. Default `"BH"`.

- format:

  Layout of a group comparison: `"long"` (default), one row per index
  and group, or `"wide"`, one row per index with columns for each group.
  Ignored without a group comparison.

- burn_in:

  Opening positions used to define the initial state: a whole number of
  positions at least `1` (`3`) or a share strictly between `0` and `1`
  of each sequence's length `p` (`0.3`, rounded half up to at least `1`
  position). See *Burn-in*. Default `NULL`.

- burn_in_for:

  Scope of `burn_in`: `"comparison"` (default) applies it only to the
  indices that compare against the initial state, whereas `"all"` also
  computes every other index (except `first_state`) on the post-burn-in
  positions. Ignored without `burn_in`.

- ...:

  Not used. The columns of an event log (`actor`, `action`, `time`,
  `session`) raise an error because they belong in
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).

- n:

  For [`print()`](https://rdrr.io/r/base/print.html) of a group
  comparison: number of indices shown. Default `10`.

- digits:

  For [`print()`](https://rdrr.io/r/base/print.html) of a group
  comparison: decimal places for means, standard deviations, and effect
  sizes (p-values show `3` significant digits). Default `2`.

- object:

  For [`summary()`](https://rdrr.io/r/base/summary.html): a
  group-comparison result from `sequence_metrics()`.

- table:

  For [`summary()`](https://rdrr.io/r/base/summary.html): `"comparison"`
  (default) for the group comparison, `"raw"` for the per-sequence
  covariates and indices, or `"meta"` for the covariates alone.

- ncol:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
  group comparison: number of panel columns, a whole number of at least
  `1`. Default `3`.

- i, j:

  For `[`: row and column indices of a group comparison, returning a
  plain data frame when two-dimensional.

## Value

When sequences are not compared by group, a data frame with one row per
sequence in the order of
[`extract_sequences()`](https://pak.dynasite.org/Nestimate/reference/extract_sequences.md).
Any covariate columns from the input come first (excluding, with a
message, any covariate that shares a name with an index), followed by
the index columns (`integrative_potential` only with `favorable`, and
`initial_state` right after `first_state` with `burn_in`).

When groups are compared, a table comparing every numeric index across
the sorted non-missing groups (character state columns are omitted). In
`"long"` format there is one row per numeric index and group with
`index`, `group`, `n` (non-missing values in that group), `mean`, and
`sd`, followed by index-level statistics repeated across that index's
rows: for two groups, `difference` (second sorted group minus first),
`hedges_g`, `g_lower`, and `g_upper`; for any number of groups,
`eta_squared`, the one-way `F` `statistic`, the permutation `p_value`,
and the adjusted `p_adj`. In `"wide"` format there is one row per index,
with `n_<group>`, `mean_<group>`, and `sd_<group>` replacing `group`,
`n`, `mean`, and `sd`.

The comparison stores its settings as attributes (`groups`, `group`,
`iter`, `adjust`, `format`, `n_indices`, plus `burn_in` and
`burn_in_for` when `burn_in` is set).
[`print()`](https://rdrr.io/r/base/print.html) previews the first `n`
indices rounded to `digits`.
[`summary()`](https://rdrr.io/r/base/summary.html) returns plain data
frames for `"comparison"` (default), `"raw"` (also `x$raw`: covariates
and per-sequence indices), or `"meta"` (also `x$meta`: covariates
alone), and `[` subsets to a plain data frame.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws one facet
per index showing each group's mean and 95% `t` interval (treating
sequences as independent, and placing `"burn-in"` first if present).

## Details

Consider a single sequence recorded over six places:

|           |      |      |           |       |       |      |
|-----------|------|------|-----------|-------|-------|------|
| Position  | 1    | 2    | 3         | 4     | 5     | 6    |
| **State** | Read | Read | *missing* | Write | Write | Read |

A **position** is one place in the sequence, corresponding to one state
column of the input data; there are `6` positions here. A position is
observed when it holds a state, and `5` are observed in this sequence,
so `valid_n` is `5`. A **spell** is an unbroken stretch of consecutive
observed positions in which the same state continues: the missing
position breaks the sequence into `3` spells, `Read` (`2` positions),
`Write` (`2`), and `Read` (`1`), giving a mean spell duration of `5/3`
and a longest spell of `2`. A **transition** is a move from one observed
position to the immediately adjacent observed position, even when the
state stays the same. This sequence has `3` transitions (`Read` to
`Read` at positions `1-2`, `Write` to `Write` at `4-5`, and `Write` to
`Read` at `5-6`), of which one changes the state, so `transition_rate`
is `1/3`; because position `3` is missing, it separates the first `Read`
spell from `Write`, and that pair is not a transition.

Each sequence extends up to `p`, the position of its last observed
state; any positions after `p` are trailing padding and are ignored.
Throughout, `a` denotes the number of distinct states across the entire
dataset rather than within one sequence. Ties between states go to
whichever comes first in [`sort()`](https://rdrr.io/r/base/sort.html)
order, unless noted otherwise. For a sequence with no observed states,
`valid_n` and `unique_states` are `0` and every other index is `NA`.
Unless another sequence is shown, worked examples below refer to
`A A B A`.

### Length

- `valid_n`: Counts the observed positions in the sequence.

- `valid_proportion`: Gives `valid_n / p`, the share of positions up to
  the last observed state that are not missing.

- `unique_states`: Counts how many distinct states appear in the
  sequence.

### Spells

- `mean_spell_duration`, `max_spell_duration`: Give the mean length and
  the greatest length among the sequence's spells, measured in
  positions. In `A A B A` the spells have lengths `2`, `1`, and `1`,
  giving a mean of `4/3` and a maximum of `2`.

### Composition

- `longitudinal_entropy`: Measures how evenly the sequence is spread
  across the states of the dataset, from `0` (a single state throughout)
  to `1` (all `a` states visited equally often). It equals the Shannon
  entropy of the sequence's state shares divided by `log(a)`, or `0`
  when `a = 1`. A sequence that leaves out any state occurring in the
  data cannot reach `1`.

- `simpson_diversity`: Equals one minus the sum of squared state shares,
  which is the probability that two observed positions drawn at random
  with replacement hold different states.

- `dominant_state`, `dominant_proportion`, `dominant_max_spell`:
  Identify the most frequent state in the sequence, its share of the
  observed positions, and the length of its longest spell in positions.

### Transitions

- `self_loop_tendency`, `transition_rate`: Give the share of transitions
  that remain in the same state and the share that switch to another
  state. The two sum to `1` and are `NA` when the sequence has no two
  adjacent observed positions.

- `transition_complexity`: Counts how many distinct state-changing
  transitions occur in the sequence (`A -> B` and `B -> A` count as two)
  as a share of the `a(a - 1)` possible directed switches. It is `0`
  when no transition changes state (including when no transition exists)
  and `NA` when the dataset holds only one state.

### Start and end

- `first_state`, `last_state`: Record the first and the last observed
  state of the sequence.

- `initial_state_persistence`: Measures how far the opening spell
  extends across the sequence span, as the length of that first spell
  divided by `p` (`2/4` in `A A B A`).

- `initial_state_proportion`: Gives the share of all observed positions
  that hold the first state, including later returns after leaving it
  (`3/4` in `A A B A`).

- `initial_state_influence_decay`: Contrasts the presence of the first
  state near the start and near the end of the sequence, subtracting its
  share in the last third (positions `ceiling(2 * p / 3)` to `p`) from
  its share in the first third (positions `1` to `ceiling(p / 3)`).
  Missing positions count toward the length of each third (`-1` is
  possible only when leading positions are missing), and positive values
  indicate that the first state fades while negative values indicate
  that it grows (`2/2 - 1/2 = 0.5` in `A A B A`).

### Patterns

- `emergent_state`: Names the state with the longest qualifying spell of
  at least `3` positions, or `NA` when none qualifies. Three kinds of
  spell of length `3` or more can qualify, with ties in length broken in
  this order: (1) any spell strictly longer than `dominant_max_spell`
  (if several tie, the earliest in the sequence wins); (2) the longest
  spell of the dominant state, provided the dominant state is not the
  first state; and (3) a later spell of the first state that is strictly
  more than half as long as the opening spell. Because rule (1) places
  no restriction on where the spell occurs, even the opening spell can
  win: in `A A A B B C B B`, the emergent state is `A`.

- `emergent_state_persistence`, `emergent_state_proportion`: Report the
  length in positions of the spell that qualified `emergent_state`,
  together with the share of all observed positions in the sequence that
  hold `emergent_state` across every one of its spells. In
  `B B A A A B B`, `A` qualifies with persistence `3` and proportion
  `3/7`.

- `cyclic_feedback_strength`: Measures how strongly states repeat at a
  regular lag. For every lag `l` from `2` to the width of the data minus
  `1`, it divides the number of observed positions whose state recurs
  `l` positions later by `p - l` (for `p > l`), and reports the maximum
  across lags (`0` when `p < 3` or the data have fewer than `3` state
  columns). A score of `1` does not always imply genuine oscillation:
  `A B A B` scores `1` at lag `2`, as do `A A A` and `A A B A`, whose
  first and last positions match at lag `3`.

### Composites

- `integrative_potential`: Returned when `favorable` is supplied; gives
  the weighted share of observed positions holding a favourable state
  when each observed position index is raised to `omega` (Brzinsky-Fay,
  2018).

- `complexity_index`: Combines diversity, switching, and variation in
  spell length as
  `0.4 * longitudinal_entropy + 0.4 * transition_rate + 0.2 * min(CV, 1)`,
  where `CV` is the standard deviation of the spell lengths divided by
  their mean. It lies between `0` and `1` (`0` for a sequence of a
  single spell, and `NA` when missing positions create multiple spells
  without leaving any transition) and differs from the geometric index
  of `TraMineR::seqici()` (Gabadinho et al., 2011).

`emergent_state`, `cyclic_feedback_strength`, and the one-third windows
of `initial_state_influence_decay` follow `codyna`'s descriptive rules
rather than estimating a population parameter. On sequences without
internal missing gaps, the indices shared with `TraMineR` (`seqindic()`,
`seqistatd()`, `seqdur()`, and `seqintegr()`) match exactly; at an
internal gap TraMineR joins the states on either side into one sequence,
so spell lengths and transition counts differ there.

## Burn-in

With `burn_in`, an opening window of `burn_in` positions (or
`burn_in * p` rounded half up, at least `1` position, when
`0 < burn_in < 1`) defines each sequence's baseline `initial_state` as
the most frequent observed state in that window, breaking ties by
earliest appearance in the window. `initial_state` is inserted right
after `first_state`, which still records the very first observed state.
Let `q` be the position of the last observed state after the burn-in,
counted from the first post-burn-in position:

- `initial_state_proportion`: Share of observed post-burn-in positions
  holding `initial_state`.

- `initial_state_persistence`: `0` if the last observed position of the
  burn-in window already holds another state; otherwise, starting from
  the first observed post-burn-in position, the number of consecutive
  positions in `initial_state` before a state change or missing
  position, divided by `q`.

- `initial_state_influence_decay`: Share of the burn-in window holding
  `initial_state` minus its share in the last third of the post-burn-in
  span (positions `ceiling(2 * q / 3)` to `q`), with missing positions
  counted in both denominators. Because `initial_state` is always
  present in the burn-in window, this index cannot reach `-1` and is
  usually positive.

- `emergent_state`, `emergent_state_persistence`,
  `emergent_state_proportion`: Evaluated on the post-burn-in positions
  with `initial_state` in place of `first_state` (the opening
  post-burn-in spell of `initial_state` has length `0` if the burn-in
  ended in another state or the first observed post-burn-in position is
  another state).

All six indices above are `NA` if either the burn-in window or the
positions after it contain no observed states. Under
`burn_in_for = "comparison"` (default), all remaining indices use the
full sequence; under `burn_in_for = "all"`, every index except
`first_state` is computed on the post-burn-in positions alone.

## Comparing groups

Sequences with `NA` on the grouping variable are excluded, and sequences
with `NA` on a given index are omitted only from that index (for
example, a sequence with no two adjacent observed positions has no
`transition_rate`). Group differences on each numeric index are measured
by the one-way `F` statistic, which equals the squared pooled `t`
statistic for two groups. Its permutation p-value is
`(b + 1) / (iter + 1)`, where `b` is the number of random shuffles of
the group labels whose `F` is at least as large as observed (Good,
2005); call [`base::set.seed()`](https://rdrr.io/r/base/Random.html)
beforehand for reproducible p-values, and set `adjust` for `p_adj`.
`eta_squared` gives the between-group share of variance for any number
of groups, and for two groups `hedges_g` gives the small-sample
bias-corrected standardised mean difference with its 95%
normal-approximation interval `g_lower`, `g_upper` (Hedges, 1981).

## References

Saqr, M., Tikka, S., & López-Pernas, S. (2026). codyna: Complex Dynamic
Systems. R package version 1.0.0.

Brzinsky-Fay, C. (2018). Unused resources: Sequence and trajectory
indicators. International Symposium on Sequence Analysis and Related
Methods, Monte Verità.

Good, P. (2005). *Permutation, parametric and bootstrap tests of
hypotheses*. Springer.
[doi:10.1007/b138696](https://doi.org/10.1007/b138696)

Hedges, L. V. (1981). Distribution theory for Glass's estimator of
effect size and related estimators. *Journal of Educational Statistics*,
6(2), 107-128.
[doi:10.3102/10769986006002107](https://doi.org/10.3102/10769986006002107)

Gabadinho, A., Ritschard, G., Müller, N. S., & Studer, M. (2011).
Analyzing and visualizing state sequences in R with TraMineR. Journal of
Statistical Software, 40(4), 1-37.
[doi:10.18637/jss.v040.i04](https://doi.org/10.18637/jss.v040.i04)

## See also

[`sequence_patterns`](https://pak.dynasite.org/Nestimate/reference/sequence_patterns.md),
[`extract_sequences`](https://pak.dynasite.org/Nestimate/reference/extract_sequences.md)

## Examples

``` r
head(sequence_metrics(trajectories))
#>   valid_n valid_proportion unique_states mean_spell_duration max_spell_duration
#> 1      12                1             3            1.714286                  4
#> 2      15                1             2            5.000000                  9
#> 3      15                1             2            3.750000                  8
#> 4      15                1             2            1.875000                  5
#> 5      15                1             3            1.875000                  3
#> 6      15                1             2            1.666667                  3
#>   longitudinal_entropy simpson_diversity self_loop_tendency transition_rate
#> 1            0.8734790         0.5694444          0.4545455       0.5454545
#> 2            0.2229449         0.1244444          0.8571429       0.1428571
#> 3            0.3574277         0.2311111          0.7857143       0.2142857
#> 4            0.5793802         0.4444444          0.5000000       0.5000000
#> 5            0.7312088         0.4800000          0.5000000       0.5000000
#> 6            0.5793802         0.4444444          0.4285714       0.5714286
#>   transition_complexity initial_state_persistence initial_state_proportion
#> 1             0.6666667                0.08333333                0.5833333
#> 2             0.3333333                0.60000000                0.9333333
#> 3             0.3333333                0.06666667                0.1333333
#> 4             0.3333333                0.33333333                0.6666667
#> 5             0.6666667                0.20000000                0.6666667
#> 6             0.3333333                0.13333333                0.6666667
#>   initial_state_influence_decay cyclic_feedback_strength first_state last_state
#> 1                   -0.35000000                1.0000000      Active     Active
#> 2                    0.16666667                1.0000000     Average    Average
#> 3                    0.03333333                1.0000000     Average     Active
#> 4                    0.50000000                0.6666667      Active    Average
#> 5                    0.30000000                0.8000000      Active    Average
#> 6                   -0.06666667                1.0000000     Average    Average
#>   dominant_state dominant_proportion dominant_max_spell emergent_state
#> 1         Active           0.5833333                  4         Active
#> 2        Average           0.9333333                  9        Average
#> 3         Active           0.8666667                  8         Active
#> 4         Active           0.6666667                  5         Active
#> 5         Active           0.6666667                  3         Active
#> 6        Average           0.6666667                  3        Average
#>   emergent_state_persistence emergent_state_proportion complexity_index
#> 1                          4                 0.5833333        0.7138228
#> 2                          5                 0.9333333        0.3063208
#> 3                          8                 0.8666667        0.4102016
#> 4                          3                 0.6666667        0.5872441
#> 5                          3                 0.6666667        0.5981935
#> 6                          3                 0.6666667        0.5642465

head(sequence_metrics(trajectories, favorable = "Active"))
#>   valid_n valid_proportion unique_states mean_spell_duration max_spell_duration
#> 1      12                1             3            1.714286                  4
#> 2      15                1             2            5.000000                  9
#> 3      15                1             2            3.750000                  8
#> 4      15                1             2            1.875000                  5
#> 5      15                1             3            1.875000                  3
#> 6      15                1             2            1.666667                  3
#>   longitudinal_entropy simpson_diversity self_loop_tendency transition_rate
#> 1            0.8734790         0.5694444          0.4545455       0.5454545
#> 2            0.2229449         0.1244444          0.8571429       0.1428571
#> 3            0.3574277         0.2311111          0.7857143       0.2142857
#> 4            0.5793802         0.4444444          0.5000000       0.5000000
#> 5            0.7312088         0.4800000          0.5000000       0.5000000
#> 6            0.5793802         0.4444444          0.4285714       0.5714286
#>   transition_complexity initial_state_persistence initial_state_proportion
#> 1             0.6666667                0.08333333                0.5833333
#> 2             0.3333333                0.60000000                0.9333333
#> 3             0.3333333                0.06666667                0.1333333
#> 4             0.3333333                0.33333333                0.6666667
#> 5             0.6666667                0.20000000                0.6666667
#> 6             0.3333333                0.13333333                0.6666667
#>   initial_state_influence_decay cyclic_feedback_strength first_state last_state
#> 1                   -0.35000000                1.0000000      Active     Active
#> 2                    0.16666667                1.0000000     Average    Average
#> 3                    0.03333333                1.0000000     Average     Active
#> 4                    0.50000000                0.6666667      Active    Average
#> 5                    0.30000000                0.8000000      Active    Average
#> 6                   -0.06666667                1.0000000     Average    Average
#>   dominant_state dominant_proportion dominant_max_spell emergent_state
#> 1         Active           0.5833333                  4         Active
#> 2        Average           0.9333333                  9        Average
#> 3         Active           0.8666667                  8         Active
#> 4         Active           0.6666667                  5         Active
#> 5         Active           0.6666667                  3         Active
#> 6        Average           0.6666667                  3        Average
#>   emergent_state_persistence emergent_state_proportion integrative_potential
#> 1                          4                 0.5833333            0.62820513
#> 2                          5                 0.9333333            0.08333333
#> 3                          8                 0.8666667            0.90833333
#> 4                          3                 0.6666667            0.56666667
#> 5                          3                 0.6666667            0.59166667
#> 6                          3                 0.6666667            0.00000000
#>   complexity_index
#> 1        0.7138228
#> 2        0.3063208
#> 3        0.4102016
#> 4        0.5872441
#> 5        0.5981935
#> 6        0.5642465

# the initial state is the most frequent one of the first three steps
head(sequence_metrics(trajectories, burn_in = 3))
#>   valid_n valid_proportion unique_states mean_spell_duration max_spell_duration
#> 1      12                1             3            1.714286                  4
#> 2      15                1             2            5.000000                  9
#> 3      15                1             2            3.750000                  8
#> 4      15                1             2            1.875000                  5
#> 5      15                1             3            1.875000                  3
#> 6      15                1             2            1.666667                  3
#>   longitudinal_entropy simpson_diversity self_loop_tendency transition_rate
#> 1            0.8734790         0.5694444          0.4545455       0.5454545
#> 2            0.2229449         0.1244444          0.8571429       0.1428571
#> 3            0.3574277         0.2311111          0.7857143       0.2142857
#> 4            0.5793802         0.4444444          0.5000000       0.5000000
#> 5            0.7312088         0.4800000          0.5000000       0.5000000
#> 6            0.5793802         0.4444444          0.4285714       0.5714286
#>   transition_complexity initial_state_persistence initial_state_proportion
#> 1             0.6666667                 0.1111111                0.1111111
#> 2             0.3333333                 0.5000000                0.9166667
#> 3             0.3333333                 0.5000000                0.9166667
#> 4             0.3333333                 0.1666667                0.5833333
#> 5             0.6666667                 0.0000000                0.5833333
#> 6             0.3333333                 0.0000000                0.6666667
#>   initial_state_influence_decay cyclic_feedback_strength first_state
#> 1                     0.6666667                1.0000000      Active
#> 2                     0.0000000                1.0000000     Average
#> 3                    -0.3333333                1.0000000     Average
#> 4                     0.6000000                0.6666667      Active
#> 5                     0.4000000                0.8000000      Active
#> 6                    -0.1333333                1.0000000     Average
#>   initial_state last_state dominant_state dominant_proportion
#> 1    Disengaged     Active         Active           0.5833333
#> 2       Average    Average        Average           0.9333333
#> 3        Active     Active         Active           0.8666667
#> 4        Active    Average         Active           0.6666667
#> 5        Active    Average         Active           0.6666667
#> 6       Average    Average        Average           0.6666667
#>   dominant_max_spell emergent_state emergent_state_persistence
#> 1                  4         Active                          4
#> 2                  9        Average                          5
#> 3                  8         Active                          5
#> 4                  5         Active                          3
#> 5                  3         Active                          3
#> 6                  3        Average                          3
#>   emergent_state_proportion complexity_index
#> 1                 0.6666667        0.7138228
#> 2                 0.9166667        0.3063208
#> 3                 0.9166667        0.4102016
#> 4                 0.5833333        0.5872441
#> 5                 0.5833333        0.5981935
#> 6                 0.6666667        0.5642465

# compare the indices of the first and second halves of each session
halves <- mark_phases(human_long, actor = "session_id",
                      time = "order_in_session",
                      labels = c("early", "late"))
net <- build_network(halves, actor = "session_id", action = "cluster",
                     group = "phase", method = "relative")
#> Metadata aggregated per session: ties resolved by first occurrence in 'session_date' (2 sessions), 'code' (125 sessions)
#> Metadata aggregated per session: ties resolved by first occurrence in 'session_date' (2 sessions), 'code' (114 sessions)
set.seed(1)
by_phase <- sequence_metrics(net, iter = 19)
by_phase
#> Sequence metrics by phase  [19 indices | 2 groups: early, late]
#>   permutation of the one-way F: 19 iter (BH)
#> 
#>  index                 group n   mean  sd    diff  g     g_lo  g_hi  eta_sq
#>  valid_n               early 425 12.44 12.00  0.40  0.03 -0.10  0.17 0.00  
#>  valid_n               late  429 12.84 11.98  0.40  0.03 -0.10  0.17 0.00  
#>  valid_proportion      early 425  1.00  0.00  0.00    NA    NA    NA   NA  
#>  valid_proportion      late  429  1.00  0.00  0.00    NA    NA    NA   NA  
#>  unique_states         early 425  2.42  0.74  0.20  0.31  0.17  0.44 0.02  
#>  unique_states         late  429  2.62  0.58  0.20  0.31  0.17  0.44 0.02  
#>  mean_spell_duration   early 425  2.21  0.93 -0.36 -0.41 -0.54 -0.27 0.04  
#>  mean_spell_duration   late  429  1.85  0.84 -0.36 -0.41 -0.54 -0.27 0.04  
#>  max_spell_duration    early 425  3.97  1.75 -0.28 -0.14 -0.28 -0.01 0.01  
#>  max_spell_duration    late  429  3.69  2.16 -0.28 -0.14 -0.28 -0.01 0.01  
#>  longitudinal_entropy  early 425  0.61  0.30  0.13  0.47  0.33  0.60 0.05  
#>  longitudinal_entropy  late  429  0.73  0.24  0.13  0.47  0.33  0.60 0.05  
#>  simpson_diversity     early 425  0.41  0.20  0.09  0.50  0.36  0.63 0.06  
#>  simpson_diversity     late  429  0.50  0.16  0.09  0.50  0.36  0.63 0.06  
#>  self_loop_tendency    early 418  0.59  0.23 -0.14 -0.60 -0.74 -0.46 0.08  
#>  self_loop_tendency    late  423  0.45  0.22 -0.14 -0.60 -0.74 -0.46 0.08  
#>  transition_rate       early 418  0.41  0.23  0.14  0.60  0.46  0.74 0.08  
#>  transition_rate       late  423  0.55  0.22  0.14  0.60  0.46  0.74 0.08  
#>  transition_complexity early 425  0.47  0.31  0.06  0.20  0.07  0.34 0.01  
#>  transition_complexity late  429  0.53  0.27  0.06  0.20  0.07  0.34 0.01  
#>  F     p    p_adj 
#>   0.24 0.65 0.65  
#>   0.24 0.65 0.65  
#>     NA NA   NA    
#>     NA NA   NA    
#>  20.03 0.05 0.0692
#>  20.03 0.05 0.0692
#>  35.24 0.05 0.0692
#>  35.24 0.05 0.0692
#>   4.38 0.2  0.24  
#>   4.38 0.2  0.24  
#>  46.76 0.05 0.0692
#>  46.76 0.05 0.0692
#>  52.75 0.05 0.0692
#>  52.75 0.05 0.0692
#>  75.70 0.05 0.0692
#>  75.70 0.05 0.0692
#>  75.70 0.05 0.0692
#>  75.70 0.05 0.0692
#>   8.65 0.05 0.0692
#>   8.65 0.05 0.0692
#>   ... and 9 more indices (18 rows); summary() returns them all
plot(by_phase)

```
