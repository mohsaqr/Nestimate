# Transitions inside one unit or across units

When an event log records several codes inside one unit, such as several
codes in one message, two adjacent events can form a transition in two
ways. The transition can join two codes from the same unit, which shows
how a unit is composed. It can also join the last code of one unit and
the first code of the next unit, which marks a turn.
`transition_scope()` sorts the events as
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md)
does, forms adjacent pairs within each actor, and counts how many
transitions fall inside units and how many cross units.

## Usage

``` r
transition_scope(
  data,
  action,
  actor,
  unit,
  time = NULL,
  order = NULL,
  edges = NULL,
  by_edge = TRUE
)
```

## Arguments

- data:

  A data frame of events with one row per event. It supplies the columns
  named by the other arguments. Changing it changes the sequences and
  transition counts.

- action:

  A character string naming the event column in `data`, as in
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).
  Rows with a missing value in this column are removed before pairs are
  formed. Changing it changes which codes appear in `from` and `to`.

- actor:

  A character string naming the column that defines a sequence, as in
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).
  Pairs are kept only when both events share the same non-missing actor
  value. Unlike
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
  the function does not start a new sequence after a long time gap.
  Changing it changes how events are grouped into sequences.

- unit:

  A character string naming the column whose equal consecutive values
  mark one unit, such as a message identifier. It determines whether a
  transition counts as within-unit or between-unit. Changing it changes
  `within`, `between`, and `share_within`.

- time:

  A character string naming a sorting column within each sequence, or
  `NULL` to keep row order unless `order` is given. Character values are
  parsed as
  [`prepare()`](https://pak.dynasite.org/Nestimate/reference/prepare.md)
  reads them, and numeric values are used directly. Changing it changes
  which pairs are adjacent.

- order:

  A character string naming a tie-breaking column within each sequence,
  or `NULL` to break ties by row index. It is applied after `actor` and
  `time`, and without `time` it alone sorts the events of a sequence.
  Changing it can alter which pairs are adjacent when timestamps tie.

- edges:

  Either `NULL` or a data frame with `from` and `to` columns, such as a
  [`transition_effects()`](https://pak.dynasite.org/Nestimate/reference/transition_effects.md)
  table. When supplied, the output keeps those transitions in that order
  and fills missing pairs with zeros. Changing it restricts or reorders
  the returned edges.

- by_edge:

  A logical value that defaults to `TRUE`. When `TRUE`, the function
  returns one row per transition; when `FALSE`, it returns one row
  summarizing all transitions together.

## Value

When `by_edge` is `TRUE`, a data frame with one row per transition and
these columns:

- `from`: Origin action label.

- `to`: Destination action label.

- `transitions`: Total number of transitions for the pair.

- `within`: Number of transitions inside one unit.

- `between`: Number of transitions across units, equal to
  `transitions - within`.

- `share_within`: Share of transitions inside one unit, equal to
  `within / transitions`, or `NA` when `transitions` is `0`.

When `by_edge` is `FALSE`, a one-row data frame with `transitions`,
`within`, `between`, and `share_within` over all transitions (`NA` for
`share_within` when there are no transitions).

## Details

The function orders `data` by `actor`, optional parsed `time`, optional
`order`, and original row position. It then drops rows where `action` is
missing. Adjacent rows with the same non-missing `actor` form one
transition pair from the earlier `action` to the later `action`.

A pair is marked as within-unit when `unit` matches on both rows, and as
between-unit when it differs. When `unit` is missing on either row,
`within`, `between` and `share_within` are `NA` for that transition, and
for the whole table when `by_edge` is `FALSE`. When `by_edge` is `TRUE`,
counts are aggregated by `(from, to)` pair, sorted by descending
`transitions`, then `from`, then `to`, unless `edges` fixes the order.
When `by_edge` is `FALSE`, counts are summed across all pairs.

## See also

[`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)

## Examples

``` r
events <- data.frame(
  chat = c(1, 1, 1, 1, 2, 2, 2),
  message = c(1, 1, 2, 3, 4, 5, 5),
  code = c("ask", "code", "explain", "ask", "ask", "explain", "example"))
transition_scope(events, action = "code", actor = "chat", unit = "message")
#>      from      to transitions within between share_within
#> 1     ask    code           1      1       0            1
#> 2     ask explain           1      0       1            0
#> 3    code explain           1      0       1            0
#> 4 explain     ask           1      0       1            0
#> 5 explain example           1      1       0            1
transition_scope(events, action = "code", actor = "chat", unit = "message",
                 by_edge = FALSE)
#>   transitions within between share_within
#> 1           5      2       3          0.4
```
