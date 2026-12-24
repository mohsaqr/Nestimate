# Transitions of a sequence network, one row per transition

Turns a transition network into a table with one row per observed
transition: the state it leaves, the state it enters, the covariates of
its sequence and its position. This is the table
[`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
fits, and it is returned so the data the model sees can be inspected.

## Usage

``` r
transition_data(net, covariate_data = NULL, by = NULL, session_progress = NULL)
```

## Arguments

- net:

  A network built from sequences: a `netobject` of counts
  ([`build_ftna()`](https://pak.dynasite.org/Nestimate/reference/build_ftna.md))
  or row proportions
  ([`build_tna()`](https://pak.dynasite.org/Nestimate/reference/build_tna.md)),
  a `netobject_group` (`build_network(group = )`,
  [`cluster_network()`](https://pak.dynasite.org/Nestimate/reference/cluster_network.md))
  or a `net_clustering`
  ([`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)).
  A model of the tna package is read in the same way:
  [`tna::tna()`](https://sonsoles.me/tna/reference/build_model.html) and
  [`tna::ftna()`](https://sonsoles.me/tna/reference/build_model.html) as
  a network,
  [`tna::group_model()`](https://sonsoles.me/tna/reference/group_model.html)
  as a grouped network. Its covariates are the columns that
  [`tna::prepare_data()`](https://sonsoles.me/tna/reference/prepare_data.html)
  kept, so a model built from sequences alone has none. A group or
  cluster becomes a covariate column named after the grouping
  (`attr(net, "group_col")`, e.g. `"cluster"`).

- covariate_data:

  Optional data frame of covariates kept outside the network, such as
  one row per student, joined to the transitions by `by`.

- by:

  Character. The key column(s) shared by the network's metadata and
  `covariate_data`. Each key must appear once in `covariate_data`.

- session_progress:

  Optional `c(session = , within = )`, two column names. Adds
  `session_progress`: the position of a session among the sessions of
  its `within` unit, divided by their number. Sessions are ordered by
  the number that ends their id.

## Value

A data frame with one row per transition: `sequence`, `position` (the
column of the state the transition leaves), `from`, `to` (factors over
the network's states), the network's metadata, the columns of
`covariate_data`, `progress` (`position` divided by the number of
transitions of the sequence) and `session_progress` when requested. A
transition is a pair of adjacent observed states, so a sequence with a
missing position has fewer transitions than columns: `position` is then
not the rank of the transition, and `progress` can exceed 1. For
example, the sequence `NA, A, B, A` gives two transitions, at positions
2 and 3, with `progress` 1 and 1.5; without missing positions,
`position` 1 is the first transition and `progress` runs up to 1.

## Details

A metadata column named `sequence`, `position`, `from`, `to` or
`progress` is left out, with a warning of class
`nestimate_column_clash`, because the table computes a column of that
name; rename it to keep it.

A tna model that keeps no sequences raises an error of class
`nestimate_tna_unrebuilt`. The network's weights must be the counts or
the row proportions of its adjacent transitions; any other weighting
(attention, co-occurrence, windows, start or end states) raises an error
of class `nestimate_not_transition_counts`. A key in `by` without a row
in `covariate_data` gives missing covariates and a message; duplicated
keys (`nestimate_duplicate_key`), missing or absent key columns
(`nestimate_bad_key`) and covariate columns already in the metadata
(`nestimate_column_clash`) are errors. Several grouping columns are
restored by splitting the group names on `"-"`; a value that contains
`"-"` raises `nestimate_ambiguous_group`.

## See also

[`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)

## Examples

``` r
net <- build_ftna(group_regulation_long, action = "Action", actor = "Actor",
                  time = "Time")
head(transition_data(net))
#>   sequence position      from        to Actor Achiever Group Course  progress
#> 1        1        1  cohesion consensus     1     High     1      A 0.1428571
#> 2        1        2 consensus   discuss     1     High     1      A 0.2857143
#> 3        1        3   discuss synthesis     1     High     1      A 0.4285714
#> 4        1        4 synthesis     adapt     1     High     1      A 0.5714286
#> 5        1        5     adapt consensus     1     High     1      A 0.7142857
#> 6        1        6 consensus      plan     1     High     1      A 0.8571429
```
