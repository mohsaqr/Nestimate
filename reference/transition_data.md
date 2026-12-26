# Transitions of a sequence network, one row per transition

`transition_data()` converts a sequence transition network into a table
with one row for each observed transition. Each row records the starting
state, the destination state, the covariates of the sequence, and the
position of the transition. Researchers use this table to inspect the
exact data that
[`transition_regression()`](https://pak.dynasite.org/Nestimate/reference/transition_regression.md)
fits.

## Usage

``` r
transition_data(net, covariate_data = NULL, by = NULL, session_progress = NULL)
```

## Arguments

- net:

  A network built from sequences, supplied as a network of counts
  ([`build_ftna()`](https://pak.dynasite.org/Nestimate/reference/build_ftna.md))
  or row proportions
  ([`build_tna()`](https://pak.dynasite.org/Nestimate/reference/build_tna.md)),
  a grouped network (`build_network(group = )`,
  [`cluster_network()`](https://pak.dynasite.org/Nestimate/reference/cluster_network.md)),
  or a clustering
  ([`build_clusters()`](https://pak.dynasite.org/Nestimate/reference/build_clusters.md)).
  Other weightings, such as attention, co-occurrence, windows, or start
  and end states, are not accepted. Models from the `tna` package
  ([`tna::tna()`](https://sonsoles.me/tna/reference/build_model.html),
  [`tna::ftna()`](https://sonsoles.me/tna/reference/build_model.html),
  [`tna::group_model()`](https://sonsoles.me/tna/reference/group_model.html))
  are accepted in the same way if they keep their sequences. Their
  covariates are the columns that
  [`tna::prepare_data()`](https://sonsoles.me/tna/reference/prepare_data.html)
  kept, so a model built from sequences alone has none. A group or
  cluster becomes a covariate column named after the grouping, such as
  `"cluster"`.

- covariate_data:

  An optional data frame of external covariates, such as one row per
  student, joined onto the transition table using `by`. Leaving it as
  `NULL` skips the external join.

- by:

  A character vector naming the key column or columns shared by the
  network metadata and `covariate_data`. Each key value must appear once
  in `covariate_data` when joining external covariates, and no key may
  be missing.

- session_progress:

  An optional vector of two column names, `c(session = , within = )`,
  that adds a `session_progress` column. It measures a session's rank
  among the sessions of its `within` unit divided by the total number of
  those sessions. Sessions are ordered by the number that ends their
  identifier.

## Value

The function returns a data frame with one row per observed transition.
It includes the following columns:

- `sequence`: Identifier of the sequence containing the transition.

- `position`: Column index of the state that the transition leaves.

- `from`: Factor giving the starting state over the network state set.

- `to`: Factor giving the destination state over the network state set.

- Metadata columns: Columns carried over from the network metadata,
  excluding clashing names.

- External covariates: Columns joined from `covariate_data` when
  provided.

- `progress`: Value of `position` divided by the number of transitions
  in the sequence.

- `session_progress`: Relative session order when `session_progress` is
  supplied.

Because a transition links two adjacent observed states, a missing value
before the last observed state leaves fewer transitions. In that case,
`position` can differ from the transition rank, and `progress` can
exceed `1`. For example, `NA, A, B, A` yields two transitions at
positions `2` and `3`, with `progress` equal to `1` and `1.5`. Without
missing values, `position` starts at `1` and `progress` reaches at most
`1`.

## Details

### Column rules

Metadata columns named `sequence`, `position`, `from`, `to`, or
`progress` are omitted, with a warning, because the output computes
columns with those names. Rename such columns before calling the
function if you need to keep them.

### Joining and grouping

When `covariate_data` is supplied, key values in `by` that lack a
matching row in `covariate_data` produce missing covariate values and a
message. The other columns of `covariate_data` must not already be in
the metadata. Multiple grouping columns are reconstructed by splitting
group labels on `"-"`, so their values must not contain `"-"`.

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
