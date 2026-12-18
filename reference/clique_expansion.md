# Project a hypergraph onto a pairwise network

`clique_expansion()` projects a hypergraph onto an ordinary pairwise
network, its *clique expansion* (also called the "downgrade" of a
hypergraph to a dyadic graph): each hyperedge links every pair of its
members, and the weight between two nodes sums these links over the
hyperedges. It takes a `net_hypergraph` from
[`build_hypergraph()`](https://pak.dynasite.org/Nestimate/reference/build_hypergraph.md)
or
[`bipartite_groups()`](https://pak.dynasite.org/Nestimate/reference/bipartite_groups.md)
and returns an undirected
[netobject](https://pak.dynasite.org/Nestimate/reference/build_network.md).
With binary incidence, the weight `W[i, j]` is the number of hyperedges
containing both `i` and `j`. With weighted incidence and
`weighted = TRUE`, it is \\\sum_e B\_{ie} B\_{je}\\ over every hyperedge
`e`, where `B` is the incidence matrix as stored, including its cells of
zero or negative summed weight.
[`bipartite_groups()`](https://pak.dynasite.org/Nestimate/reference/bipartite_groups.md)
keeps such a cell in the incidence although the player is not a member
of that hyperedge, so a non-member can add to, or subtract from, a
pair's weight: with weights 2 and 3 for A and B in a group where C sums
to -1, the projection gives A-B 6 and A-C -2 from that group alone. Use
`weighted = FALSE` to count shared memberships only.

The projection keeps which pairs co-occur and how often, and drops the
groups themselves: three hyperedges `{A, B}`, `{B, C}` and `{A, C}` give
the same network as one hyperedge `{A, B, C}`. Read its edges as
pairwise co-occurrence;
[`hypergraph_measures()`](https://pak.dynasite.org/Nestimate/reference/hypergraph_measures.md)
and
[`hypergraph_centrality()`](https://pak.dynasite.org/Nestimate/reference/hypergraph_centrality.md)
work on the groups.

## Usage

``` r
clique_expansion(hg, weighted = TRUE)
```

## Arguments

- hg:

  A hypergraph, from
  [`build_hypergraph()`](https://pak.dynasite.org/Nestimate/reference/build_hypergraph.md)
  or
  [`bipartite_groups()`](https://pak.dynasite.org/Nestimate/reference/bipartite_groups.md).

- weighted:

  Whether to use the hypergraph's incidence values. With `TRUE`
  (default), a weighted hypergraph (from
  [`bipartite_groups()`](https://pak.dynasite.org/Nestimate/reference/bipartite_groups.md)
  with `weight`) gives a weighted projection; with `FALSE`, the
  incidence is binarised first (a cell counts when it is positive), so
  each weight counts the hyperedges the pair shares. For an unweighted
  hypergraph the two agree.

## Value

A `netobject` (class `c("netobject", "cograph_network")`) with method
`"clique_expansion"`, undirected.
[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`extract_edges()`](https://pak.dynasite.org/Nestimate/reference/extract_edges.md),
[`net_centrality()`](https://pak.dynasite.org/Nestimate/reference/net_centrality.md)
and
[`cograph::splot()`](https://sonsoles.me/cograph/reference/splot.html)
read it as any network from
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).
It carries no data, so the resampling verbs, such as
[`bootstrap_network()`](https://pak.dynasite.org/Nestimate/reference/bootstrap_network.md),
and sequence clustering refuse it. Its weight matrix is
`W = incidence %*% t(incidence)` with a zero diagonal, and it holds the
standard `netobject` fields (`weights`, `nodes`, `edges`, `n_nodes`,
`n_edges`, `meta`). `edges` has one row per non-zero upper-triangle
cell, with integer `from`/`to` node indices and `weight`. `params`
records `source`, `weighted`, `n_hyperedges` and
`hypergraph_size_distribution`.

## Details

The weight matrix is computed in one BLAS call, `tcrossprod(incidence)`,
in `O(n_nodes^2 * n_hyperedges)` time. With binary incidence (an
unweighted hypergraph, or `weighted = FALSE`), its off-diagonal counts
are those of
[`cooccurrence()`](https://pak.dynasite.org/Nestimate/reference/cooccurrence.md)
on the same groups, which also keeps the diagonal.

## Note

Experimental. Validated against `tcrossprod(incidence)` with a zero
diagonal. No external R package exposes clique expansion as a primitive;
the implementation restates the definition in one line.

## References

Tian, H., & Zafarani, R. (2024). Higher-order networks representation
and learning: A survey. *ACM SIGKDD Explorations Newsletter* 26(1),
1-18.

## See also

[`build_hypergraph()`](https://pak.dynasite.org/Nestimate/reference/build_hypergraph.md),
[`bipartite_groups()`](https://pak.dynasite.org/Nestimate/reference/bipartite_groups.md),
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md).

## Examples

``` r
df <- data.frame(
  player  = c("A", "B", "C", "A", "B", "D", "C", "D", "E"),
  session = c("S1", "S1", "S1", "S2", "S2", "S3", "S3", "S3", "S3")
)
hg  <- bipartite_groups(df, player = "player", group = "session")
net <- clique_expansion(hg)
extract_edges(net, threshold = 1)
#>   from to weight
#> 1    A  B      2
```
