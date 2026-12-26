# Predict missing or future links in a network

`predict_links()` scores every pair of nodes by how strongly the network
structure suggests a link between them. It computes one or more
similarity indices from Liben-Nowell and Kleinberg (2007): common
neighbours, resource allocation, Adamic-Adar, Jaccard, preferential
attachment, and Katz. The function returns one row per node pair and
index, ranked within each index, together with a consensus ranking
across indices. It accepts a network from
[`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
a cograph network, a `tna` model, or a square weight matrix, whether
weighted or binary, directed or undirected.

A high score means the pair resembles linked pairs in the observed
structure through shared neighbours, busy endpoints, or many connecting
paths. It does not mean that the link exists in the population or will
form. The indices are heuristics and often disagree, so the consensus
ranking highlights pairs where multiple indices agree. Use
[`evaluate_links()`](https://pak.dynasite.org/Nestimate/reference/evaluate_links.md)
to score predictions against held-out edges, and
[`pathways()`](https://pak.dynasite.org/Nestimate/reference/pathways.md)
to format top predictions as pathway strings.

## Usage

``` r
predict_links(
  x,
  methods = c("common_neighbors", "resource_allocation", "adamic_adar", "jaccard",
    "preferential_attachment", "katz"),
  weighted = TRUE,
  top_n = NULL,
  exclude_existing = TRUE,
  include_self = FALSE,
  katz_damping = NULL
)

# S3 method for class 'net_link_prediction'
print(x, ...)

# S3 method for class 'net_link_prediction'
summary(object, ...)
```

## Arguments

- x:

  The input network, supplied as a network from
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
  a cograph network, a `tna` model, or a numeric square weight matrix. A
  network keeps its own direction, while a matrix or `tna` model is
  treated as directed unless it is symmetric. A grouped network or a
  [`build_mcml()`](https://pak.dynasite.org/Nestimate/reference/build_mcml.md)
  result is not accepted. Predict each of its networks separately. For
  [`print()`](https://rdrr.io/r/base/print.html), pass a result returned
  by `predict_links()`.

- methods:

  The similarity indices to calculate, chosen from `"common_neighbors"`,
  `"resource_allocation"`, `"adamic_adar"`, `"jaccard"`,
  `"preferential_attachment"`, and `"katz"`. By default, all six indices
  are computed. Changing `methods` alters which scores appear in the
  output and disables the consensus table when only one index is
  requested.

- weighted:

  Controls whether `common_neighbors`, `resource_allocation`,
  `adamic_adar`, and `jaccard` use edge weights (`TRUE`, the default) or
  the binary adjacency matrix (`FALSE`). Preferential attachment, Katz,
  and the denominator degrees in resource allocation and Adamic-Adar
  always use the binary adjacency matrix. Setting `weighted = FALSE`
  ignores edge magnitude during scoring.

- top_n:

  The maximum number of highest-scoring predictions kept per index. The
  default is `NULL`, which keeps every pair. Ranks are computed before
  truncation, so remaining rows keep their original ranks.

- exclude_existing:

  Controls whether node pairs that already have an edge are omitted from
  the predictions. The default is `TRUE`. Setting it to `FALSE` retains
  existing pairs and marks them in the output.

- include_self:

  Controls whether self-pairs (a node paired with itself) are listed for
  a directed network; undirected networks never list self-pairs. The
  default is `FALSE`. All indices assign a score of `0` to self-pairs,
  and this setting also determines whether self-loops are subtracted
  when counting existing edges.

- katz_damping:

  The attenuation factor `beta` for the Katz index. The default is
  `NULL`, which uses `0.9 / rho(A)` based on the spectral radius
  `rho(A)` of the adjacency matrix, or `0.1` when `rho(A)` is `0`.
  Values at or above `1 / rho(A)` diverge and are replaced by
  `0.9 / rho(A)` with a warning; if matrix inversion fails, the function
  falls back to the first six terms of the series with a warning.

- ...:

  Arguments passed to [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html), which are not
  used.

- object:

  For [`summary()`](https://rdrr.io/r/base/summary.html), a result
  returned by `predict_links()`.

## Value

A link prediction result object. Calling
[`print()`](https://rdrr.io/r/base/print.html) displays the top ten
predicted links (by consensus rank when multiple indices are used, or by
score for a single index) and returns the input invisibly. Calling
[`summary()`](https://rdrr.io/r/base/summary.html) returns a data frame
with one row per index containing `method`, `n_predictions`,
`score_mean`, `score_sd`, `score_max`, and `score_min`; when no
predictions remain, `n_predictions` is `0` and the score summaries are
`NA`. Use
[`evaluate_links()`](https://pak.dynasite.org/Nestimate/reference/evaluate_links.md)
to assess accuracy against known edges and
[`pathways()`](https://pak.dynasite.org/Nestimate/reference/pathways.md)
to format pathway strings.

- `predictions`: A data frame with one row per node pair and index,
  containing `from`, `to`, `method`, `score`, `existing` (whether the
  pair already has an edge), and `rank` (ties share the lowest rank),
  ordered by descending `score` within each index and then by node name;
  undirected pairs appear once.

- `consensus`: A data frame with one row per node pair containing
  `from`, `to`, `avg_rank`, `n_methods`, and `consensus_rank` (ties
  share rank), ordered by `avg_rank`. The column `avg_rank` is the mean
  rank of the pair over the indices that list it, and `n_methods` is the
  number of these indices. The field is `NULL` when only one index is
  computed or when no pair is left to predict.

- `scores`: A named list of score matrices, one per index.

- `adjacency`: The binary `0/1` adjacency matrix of the input network.

- `weights`: The numeric weight matrix of the input network.

- `methods`: The character vector of computed indices.

- `nodes`: The node names.

- `directed`: Logical flag indicating whether the network was treated as
  directed.

- `weighted`: Logical flag indicating whether edge weights were used.

- `n_nodes`: The number of nodes.

- `n_existing`: The count of existing edges from non-zero adjacency
  entries, with each undirected edge counted once and self-loops
  excluded unless `include_self = TRUE`.

## Details

All indices are calculated at once using matrix operations on the full
network.

Consider a small undirected example with edges `A-C` (weight `3`), `B-C`
(weight `2`), `A-D` (weight `0.5`), and `B-D` (weight `0.5`). Both `A-B`
and `C-D` share two neighbours, so `weighted = FALSE` gives both a
common-neighbours score of `2` and a tied rank of `1`. With
`weighted = TRUE`, `A-B` scores `3 * 2 + 0.5 * 0.5 = 6.25` and `C-D`
scores `3 * 0.5 + 2 * 0.5 = 2.5`, placing `A-B` first. Dividing each
term by the shared neighbour's degree (`2`) for resource allocation
yields `3.125` and `1.25`.

### Local neighbourhood indices

- `common_neighbors`: With `weighted = FALSE`, counts shared neighbours.
  With `weighted = TRUE`, sums `w_{iz} * w_{jz}` over shared neighbours
  `z`, so strong shared connections outrank weak ones. For directed
  networks, it adds shared out-neighbours and shared in-neighbours via
  `M %*% t(M) + t(M) %*% M`, where `M` is the weight matrix or, with
  `weighted = FALSE`, the binary adjacency matrix.

- `resource_allocation`: Following Zhou et al. (2009), divides each
  shared neighbour `z` by its binary degree (`degree(z)`, or in-degree
  plus out-degree for directed networks). It computes
  `sum_z (w_{iz} * w_{zj}) / degree(z)` when weighted and
  `sum_z (1 / degree(z))` when unweighted, penalising high-degree hubs
  and rewarding rare shared connections.

- `adamic_adar`: Following Adamic and Adar (2003), divides by
  `log(degree(z))` instead of `degree(z)` for a milder hub penalty. A
  neighbour with degree `1` contributes `0`.

- `jaccard`: Divides shared neighbours by the combined neighbourhood of
  both nodes. With `weighted = TRUE`, it uses the Ruzicka weighted index
  `sum_z min(|w_{iz}|, |w_{jz}|) / sum_z max(|w_{iz}|, |w_{jz}|)`, which
  lies between `0` and `1` and matches the binary index on `0/1`
  weights; directed networks combine out- and in-neighbourhoods using
  the larger directional weight per neighbour.

### Global and degree indices

- `preferential_attachment`: Multiplies the source node's out-degree by
  the target node's in-degree (Barabasi and Albert, 1999), the "rich get
  richer" effect.

- `katz`: Needs a weight matrix without missing values. Sums all paths
  between two nodes with exponential damping by path length (Katz,
  1953), evaluated via `(I - beta * A)^{-1} - I`. If inversion fails,
  the series is truncated to six terms.

## References

Liben-Nowell, D. & Kleinberg, J. (2007). The link-prediction problem for
social networks. *JASIST*, 58(7), 1019-1031.

Zhou, T., Lu, L. & Zhang, Y.-C. (2009). Network topology and link
prediction. *European Physical Journal B*, 71, 623-630.

Adamic, L. A. & Adar, E. (2003). Friends and neighbors on the Web.
*Social Networks*, 25(3), 211-230.

Katz, L. (1953). A new status index derived from sociometric analysis.
*Psychometrika*, 18(1), 39-43.

Jaccard, P. (1901). Etude comparative de la distribution florale dans
une portion des Alpes et des Jura. *Bulletin de la Societe Vaudoise des
Sciences Naturelles*, 37, 547-579.

Ioffe, S. (2010). Improved consistent sampling, weighted minhash and L1
sketching. *IEEE International Conference on Data Mining*, 246-255.

Barabasi, A.-L. & Albert, R. (1999). Emergence of scaling in random
networks. *Science*, 286(5439), 509-512.

## See also

`evaluate_links` for prediction evaluation, `build_network` for network
estimation.

## Examples

``` r
seqs <- data.frame(
  V1 = c("A", "B", "C", "D", "A", "C", "E", "B"),
  V2 = c("B", "C", "D", "E", "C", "E", "A", "D"),
  V3 = c("C", "D", "E", "A", "D", "A", "B", "E")
)
net <- build_network(seqs, method = "relative")
pred <- predict_links(net)
print(pred)
#> Link Prediction  [directed | weighted | 5 nodes | 8 existing edges]
#>   Methods: common_neighbors, resource_allocation, adamic_adar, jaccard, preferential_attachment, katz
#> 
#>   Top predicted links (consensus across 6 methods):
#>     1. A -> D  (avg rank: 3.2, agreed: 6/6)
#>     2. B -> E  (avg rank: 3.5, agreed: 6/6)
#>     3. C -> B  (avg rank: 4.0, agreed: 6/6)
#>     4. D -> C  (avg rank: 4.3, agreed: 6/6)
#>     5. A -> E  (avg rank: 4.7, agreed: 6/6)
#>     6. B -> A  (avg rank: 4.8, agreed: 6/6)
#>     6. C -> A  (avg rank: 4.8, agreed: 6/6)
#>     6. E -> C  (avg rank: 4.8, agreed: 6/6)
#>     9. D -> A  (avg rank: 5.7, agreed: 6/6)
#>     10. E -> D  (avg rank: 5.8, agreed: 6/6)
#>     ... and 2 more predictions
summary(pred)
#>                    method n_predictions score_mean   score_sd score_max
#> 1        common_neighbors            12 0.11284722 0.18530385 0.4722222
#> 2     resource_allocation            12 0.03477045 0.06055055 0.1574074
#> 3             adamic_adar            12 0.09626854 0.16577482 0.4298352
#> 4                 jaccard            12 0.31542021 0.22234475 0.6896552
#> 5 preferential_attachment            12 2.25000000 1.13818037 4.0000000
#> 6                    katz            12 1.71583160 0.85510259 3.3856655
#>    score_min
#> 1 0.00000000
#> 2 0.00000000
#> 3 0.00000000
#> 4 0.06122449
#> 5 1.00000000
#> 6 0.64215374
```
