# Extract pathways from a higher-order network

`pathways()` formats results from higher-order networks, association
rules, and link predictions as pathway strings in arrow notation. A
string such as `"A B -> C"` means that the states before the arrow lead
together to the state after it. Researchers can pass these strings to
[`cograph::plot_simplicial()`](https://sonsoles.me/cograph/reference/plot_simplicial.html)
to draw one simplex per pathway.

Which pathways appear depends on the object passed in `x`. A
higher-order network from
[`build_hon()`](https://pak.dynasite.org/Nestimate/reference/build_hon.md)
returns edges whose source order is greater than 1, ordered from largest
to smallest count. A hypergeometric path analysis from
[`build_hypa()`](https://pak.dynasite.org/Nestimate/reference/build_hypa.md)
returns anomalous paths, placing over-represented paths first and
under-represented paths next. A multi-order generative model from
[`build_mogen()`](https://pak.dynasite.org/Nestimate/reference/build_mogen.md)
returns every transition at the optimal order, or at the order you give,
sorted by count.

A network built from sequences is first converted to a higher-order
network or a hypergeometric path analysis before extracting pathways.
Association rules become `"A B -> C"` strings after deduplicating item
sets and ranking by lift and confidence. Link predictions return
predicted links sorted by score, optionally adding common neighbours as
supporting evidence.

State labels are joined by spaces, so labels that contain spaces make
the output ambiguous. Rename any states with spaces before building the
model. The returned strings keep only the pathways that pass the
filters; counts, probabilities, scores, and tests remain in the source
object.

## Usage

``` r
pathways(x, ...)

# S3 method for class 'net_hon'
pathways(x, min_count = 1L, min_prob = 0, top = NULL, order = NULL, ...)

# S3 method for class 'net_hypa'
pathways(x, type = "all", ...)

# S3 method for class 'netobject'
pathways(x, ho_method = c("hon", "hypa"), ...)

# S3 method for class 'net_association_rules'
pathways(x, top = NULL, min_lift = NULL, min_confidence = NULL, ...)

# S3 method for class 'net_link_prediction'
pathways(x, method = NULL, top = 10L, evidence = TRUE, max_evidence = 3L, ...)

# S3 method for class 'net_mogen'
pathways(x, order = NULL, min_count = 1L, min_prob = 0, top = NULL, ...)
```

## Arguments

- x:

  The model or prediction object from which to extract pathways. It
  accepts output from
  [`build_hon()`](https://pak.dynasite.org/Nestimate/reference/build_hon.md),
  [`build_hypa()`](https://pak.dynasite.org/Nestimate/reference/build_hypa.md),
  [`build_mogen()`](https://pak.dynasite.org/Nestimate/reference/build_mogen.md),
  [`association_rules()`](https://pak.dynasite.org/Nestimate/reference/association_rules.md),
  [`predict_links()`](https://pak.dynasite.org/Nestimate/reference/predict_links.md),
  or a sequence-based network object. A network built from an
  association method or one-hot encoding is not accepted, and a network
  without stored sequences cannot be processed.

- ...:

  Extra arguments forwarded by the sequence-based network method to the
  extraction from the model it builds. Use `min_count`, `min_prob`,
  `top`, and `order` for a higher-order network, or `type` for a
  hypergeometric path analysis. Other methods ignore extra arguments.

- min_count:

  Sets the minimum transition count kept for a higher-order network or a
  multi-order generative model. The default is `1L`, which keeps all
  counts. Raising this value removes rarer transitions.

- min_prob:

  Sets the minimum transition probability kept for a higher-order
  network or a multi-order generative model. The default is `0`, which
  keeps all probabilities. Raising this value removes lower-probability
  transitions.

- top:

  Sets the maximum number of pathways kept after ranking and filtering.
  The default is `NULL` (all remaining pathways), except for link
  predictions where the default is `10L`. It is not used for a
  hypergeometric path analysis.

- order:

  Selects the source order to keep for a higher-order network or the
  Markov order to extract for a multi-order generative model. For a
  higher-order network, the default is `NULL` (all orders greater than
  1), and order `1` returns no pathways. For a multi-order generative
  model, the default is `NULL` (the model's optimal order), and any
  order less than 1 returns `character(0)`.

- type:

  Chooses which anomalies to return for a hypergeometric path analysis.
  The default is `"all"`, which combines over-represented and
  under-represented paths. `"over"` keeps only over-represented paths,
  and `"under"` keeps only under-represented paths.

- ho_method:

  Chooses which higher-order model to build from a sequence-based
  network object's stored sequences. The default is `"hon"`
  ([`build_hon()`](https://pak.dynasite.org/Nestimate/reference/build_hon.md)),
  and `"hypa"`
  ([`build_hypa()`](https://pak.dynasite.org/Nestimate/reference/build_hypa.md))
  is the alternative, each using its own defaults. The network object
  must contain the sequences used to build it.

- min_lift:

  Sets an additional lower bound on rule lift for association rules,
  applied after mining. The default is `NULL`, which applies no extra
  lift filter. Raising it drops weaker-lift rules before ranking and
  deduplication.

- min_confidence:

  Sets an additional lower bound on rule confidence for association
  rules, applied after mining. The default is `NULL`, which applies no
  extra confidence filter. Raising it drops lower-confidence rules
  before ranking and deduplication.

- method:

  Selects which link-prediction method's scores are extracted. The
  default is `NULL`, which uses the first method stored in the object.
  Requesting a method not present in the object returns `character(0)`.

- evidence:

  Controls whether link predictions include common neighbours between
  the source and target nodes. The default is `TRUE`, producing strings
  such as `"A cn1 cn2 -> B"` when an adjacency matrix is stored. Setting
  it to `FALSE`, or lacking a stored adjacency matrix, returns
  `"A -> B"`.

- max_evidence:

  Sets the maximum number of common neighbours attached to each link
  prediction when `evidence = TRUE`. The default is `3L`. When more
  common neighbours exist, the function keeps those with the largest
  summed edge weight from source to neighbour and neighbour to target.

## Value

A character vector of pathway strings in arrow notation, such as
`"A B -> C"`, ordered as described above for
[`cograph::plot_simplicial()`](https://sonsoles.me/cograph/reference/plot_simplicial.html).
Every method returns a character vector, and `character(0)` when no
pathways pass the filters.

## Details

### Higher-order networks and generative models

For a higher-order network, the function keeps histories whose order is
greater than 1. A longer history stays in the model when its next-state
distribution differs from a shorter history. Shorter histories also
remain when a longer kept history starts with them, even if their own
distribution matches first order.

For a multi-order generative model, transitions come from
[`mogen_transitions()`](https://pak.dynasite.org/Nestimate/reference/mogen_transitions.md)
at the chosen or optimal order. When the optimal order is `0`, there are
no transitions and the result is `character(0)` unless `order` is set to
at least `1`. Counts and probabilities for each order remain in
[`mogen_transitions()`](https://pak.dynasite.org/Nestimate/reference/mogen_transitions.md).

### Hypergeometric anomalies

For a hypergeometric path analysis, paths are evaluated against a
hypergeometric null model. Over-represented paths appear first, by
decreasing ratio of observed to expected count, and under-represented
paths follow, by increasing ratio. When the analysis covers several
orders, this ranking holds within each order. Under-represented paths
can include possible paths with `observed = 0`, which
[`build_simplicial()`](https://pak.dynasite.org/Nestimate/reference/build_simplicial.md)
omits from a pathway complex.

### Association rules

Association rules represent `{A, B} => {C}` as `"A B -> C"`, placing
antecedent items before the arrow and consequent items after it. Rules
are first filtered by `min_lift` and `min_confidence`, then sorted by
decreasing lift and confidence. Because antecedent and consequent items
together define the same unordered simplex, the function keeps only the
highest-lift rule for each unique item set before applying `top`.

### Link prediction evidence

When `evidence = TRUE` and an adjacency matrix is present, a common
neighbour is a node with an edge from the source and an edge to the
target, excluding the source and target themselves. If more than
`max_evidence` common neighbours qualify, the function ranks them by
summed edge weight from source to neighbour and neighbour to target,
breaking ties by node index. If no weight matrix is stored, the function
falls back to the adjacency matrix for that ranking.

## Methods (by class)

- `pathways(net_hon)`: Higher-order edges of a HON.

- `pathways(net_hypa)`: Anomalous paths of a HYPA.

- `pathways(netobject)`: Higher-order pathways of a network's sequences.

- `pathways(net_association_rules)`: Association rules as pathways.

- `pathways(net_link_prediction)`: Predicted links as pathways.

- `pathways(net_mogen)`: Transitions of a MOGen at one order.

## Examples

``` r
# \donttest{
seqs <- list(c("A","B","C","D"), c("A","B","C","A"))
hon <- build_hon(seqs, max_order = 3)
pw <- pathways(hon)
# }

trans <- list(c("A","B","C"), c("A","B"), c("B","C","D"), c("A","C","D"))
rules <- association_rules(trans, min_support = 0.3, min_confidence = 0.3,
                           min_lift = 0)
pathways(rules)
#> [1] "D -> C" "A -> B" "A -> C" "B -> C"

seqs <- data.frame(
  V1 = sample(LETTERS[1:5], 50, TRUE),
  V2 = sample(LETTERS[1:5], 50, TRUE),
  V3 = sample(LETTERS[1:5], 50, TRUE)
)
net <- build_network(seqs, method = "relative")
pred <- predict_links(net, methods = "common_neighbors")
pathways(pred)
#> [1] "C A B D -> E"
```
