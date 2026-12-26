# Model a binary outcome from sequential patterns

`pattern_outcome()` selects the `n` sequential patterns most associated
with a two-valued outcome and fits one logistic regression of the
outcome on their presence or counts. Each row of the returned table
holds one selected pattern with its log odds ratio, odds ratio, and Wald
interval. The function accepts any sequence data that
[`extract_sequences()`](https://pak.dynasite.org/Nestimate/reference/extract_sequences.md)
reads, takes the outcome from a stored column, a vector, or each
sequence's last observed state, and can adjust for covariates or add a
random intercept per actor.

Each estimate is the association of one pattern with the outcome,
adjusted for the other selected patterns and any covariates. Because
selection uses the same data as the fit, the reported p-values do not
account for selection and overstate the evidence; treat them as a
ranking, or confirm the patterns on new data. A pattern and a longer
pattern containing it often co-occur, and each coefficient is then
adjusted for the other.
[`sequence_patterns()`](https://pak.dynasite.org/Nestimate/reference/sequence_patterns.md)
shows how often each pattern occurs overall and by group.

## Usage

``` r
pattern_outcome(
  x,
  outcome = "last_obs",
  type = c("ngram", "gapped", "repeated"),
  len = 1:2,
  gap = 1,
  min_freq = 5,
  min_support = 0.01,
  start = NULL,
  end = NULL,
  contain = NULL,
  n = 10,
  priority = "chisq",
  desc = TRUE,
  occurrences = FALSE,
  adjust = NULL,
  adjust_length = FALSE,
  group = NULL,
  reference = NULL,
  ci_level = 0.95,
  cols = NULL,
  actor = NULL,
  action = NULL,
  time = NULL,
  ...
)
```

## Arguments

- x:

  Sequence data in any form accepted by
  [`extract_sequences()`](https://pak.dynasite.org/Nestimate/reference/extract_sequences.md):
  prepared data, a long event log, a wide data frame, a network or group
  of networks from
  [`build_network()`](https://pak.dynasite.org/Nestimate/reference/build_network.md),
  or a `tna` model.

- outcome:

  The outcome with exactly two distinct values, given as a column name
  stored with the sequences or as a vector with one value per sequence.
  Use a vector when the input stores no covariates, such as a `tna`
  model. The default `"last_obs"` uses each sequence's last observed
  state as the outcome and removes the states that end some sequence
  from all sequences, as in `codyna`; it fits data whose final state
  codes the outcome, such as `"pass"` or `"fail"`.

- type:

  The pattern family to extract, passed to
  [`sequence_patterns()`](https://pak.dynasite.org/Nestimate/reference/sequence_patterns.md);
  defaults to `"ngram"`, with `"gapped"` and `"repeated"` also
  supported.

- len:

  Pattern lengths, in states, for `"ngram"` and `"repeated"` patterns,
  passed to
  [`sequence_patterns()`](https://pak.dynasite.org/Nestimate/reference/sequence_patterns.md);
  defaults to `1:2`.

- gap:

  Gap sizes, in positions, for `"gapped"` patterns, passed to
  [`sequence_patterns()`](https://pak.dynasite.org/Nestimate/reference/sequence_patterns.md);
  defaults to `1`.

- min_freq:

  Minimum total occurrence count across sequences, passed to
  [`sequence_patterns()`](https://pak.dynasite.org/Nestimate/reference/sequence_patterns.md);
  defaults to `5`.

- min_support:

  Minimum share of sequences containing a pattern, passed to
  [`sequence_patterns()`](https://pak.dynasite.org/Nestimate/reference/sequence_patterns.md);
  defaults to `0.01`.

- start:

  States of which a pattern must begin with one, passed to
  [`sequence_patterns()`](https://pak.dynasite.org/Nestimate/reference/sequence_patterns.md);
  defaults to `NULL`.

- end:

  States of which a pattern must end with one, passed to
  [`sequence_patterns()`](https://pak.dynasite.org/Nestimate/reference/sequence_patterns.md);
  defaults to `NULL`.

- contain:

  States of which a pattern must include at least one, passed to
  [`sequence_patterns()`](https://pak.dynasite.org/Nestimate/reference/sequence_patterns.md);
  defaults to `NULL`.

- n:

  Number of patterns entered into the model, as a single positive whole
  number; defaults to `10`. Changing `n` changes how many pattern terms
  appear in the regression.

- priority:

  Columns used to rank candidate patterns for selection, applied in
  order; defaults to `"chisq"`. Accepted values are `"chisq"`,
  `"p_value"`, `"support"`, `"n_sequences"`, `"occurrences"`,
  `"proportion"`, `"lift"`, and `"length"`. `"chisq"` and `"p_value"`
  refer to the selection statistic of step 2 and its
  one-degree-of-freedom p-value, not the Wald `p_value` column of the
  returned table; the other names match
  [`sequence_patterns()`](https://pak.dynasite.org/Nestimate/reference/sequence_patterns.md).

- desc:

  Logical vector indicating whether each `priority` column ranks in
  descending order, recycled to the length of `priority`; defaults to
  `TRUE`. Set `desc = FALSE` with `priority = "p_value"` to select the
  smallest p-values.

- occurrences:

  Logical flag controlling whether each pattern enters the model as its
  occurrence count instead of a `0`/`1` presence indicator; defaults to
  `FALSE`.

- adjust:

  Character vector of covariate column names, stored with the sequences,
  added to the model; defaults to `NULL`. Supplying names adjusts every
  selected pattern for those covariates.

- adjust_length:

  Logical flag controlling whether the number of observed states per
  sequence is added as a covariate; defaults to `FALSE`, matching
  `codyna`.

- group:

  Single column name, stored with the sequences, identifying the actor
  or cluster for a random intercept in the model; defaults to `NULL`.
  Supplying `group` requires the `lme4` package.

- reference:

  Reference value of `outcome`, so odds ratios compare the other value
  against it; defaults to `NULL`, which uses the first value in sorted
  order.

- ci_level:

  Confidence level for the Wald intervals, as a single number strictly
  between `0` and `1`; defaults to `0.95`.

- cols:

  State columns of a wide data frame, as in
  [`extract_sequences()`](https://pak.dynasite.org/Nestimate/reference/extract_sequences.md);
  defaults to `NULL`.

- actor:

  Actor column name of a long event log; defaults to `NULL`.

- action:

  Action column name of a long event log; setting it marks `x` as a long
  event log, and it defaults to `NULL`.

- time:

  Timestamp column name of a long event log; defaults to `NULL`.

- ...:

  Further arguments passed to
  [`prepare()`](https://pak.dynasite.org/Nestimate/reference/prepare.md)
  when `x` is a long event log, such as `time_threshold` or `order`.

## Value

A data frame with one row per selected pattern, ordered by pattern name,
containing these columns:

- `pattern`: Pattern label.

- `length`: Pattern length.

- `occurrences`: Total occurrence count across sequences.

- `n_sequences`: Number of sequences containing the pattern.

- `support`: Overall share of sequences containing the pattern.

- `lift`: Lift statistic from
  [`sequence_patterns()`](https://pak.dynasite.org/Nestimate/reference/sequence_patterns.md).

- `support_<value>`: Share of sequences with each outcome value that
  contain the pattern.

- `chisq`: Selection chi-square statistic from step 2.

- `estimate`: Log odds ratio from the fitted model, adjusted for the
  other terms.

- `std_error`: Standard error of `estimate` from the model summary.

- `ci_lower`: Lower Wald confidence bound for `estimate` at `ci_level`.

- `ci_upper`: Upper Wald confidence bound for `estimate` at `ci_level`.

- `p_value`: Two-sided Wald z p-value computed from
  `estimate / std_error`.

- `odds_ratio`: Exponentiation of `estimate` (`exp(estimate)`).

- `or_lower`: Exponentiation of `ci_lower` (`exp(ci_lower)`).

- `or_upper`: Exponentiation of `ci_upper` (`exp(ci_upper)`).

## Details

`pattern_outcome()` reproduces `codyna::analyze_outcome()` using the
same pattern discovery, filters, ranking, and model so the coefficients
agree. Sequences with a missing value in the outcome, any `adjust`
covariate, or `group` are dropped before discovery and modeling, and a
warning is issued.

1.  Candidate patterns are extracted as in
    [`sequence_patterns()`](https://pak.dynasite.org/Nestimate/reference/sequence_patterns.md)
    and filtered by `min_freq`, `min_support`, `start`, `end`, and
    `contain`. Patterns absent from every sequence of at least one
    outcome value are dropped, and at least one must remain.

2.  Each remaining pattern receives a chi-square statistic comparing its
    containing-sequence counts across outcome values against an equal
    split across those values. This follows `codyna` and does not weight
    by outcome group size; its upper-tail p-value uses one degree of
    freedom.

3.  Candidates are first ordered by descending `occurrences` and
    original appearance to preserve `codyna` tie order, then sorted by
    `priority` and `desc`. The top `n` patterns are reordered by pattern
    name and entered into one binomial model of the outcome on `adjust`,
    optional observed sequence length, the `n` pattern terms, and, when
    `group` is given, `(1 | group)`.

Without `group`, the model is fitted with
`stats::glm(..., family = stats::binomial())`. With `group`, it is
fitted with `lme4::glmer(..., family = stats::binomial())`. Patterns
collinear with other terms receive `NA` estimates and trigger a warning;
model-fitting warnings such as separation are passed through unchanged.

## References

Saqr, M., Tikka, S., & López-Pernas, S. (2026). codyna: Complex Dynamic
Systems. R package version 1.0.0.

## See also

`sequence_patterns`

## Examples

``` r
pattern_outcome(group_regulation_long, outcome = "Achiever",
                actor = "Actor", action = "Action", time = "Time")
#>                pattern length occurrences n_sequences support       lift
#> 1                adapt      1         554         475  0.2375 1.00000000
#> 2      adapt->cohesion      2         139         137  0.0685 0.50203839
#> 3     adapt->consensus      2         243         222  0.1110 0.51218457
#> 4   cohesion->cohesion      2          46          42  0.0210 0.06362668
#> 5   consensus->discuss      2        1190         828  0.4140 0.57539458
#> 6  coregulate->discuss      2         539         452  0.2260 0.47258065
#> 7       discuss->adapt      2         282         258  0.1290 0.68884958
#> 8   discuss->consensus      2        1269         880  0.4400 0.61153048
#> 9     emotion->discuss      2         289         267  0.1335 0.22848693
#> 10    synthesis->adapt      2         153         146  0.0730 1.01946408
#>    support_High support_Low     chisq    estimate std_error   ci_lower
#> 1         0.145       0.330  72.05263 -0.35794847 0.2848304 -0.9162057
#> 2         0.037       0.100  28.97080  0.14226023 0.2879495 -0.4221105
#> 3         0.068       0.154  33.31532 -0.06048539 0.2541657 -0.5586410
#> 4         0.037       0.005  24.38095 -1.95703140 0.5129015 -2.9622999
#> 5         0.513       0.315  47.34783 -0.84235929 0.1129553 -1.0637476
#> 6         0.179       0.273  19.54867  0.56362598 0.1273555  0.3140139
#> 7         0.047       0.211 104.24806  2.24802414 0.2818028  1.6957007
#> 8         0.545       0.335  50.11364 -0.66382982 0.1135967 -0.8864753
#> 9         0.171       0.096  21.06742 -0.62744477 0.1563031 -0.9337931
#> 10        0.039       0.107  31.67123  1.57967906 0.2981577  0.9953006
#>      ci_upper      p_value odds_ratio   or_lower   or_upper
#> 1   0.2003088 2.088596e-01  0.6991091 0.40003400  1.2217800
#> 2   0.7066309 6.212739e-01  1.1528766 0.65566161  2.0271501
#> 3   0.4376702 8.118996e-01  0.9413075 0.57198585  1.5490940
#> 4  -0.9517629 1.358477e-04  0.1412772 0.05169988  0.3860598
#> 5  -0.6209710 8.820688e-14  0.4306932 0.34515988  0.5374223
#> 6   0.8132381 9.616864e-06  1.7570319 1.36890874  2.2551987
#> 7   2.8003476 1.495760e-15  9.4690079 5.45046393 16.4503631
#> 8  -0.4411844 5.104103e-09  0.5148757 0.41210576  0.6432741
#> 9  -0.3210964 5.962671e-05  0.5339544 0.39305994  0.7253533
#> 10  2.1640575 1.169935e-07  4.8533979 2.70553754  8.7063924
```
