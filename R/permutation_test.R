# ---- Permutation Test for Network Comparison ----

#' Test whether two networks differ by permutation
#'
#' @description
#' `permutation()` tests whether two networks differ more than chance would
#' produce. The sequences (or, for association networks, the rows) behind
#' both networks are pooled, the group labels are shuffled `iter` times, both
#' networks are re-estimated on every shuffle, and each observed difference
#' is compared with the shuffled ones. It tests every edge, the network as a
#' whole and, with `measures`, the nodes' centralities.
#'
#' It compares two `netobject`s from [build_network()] estimated with the
#' same method on the same nodes, for every built-in method and for
#' registered estimators whose result keeps the data (`cleaned_data`, see
#' [register_estimator()]). A `netobject_group` (or an `mcml`, converted with
#' [as_tna()]) is tested pair by pair: every pair of its groups when `y` is
#' `NULL`, or the groups of the same name in a second `netobject_group`. Two
#' `wtna_mixed` results of [wtna()] are tested on their transition and
#' co-occurrence networks, and two [net_edge_betweenness()] results on their
#' edge betweenness.
#'
#' A small p-value says that the observed difference is larger than the
#' shuffles produce; it does not say how large or how probable the
#' difference is, which [bayes_compare()] estimates. With many edges, some
#' fall below `alpha` by chance: set `adjust` to correct for that. The
#' shuffle treats every sequence as exchangeable; when sequences are nested
#' in persons or teams, set `actor`, and see what the nesting changes with
#' [permutation_diagnostics()].
#'
#' @section What is tested:
#' Two kinds of question are answered from the same shuffles.
#' \describe{
#'   \item{Edge tests}{One test per edge: is the difference in this edge's
#'     weight, `x - y`, larger in absolute value than the shuffles produce?
#'     `summary()` reports each with an effect size (the observed difference
#'     divided by the SD of the shuffled differences, 0 when that SD is 0)
#'     and a p-value, `(number of shuffles at least as extreme + 1) /
#'     (iter + 1)`.}
#'   \item{Global test}{One test for the whole network: do the two networks
#'     differ at all? Two statistics: **M**, the sum of the absolute
#'     differences over all cells of the weight matrix (the total amount of
#'     difference; an undirected edge counts twice), and **S**, the largest
#'     absolute difference. Being a single test, it needs no multiplicity
#'     correction. `print()` shows it.}
#' }
#' The letters follow this function's historical convention. In [nct()], M
#' is instead the largest absolute edge difference and S the difference in
#' global strength; the sum of absolute edge differences here measures total
#' edge difference, not a difference in global strength. The smallest
#' attainable p-value is `1 / (iter + 1)`; with the default `iter = 1000` it
#' is 0.000999, meaning that no shuffle came close.
#'
#' @section Nested data and \code{actor}:
#' Shuffling treats every sequence as an exchangeable unit. When several
#' sequences come from the same actor (sessions of one person, students of
#' one team), `actor` names the column identifying that actor, and the
#' shuffle respects it (Good, 2005; Anderson & ter Braak, 2003): an actor
#' whose sequences are all in one group moves to the other group as a whole,
#' and an actor with sequences in both groups has their labels shuffled
#' among their own sequences only. Mixed designs combine the two. The
#' observed differences do not change; only the p-values and effect sizes
#' do. With few actors there are few distinct ways to shuffle them, and a
#' warning of class `nestimate_few_actors` is raised when no p-value could
#' fall below `alpha`.
#'
#' Several columns, outermost first (`actor = c("Group", "Student")`, students
#' within teams), name nested levels; the unit at each level is the
#' combination of its column with the ones before it. A level that adds no
#' units below the one before it (the levels given innermost first) raises
#' an error of class `nestimate_bad_actor`. A column whose ids repeat across
#' the units of the next column (a class code reused in every team) cannot
#' be told apart from a correctly nested one, so the order of the columns is
#' the caller's statement of the design. The labels are then
#' shuffled at the level where they are assigned, within the units above it
#' (Anderson & ter Braak, 2003; Good, 2005): teams whose sequences are all in
#' one group move as wholes among such teams, exactly as with one column; a
#' team with sequences in both groups is opened, and inside it the students
#' all in one group exchange labels with each other (never with students of
#' another team), while a student in both groups is opened in turn, down to
#' the last column, inside which single sequences exchange labels. Set the
#' levels whenever the groups are assigned below the top level (students of
#' one team in different conditions): `actor = "Group"` alone would then
#' shuffle single sequences within each team and treat the sessions of one
#' student as independent. The number of distinct arrangements, the
#' `nestimate_few_actors` check and `min_p` follow the whole scheme. One
#' column, or `NULL`, runs exactly the scheme described above.
#'
#' When to set `actor`: when the groups are made of different actors (high-
#' versus low-achieving students, each student in one group), set it.
#' Shuffling single sequences then treats the sequences of one actor as
#' independent, and the test is too liberal. In one data set of sessions
#' nested in students, two groups of different students with no true
#' difference had 11.7% of edges significant at `alpha = 0.05` when
#' sessions were shuffled (23% of replicates had at least one significant
#' edge after Benjamini-Hochberg correction), against 4.6% (0.5%) when
#' whole students were shuffled. When the groups vary within the same
#' actors (pre- and post-test sessions of the same students), `actor`
#' shuffles the labels within each actor; the plain test gave similar size
#' in that simulation (5.1% against 5.0%). This does not establish validity
#' for other within-actor designs: the permitted shuffles must respect the
#' assignment mechanism or exchangeability under the null. Whether nesting
#' matters is decided by the design effect, not by the ICC alone: in that
#' data set the transitions of one student correlated at about 0.01, yet
#' with about 59 transitions per student (size-weighted mean) the Rao-Scott
#' design effect of the transition table was about 1.5 ([mosaic_test()]).
#' The printed ICC is a different quantity, the correlation between the
#' sequences of one actor (0.05 in that data set, with a printed design
#' effect of 1.24 for the bootstrap), so Kish's approximation with it
#' counts sequences per actor, not transitions.
#'
#' `actor` works for the transition networks built from sequences: `"relative"`, `"frequency"` and `"co_occurrence"`. The other methods keep no row identifiers after estimation, and with them `actor` raises `nestimate_actor_unsupported`; one-hot data, which hold the actor per row, raise `nestimate_actor_misaligned`.
#'
#' @section ICC and design effect:
#' With `actor`, `print()` also reports:
#' \describe{
#'   \item{ICC}{The intraclass correlation, the proportion of the total
#'     variance that lies between actors (Shrout & Fleiss, 1979). An ICC
#'     close to 0 indicates little evidence of a nesting effect. It is the
#'     one-way ANOVA ICC of each sequence's transition shares within each
#'     group, averaged over edges weighted by edge frequency and jackknife
#'     bias-corrected, with a 95% interval from the leave-one-actor-out
#'     jackknife (Efron & Tibshirani, 1993). With several `actor` levels it
#'     is computed at the innermost level (the finest actor, such as the
#'     student within a team), and `print()` says so.}
#'   \item{Design effect}{The ratio of the variance of an estimate under the
#'     clustered design to its variance had the units been sampled
#'     independently (Kish, 1965). Here it is the variance of the shuffled
#'     differences when whole actors are moved, divided by the variance when
#'     single sequences are moved (with several levels: under the whole
#'     nested scheme), both drawn in the same run, reported as
#'     the median over edges and for the global statistic M. For equal
#'     numbers of sequences per actor m, Kish gives the approximation
#'     `1 + (m - 1) * ICC`.}
#' }
#'
#' @section Reading the printed output:
#' \preformatted{
#' Permutation Test: Transition Network (relative probabilities) [directed]
#'   Iterations: 1000  |  Alpha: 0.05  |  Actor: Group (200 actors)
#'   Nodes: 9  |  Edges tested: 78  |  Significant: 42
#'   Global test (networks differ overall?): M = 2.612 (p = 0.000999)  |  ...
#'   Nesting in Group: ICC = -0.002 [95\% CI -0.006, 0.002]  |  between design
#'   Design effect (1 = nesting does not matter): edges 1.03  |  global 1.20
#' }
#' Line 2: the settings, and the actor column with its number of actors.
#' Line 3: the edges present in either network and how many differ at
#' `alpha`. Line 4: the global test. Lines 5 and 6, only with `actor`: the
#' ICC with its interval, whether actors sit in one group (`between`), in
#' both (`within`) or either (`mixed`), and the design effects. With `actor`,
#' when `min_p` is above `alpha` (too few actors for the exact test, or too
#' small an `iter`), a last line says so. With several `actor` levels, line 2
#' names the levels (`Actor: Group > Student (nested)`), and line 5 is
#' replaced by two: the design at every level, with its number of actors
#' (`Design: Group: mixed (200 actors), Student: between (2000 actors)`), and
#' the ICC at the innermost level.
#'
#' @details
#' For transition methods, per-sequence count matrices are computed once and
#' each shuffle only re-sums them, which keeps a large `iter` fast; the
#' networks' `scaling` and `threshold` are applied to every shuffled network
#' as to the observed one. For the other methods the estimator is re-run on
#' every shuffle (`cor` and `pcor` through a lighter direct path).
#' A network built with `method = "latency"` (alone or in a group) raises an
#' error of class `nestimate_latency_resampling`; [bootstrap_network()] is the
#' verb that resamples latency networks.
#' For `glasso`, every shuffled network is estimated as [build_network()]
#' estimated the observed ones, with `x`'s `params` (each sample's own
#' lambda path, `nlambda`, `lambda.min.ratio`, `gamma`,
#' `penalize.diagonal`, `refit`), so the observed difference and its null
#' come from one estimator (van Borkulo et al. 2022). Two glasso networks
#' built with different settings raise an error of class
#' `nestimate_bad_input`.
#' A network that rests on one sequence, or one-hot data with no actor or
#' session, has nothing to shuffle and raises an error of class
#' `nestimate_single_sequence`. A sequence network with no observed
#' transition raises an error of class `nestimate_no_transition`.
#'
#' Wide rows combined with `params = list(concat = k)` are shuffled as the
#' merged sequences the estimator used, keeping their internal joins. A
#' merged sequence must lie within one actor when `actor` is set (class
#' `nestimate_actor_misaligned` otherwise), and paired tests need the same
#' number of merged sequences. Both networks must use the same `weighted`
#' setting (class `nestimate_bad_input` otherwise).
#'
#' A refit that fails or produces non-finite weights makes the permutation
#' statistic undefined for that shuffle. The test then raises an error of
#' class `nestimate_permutation_failed` that reports the number of failed
#' shuffles, and returns no p-values: failed shuffles are neither counted as
#' non-exceedances nor dropped from the null.
#'
#' For [net_edge_betweenness()] input, the source networks are shuffled and
#' edge betweenness is recomputed on each shuffle. Both objects must come
#' from the same source method and use the same `invert` setting.
#'
#' The centrality block follows the layout of
#' `tna::permutation_test(measures = )`: a centrality whose shuffled
#' differences do not vary gets an effect size of `NaN` or `Inf`, as there,
#' rather than the 0 the edge table uses.
#'
#' @param x The first network:
#' * a `netobject` from [build_network()], or a bare `cograph_network`;
#' * a `netobject_group`, an `mcml` or a `wtna_mixed`;
#' * a [net_edge_betweenness()] result;
#' * a `tna` model or `group_tna`, rebuilt as a network from its own sequences (see [as_netobject()]). Raises `nestimate_actor_missing` when `actor` is given and the model keeps no metadata; models built with `tna::prepare_data()` keep it.
#' 
#' For the `print()` methods: a `permutation()` result.
#' @param y The second network, of the same kind as `x`, estimated with the
#'   same method on the same nodes (their order may differ); other methods
#'   or nodes raise an error. Default `NULL`: when `x` is a
#'   `netobject_group` or an `mcml`, every pair of its groups is tested.
#'   When both are `netobject_group`s, the groups present in both under the
#'   same name are tested, and having none in common raises an error.
#' @param iter The number of shuffles, at least 2. Default `1000`. The
#'   smallest attainable p-value is `1 / (iter + 1)`.
#' @param alpha The significance level, strictly between 0 and 1, that marks
#'   an edge or centrality as significant (`sig`, `diff_sig`) and that the
#'   `nestimate_few_actors` warning is checked against. It does not change
#'   the p-values. Default `0.05`.
#' @param paired Whether the two networks hold paired observations (the
#'   i-th sequence or row of `x` with the i-th of `y`, such as the same
#'   people measured twice; for one-hot data, the i-th actor in the order
#'   the actors first appear). Each shuffle then swaps the two members of a
#'   pair at random instead of shuffling all labels, so `x` and `y` need the
#'   same number of sequences (after `concat`) or rows; otherwise an error is
#'   raised. It cannot be combined with `actor`, of which it is the special
#'   case of one actor per pair. Default `FALSE`.
#' @param adjust The multiplicity correction for the p-values, a method of
#'   [stats::p.adjust()]: `"none"` (default), `"holm"`, `"hochberg"`,
#'   `"hommel"`, `"bonferroni"`, `"BH"`, `"BY"` or `"fdr"`. The correction
#'   runs over the tested edges: the cells non-zero in either network (a
#'   self-loop included), each pair counted once in an undirected network,
#'   whose matrix stays symmetric. Cells zero in both networks keep their
#'   raw p-value, 1. The centrality p-values are corrected separately, over
#'   all states and measures. Any other value raises an error of class
#'   `nestimate_bad_input` before anything runs. With `"none"`, about 5% of
#'   the edges come out significant at `alpha = 0.05` when the groups do
#'   not differ, so a report on many edges should use `"BH"`. With 3+
#'   groups, each pair is corrected over its own edges, not across pairs.
#' @param measures Centrality measures to test as well as the edges: any of
#'   `"OutStrength"`, `"InStrength"`, `"ClosenessIn"`, `"ClosenessOut"`,
#'   `"Closeness"`, `"Betweenness"`, `"BetweennessRSP"`, `"Diffusion"` and
#'   `"Clustering"` (`"InCloseness"` and `"OutCloseness"` are accepted for
#'   `"ClosenessIn"` and `"ClosenessOut"`), or `"all"` for the nine. Default
#'   `NULL` (edges only). Every state and measure gets the observed
#'   difference, an effect size and a p-value from the same shuffled
#'   networks as the edge test. The centralities are computed as by
#'   [net_centrality()] with its defaults: self-loops left out, heavier edges
#'   as shorter steps, and `Diffusion` range-normalised to 0--1 in each
#'   network. An unknown name raises an error, and so does any `measures`
#'   with [net_edge_betweenness()] input.
#' @param nlambda Ignored, kept so existing calls run. Default `NULL`. The
#'   shuffled glasso networks use the `nlambda` the networks were built with
#'   (see *Details*); a value other than `NULL` gives a warning of class
#'   `nestimate_ignored_argument`.
#' @param seed An integer that makes the shuffles reproducible. Default
#'   `NULL`. The session's own random stream is left as it was; with grouped
#'   input each pair,
#'   or each shared group, is tested from the same seed.
#' @param actor The column identifying the actor each sequence belongs to:
#'   the person whose sessions they are, or the team of a student. It is
#'   looked up in the network's metadata (such as `"student_id"` when
#'   sessions are nested in students, or `"Group"` for students nested in
#'   teams) and then in its wide sequence data. Whole actors are then
#'   shuffled, and the ICC and design effect are reported; see the sections
#'   *Nested data and actor* and *ICC and design effect*. Several column
#'   names, outermost first, are nested levels (such as
#'   `c("Group", "Student")`): labels are shuffled at the level where they
#'   are assigned, within the units above it. Default `NULL`:
#'   sequences are shuffled one by one. Raises `nestimate_actor_missing` when the column is absent or incomplete, and `nestimate_actor_misaligned` when it does not give one actor per sequence.
#' @param equal_actors Whether the two groups are compared at the same
#'   number of actors. `"none"` (default) uses every actor. `"mean"` and
#'   `"max"` draw the larger group down to the smaller one's actor count:
#'   200 subsets are drawn once (each actor gets a fixed random priority in
#'   each, and a subset takes each group's highest-priority actors), the
#'   difference is computed in every subset, and the tested difference is
#'   their mean (`"mean"`) or the subset difference of largest size, its
#'   sign kept (`"max"`). Every shuffle is summarised over the same 200
#'   subsets, so the test stays exact; `"max"` answers whether some subset
#'   of equal size differs more than chance allows, and its difference is a
#'   bound, not an estimate. Whole actors are shuffled: `actor`, or the
#'   column the network was built with when `actor` is `NULL`; under
#'   `actor_weight` it must be the weighting actor, and every subset is
#'   reweighted (under `"icc"` with `rho` estimated again from the subset).
#'   `summary()` then reports the equal-size difference in `diff`, and the
#'   full networks' weights beside it. The design-effect reference is not
#'   drawn. Each test costs 200 times as many network builds. Only for
#'   networks counted from sequences, with each actor in one group (class
#'   `nestimate_bad_actor` otherwise); not with `paired = TRUE`, `measures`
#'   or edge-betweenness networks (class `nestimate_unsupported_setting`).
#'
#' @return A `net_permutation` object. `print()` shows the settings, the
#'   number of edges tested and significant, the global test and, with
#'   `actor`, the ICC and design effects; `summary()` returns the edge table,
#'   one row per edge present in either network; `cograph::splot()` draws
#'   the difference network. Grouped input gives a `net_permutation_group`, a
#'   named list of `net_permutation` results (one per group pair, named
#'   `"<group i> vs <group j>"`, when `y` is `NULL`; one per shared group
#'   name otherwise), whose `print()` prints each and whose `summary()`
#'   stacks the edge tables with a leading `group` column naming the pair or
#'   group. Two `wtna_mixed` inputs give a `wtna_perm_mixed`, the
#'   `net_permutation` results of the `transition` and `cooccurrence`
#'   networks, whose `print()` prints both and whose `summary()` returns a
#'   list of their two edge tables. The `print()` methods return their input
#'   invisibly. The `net_permutation`'s fields:
#' \describe{
#'   \item{x, y}{The two networks compared.}
#'   \item{diff}{The observed difference matrix, `x - y`.}
#'   \item{diff_sig}{The observed difference where `p < alpha`, else 0.}
#'   \item{p_values}{The p-value matrix (adjusted when `adjust` is not
#'     `"none"`).}
#'   \item{effect_size}{The effect-size matrix: the observed difference
#'     divided by the SD of the shuffled differences.}
#'   \item{summary}{The edge table `summary()` returns: one row per edge
#'     present in either network (an undirected network has one row per
#'     unordered pair), with columns `from`, `to`, `weight_x`, `weight_y`,
#'     `diff`, `effect_size`, `p_value` and `sig`.}
#'   \item{global}{The global test, one row per statistic: `statistic`
#'     (`"M"`, the sum of absolute differences, and `"S"`, the largest
#'     absolute difference), `observed`, and `p_value` from the same
#'     shuffles as the edge test. Absent for edge-betweenness input.}
#'   \item{method}{The network estimation method (`"edge_betweenness"` for
#'     edge-betweenness input).}
#'   \item{source_method}{For edge-betweenness input: the source networks'
#'     method.}
#'   \item{edge_betweenness}{For edge-betweenness input: the `invert`
#'     setting and the source method used.}
#'   \item{iter, alpha, paired, adjust}{The settings used.}
#'   \item{actor}{The `actor` column name (or names, outermost first), or
#'     `NULL`.}
#'   \item{n_actors}{The number of distinct actors (with several levels, at
#'     the innermost level), or `NULL`.}
#'   \item{actor_levels}{Only with several `actor` levels: one row per
#'     level, with `level` (the column), `n_actors` (the units at that
#'     level), `n_pure` and `n_crossed` (the units the shuffle met at that
#'     level, inside crossed units of the level above, that sit in one group
#'     or in both) and `design` (`"between"`, `"within"`, `"mixed"`, or
#'     `"not opened"` when no unit above was crossed).}
#'   \item{null_sd}{The SD of each edge's shuffled differences (the
#'     effect-size denominator), as a matrix.}
#'   \item{null_sd_m}{The SD of the global statistic M over the shuffles.
#'     Absent for edge-betweenness input.}
#'   \item{clustering}{Only with `actor`: a one-row data frame with
#'     `n_sequences`, `n_actors`, `design` (`"between"`, `"within"` or
#'     `"mixed"`; with several levels, one `"<level>: <design> (<n> actors)"`
#'     entry per level), `icc` (at the innermost level) with `icc_ci_lower` and `icc_ci_upper` (how alike
#'     the sequences of one actor are), `deff_edges` (the median design
#'     effect over edges), `deff_global` (the design effect for M) and
#'     `min_p`, the smallest p-value the exact test over the actors'
#'     arrangements can give: one over their number, or `1 / (iter + 1)`
#'     when larger. The reported p-values are Monte Carlo estimates, so with
#'     few arrangements one can fall below it by chance. Last,
#'     `effective_actors`, Kish's effective number of actors weighted by
#'     transitions, \eqn{(\sum_a T_a)^2 / \sum_a T_a^2} with \eqn{T_a} the
#'     transitions of actor \eqn{a} in both networks: the number of equally
#'     sized actors the sample is worth.}
#'   \item{clustering_edges}{Only with `actor`: one row per edge of the edge
#'     table, with `from`, `to`, `icc`, `null_sd_actor`, `null_sd_sequence`
#'     and `deff`.}
#'   \item{equal_actors}{Only with `equal_actors` other than `"none"`: a
#'     list of `contrast` (`"mean"` or `"max"`), `n_actors` (the actors each
#'     group is drawn down to) and `subsets` (the number of subsets, 200).}
#'   \item{centralities}{Only with `measures`: a list of `stats` (one row
#'     per state and measure, with `state`, `centrality`, `diff_true`,
#'     `effect_size` and `p_value`), `diffs_true` (the observed differences,
#'     one row per state and one column per measure) and `diffs_sig` (the
#'     same where `p < alpha`, else 0).}
#' }
#'
#' @examples
#' s1 <- data.frame(V1 = c("A","B","C"), V2 = c("B","C","A"))
#' s2 <- data.frame(V1 = c("A","C","B"), V2 = c("C","B","A"))
#' n1 <- build_network(s1, method = "relative")
#' n2 <- build_network(s2, method = "relative")
#' perm <- permutation(n1, n2, iter = 10)
#' \donttest{
#' set.seed(1)
#' d1 <- data.frame(V1 = sample(LETTERS[1:4], 20, TRUE),
#'                  V2 = sample(LETTERS[1:4], 20, TRUE),
#'                  V3 = sample(LETTERS[1:4], 20, TRUE))
#' d2 <- data.frame(V1 = sample(LETTERS[1:4], 20, TRUE),
#'                  V2 = sample(LETTERS[1:4], 20, TRUE),
#'                  V3 = sample(LETTERS[1:4], 20, TRUE))
#' net1 <- build_network(d1, method = "relative")
#' net2 <- build_network(d2, method = "relative")
#' perm <- permutation(net1, net2, iter = 20, seed = 42)
#' print(perm)
#' summary(perm)
#'
#' # Students are nested in teams, and Achiever is a team-level label:
#' # permute whole teams, not single students
#' net <- build_network(group_regulation_long, method = "relative",
#'                      actor = "Actor", action = "Action", time = "Time",
#'                      group = "Achiever")
#' permutation(net, iter = 20, actor = "Group", seed = 1)
#' }
#'
#' @references
#' Anderson, M. J., & ter Braak, C. J. F. (2003). Permutation tests for
#' multi-factorial analysis of variance. \emph{Journal of Statistical
#' Computation and Simulation}, 73(2), 85-113.
#'
#' Efron, B., & Tibshirani, R. J. (1993). \emph{An Introduction to the
#' Bootstrap}. Chapman & Hall.
#'
#' Good, P. (2005). \emph{Permutation, Parametric, and Bootstrap Tests of
#' Hypotheses} (3rd ed.). Springer.
#'
#' Kish, L. (1965). \emph{Survey Sampling}. Wiley.
#'
#' Shrout, P. E., & Fleiss, J. L. (1979). Intraclass correlations: Uses in
#' assessing rater reliability. \emph{Psychological Bulletin}, 86(2),
#' 420-428.
#'
#' van Borkulo, C. D., van Bork, R., Boschloo, L., Kossakowski, J. J.,
#' Tio, P., Schoevers, R. A., Borsboom, D., & Waldorp, L. J. (2023).
#' Comparing network structures on three aspects: A permutation test.
#' \emph{Psychological Methods}, 28(6), 1273-1285.
#'
#' @seealso [permutation_diagnostics()] to compare the actor-level and
#'   ordinary tests side by side; [bayes_compare()] for the Bayesian
#'   complement, which instead of "is this difference more extreme than
#'   chance?" answers "how probable is a difference, and how large?";
#'   [build_network()], [bootstrap_network()]
#'
#' @importFrom stats p.adjust sd
#' @export
permutation <- function(x, y = NULL,
                             iter = 1000L,
                             alpha = 0.05,
                             paired = FALSE,
                             adjust = "none",
                             measures = NULL,
                             nlambda = NULL,
                             seed = NULL,
                             actor = NULL,
                             equal_actors = c("none", "mean", "max")) {
  equal_actors <- match.arg(equal_actors)
  # a tna model or group_tna is rebuilt as a Nestimate network (R/tna_input.R)
  x <- .tna_input(x, "permutation()", need_data = TRUE, actor = actor)
  if (!is.null(y)) y <- .tna_input(y, "permutation()", need_data = TRUE, actor = actor)
  .stop_latency_resampling(list(x, y), "permutation()")
  # Validate `adjust` before any shuffle runs: p.adjust() would otherwise
  # reject a typo only after the whole permutation run.
  .check_permutation_adjust(adjust)
  if (!is.null(nlambda)) {
    warning(warningCondition(paste0(
      "`nlambda` is ignored: glasso networks are re-estimated on every ",
      "shuffle with the settings they were built with (their `params`)."),
      class = "nestimate_ignored_argument", call = NULL))
    nlambda <- NULL
  }

  # ---- wtna_mixed dispatch: permute both components ----
  if (inherits(x, "wtna_mixed") || inherits(y, "wtna_mixed")) {
    if (!inherits(x, "wtna_mixed") || !inherits(y, "wtna_mixed")) {
      stop(errorCondition("Both x and y must be wtna_mixed objects.",
        class = "nestimate_bad_input", call = NULL))
    }
    result <- list(
      transition = permutation(
        x$transition, y$transition, iter = iter, alpha = alpha,
        paired = paired, adjust = adjust, measures = measures, nlambda = nlambda,
        seed = seed, actor = actor, equal_actors = equal_actors
      ),
      cooccurrence = permutation(
        x$cooccurrence, y$cooccurrence, iter = iter, alpha = alpha,
        paired = paired, adjust = adjust, measures = measures,
        nlambda = nlambda, seed = seed, actor = actor,
        equal_actors = equal_actors
      )
    )
    class(result) <- "wtna_perm_mixed"
    return(result)
  }

  # ---- mcml dispatch: convert to netobject_group via as_tna ----
  if (inherits(x, "mcml")) x <- as_tna(x)
  if (inherits(y, "mcml")) y <- as_tna(y)

  # ---- Single netobject_group: all-pairs permutation tests ----
  if (inherits(x, "netobject_group") && is.null(y)) {
    grp_names <- names(x)
    n_grps <- length(grp_names)
    if (n_grps < 2L) {
      stop(errorCondition(
        "Need at least 2 groups for pairwise permutation tests.",
        class = "nestimate_bad_input", call = NULL))
    }
    pairs <- combn(n_grps, 2L)
    results <- lapply(seq_len(ncol(pairs)), function(k) {
      i <- pairs[1L, k]
      j <- pairs[2L, k]
      permutation(x[[i]], x[[j]], iter = iter, alpha = alpha,
                  paired = paired, adjust = adjust, measures = measures,
                  nlambda = nlambda, seed = seed, actor = actor,
                  equal_actors = equal_actors)
    })
    pair_labels <- vapply(seq_len(ncol(pairs)), function(k) {
      paste(grp_names[pairs[1L, k]], "vs", grp_names[pairs[2L, k]])
    }, character(1))
    names(results) <- pair_labels
    class(results) <- c("net_permutation_group", "list")
    return(results)
  }

  # ---- netobject_group dispatch: permute each matching element ----
  if (inherits(x, "netobject_group") && inherits(y, "netobject_group")) {
    common <- intersect(names(x), names(y))
    if (length(common) == 0L) {
      stop(errorCondition("No matching group names between x and y.",
        class = "nestimate_bad_input", call = NULL))
    }
    .stop_single_unit_group(x[common])
    .stop_single_unit_group(y[common])
    results <- lapply(common, function(nm) {
      permutation(x[[nm]], y[[nm]], iter = iter, alpha = alpha,
                  paired = paired, adjust = adjust, measures = measures,
                  nlambda = nlambda, seed = seed, actor = actor,
                  equal_actors = equal_actors)
    })
    names(results) <- common
    class(results) <- c("net_permutation_group", "list")
    return(results)
  }

  # ---- Coerce cograph_network inputs ----
  if (inherits(x, "cograph_network")) x <- .as_netobject(x)
  if (inherits(y, "cograph_network")) y <- .as_netobject(y)

  # ---- Edge-betweenness dispatch: permute source networks, compare EB ----
  if (inherits(x, "net_edge_betweenness") ||
      inherits(y, "net_edge_betweenness")) {
    .refuse_equal_actors(equal_actors, "an edge-betweenness network")
    return(.permutation_edge_betweenness(
      x = x, y = y, iter = iter, alpha = alpha, paired = paired,
      adjust = adjust, measures = measures, nlambda = nlambda, seed = seed,
      actor = actor
    ))
  }

  # ---- Input validation ----
  .assert(
    "`x` and `y` must be netobjects (from build_network())" =
      inherits(x, "netobject") && inherits(y, "netobject"),
    "`iter` must be a single number >= 2" =
      is.numeric(iter) && length(iter) == 1L && iter >= 2,
    "`alpha` must be a single number in (0, 1)" =
      is.numeric(alpha) && length(alpha) == 1L && alpha > 0 && alpha < 1,
    "`paired` must be TRUE or FALSE" =
      is.logical(paired) && length(paired) == 1L,
    "`adjust` must be a single string" =
      is.character(adjust) && length(adjust) == 1L
  )
  iter <- as.integer(iter)
  .check_permutation_block(actor, paired)

  if (is.null(x$data)) {
    stop(errorCondition(
      "'x' does not contain $data. Rebuild with build_network().",
      class = "nestimate_bad_input", call = NULL))
  }
  if (is.null(y$data)) {
    stop(errorCondition(
      "'y' does not contain $data. Rebuild with build_network().",
      class = "nestimate_bad_input", call = NULL))
  }

  if (x$method != y$method) {
    stop(errorCondition(paste0("Methods must match: x uses '", x$method,
         "', y uses '", y$method, "'."),
      class = "nestimate_bad_input", call = NULL))
  }

  if (!setequal(x$nodes$label, y$nodes$label)) {
    stop(errorCondition("Nodes must be the same in both networks.",
      class = "nestimate_bad_input", call = NULL))
  }
  .check_same_shaping(x, y)

  # Ensure same node order
  nodes <- x$nodes$label
  if (!identical(x$nodes$label, y$nodes$label)) {
    y$weights <- y$weights[nodes, nodes]
  }

  method <- .resolve_method_alias(x$method)
  # a row-wise scaling can make one group's undirected network directed;
  # networks built without the new settings keep x's flag, as before
  directed <- if (.is_shaped(x) || .is_shaped(y)) {
    isTRUE(x$directed) || isTRUE(y$directed)
  } else {
    x$directed
  }
  n_nodes <- length(nodes)

  count_method <- .resampling_method(method, x$params)
  if (!identical(equal_actors, "none")) {
    if (!count_method %in% c("relative", "frequency", "co_occurrence")) {
      .refuse_equal_actors(equal_actors, sprintf("method \"%s\"", method))
    }
    if (isTRUE(paired)) .refuse_equal_actors(equal_actors, "`paired = TRUE`")
    if (!is.null(measures)) {
      .refuse_equal_actors(equal_actors, "`measures` (centrality differences)")
    }
    actor <- .equal_actor_column(x, actor, "permutation()")
  }
  if (paired && !count_method %in% c("relative", "frequency", "co_occurrence")) {
    if (nrow(x$data) != nrow(y$data)) {
      stop(errorCondition(
        "Paired test requires equal number of observations in x and y.",
        class = "nestimate_bad_input", call = NULL))
    }
  }

  if (!is.null(seed)) {
    .assert("`seed` must be NULL or a single number" =
              is.numeric(seed) && length(seed) == 1L)
    .local_seed(seed)
  }

  # ---- Observed difference ----
  obs_diff <- x$weights - y$weights

  # ---- Centrality differences (optional, tna-parity) ----
  if (!is.null(measures)) {
    if (length(measures) == 1L && identical(tolower(measures), "all")) {
      measures <- .centrality_all_measures()
    }
    bad <- setdiff(measures, .centrality_builtin_measures())
    if (length(bad) > 0L) {
      stop(errorCondition(
        paste0(
          "Unknown measures: ",
          paste(bad, collapse = ", "),
          ". Options: ",
          paste(.centrality_builtin_measures(), collapse = ", ")),
        class = "nestimate_bad_input", call = NULL))
    }
    obs_cent_diff <- .perm_cent_diff_mat(x$weights, y$weights, nodes,
                                         directed, measures)
  } else {
    obs_cent_diff <- NULL
  }

  .stop_single_unit(x)
  .stop_single_unit(y)

  # ---- Dispatch permutation ----
  has_data_x <- is.data.frame(x$data) && ncol(x$data) > 0L
  has_data_y <- is.data.frame(y$data) && ncol(y$data) > 0L
  if (count_method %in% c("relative", "frequency", "co_occurrence")) {
    if (!has_data_x || !has_data_y) {
      stop(errorCondition(
        paste0(
          "Permutation test requires the original data stored in the netobject. ",
          "For wtna/cna networks, use wtna() directly instead of ",
          "build_network(method='cna')."),
        class = "nestimate_bad_input", call = NULL))
    }
    x$data <- .resampling_transition_data(x$data, x$metadata, x$params)
    y$data <- .resampling_transition_data(y$data, y$metadata, y$params)
    perm_result <- .permutation_transition(
      x = x, y = y, nodes = nodes, method = count_method,
      iter = iter, paired = paired,
      measures = measures, directed = directed, obs_cent_diff = obs_cent_diff,
      block = actor, alpha = alpha, equal_actors = equal_actors
    )
    # the tested difference is the one at equal actor counts
    if (!is.null(perm_result$equal)) {
      obs_diff <- matrix(perm_result$equal$diff, n_nodes, n_nodes,
                         dimnames = list(nodes, nodes))
    }
  } else {
    .stop_block_unsupported(actor, method)
    .stop_no_transition_refit(x, method, "permutation()")
    .stop_no_transition_refit(y, method, "permutation()")
    perm_result <- .permutation_association(
      x = x, y = y, nodes = nodes, method = method,
      iter = iter, paired = paired, nlambda = nlambda,
      measures = measures, directed = directed, obs_cent_diff = obs_cent_diff
    )
  }

  # ---- P-values ----
  # (sum(|perm_diff| >= |obs_diff|) + 1) / (iter + 1)
  obs_flat <- as.vector(obs_diff)
  p_values_flat <- (perm_result$exceed_counts + 1L) / (iter + 1L)

  p_mat <- matrix(p_values_flat, n_nodes, n_nodes,
                  dimnames = list(nodes, nodes))
  # Multiple comparison correction over the tested edges only
  p_mat <- .adjust_edge_p(p_mat, x$weights, y$weights, directed, adjust)

  # ---- Effect size ----
  # Cohen's d style: observed_diff / sd(perm_diffs)
  perm_sd <- perm_result$perm_sd
  perm_sd[perm_sd == 0] <- NA_real_
  es_flat <- obs_flat / perm_sd
  es_flat[is.na(es_flat)] <- 0
  es_mat <- matrix(es_flat, n_nodes, n_nodes,
                   dimnames = list(nodes, nodes))

  # ---- Significant diff ----
  sig_mask <- (p_mat < alpha) * 1
  diff_sig <- obs_diff * sig_mask

  # ---- Summary ----
  summary_df <- .build_permutation_summary(
    obs_diff = obs_diff,
    p_mat = p_mat,
    es_mat = es_mat,
    x_matrix = x$weights,
    y_matrix = y$weights,
    nodes = nodes,
    directed = directed,
    alpha = alpha
  )

  # ---- Assemble result ----
  result <- list(
    x           = x,
    y           = y,
    diff        = obs_diff,
    diff_sig    = diff_sig,
    p_values    = p_mat,
    effect_size = es_mat,
    summary     = summary_df,
    method      = method,
    iter        = iter,
    alpha       = alpha,
    paired      = paired,
    adjust      = adjust,
    actor       = actor,
    n_actors    = perm_result$n_blocks,
    global      = .build_permutation_global(perm_result$global, iter),
    null_sd     = matrix(perm_result$perm_sd, n_nodes, n_nodes,
                         dimnames = list(nodes, nodes)),
    null_sd_m   = perm_result$global$m_null_sd
  )
  if (!is.null(perm_result$equal)) {
    result$equal_actors <- perm_result$equal[c("contrast", "n_actors",
                                               "subsets")]
  }
  if (!is.null(perm_result$clustering)) {
    clus <- .build_permutation_clustering(perm_result, summary_df, nodes, iter)
    result$clustering <- clus$overall
    result$clustering_edges <- clus$edges
    if (!is.null(clus$levels)) result$actor_levels <- clus$levels
  }

  # ---- Centrality permutation block (tna-parity) ----
  if (!is.null(measures)) {
    result$centralities <- .build_permutation_centralities(
      obs_cent_diff = obs_cent_diff,
      cent_exceed = perm_result$cent_exceed,
      cent_sum = perm_result$cent_sum,
      cent_sumsq = perm_result$cent_sumsq,
      states = nodes, measures = measures,
      iter = iter, alpha = alpha, adjust = adjust
    )
  }

  class(result) <- "net_permutation"
  .declare_source_fill(result, x)
}

#' The estimator a shuffle uses to turn rows into a network
#'
#' Returns a function of a row subset. Applied to a network's own rows it
#' reproduces that network's weights before scaling and threshold.
#' @noRd
.perm_row_estimator <- function(method, params_x, nodes) {
  n_nodes <- length(nodes)
  cor_method <- .param_get(params_x, "cor_method", "pearson")
  # Select fast path based on method. glasso is NOT on the fast path: the
  # observed networks were selected by build_network()'s estimator (each
  # sample's own lambda path, its nlambda, lambda.min.ratio and refit), so
  # every shuffled network is estimated by that same estimator with x's
  # params; the observed difference and its null then come from one
  # procedure, as in the network comparison test (van Borkulo et al. 2022,
  # each permuted group re-estimated like the observed groups).
  use_fast <- method %in% c("cor", "pcor")

  # Build the per-iteration estimator function
  if (use_fast) {
    estimate_from_rows <- switch(method,
      cor = function(mat_subset) {
        S <- cor(mat_subset, method = cor_method)
        diag(S) <- 0
        S
      },
      pcor = function(mat_subset) {
        S <- cor(mat_subset, method = cor_method)
        Wi <- tryCatch(solve(S), error = function(e) NULL)
        if (is.null(Wi)) return(NULL) # nocov
        .precision_to_pcor(Wi, threshold = 0)
      }
    )
  } else {
    # Fallback: full estimator for custom methods
    estimator <- get_estimator(method)
    estimate_from_rows <- function(mat_subset) {
      df <- as.data.frame(mat_subset)
      est <- tryCatch(
        do.call(estimator$fn, c(list(data = df), params_x)),
        error = function(e) NULL
      )
      if (is.null(est)) return(NULL)
      mat <- est$matrix
      if (!identical(rownames(mat), nodes)) {
        common <- intersect(nodes, rownames(mat))
        if (length(common) < n_nodes) return(NULL)
        mat <- mat[nodes, nodes] # nocov
      }
      mat
    }
  }

  estimate_from_rows
}


#' Refuse association networks estimated with different settings
#'
#' Every shuffled network is estimated with x's settings, so y must have
#' been built with the same ones for its observed weights to belong to the
#' same estimator. Otherwise the observed difference holds the difference
#' between the two settings, which no shuffle reproduces. The settings
#' compared are the estimator's own arguments (its formals), each read from
#' `params` or its default.
#' @noRd
.check_same_estimator_settings <- function(method, params_x, params_y) {
  defaults <- formals(get_estimator(method)$fn)
  keys <- setdiff(names(defaults),
                  c("data", "id_col", "n", "input_type", "..."))
  setting <- function(params, k) {
    .param_get(params, k, if (is.name(defaults[[k]])) NULL else
      eval(defaults[[k]]))
  }
  differs <- vapply(keys, function(k) {
    !isTRUE(all.equal(setting(params_x, k), setting(params_y, k),
                      check.attributes = FALSE))
  }, logical(1))
  if (any(differs)) {
    stop(errorCondition(paste0(
      "x and y are ", method, " networks built with different settings (",
      paste(keys[differs], collapse = ", "), "); build both with the same ",
      "`params` so their difference and its permutation null come from one ",
      "estimator."),
      class = c("nestimate_estimator_mismatch", "nestimate_bad_input"),
      call = NULL))
  }
  invisible(TRUE)
}

#' Correct edge p-values over the tested edges only
#'
#' The family is the cells non-zero (and non-NA) in either network; for an
#' undirected network each pair counts once (upper triangle with the
#' diagonal), and the lower triangle is mirrored from the corrected upper
#' one. Cells zero in both networks keep their raw p-value (1). Same rule
#' as tna's permutation_test() (tna R/permutation.R, owner 2026-11-08).
#' A network flagged undirected whose weights are not symmetric has two
#' edges per pair, so every cell is tested.
#' @noRd
.adjust_edge_p <- function(p_mat, wx, wy, directed, adjust) {
  if (identical(adjust, "none")) return(p_mat)
  wx <- unclass(as.matrix(wx))
  wy <- unclass(as.matrix(wy))
  tested <- (!is.na(wx) & wx != 0) | (!is.na(wy) & wy != 0)
  symmetric <- function(w) isSymmetric(unname(w), tol = sqrt(.Machine$double.eps))
  undirected <- isFALSE(directed) && symmetric(wx) && symmetric(wy)
  if (undirected) tested <- tested & upper.tri(tested, diag = TRUE)
  p_mat[tested] <- stats::p.adjust(p_mat[tested], method = adjust)
  if (undirected) p_mat[lower.tri(p_mat)] <- t(p_mat)[lower.tri(p_mat)]
  p_mat
}

#' Refuse an unknown `adjust` before the shuffles run
#' @noRd
.check_permutation_adjust <- function(adjust) {
  if (!is.character(adjust) || length(adjust) != 1L || is.na(adjust) ||
      !adjust %in% stats::p.adjust.methods) {
    stop(errorCondition(paste0(
      "`adjust` must be one of ",
      paste0("\"", stats::p.adjust.methods, "\"", collapse = ", "), "."),
      class = "nestimate_bad_input", call = NULL))
  }
  invisible(adjust)
}

# ---- Global difference statistics ----

#' Global permutation statistics: M (sum |diff|) and S (max |diff|)
#'
#' Same permutation null as the edge test; p = (exceed + 1) / (iter + 1).
#' @noRd
.build_permutation_global <- function(g, iter) {
  data.frame(
    statistic = c("M", "S"),
    observed = c(g$m_obs, g$s_obs),
    p_value = (c(g$m_exceed, g$s_exceed) + 1L) / (iter + 1L),
    stringsAsFactors = FALSE
  )
}

# ---- Centrality permutation helpers (tna-parity) ----

#' Centralities of a permuted weight matrix, tna::centralities() settings
#' @noRd
.perm_centralities_mat <- function(mat, nodes, directed, measures) {
  dimnames(mat) <- list(nodes, nodes)
  res <- .compute_centralities(
    mat, nodes, directed, measures,
    loops = FALSE, normalize = FALSE, invert = TRUE
  )
  vapply(measures, function(m) {
    v <- res[[.centrality_canonical_measure(m)]]
    if (is.null(v)) rep(NA_real_, length(nodes)) else unname(v)
  }, numeric(length(nodes)))
}

#' Observed/permuted centrality difference matrix (states x measures)
#' @noRd
.perm_cent_diff_mat <- function(wx, wy, nodes, directed, measures) {
  cx <- .perm_centralities_mat(wx, nodes, directed, measures)
  cy <- .perm_centralities_mat(wy, nodes, directed, measures)
  m <- cx - cy
  dim(m) <- c(length(nodes), length(measures))
  dimnames(m) <- list(nodes, measures)
  m
}

#' Assemble the $centralities block exactly like tna::permutation_test()
#' @noRd
.build_permutation_centralities <- function(obs_cent_diff, cent_exceed,
                                            cent_sum, cent_sumsq, states,
                                            measures, iter, alpha, adjust) {
  cent_p <- (cent_exceed + 1) / (iter + 1)
  cent_p[] <- stats::p.adjust(as.vector(cent_p), method = adjust)
  cent_mean <- cent_sum / iter
  cent_sd <- sqrt(pmax(cent_sumsq / iter - cent_mean^2, 0))
  effect <- obs_cent_diff / cent_sd          # tna: diff / sd (no guard)
  sig <- obs_cent_diff * (cent_p < alpha)
  state_f <- factor(states, levels = states)
  stats_df <- expand.grid(state = state_f, centrality = measures,
                          KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  stats_df$centrality <- factor(stats_df$centrality, levels = measures)
  stats_df$diff_true <- as.vector(obs_cent_diff)
  stats_df$effect_size <- as.vector(effect)
  stats_df$p_value <- as.vector(cent_p)
  diffs_true <- data.frame(state = state_f, as.data.frame(obs_cent_diff),
                           check.names = FALSE)
  diffs_sig <- data.frame(state = state_f, as.data.frame(sig),
                          check.names = FALSE)
  rownames(diffs_true) <- NULL
  rownames(diffs_sig) <- NULL
  list(stats = stats_df, diffs_true = diffs_true, diffs_sig = diffs_sig)
}


# ---- Edge-betweenness permutation path ----

#' Source-network proxy for a net_edge_betweenness object
#' @noRd
.edge_betweenness_source_net <- function(x) {
  if (!inherits(x, "net_edge_betweenness")) {
    stop(errorCondition("Both x and y must be net_edge_betweenness objects.",
      class = "nestimate_bad_input", call = NULL))
  }
  source_method <- x$edge_betweenness$source_method
  if (is.null(source_method) || length(source_method) != 1L ||
      is.na(source_method) || !nzchar(source_method)) {
    stop(errorCondition(
      paste0(
        "net_edge_betweenness object does not carry its source method. ",
        "Recreate it with net_edge_betweenness() before permutation()."),
      class = "nestimate_bad_input", call = NULL))
  }
  src <- x
  src$method <- source_method
  if (!is.null(x$source_weights)) {
    src$weights <- x$source_weights
  }
  src$params <- x$params %||% list()
  src$scaling <- x$scaling
  src$threshold <- x$threshold %||% 0
  src
}

#' Permutation test for edge-betweenness differences
#' @noRd
.permutation_edge_betweenness <- function(x, y, iter, alpha, paired,
                                          adjust, measures, nlambda, seed,
                                          actor = NULL) {
  if (!inherits(x, "net_edge_betweenness") ||
      !inherits(y, "net_edge_betweenness")) {
    stop(errorCondition("Both x and y must be net_edge_betweenness objects.",
      class = "nestimate_bad_input", call = NULL))
  }
  if (!is.null(measures)) {
    stop(errorCondition(
      "`measures` is not supported for edge-betweenness permutation tests.",
      class = "nestimate_bad_input", call = NULL))
  }

  .assert(
    "`iter` must be a single number >= 2" =
      is.numeric(iter) && length(iter) == 1L && iter >= 2,
    "`alpha` must be a single number in (0, 1)" =
      is.numeric(alpha) && length(alpha) == 1L && alpha > 0 && alpha < 1,
    "`paired` must be TRUE or FALSE" =
      is.logical(paired) && length(paired) == 1L,
    "`adjust` must be a single string" =
      is.character(adjust) && length(adjust) == 1L
  )
  iter <- as.integer(iter)
  .check_permutation_block(actor, paired)

  if (is.null(x$data)) {
    stop(errorCondition(
      "'x' does not contain $data. Rebuild with build_network().",
      class = "nestimate_bad_input", call = NULL))
  }
  if (is.null(y$data)) {
    stop(errorCondition(
      "'y' does not contain $data. Rebuild with build_network().",
      class = "nestimate_bad_input", call = NULL))
  }

  if (!setequal(x$nodes$label, y$nodes$label)) {
    stop(errorCondition("Nodes must be the same in both networks.",
      class = "nestimate_bad_input", call = NULL))
  }

  nodes <- x$nodes$label
  if (!identical(x$nodes$label, y$nodes$label)) {
    y$weights <- y$weights[nodes, nodes]
  }

  x_src <- .edge_betweenness_source_net(x)
  y_src <- .edge_betweenness_source_net(y)
  method <- .resolve_method_alias(x_src$method)
  y_method <- .resolve_method_alias(y_src$method)
  if (method != y_method) {
    stop(errorCondition(paste0("Source methods must match: x uses '", method,
         "', y uses '", y_method, "'."),
      class = "nestimate_bad_input", call = NULL))
  }
  .check_same_shaping(x_src, y_src)

  directed <- x$directed
  n_nodes <- length(nodes)

  count_method <- .resampling_method(method, x_src$params)
  if (paired && !count_method %in% c("relative", "frequency", "co_occurrence") &&
      nrow(x$data) != nrow(y$data)) {
    stop(errorCondition(
      "Paired test requires equal number of observations in x and y.",
      class = "nestimate_bad_input", call = NULL))
  }

  if (!is.null(seed)) {
    .assert("`seed` must be NULL or a single number" =
              is.numeric(seed) && length(seed) == 1L)
    .local_seed(seed)
  }

  obs_diff <- x$weights - y$weights
  invert <- isTRUE(x$edge_betweenness$invert)
  if (!identical(isTRUE(y$edge_betweenness$invert), invert)) {
    stop(errorCondition(
      "x and y must use the same edge-betweenness `invert` setting.",
      class = "nestimate_bad_input", call = NULL))
  }
  transform_eb <- function(mat) {
    dimnames(mat) <- list(nodes, nodes)
    .edge_betweenness(mat, invert = invert)
  }

  .stop_single_unit(x_src)
  .stop_single_unit(y_src)

  has_data_x <- is.data.frame(x_src$data) && ncol(x_src$data) > 0L
  has_data_y <- is.data.frame(y_src$data) && ncol(y_src$data) > 0L
  if (count_method %in% c("relative", "frequency", "co_occurrence")) {
    if (!has_data_x || !has_data_y) {
      stop(errorCondition(
        paste0(
          "Permutation test requires the original data stored in the netobject. ",
          "For wtna/cna networks, use wtna() directly instead of ",
          "build_network(method='cna')."),
        class = "nestimate_bad_input", call = NULL))
    }
    x_src$data <- .resampling_transition_data(
      x_src$data, x_src$metadata, x_src$params
    )
    y_src$data <- .resampling_transition_data(
      y_src$data, y_src$metadata, y_src$params
    )
    perm_result <- .permutation_transition(
      x = x_src, y = y_src, nodes = nodes, method = count_method,
      iter = iter, paired = paired,
      measures = NULL, directed = directed, obs_cent_diff = NULL,
      transform = transform_eb, obs_diff = obs_diff,
      block = actor, alpha = alpha
    )
  } else {
    .stop_block_unsupported(actor, method)
    .stop_no_transition_refit(x_src, method, "permutation()")
    .stop_no_transition_refit(y_src, method, "permutation()")
    perm_result <- .permutation_association(
      x = x_src, y = y_src, nodes = nodes, method = method,
      iter = iter, paired = paired, nlambda = nlambda,
      measures = NULL, directed = directed, obs_cent_diff = NULL,
      transform = transform_eb, obs_diff = obs_diff
    )
  }

  obs_flat <- as.vector(obs_diff)
  p_values_flat <- (perm_result$exceed_counts + 1L) / (iter + 1L)
  p_mat <- matrix(p_values_flat, n_nodes, n_nodes,
                  dimnames = list(nodes, nodes))
  p_mat <- .adjust_edge_p(p_mat, x$weights, y$weights, directed, adjust)

  perm_sd <- perm_result$perm_sd
  perm_sd[perm_sd == 0] <- NA_real_
  es_flat <- obs_flat / perm_sd
  es_flat[is.na(es_flat)] <- 0
  es_mat <- matrix(es_flat, n_nodes, n_nodes,
                   dimnames = list(nodes, nodes))

  diff_sig <- obs_diff * ((p_mat < alpha) * 1)
  summary_df <- .build_permutation_summary(
    obs_diff = obs_diff,
    p_mat = p_mat,
    es_mat = es_mat,
    x_matrix = x$weights,
    y_matrix = y$weights,
    nodes = nodes,
    directed = directed,
    alpha = alpha
  )

  result <- list(
    x = x,
    y = y,
    diff = obs_diff,
    diff_sig = diff_sig,
    p_values = p_mat,
    effect_size = es_mat,
    summary = summary_df,
    method = "edge_betweenness",
    source_method = method,
    iter = iter,
    alpha = alpha,
    paired = paired,
    adjust = adjust,
    actor = actor,
    n_actors = perm_result$n_blocks,
    null_sd = matrix(perm_result$perm_sd, n_nodes, n_nodes,
                     dimnames = list(nodes, nodes)),
    edge_betweenness = list(invert = invert, source_method = method)
  )
  if (!is.null(perm_result$clustering)) {
    clus <- .build_permutation_clustering(perm_result, summary_df, nodes, iter)
    result$clustering <- clus$overall
    result$clustering_edges <- clus$edges
    if (!is.null(clus$levels)) result$actor_levels <- clus$levels
  }
  class(result) <- "net_permutation"
  .declare_source_fill(result, x)
}


# ---- Transition fast path ----

#' Permutation test for transition networks via pre-computed counts
#' @noRd
.permutation_transition <- function(x, y, nodes, method, iter, paired,
                                    measures = NULL, directed = TRUE,
                                    obs_cent_diff = NULL,
                                    transform = NULL,
                                    obs_diff = NULL,
                                    block = NULL, alpha = 0.05,
                                    equal_actors = "none") {
  n_nodes <- length(nodes)
  nbins <- n_nodes * n_nodes
  is_relative <- .counts_are_relative(method, x$params)
  # the networks' own scaling domain: a wtna network permuted as counts
  # still scales its non-zero cells only, as build_network() did
  zeros_scaled <- .scaling_includes_zeros(.resolve_method_alias(x$method))
  do_cent <- !is.null(measures)
  if (is.null(transform)) transform <- identity
  if (do_cent) {
    cent_abs_true <- abs(obs_cent_diff)
    cent_exceed <- matrix(0L, n_nodes, length(measures))
    cent_sum <- matrix(0, n_nodes, length(measures))
    cent_sumsq <- matrix(0, n_nodes, length(measures))
  }

  # Pre-compute per-sequence counts for both groups
  trans_x <- .precompute_per_sequence(x$data, method, x$params, nodes)
  trans_y <- .precompute_per_sequence(y$data, method, y$params, nodes)
  .stop_no_transition(trans_x, "permutation()")
  .stop_no_transition(trans_y, "permutation()")

  n_x <- nrow(trans_x)
  n_y <- nrow(trans_y)
  if (paired && n_x != n_y) {
    stop(errorCondition(
      "Paired test requires equal numbers of resampling sequences after concatenation.",
      class = "nestimate_bad_input", call = NULL))
  }
  if (!identical(isTRUE(.param_get(x$params, "weighted", FALSE)),
                 isTRUE(.param_get(y$params, "weighted", FALSE)))) {
    stop(errorCondition(
      "Transition permutation requires the same `weighted` setting in both networks.",
      class = "nestimate_bad_input", call = NULL))
  }

  # Pool sequences
  pooled <- rbind(trans_x, trans_y)
  n_total <- n_x + n_y

  # A network built with `actor_weight` reweights its actors on every
  # shuffle (under "icc" with rho estimated again from the shuffled
  # groups); one built with `scaling_scope = "all"` is scaled with the
  # groups not being shuffled held at their observed weights
  # (R/actor_weight.R).
  aw <- x$actor_weight
  ctx <- list(
    pooled = pooled,
    weight_ids = if (!is.null(aw)) {
      c(.weight_actor_ids(x, aw$actor, n_x, "x"),
        .weight_actor_ids(y, aw$actor, n_y, "y"))
    },
    actor_weight = aw,
    groups = c(x$actor_weight$group, y$actor_weight$group),
    kind = .count_kind(method, x$params, n_nodes),
    n_nodes = n_nodes,
    nets = list(x, y),
    peers = .held_scale_peers(x, y),
    include_zeros = zeros_scaled,
    transform = transform
  )

  # Blocked design: whole persons/teams move together (see ?permutation).
  # Several actor columns are nested levels (.nested_design()); one column
  # keeps the one-level scheme and its random draws.
  nested <- length(block) > 1L
  if (nested) {
    level_ids <- lapply(block, function(col) {
      c(.permutation_block_ids(x, col, n_x, "x"),
        .permutation_block_ids(y, col, n_y, "y"))
    })
    design <- .nested_design(level_ids,
                             label = rep(c(TRUE, FALSE), c(n_x, n_y)),
                             block = block, alpha = alpha)
    # the ICC is taken at the innermost (finest) level
    block_ids <- design$innermost_ids
  } else {
    block_ids <- if (is.null(block)) NULL else
      c(.permutation_block_ids(x, block, n_x, "x"),
        .permutation_block_ids(y, block, n_y, "y"))
    design <- if (is.null(block)) NULL else .block_design(
      block_ids = block_ids, is_x = rep(c(TRUE, FALSE), c(n_x, n_y)),
      block = block, alpha = alpha
    )
  }
  # Equal actor counts: every statistic is taken over the same subsets of
  # actors drawn down to the smaller group (R/actor_weight.R). The design
  # effect reference is not drawn: it would cost as much again.
  equal <- if (!identical(equal_actors, "none")) {
    .equal_actor_setup(ctx, block_ids, rep(c(TRUE, FALSE), c(n_x, n_y)),
                       equal_actors)
  }
  with_reference <- !is.null(design) && is.null(equal)
  if (with_reference) {
    # unblocked reference null, drawn alongside, gives the design effect
    ref_sum <- numeric(nbins)
    ref_sumsq <- numeric(nbins)
    ref_m_sum <- 0
    ref_m_sumsq <- 0
    split_diff <- function(in_x) .shuffled_pair(ctx, in_x, -in_x)$diff
  }

  # Observed diff (recomputed from counts for consistency)
  obs_flat <- if (is.null(equal)) {
    as.vector(obs_diff %||% (x$weights - y$weights))
  } else {
    .equal_actor_stat(equal, equal$observed_side)
  }

  # Running counters
  exceed_counts <- integer(nbins)
  sum_diffs <- numeric(nbins)
  sum_diffs_sq <- numeric(nbins)
  # Historical letter convention: M = sum |diff|, S = max |diff|.
  m_obs <- sum(abs(obs_flat))
  s_obs <- max(abs(obs_flat))
  m_exceed <- 0L
  s_exceed <- 0L
  m_sum <- 0
  m_sumsq <- 0

  # A for loop: only running sums are kept; an apply over shuffles would
  # materialise an iter x n_edges matrix of differences.
  for (i in seq_len(iter)) {
    if (paired) {
      # Paired: randomly swap x/y within each pair
      swaps <- sample(c(TRUE, FALSE), n_x, replace = TRUE)
      idx_x <- ifelse(swaps, seq(n_x + 1L, n_total), seq_len(n_x))
      idx_y <- ifelse(swaps, seq_len(n_x), seq(n_x + 1L, n_total))
      shuffled <- .shuffled_pair(ctx, idx_x, idx_y)
    } else if (!is.null(design)) {
      # Blocked: reassign whole blocks / shuffle within crossed blocks
      perm_is_x <- if (nested) .nested_permute(design) else
        .block_permute(design)
      shuffled <- if (is.null(equal)) {
        .shuffled_pair(ctx, perm_is_x, !perm_is_x)
      } else {
        list(diff = .equal_actor_stat(equal, perm_is_x[equal$first_row]))
      }
    } else {
      # Unpaired: shuffle group labels
      idx_x <- sample.int(n_total, n_x)
      shuffled <- .shuffled_pair(ctx, idx_x, -idx_x)
    }
    mat_x <- shuffled$mat_x
    mat_y <- shuffled$mat_y
    perm_diff <- shuffled$diff

    # Accumulate
    exceed_counts <- exceed_counts + (abs(perm_diff) >= abs(obs_flat))
    sum_diffs <- sum_diffs + perm_diff
    sum_diffs_sq <- sum_diffs_sq + perm_diff^2
    m_exceed <- m_exceed + (sum(abs(perm_diff)) >= m_obs)
    s_exceed <- s_exceed + (max(abs(perm_diff)) >= s_obs)
    m_sum <- m_sum + sum(abs(perm_diff))
    m_sumsq <- m_sumsq + sum(abs(perm_diff))^2

    if (with_reference) {
      ref_diff <- split_diff(sample.int(n_total, n_x))
      ref_sum <- ref_sum + ref_diff
      ref_sumsq <- ref_sumsq + ref_diff^2
      ref_m_sum <- ref_m_sum + sum(abs(ref_diff))
      ref_m_sumsq <- ref_m_sumsq + sum(abs(ref_diff))^2
    }

    if (do_cent) {
      cd <- .perm_cent_diff_mat(mat_x, mat_y, nodes, directed, measures)
      cent_exceed <- cent_exceed + (abs(cd) >= cent_abs_true)
      cent_sum <- cent_sum + cd
      cent_sumsq <- cent_sumsq + cd^2
    }
  }

  # SD of permutation diffs
  perm_mean <- sum_diffs / iter
  perm_sd <- sqrt(pmax(sum_diffs_sq / iter - perm_mean^2, 0))

  out <- list(
    exceed_counts = exceed_counts,
    perm_sd = perm_sd,
    global = list(m_obs = m_obs, s_obs = s_obs,
                  m_exceed = m_exceed, s_exceed = s_exceed,
                  m_null_sd = sqrt(max(m_sumsq / iter - (m_sum / iter)^2, 0))),
    n_blocks = design$n_blocks
  )
  if (!is.null(equal)) {
    out$equal <- list(diff = obs_flat, contrast = equal_actors,
                      n_actors = equal$size,
                      subsets = nrow(equal$priority))
  }
  if (with_reference) {
    ref_mean <- ref_sum / iter
    # Kish's effective number of actors, by transitions: how many actors of
    # equal size the clustered sample is worth
    actor_totals <- rowSums(rowsum(pooled, block_ids, reorder = FALSE))
    out$clustering <- list(
      design = design,
      n_sequences = n_total,
      effective_actors = sum(actor_totals)^2 / sum(actor_totals^2),
      icc = .block_icc(pooled, block_ids, rep(c("x", "y"), c(n_x, n_y))),
      ref_sd = sqrt(pmax(ref_sumsq / iter - ref_mean^2, 0)),
      ref_m_sd = sqrt(max(ref_m_sumsq / iter - (ref_m_sum / iter)^2, 0))
    )
  }
  if (do_cent) {
    out$cent_exceed <- cent_exceed
    out$cent_sum <- cent_sum
    out$cent_sumsq <- cent_sumsq
  }
  out
}


# ---- Blocked (cluster-level) permutation ----

#' Validate the `block` argument
#' @noRd
.check_permutation_block <- function(block, paired) {
  if (is.null(block)) return(invisible(NULL))
  if (!is.character(block) || length(block) < 1L || anyNA(block) ||
      !all(nzchar(block)) || anyDuplicated(block) > 0L) {
    stop(errorCondition(
      paste0("`actor` must be NULL, one column name, or several distinct ",
             "column names (nested levels, outermost first)."),
      class = "nestimate_bad_actor", call = NULL))
  }
  if (isTRUE(paired)) {
    stop(errorCondition(
      paste0("`actor` and `paired = TRUE` cannot be combined: a paired ",
             "design is the special case of one actor per pair. Use one."),
      class = "nestimate_bad_actor", call = NULL))
  }
  invisible(NULL)
}

#' Blocked permutation needs per-row identifiers, which association
#' networks do not keep after estimation
#' @noRd
.stop_block_unsupported <- function(block, method) {
  if (is.null(block)) return(invisible(NULL))
  stop(errorCondition(
    sprintf(paste0("`actor` is supported for transition networks ",
                   "(relative, frequency, co_occurrence), not method '%s': ",
                   "its netobject does not keep row identifiers."), method),
    class = "nestimate_actor_unsupported", call = NULL))
}

#' Block id of every sequence row of a netobject
#'
#' Looked up in `$metadata` (aligned with `$data` rows for long-format
#' builds) or in the wide sequence data itself.
#' @noRd
.permutation_block_ids <- function(net, block, n_rows, label) {
  meta <- net$metadata
  ids <- if (is.data.frame(meta) && block %in% names(meta)) {
    meta[[block]]
  } else if (is.data.frame(net$data) && block %in% names(net$data)) {
    net$data[[block]]
  } else {
    stop(errorCondition(
      sprintf("`actor = \"%s\"` is not a column of %s's metadata or sequence data.",
              block, label),
      class = "nestimate_actor_missing", call = NULL))
  }
  if (anyNA(ids)) {
    stop(errorCondition(
      sprintf("`actor = \"%s\"` has %d missing values in %s.",
              block, sum(is.na(ids)), label),
      class = "nestimate_actor_missing", call = NULL))
  }
  concat <- .wide_resampling_concat(net$params)
  if (concat > 1L && length(ids) != n_rows &&
      ceiling(length(ids) / concat) == n_rows) {
    merged <- split(as.character(ids), ceiling(seq_along(ids) / concat))
    if (any(lengths(lapply(merged, unique)) != 1L)) {
      stop(errorCondition(
        sprintf(paste0("`concat` joins rows from different actors in %s; ",
                       "each merged sequence must belong to one `%s`. ",
                       "Merge sequences within actors before building the network."),
                label, block),
        class = "nestimate_actor_misaligned", call = NULL))
    }
    ids <- vapply(merged, function(x) x[[1L]], character(1L))
  }
  if (.is_onehot_params(net$params) && length(ids) != n_rows) {
    ids <- .onehot_block_ids(net, ids, block, label)
  }
  if (length(ids) != n_rows) {
    stop(errorCondition(
      sprintf(paste0("`actor = \"%s\"` has %d values but %s has %d sequences; ",
                     "this needs one actor id per sequence."),
              block, length(ids), label, n_rows),
      class = "nestimate_actor_misaligned", call = NULL))
  }
  as.character(ids)
}

#' One block id per unit of a one-hot network
#'
#' One-hot rows are time points; the counter makes one unit per value of the
#' network's own `actor` (`.precompute_per_sequence_onehot()`), in the order
#' the values first appear. The block column is read per row and must be
#' constant within each unit.
#' @noRd
.onehot_block_ids <- function(net, ids, block, label) {
  unit_cols <- .param_get(net$params, "actor")
  column <- function(nm) {
    if (is.data.frame(net$metadata) && nm %in% names(net$metadata)) net$metadata[[nm]] else net$data[[nm]]
  }
  found <- vapply(unit_cols, function(nm) length(column(nm)) == length(ids), logical(1))
  if (!all(found)) {
    stop(errorCondition(
      sprintf(paste0("`actor = \"%s\"` cannot be matched to the units of %s: the ",
                     "network's own `actor` column(s) %s are missing or not one value ",
                     "per row. Rebuild the network with build_network()."),
              block, label, paste(unit_cols[!found], collapse = ", ")),
      class = "nestimate_actor_misaligned", call = NULL))
  }
  key <- if (is.null(unit_cols)) {
    rep("1", length(ids))
  } else if (length(unit_cols) == 1L) {
    as.character(column(unit_cols))
  } else {
    as.character(interaction(lapply(stats::setNames(unit_cols, unit_cols), column), drop = TRUE))
  }
  per_unit <- split(as.character(ids), factor(key, levels = unique(key)))
  if (any(lengths(lapply(per_unit, unique)) != 1L)) {
    stop(errorCondition(
      sprintf(paste0("`actor = \"%s\"` changes within a unit of %s; the units of a ",
                     "one-hot network are its own `actor` (%s), and each must belong ",
                     "to one `%s`."),
              block, label, paste(unit_cols %||% "one sequence", collapse = ", "), block),
      class = "nestimate_actor_misaligned", call = NULL))
  }
  vapply(per_unit, `[[`, character(1), 1L, USE.NAMES = FALSE)
}

#' Precompute the blocked permutation scheme
#'
#' Blocks entirely inside one group ("pure") are reassigned as whole units;
#' blocks with sequences in both groups ("crossed") keep their per-block
#' group counts and shuffle labels internally. Warns when the design admits
#' too few distinct arrangements to reach `alpha`.
#' @noRd
.block_design <- function(block_ids, is_x, block, alpha, warn = TRUE) {
  n_in_block <- tapply(is_x, block_ids, length)
  n_x_in_block <- tapply(is_x, block_ids, sum)
  is_pure <- n_x_in_block == 0L | n_x_in_block == n_in_block
  pure <- names(n_in_block)[is_pure]
  crossed <- names(n_in_block)[!is_pure]

  pure_rows <- which(block_ids %in% pure)
  crossed_rows <- which(block_ids %in% crossed)
  crossed_block <- block_ids[crossed_rows]

  # log number of distinct label arrangements the scheme can produce
  n_pure_x <- sum(n_x_in_block[pure] > 0L)
  log_arrangements <- lchoose(length(pure), n_pure_x) +
    sum(lchoose(n_in_block[crossed], n_x_in_block[crossed]))
  if (warn && log_arrangements < log(1 / alpha)) {
    warning(warningCondition(
      sprintf(paste0("`actor = \"%s\"` allows only %d distinct permutations, ",
                     "so the exact test cannot give a p-value below %.3g ",
                     "(alpha = %g); a Monte Carlo p-value falls below it only ",
                     "by chance. More actors are needed for this test to ",
                     "detect anything."),
              block, as.integer(round(exp(log_arrangements))),
              exp(-log_arrangements), alpha),
      class = "nestimate_few_actors", call = NULL))
  }

  list(
    is_x = is_x,
    pure_rows = pure_rows,
    pure_index = match(block_ids[pure_rows], pure),
    pure_label = unname(n_x_in_block[pure] > 0L),
    crossed_rows = crossed_rows,
    crossed_block = crossed_block,
    crossed_sorted = crossed_rows[order(crossed_block)],
    n_blocks = length(n_in_block),
    n_pure = length(pure),
    n_crossed = length(crossed),
    log_arrangements = log_arrangements
  )
}

#' One blocked permutation of the group labels
#' @noRd
.block_permute <- function(design) {
  perm_is_x <- design$is_x
  if (length(design$pure_label) > 1L) {
    shuffled <- design$pure_label[sample.int(length(design$pure_label))]
    perm_is_x[design$pure_rows] <- shuffled[design$pure_index]
  }
  if (length(design$crossed_rows) > 0L) {
    # rows grouped by block in random within-block order receive the
    # block-grouped original labels: a uniform shuffle inside each block
    target <- design$crossed_rows[order(design$crossed_block,
                                        stats::runif(length(design$crossed_rows)))]
    perm_is_x[target] <- design$is_x[design$crossed_sorted]
  }
  perm_is_x
}


#' Precompute the restricted permutation scheme for nested actor levels
#'
#' `level_ids` holds one id vector per actor column, outermost first; the
#' unit at level j is the combination of the first j columns (a student of
#' one team). `label` is the group of every row: logical for two networks,
#' character for [sequence_compare()]; rows with an `NA` label take no part.
#' The scheme permutes at the level where the label is assigned, within the
#' units above it (Anderson & ter Braak, 2003; Good, 2005): at level j,
#' inside one unit of level j - 1 (all rows at the top), units whose rows
#' carry one label ("pure") exchange labels among themselves, each moving
#' whole; units carrying several ("crossed") are opened at level j + 1, and
#' inside a crossed unit of the last level single rows exchange labels.
#' With one level this is the scheme of `.block_design()`, which keeps
#' serving one level so that its random draws stay as they were.
#'
#' Returns the exchange sets flattened into units (`unit_set`, `unit_label`)
#' and rows (`rows`, `row_unit`), the per-level design table `levels`, its
#' one-line `design_label`, the log number of distinct arrangements (the
#' sum over exchange sets of the log multinomial coefficient of their
#' labels), and warns (`nestimate_few_actors`) when too few arrangements
#' exist for any p-value to fall below `alpha`.
#' @noRd
.nested_design <- function(level_ids, label, block, alpha, warn = TRUE) {
  .check_actor_levels(level_ids, block)
  n_levels <- length(level_ids)
  used <- which(!is.na(label))
  comp <- Reduce(function(acc, ids) paste(acc, ids, sep = "\x1f"),
                 lapply(level_ids, as.character), accumulate = TRUE)

  # Exchange sets of the rows `rows` (one unit of level j - 1), and the
  # numbers of pure and crossed units met at each level below it.
  open_level <- function(rows, j) {
    ids <- comp[[j]][rows]
    lab <- label[rows]
    n_lab <- tapply(lab, ids, function(g) length(unique(g)))
    first <- tapply(lab, ids, function(g) g[[1L]])
    pure <- names(n_lab)[n_lab == 1L]
    crossed <- names(n_lab)[n_lab > 1L]
    in_pure <- ids %in% pure
    pure_set <- list(rows = rows[in_pure],
                     unit = match(ids[in_pure], pure),
                     label = unname(first[pure]))
    met <- data.frame(level = j, n_pure = length(pure),
                      n_crossed = length(crossed))
    below <- lapply(split(rows, ids)[crossed], function(r) {
      if (j < n_levels) return(open_level(r, j + 1L))
      list(sets = list(list(rows = r, unit = seq_along(r), label = label[r])),
           met = NULL)
    })
    list(sets = c(if (length(pure) > 0L) list(pure_set),
                  unlist(lapply(below, `[[`, "sets"), recursive = FALSE,
                         use.names = FALSE)),
         met = do.call(rbind, c(list(met), lapply(below, `[[`, "met"))))
  }
  tree <- if (length(used) > 0L) open_level(used, 1L) else
    list(sets = list(), met = data.frame(level = integer(0), n_pure = integer(0),
                                         n_crossed = integer(0)))
  sets <- tree$sets

  # flatten: units listed set by set, so `unit_set` is sorted
  n_units <- vapply(sets, function(s) length(s$label), integer(1L))
  offset <- cumsum(c(0L, n_units))[seq_along(sets)]
  unit_set <- rep(seq_along(sets), n_units)
  unit_label <- c(label[0L], unlist(lapply(sets, `[[`, "label"),
                                    use.names = FALSE))
  rows <- as.integer(unlist(lapply(sets, `[[`, "rows"), use.names = FALSE))
  row_unit <- as.integer(unlist(Map(function(s, o) s$unit + o, sets, offset),
                                use.names = FALSE))
  stopifnot("every labelled row lies in exactly one exchange unit" =
              length(rows) == length(used) && setequal(rows, used))

  log_multinomial <- function(labels) {
    lfactorial(length(labels)) - sum(lfactorial(table(labels)))
  }
  log_arrangements <- sum(vapply(sets, function(s) log_multinomial(s$label),
                                 numeric(1L)))
  if (warn && log_arrangements < log(1 / alpha)) {
    warning(warningCondition(
      sprintf(paste0("`actor = c(%s)` allows only %.0f distinct permutations, ",
                     "so the exact test cannot give a p-value below %.3g ",
                     "(alpha = %g); a Monte Carlo p-value falls below it only ",
                     "by chance. More actors are needed at the level where ",
                     "the groups differ for this test to detect anything."),
              paste0("\"", block, "\"", collapse = ", "),
              round(exp(log_arrangements)), exp(-log_arrangements), alpha),
      class = "nestimate_few_actors", call = NULL))
  }

  met <- tree$met
  per_level <- function(col) {
    vapply(seq_len(n_levels), function(j) sum(met[[col]][met$level == j]),
           numeric(1L))
  }
  n_pure <- as.integer(per_level("n_pure"))
  n_crossed <- as.integer(per_level("n_crossed"))
  n_actors <- vapply(comp, function(ids) length(unique(ids[used])), integer(1L))
  design <- ifelse(n_pure + n_crossed == 0L, "not opened",
                   ifelse(n_crossed == 0L, "between",
                          ifelse(n_pure == 0L, "within", "mixed")))
  levels <- data.frame(level = block, n_actors = n_actors,
                       n_pure = n_pure, n_crossed = n_crossed,
                       design = design, stringsAsFactors = FALSE)

  list(
    nested = TRUE,
    label = label,
    rows = rows,
    row_unit = row_unit,
    unit_set = unit_set,
    unit_label = unit_label,
    n_blocks = n_actors[[n_levels]],
    innermost_ids = comp[[n_levels]],
    levels = levels,
    design_label = paste(sprintf("%s: %s (%d actors)", block, design, n_actors),
                         collapse = ", "),
    log_arrangements = log_arrangements
  )
}

#' One restricted permutation of the labels under a `.nested_design()`
#'
#' Units ordered by exchange set, in random order within each set, receive
#' the set-ordered labels: a uniform shuffle inside every exchange set.
#' Returns the label vector, `NA` where the label is missing.
#' @noRd
.nested_permute <- function(design) {
  perm <- design$label
  n_units <- length(design$unit_set)
  if (n_units > 1L) {
    target <- order(design$unit_set, stats::runif(n_units))
    shuffled <- design$unit_label
    shuffled[target] <- design$unit_label
    perm[design$rows] <- shuffled[design$row_unit]
  }
  perm
}


#' Tidy clustering diagnostics of a blocked permutation
#'
#' Design effect = blocked null variance / unblocked null variance, per edge
#' and for the global M statistic (Kish, 1965). One-row overall table plus a
#' one-row-per-edge table restricted to the edges in the summary.
#' @noRd
.build_permutation_clustering <- function(perm_result, summary_df, nodes, iter) {
  clus <- perm_result$clustering
  design <- clus$design
  n_nodes <- length(nodes)
  as_mat <- function(v) matrix(v, n_nodes, n_nodes, dimnames = list(nodes, nodes))
  sd_blocked <- as_mat(perm_result$perm_sd)
  sd_unblocked <- as_mat(clus$ref_sd)
  icc_edges <- matrix(clus$icc$per_edge, n_nodes, n_nodes, byrow = TRUE,
                      dimnames = list(nodes, nodes))
  at <- cbind(summary_df$from, summary_df$to)
  edges <- data.frame(
    from = summary_df$from, to = summary_df$to,
    icc = icc_edges[at],
    null_sd_actor = sd_blocked[at], null_sd_sequence = sd_unblocked[at],
    deff = (sd_blocked[at] / sd_unblocked[at])^2,
    stringsAsFactors = FALSE
  )
  overall <- data.frame(
    n_sequences = clus$n_sequences,
    n_actors = design$n_blocks,
    design = design$design_label %||%
      (if (design$n_crossed == 0L) "between"
       else if (design$n_pure == 0L) "within" else "mixed"),
    icc = clus$icc$estimate,
    icc_ci_lower = clus$icc$ci[1L], icc_ci_upper = clus$icc$ci[2L],
    deff_edges = stats::median(edges$deff[is.finite(edges$deff)]),
    deff_global = (perm_result$global$m_null_sd / clus$ref_m_sd)^2,
    min_p = max(exp(-design$log_arrangements), 1 / (iter + 1)),
    effective_actors = clus$effective_actors,
    stringsAsFactors = FALSE
  )
  list(overall = overall, edges = edges, levels = design$levels)
}


#' Convert flat count vector to network matrix with post-processing
#' @noRd
.postprocess_counts <- function(counts, n_nodes, is_relative,
                                scaling, threshold, include_zeros = FALSE) {
  mat <- matrix(counts, n_nodes, n_nodes, byrow = TRUE)
  if (is_relative) {
    rs <- rowSums(mat)
    nz <- rs > 0
    mat[nz, ] <- mat[nz, ] / rs[nz]
  }
  if (!is.null(scaling)) { # nocov start
    mat <- .apply_scaling(mat, scaling, include_zeros = include_zeros)
  }
  if (threshold > 0) mat[abs(mat) < threshold] <- 0 # nocov end
  mat
}


# ---- Association path (optimized) ----

#' Permutation test for association networks
#'
#' Pre-cleans pooled data once, then uses lightweight per-iteration
#' estimation (direct cor/solve/glasso calls) to avoid repeated
#' input validation overhead. For custom/unknown estimators, falls
#' back to full estimator calls.
#' @noRd
.permutation_association <- function(x, y, nodes, method, iter, paired,
                                    nlambda = 50L, measures = NULL,
                                    directed = FALSE, obs_cent_diff = NULL,
                                    transform = NULL,
                                    obs_diff = NULL) {
  n_nodes <- length(nodes)
  nbins <- n_nodes * n_nodes
  do_cent <- !is.null(measures)
  if (is.null(transform)) transform <- identity
  if (do_cent) {
    cent_abs_true <- abs(obs_cent_diff)
    cent_exceed <- matrix(0L, n_nodes, length(measures))
    cent_sum <- matrix(0, n_nodes, length(measures))
    cent_sumsq <- matrix(0, n_nodes, length(measures))
  }

  # $data is already cleaned by the estimator (numeric matrix, no NAs,
  # no zero-variance columns) - just pool directly
  n_x <- nrow(x$data)
  n_y <- nrow(y$data)
  # Pool by column name, not position: the same variables in a different
  # column order would otherwise be mixed in the permutation null. The cor
  # and pcor fast paths read the node columns only; the full estimator gets
  # every column the networks share, which can hold more than the nodes (a
  # registered estimator's auxiliary input).
  cols_x <- colnames(x$data)
  cols_y <- colnames(y$data)
  nodes_in_both <- all(nodes %in% cols_x) && all(nodes %in% cols_y)
  same_cols <- !is.null(cols_x) && !anyDuplicated(cols_x) &&
    setequal(cols_x, cols_y)
  if (nodes_in_both && (method %in% c("cor", "pcor") || !same_cols)) {
    pooled_mat <- rbind(x$data[, nodes, drop = FALSE],
                        y$data[, nodes, drop = FALSE])
  } else if (same_cols) {
    pooled_mat <- rbind(x$data, y$data[, cols_x, drop = FALSE])
  } else if (identical(cols_x, cols_y)) {
    pooled_mat <- rbind(x$data, y$data)
  } else {
    stop(errorCondition(paste0(
      "The two networks' data columns differ and cannot be matched to the ",
      "nodes; build both networks from the same variables."),
      class = "nestimate_bad_input", call = NULL))
  }
  n_total <- n_x + n_y

  # Extract params
  params_x <- x$params
  cor_method <- .param_get(params_x, "cor_method", "pearson")
  peers <- .held_scale_peers(x, y)
  obs_flat <- as.vector(obs_diff %||% (x$weights - y$weights))
  m_obs <- sum(abs(obs_flat))
  s_obs <- max(abs(obs_flat))
  m_exceed <- 0L
  s_exceed <- 0L
  m_sum <- 0
  m_sumsq <- 0

  # sequence estimators keep column roles among their arguments, which two
  # data sets may name differently, so only association settings are compared
  if (method %in% .association_methods) {
    .check_same_estimator_settings(method, x$params, y$params)
  }
  estimate_from_rows <- .perm_row_estimator(method, params_x, nodes)

  # Running counters
  exceed_counts <- integer(nbins)
  sum_diffs <- numeric(nbins)
  sum_diffs_sq <- numeric(nbins)

  valid_fit <- function(mat) {
    is.matrix(mat) && is.numeric(mat) &&
      identical(dim(mat), c(n_nodes, n_nodes)) && all(is.finite(mat))
  }
  n_failed <- 0L

  # A for loop: each shuffle refits two networks and only running sums are
  # kept; an apply would materialise an iter x n_edges matrix of differences.
  for (i in seq_len(iter)) {
    if (paired) {
      swaps <- sample(c(TRUE, FALSE), n_x, replace = TRUE)
      idx_x <- ifelse(swaps, seq(n_x + 1L, n_total), seq_len(n_x))
      idx_y <- ifelse(swaps, seq_len(n_x), seq(n_x + 1L, n_total))
    } else {
      idx_x <- sample.int(n_total, n_x)
      idx_y <- seq_len(n_total)[-idx_x]
    }

    mat_x <- tryCatch(estimate_from_rows(pooled_mat[idx_x, , drop = FALSE]),
                       error = function(e) NULL)
    mat_y <- tryCatch(estimate_from_rows(pooled_mat[idx_y, , drop = FALSE]),
                       error = function(e) NULL)

    if (!valid_fit(mat_x) || !valid_fit(mat_y)) {
      n_failed <- n_failed + 1L
      next
    }

    # Apply scaling (on the shared scale with `scaling_scope = "all"`) and
    # threshold, as the networks were built
    finished <- .finish_shuffled(list(mat_x, mat_y), list(x, y), peers,
                                 include_zeros = .scaling_includes_zeros(method))
    mat_x <- finished[[1L]]
    mat_y <- finished[[2L]]

    mat_x <- transform(mat_x)
    mat_y <- transform(mat_y)
    if (!valid_fit(mat_x) || !valid_fit(mat_y)) {
      n_failed <- n_failed + 1L
      next
    }
    perm_diff <- as.vector(mat_x) - as.vector(mat_y)

    exceed_counts <- exceed_counts + (abs(perm_diff) >= abs(obs_flat))
    sum_diffs <- sum_diffs + perm_diff
    sum_diffs_sq <- sum_diffs_sq + perm_diff^2
    m_exceed <- m_exceed + (sum(abs(perm_diff)) >= m_obs)
    s_exceed <- s_exceed + (max(abs(perm_diff)) >= s_obs)
    m_sum <- m_sum + sum(abs(perm_diff))
    m_sumsq <- m_sumsq + sum(abs(perm_diff))^2

    if (do_cent) {
      cd <- .perm_cent_diff_mat(mat_x, mat_y, nodes, directed, measures)
      cent_exceed <- cent_exceed + (abs(cd) >= cent_abs_true)
      cent_sum <- cent_sum + cd
      cent_sumsq <- cent_sumsq + cd^2
    }
  }

  if (n_failed > 0L) {
    stop(errorCondition(
      sprintf(paste0("Network estimation failed or produced non-finite weights ",
                     "in %d of %d permutation draws (method '%s'). ",
                     "No p-values were computed: the statistic must be defined ",
                     "for every permitted split. Failed draws cannot be ",
                     "discarded or counted as non-exceedances."),
              n_failed, iter, method),
      class = "nestimate_permutation_failed", call = NULL,
      n_failed = n_failed, iter = iter, method = method))
  }
  perm_mean <- sum_diffs / iter
  perm_sd <- sqrt(pmax(sum_diffs_sq / iter - perm_mean^2, 0))

  out <- list(
    exceed_counts = exceed_counts,
    perm_sd = perm_sd,
    global = list(m_obs = m_obs, s_obs = s_obs,
                  m_exceed = m_exceed, s_exceed = s_exceed,
                  m_null_sd = sqrt(max(m_sumsq / iter - (m_sum / iter)^2, 0)))
  )
  if (do_cent) {
    out$cent_exceed <- cent_exceed
    out$cent_sum <- cent_sum
    out$cent_sumsq <- cent_sumsq
  }
  out
}


# ---- Summary builder ----

#' Build long-format summary data frame from permutation test results
#' @noRd
.build_permutation_summary <- function(obs_diff, p_mat, es_mat,
                                       x_matrix, y_matrix,
                                       nodes, directed, alpha) {
  n <- length(nodes)
  dt <- data.table::data.table(
    from        = rep(nodes, each = n),
    to          = rep(nodes, times = n),
    weight_x    = as.vector(t(x_matrix)),
    weight_y    = as.vector(t(y_matrix)),
    diff        = as.vector(t(obs_diff)),
    effect_size = as.vector(t(es_mat)),
    p_value     = as.vector(t(p_mat)),
    sig         = as.vector(t(p_mat)) < alpha
  )

  # Filter: keep edges present in either network
  if (directed) {
    dt <- dt[weight_x != 0 | weight_y != 0]
  } else {
    dt <- dt[(weight_x != 0 | weight_y != 0) & from <= to]
  }

  as.data.frame(dt)
}


# ---- S3 Methods ----

#' @rdname permutation
#' @param ... For the `print()` and `summary()` methods: not used. For the
#'   `plot()` methods: passed to `cograph::splot()`, once per comparison for
#'   a `net_permutation_group` (one panel each, titled by the pair).
#' @param object For the `summary()` methods: a `net_permutation`,
#'   `net_permutation_group` or `wtna_perm_mixed`.
#' @return The `plot()` methods draw a `net_permutation` or
#'   `net_permutation_group` with the cograph package and return `x`
#'   invisibly; without cograph they raise an error of class
#'   `nestimate_missing_package`.
#' @export
print.net_permutation <- function(x, ...) {
  method_labels <- c(
    relative      = "Transition Network (relative probabilities)",
    frequency     = "Transition Network (frequency counts)",
    co_occurrence = "Co-occurrence Network",
    glasso        = "Partial Correlation Network (EBICglasso)",
    pcor          = "Partial Correlation Network (unregularised)",
    cor           = "Correlation Network",
    attention     = "Attention Network (decay-weighted transitions)",
    wtna          = "Window TNA (transitions)",
    edge_betweenness = "Edge-Betweenness Network"
  )
  label <- if (x$method %in% names(method_labels)) {
    method_labels[[x$method]]
  } else {
    sprintf("Network (method: %s)", x$method)
  }

  dir_label <- if (x$x$directed) " [directed]" else " [undirected]"

  cat("Permutation Test: ", label, dir_label, "\n", sep = "")
  cat(sprintf("  Iterations: %d  |  Alpha: %.2f",
              x$iter, x$alpha))
  if (x$paired) cat("  |  Paired")
  if (length(x$actor) == 1L) {
    cat(sprintf("  |  Actor: %s (%d actors)", x$actor, x$n_actors))
  } else if (length(x$actor) > 1L) {
    cat(sprintf("  |  Actor: %s (nested)", paste(x$actor, collapse = " > ")))
  }
  if (x$adjust != "none") cat(sprintf("  |  Adjust: %s", x$adjust))
  cat("\n")
  if (!is.null(x$equal_actors)) {
    eq <- x$equal_actors
    largest <- identical(eq$contrast, "max")
    cat(sprintf(paste0("  Equal actors: %d per group, the %s difference over ",
                       "%d subsets (tested against the shuffles' %s)\n"),
                eq$n_actors, if (largest) "largest" else "mean", eq$subsets,
                if (largest) "largest" else "means"))
  }

  n_sig <- sum(x$summary$sig)
  n_total <- nrow(x$summary)
  cat(sprintf("  Nodes: %d  |  Edges tested: %d  |  Significant: %d\n",
              x$x$n_nodes, n_total, n_sig))

  if (!is.null(x$global)) {
    g <- x$global
    cat(sprintf(paste0("  Global test (networks differ overall?): ",
                       "M = %s (p = %s)  |  S = %s (p = %s)\n"),
                format(round(g$observed[1], 3), nsmall = 3),
                format(g$p_value[1], digits = 3),
                format(round(g$observed[2], 3), nsmall = 3),
                format(g$p_value[2], digits = 3)))
  }
  if (!is.null(x$clustering)) {
    cl <- x$clustering
    if (length(x$actor) == 1L) {
      cat(sprintf("  Nesting in %s: %s  |  %s design\n", x$actor,
                  .format_icc(cl$icc, cl$icc_ci_lower, cl$icc_ci_upper,
                            cl$n_sequences, cl$n_actors),
                  cl$design))
    } else {
      cat(sprintf("  Design: %s\n", cl$design))
      cat(sprintf("  Nesting in %s (innermost level): %s\n",
                  x$actor[[length(x$actor)]],
                  .format_icc(cl$icc, cl$icc_ci_lower, cl$icc_ci_upper,
                            cl$n_sequences, cl$n_actors)))
    }
    cat(sprintf(paste0("  Design effect (1 = nesting does not matter): ",
                       "edges %.2f  |  global %.2f\n"),
                cl$deff_edges, cl$deff_global))
    if (!is.null(cl$effective_actors)) {
      cat(sprintf(paste0("  Effective actors (equal-sized actors the ",
                         "transitions are worth): %.1f of %d\n"),
                  cl$effective_actors, as.integer(cl$n_actors)))
    }
    if (cl$min_p > x$alpha) {
      # min_p is the larger of two floors: name the one that binds.
      iter_binds <- isTRUE(all.equal(cl$min_p, 1 / (x$iter + 1)))
      # The iteration floor binds every reported p-value; the actors' floor
      # binds the exact test, which the Monte Carlo draws only estimate.
      if (iter_binds) {
        cat(sprintf("  Note: with %d iterations no p-value can fall below %s\n",
                    x$iter, format(cl$min_p, digits = 3)))
      } else if (length(x$actor) == 1L) {
        cat(sprintf(paste0("  Note: with %d actors the exact test gives no ",
                           "p-value below %s\n"),
                    cl$n_actors, format(cl$min_p, digits = 3)))
      } else {
        cat(sprintf(paste0("  Note: these nested actors allow the exact test ",
                           "no p-value below %s\n"),
                    format(cl$min_p, digits = 3)))
      }
    }
  }

  invisible(x)
}


#' @rdname permutation
#' @export
summary.net_permutation <- function(object, ...) {
  object$summary
}


#' @rdname permutation
#' @export
print.net_permutation_group <- function(x, ...) {
  cat("Grouped Permutation Test\n")
  cat("Groups:", paste(names(x), collapse = ", "), "\n")
  lapply(names(x), function(nm) {
    cat("\n-- ", nm, " --\n", sep = "")
    print(x[[nm]], ...)
  })
  invisible(x)
}

#' @rdname permutation
#' @export
summary.net_permutation_group <- function(object, ...) {
  do.call(rbind, lapply(names(object), function(nm) {
    df      <- object[[nm]]$summary
    df$group <- nm
    df[c("group", setdiff(names(df), "group"))]
  }))
}


#' @rdname permutation
#' @export
print.wtna_perm_mixed <- function(x, ...) {
  cat("Mixed WTNA Permutation Test (transition + co-occurrence)\n")
  cat("-- Transition (directed) --\n")
  print(x$transition)
  cat("-- Co-occurrence (undirected) --\n")
  print(x$cooccurrence)
  invisible(x)
}


#' @rdname permutation
#' @export
summary.wtna_perm_mixed <- function(object, ...) {
  list(
    transition = summary(object$transition),
    cooccurrence = summary(object$cooccurrence)
  )
}

#' Refuse nested actor levels in the wrong order
#'
#' Level j is the combination of the first j actor columns. When it has no
#' more units than level j - 1, the inner column adds nothing below the outer
#' one: the levels are given innermost first, or one level is redundant.
#' Either way the scheme would shuffle the wrong units (a reversed order was
#' found to reject 24% of null edges), so it is an error.
#' @noRd
.check_actor_levels <- function(level_ids, block) {
  if (length(level_ids) < 2L) return(invisible(NULL))
  keys <- Reduce(function(acc, ids) paste(acc, ids, sep = "\x1f"),
                 lapply(level_ids, as.character), accumulate = TRUE)
  n_units <- vapply(keys, function(k) length(unique(k)), integer(1L))
  flat <- which(n_units[-1L] <= n_units[-length(n_units)])
  if (length(flat) > 0L) {
    j <- flat[[1L]] + 1L
    stop(errorCondition(sprintf(paste0(
      "`actor` level \"%s\" adds no units below \"%s\" (%d units at both ",
      "levels). Give the levels outermost first, each nested in the one ",
      "before it, and leave out a level that does not split the one above."),
      block[[j]], block[[j - 1L]], n_units[[j]]),
      class = "nestimate_bad_actor", call = NULL))
  }
  invisible(NULL)
}

#' Case-dropping units: one row of counts per actor
#'
#' With `actor`, case-dropping drops whole actors, so the per-sequence counts
#' are summed within the outermost actor level (as the cluster bootstrap in
#' `bootstrap_network()` does); every level is checked. Without `actor` the
#' per-sequence counts are returned as they came.
#' @noRd
.actor_count_units <- function(net, trans_2d, actor) {
  if (is.null(actor)) return(trans_2d)
  if (length(actor) > 1L) {
    .check_actor_levels(lapply(actor, function(col) {
      .permutation_block_ids(net, col, nrow(trans_2d), "x")
    }), actor)
  }
  ids <- .permutation_block_ids(net, actor[[1L]], nrow(trans_2d), "x")
  units <- rowsum(trans_2d, ids, reorder = FALSE)
  if (nrow(units) < 2L) {
    stop(errorCondition(
      sprintf("`actor = \"%s\"` has %d actor; case-dropping needs at least 2.",
              actor[[1L]], nrow(units)),
      class = "nestimate_bad_actor", call = NULL))
  }
  units
}


#' Refuse `equal_actors` where it cannot be reproduced
#' @noRd
.refuse_equal_actors <- function(equal_actors, what) {
  if (identical(equal_actors, "none")) return(invisible(NULL))
  stop(errorCondition(sprintf(paste0(
    "`equal_actors` draws actors of networks counted from sequences ",
    "(\"relative\", \"frequency\", \"co_occurrence\"); it is not ",
    "available for %s."), what),
    class = "nestimate_unsupported_setting", call = NULL))
}
