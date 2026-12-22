# ---- Bayesian Network Comparison ----
#
# A Bayesian complement to permutation() for differential analysis of
# transition networks. Each network type gets the model that matches how its
# weights are built:
#
#   relative   Dirichlet-Multinomial (DM) on each row of transition counts;
#              groups compared on next-step proportions.
#   frequency  Gamma-Poisson on the counts per unit of exposure; groups
#              compared on rates, each rate split exactly into volume (how
#              often a state is left) x choice (where the move goes; the DM).
#
# With `actor`, both become hierarchical: every actor (a student, a team, a
# project) has its own network, scattered around the group network, which is
# then the average actor. The relative model becomes a hierarchical DM and the
# frequency volume a negative binomial. Both reduce to the pooled models when
# actors are alike. Group-level parameters are sampled by importance
# resampling around the posterior mode and its Laplace approximation (Tierney &
# Kadane, 1986; Rubin, 1988), so no MCMC is needed.
#
# Reference: Johnston, L. & Jendoubi, T. (2026). How Delivery Mode Reshapes
# Resource Engagement: A Bayesian Differential Network Analysis. TNA Workshop
# 2026. Supporting theory: Gelman et al. (2013, Bayesian Data Analysis).
# The Jeffreys prior (alpha = 0.5) is non-informative and standard for
# categorical data (Jeffreys 1946).

#' Compare two transition networks with Bayesian models
#'
#' @description
#' `bayes_compare()` compares two transition networks edge by edge and
#' returns, for every transition, a posterior estimate of the difference
#' between the groups, a credible interval, and the probability that the
#' difference lies on its side of no difference. The model follows the
#' network type:
#'
#' \describe{
#'   \item{Relative networks (`"relative"`, TNA)}{The transitions out of each
#'     state are a multinomial draw with a Dirichlet prior (the
#'     Dirichlet-Multinomial, DM). Groups are compared on the difference in
#'     transition probabilities, `prob_x - prob_y`.}
#'   \item{Frequency networks (`"frequency"`, FTNA)}{The count of each
#'     transition is Poisson given its rate per unit of `exposure`, with a
#'     Gamma prior (Gamma-Poisson). Groups are compared on the rate ratio.
#'     Every rate is the product of the rate of leaving the source state
#'     (its \emph{volume}) and the share of those moves going to the target
#'     (the \emph{choice}), so every rate ratio splits exactly into a volume
#'     ratio and a choice ratio. The choice part is the DM.}
#' }
#'
#' Without `actor`, every transition counts as an independent draw from one
#' network per group. With `actor`, the comparison allows for sequences
#' nested in actors (students, teams, projects): each actor has its own
#' network, scattered around the group network, and the groups are compared
#' on the average actor. How alike the actors are is estimated from the data
#' and reported as an intraclass correlation (ICC); when they are alike the
#' nested and independent results coincide, and when they are not the
#' nested intervals widen to reflect it and heavy users no longer dominate
#' the group network. (Statistically, the nested models are hierarchical and
#' the independent ones pooled.)
#'
#' @details
#' \strong{Pooled relative (DM).} The posterior for the transitions out of
#' state \eqn{i} is \eqn{\mathrm{Dirichlet}(c_i + \alpha)}{Dirichlet(c_i +
#' alpha)}, where \eqn{c_i} are the observed outgoing counts and
#' \eqn{\alpha}{alpha} is `prior`. Each edge probability is marginally Beta;
#' the interval comes from Monte Carlo draws. An edge is flagged when its
#' interval excludes zero and its mean and nearest bound pass
#' `mean_threshold` and `bound_threshold`.
#'
#' \strong{Pooled frequency (Gamma-Poisson).} The rate of \eqn{i \to j}{i -> j}
#' has posterior \eqn{\mathrm{Gamma}(n_{ij} + \alpha, E)}{Gamma(n_ij + alpha, E)},
#' with \eqn{E} the group's exposure and \eqn{\alpha}{alpha} = `prior` (0.5
#' gives the Jeffreys prior for a Poisson rate). Transitions seen in neither
#' network are left out. An edge is flagged when its interval excludes 1, its
#' ratio is beyond `ratio_threshold` (or below its inverse), its nearest bound
#' is beyond `ratio_bound`, and each group has at least `min_count` moves on it.
#'
#' \strong{Hierarchical relative (with `actor`).} Actor \eqn{a}'s moves out of
#' state \eqn{r} are multinomial with the actor's own probabilities, which are
#' Dirichlet around the group probabilities \eqn{\mu_r} with concentration
#' \eqn{\alpha_r}; the ICC is \eqn{1 / (1 + \alpha_r)}. Priors: \eqn{\mu_r}
#' Dirichlet(`prior`), and \eqn{\log \alpha_r \sim N(\log((1 - c) / c),
#' s^2)}{log alpha_r ~ N(log((1 - c) / c), s^2)}, with \eqn{c} = `prior_icc`
#' (default 0.05) and \eqn{s} = `prior_spread` (default 2.5): centred on an
#' ICC of 0.05, and wide enough to reach an ICC near 0.5 or near 0.0004
#' within two spreads.
#'
#' \strong{Hierarchical frequency (with `actor`).} Actor \eqn{a}'s moves out
#' of \eqn{r} are Poisson with the actor's own rate, which is Gamma around the
#' group rate \eqn{\Lambda_r} with shape \eqn{\kappa_r} (a negative binomial
#' once the actor rates are integrated out). Edges combine this volume with
#' the hierarchical DM's choice. Priors: \eqn{\log \Lambda_r \sim N(0, 5^2)},
#' \eqn{\log \kappa_r \sim N(\log 10, 2^2)}.
#'
#' Both hierarchical models are fitted state by state, with the actors' own
#' networks integrated out. The posterior is sampled by
#' sampling-importance-resampling: draws from a multivariate t centred on the
#' posterior mode with the scale of its normal (Laplace) approximation
#' (Tierney & Kadane, 1986) are reweighted to the exact posterior; the t is
#' then moved to the weighted draws' mean and spread, a second set is drawn
#' and reweighted (population Monte Carlo, Cappé et al., 2004), and the draws
#' are resampled by weight (Rubin, 1988). The normal approximation alone is
#' symmetric and misses the skewed posteriors of the ICC and of rarely chosen
#' destinations.
#' A state whose fit did not converge, or whose weighted draws are too few
#' (effective sample size below `draws / 10`, or below 10), is named in a
#' `nestimate_no_converge` warning. A state with fewer than
#' `min_actors` actors that leave it in a group is fitted as independent;
#' `$fallback` lists them.
#'
#' For a `netobject_group`, every pair of groups is compared. For two
#' `net_edge_betweenness` objects (source method `"relative"` only), full
#' transition matrices are drawn from each network's Dirichlet posterior and
#' edge betweenness is recomputed on every draw; `actor` is not available
#' there.
#'
#' @param x The first network: a `netobject` estimated with `"relative"` or
#'   `"frequency"` or one of their aliases, a `netobject_group`, or a
#'   `net_edge_betweenness` object. A bare `cograph_network` is recounted from
#'   the sequences it carries, and used only when they reproduce its weights;
#'   otherwise, and for an `mcml`, an error of class `nestimate_bad_input` is
#'   raised. Both networks must use the same method and hold the same nodes;
#'   any other method raises an error, because the model needs transition
#'   counts. A `tna` model or a `group_tna` (package tna) is first rebuilt as a
#'   network from its own sequences (see [as_netobject()]). For the `print()`
#'   and `plot()` methods: a `net_bayes` or a `net_bayes_group`.
#' @param y The second network, of the same kind as `x`. Default `NULL`:
#'   with a `netobject_group` as `x`, every pair of its groups is compared.
#' @param actor The column identifying the actor each sequence belongs to
#'   (for example `"Actor"`, `"student"` or `"project"`), looked up in the
#'   networks' metadata and then in their sequence data, as in
#'   [permutation()]. Default `NULL`: every transition treated as
#'   independent. With `actor`, the sequences are treated as nested in
#'   actors. The same actor may appear in both networks. A hierarchical fit
#'   that does not converge warns with class `nestimate_no_converge`, naming
#'   the states and the network.
#' @param exposure Frequency networks only: what the counts are a rate of.
#'   `"sequences"` (default) gives moves per sequence; `"transitions"` moves
#'   per move observed (each edge's share of all moves); `"actors"` moves per
#'   actor (needs `actor`); or a numeric vector `c(x, y)` of two positive
#'   exposures, which cannot be combined with `actor`. With `actor`, the
#'   per-actor exposure is the actor's number of sequences (or moves, or 1).
#'   The rate ratios depend on this choice: it decides the question being
#'   asked.
#' @param prior The Dirichlet concentration (relative) or Gamma shape
#'   (frequency) added to every count. Default `0.5`, the Jeffreys prior.
#' @param draws The number of posterior draws behind the credible intervals,
#'   at least 2. Default `10000`.
#' @param ci The mass of the equal-tailed credible interval. Default `0.95`.
#' @param mean_threshold Relative networks: the absolute mean difference an
#'   edge must exceed to be flagged. Default `0.01`.
#' @param bound_threshold Relative networks: the absolute value the interval
#'   bound nearest zero must exceed. Default `0.001`.
#' @param ratio_threshold Frequency networks: the rate ratio an edge must be
#'   beyond (above it, or below its inverse) to be flagged. Default `1.1`.
#' @param ratio_bound Frequency networks: the value the interval bound
#'   nearest 1 must be beyond. Default `1.02`.
#' @param min_count Frequency networks: the fewest moves on an edge in
#'   \emph{each} group for it to be flagged. With very few moves in one group
#'   the ratio is set mostly by the prior; such edges are reported with
#'   `rare = TRUE` and not flagged. Default `5`.
#' @param min_actors With `actor`: the fewest actors leaving a state, in each
#'   group, for that state to be fitted as nested; a state with fewer is
#'   fitted as independent. Default `3`.
#' @param prior_icc,prior_spread With `actor`: the prior on how much the
#'   actors differ. `prior_icc` is the ICC the prior is centred on (a number
#'   between 0 and 1, default `0.05`); `prior_spread` is the standard deviation
#'   of the log concentration around it (default `2.5`). In a simulation
#'   study with ICCs from 0.002 to 0.67 and 10 to 40 actors per group, the
#'   default's intervals at level 0.95 covered the true ICC with
#'   probability 0.91 to 0.99 and the transition-probability differences
#'   with 0.93 to 0.97; a spread of 1.5 (the value before Nestimate 1.3.12)
#'   covered the ICC with 0.37 to 0.99,
#'   missing where actors differ much more or much less than the centre. A
#'   smaller spread suits data where the size of the actor differences is
#'   known; [bayes_sensitivity()] shows whether the flagged edges depend on it,
#'   for example `bayes_sensitivity(fit, prior_spread = c(1.5, 2.5, 4))`.
#' @param seed An integer that makes the draws reproducible; the session's
#'   own random stream is left as it was. Default `NULL`.
#'
#' @return A `net_bayes` object (class
#'   `c("net_bayes", "netdifference", "net_permutation")`; for frequency
#'   networks also `"net_bayes_rate"`), or a `net_bayes_group` for a group
#'   input. It carries the fields of a [permutation()] result, so it is
#'   accepted wherever a `net_permutation` is. Its fields:
#' \describe{
#'   \item{x, y}{The two input networks.}
#'   \item{diff}{Relative: posterior mean difference in transition
#'     probability. Frequency: posterior median log rate ratio (so the
#'     difference verbs and plots read positive as higher in `x`).}
#'   \item{difference_matrix, diff_sig}{`diff`, and `diff` where flagged.}
#'   \item{ci_lower, ci_upper}{Interval bounds on the scale of `diff` (for
#'     frequency networks, of the log rate ratio), so every consumer of a
#'     `net_permutation` reads `diff` and its interval on one scale.}
#'   \item{ratio, ratio_lower, ratio_upper}{Frequency only: the posterior
#'     median rate ratio and its interval.}
#'   \item{p_difference}{The probability of direction \eqn{p_d}: the
#'     posterior share of the difference on its more probable side of no
#'     difference (of 0 for relative networks, of 1 for the rate ratio), so
#'     it lies between 0.5 and 1.}
#'   \item{p_values, p_bayes}{The same matrix: the two-sided Bayesian
#'     p-equivalent \eqn{2(1 - p_d)}. It is not a p-value.}
#'   \item{effect_size}{The posterior mean of the difference (frequency: of
#'     the log rate ratio) over its posterior SD; 0 where that SD is 0.}
#'   \item{prob_x, prob_y}{Relative: posterior mean transition probabilities
#'     (with `actor`, of the average actor). Frequency: posterior mean rates.}
#'   \item{rare}{Frequency only: logical matrix, `TRUE` where either group
#'     has fewer than `min_count` moves on the edge.}
#'   \item{exposure}{Frequency only: a list of `type` (`"sequences"`,
#'     `"transitions"`, `"actors"` or `"numeric"`) and the exposures `x` and
#'     `y` the rates are per.}
#'   \item{volume}{Frequency only: one row per state, with `moves_x` and
#'     `moves_y` (observed moves out of the state), `rate_x` and `rate_y`
#'     (posterior mean rates of leaving it), `ratio`, `ratio_lower` and
#'     `ratio_upper` (posterior median volume ratio `x / y` and its interval),
#'     `p_difference` and `sig` (flagged by the rules of the edges, without
#'     `min_count`). With `actor` it adds `kappa_x` and `kappa_y` (the
#'     posterior mode of the shape of the actors' rates around the group
#'     rate; `NA` for a state fitted as independent) and `dispersion_x` and
#'     `dispersion_y` (the Pearson dispersion ratio of the actors' moves out
#'     of the state against their exposures; near 1 when every actor moves
#'     at the group rate, above 1 when the actors differ).}
#'   \item{sig}{Logical matrix of flagged edges.}
#'   \item{summary}{One row per edge with at least one move in either
#'     network. Relative networks: `from`, `to`, `weight_x` and `weight_y`
#'     (observed transition probabilities), `mean_x` and `mean_y` (posterior
#'     means, `prob_x`, `prob_y`), `count_x` and `count_y` (observed moves),
#'     `diff` (the posterior mean of the difference, that is `mean_x - mean_y`
#'     and not `weight_x - weight_y`), `effect_size`, `ci_lower`, `ci_upper`, `ci_width`, `p_difference`,
#'     `p_value` (the p-equivalent \eqn{2(1 - p_d)}, not a p-value) and
#'     `sig`. Frequency networks: `from`, `to`, `weight_x` and `weight_y`
#'     (observed moves per unit of exposure), `mean_x` and `mean_y`
#'     (posterior mean rates), `count_x`, `count_y`, `ratio`, `ratio_lower`
#'     and `ratio_upper` (rate ratio), `rate_diff`, `rate_diff_lower` and
#'     `rate_diff_upper` (posterior median of rate `x` minus rate `y`, with
#'     its interval), `volume_ratio` (the source state's volume ratio),
#'     `choice_ratio`, `choice_lower`, `choice_upper` and `choice_p_value`
#'     (the choice part of the rate ratio), `diff`, `ci_lower` and
#'     `ci_upper` (log rate ratio), `effect_size`, `p_difference`, `p_value`,
#'     `rare` and `sig`.}
#'   \item{nested, actor, n_actors, fallback, independent}{`nested`
#'     is `TRUE` with `actor`, `FALSE` without. With `actor`: the actor
#'     column, the numbers of actors in `x` and `y`, the states fitted as
#'     independent instead (fewer than `min_actors` actors), and the
#'     independent comparison of the same networks, for reference.}
#'   \item{icc}{With `actor`: one row per state. Relative networks:
#'     `state`, `actors_x` and `actors_y` (actors leaving the state),
#'     `icc_x`, `icc_x_lower`, `icc_x_upper` (posterior median ICC of `x`
#'     and its interval), the same for `y`, and `nested_x`, `nested_y`
#'     (`FALSE` where the state was fitted as independent, its ICC then
#'     `NA`). Frequency networks: `state`, `icc_x` and `icc_y`, the
#'     posterior median ICC of the choice part.}
#'   \item{actor_networks}{With `actor`, relative: each actor's own
#'     transition probabilities (posterior means, partially pooled), as a
#'     list with `x` and `y`, each an actors x states x states array.}
#'   \item{method, iter, alpha, paired, adjust, prior, draws, ci, ...}{The
#'     settings.}
#' }
#'
#' @examples
#' s1 <- data.frame(V1 = c("A","B","C"), V2 = c("B","C","A"))
#' s2 <- data.frame(V1 = c("A","C","B"), V2 = c("C","B","A"))
#' n1 <- build_network(s1, method = "relative")
#' n2 <- build_network(s2, method = "relative")
#' bayes_compare(n1, n2, draws = 200, seed = 1)
#'
#' \donttest{
#' nets <- build_network(group_regulation_long, method = "tna",
#'                       action = "Action", actor = "Actor", time = "Time",
#'                       group = "Achiever")
#' bayes_compare(nets, seed = 1)                    # independent
#' bayes_compare(nets, actor = "Group", seed = 1)   # nested in teams
#' }
#'
#' @references
#' Johnston, L. & Jendoubi, T. (2026). How Delivery Mode Reshapes Resource
#' Engagement: A Bayesian Differential Network Analysis. TNA Workshop 2026.
#'
#' Cappé, O., Guillin, A., Marin, J.-M., & Robert, C. P. (2004). Population
#' Monte Carlo. \emph{Journal of Computational and Graphical Statistics},
#' 13(4), 907-929.
#'
#' Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A., &
#' Rubin, D. B. (2013). \emph{Bayesian Data Analysis} (3rd ed.). CRC Press.
#'
#' Jeffreys, H. (1946). An invariant form for the prior probability in
#' estimation problems. \emph{Proceedings of the Royal Society of London A},
#' 186(1007), 453-461.
#'
#' Rubin, D. B. (1988). Using the SIR algorithm to simulate posterior
#' distributions. In J. M. Bernardo, M. H. DeGroot, D. V. Lindley, & A. F. M.
#' Smith (Eds.), \emph{Bayesian Statistics 3} (pp. 395-402). Oxford University
#' Press.
#'
#' Tierney, L., & Kadane, J. B. (1986). Accurate approximations for posterior
#' moments and marginal densities. \emph{Journal of the American Statistical
#' Association}, 81(393), 82-86.
#'
#' @seealso \code{\link{permutation}} for the frequentist complement;
#'   \code{\link{bayes_cooccurrence}} for co-occurrence networks;
#'   \code{\link{bayes_certainty}} for single-network posterior edge intervals;
#'   \code{\link{build_network}}
#' @importFrom stats rbeta rgamma rnorm quantile optim optimHess dnbinom dnorm median sd
#' @export
bayes_compare <- function(x, y = NULL,
                          actor = NULL,
                          exposure = "sequences",
                          prior = 0.5,
                          draws = 10000L,
                          ci = 0.95,
                          mean_threshold = 0.01,
                          bound_threshold = 0.001,
                          ratio_threshold = 1.1,
                          ratio_bound = 1.02,
                          min_count = 5L,
                          min_actors = 3L,
                          seed = NULL,
                          prior_icc = 0.05,
                          prior_spread = 2.5) {
  # a tna model or group_tna is rebuilt as a Nestimate network (R/tna_input.R)
  x <- .tna_input(x, "bayes_compare()", need_data = TRUE, actor = actor)
  if (!is.null(y)) y <- .tna_input(y, "bayes_compare()", need_data = TRUE, actor = actor)
  .refuse_shaped_network(x, "bayes_compare()")
  if (!is.null(y)) .refuse_shaped_network(y, "bayes_compare()")

  if (inherits(x, "mcml") || inherits(y, "mcml")) {
    .stop_mcml_input("bayes_compare()", "compares two transition networks")
  }

  pass <- function(a, b) {
    bayes_compare(a, b, actor = actor, exposure = exposure, prior = prior,
                  draws = draws, ci = ci, mean_threshold = mean_threshold,
                  bound_threshold = bound_threshold,
                  ratio_threshold = ratio_threshold, ratio_bound = ratio_bound,
                  min_count = min_count, min_actors = min_actors,
                  prior_icc = prior_icc, prior_spread = prior_spread, seed = seed)
  }

  # ---- Single netobject_group: all-pairs comparisons ----
  if (inherits(x, "netobject_group") && is.null(y)) {
    grp_names <- names(x)
    if (length(grp_names) < 2L) {
      stop(errorCondition(
        "Need at least 2 groups for pairwise Bayesian comparison.",
        class = "nestimate_bad_input", call = NULL))
    }
    pairs <- utils::combn(length(grp_names), 2L)
    results <- lapply(seq_len(ncol(pairs)), function(k) {
      pass(x[[pairs[1L, k]]], x[[pairs[2L, k]]])
    })
    names(results) <- vapply(seq_len(ncol(pairs)), function(k) {
      paste(grp_names[pairs[1L, k]], "vs", grp_names[pairs[2L, k]])
    }, character(1))
    class(results) <- c("net_bayes_group", "list")
    return(results)
  }

  # ---- Two netobject_groups: compare each matching element ----
  if (inherits(x, "netobject_group") && inherits(y, "netobject_group")) {
    common <- intersect(names(x), names(y))
    if (length(common) == 0L) {
      stop(errorCondition("No matching group names between x and y.",
        class = "nestimate_bad_input", call = NULL))
    }
    results <- lapply(common, function(nm) pass(x[[nm]], y[[nm]]))
    names(results) <- common
    class(results) <- c("net_bayes_group", "list")
    return(results)
  }

  # ---- Coerce cograph_network inputs ----
  if (inherits(x, "cograph_network")) x <- .as_netobject(x)
  if (inherits(y, "cograph_network")) y <- .as_netobject(y)

  # ---- Edge-betweenness dispatch: posterior draws of the source networks ----
  if (inherits(x, "net_edge_betweenness") ||
      inherits(y, "net_edge_betweenness")) {
    if (!is.null(actor)) {
      stop(errorCondition(
        "`actor` is not available for edge-betweenness networks.",
        class = "nestimate_actor_unsupported", call = NULL))
    }
    return(.bayes_compare_edge_betweenness(
      x = x, y = y, prior = prior, draws = draws, ci = ci,
      mean_threshold = mean_threshold, bound_threshold = bound_threshold,
      seed = seed
    ))
  }

  # ---- Input validation ----
  .assert(
    "`x` and `y` must be netobjects (from build_network())" =
      inherits(x, "netobject") && inherits(y, "netobject"),
    "`prior` must be a single positive number" =
      is.numeric(prior) && length(prior) == 1L && prior > 0,
    "`draws` must be a single number >= 2" =
      is.numeric(draws) && length(draws) == 1L && draws >= 2,
    "`ci` must be a single number in (0, 1)" =
      is.numeric(ci) && length(ci) == 1L && ci > 0 && ci < 1,
    "`mean_threshold` must be a single number" =
      is.numeric(mean_threshold) && length(mean_threshold) == 1L,
    "`bound_threshold` must be a single number" =
      is.numeric(bound_threshold) && length(bound_threshold) == 1L,
    "`ratio_threshold` must be a single number >= 1" =
      is.numeric(ratio_threshold) && length(ratio_threshold) == 1L && ratio_threshold >= 1,
    "`ratio_bound` must be a single number >= 1" =
      is.numeric(ratio_bound) && length(ratio_bound) == 1L && ratio_bound >= 1,
    "`min_count` must be a single number >= 0" =
      is.numeric(min_count) && length(min_count) == 1L && min_count >= 0,
    "`min_actors` must be a single number >= 2" =
      is.numeric(min_actors) && length(min_actors) == 1L && min_actors >= 2,
    "`prior_icc` must be a single number between 0 and 1" =
      is.numeric(prior_icc) && length(prior_icc) == 1L && is.finite(prior_icc) &&
      prior_icc > 0 && prior_icc < 1,
    "`prior_spread` must be a single positive number" =
      is.numeric(prior_spread) && length(prior_spread) == 1L && is.finite(prior_spread) &&
      prior_spread > 0,
    "`actor` must be NULL or a single column name" =
      is.null(actor) || (is.character(actor) && length(actor) == 1L)
  )
  draws <- as.integer(draws)

  method_x <- .resolve_method_alias(x$method)
  method_y <- .resolve_method_alias(y$method)
  if (method_x != method_y) {
    stop(errorCondition(paste0("Methods must match: x uses '", x$method,
         "', y uses '", y$method, "'."),
      class = "nestimate_bad_input", call = NULL))
  }
  if (!method_x %in% c("relative", "frequency")) {
    stop(errorCondition(
      paste0(
        "bayes_compare() requires a transition-count method ",
        "(\"relative\" or \"frequency\"); got '",
        x$method,
        "'. Its models need integer transition counts. ",
        "For co-occurrence networks use bayes_cooccurrence()."),
      class = "nestimate_bad_input", call = NULL))
  }
  x$frequency_matrix <- .network_transition_counts(x, "bayes_compare()")
  y$frequency_matrix <- .network_transition_counts(y, "bayes_compare()")
  if (!setequal(x$nodes$label, y$nodes$label)) {
    stop(errorCondition("Nodes must be the same in both networks.",
      class = "nestimate_bad_input", call = NULL))
  }

  if (!is.null(seed)) {
    .assert("`seed` must be NULL or a single number" =
              is.numeric(seed) && length(seed) == 1L)
    .local_seed(seed)
  }

  settings <- list(prior = prior, draws = draws, ci = ci,
                   mean_threshold = mean_threshold,
                   bound_threshold = bound_threshold,
                   ratio_threshold = ratio_threshold, ratio_bound = ratio_bound,
                   min_count = min_count, min_actors = min_actors,
                   prior_icc = prior_icc, prior_spread = prior_spread)

  if (identical(method_x, "frequency")) {
    return(.bayes_compare_rates(x, y, actor = actor, exposure = exposure,
                                settings = settings))
  }
  if (!is.null(actor)) {
    return(.bayes_compare_hier_relative(x, y, actor = actor,
                                        settings = settings))
  }

  # ---- Pooled relative: the Dirichlet-Multinomial ----
  # ---- Align count matrices on a common node order ----
  nodes <- x$nodes$label
  count_x <- x$frequency_matrix[nodes, nodes, drop = FALSE]
  count_y <- y$frequency_matrix[nodes, nodes, drop = FALSE]
  k <- length(nodes)

  # ---- Posterior parameters (Dirichlet per source row) ----
  alpha_x <- count_x + prior
  alpha_y <- count_y + prior
  rowA_x <- matrix(rowSums(alpha_x), k, k)   # row-constant concentration sums
  rowA_y <- matrix(rowSums(alpha_y), k, k)

  # Posterior mean transition probabilities (closed form)
  prob_x <- alpha_x / rowA_x
  prob_y <- alpha_y / rowA_y
  diff_mat <- prob_x - prob_y

  # ---- Credible interval via Monte Carlo on Beta marginals ----
  # Each edge (i, j): p ~ Beta(alpha_ij, rowSum_i - alpha_ij)
  res <- .bayes_beta_ci(alpha_x, rowA_x - alpha_x,
                        alpha_y, rowA_y - alpha_y,
                        draws = draws, ci = ci, k = k)
  ci_lower <- res$lower
  ci_upper <- res$upper
  pd       <- res$pd          # probability of direction in [0.5, 1]
  p_bayes  <- 2 * (1 - pd)    # two-sided Bayesian p-equivalent

  # ---- Significance: CI excludes zero, magnitude + nearest bound large ----
  ci_excl <- (ci_lower > 0) | (ci_upper < 0)
  nearest <- pmin(abs(ci_lower), abs(ci_upper))
  sig <- ci_excl &
    (abs(diff_mat) > mean_threshold) &
    (nearest > bound_threshold)

  # ---- Permutation-format fields (so net_bayes is a net_permutation drop-in) ----
  # Cohen's-d-style effect size: posterior mean diff over its posterior sd.
  perm_sd <- res$sd
  perm_sd[perm_sd == 0] <- NA_real_
  effect_size <- diff_mat / perm_sd
  effect_size[is.na(effect_size)] <- 0
  diff_sig <- diff_mat * sig

  # ---- Long-format summary (permutation columns + Bayesian extras) ----
  summary_df <- .build_bayes_summary(
    diff_mat = diff_mat, ci_lower = ci_lower, ci_upper = ci_upper,
    prob_x = prob_x, prob_y = prob_y, count_x = count_x, count_y = count_y,
    effect_size = effect_size, pd = pd, p_bayes = p_bayes,
    sig = sig, nodes = nodes
  )

  result <- list(
    x               = x,
    y               = y,
    diff            = diff_mat,
    difference_matrix = diff_mat,
    diff_sig        = diff_sig,
    p_values        = p_bayes,
    effect_size     = effect_size,
    ci_lower        = ci_lower,
    ci_upper        = ci_upper,
    p_difference    = pd,
    p_bayes         = p_bayes,
    prob_x          = prob_x,
    prob_y          = prob_y,
    sig             = sig,
    summary         = summary_df,
    method          = method_x,
    nested          = FALSE,
    iter            = draws,
    alpha           = 1 - ci,
    paired          = FALSE,
    adjust          = "none",
    prior           = prior,
    draws           = draws,
    ci              = ci,
    mean_threshold  = mean_threshold,
    bound_threshold = bound_threshold,
    meta            = list(splot = list(renderer = "permutation"))
  )
  class(result) <- c("net_bayes", "netdifference", "net_permutation")
  .declare_source_fill(result, x)
}


#' Bayesian comparison of two edge-betweenness networks
#'
#' Edge betweenness is a nonlinear function of the whole transition matrix,
#' so per-edge Beta marginals do not apply. Instead: draw full transition
#' matrices from each group's row-wise Dirichlet posterior, recompute edge
#' betweenness on every draw (the Bayesian analogue of the permutation
#' dispatch, which recomputes it on every shuffle), and summarise the
#' posterior of \code{EB(x) - EB(y)} per edge.
#' @noRd
.bayes_compare_edge_betweenness <- function(x, y, prior, draws, ci,
                                            mean_threshold, bound_threshold,
                                            seed) {
  if (!inherits(x, "net_edge_betweenness") ||
      !inherits(y, "net_edge_betweenness")) {
    stop(errorCondition("Both x and y must be net_edge_betweenness objects.",
      class = "nestimate_bad_input", call = NULL))
  }
  .assert(
    "`prior` must be a single positive number" =
      is.numeric(prior) && length(prior) == 1L && prior > 0,
    "`draws` must be a single number >= 2" =
      is.numeric(draws) && length(draws) == 1L && draws >= 2,
    "`ci` must be a single number in (0, 1)" =
      is.numeric(ci) && length(ci) == 1L && ci > 0 && ci < 1,
    "`mean_threshold` must be a single number" =
      is.numeric(mean_threshold) && length(mean_threshold) == 1L,
    "`bound_threshold` must be a single number" =
      is.numeric(bound_threshold) && length(bound_threshold) == 1L
  )
  draws <- as.integer(draws)

  x_src <- .edge_betweenness_source_net(x)
  y_src <- .edge_betweenness_source_net(y)
  method <- .resolve_method_alias(x_src$method)
  y_method <- .resolve_method_alias(y_src$method)
  if (method != y_method) {
    stop(errorCondition(paste0("Source methods must match: x uses '", method,
         "', y uses '", y_method, "'."),
      class = "nestimate_bad_input", call = NULL))
  }
  if (method != "relative") {
    stop(errorCondition(
      paste0(
        "Bayesian edge-betweenness comparison requires source method ",
        "\"relative\": the Dirichlet posterior models the transition ",
        "probability rows that the betweenness is computed on; got '",
        method,
        "'."),
      class = "nestimate_bad_input", call = NULL))
  }
  invert <- isTRUE(x$edge_betweenness$invert)
  if (!identical(isTRUE(y$edge_betweenness$invert), invert)) {
    stop(errorCondition(
      "x and y must use the same edge-betweenness `invert` setting.",
      class = "nestimate_bad_input", call = NULL))
  }
  if (is.null(x$frequency_matrix) || is.null(y$frequency_matrix)) {
    stop(errorCondition(
      paste0(
        "Transition counts ($frequency_matrix) not found. ",
        "Recreate with net_edge_betweenness(build_network(...))."),
      class = "nestimate_bad_input", call = NULL))
  }
  if (!setequal(x$nodes$label, y$nodes$label)) {
    stop(errorCondition("Nodes must be the same in both networks.",
      class = "nestimate_bad_input", call = NULL))
  }

  if (!is.null(seed)) {
    .assert("`seed` must be NULL or a single number" =
              is.numeric(seed) && length(seed) == 1L)
    .local_seed(seed)
  }

  nodes <- x$nodes$label
  count_x <- x$frequency_matrix[nodes, nodes, drop = FALSE]
  count_y <- y$frequency_matrix[nodes, nodes, drop = FALSE]
  k <- length(nodes)
  nbins <- k * k
  dn <- list(nodes, nodes)

  alpha_x <- count_x + prior
  alpha_y <- count_y + prior

  # ---- Posterior draws: Dirichlet rows -> edge betweenness per draw ----
  samp <- vapply(seq_len(draws), function(d) {
    px <- .dirichlet_rows(alpha_x)
    py <- .dirichlet_rows(alpha_y)
    ex <- as.vector(.edge_betweenness(px, invert = invert))
    ey <- as.vector(.edge_betweenness(py, invert = invert))
    c(ex - ey, ex, ey)
  }, numeric(3L * nbins))
  diff_draws <- samp[seq_len(nbins), , drop = FALSE]
  eb_x_mean <- matrix(rowMeans(samp[nbins + seq_len(nbins), , drop = FALSE]),
                      k, k, dimnames = dn)
  eb_y_mean <- matrix(rowMeans(samp[2L * nbins + seq_len(nbins), , drop = FALSE]),
                      k, k, dimnames = dn)

  # ---- Posterior summaries (same rules as the transition path) ----
  diff_mat <- matrix(rowMeans(diff_draws), k, k, dimnames = dn)
  probs <- c((1 - ci) / 2, 1 - (1 - ci) / 2)
  qs <- apply(diff_draws, 1L, stats::quantile, probs = probs, names = FALSE)
  ci_lower <- matrix(qs[1L, ], k, k, dimnames = dn)
  ci_upper <- matrix(qs[2L, ], k, k, dimnames = dn)
  prop_pos <- rowMeans(diff_draws > 0)
  pd <- matrix(pmax(prop_pos, 1 - prop_pos), k, k, dimnames = dn)
  p_bayes <- 2 * (1 - pd)
  sd_d <- sqrt(pmax(rowMeans(diff_draws^2) - rowMeans(diff_draws)^2, 0))
  perm_sd <- matrix(sd_d, k, k, dimnames = dn)

  ci_excl <- (ci_lower > 0) | (ci_upper < 0)
  nearest <- pmin(abs(ci_lower), abs(ci_upper))
  sig <- ci_excl &
    (abs(diff_mat) > mean_threshold) &
    (nearest > bound_threshold)

  perm_sd[perm_sd == 0] <- NA_real_
  effect_size <- diff_mat / perm_sd
  effect_size[is.na(effect_size)] <- 0
  diff_sig <- diff_mat * sig

  summary_df <- .build_bayes_summary(
    diff_mat = diff_mat, ci_lower = ci_lower, ci_upper = ci_upper,
    prob_x = eb_x_mean, prob_y = eb_y_mean,
    count_x = count_x, count_y = count_y,
    effect_size = effect_size, pd = pd, p_bayes = p_bayes,
    sig = sig, nodes = nodes
  )

  result <- list(
    x               = x,
    y               = y,
    diff            = diff_mat,
    difference_matrix = diff_mat,
    diff_sig        = diff_sig,
    p_values        = p_bayes,
    effect_size     = effect_size,
    ci_lower        = ci_lower,
    ci_upper        = ci_upper,
    p_difference    = pd,
    p_bayes         = p_bayes,
    prob_x          = eb_x_mean,
    prob_y          = eb_y_mean,
    observed_diff   = x$weights - y$weights[nodes, nodes],
    sig             = sig,
    summary         = summary_df,
    method          = "edge_betweenness",
    source_method   = method,
    edge_betweenness = list(invert = invert, source_method = method),
    iter            = draws,
    alpha           = 1 - ci,
    paired          = FALSE,
    adjust          = "none",
    prior           = prior,
    draws           = draws,
    ci              = ci,
    mean_threshold  = mean_threshold,
    bound_threshold = bound_threshold,
    meta            = list(splot = list(renderer = "permutation"))
  )
  class(result) <- c("net_bayes", "netdifference", "net_permutation")
  .declare_source_fill(result, x)
}


#' Row-wise Dirichlet draw of a transition matrix
#'
#' One sample of the full transition matrix: each row i is drawn from
#' Dirichlet(\code{alpha[i, ]}) via normalised Gamma variates.
#' @noRd
.dirichlet_rows <- function(alpha) {
  g <- matrix(stats::rgamma(length(alpha), shape = alpha),
              nrow(alpha), ncol(alpha), dimnames = dimnames(alpha))
  g / rowSums(g)
}


#' Monte Carlo credible interval for differences of two Beta fields
#'
#' Draws \code{draws} samples per edge from each group's Beta marginal and
#' returns per-edge quantiles of the difference plus the probability of
#' direction. Vectorised: a single \code{rbeta} call fills an
#' (edges x draws) matrix per group.
#' @noRd
.bayes_beta_ci <- function(s1_x, s2_x, s1_y, s2_y, draws, ci, k) {
  nbins <- k * k
  a_x <- as.vector(s1_x); b_x <- as.vector(s2_x)
  a_y <- as.vector(s1_y); b_y <- as.vector(s2_y)

  samp_x <- matrix(stats::rbeta(nbins * draws, rep(a_x, draws), rep(b_x, draws)),
                   nrow = nbins, ncol = draws)
  samp_y <- matrix(stats::rbeta(nbins * draws, rep(a_y, draws), rep(b_y, draws)),
                   nrow = nbins, ncol = draws)
  diff_draws <- samp_x - samp_y

  probs <- c((1 - ci) / 2, 1 - (1 - ci) / 2)
  qs <- apply(diff_draws, 1L, stats::quantile, probs = probs, names = FALSE)

  # Probability of direction: share of posterior mass on the dominant side.
  prop_pos <- rowMeans(diff_draws > 0)
  pd <- pmax(prop_pos, 1 - prop_pos)

  # Posterior sd of the difference (for the permutation-style effect size).
  mean_d <- rowMeans(diff_draws)
  sd_d <- sqrt(pmax(rowMeans(diff_draws^2) - mean_d^2, 0))

  dn <- dimnames(s1_x)
  list(
    lower = matrix(qs[1L, ], k, k, dimnames = dn),
    upper = matrix(qs[2L, ], k, k, dimnames = dn),
    pd    = matrix(pd, k, k, dimnames = dn),
    sd    = matrix(sd_d, k, k, dimnames = dn)
  )
}


#' Observed transition probabilities of a count matrix: each row divided by
#' its total, 0 for a row with no transitions.
#' @noRd
.bc_observed <- function(counts) {
  tot <- rowSums(counts)
  counts / ifelse(tot > 0, tot, 1)
}

#' Build long-format summary for net_bayes
#'
#' Columns are a superset of \code{summary.net_permutation}: it carries
#' \code{from, to, weight_x, weight_y, diff, effect_size, p_value, sig}
#' (the permutation columns, so a net_bayes summary is a drop-in; the weights
#' are the observed transition probabilities, as in permutation()) plus the
#' Bayesian extras \code{mean_x, mean_y, count_x, count_y, ci_lower,
#' ci_upper, ci_width, p_difference}.
#' @noRd
.build_bayes_summary <- function(diff_mat, ci_lower, ci_upper,
                                 prob_x, prob_y, count_x, count_y,
                                 effect_size, pd, p_bayes, sig, nodes) {
  n <- length(nodes)
  dt <- data.table::data.table(
    from        = rep(nodes, each = n),
    to          = rep(nodes, times = n),
    weight_x    = as.vector(t(.bc_observed(count_x))),
    weight_y    = as.vector(t(.bc_observed(count_y))),
    mean_x      = as.vector(t(prob_x)),
    mean_y      = as.vector(t(prob_y)),
    count_x     = as.vector(t(count_x)),
    count_y     = as.vector(t(count_y)),
    diff        = as.vector(t(diff_mat)),
    effect_size = as.vector(t(effect_size)),
    ci_lower    = as.vector(t(ci_lower)),
    ci_upper    = as.vector(t(ci_upper)),
    ci_width    = as.vector(t(ci_upper - ci_lower)),
    p_difference = as.vector(t(pd)),
    p_value     = as.vector(t(p_bayes)),
    sig         = as.vector(t(sig))
  )
  # Keep directed edges observed in at least one network
  dt <- dt[count_x > 0 | count_y > 0]
  as.data.frame(dt)
}



# ---- S3 Methods ----

#' @rdname bayes_compare
#' @param ... For `plot()` with `type = "network"`: further arguments for
#'   `cograph::splot()` when cograph is installed. Otherwise ignored.
#' @param object For `summary()`: a `net_bayes` or `net_bayes_group`.
#' @param what For `summary()`: `"edges"` (default), `"volume"` (frequency
#'   networks: one row per state) or `"icc"` (with `actor`: one row per
#'   state).
#' @param type For `plot()`: `"network"` (default) draws the difference
#'   network with `cograph::splot()`; `"split"` (frequency networks) draws it
#'   as three networks side by side: volume on the nodes, choice on the
#'   edges, and the rate ratio, their product.
#' @param significant_only For `plot()`: whether to draw only the flagged
#'   edges. Default `TRUE`.
#' @param title For `plot()`: the plot title. Default `NULL`, a title naming
#'   the comparison.
#' @param state_colors For `plot()`: colours for the states, a named vector
#'   as in [set_state_colors()]. Default `NULL`: the colours of the network
#'   `x`, so each state is drawn as in every other figure. Changes this
#'   figure only.
#' @return For the `print()` methods: the input, invisibly. For `summary()`:
#'   the per-edge data frame described under the `summary` field (with
#'   `what = "volume"` or `"icc"`, those tables); for a `net_bayes_group`,
#'   the tables of every comparison stacked, with a `comparison` column
#'   first. For `plot()` with `type = "network"` (the default) or `"split"`:
#'   with cograph installed, it draws the difference network with
#'   `cograph::splot()`, each edge labelled with its estimate and credible
#'   interval, blue (`#4A6FE3`) where `x` is higher and red (`#D33F6A`) where
#'   `y` is (`edge_positive_color` and `edge_negative_color` change them),
#'   with the nodes in the states' own colours ([state_colors()]). For
#'   frequency networks, a state whose volume ratio is flagged shows its
#'   volume ratio (`x / y`) under its name. It
#'   returns the `cograph_network` invisibly; without cograph, it returns
#'   a `ggplot` chord diagram in which colour gives the direction of the
#'   difference and width its size. For a `net_bayes_group`, `plot()` draws every comparison in
#'   turn, each titled with its name, and returns their results in a list
#'   named by comparison, invisibly; a group of one comparison returns that
#'   comparison's result.
#' @export
print.net_bayes <- function(x, ...) {
  rate <- inherits(x, "net_bayes_rate")
  method_labels <- c(
    relative  = "Transition Network (relative probabilities)",
    frequency = "Transition Network (frequency counts)",
    edge_betweenness = "Edge-Betweenness Network"
  )
  label <- if (x$method %in% names(method_labels)) {
    method_labels[[x$method]]
  } else {
    sprintf("Network (method: %s)", x$method)
  }
  hier <- .bc_is_nested(x)
  model <- if (rate) {
    if (hier) "Bayesian Rate Comparison, nested in actors"
    else "Bayesian Rate Comparison (Gamma-Poisson)"
  } else if (hier) {
    "Bayesian Dirichlet-Multinomial Comparison, nested in actors"
  } else {
    "Bayesian Dirichlet-Multinomial Comparison"
  }
  cat(model, ": ", label, "\n", sep = "")
  if (rate) {
    ex <- x$exposure
    cat(sprintf("  Prior: Gamma(%.2f)  |  Draws: %d  |  CI: %d%%  |  Exposure: %s (x %s, y %s)\n",
                x$prior, x$draws, round(x$ci * 100), ex$type,
                format(signif(ex$x, 4)), format(signif(ex$y, 4))))
    cat(sprintf("  Thresholds: ratio beyond %.2f, nearest CI bound beyond %.2f, at least %d moves in each group\n",
                x$ratio_threshold, x$ratio_bound, as.integer(x$min_count)))
  } else {
    cat(sprintf("  Prior: Dirichlet(%.2f)  |  Draws: %d  |  CI: %d%%\n",
                x$prior, x$draws, round(x$ci * 100)))
    cat(sprintf("  Thresholds: |mean diff| > %.3f, nearest CI bound > %.3f\n",
                x$mean_threshold, x$bound_threshold))
  }
  if (hier) {
    # a result saved before 1.3.12 holds no prior fields; its prior was ICC 1/21, spread 1.5
    cat(sprintf("  Nested in: %s (%d in x, %d in y)  |  Actor prior: ICC %g, spread %g\n", x$actor,
                x$n_actors[["x"]], x$n_actors[["y"]], x$prior_icc %||% round(1 / 21, 4),
                x$prior_spread %||% 1.5))
    icc <- c(x$icc$icc_x, x$icc$icc_y)
    if (any(!is.na(icc))) {
      cat(sprintf("  ICC (share of variation in next steps between actors): %.3f to %.3f over states\n",
                  min(icc, na.rm = TRUE), max(icc, na.rm = TRUE)))
    }
    fb <- unique(c(x$fallback$x, x$fallback$y))
    if (length(fb)) {
      cat(sprintf("  States fitted without nesting (fewer than %d actors): %s\n",
                  as.integer(x$min_actors), paste(fb, collapse = ", ")))
    }
  }
  n_sig <- sum(x$summary$sig)
  n_total <- nrow(x$summary)
  cat(sprintf("  Nodes: %d  |  Edges compared: %d  |  Flagged: %d",
              x$x$n_nodes, n_total, n_sig))
  if (rate) cat(sprintf("  |  Rare (below minimum count): %d", sum(x$summary$rare)))
  cat("\n")
  if (rate) {
    cat(sprintf("  States flagged for volume: %d of %d\n",
                sum(x$volume$sig, na.rm = TRUE), nrow(x$volume)))
  }
  if (hier && !is.null(.bc_independent(x))) {
    cat(sprintf("  Without nesting (every sequence independent): %d flagged\n",
                sum(.bc_independent(x)$summary$sig)))
  }
  invisible(x)
}


#' @rdname bayes_compare
#' @export
summary.net_bayes <- function(object, what = c("edges", "volume", "icc"), ...) {
  what <- match.arg(what)
  switch(what,
         edges = object$summary,
         volume = {
           if (is.null(object$volume)) {
             stop(errorCondition("Volume is available for frequency networks only.",
               class = "nestimate_bad_input", call = NULL))
           }
           object$volume
         },
         icc = {
           if (is.null(object$icc)) {
             stop(errorCondition("The ICC is available with `actor` only.",
               class = "nestimate_bad_input", call = NULL))
           }
           object$icc
         })
}


#' @rdname bayes_compare
#' @export
plot.net_bayes <- function(x, type = c("network", "split"),
                           significant_only = TRUE, title = NULL,
                           state_colors = NULL, ...) {
  type <- match.arg(type)
  rate <- inherits(x, "net_bayes_rate")
  if (identical(type, "split")) {
    if (!rate) {
      stop(errorCondition("`type = \"split\"` is for frequency networks.",
        class = "nestimate_bad_input", call = NULL))
    }
    return(.bc_plot_split(x, significant_only = significant_only,
                          state_colors = state_colors, ...))
  }

  if (requireNamespace("cograph", quietly = TRUE)) {
    args <- list(...)
    # nodes are states: the colours they have in every other figure (the
    # network's palette, declared on the result); `state_colors` changes them
    # for this figure only
    if (is.null(args[["node_fill"]]) && !is.null(state_colors)) {
      args[["node_fill"]] <- .bc_state_fill(x$x, rownames(x$diff), state_colors)
      if (is.null(args[["label_color"]])) args[["label_color"]] <- .label_contrast(args[["node_fill"]])
    }
    # the labels print three decimals, so the weights keep three; a rate plot
    # labels its edges with ratios and keeps two
    if (!rate && is.null(args[["weight_digits"]])) args[["weight_digits"]] <- 3L
    weights_display <- if (isTRUE(significant_only)) x$diff_sig else x$diff
    weights_display <- round(weights_display, args[["weight_digits"]] %||% 2)
    directed <- if (!is.null(x$x$directed)) isTRUE(x$x$directed) else TRUE
    edge_pos <- if (directed) {
      which(weights_display != 0, arr.ind = TRUE)
    } else {
      which(weights_display != 0 & upper.tri(weights_display), arr.ind = TRUE)
    }
    if (nrow(edge_pos) == 0L) {
      stop(errorCondition(paste0("No edges to plot",
           if (significant_only) " (none flagged; try significant_only = FALSE)"
           else "", "."),
        class = "nestimate_bad_input", call = NULL))
    }
    if (is.null(args[["title_size"]])) args[["title_size"]] <- 0.82
    args[["show_nonsig"]] <- !isTRUE(significant_only)
    # the package's difference colours: blue where x is higher, red where y is
    if (is.null(args[["edge_positive_color"]])) args[["edge_positive_color"]] <- "#4A6FE3"
    if (is.null(args[["edge_negative_color"]])) args[["edge_negative_color"]] <- "#D33F6A"

    if (rate) {
      # Edges drawn on the log scale (symmetric for higher and lower), labelled
      # with the rate ratio and its interval. A state whose volume differs
      # credibly shows its volume ratio under its name.
      lab <- .bc_edge_labels(x$ratio[edge_pos], x$ratio_lower[edge_pos],
                             x$ratio_upper[edge_pos], x$p_values[edge_pos])
      if (is.null(args[["edge_labels"]])) args[["edge_labels"]] <- lab
      if (is.null(args[["edge_label_size"]])) args[["edge_label_size"]] <- 0.36
      if (is.null(args[["labels"]])) {
        args[["labels"]] <- .bc_node_labels(rownames(x$diff), x$volume)
      }
      if (is.null(args[["title"]])) {
        args[["title"]] <- title %||%
          if (.bc_is_nested(x)) paste0("Rate ratio (x / y), nested in ", x$actor) else "Rate ratio (x / y)"
      }
      obj <- x
      obj$diff <- x$diff; obj$diff_sig <- x$diff_sig
      return(do.call(cograph::splot, c(list(x = obj), args)))
    }

    # room beside the outer nodes for the interval labels of their loops
    if (is.null(args[["layout_margin"]])) args[["layout_margin"]] <- 0.3
    if (is.null(args[["edge_ci_lower"]])) args[["edge_ci_lower"]] <- x$ci_lower[edge_pos]
    if (is.null(args[["edge_ci_upper"]])) args[["edge_ci_upper"]] <- x$ci_upper[edge_pos]
    if (is.null(args[["edge_ci"]])) {
      args[["edge_ci"]] <- pmax(args[["edge_ci_upper"]] - args[["edge_ci_lower"]], 0)
    }
    if (is.null(args[["edge_label_template"]]) && is.null(args[["edge_label_style"]])) {
      args[["edge_label_template"]] <- "{est} {stars}\n[{low}, {up}]"
    }
    if (is.null(args[["edge_label_oneline"]])) args[["edge_label_oneline"]] <- FALSE
    if (is.null(args[["edge_label_digits"]])) args[["edge_label_digits"]] <- 3L
    if (is.null(args[["edge_label_leading_zero"]])) {
      args[["edge_label_leading_zero"]] <- FALSE
    }
    if (is.null(args[["edge_label_stars"]])) args[["edge_label_stars"]] <- TRUE
    if (is.null(args[["edge_label_size"]])) args[["edge_label_size"]] <- 0.36
    if (is.null(args[["edge_ci_alpha"]])) args[["edge_ci_alpha"]] <- 0.10
    if (is.null(args[["edge_ci_scale"]])) args[["edge_ci_scale"]] <- 1.0
    if (is.null(args[["edge_ci_style"]])) args[["edge_ci_style"]] <- 1
    if (is.null(args[["title"]])) {
      args[["title"]] <- title %||% if (.bc_is_nested(x)) {
        paste0("Bayesian network difference, nested in ", x$actor)
      } else {
        "Bayesian network difference"
      }
    }
    return(do.call(cograph::splot, c(list(x = x), args)))
  }

  ed <- x$summary
  if (significant_only) ed <- ed[ed$sig, , drop = FALSE]
  if (nrow(ed) == 0L) {
    stop(errorCondition(paste0("No edges to plot",
         if (significant_only) " (none flagged; try significant_only = FALSE)"
         else "", "."),
      class = "nestimate_bad_input", call = NULL))
  }
  ed$signed <- ed$diff
  ed$value  <- abs(ed$diff)
  if (is.null(title)) {
    title <- if (rate) "Differential frequency network (log rate ratio)" else
      "Differential transition network (posterior mean difference)"
  }
  .magdiff_circular(ed, value_col = "signed", abs_col = "value", title = title)
}


#' @rdname bayes_compare
#' @export
print.net_bayes_group <- function(x, ...) {
  first <- x[[1L]]
  model <- if (inherits(first, "net_bayes_rate")) "Bayesian Rate Comparison" else
    "Bayesian Dirichlet-Multinomial Comparison"
  if (.bc_is_nested(first)) model <- paste0(model, ", nested in ", first$actor)
  cat("Grouped", model, "\n")
  cat("Comparisons:", paste(names(x), collapse = ", "), "\n")
  for (nm in names(x)) {
    cat(sprintf("  %s: %d of %d edges flagged\n", nm,
                sum(x[[nm]]$summary$sig), nrow(x[[nm]]$summary)))
  }
  cat("Use summary() for combined edge-level results.\n")
  invisible(x)
}


#' @rdname bayes_compare
#' @export
plot.net_bayes_group <- function(x, significant_only = TRUE, title = NULL,
                                 ...) {
  draw <- function(comparison, name) {
    plot.net_bayes(comparison, significant_only = significant_only,
                   title = title %||% name, ...)
  }
  if (length(x) == 1L) return(draw(x[[1L]], names(x)[1L]))
  drawn <- Map(draw, x, names(x))
  # without cograph each comparison is a ggplot, which draws only when printed
  lapply(Filter(\(p) inherits(p, "ggplot"), drawn), print)
  invisible(drawn)
}


#' @rdname bayes_compare
#' @export
summary.net_bayes_group <- function(object, ...) {
  do.call(rbind, lapply(names(object), function(nm) {
    df <- summary(object[[nm]], ...)
    df$comparison <- nm
    df[c("comparison", setdiff(names(df), "comparison"))]
  }))
}


# ---- Plot helpers ----

#' @noRd
.bc_fmt <- function(v) {
  out <- ifelse(v >= 100, sprintf("%.0f", v), ifelse(v >= 10, sprintf("%.1f", v), sprintf("%.2f", v)))
  out[!is.finite(v)] <- "-"
  out
}

#' Significance stars for a Bayesian p-equivalent
#' @noRd
.bc_stars <- function(p) {
  ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", ""))))
}

#' Edge labels in the bayes_compare style: estimate, stars, interval
#' @noRd
.bc_edge_labels <- function(est, lo, hi, p) {
  st <- .bc_stars(p)
  sprintf("%s%s\n[%s, %s]", .bc_fmt(est), ifelse(nzchar(st), paste0(" ", st), ""),
          .bc_fmt(lo), .bc_fmt(hi))
}

#' Volume x choice: three difference networks side by side
#' @noRd
.bc_plot_split <- function(x, significant_only = TRUE, state_colors = NULL, ...) {
  if (!requireNamespace("cograph", quietly = TRUE)) {
    stop(errorCondition("`type = \"split\"` needs the cograph package.",
      class = "nestimate_bad_input", call = NULL))
  }
  nodes <- rownames(x$diff); k <- length(nodes)
  sm <- x$summary
  mat <- function(v, fill) {
    M <- matrix(fill, k, k, dimnames = list(nodes, nodes))
    M[cbind(match(sm$from, nodes), match(sm$to, nodes))] <- v; M
  }
  ch_p <- mat(sm$choice_p_value, 1)
  ch <- mat(sm$choice_ratio, 1); ch_lo <- mat(sm$choice_lower, 1); ch_hi <- mat(sm$choice_upper, 1)
  ch_sig <- !x$rare & (ch_lo > 1 | ch_hi < 1) & abs(log(ch)) > log(x$ratio_threshold)
  fill <- .bc_state_fill(x$x, nodes, state_colors)
  vol <- .bc_node_labels(nodes, x$volume)
  draw <- function(W, sig, lo, hi, est, p, title, labels) {
    obj <- x
    obj$diff <- W; obj$diff_sig <- W * sig
    shown <- if (isTRUE(significant_only)) obj$diff_sig else obj$diff
    pos <- which(round(shown, 2) != 0, arr.ind = TRUE)
    args <- list(...)
    args[["show_nonsig"]] <- !isTRUE(significant_only)
    if (nrow(pos)) {
      args[["edge_labels"]] <- .bc_edge_labels(est[pos], lo[pos], hi[pos], p[pos])
    }
    if (is.null(args[["edge_label_size"]])) args[["edge_label_size"]] <- 0.36
    if (is.null(args[["title_size"]])) args[["title_size"]] <- 0.82
    if (is.null(args[["edge_positive_color"]])) args[["edge_positive_color"]] <- "#4A6FE3"
    if (is.null(args[["edge_negative_color"]])) args[["edge_negative_color"]] <- "#D33F6A"
    args[c("node_fill", "labels", "title")] <- list(fill, labels, title)
    if (is.null(args[["label_color"]])) args[["label_color"]] <- .label_contrast(fill)
    do.call(cograph::splot, c(list(x = obj), args))
  }
  op <- graphics::par(mfrow = c(1L, 3L)); on.exit(graphics::par(op), add = TRUE)
  zero <- matrix(0, k, k, dimnames = list(nodes, nodes))
  # Volume has no edges: draw the nodes alone, in the same oval layout
  vargs <- list(...)
  if (is.null(vargs[["label_color"]])) vargs[["label_color"]] <- .label_contrast(fill)
  vargs[c("node_fill", "labels", "title", "layout")] <-
    list(fill, vol, "Volume ratio (x / y)", "oval")
  if (is.null(vargs[["title_size"]])) vargs[["title_size"]] <- 0.82
  do.call(cograph::splot, c(list(x = zero), vargs))
  draw(log(ch), ch_sig, ch_lo, ch_hi, ch, ch_p, "Choice ratio (x / y)", nodes)
  draw(x$diff, x$sig, x$ratio_lower, x$ratio_upper, x$ratio, x$p_values,
       "Rate ratio (x / y)", vol)
  invisible(x)
}

#' Node fill of a Bayesian comparison figure: the states' own colours
#'
#' A node is a state, so it is filled with the colour the state has in every
#' other figure: the palette of the network `net` (set with
#' set_state_colors(), Okabe-Ito by default), or for a comparison built from
#' data, the package default dealt over `nodes`. `state_colors` changes this
#' figure only. Never a difference colour: blue and red mean direction.
#' @noRd
.bc_state_fill <- function(net, nodes, state_colors = NULL) {
  src <- if (inherits(net, "netobject")) net else NULL
  unname(.figure_palette(src, nodes, state_colors))
}

#' Node labels for a node-level difference (volume, prevalence)
#'
#' A state whose ratio is flagged shows the ratio under its name;
#' the others their name. `table` has columns `state`, `ratio` and `sig`.
#' @noRd
.bc_node_labels <- function(nodes, table) {
  row <- match(nodes, table$state)
  ratio <- table$ratio[row]
  sig <- table$sig[row] %in% TRUE
  ifelse(sig, sprintf("%s\n%s", nodes, .bc_fmt(ratio)), nodes)
}

# ---- Shared input guards (bayes_compare(), bayes_certainty(), predict_links(),
# permutation_diagnostics()) ----

#' Refuse an mcml where one network or a pair is needed
#' @noRd
.stop_mcml_input <- function(caller, what) {
  stop(errorCondition(sprintf(paste(
    "%s %s, and an mcml holds several networks over different states (the",
    "macro network and one per cluster) without transition counts. Build",
    "the networks from the data with build_network(), using `group =` for",
    "groups."), caller, what),
    class = "nestimate_bad_input", call = NULL))
}

#' Transition counts of a relative or frequency network
#'
#' A network from build_network() carries `$frequency_matrix`. One without it
#' (a bare `cograph_network`) is recounted from its sequences by the
#' estimator's own counting (`.te_network_counts()`), and the recount is used
#' only when it reproduces the network's weights: row-normalised counts for
#' "relative", the counts themselves for "frequency".
#' @noRd
.network_transition_counts <- function(x, caller) {
  if (!is.null(x$frequency_matrix)) return(x$frequency_matrix)
  method <- .resolve_method_alias(x$method %||% "")
  has_data <- is.data.frame(x$data) && nrow(x$data) > 0L
  if (!has_data && !identical(method, "frequency")) {
    stop(errorCondition(sprintf(paste(
      "%s needs transition counts, and this network carries neither its",
      "counts nor its sequences. Pass the netobject that build_network()",
      "returned."), caller),
      class = "nestimate_bad_input", call = NULL))
  }
  counts <- .te_network_counts(x)
  states <- x$nodes$label
  counts <- counts[states, states, drop = FALSE]
  expected <- if (identical(method, "relative")) {
    rs <- rowSums(counts)
    counts / ifelse(rs == 0, 1, rs)
  } else {
    counts
  }
  reproduced <- isTRUE(all.equal(
    unname(expected), unname(x$weights[states, states, drop = FALSE]),
    tolerance = sqrt(.Machine$double.eps)))
  if (!reproduced) {
    stop(errorCondition(sprintf(paste(
      "%s needs transition counts, and the sequences this network carries",
      "do not reproduce its weights (a threshold, scaling or other setting",
      "was applied). Pass the netobject that build_network() returned."),
      caller),
      class = "nestimate_bad_input", call = NULL))
  }
  counts
}

# ---- Shared pieces of the rate and hierarchical comparisons ----

#' Whether a result was fitted nested in actors, and its independent
#' comparison; results saved before the rename carry `hierarchical` and
#' `pooled` instead.
#' @noRd
.bc_is_nested <- function(x) isTRUE(x$nested %||% x$hierarchical)

#' @noRd
.bc_independent <- function(x) x$independent %||% x$pooled

#' Per-sequence transition counts of a network, and their sum by actor
#'
#' The counting is the estimator's own (`.precompute_per_sequence()`, as in
#' permutation() and bootstrap_network()), so the sequences add up to the
#' network's `$frequency_matrix`; that is checked. Rows are sequences (or
#' actors), columns the k x k cells in row-major order: column
#' `(i - 1) * k + j` holds the moves `i -> j`.
#' @noRd
.bc_unit_counts <- function(net, nodes, actor, label, caller = "bayes_compare()") {
  if (!is.data.frame(net$data) || nrow(net$data) == 0L) {
    stop(errorCondition(sprintf(paste(
      "%s needs the sequences behind %s to count each actor's transitions.",
      "Pass the netobject that build_network() returned."), caller, label),
      class = "nestimate_bad_input", call = NULL))
  }
  d <- .resampling_transition_data(net$data, net$metadata, net$params)
  tr <- .precompute_per_sequence(d, "frequency", net$params, nodes)
  k <- length(nodes)
  if (any(abs(tr - round(tr)) > 1e-8)) {
    stop(errorCondition(sprintf(paste(
      "The transitions of %s are weighted, not counted (`weighted = TRUE`);",
      "%s needs whole-number transition counts."), label, caller),
      class = "nestimate_bad_input", call = NULL))
  }
  total <- matrix(colSums(tr), k, k, byrow = TRUE, dimnames = list(nodes, nodes))
  if (!isTRUE(all.equal(unname(total),
                        unname(net$frequency_matrix[nodes, nodes, drop = FALSE])))) {
    stop(errorCondition(sprintf(paste(
      "The sequences of %s do not add up to its transition counts; rebuild it",
      "with build_network()."), label),
      class = "nestimate_bad_input", call = NULL))
  }
  out <- list(seq = tr, n_seq = nrow(tr))
  if (!is.null(actor)) {
    ids <- .permutation_block_ids(net, actor, nrow(tr), label)
    units <- rowsum(tr, ids, reorder = FALSE)
    out$units <- units
    out$ids <- rownames(units)
    out$n_seq_unit <- as.vector(table(factor(ids, levels = rownames(units))))
  }
  out
}

#' Exposure of each group (pooled) or of each actor (hierarchical)
#' @noRd
.bc_exposure <- function(exposure, ux, uy, actor) {
  if (is.numeric(exposure)) {
    if (!is.null(actor)) {
      stop(errorCondition(
        "A numeric `exposure` cannot be combined with `actor`; use \"sequences\", \"transitions\" or \"actors\".",
        class = "nestimate_bad_input", call = NULL))
    }
    if (length(exposure) != 2L || any(!is.finite(exposure)) || any(exposure <= 0)) {
      stop(errorCondition("A numeric `exposure` must be two positive numbers, c(x, y).",
        class = "nestimate_bad_input", call = NULL))
    }
    return(list(type = "numeric", x = exposure[[1L]], y = exposure[[2L]]))
  }
  if (!is.character(exposure) || length(exposure) != 1L ||
      !exposure %in% c("sequences", "transitions", "actors")) {
    stop(errorCondition(
      "`exposure` must be \"sequences\", \"transitions\", \"actors\" or a numeric c(x, y).",
      class = "nestimate_bad_input", call = NULL))
  }
  if (identical(exposure, "actors") && is.null(actor)) {
    stop(errorCondition("`exposure = \"actors\"` needs `actor`.",
      class = "nestimate_bad_input", call = NULL))
  }
  per_unit <- function(u) {
    if (is.null(actor)) return(NULL)
    switch(exposure,
           sequences = u$n_seq_unit,
           transitions = rowSums(u$units),
           actors = rep(1, nrow(u$units)))
  }
  total <- function(u) {
    switch(exposure,
           sequences = u$n_seq,
           transitions = sum(u$seq),
           actors = nrow(u$units))
  }
  list(type = exposure, x = total(ux), y = total(uy),
       unit_x = per_unit(ux), unit_y = per_unit(uy))
}

#' Posterior summaries of a draws matrix (rows = cells, columns = draws)
#' @noRd
.bc_summarise <- function(D, ci, ref = 0) {
  probs <- c((1 - ci) / 2, 1 - (1 - ci) / 2)
  q <- apply(D, 1L, stats::quantile, probs = c(probs[1L], 0.5, probs[2L]),
             names = FALSE, na.rm = TRUE)
  above <- rowMeans(D > ref, na.rm = TRUE)
  list(lo = q[1L, ], med = q[2L, ], hi = q[3L, ],
       mean = rowMeans(D, na.rm = TRUE),
       sd = sqrt(pmax(rowMeans(D^2, na.rm = TRUE) - rowMeans(D, na.rm = TRUE)^2, 0)),
       pd = pmax(above, 1 - above))
}

# ---- Laplace fits ----

#' @noRd
.bc_logsumexp <- function(v) { m <- max(v); m + log(sum(exp(v - m))) }

#' lgamma(v + a) - lgamma(a), stable for large a
#'
#' The plain difference loses every digit once a passes about 1e15 (both terms
#' near a log a), which hands absurdly large concentrations a likelihood they do
#' not have. Above 1e4 the Stirling series of the difference is used, written
#' with log1p; its error is below 1e-12 there.
#' @noRd
.bc_lrise <- function(v, a) {
  out <- lgamma(v + a) - lgamma(a)
  big <- is.finite(a) & a > 1e4
  if (any(big)) {
    vb <- (v + 0 * a)[big]; ab <- a[big]
    out[big] <- (ab - 0.5) * log1p(vb / ab) + vb * log(ab + vb) - vb +
      1 / (12 * (ab + vb)) - 1 / (12 * ab)
  }
  out
}

.bc_make_pd <- function(V) {
  e <- eigen((V + t(V)) / 2, symmetric = TRUE)
  e$vectors %*% diag(pmax(e$values, 1e-10), nrow = length(e$values)) %*% t(e$vectors)
}

#' Negative log posterior of the hierarchical Dirichlet-multinomial
#'
#' Returns a function of `P`, a parameter vector or a matrix with one draw per
#' column: (log alpha, log-ratio coordinates of mu against the first
#' destination). Only the actors' nonzero counts enter, through
#' lgamma(v + a) - lgamma(a) summed over the distinct values v, so a whole
#' pool of draws is evaluated at once. The Dirichlet(a0) prior written as
#' a0 * sum(log mu) includes the Jacobian of the log-ratio coordinates.
#' @noRd
.bc_hdm_nlp <- function(N, a0, la_mean, la_sd) {
  n_tab <- table(rowSums(N))
  n_val <- as.numeric(names(n_tab)); n_cnt <- as.vector(n_tab)
  cells <- lapply(seq_len(ncol(N)), function(j) {
    v <- N[N[, j] > 0, j]
    t <- table(v)
    list(val = as.numeric(names(t)), cnt = as.vector(t))
  })
  function(P) {
    P <- as.matrix(P)
    B <- rbind(0, P[-1L, , drop = FALSE])
    mx <- apply(B, 2L, max)
    log_mu <- sweep(B, 2L, mx + log(colSums(exp(sweep(B, 2L, mx, "-")))), "-")
    A <- exp(P[1L, ])
    # sum over actors of lgamma(n_s + A) - lgamma(A), and of lgamma(N_sj + a_j) - lgamma(a_j)
    ll <- -colSums(n_cnt * .bc_lrise(n_val, matrix(A, length(n_val), length(A), byrow = TRUE)))
    for (j in seq_along(cells)) {   # one destination at a time: K is small, the pool is not
      cj <- cells[[j]]
      if (!length(cj$val)) next
      a <- A * exp(log_mu[j, ])
      ll <- ll + colSums(cj$cnt * .bc_lrise(cj$val, matrix(a, length(cj$val), length(a), byrow = TRUE)))
    }
    -(ll + a0 * colSums(log_mu) + stats::dnorm(P[1L, ], la_mean, la_sd, log = TRUE))
  }
}

#' Hierarchical Dirichlet-multinomial for one state
#'
#' `N`: actors x destinations, each actor's moves out of the state. Group
#' proportions `mu` (Dirichlet(a0) prior) and concentration `alpha`
#' (log-normal prior, centred by default on an ICC of 0.05), with the actors' own
#' proportions integrated out. Posterior mode and its curvature on
#' (log alpha, log-ratio coordinates of mu); `.bc_hdm_draws()` samples the
#' exact posterior from there.
#' @noRd
.bc_fit_hdm <- function(N, a0 = 0.5, la_mean = log(19), la_sd = 2.5) {
  N <- N[rowSums(N) > 0, , drop = FALSE]
  K <- ncol(N)
  nlp <- .bc_hdm_nlp(N, a0, la_mean, la_sd)
  p0 <- log(colSums(N) + a0)
  opt <- stats::optim(c(la_mean, p0[-1L] - p0[1L]), nlp, method = "L-BFGS-B",
                      lower = c(min(-4, la_mean - 6 * la_sd), rep(-30, K - 1L)),
                      upper = c(max(12, la_mean + 6 * la_sd), rep(30, K - 1L)),
                      control = list(maxit = 3000))
  H <- stats::optimHess(opt$par, nlp)
  V <- tryCatch(solve(H), error = function(e) MASS_ginv(H))
  b <- c(0, opt$par[-1L])
  list(par = opt$par, V = .bc_make_pd(V), nlp = nlp, alpha = exp(opt$par[1L]),
       mu = exp(b - .bc_logsumexp(b)), actors = nrow(N),
       converged = .bc_optim_converged(opt, nlp, H))
}

#' Whether an L-BFGS-B fit reached a minimum
#'
#' Code 0 is converged. L-BFGS-B also stops with a failed line search (code
#' 52, or 51 with a warning) when it starts at, or reaches, a point it cannot
#' improve within rounding: started at the exact mode, one platform stops
#' with code 0 and another with code 52 at the same point. Such a stop counts
#' as converged when the point is a minimum: every central-difference
#' gradient component within `tol` of zero and `H` positive definite.
#' @noRd
.bc_optim_converged <- function(opt, nlp, H, tol = 1e-4) {
  if (identical(opt$convergence, 0L)) return(TRUE)
  if (!opt$convergence %in% c(51L, 52L)) return(FALSE)
  h <- 1e-5
  g <- vapply(seq_along(opt$par), \(i) {
    e <- replace(numeric(length(opt$par)), i, h)
    (nlp(opt$par + e) - nlp(opt$par - e)) / (2 * h)
  }, numeric(1L))
  ev <- eigen((H + t(H)) / 2, symmetric = TRUE, only.values = TRUE)$values
  all(is.finite(g)) && max(abs(g)) <= tol && all(is.finite(ev)) && min(ev) > 0
}

#' Draws from a posterior by sampling-importance-resampling
#'
#' The normal (Laplace) approximation at the mode is symmetric, but the
#' posterior of log alpha is skewed when actors are alike and that of a
#' rarely chosen destination's log proportion has a long lower tail, so its
#' intervals miss there. Proposals come from a multivariate t (df = 4) with
#' the Laplace centre and scale; a pool of `pool_factor * n` of them is
#' weighted by posterior / proposal. With `stages = 2` one adaptive stage
#' follows (population Monte Carlo, Cappé et al., 2004): the t is moved to
#' the weighted pool's mean, its scale to the pool's weighted covariance
#' shrunk towards the Laplace one by `ess / (ess + 10 d)`, so a first pool
#' with few effective draws cannot collapse it, and a fresh pool is drawn.
#' Near an ICC of 0 the posterior mean of log alpha lies well above the
#' mode, and the first pool alone kept as few as 50 effective draws of
#' 40,000. `n` are resampled by weight from the last pool (Rubin, 1988).
#' `ess` is that pool's effective sample size; `reliable` is FALSE when it
#' falls below `n / 10` or below 10.
#' @noRd
.bc_sir_draws <- function(par, V, nlp, n, pool_factor = 4L, df = 4, stages = 2L) {
  pool <- pool_factor * n
  s <- .bc_is_pool(par, V, nlp, pool, df)
  if (stages >= 2L && s$ess > 0) {
    d <- length(par)
    m <- drop(s$P %*% s$w)
    C <- tcrossprod(sweep(s$P, 1L, m) * rep(sqrt(s$w), each = d))
    lam <- s$ess / (s$ess + 10 * d)
    s <- .bc_is_pool(m, .bc_make_pd(lam * C + (1 - lam) * V), nlp, pool, df)
  }
  if (s$ess == 0) {   # no draw has a finite posterior: nothing to weight
    return(list(P = s$P[, seq_len(n), drop = FALSE], ess = 0, reliable = FALSE))
  }
  keep <- sample.int(pool, n, replace = TRUE, prob = s$w)
  list(P = s$P[, keep, drop = FALSE], ess = s$ess, reliable = s$ess >= max(n / 10, 10))
}

#' One importance-weighted pool from a multivariate t proposal
#'
#' `pool` draws from a t (`df`) with centre `centre` and scale `V`, weighted
#' by posterior / proposal (`nlp` is the negative log posterior, one value per
#' column). Returns the draws, the normalised weights (`NULL` when no draw has
#' a finite posterior) and the effective sample size (0 then).
#' @noRd
.bc_is_pool <- function(centre, V, nlp, pool, df) {
  d <- length(centre)
  z <- matrix(stats::rnorm(d * pool), d)
  s <- sqrt(df / stats::rchisq(pool, df))
  P <- centre + t(chol(V)) %*% sweep(z, 2L, s, "*")
  log_q <- -(df + d) / 2 * log1p(colSums(z^2) * s^2 / df)
  lw <- -nlp(P) - log_q
  lw[!is.finite(lw)] <- -Inf
  if (!any(is.finite(lw))) return(list(P = P, w = NULL, ess = 0))
  w <- exp(lw - max(lw)); w <- w / sum(w)
  list(P = P, w = w, ess = 1 / sum(w^2))
}

#' Generalised inverse without a MASS dependency
#' @noRd
MASS_ginv <- function(X, tol = sqrt(.Machine$double.eps)) {
  s <- svd(X); pos <- s$d > max(tol * s$d[1L], 0)
  s$v[, pos, drop = FALSE] %*% (t(s$u[, pos, drop = FALSE]) / s$d[pos])
}

#' Draws of the group proportions and ICC from a .bc_fit_hdm() fit
#' @noRd
.bc_hdm_draws <- function(f, n) {
  d <- .bc_sir_draws(f$par, f$V, f$nlp, n)
  P <- d$P
  B <- rbind(0, P[-1L, , drop = FALSE])
  mx <- apply(B, 2L, max)
  E <- exp(sweep(B, 2L, mx, "-"))
  list(mu = sweep(E, 2L, colSums(E), "/"), icc = 1 / (1 + exp(P[1L, ])), reliable = d$reliable)
}

#' Negative binomial for the moves out of one state
#'
#' `m`: each actor's moves out of the state; `e`: each actor's exposure.
#' Group rate `Lambda` and shape `kappa` (actors alike when large).
#' @noRd
.bc_fit_nb <- function(m, e, lk_mean = log(10), lk_sd = 2) {
  # one draw per column of P: (log Lambda, log kappa); the negative binomial log density written out,
  # lgamma(m + kappa) - lgamma(kappa) - lgamma(m + 1) + kappa log(kappa / (kappa + mu)) + m log(mu / (kappa + mu)),
  # the kappa terms written so they stay exact for large kappa
  nlp <- function(P) {
    P <- as.matrix(P)
    L <- exp(P[1L, ]); kap <- exp(P[2L, ])
    mu <- outer(e, L)                                   # actors x draws
    kk <- rep(kap, each = length(m))
    ll <- colSums(.bc_lrise(m, kk) - lgamma(m + 1) -
                    kk * log1p(mu / kk) + m * (log(mu) - log(kk + mu)))
    -(ll + stats::dnorm(P[1L, ], 0, 5, log = TRUE) + stats::dnorm(P[2L, ], lk_mean, lk_sd, log = TRUE))
  }
  opt <- stats::optim(c(log(sum(m) / sum(e) + 1e-3), lk_mean), nlp,
                      method = "L-BFGS-B", lower = c(-20, -5), upper = c(20, 12))
  H <- stats::optimHess(opt$par, nlp)
  V <- tryCatch(solve(H), error = function(e) MASS_ginv(H))
  list(par = opt$par, V = .bc_make_pd(V), nlp = nlp, Lambda = exp(opt$par[1L]),
       kappa = exp(opt$par[2L]), converged = .bc_optim_converged(opt, nlp, H))
}

#' Pearson dispersion ratio of a Poisson fit (1 = Poisson holds)
#' @noRd
.bc_dispersion <- function(m, e) {
  if (length(m) < 2L || sum(m) == 0) return(NA_real_)
  mu <- e * sum(m) / sum(e)
  sum((m - mu)^2 / mu) / (length(m) - 1L)
}

#' Choice draws for every state of one group, hierarchical where possible
#'
#' Returns `mu`: a (k*k) x draws matrix, row `(r - 1) * k + j` the draws of
#' the average actor's probability of moving from r to j; `icc`: k x draws (NA where
#' pooled); `fallback`: states fitted by the pooled DM; `alpha`, `mu_hat`:
#' the fitted concentration and proportions, for the actors' own networks.
#' @noRd
.bc_choice_draws <- function(U, k, prior, draws, min_actors, prior_icc, prior_spread) {
  mu <- matrix(NA_real_, k * k, draws); icc <- matrix(NA_real_, k, draws)
  fallback <- logical(k); alpha <- rep(NA_real_, k)
  mu_hat <- matrix(NA_real_, k, k); actors <- integer(k)
  not_converged <- logical(k)
  for (r in seq_len(k)) {
    cols <- (r - 1L) * k + seq_len(k)
    N <- U[, cols, drop = FALSE]
    actors[r] <- sum(rowSums(N) > 0)
    if (actors[r] >= min_actors) {
      f <- .bc_fit_hdm(N, a0 = prior, la_mean = log((1 - prior_icc) / prior_icc),
                       la_sd = prior_spread)
      d <- .bc_hdm_draws(f, draws)
      not_converged[r] <- !f$converged || !d$reliable
      mu[cols, ] <- d$mu; icc[r, ] <- d$icc
      alpha[r] <- f$alpha; mu_hat[r, ] <- f$mu
    } else {
      a <- colSums(N) + prior
      g <- matrix(stats::rgamma(k * draws, a), k)
      mu[cols, ] <- sweep(g, 2L, colSums(g), "/")
      fallback[r] <- TRUE; mu_hat[r, ] <- a / sum(a)
    }
  }
  list(mu = mu, icc = icc, fallback = fallback, alpha = alpha,
       mu_hat = mu_hat, actors = actors, not_converged = not_converged)
}

#' Warn when a hierarchical fit did not converge
#'
#' `not_converged`: one logical per state; `part`: which model ("choice",
#' "volume", "concentration"); `group`: how the network is named in the message. Warns once, naming the states, with class
#' `nestimate_no_converge`.
#' @noRd
.bc_warn_no_converge <- function(nodes, not_converged, part, group) {
  if (!any(not_converged)) return(invisible(FALSE))
  warning(warningCondition(sprintf(
    "The nested %s model of %s did not converge, or its posterior could not be sampled reliably, for %s; the intervals of these states are unreliable.",
    part, group, paste(nodes[not_converged], collapse = ", ")),
    class = "nestimate_no_converge", call = NULL))
  invisible(TRUE)
}

#' Each actor's own transition probabilities (partially pooled posterior means)
#' @noRd
.bc_actor_networks <- function(U, ch, nodes, prior) {
  k <- length(nodes)
  A <- array(NA_real_, c(nrow(U), k, k), dimnames = list(rownames(U), nodes, nodes))
  for (r in seq_len(k)) {
    N <- U[, (r - 1L) * k + seq_len(k), drop = FALSE]
    w <- if (is.na(ch$alpha[r])) {
      matrix(prior, nrow(N), k, byrow = TRUE)          # pooled state: Dirichlet(prior)
    } else {
      matrix(ch$alpha[r] * ch$mu_hat[r, ], nrow(N), k, byrow = TRUE)
    }
    post <- N + w
    A[, r, ] <- post / rowSums(post)
  }
  A
}

#' Fill a k x k matrix from a row-major vector
#' @noRd
.bc_mat <- function(v, nodes) {
  matrix(v, length(nodes), length(nodes), byrow = TRUE, dimnames = list(nodes, nodes))
}

# ---- Hierarchical relative comparison ----

#' @noRd
.bayes_compare_hier_relative <- function(x, y, actor, settings) {
  nodes <- x$nodes$label; k <- length(nodes)
  ux <- .bc_unit_counts(x, nodes, actor, "x")
  uy <- .bc_unit_counts(y, nodes, actor, "y")
  s <- settings
  chx <- .bc_choice_draws(ux$units, k, s$prior, s$draws, s$min_actors, s$prior_icc, s$prior_spread)
  chy <- .bc_choice_draws(uy$units, k, s$prior, s$draws, s$min_actors, s$prior_icc, s$prior_spread)
  .bc_warn_no_converge(nodes, chx$not_converged, "choice", "`x`")
  .bc_warn_no_converge(nodes, chy$not_converged, "choice", "`y`")
  D <- chx$mu - chy$mu
  sm <- .bc_summarise(D, s$ci, ref = 0)

  count_x <- x$frequency_matrix[nodes, nodes, drop = FALSE]
  count_y <- y$frequency_matrix[nodes, nodes, drop = FALSE]
  prob_x <- .bc_mat(rowMeans(chx$mu), nodes); prob_y <- .bc_mat(rowMeans(chy$mu), nodes)
  diff_mat <- .bc_mat(sm$mean, nodes)
  ci_lower <- .bc_mat(sm$lo, nodes); ci_upper <- .bc_mat(sm$hi, nodes)
  pd <- .bc_mat(sm$pd, nodes); p_bayes <- 2 * (1 - pd)
  sdm <- .bc_mat(sm$sd, nodes); sdm[sdm == 0] <- NA_real_
  effect_size <- diff_mat / sdm; effect_size[is.na(effect_size)] <- 0
  nearest <- pmin(abs(ci_lower), abs(ci_upper))
  sig <- ((ci_lower > 0) | (ci_upper < 0)) &
    (abs(diff_mat) > s$mean_threshold) & (nearest > s$bound_threshold)

  summary_df <- .build_bayes_summary(
    diff_mat = diff_mat, ci_lower = ci_lower, ci_upper = ci_upper,
    prob_x = prob_x, prob_y = prob_y, count_x = count_x, count_y = count_y,
    effect_size = effect_size, pd = pd, p_bayes = p_bayes, sig = sig, nodes = nodes)

  q <- function(v) stats::quantile(v, c((1 - s$ci) / 2, 0.5, 1 - (1 - s$ci) / 2),
                                   names = FALSE, na.rm = TRUE)
  icc_tab <- do.call(rbind, lapply(seq_len(k), function(r) {
    qx <- if (chx$fallback[r]) rep(NA_real_, 3L) else q(chx$icc[r, ])
    qy <- if (chy$fallback[r]) rep(NA_real_, 3L) else q(chy$icc[r, ])
    data.frame(state = nodes[r], actors_x = chx$actors[r], actors_y = chy$actors[r],
               icc_x = qx[2L], icc_x_lower = qx[1L], icc_x_upper = qx[3L],
               icc_y = qy[2L], icc_y_lower = qy[1L], icc_y_upper = qy[3L],
               nested_x = !chx$fallback[r], nested_y = !chy$fallback[r],
               stringsAsFactors = FALSE)
  }))

  independent <- do.call(bayes_compare, c(list(x = x, y = y, actor = NULL),
                                          s[c("prior", "draws", "ci", "mean_threshold",
                                              "bound_threshold")]))

  result <- list(
    x = x, y = y,
    diff = diff_mat, difference_matrix = diff_mat, diff_sig = diff_mat * sig,
    p_values = p_bayes, effect_size = effect_size,
    ci_lower = ci_lower, ci_upper = ci_upper,
    p_difference = pd, p_bayes = p_bayes,
    prob_x = prob_x, prob_y = prob_y, sig = sig,
    summary = summary_df,
    method = "relative", nested = TRUE,
    actor = actor, n_actors = c(x = nrow(ux$units), y = nrow(uy$units)),
    icc = icc_tab,
    fallback = list(x = nodes[chx$fallback], y = nodes[chy$fallback]),
    actor_networks = list(x = .bc_actor_networks(ux$units, chx, nodes, s$prior),
                          y = .bc_actor_networks(uy$units, chy, nodes, s$prior)),
    independent = independent,
    iter = s$draws, alpha = 1 - s$ci, paired = FALSE, adjust = "none",
    prior = s$prior, draws = s$draws, ci = s$ci,
    mean_threshold = s$mean_threshold, bound_threshold = s$bound_threshold,
    min_actors = s$min_actors, prior_icc = s$prior_icc, prior_spread = s$prior_spread,
    meta = list(splot = list(renderer = "permutation"))
  )
  class(result) <- c("net_bayes", "netdifference", "net_permutation")
  .declare_source_fill(result, x)
}

# ---- Rate comparison (frequency networks), pooled or hierarchical ----

#' @noRd
.bayes_compare_rates <- function(x, y, actor, exposure, settings) {
  s <- settings
  nodes <- x$nodes$label; k <- length(nodes)
  ux <- .bc_unit_counts(x, nodes, actor, "x")
  uy <- .bc_unit_counts(y, nodes, actor, "y")
  ex <- .bc_exposure(exposure, ux, uy, actor)
  count_x <- x$frequency_matrix[nodes, nodes, drop = FALSE]
  count_y <- y$frequency_matrix[nodes, nodes, drop = FALSE]
  cx <- as.vector(t(count_x)); cy <- as.vector(t(count_y))
  support <- (cx + cy) > 0
  hier <- !is.null(actor)
  draws <- s$draws

  # Volume (rate of leaving each state) and choice (where the move goes),
  # as draws: Lam_x is k x draws, mu_x is (k*k) x draws.
  pooled_volume <- function(u, E) {
    t(vapply(seq_len(k), function(r) {
      cols <- (r - 1L) * k + seq_len(k)
      js <- cols[support[cols]]
      if (length(js) == 0L) return(rep(NA_real_, draws))
      stats::rgamma(draws, sum(colSums(u$seq)[js]) + s$prior * length(js), E)
    }, numeric(draws)))
  }
  pooled_choice <- function(u) {
    mu <- matrix(0, k * k, draws)
    tot <- colSums(u$seq)
    for (r in seq_len(k)) {
      cols <- (r - 1L) * k + seq_len(k)
      js <- cols[support[cols]]
      if (length(js) == 0L) next
      g <- matrix(stats::rgamma(length(js) * draws, tot[js] + s$prior), length(js))
      mu[js, ] <- sweep(g, 2L, colSums(g), "/")
    }
    mu
  }
  kappa_tab <- NULL; fallback <- NULL; icc_tab <- NULL; disp <- NULL
  if (!hier) {
    Lx <- pooled_volume(ux, ex$x); Ly <- pooled_volume(uy, ex$y)
    mux <- pooled_choice(ux); muy <- pooled_choice(uy)
  } else {
    hier_volume <- function(u, e) {
      out <- matrix(NA_real_, k, draws); kap <- rep(NA_real_, k)
      fb <- logical(k); dsp <- rep(NA_real_, k); nc <- logical(k)
      for (r in seq_len(k)) {
        cols <- (r - 1L) * k + seq_len(k)
        js <- cols[support[cols]]
        if (length(js) == 0L) next
        m <- rowSums(u$units[, js, drop = FALSE])
        # an actor with no exposure (a one-state sequence counted by transitions) can
        # make no move: it carries nothing about the volume, and 0 * log(0) breaks the fit
        has_exposure <- e > 0
        m <- m[has_exposure]; e_r <- e[has_exposure]
        dsp[r] <- .bc_dispersion(m, e_r)
        if (sum(m > 0) >= s$min_actors) {
          f <- .bc_fit_nb(m, e_r)
          d <- .bc_sir_draws(f$par, f$V, f$nlp, draws)
          nc[r] <- !f$converged || !d$reliable
          out[r, ] <- exp(d$P[1L, ]); kap[r] <- f$kappa
        } else {
          out[r, ] <- stats::rgamma(draws, sum(m) + s$prior * length(js), sum(e))
          fb[r] <- TRUE
        }
      }
      list(L = out, kappa = kap, fallback = fb, dispersion = dsp, not_converged = nc)
    }
    vx <- hier_volume(ux, ex$unit_x); vy <- hier_volume(uy, ex$unit_y)
    Lx <- vx$L; Ly <- vy$L
    chx <- .bc_choice_draws(ux$units, k, s$prior, draws, s$min_actors, s$prior_icc, s$prior_spread)
    chy <- .bc_choice_draws(uy$units, k, s$prior, draws, s$min_actors, s$prior_icc, s$prior_spread)
    .bc_warn_no_converge(nodes, vx$not_converged, "volume", "`x`")
    .bc_warn_no_converge(nodes, vy$not_converged, "volume", "`y`")
    .bc_warn_no_converge(nodes, chx$not_converged, "choice", "`x`")
    .bc_warn_no_converge(nodes, chy$not_converged, "choice", "`y`")
    mux <- chx$mu; muy <- chy$mu
    kappa_tab <- data.frame(state = nodes, kappa_x = vx$kappa, kappa_y = vy$kappa,
                            dispersion_x = vx$dispersion, dispersion_y = vy$dispersion,
                            stringsAsFactors = FALSE)
    fallback <- list(x = nodes[vx$fallback | chx$fallback],
                     y = nodes[vy$fallback | chy$fallback])
    qi <- function(v) stats::quantile(v, c(0.5), names = FALSE, na.rm = TRUE)
    icc_tab <- data.frame(state = nodes,
                          icc_x = apply(chx$icc, 1L, function(v) if (all(is.na(v))) NA else qi(v)),
                          icc_y = apply(chy$icc, 1L, function(v) if (all(is.na(v))) NA else qi(v)),
                          stringsAsFactors = FALSE)
  }

  rowL <- rep(seq_len(k), each = k)                 # source state of each cell
  rate_x <- Lx[rowL, , drop = FALSE] * mux
  rate_y <- Ly[rowL, , drop = FALSE] * muy
  tiny <- .Machine$double.xmin        # a Gamma draw with a small shape can underflow to 0
  logR <- log(pmax(rate_x[support, , drop = FALSE], tiny)) -
    log(pmax(rate_y[support, , drop = FALSE], tiny))
  logC <- log(pmax(mux[support, , drop = FALSE], tiny)) -
    log(pmax(muy[support, , drop = FALSE], tiny))
  RD <- rate_x[support, , drop = FALSE] - rate_y[support, , drop = FALSE]
  sR <- .bc_summarise(logR, s$ci); sC <- .bc_summarise(logC, s$ci)
  sD <- .bc_summarise(RD, s$ci)
  logV <- log(pmax(Lx, tiny)) - log(pmax(Ly, tiny)); sV <- .bc_summarise(logV, s$ci)

  full <- function(v, fill) { out <- rep(fill, k * k); out[support] <- v; out }
  ratio <- .bc_mat(full(exp(sR$med), 1), nodes)
  lo <- .bc_mat(full(exp(sR$lo), 1), nodes); hi <- .bc_mat(full(exp(sR$hi), 1), nodes)
  logratio <- .bc_mat(full(sR$med, 0), nodes)
  pd <- .bc_mat(full(sR$pd, 0.5), nodes); p_bayes <- 2 * (1 - pd)
  es <- full(ifelse(sR$sd > 0, sR$mean / sR$sd, 0), 0)
  rare <- .bc_mat(pmin(cx, cy) < s$min_count, nodes)
  nearest_ok <- (lo > s$ratio_bound) | (hi < 1 / s$ratio_bound)
  sig <- .bc_mat(support, nodes) & !rare &
    ((lo > 1) | (hi < 1)) & (abs(logratio) > log(s$ratio_threshold)) & nearest_ok
  prob_x <- .bc_mat(rowMeans(rate_x), nodes); prob_y <- .bc_mat(rowMeans(rate_y), nodes)

  vol_moves_x <- rowSums(count_x); vol_moves_y <- rowSums(count_y)
  volume <- data.frame(
    state = nodes, moves_x = as.vector(vol_moves_x), moves_y = as.vector(vol_moves_y),
    rate_x = rowMeans(Lx), rate_y = rowMeans(Ly),
    ratio = exp(sV$med), ratio_lower = exp(sV$lo), ratio_upper = exp(sV$hi),
    p_difference = sV$pd, stringsAsFactors = FALSE)
  volume$sig <- !is.na(volume$ratio) & ((volume$ratio_lower > 1) | (volume$ratio_upper < 1)) &
    (abs(log(volume$ratio)) > log(s$ratio_threshold)) &
    ((volume$ratio_lower > s$ratio_bound) | (volume$ratio_upper < 1 / s$ratio_bound))
  if (hier) volume <- cbind(volume, kappa_tab[, -1L])

  from <- rep(nodes, each = k)[support]; to <- rep(nodes, times = k)[support]
  vol_row <- match(from, nodes)
  summary_df <- data.frame(
    from = from, to = to,
    weight_x = cx[support] / sum(ex$x), weight_y = cy[support] / sum(ex$y),
    mean_x = as.vector(t(prob_x))[support], mean_y = as.vector(t(prob_y))[support],
    count_x = cx[support], count_y = cy[support],
    ratio = exp(sR$med), ratio_lower = exp(sR$lo), ratio_upper = exp(sR$hi),
    rate_diff = sD$med, rate_diff_lower = sD$lo, rate_diff_upper = sD$hi,
    volume_ratio = volume$ratio[vol_row],
    choice_ratio = exp(sC$med), choice_lower = exp(sC$lo), choice_upper = exp(sC$hi),
    choice_p_value = 2 * (1 - sC$pd),
    diff = sR$med, ci_lower = sR$lo, ci_upper = sR$hi, effect_size = es[support],
    p_difference = sR$pd, p_value = 2 * (1 - sR$pd),
    rare = as.vector(t(rare))[support], sig = as.vector(t(sig))[support],
    stringsAsFactors = FALSE)
  rownames(summary_df) <- NULL

  independent <- NULL
  if (hier) {
    pex <- if (identical(ex$type, "actors")) "sequences" else ex$type
    independent <- do.call(bayes_compare, c(list(x = x, y = y, actor = NULL, exposure = pex),
                                       s[c("prior", "draws", "ci", "ratio_threshold",
                                           "ratio_bound", "min_count")]))
  }

  result <- list(
    x = x, y = y,
    diff = logratio, difference_matrix = logratio, diff_sig = logratio * sig,
    p_values = p_bayes, effect_size = .bc_mat(es, nodes),
    ci_lower = log(lo), ci_upper = log(hi),
    ratio = ratio, ratio_lower = lo, ratio_upper = hi,
    p_difference = pd, p_bayes = p_bayes,
    prob_x = prob_x, prob_y = prob_y, sig = sig, rare = rare,
    volume = volume, summary = summary_df,
    exposure = list(type = ex$type, x = ex$x, y = ex$y),
    method = "frequency", nested = hier,
    actor = actor,
    n_actors = if (hier) c(x = nrow(ux$units), y = nrow(uy$units)) else NULL,
    icc = icc_tab, fallback = fallback, independent = independent,
    iter = draws, alpha = 1 - s$ci, paired = FALSE, adjust = "none",
    prior = s$prior, draws = draws, ci = s$ci,
    ratio_threshold = s$ratio_threshold, ratio_bound = s$ratio_bound,
    min_count = s$min_count, min_actors = s$min_actors,
    prior_icc = if (hier) s$prior_icc, prior_spread = if (hier) s$prior_spread,
    meta = list(splot = list(renderer = "permutation"))
  )
  class(result) <- c("net_bayes_rate", "net_bayes", "netdifference", "net_permutation")
  .declare_source_fill(result, x)
}

