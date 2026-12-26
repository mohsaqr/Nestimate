# ==============================================================================
# sequence_plot() - unified entry point for categorical sequence plots.
# type = "heatmap"      - dense carpet with optional dendrogram (single panel).
# type = "index"        - row-gapped carpet without dendrogram; supports group
#                         + ncol/nrow facet grid (like distribution_plot).
# type = "distribution" - dispatches to distribution_plot().
# ==============================================================================

# ---- Input extraction helper ------------------------------------------------
#' Extract sequence data and clustering info from various input types
#'
#' Supports: data.frame, matrix, net_clustering, netobject, netobject_group,
#' net_mmm. Returns a list with data, group (assignments), and clustering info.
#' @noRd
.extract_seqplot_input <- function(x, group = NULL) {
  clustering <- NULL
  data <- NULL
  # a group_tna is drawn as the group of networks it converts to
  if (inherits(x, "group_tna")) {
    x <- .tna_input(x, "Drawing sequences", need_data = TRUE)
  }


  # --- net_clustering (from build_clusters) ---
  if (inherits(x, "net_clustering")) {
    data <- x$data
    if (is.null(group)) group <- x$assignments
    clustering <- x
  }
  # --- net_mmm (from build_mmm) ---
  else if (inherits(x, "net_mmm")) {
    data <- x$data %||% x$models[[1L]]$data
    if (is.null(group)) group <- x$assignments
    # No distance matrix in MMM; clustering info for reference only
    clustering <- list(assignments = x$assignments, k = x$k)
  }
  # --- netobject_group (from cluster_network / build_network on clustering) ---
  else if (inherits(x, "netobject_group")) {
    cl <- attr(x, "clustering")
    # Prefer the full N-row data carried by the clustering attribute --
    # cluster_network() splits per-cluster $data subsets into each member,
    # so x[[1L]]$data has only n1 rows whereas $assignments has all N.
    # build_network(net_mmm) stashes the same full data to make this invariant.
    if (!is.null(cl) && !is.null(cl$data)) {
      data <- cl$data
      if (is.null(group)) group <- cl$assignments
      clustering <- cl
    } else {
      # Fallback: no clustering attribute (plain group_col split). Rebuild
      # the full sequence frame from per-group subsets and label rows by
      # their group membership.
      parts <- lapply(seq_along(x), function(i) x[[i]]$data)
      if (any(vapply(parts, is.null, logical(1L)))) {
        stop(errorCondition(
          paste0(
            "netobject_group members have no $data; rebuild with ",
            "build_network() carrying data, or pass the original ",
            "clustering object instead."),
          class = "nestimate_bad_input", call = NULL))
      }
      part_nrow <- vapply(parts, NROW, integer(1L))
      data <- .stack_positions(parts)
      if (is.null(group)) {
        labs  <- if (!is.null(names(x))) names(x) else as.character(seq_along(x))
        group <- factor(rep(labs, part_nrow), levels = labs)
      }
    }
  }
  # --- netobject (single network) ---
  else if (inherits(x, "netobject") || inherits(x, "cograph_network")) {
    if (is.null(x$data)) {
      stop(errorCondition(
        "netobject has no $data. Pass the original sequence data.",
        class = "nestimate_bad_input", call = NULL))
    }
    data <- x$data
  }
  # --- tna model ---
  else if (inherits(x, "tna")) {
    if (is.null(x$data) || is.null(x$labels)) {
      stop(errorCondition("tna object missing $data or $labels.",
                          class = "nestimate_bad_input", call = NULL))
    }
    # Decode integer matrix back to state names
    decoded <- matrix(x$labels[x$data], nrow = nrow(x$data),
                      ncol = ncol(x$data))
    colnames(decoded) <- colnames(x$data)
    data <- as.data.frame(decoded, stringsAsFactors = FALSE)
  }
  # --- data.frame or matrix (pass through) ---
  else if (is.data.frame(x) || is.matrix(x)) {
    data <- x
  }
  else {
    stop(errorCondition(
      paste0(
        "Unsupported input type: ",
        paste(class(x), collapse = ", "),
        ". Expected data.frame, matrix, netobject, netobject_group, ",
        "net_clustering, net_mmm, or tna."),
      class = "nestimate_bad_input", call = NULL))
  }

  list(data = data, group = group, clustering = clustering)
}

#' Draw a sequence index plot, heatmap or distribution plot
#'
#' @description
#' `sequence_plot()` draws categorical sequences as one row per sequence and
#' one coloured cell per time point, or as the share of sequences in each state
#' at each time point. Three views share one call.
#'
#' * `type = "heatmap"` (default): a dense carpet with rows ordered by `sort`
#'   or a dendrogram, using one panel per group (`group`, or the groups of a
#'   grouped network).
#' * `type = "index"`: the same layout with optional thin gaps between rows and
#'   no dendrogram, split into one panel per group (`group`, or the clusters of
#'   a clustering) on an `ncol` by `nrow` grid.
#' * `type = "distribution"`: the stacked state distribution over time, drawn
#'   by [distribution_plot()].
#'
#' The function reads wide sequences, event logs (with `action`), networks
#' built from sequences, clusterings, mixture fits and `tna` models. `periods`
#' gives one row per actor with the time axis split into days, weeks or another
#' period. An `mcml` from [build_mcml()] produces a multichannel figure
#' instead, with a macro `Summary` panel and one panel per cluster (see
#' Multichannel view of an mcml). That figure uses ggplot2 and accepts only
#' `type`, `trim`, `state_colors`, `na_color`, `main`, `time_label` (or `xlab`)
#' and the mcml options (`normalize`, `na`, `panel`, `expand`, `combine`,
#' `rest`, `rest_label`). For an `mcml`, `na_color` colours the missing band of
#' the distribution view only, and the heatmap and index views ignore it. Any
#' other argument supplied with an `mcml` is ignored with a warning, except
#' `periods`, which stops with an error. Every other figure uses base graphics.
#'
#' The plot describes the sequences and does not model them. Row order in a
#' heatmap comes from `sort` as a display choice, so blocks of similar rows
#' call for clustering with [build_clusters()] rather than acting as a
#' clustering on their own. `trim` changes only what is drawn, never the
#' underlying data.
#'
#' @details
#' ## Period blocks and inputs
#'
#' With `periods`, each actor-period pair must contain one sequence, and
#' missing actor or period values are rejected. A network not built with
#' `session = periods` has its sequences split by the period of every event.
#' Ticks mark the period boundaries, each label sits under its block, and
#' `tick` thins the labels. A `Date` column creates one block per calendar day
#' from first to last, whole numbers create one block per integer, factors
#' follow their levels (an unused level is an empty block), numbered labels
#' like `"day 1"` and `"day 10"` sort numerically, and other columns are
#' sorted. A day or number on which nobody acted is an empty block. Under
#' `period_unit = "day"`, `POSIXct` and text columns keep only observed values
#' without empty gap blocks, so convert them with `as.Date()` for calendar
#' days; `"week"` and `"month"` require date or `"2026-03-05"` text values and
#' include empty intervals.
#'
#' With `fill = "stretch"`, one step fills the block and three steps take a
#' third each, so the cell width differs between actors. With `fill = "pad"`, a
#' slot is the same step position for every actor, and minor ticks mark the
#' slots when there are at most 60 in all.
#'
#' A grouped network, clustering or mixture fit creates one panel per group or
#' cluster under `periods`, repeating an actor in each panel where they appear.
#' Heatmap dendrograms order each panel separately. Without `periods`, a
#' clustering with a distance matrix stays one carpet unless `group` is
#' supplied. An explicit `tree` always gives one carpet, and `group` with
#' `tree` is rejected in the heatmap.
#'
#' ## Trimming and palettes
#'
#' For `trim`, the first value may be a fraction in `(0, 1)` (keeping the
#' busiest time points or periods that reach that share of observed activity,
#' ties to the earlier slot) or `>= 1` (keeping the first that many slots).
#' With a fraction, the other time points are removed wherever they sit, and
#' the kept ones close up under their own labels. The second value shortens
#' each row within the kept span without dropping rows: `>= 1` keeps each row's
#' first that many observed states and a fraction its first share of them. The
#' rest of the row is drawn as missing. `NA` leaves an axis untouched.
#'
#' For `state_colors`, named entries override their matching keys, while an
#' unnamed vector gives one colour per state in `sort(unique(...))` order. Any
#' remaining keys receive Okabe-Ito colours in sorted key order, skipping
#' colours already assigned to named entries, so they can differ from their
#' default colours. With the states Active, Average and Disengaged,
#' `c(Active = "red")` gives Average and Disengaged `"#E69F00"` and
#' `"#56B4E9"`, the default colours of Active and Average. Name every key whose
#' colour must stay fixed.
#'
#' For an `mcml`, a cluster name colours its `Summary` band and its faded band
#' in the other panels, a group merged by `combine` is named by its label, and
#' `rest_label` is a key too.
#'
#' ## Multichannel view of an mcml
#'
#' An `mcml` built from sequences stores, for every cluster, the full sequence
#' matrix with other clusters' states blanked out. Each cluster acts as a
#' channel in a stacked figure:
#'
#' * `Summary`: The macro sequence showing each subject's cluster at every time
#'   point.
#' * Cluster panels: Each cluster's own states plus time subjects spend in
#'   other clusters.
#'
#' Options apply in order so each sees the previous result:
#'
#' 1. `combine` merges clusters into one channel throughout the figure without
#'    mutating `x`.
#' 2. `expand` opens clusters (including merged labels) into member states in
#'    `Summary` only.
#' 3. `rest` and `rest_label` control other-cluster bands
#'    (`"<cluster> (<rest_label>)"`, pooled `rest_label` or none).
#' 4. `na` (distribution only) keeps (`TRUE`) or drops (`FALSE`) the ended `NA`
#'    band, and without it every panel stacks to 100% unless `rest = "none"`;
#'    `normalize = TRUE` rescales cluster panels to their own states and
#'    ignores `rest` and `na`.
#'
#' `panel` selects `Summary` or cluster panels alone, and `trim` cuts the time
#' axis across all panels together.
#'
#' @param x The sequences to draw, or the multichannel figure of an `mcml` for
#'   `print()`. Supported inputs for `sequence_plot()` are:
#'   * Event log: A data frame with one row per action and `action` naming the
#'     action column (with `actor`, `time` and `order` as needed). It converts
#'     via [prepare()] into one row per actor, or per actor-period with
#'     `periods`.
#'   * Data frame or matrix: One row per sequence and one column per time point;
#'     for a data frame, `cols` names the position columns when they are not a
#'     numbered run.
#'   * Network: A network built from sequences, whose sequence data is drawn. A
#'     network without sequence data (built from a matrix) stops with an error,
#'     and a one-hot or association network stops with an error.
#'   * Clustering: Output from [build_clusters()], supplying its sequences,
#'     cluster assignments as groups and distance matrix as the heatmap
#'     dendrogram.
#'   * Grouped network: Output from [cluster_network()] or [build_network()] on a
#'     clustering, supplying the full sequences and assignments, or for a plain
#'     group split, the stacked group sequences labelled by group.
#'   * Mixture fit: Output from [build_mmm()], supplying its sequences (or those
#'     of its first component model when none are stored) with hard assignments
#'     as groups.
#'   * `tna`: A `tna` model whose integer-coded sequences decode to state labels.
#'     A `group_tna` draws as the group of networks from [as_netobject()], one
#'     panel per group.
#'   * `mcml`: Output from [build_mcml()] built from sequences (an `mcml` from a
#'     matrix stops with an error). It draws one panel per cluster plus a macro
#'     `Summary` panel. Heatmap and index views show each channel's own states
#'     solid and other clusters as a faded wash; the distribution view draws the
#'     stacked distribution, and `normalize = TRUE` gives a TraMineR-style
#'     `seqdplot` where each time point sums to `1`.
#' @param type Selects `"heatmap"` (default), `"index"` or `"distribution"`.
#'   Changing it switches between a dense row carpet, a gapped/ungapped grouped
#'   row carpet and a stacked state-share plot.
#' @param sort Controls row ordering in the heatmap and within each index
#'   panel. `"lcs"` (default) uses Ward (`ward.D2`) clustering on
#'   longest-common-subsequence distances, and `"hamming"`, `"osa"`, `"lv"`,
#'   `"dl"`, `"qgram"`, `"cosine"`, `"jaccard"` or `"jw"` do the same with that
#'   distance. `"frequency"` clusters by state counts, while `"start"` and
#'   `"end"` sort alphabetically from the first or last time point without a
#'   dendrogram. In the heatmap, a clustering input uses its own distance matrix
#'   with its linkage, or `ward.D2` when it was not clustered hierarchically (for
#'   example with the default `pam`), unless `tree` is set.
#' @param tree Supplies an `hclust`, `dendrogram` or `agnes` object with one
#'   leaf per row to order and draw the heatmap dendrogram, overriding `sort`.
#'   Default is `NULL`, so `sort` controls ordering.
#' @param group Sets one group label per sequence (`nrow(x)` values) to draw
#'   separate panels. Default `NULL` uses the groups of a grouped network or
#'   `group_tna` and the clusters of a clustering or mixture fit, or one panel
#'   otherwise. With `periods`, it names a column constant within actor and gives
#'   one panel per value; with an event log, it requires `periods`. Panels are
#'   titled by their group, and a bare number reads `"Cluster <number>"` unless
#'   it comes from a `group` column with `periods`.
#' @param periods Names a column in the event log or network metadata that
#'   splits each actor's sequence into period blocks of equal width, with one row
#'   per actor. Default `NULL` plots sequences as they are; setting it requires
#'   an event log with `actor` and `action` or an actor-based network, and limits
#'   `type` to `"heatmap"` or `"index"`.
#' @param period_unit Sets the block length for `periods`: `"day"` (default),
#'   `"week"` (Monday-labelled) or `"month"` (first-day-labelled). `"day"` keeps
#'   the column as given, whereas `"week"` and `"month"` require a `Date`, a
#'   `POSIXct` or `YYYY-MM-DD` text (anything else stops with an error) and show
#'   a week or month in which nobody acted as an empty block.
#' @param fill Controls how steps fill each block under `periods`: `"stretch"`
#'   (default) spreads steps across the block, while `"pad"` gives every block as
#'   many fixed slots as the busiest actor-period, with `NA` in unused slots.
#'   Repeats merge into one spell unless `cell_border` outlines each action, and
#'   setting `fill` without `periods` stops with an error (an `mcml` warns and
#'   ignores it).
#' @param actor,action,time,order Name event-log columns as in
#'   [build_network()], defaulting to `NULL` each. `action` marks `x` as an event
#'   log, `actor` groups rows by actor, and `time` and `order` order actions (row
#'   order is used otherwise). Without `periods`, a `time` column also splits an
#'   actor's actions into sessions at gaps over 15 minutes. `actor`, `time` or
#'   `order` without `action`, a column that is not in `x`, and a missing actor
#'   or period stop with an error.
#' @param scale,geom,na Passed to [distribution_plot()] for the distribution
#'   view: `scale` (`"proportion"`, the default, or `"count"`), `geom` (`"area"`,
#'   the default, or `"bar"`) and `na` (`TRUE` by default to show missing cells).
#'   For an `mcml` distribution, `na = FALSE` drops the ended band so active
#'   shares stack to 100% (in the cluster panels unless `rest = "none"`). A time
#'   point where no sequence is running stays empty.
#' @param normalize Controls whether an `mcml` distribution rescales each time
#'   point to sum to `1` within its channel (`TRUE`) or shows prevalence with an
#'   `NA` band (`FALSE`, default). Changing it to `TRUE` ignores `rest` and `na`
#'   in the cluster panels.
#' @param trim Cuts the time axis (one number) or both time and rows (two
#'   numbers) to limit long tails and short rows, defaulting to `NULL`. A
#'   fraction in `(0, 1)` keeps the busiest time points or period blocks holding
#'   that share of activity, `>= 1` keeps the first that many, and `NA` leaves an
#'   axis unchanged. It applies to all three views and to an `mcml`.
#' @param panel Chooses which panels an `mcml` distribution draws: `"both"`
#'   (default), `"summary"` or `"channels"`. Single-panel modes avoid shared
#'   state and cluster colours and add a default title; non-`"both"` values fail
#'   on `mcml` heatmaps and index plots.
#' @param expand Names `mcml` clusters whose member states appear individually
#'   in the `Summary` panel, or `"all"` / `TRUE` to expand all of them. Default
#'   `NULL` keys `Summary` by cluster and leaves cluster panels unchanged.
#' @param combine Merges `mcml` clusters into one channel, defaulting to
#'   `NULL`. A character vector merges one group and a list merges several,
#'   labelled by their names (by default `"A + B"`). Merged groups act as one
#'   cluster across panels and keys, and `expand` runs after merging. An unknown
#'   cluster, a group of fewer than two, or a cluster in two groups stops with an
#'   error.
#' @param rest Sets how each `mcml` cluster panel shows time spent in other
#'   clusters: `"clusters"` (default), `"pooled"` or `"none"`. `"none"` also
#'   drops the `NA` band in distribution views, leaving height equal to the share
#'   of subjects in that cluster. The `Summary` panel is unaffected.
#' @param rest_label Sets the legend label for other-cluster time in an `mcml`,
#'   defaulting to `"Other states"`. It cannot match a state name, cluster name
#'   or `"NA"`, and using `combine`, `expand`, `rest` or `rest_label` on
#'   non-`mcml` inputs stops with an error.
#' @param trim_clusterwise Decides whether fractional `trim` on a grouped view
#'   without `periods` uses one pooled cut (`FALSE`, default) or per-group cuts
#'   (`TRUE`). `FALSE` keeps all panels at the same width with aligned time axes,
#'   `TRUE` can give panels of different widths, and absolute `trim` ignores it.
#' @param row_gap Sets the vertical gap between index-view rows as a fraction
#'   of row height in `[0, 1)`. Default `0` keeps rows flush; larger values like
#'   `0.15` add visible dividers.
#' @param dendrogram_width Sets the heatmap dendrogram width against a carpet
#'   width of `4`, defaulting to `1.2`. It applies only when a dendrogram is
#'   drawn.
#' @param k Sets the number of clusters (`2` to `nrow - 1`) used to cut the
#'   heatmap dendrogram with horizontal lines. Default `NULL` draws no cuts, and
#'   panels with `k` rows or fewer get no lines. It is ignored without a
#'   dendrogram and in the other views.
#' @param k_color Sets the colour of the dendrogram cut lines, defaulting to
#'   `"white"`. Changing it alters separator contrast over the carpet.
#' @param k_line_width Sets the line width of the dendrogram cut lines,
#'   defaulting to `2.5`. Changing it thickens or thins the separators.
#' @param state_colors Sets fill colours as an unnamed vector in
#'   `sort(unique(...))` order or a named lookup, defaulting to `NULL` (which
#'   reads [set_state_colors()] on `x` if present). Unnamed keys receive
#'   Okabe-Ito colours (repeating after nine), unused names drop with a message,
#'   and `mcml` names can target clusters or combined labels.
#' @param na_color Sets the colour for missing cells, defaulting to `"grey90"`
#'   (`"white"` with `periods` unless supplied). For `mcml` objects, it affects
#'   only the distribution missing band.
#' @param cell_border Sets the border colour around each cell, defaulting to
#'   `NA` (no border). Supplying `"white"` outlines discrete steps in `periods`
#'   views.
#' @param frame Controls whether a border box surrounds each panel (`FALSE` by
#'   default). Axis ticks and labels still appear when `FALSE`.
#' @param width,height Set graphics device dimensions in inches in interactive
#'   sessions, defaulting to `NULL`. Supplying either opens a new device (the
#'   other defaults to `7`); knitr chunks ignore them in favour of `fig.width`
#'   and `fig.height`.
#' @param main Sets the overall plot title, defaulting to `NULL` (showing only
#'   `n = N` when `show_n = TRUE`). With multiple groups it appears once above
#'   the panels, and is omitted when `combined = FALSE`.
#' @param show_n Controls whether `"(n = N)"` is appended to titles (`TRUE` by
#'   default). Setting `FALSE` removes sample-size suffixes.
#' @param time_label,xlab Set the x-axis label (`xlab` wins when both are
#'   given), defaulting to `"Time"` or the `periods` column name. Changing them
#'   renames the horizontal axis.
#' @param y_label,ylab Set the distribution y-axis label (`ylab` wins as an
#'   alias), defaulting to `NULL` (`"Proportion"` or `"Count"` from `scale`).
#'   Changing them overrides the default axis text.
#' @param tick Labels every `tick`-th time point on the x-axis. Default `NULL`
#'   thins labels to about 15.
#' @param ncol,nrow Set the panel grid for grouped views, defaulting to `NULL`.
#'   For `G` groups, `ncol` is then `ceiling(sqrt(G))` and `nrow` is
#'   `ceiling(G / ncol)`; with one given, the other follows. `ncol * nrow` must
#'   be at least `G`, also with `combined = FALSE`, where the grid does not
#'   affect the layout.
#' @param combined Controls whether grouped views share one figure (`TRUE`,
#'   default) or draw one page per group (`FALSE`). Single-group figures ignore
#'   it.
#' @param legend Sets legend placement to `"right"`, `"bottom"` or `"none"`.
#'   Default `NULL` resolves to `"right"` for every view.
#' @param legend_size Sets legend text size, defaulting to `NULL` (scaled with
#'   device width between `0.65` and `1.2`). Supplying a value fixes the text
#'   scale.
#' @param legend_title Sets the legend title, defaulting to `NULL` (no title).
#'   Changing it adds a heading above the swatches.
#' @param legend_ncol Sets the number of legend columns, defaulting to `NULL`
#'   (one row at bottom, one column at right). Changing it wraps swatches into
#'   the requested columns.
#' @param legend_border Sets swatch border colours in the legend, defaulting to
#'   `NA` (no border). Changing it outlines each key box.
#' @param legend_bty Sets the legend box style to `"n"` (no box, default) or
#'   `"o"` (boxed). Changing it toggles the outer legend frame.
#' @param cols Names position columns for a wide data frame, defaulting to
#'   `NULL`. It is required when columns are not a numbered run (`T1`, `T2`,
#'   ...), when a column is named `action`, or when extra columns sit beside
#'   them. Given for any other input it stops with an error, except for an
#'   `mcml`, which ignores it with a warning.
#' @param ... Ignored by the `print()` method.
#' @return
#' For an `mcml`, returns the stacked multichannel figure with one legend per
#' channel: a `gtable` when more than one channel is drawn, or a `ggplot` when
#' `panel = "summary"` leaves one channel. Its `print()` method draws on a new
#' page and returns its input invisibly.
#'
#' For all other inputs, draws with base graphics and invisibly returns a list
#' whose entries depend on the view:
#'
#' * Heatmap: `ord` (the row order plotted, as integer indices), `codes` (the
#'   integer-coded, trimmed sequence matrix), `palette`, `levels` (the state
#'   labels, parallel to `palette`), `sort_used` (the ordering applied,
#'   `"net_clustering"` when a clustering dendrogram is used), plus `groups`
#'   (the panel labels) and `orders` (the row indices of each panel) when
#'   grouped.
#' * Index: `codes`, `palette`, `levels`, `orders` (one row order per panel,
#'   indexing the original rows) and `groups`.
#' * Periods: `ord` (the row order of the actors), `codes` (one row per actor
#'   and one column per period slot in the `fill = "pad"` layout, named
#'   `"<period>.<slot>"`), `palette`, `levels`, `periods` (the period labels in
#'   plotted order, after `trim`) and `fill`, plus `groups` and `orders` when
#'   there is one panel per group.
#' * Distribution: `counts`, `proportions`, `levels`, `palette` and `groups`
#'   from [distribution_plot()].
#' @seealso
#' `distribution_plot`, `build_clusters`, `build_mcml`
#' @examples
#' sequence_plot(trajectories)
#'
#' \donttest{
#' sequence_plot(trajectories, type = "index")
#' sequence_plot(trajectories, type = "distribution")
#'
#' # One row per student, one block per day; each day's actions fill it.
#' daily <- data.frame(
#'   student = rep(c("s1", "s2", "s3"), times = c(5, 9, 6)),
#'   day     = c("d1", "d2", "d2", "d3", "d3",
#'               "d1", "d1", "d2", "d2", "d2", "d3", "d3", "d3", "d3",
#'               "d1", "d1", "d1", "d2", "d3", "d3"),
#'   action  = c("plan", "read", "write", "read", "plan",
#'               "read", "read", "plan", "write", "write", "read", "plan",
#'               "write", "read", "plan", "plan", "write", "read", "write",
#'               "read"))
#' sequence_plot(daily, actor = "student", action = "action", periods = "day")
#' sequence_plot(daily, actor = "student", action = "action", periods = "day",
#'               fill = "pad", type = "index")
#'
#' # The same from a network built with the period as its session.
#' daily_net <- build_network(daily, method = "relative", actor = "student",
#'                            action = "action", session = "day")
#' sequence_plot(daily_net, periods = "day")
#'
#' # A grouped network gives one panel per group.
#' daily$class <- ifelse(daily$student == "s3", "B", "A")
#' class_net <- build_network(daily, method = "relative", actor = "student",
#'                            action = "action", session = "day",
#'                            group = "class")
#' sequence_plot(class_net, periods = "day")
#'
#' # Multichannel MCML view: one channel per cluster + a macro Summary.
#' fit <- build_mcml(
#'   group_regulation_long,
#'   clusters = list(Cognitive  = c("discuss", "synthesis", "consensus", "cohesion"),
#'                   Regulation = c("plan", "monitor", "adapt", "coregulate"),
#'                   Affective  = "emotion"),
#'   actor = "Actor", action = "Action", time = "Time")
#' sequence_plot(fit)                                          # multichannel carpet
#'
#' # Shape the multichannel view (see the section above).
#' sequence_plot(fit, type = "distribution",
#'               combine = list(Task = c("Cognitive", "Regulation")),
#'               expand = "Task")                              # merge, then open
#'
#' # Colour by name: one state, one cluster, one combined group. Everything
#' # not named takes the next free colour.
#' sequence_plot(fit, type = "distribution",
#'               combine = list(Task = c("Cognitive", "Regulation")),
#'               state_colors = c(Task = "#0072B2", Affective = "#D55E00",
#'                                emotion = "#CC79A7"))
#' }
#' @export
sequence_plot <- function(x,
                          type             = c("heatmap", "index",
                                               "distribution"),
                          sort             = c("lcs", "frequency",
                                               "start", "end",
                                               "hamming", "osa", "lv", "dl",
                                               "qgram", "cosine",
                                               "jaccard", "jw"),
                          tree             = NULL,
                          group            = NULL,
                          periods          = NULL,
                          period_unit      = c("day", "week", "month"),
                          fill             = c("stretch", "pad"),
                          actor            = NULL,
                          action           = NULL,
                          time             = NULL,
                          order            = NULL,
                          scale            = c("proportion", "count"),
                          geom             = c("area", "bar"),
                          na               = TRUE,
                          normalize        = FALSE,
                          trim             = NULL,
                          panel            = c("both", "summary",
                                               "channels"),
                          expand           = NULL,
                          combine          = NULL,
                          rest             = c("clusters", "pooled", "none"),
                          rest_label       = "Other states",
                          trim_clusterwise = FALSE,
                          row_gap          = 0,
                          dendrogram_width = 1.2,
                          k                = NULL,
                          k_color          = "white",
                          k_line_width     = 2.5,
                          state_colors     = NULL,
                          na_color         = "grey90",
                          cell_border      = NA,
                          frame            = FALSE,
                          width            = NULL,
                          height           = NULL,
                          main             = NULL,
                          show_n           = TRUE,
                          time_label       = "Time",
                          xlab             = NULL,
                          y_label          = NULL,
                          ylab             = NULL,
                          tick             = NULL,
                          ncol             = NULL,
                          nrow             = NULL,
                          combined         = TRUE,
                          legend           = NULL,
                          legend_size      = NULL,
                          legend_title     = NULL,
                          legend_ncol      = NULL,
                          legend_border    = NA,
                          legend_bty       = "n",
                          cols             = NULL) {

  type <- match.arg(type)
  sort <- match.arg(sort)
  # A palette attached with set_state_colors() is the object's own default;
  # an explicit `state_colors` still wins for this one figure.
  state_colors <- .with_override(x, state_colors)
  .assert(
    "`combined` must be TRUE or FALSE" =
      is.logical(combined) && length(combined) == 1L && !is.na(combined),
    "`trim_clusterwise` must be TRUE or FALSE" =
      is.logical(trim_clusterwise) && length(trim_clusterwise) == 1L)
  if (is.null(legend)) legend <- "right"
  legend <- match.arg(legend, c("bottom", "right", "none"))
  if (!is.null(xlab)) time_label <- xlab

  # mcml: multichannel sequence / distribution plot (ggplot, faceted by
  # cluster-channel). Self-contained path; returns a ggplot object.
  if (!inherits(x, "mcml") &&
      (!is.null(combine) || !is.null(expand) || !missing(rest) ||
       !missing(rest_label))) {
    stop(errorCondition(
      paste0(
        "`combine`, `expand`, `rest` and `rest_label` apply to an mcml ",
        "(from build_mcml()); got '",
        class(x)[1L],
        "'."),
      class = "nestimate_bad_input", call = NULL))
  }
  if (inherits(x, "mcml") && !is.null(periods)) {
    .period_bad_input(paste0("`periods` needs a netobject built with ",
                             "`actor =` and `session =`, not an mcml."))
  }
  if (inherits(x, "mcml")) {
    .seqplot_mcml_ignored(names(match.call())[-1L])
    return(.sequence_plot_mcml(
      x, type = type, normalize = isTRUE(normalize),
      state_colors = state_colors, na_color = na_color,
      main = main, time_label = time_label, trim = trim,
      panel = match.arg(panel), expand = expand, combine = combine,
      rest = match.arg(rest), na = na, rest_label = rest_label))
  }

  if (is.null(periods) && !missing(fill)) {
    .period_bad_input("`fill` applies only with `periods`.")
  }
  if (!is.null(periods) && type == "distribution") {
    .period_bad_input(paste0("`periods` works with type = \"heatmap\" or ",
                             "\"index\"."))
  }

  .refuse_onehot_network(x, "sequence_plot()")
  .refuse_binary_matrix(x, "sequence_plot()", takes_cols = TRUE)
  if (is.data.frame(x) && !inherits(x, "nestimate_data")) {
    .check_declared_columns(x, "sequence_plot()", action = action, actor = actor,
                            time = time, order = order, cols = cols)
    # as.data.frame() first: on a data.table, x[cols] is a join, not a
    # column selection
    if (!is.null(cols)) x <- as.data.frame(x, stringsAsFactors = FALSE)[cols]
  } else if (!is.null(cols)) {
    stop(errorCondition("`cols` applies to a wide data frame.",
                        class = "nestimate_bad_input", call = NULL))
  }

  # Long data (one row per action): `action =` names the action column and
  # prepare() turns it into one sequence per actor (or actor-period).
  long <- NULL
  if (!is.null(action)) {
    if (!is.null(group) && is.null(periods)) {
      .period_bad_input(paste0("`group` is one value per sequence, so it ",
                               "cannot be combined with long data ",
                               "(`action =`) unless `periods` is given, ",
                               "when it names a column of the data."))
    }
    long <- .seqplot_from_long(x, actor = actor, action = action,
                               time = time, order = order, periods = periods,
                               group = group)
    if (is.null(periods)) x <- long$data
  } else if (!is.null(actor) || !is.null(time) || !is.null(order)) {
    .period_bad_input(paste0("`actor`, `time` and `order` describe long ",
                             "data; name the action column with `action =` ",
                             "too."))
  }

  if (is.data.frame(x) && is.null(action) && is.null(cols) &&
      !inherits(x, "nestimate_data")) {
    # `group` names a column only with `periods`; otherwise it holds one
    # value per sequence, and a value that happens to equal a column name
    # must not exempt that column from the guard
    .refuse_undeclared_roles(x, "sequence_plot()",
                             taken = if (!is.null(periods)) group,
                             whole_frame = TRUE)
  }

  # Open a new device when width/height supplied (interactive use). In
  # knitr, set fig.width / fig.height in the chunk header instead - this
  # call would open a detached device the chunk won't capture.
  if (interactive() && (!is.null(width) || !is.null(height))) {
    grDevices::dev.new(width  = if (!is.null(width))  width  else 7,
                       height = if (!is.null(height)) height else 7,
                       noRStudioGD = TRUE)
  }

  # Adaptive legend_size: measured against the *actual* device dimensions,
  # so the same call produces a proportional legend on a 7-inch knitr figure
  # and on a 12-inch interactive window.
  legend_size <- .auto_legend_size(legend_size)

  if (type == "distribution") {
    return(distribution_plot(
      x, group = group, scale = match.arg(scale), geom = match.arg(geom),
      na = na, trim = trim, trim_clusterwise = trim_clusterwise,
      state_colors = state_colors, na_color = na_color,
      frame = frame,
      main = main, show_n = show_n,
      time_label = time_label, y_label = y_label, ylab = ylab,
      tick = tick, ncol = ncol, nrow = nrow, combined = combined,
      legend = legend, legend_size = legend_size,
      legend_title = legend_title, legend_ncol = legend_ncol,
      legend_border = legend_border, legend_bty = legend_bty,
      cols = if (is.data.frame(x)) names(x)))
  }

  if (!is.null(periods)) {
    if (missing(time_label) && is.null(xlab)) time_label <- periods
    # Empty period space is white: the grey NA fill reads as a state when
    # Okabe-Ito deals grey (#999999) to the eighth state.
    if (missing(na_color)) na_color <- "white"
    return(.sequence_plot_periods(
      long %||% .seqplot_from_network(x, periods), periods = periods,
      period_unit = match.arg(period_unit), fill = match.arg(fill),
      type = type, sort = sort,
      tree = tree, dendrogram_width = dendrogram_width, k = k,
      k_color = k_color, k_line_width = k_line_width, row_gap = row_gap,
      state_colors = state_colors, na_color = na_color,
      cell_border = cell_border, frame = frame, main = main,
      show_n = show_n, time_label = time_label, tick = tick,
      legend = legend, legend_size = legend_size,
      legend_title = legend_title, legend_ncol = legend_ncol,
      legend_border = legend_border, legend_bty = legend_bty, trim = trim,
      group = group, ncol = ncol, nrow = nrow, combined = combined))
  }

  if (type == "heatmap") {
    return(.sequence_plot_heatmap(
      x, sort, tree, group, dendrogram_width, k, k_color, k_line_width,
      state_colors, na_color, cell_border, frame,
      main, show_n, time_label, tick, ncol, nrow, combined,
      legend, legend_size, legend_title, legend_ncol,
      legend_border, legend_bty, trim, trim_clusterwise))
  }

  .sequence_plot_index(
    x, sort, group, row_gap,
    state_colors, na_color, cell_border, frame,
    main, show_n, time_label, tick, ncol, nrow, combined,
    legend, legend_size, legend_title, legend_ncol,
    legend_border, legend_bty, trim, trim_clusterwise)
}


# An mcml is drawn by the ggplot multichannel path, which reads only the
# arguments below; any other argument the caller set is named in a warning.
.seqplot_mcml_ignored <- function(given) {
  used <- c("x", "type", "normalize", "state_colors", "na_color", "main",
            "time_label", "xlab", "trim", "panel", "expand", "combine",
            "rest", "na", "rest_label", "periods")
  ignored <- setdiff(given[nzchar(given)], used)
  if (length(ignored)) {
    warning(warningCondition(
      paste0("sequence_plot(): ",
             if (length(ignored) == 1L) "this argument is" else
               "these arguments are",
             " ignored for an mcml: ",
             paste0("`", ignored, "`", collapse = ", "), "."),
      class = "nestimate_ignored_argument", call = NULL))
  }
  invisible(ignored)
}


# Stack the sequences of several groups. A group whose longest sequence is
# shorter has fewer position columns; it is filled up with NA, position by
# position, under the column names of the longest group.
#' @noRd
.stack_positions <- function(parts) {
  widths <- vapply(parts, NCOL, integer(1))
  if (length(unique(widths)) == 1L) return(do.call(rbind, parts))
  cols <- colnames(parts[[which.max(widths)]])
  do.call(rbind, lapply(parts, \(p) {
    p <- as.data.frame(p, stringsAsFactors = FALSE)
    p[seq.int(ncol(p) + 1L, length.out = length(cols) - ncol(p))] <- NA
    stats::setNames(p, cols)
  }))
}

# ---- Panels shared by the index, heatmap and period views ------------------
# The panel grid for G groups: what is not given follows from the other.
#' @noRd
.panel_grid <- function(G, ncol, nrow) {
  if (is.null(ncol) && is.null(nrow)) ncol <- as.integer(ceiling(sqrt(G)))
  if (is.null(ncol)) ncol <- as.integer(ceiling(G / nrow))
  if (is.null(nrow)) nrow <- as.integer(ceiling(G / ncol))
  .assert("`ncol` * `nrow` must be at least the number of groups" =
            ncol * nrow >= G)
  list(ncol = ncol, nrow = nrow)
}

# Outer margins: the legend's side, and room above the panels for `main`.
#' @noRd
.panel_oma <- function(oma, legend, outer_main) {
  c(if (legend == "bottom") oma[["oma_b"]] else 0.3, 0.3,
    if (outer_main) 2 else 0.3,
    if (legend == "right") oma[["oma_r"]] else 0.3)
}

# A page of G carpets on `grid`, each with a dendrogram cell on its left when
# `has_tree`. The text size follows the panels, not the dendrogram cells.
#' @noRd
.heatmap_layout <- function(G, grid, has_tree, dendrogram_width) {
  if (G == 1L && !has_tree) return(invisible(NULL))
  cells <- matrix(c(seq_len(G), integer(grid$nrow * grid$ncol - G)),
                  nrow = grid$nrow, ncol = grid$ncol, byrow = TRUE)
  if (has_tree) {
    wide  <- cells[, rep(seq_len(grid$ncol), each = 2L), drop = FALSE]
    cells <- ifelse(wide == 0L, 0L,
                    2L * wide - rep(c(1L, 0L), each = grid$nrow))
  }
  graphics::layout(cells, widths = if (has_tree)
    rep(c(dendrogram_width, 4), grid$ncol) else rep(1, grid$ncol))
  graphics::par(cex = if (grid$ncol > 2L || grid$nrow > 2L) 0.66 else
    if (grid$ncol == 2L && grid$nrow == 2L) 0.83 else 1)
  invisible(NULL)
}

# The dendrogram cell of one carpet; empty for a panel of one row.
#' @noRd
.heatmap_tree <- function(tree, n_rows, mar_bottom, mar_top) {
  # mar[4] = 0.3: leave a sliver of room for the root branch, otherwise
  # the joining line where all clades merge gets clipped at the panel
  # boundary. `ylim = c(0.5, n_rows + 0.5)` aligns leaves with image
  # cells (which span y = 0.5 .. n_rows + 0.5).
  graphics::par(mar = c(mar_bottom, 0.5, mar_top, 0.3))
  if (is.null(tree)) return(graphics::plot.new())
  graphics::plot(tree, horiz = TRUE, axes = FALSE, yaxs = "i",
                 ylim = c(0.5, n_rows + 0.5),
                 leaflab = "none", xlab = "", ylab = "")
}

# Cluster separators: cut the dendrogram into k groups and draw a line where
# group membership changes in the plotted row order. A panel with k rows or
# fewer has nothing to separate.
#' @noRd
.heatmap_separators <- function(tree, ord, k, k_color, k_line_width) {
  if (is.null(k) || is.null(tree) || k >= length(ord)) return(invisible(NULL))
  mem <- stats::cutree(stats::as.hclust(tree), k = as.integer(k))[ord]
  boundaries <- which(diff(mem) != 0L)
  if (length(boundaries) > 0L) {
    graphics::abline(h = boundaries + 0.5, col = k_color, lwd = k_line_width)
  }
  invisible(NULL)
}

#' @noRd
.check_heatmap_k <- function(k, n_rows) {
  if (is.null(k)) return(invisible(NULL))
  .assert(
    "`k` must be a single number from 2 to one less than the number of rows" =
      is.numeric(k) && length(k) == 1L && !is.na(k) && k >= 2L && k < n_rows)
}

# One dendrogram spans one carpet, so it cannot order several panels.
#' @noRd
.refuse_tree_with_group <- function(tree, group) {
  if (is.null(tree) || is.null(group)) return(invisible(NULL))
  stop(errorCondition(
    paste0("`tree` orders all rows of one heatmap, so it cannot be combined ",
           "with `group`. Give one of them."),
    class = "nestimate_bad_input", call = NULL))
}


# ---- Heatmap (dense carpet with optional dendrogram, one panel per group) --
.sequence_plot_heatmap <- function(x, sort, tree, group, dendrogram_width,
                                   k, k_color, k_line_width,
                                   state_colors, na_color, cell_border, frame,
                                   main, show_n, time_label, tick,
                                   ncol, nrow, combined,
                                   legend, legend_size, legend_title,
                                   legend_ncol, legend_border, legend_bty,
                                   trim = NULL, trim_clusterwise = FALSE) {

  .refuse_tree_with_group(tree, group)
  # Extract data from various input types
  extracted  <- .extract_seqplot_input(x, group)
  clustering <- extracted$clustering
  x          <- extracted$data
  distance   <- if (is.null(tree)) clustering$distance
  # A tree over all rows (given, or a clustering's own) needs one carpet;
  # any other grouping gets one panel per group.
  if (is.null(group) && is.null(tree) && is.null(distance)) {
    group <- extracted$group
  }
  if (!is.null(group)) {
    .assert("`group` must have one value per sequence (row of `x`)" =
              length(group) == nrow(x))
  }
  hc_method <- if (isTRUE(clustering$method %in%
                          c("ward.D", "ward.D2", "single", "complete",
                            "average", "mcquitty", "median", "centroid"))) {
    clustering$method
  } else "ward.D2"

  tr         <- .trim_axes(trim)
  enc        <- .encode_states(x)
  full_codes <- enc$codes
  levels_all <- enc$levels
  global_keep <- .trim_keep(full_codes, tr$cols)
  groups <- if (is.null(group)) factor(rep("all", nrow(full_codes))) else
    droplevels(as.factor(group))
  group_levels <- levels(groups)
  G <- length(group_levels)

  # Ordered before the row half of `trim`, so a row ending earlier stays put.
  panels <- lapply(group_levels, function(g) {
    rows <- which(groups == g)
    sub  <- full_codes[rows, , drop = FALSE]
    keep <- if (isTRUE(trim_clusterwise) && G > 1L)
      .trim_keep(sub, tr$cols) else global_keep
    sub  <- .trim_columns(sub, keep)
    row_tree <- if (!is.null(distance) && length(rows) > 1L) {
      stats::hclust(stats::as.dist(as.matrix(distance)[rows, rows]),
                    method = hc_method)
    } else tree
    ord <- .row_order(sub, sort, row_tree, levels_all)
    if (length(ord) != length(rows)) {
      stop(errorCondition(sprintf("`tree` has %d leaves but `x` has %d rows.",
                                  length(ord), length(rows)),
                          class = "nestimate_bad_input", call = NULL))
    }
    list(sub = .trim_rows_blank(sub, tr$rows)[ord, , drop = FALSE],
         ord = as.integer(ord), order = rows[ord], tree = attr(ord, "tree"))
  })
  has_tree <- !all(vapply(panels, \(p) is.null(p$tree), logical(1)))
  if (has_tree) .check_heatmap_k(k, nrow(full_codes))

  .report_unused_colors(state_colors, levels_all)
  palette <- .state_palette(state_colors, length(levels_all), levels_all)
  grid <- .panel_grid(G, ncol, nrow)
  if (!combined || G == 1L) grid <- list(ncol = 1L, nrow = 1L)

  op <- graphics::par(no.readonly = TRUE); on.exit(graphics::par(op), add = TRUE)
  oma <- .legend_oma_size(levels_all, legend, legend_size,
                          legend_ncol, legend_title)
  outer_main <- combined && G > 1L && !is.null(main)
  new_page <- function() {
    graphics::par(oma = .panel_oma(oma, legend, outer_main))
    .heatmap_layout(if (combined) G else 1L, grid, has_tree, dendrogram_width)
  }
  draw_legend <- function() {
    if (legend == "none") return(invisible(NULL))
    .draw_legend_in_oma(levels_all, palette, legend, legend_size,
                        legend_ncol, legend_title, legend_border, legend_bty)
  }
  new_page()
  mar_bottom <- if (!is.null(time_label) && nzchar(time_label)) 3 else 1
  mar_top    <- if (!is.null(main) || isTRUE(show_n) || G > 1L) 2.5 else 1.5

  lapply(seq_len(G), function(g_idx) {
    panel  <- panels[[g_idx]]
    codes  <- panel$sub
    n_rows <- nrow(codes); n_cols <- ncol(codes)
    if (!combined && g_idx > 1L) new_page()
    if (has_tree) .heatmap_tree(panel$tree, n_rows, mar_bottom, mar_top)
    graphics::par(mar = c(mar_bottom, if (has_tree) 0 else 2, mar_top, 1))
    graphics::plot.new()
    graphics::plot.window(xlim = c(0.5, n_cols + 0.5),
                          ylim = c(0.5, n_rows + 0.5), yaxs = "i", xaxs = "i")
    graphics::rect(0.5, 0.5, n_cols + 0.5, n_rows + 0.5,
                   col = na_color, border = NA)
    # useRaster = TRUE: render as bitmap instead of one polygon per cell.
    # Massively smaller output, crisper on hi-DPI displays, fine for our
    # uniform grid. Safe: image() itself decides not to raster if the
    # device can't handle it.
    # breaks pin code k to palette[k]; without them image() rescales to the
    # codes present, so a trimmed carpet missing some states is mis-coloured.
    graphics::image(x = seq_len(n_cols), y = seq_len(n_rows),
                    z = t(codes), col = palette, add = TRUE, useRaster = TRUE,
                    breaks = seq_len(length(palette) + 1L) - 0.5)
    if (isTRUE(frame)) graphics::box()
    ticks <- .tick_positions(n_cols, tick, colnames(codes))
    graphics::axis(1, at = ticks$at, labels = ticks$labels,
                   mgp = c(1, 0.5, 0), lwd = if (isTRUE(frame)) 1 else 0,
                   lwd.ticks = 1)
    if (!is.null(time_label) && nzchar(time_label)) {
      graphics::mtext(time_label, side = 1, line = 1.7)
    }
    if (!is.na(cell_border)) {
      graphics::abline(v = seq(0.5, n_cols + 0.5, 1),
                       col = cell_border, lwd = 0.3)
      graphics::abline(h = seq(0.5, n_rows + 0.5, 1),
                       col = cell_border, lwd = 0.3)
      if (isTRUE(frame)) graphics::box()
    }
    .heatmap_separators(panel$tree, panel$ord, k, k_color, k_line_width)
    title <- .title_line(
      if (G > 1L) .group_panel_label(group_levels[g_idx]) else main,
      show_n, n_rows)
    if (!is.null(title)) {
      graphics::mtext(title, side = 3, line = if (G > 1L) 0.5 else 1,
                      font = 2, cex = if (G > 1L) 0.9 else 1)
    }
    if (!combined) draw_legend()
  })
  if (outer_main) {
    graphics::mtext(main, side = 3, line = 0.5, font = 2, outer = TRUE)
  }
  if (combined) draw_legend()

  out <- list(ord = unlist(lapply(panels, `[[`, "order")),
              codes = .trim_rows_blank(.trim_columns(full_codes, global_keep),
                                       tr$rows),
              palette = palette, levels = levels_all,
              sort_used = if (is.null(distance)) sort else "net_clustering")
  if (!is.null(group)) {
    out$orders <- lapply(panels, `[[`, "order")
    out$groups <- group_levels
  }
  invisible(out)
}


# ---- Index (gapped per-row bars, optional facet grid) ---------------------
.sequence_plot_index <- function(x, sort, group, row_gap,
                                 state_colors, na_color, cell_border, frame,
                                 main, show_n, time_label, tick, ncol, nrow,
                                 combined,
                                 legend, legend_size, legend_title,
                                 legend_ncol, legend_border, legend_bty,
                                 trim = NULL, trim_clusterwise = FALSE) {

  .assert(
    "`row_gap` must be a single number from 0 up to, but not including, 1" =
      is.numeric(row_gap) && length(row_gap) == 1L && !is.na(row_gap) &&
      row_gap >= 0 && row_gap < 1)

  # Extract data and group from various input types. Panels are "clusters"
  # only when the grouping is the input's own clustering, not a `group` given.
  group_given <- !is.null(group)
  extracted <- .extract_seqplot_input(x, group)
  x <- extracted$data
  group <- extracted$group

  if (!is.null(group)) {
    .assert("`group` must have one value per sequence (row of `x`)" =
              length(group) == nrow(x))
    group <- as.factor(group)
  }

  tr         <- .trim_axes(trim)
  enc        <- .encode_states(x)
  full_codes <- enc$codes
  levels_all <- enc$levels
  .report_unused_colors(state_colors, levels_all)
  palette    <- .state_palette(state_colors, length(levels_all), levels_all)
  # One global set of columns keeps every panel the same width (aligned axes).
  # With trim_clusterwise = TRUE each group judges the columns on its own
  # activity instead, so panels can end up different widths.
  global_keep <- .trim_keep(full_codes, tr$cols)
  groups <- if (is.null(group)) factor(rep("all", nrow(full_codes))) else group
  group_levels <- levels(groups)
  G            <- length(group_levels)
  group_sizes  <- vapply(group_levels,
                         function(g) sum(groups == g), integer(1))

  # Per-group: crop columns (own set if clusterwise, else the global set), then
  # order rows within the cropped view, before the row half of `trim` so a row
  # ending earlier stays put. `order` keeps the global row indices so the
  # returned `orders` still maps back to the input rows.
  panels <- lapply(group_levels, function(g) {
    rows <- which(groups == g)
    sub  <- full_codes[rows, , drop = FALSE]
    keep <- if (isTRUE(trim_clusterwise)) .trim_keep(sub, tr$cols) else
      global_keep
    sub  <- .trim_columns(sub, keep)
    ord  <- .row_order(sub, sort, tree = NULL, levels_all)
    sub  <- .trim_rows_blank(sub, tr$rows)
    list(sub = sub[ord, , drop = FALSE], order = rows[ord])
  })

  if (is.null(ncol) && is.null(nrow)) {
    ncol <- as.integer(ceiling(sqrt(G)))
    nrow <- as.integer(ceiling(G / ncol))
  } else if (is.null(ncol)) {
    ncol <- as.integer(ceiling(G / nrow))
  } else if (is.null(nrow)) {
    nrow <- as.integer(ceiling(G / ncol))
  }
  .assert("`ncol` * `nrow` must be at least the number of groups" =
            ncol * nrow >= G)

  op <- graphics::par(no.readonly = TRUE); on.exit(graphics::par(op), add = TRUE)
  oma <- .legend_oma_size(levels_all, legend, legend_size,
                          legend_ncol, legend_title)
  outer_main <- combined && G > 1L && !is.null(main)
  graphics::par(oma = .panel_oma(oma, legend, outer_main))
  use_layout <- combined && nrow * ncol > 1L
  if (use_layout) {
    lm <- matrix(c(seq_len(G), integer(nrow * ncol - G)),
                 nrow = nrow, ncol = ncol, byrow = TRUE)
    graphics::layout(lm)
  }

  mar_bottom <- if (!is.null(time_label) && nzchar(time_label)) 3 else 1
  mar_top    <- if (!is.null(main) || isTRUE(show_n) || G > 1L) 2.5 else 1.5

  invisible(lapply(seq_len(G), function(g_idx) {
    g    <- group_levels[g_idx]
    sub  <- panels[[g_idx]]$sub
    nN   <- nrow(sub)
    nc   <- ncol(sub)
    ticks <- .tick_positions(nc, tick, colnames(sub))

    if (!combined && g_idx > 1L) {
      graphics::par(oma = .panel_oma(oma, legend, outer_main))
    }
    graphics::par(mar = c(mar_bottom, 2, mar_top, 1))
    graphics::plot.new()
    graphics::plot.window(xlim = c(0.5, nc + 0.5),
                          ylim = c(0.5, nN + 0.5), yaxs = "i", xaxs = "i")

    # Fill whole panel with na_color so NA cells show through.
    graphics::rect(0.5, 0.5, nc + 0.5, nN + 0.5,
                   col = na_color, border = NA)

    # Vectorised per-cell rects with a vertical gap.
    ts <- rep(seq_len(nc), each  = nN)
    ss <- rep(seq_len(nN), times = nc)
    cell_col <- palette[as.vector(sub)]
    keep <- !is.na(cell_col)
    graphics::rect(xleft   = ts[keep] - 0.5,
                   ybottom = ss[keep] - 0.5 + row_gap / 2,
                   xright  = ts[keep] + 0.5,
                   ytop    = ss[keep] + 0.5 - row_gap / 2,
                   col     = cell_col[keep],
                   border  = if (is.na(cell_border)) NA else cell_border,
                   lwd     = 0.3)
    if (isTRUE(frame)) graphics::box()
    graphics::axis(1, at = ticks$at, labels = ticks$labels,
                   mgp = c(1, 0.5, 0),
                   lwd = if (isTRUE(frame)) 1 else 0, lwd.ticks = 1)
    if (!is.null(time_label) && nzchar(time_label)) {
      graphics::mtext(time_label, side = 1, line = 1.7)
    }

    panel_title <- if (G > 1L) {
      base <- .group_panel_label(g)
      if (isTRUE(show_n)) sprintf("%s  (n = %d)", base,
                                  group_sizes[g_idx]) else base
    } else .title_line(main, show_n, nN)
    if (!is.null(panel_title)) {
      graphics::mtext(panel_title, side = 3, line = 0.5, font = 2,
                      cex = if (G > 1L) 0.9 else 1)
    }
    if (!combined && legend != "none") {
      .draw_legend_in_oma(levels_all, palette, legend, legend_size,
                          legend_ncol, legend_title, legend_border, legend_bty)
    }
  }))
  if (outer_main) {
    graphics::mtext(main, side = 3, line = 0.5, font = 2,
                    outer = TRUE, cex = 1)
  }

  if (combined && legend != "none") {
    .draw_legend_in_oma(levels_all, palette, legend, legend_size,
                        legend_ncol, legend_title, legend_border, legend_bty)
  }

  invisible(list(codes = .trim_rows_blank(
                   .trim_columns(full_codes, global_keep), tr$rows),
                 palette = palette, levels = levels_all,
                 orders = lapply(panels, `[[`, "order"),
                 groups = group_levels))
}


# ---- internal: row ordering for a codes matrix ----------------------------
.row_order <- function(codes, sort, tree, levels_all) {
  n_rows <- nrow(codes); n_cols <- ncol(codes)
  # One sequence (a singleton cluster, a single actor) has nothing to order
  # and nothing to cluster.
  if (n_rows < 2L && is.null(tree)) {
    return(structure(seq_len(n_rows), tree = NULL))
  }
  if (!is.null(tree)) {
    if (!inherits(tree, "dendrogram")) tree <- stats::as.dendrogram(tree)
    return(structure(stats::order.dendrogram(tree), tree = tree))
  }
  if (sort == "start") {
    ord <- do.call(order, c(lapply(seq_len(n_cols), function(t) codes[, t]),
                            list(na.last = TRUE)))
    return(structure(ord, tree = NULL))
  }
  if (sort == "end") {
    ord <- do.call(order, c(lapply(rev(seq_len(n_cols)),
                                   function(t) codes[, t]),
                            list(na.last = TRUE)))
    return(structure(ord, tree = NULL))
  }
  if (sort == "frequency") {
    counts <- vapply(seq_along(levels_all),
                     function(k) rowSums(codes == k, na.rm = TRUE),
                     numeric(n_rows))
    tr <- stats::as.dendrogram(stats::hclust(stats::dist(counts),
                                             method = "ward.D2"))
    return(structure(stats::order.dendrogram(tr), tree = tr))
  }
  # distance-based
  d  <- .sequence_distance(codes_to_char(codes, levels_all),
                           dissimilarity = sort)
  tr <- stats::as.dendrogram(stats::hclust(stats::as.dist(d),
                                           method = "ward.D2"))
  structure(stats::order.dendrogram(tr), tree = tr)
}


# ---- internal: decode integer codes back to character (for .sequence_distance)
codes_to_char <- function(codes, levels_all) {
  out <- matrix(NA_character_, nrow = nrow(codes), ncol = ncol(codes))
  nz  <- !is.na(codes)
  out[nz] <- levels_all[codes[nz]]
  out
}


# ---- internal: standard title with "(n = N)" suffix ----------------------
.title_line <- function(main, show_n, n) {
  if (!is.null(main)) {
    if (isTRUE(show_n)) sprintf("%s  (n = %d)", main, n) else main
  } else if (isTRUE(show_n)) sprintf("n = %d", n) else NULL
}
