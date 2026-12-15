# ==============================================================================
# sequence_plot(periods = ) - one row per actor, the time axis split into
# equal-width period blocks (days, weeks, ...). An actor's steps in a period
# either stretch to fill the block (fill = "stretch", each actor its own cell
# width) or sit in fixed slots as wide as the busiest actor-period
# (fill = "pad", empty slots NA). Both layouts share one coordinate system:
# period p spans [p - 1, p] and step j of n is [p-1 + (j-1)/d, p-1 + j/d],
# with d = n (stretch) or the common slot count (pad).
# ==============================================================================

#' @noRd
.period_bad_input <- function(msg) {
  stop(errorCondition(msg, class = "nestimate_bad_input", call = NULL))
}

# Wide sequences + per-sequence metadata from long data (one row per action),
# via prepare(). With `periods` each actor-period is one sequence (no
# gap-splitting); without, prepare()'s own session rules apply, as in
# build_network(). Only the named columns go in, so prepare() has no other
# metadata to aggregate.
#' @noRd
.seqplot_from_long <- function(x, actor, action, time, order, periods,
                               group = NULL) {
  if (!is.data.frame(x)) {
    .period_bad_input(sprintf(paste0(
      "`action =` reads long data, so `x` must be a data frame; got '%s'."),
      class(x)[1L]))
  }
  cols <- unique(c(actor, action, time, order, periods, group))
  missing_cols <- setdiff(cols, names(x))
  if (length(missing_cols) > 0L) {
    .period_bad_input(sprintf("Column(s) not in `x`: %s.",
                              paste(missing_cols, collapse = ", ")))
  }
  # prepare() would reject these too, but as an "actor/session" error; name
  # the argument the caller actually used.
  id_cols <- c(actor, periods)
  has_na <- id_cols[vapply(id_cols, function(col) anyNA(x[[col]]), logical(1))]
  if (length(has_na) > 0L) {
    .period_bad_input(sprintf(paste0(
      "Column(s) %s have missing values; every row needs an actor%s. ",
      "Drop or relabel these rows first."),
      paste(sprintf("`%s`", has_na), collapse = " and "),
      if (is.null(periods)) "" else " and a period"))
  }
  # Checked on the raw rows: prepare() reduces a covariate to one value per
  # sequence, which would hide a value that changes inside one period.
  if (!is.null(periods) && is.character(group) && length(group) == 1L &&
      !is.na(group)) {
    .period_check_constant(x[[group]], x[[actor]], group)
  }
  prep <- prepare(x[cols], actor = actor, action = action, time = time,
                  order = order, session = periods,
                  time_threshold = if (is.null(periods)) 900 else FALSE)
  list(data = prep$sequence_data, metadata = prep$meta_data, actor = actor,
       session = periods)
}

# The same three pieces from a network built with `actor =` and `session =`.
# A grouped network, a clustering or a mixture fit adds `panel`, the group of
# each sequence.
#' @noRd
.seqplot_from_network <- function(x, periods) {
  cl <- if (inherits(x, c("net_clustering", "net_mmm"))) x else
    if (inherits(x, "netobject_group")) attr(x, "clustering")
  if (!is.null(cl$data)) {
    ids <- sort(unique(cl$assignments))
    return(list(data = cl$data, metadata = cl$metadata,
                actor = cl$build_args$actor, session = cl$build_args$session,
                events = cl$event_metadata,
                panel = factor(cl$assignments, levels = ids,
                               labels = .group_panel_label(ids))))
  }
  if (inherits(x, "netobject_group")) {
    extracted <- .extract_seqplot_input(x)
    metas  <- lapply(x, `[[`, "metadata")
    shared <- Reduce(intersect, lapply(metas, names))
    return(list(data = extracted$data,
                metadata = do.call(rbind, c(
                  lapply(unname(metas), \(m) m[shared]), make.row.names = FALSE)),
                actor = x[[1L]]$build_args$actor,
                session = x[[1L]]$build_args$session,
                events = .stack_events(x), panel = extracted$group))
  }
  if (!inherits(x, "netobject")) {
    .period_bad_input(sprintf(paste0(
      "`periods` needs long data (with `actor =` and `action =`) or a ",
      "network from build_network() with `actor =` and `session =` (also ",
      "grouped or clustered); got '%s'."), class(x)[1L]))
  }
  list(data = x$data, metadata = x$metadata, actor = x$build_args$actor,
       session = x$build_args$session, events = x$event_metadata)
}

# Check that the source has one sequence per actor-period and return the
# sequences with their actor and period.
#' @noRd
.period_source <- function(src, periods, group = NULL) {
  actor <- src$actor
  meta  <- src$metadata
  if (is.null(src$data) || is.null(meta) || is.null(actor) ||
      length(actor) != 1L || !actor %in% names(meta)) {
    .period_bad_input(paste0(
      "`periods` needs sequences split by actor: give `actor =` (for a ",
      "network, build it with `actor =` and `session = \"", periods, "\"`)."))
  }
  # A column the sequences were not split by: split them by its value at
  # every event (the metadata holds one aggregated value per sequence).
  if (!periods %in% src$session && periods %in% names(src$events)) {
    if (anyNA(src$events[[periods]])) {
      .period_bad_input(sprintf("`%s` has missing values.", periods))
    }
    parts <- .split_by_period(as.matrix(src$data), src$events, periods)
    src$data <- as.data.frame(parts$states)
    src$panel <- src$panel[parts$row]
    meta <- meta[parts$row, , drop = FALSE]
    meta[[periods]] <- parts$period
  } else if (!periods %in% src$session && periods %in% names(meta)) {
    .period_bad_input(sprintf(paste0(
      "The network holds one `%s` per sequence, not one per record. Build ",
      "it again with `session = \"%s\"`."), periods, periods))
  }
  if (!periods %in% names(meta)) {
    .period_bad_input(sprintf(
      "`periods = \"%s\"` is not a column of the network's metadata (%s).",
      periods, paste(setdiff(names(meta), ".session_label"), collapse = ", ")))
  }
  per <- meta[[periods]]
  who <- meta[[actor]]
  if (anyNA(per) || anyNA(who)) {
    .period_bad_input(sprintf("`%s` or `%s` has missing values.",
                              periods, actor))
  }
  # The input's own groups: an actor with sequences in several of them (a
  # student in two courses, days in two clusters) has a row in each panel.
  panel <- if (is.null(group)) src$panel
  if (!is.null(panel)) {
    several <- nrow(unique(data.frame(who = as.character(who), panel))) >
      length(unique(who))
    if (several) who <- paste(who, panel, sep = " | ")
  }
  key <- paste(who, per, sep = "\r")
  dup <- duplicated(key)
  if (any(dup)) {
    first <- strsplit(key[dup][1L], "\r", fixed = TRUE)[[1L]]
    .period_bad_input(sprintf(paste0(
      "%d actor-period pairs hold more than one sequence (e.g. %s = %s, ",
      "%s = %s). Build with `session = \"%s\"` and `time_threshold = FALSE` ",
      "so each period is one sequence."),
      sum(dup), actor, first[1L], periods, first[2L], periods))
  }
  list(data = src$data, actor = who, period = per,
       group = panel %||% .period_group(meta, who, group))
}

# With `periods`, `group` names a metadata column (a covariate of the long
# data) that is constant within actor; the plot gets one panel per value.
# Returns one value per sequence, aligned with `who`, or NULL.
#' @noRd
.period_group <- function(meta, who, group) {
  if (is.null(group)) return(NULL)
  if (!is.character(group) || length(group) != 1L || is.na(group)) {
    .period_bad_input(paste0(
      "With `periods`, `group` names one column of the long data (or of the ",
      "network's metadata) that is constant within actor, not a vector."))
  }
  if (!group %in% names(meta)) {
    .period_bad_input(sprintf(
      "`group = \"%s\"` is not a column of the data (%s).", group,
      paste(setdiff(names(meta), c(".session_label", ".session_id")),
            collapse = ", ")))
  }
  g <- meta[[group]]
  g <- if (is.factor(g)) droplevels(g) else as.vector(g)
  if (anyNA(g)) {
    .period_bad_input(sprintf("`%s` has missing values.", group))
  }
  .period_check_constant(g, who, group)
  g
}

# Refuse a `group` column that takes more than one value for an actor.
#' @noRd
.period_check_constant <- function(g, who, group) {
  n_per_actor <- tapply(as.character(g), as.character(who),
                        function(v) length(unique(v)))
  if (any(n_per_actor > 1L)) {
    .period_bad_input(sprintf(paste0(
      "`group = \"%s\"` must be constant within actor; %d actor(s) have ",
      "more than one value (e.g. %s)."), group, sum(n_per_actor > 1L),
      names(n_per_actor)[which(n_per_actor > 1L)[1L]]))
  }
  invisible(NULL)
}

# The period axis. Factor levels (an unused level is an empty block); every
# day from the first to the last for a Date; every whole number from the
# smallest to the largest for a day counter; otherwise the sorted observed
# values. So a day on which nobody acted stays on the axis as white space.
#' @noRd
# `n_max` (a count cut from `trim`) bounds the expansion so a wide range is
# never materialised beyond what is drawn; past 100,000 blocks the axis is
# unreadable and the request is refused.
.period_levels <- function(period, n_max = NULL) {
  if (is.factor(period)) return(levels(period))
  gridded <- inherits(period, "Date") ||
    (is.numeric(period) && all(period == round(period)))
  if (!gridded) return(.sort_labels(period))
  first <- min(period)
  last  <- max(period)
  n <- as.numeric(last - first) + 1
  if (!is.null(n_max)) {
    n    <- min(n, n_max)
    last <- first + (n - 1)
  }
  if (n > 1e5) {
    .period_bad_input(sprintf(paste0(
      "`periods` spans %s blocks from %s to %s; give `trim` a count of ",
      "periods to draw, or a label or factor column."),
      format(n, big.mark = ","), format(first), format(last)))
  }
  as.character(seq(first, last, by = 1))
}

# Distinct labels in order. Labels that share one prefix and end in a number
# ("day 1", ..., "day 10") go by the number, not alphabetically, which would
# put "day 10" before "day 2".
#' @noRd
.sort_labels <- function(x) {
  labels <- as.character(sort(unique(x)))
  prefix <- sub("[0-9]+$", "", labels)
  if (is.character(x) && length(unique(prefix)) == 1L &&
      all(nchar(labels) > nchar(prefix))) {
    number <- as.numeric(substring(labels, nchar(prefix) + 1L))
    labels <- labels[order(number, labels)]
  }
  labels
}

# A Date, a date-time or text such as "2026-03-05" as dates; NULL otherwise.
#' @noRd
.as_dates <- function(x) {
  if (inherits(x, "Date")) return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  if (!is.character(x) && !is.factor(x)) return(NULL)
  text <- as.character(x)
  ok <- grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", text)
  if (all(ok | is.na(text))) as.Date(text, format = "%Y-%m-%d") else NULL
}

# The first day of each date's week (Monday) or month; a day is its own.
#' @noRd
.block_start <- function(dates, unit) {
  switch(unit,
    day = dates,
    week = dates - (as.integer(format(dates, "%u")) - 1L),
    month = as.Date(format(dates, "%Y-%m-01")))
}

# Dates grouped into weeks (starting Monday) or months, as a factor whose
# levels run over every week or month from the first to the last, so an
# empty one stays on the axis; `"day"` leaves the column as it is.
#' @noRd
.period_bin <- function(period, unit, periods) {
  if (identical(unit, "day")) return(period)
  dates <- .as_dates(period)
  if (is.null(dates) || all(is.na(dates))) {
    .period_bad_input(sprintf(paste0(
      "`period_unit = \"%s\"` needs `periods` to be a date column (a Date, ",
      "a POSIXct or text such as \"2026-03-05\"); '%s' is not."),
      unit, periods))
  }
  start <- .block_start(dates, unit)
  from <- min(start, na.rm = TRUE)
  to <- max(start, na.rm = TRUE)
  blocks <- seq(from, to, by = unit)
  factor(as.character(start), levels = as.character(blocks))
}

# One row per actor, that actor's states in period-then-step order, NA
# padded to the longest; an actor with no cell is an all-NA row.
#' @noRd
.period_trajectory <- function(a, p, step, code, n_actors) {
  o   <- order(a, p, step)
  pos <- stats::ave(a[o], a[o], FUN = seq_along)
  trajectory <- matrix(NA_integer_, n_actors, max(pos, 1L))
  trajectory[cbind(a[o], pos)] <- code[o]
  trajectory
}

# Periods to keep, one logical per period. `trim` >= 1 keeps the first that
# many. A fraction judges each period on its own activity: it keeps that share
# of the periods with actions, the busiest ones (ties to the earlier period),
# so a period holding one stray action goes, wherever it sits. Periods with no
# action go too. `p` is one period index per action.
#' @noRd
.period_keep <- function(p, n_periods, trim) {
  .assert(is.numeric(trim), length(trim) == 1L, !is.na(trim), trim > 0)
  if (trim >= 1) return(seq_len(n_periods) <= round(trim))
  .keep_busiest(tabulate(p, nbins = n_periods), trim)
}

# Actions to keep under the row half of `trim`, one logical per action: each
# actor's first `rows` actions (a count) or first share of them (a fraction).
#' @noRd
.period_row_keep <- function(a, p, step, rows) {
  .assert(
    "the row half of `trim` must be a single positive number" =
      is.numeric(rows) && length(rows) == 1L && !is.na(rows) && rows > 0
  )
  o <- order(a, p, step)
  position <- stats::ave(a[o], a[o], FUN = seq_along)
  n <- stats::ave(a[o], a[o], FUN = length)
  limit <- if (rows < 1) ceiling(rows * n) else pmin(n, round(rows))
  keep <- logical(length(a))
  keep[o] <- position <= limit
  keep
}

# Cell geometry for both fill modes.
#' @noRd
.period_layout <- function(data, actor, period, fill, trim = NULL) {
  enc   <- .encode_states(data)
  codes <- enc$codes
  tr <- .trim_axes(trim)
  period_levels <- .period_levels(
    period, n_max = if (!is.null(tr$cols) && tr$cols >= 1) tr$cols)
  actors <- if (is.factor(actor)) levels(droplevels(actor)) else
    as.character(sort(unique(actor)))

  idx <- which(!is.na(codes), arr.ind = TRUE)
  idx <- idx[order(idx[, "row"], idx[, "col"]), , drop = FALSE]
  r    <- idx[, "row"]
  step <- stats::ave(r, r, FUN = seq_along)
  p    <- match(as.character(period), period_levels)[r]
  a    <- match(as.character(actor), actors)[r]
  code <- codes[idx]
  # A period past a count-bounded axis is outside the drawn range.
  if (anyNA(p)) {
    inside <- !is.na(p)
    r <- r[inside]; step <- step[inside]; p <- p[inside]; a <- a[inside]
    code <- code[inside]
  }

  # The time half of `trim` removes whole periods (see .period_keep()); the
  # kept ones close up and keep their own labels.
  if (!is.null(tr$cols)) {
    keep_period <- .period_keep(p, length(period_levels), tr$cols)
    if (!all(keep_period)) {
      keep <- keep_period[p]
      if (!any(keep)) {
        .period_bad_input(sprintf(
          "`trim = %s` keeps %d period(s) with no action in them.",
          format(tr$cols), sum(keep_period)))
      }
      r <- r[keep]; step <- step[keep]; a <- a[keep]; code <- code[keep]
      p <- match(p[keep], which(keep_period))
      period_levels <- period_levels[keep_period]
    }
  }
  # Slot width and row order come before the row half, so ending a row earlier
  # neither widens the cells that are left nor reorders the rows.
  n_steps <- rowSums(!is.na(codes))
  width   <- as.integer(max(n_steps[unique(r)]))
  # Each actor's whole trajectory (periods in order, steps joined), used
  # only to order the rows.
  trajectory <- .period_trajectory(a, p, step, code, length(actors))

  # The row half ends each actor's row earlier, counted over the kept periods.
  # Every actor stays and the kept cells do not move.
  if (!is.null(tr$rows)) {
    keep <- .period_row_keep(a, p, step, tr$rows)
    r <- r[keep]; step <- step[keep]; p <- p[keep]; a <- a[keep]
    code <- code[keep]
    # A fractional column cut also clears the periods this emptied.
    if (!is.null(tr$cols) && tr$cols < 1) {
      kept_periods <- sort(unique(p))
      p <- match(p, kept_periods)
      period_levels <- period_levels[kept_periods]
    }
  }

  denom   <- if (fill == "stretch") n_steps[r] else width

  cells <- data.frame(actor = a, period = p, step = step,
                      xleft  = p - 1 + (step - 1) / denom,
                      xright = p - 1 + step / denom,
                      code = code)

  # Aligned grid: actor x (period, slot), the pad layout as a matrix.
  grid <- matrix(NA_integer_, length(actors), length(period_levels) * width,
                 dimnames = list(actors, paste(rep(period_levels, each = width),
                                               seq_len(width), sep = ".")))
  grid[cbind(a, (p - 1L) * width + step)] <- code

  list(cells = cells, grid = grid, trajectory = trajectory,
       actors = actors, period_levels = period_levels, width = width,
       levels = enc$levels)
}

#' @noRd
.sequence_plot_periods <- function(src, periods, fill, type, sort, tree,
                                   dendrogram_width, k, k_color, k_line_width,
                                   row_gap, state_colors, na_color,
                                   cell_border, frame, main, show_n,
                                   time_label, tick, legend, legend_size,
                                   legend_title, legend_ncol, legend_border,
                                   legend_bty, trim = NULL, group = NULL,
                                   ncol = NULL, nrow = NULL, combined = TRUE,
                                   period_unit = "day") {
  .assert(
    "`periods` must be a single column name" =
      is.character(periods) && length(periods) == 1L && !is.na(periods),
    "`row_gap` must be a single number in [0, 1)" =
      is.numeric(row_gap) && length(row_gap) == 1L && row_gap >= 0 &&
      row_gap < 1
  )
  if (type == "heatmap") {
    .refuse_tree_with_group(tree, group)
    # a tree over all actors needs one carpet
    if (!is.null(tree)) src$panel <- NULL
  }
  src <- .period_source(src, periods, group)
  src$period <- .period_bin(src$period, period_unit, periods)
  lay <- .period_layout(src$data, src$actor, src$period, fill, trim)
  levels_all <- lay$levels
  n_rows <- length(lay$actors)
  n_per  <- length(lay$period_levels)
  .report_unused_colors(state_colors, levels_all)
  palette <- .state_palette(state_colors, length(levels_all), levels_all)
  gap <- if (type == "heatmap") 0 else row_gap

  # One panel per group value, else one panel of all actors.
  # `actor_group` is one value per actor, in `lay$actors` order.
  actor_group <- if (is.null(src$group)) {
    factor(rep("all", n_rows))
  } else {
    g <- src$group[match(lay$actors, as.character(src$actor))]
    if (is.factor(src$group)) droplevels(factor(g, levels = levels(src$group)))
    else factor(g)
  }
  group_levels <- levels(actor_group)
  G <- length(group_levels)

  # Rows of each panel in plotted order (indices into lay$actors), with the
  # panel's own order and dendrogram.
  panels <- lapply(group_levels, function(g) {
    rows <- which(actor_group == g)
    ord  <- .row_order(lay$trajectory[rows, , drop = FALSE], sort,
                       if (G == 1L) tree else NULL, levels_all)
    structure(rows[ord], ord = as.integer(ord),
              tree = if (type == "heatmap") attr(ord, "tree"))
  })
  has_tree <- !all(vapply(panels, \(p) is.null(attr(p, "tree")), logical(1)))
  if (G == 1L && length(panels[[1L]]) != n_rows) {
    .period_bad_input(sprintf("`tree` has %d leaves but there are %d actors.",
                              length(panels[[1L]]), n_rows))
  }
  if (has_tree) .check_heatmap_k(k, n_rows)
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
  new_page()
  mar_bottom <- if (!is.null(time_label) && nzchar(time_label)) 3 else 1
  mar_top    <- if (!is.null(main) || isTRUE(show_n) || G > 1L) 2.5 else 1.5

  lapply(seq_len(G), function(g_idx) {
    ord <- as.integer(panels[[g_idx]])
    panel_tree <- attr(panels[[g_idx]], "tree")
    if (!combined && g_idx > 1L) new_page()
    if (has_tree) .heatmap_tree(panel_tree, length(ord), mar_bottom, mar_top)
    graphics::par(mar = c(mar_bottom, if (has_tree) 0 else 2, mar_top, 1))
    .period_panel(lay, ord, palette, gap, na_color, cell_border, frame,
                  fill, tick, time_label)
    .heatmap_separators(panel_tree, attr(panels[[g_idx]], "ord"), k, k_color,
                        k_line_width)
    t_line <- if (G > 1L) {
      .title_line(group_levels[g_idx], show_n, length(ord))
    } else .title_line(main, show_n, n_rows)
    if (!is.null(t_line)) {
      graphics::mtext(t_line, side = 3, line = if (G > 1L) 0.5 else 1,
                      font = 2, cex = if (G > 1L) 0.9 else 1)
    }
    if (!combined && legend != "none") {
      .draw_legend_in_oma(levels_all, palette, legend, legend_size,
                          legend_ncol, legend_title, legend_border,
                          legend_bty)
    }
  })
  if (outer_main) {
    graphics::mtext(main, side = 3, line = 0.5, font = 2, outer = TRUE)
  }
  if (combined && legend != "none") {
    .draw_legend_in_oma(levels_all, palette, legend, legend_size,
                        legend_ncol, legend_title, legend_border, legend_bty)
  }

  out <- list(ord = unlist(lapply(panels, as.integer)), codes = lay$grid,
              palette = palette, levels = levels_all,
              periods = lay$period_levels, fill = fill)
  if (!is.null(src$group)) {
    out$groups <- group_levels
    out$orders <- lapply(panels, as.integer)
  }
  invisible(out)
}

# Draw one panel: the actors `ord` (indices into lay$actors, top to bottom
# in plotted order) over the full period axis, with the period axis.
#' @noRd
.period_panel <- function(lay, ord, palette, gap, na_color, cell_border,
                          frame, fill, tick, time_label) {
  n_per <- length(lay$period_levels)
  n_row <- length(ord)
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, n_per), ylim = c(0.5, n_row + 0.5),
                        xaxs = "i", yaxs = "i")
  graphics::rect(0, 0.5, n_per, n_row + 0.5, col = na_color, border = NA)

  cells <- lay$cells[lay$cells$actor %in% ord, , drop = FALSE]
  y <- match(cells$actor, ord)
  graphics::rect(xleft   = cells$xleft,
                 ybottom = y - 0.5 + gap / 2,
                 xright  = cells$xright,
                 ytop    = y + 0.5 - gap / 2,
                 col     = palette[cells$code],
                 border  = if (is.na(cell_border)) NA else cell_border,
                 lwd     = 0.6)
  # Period dividers, drawn over the cells so a block edge is always visible.
  if (n_per > 1L) {
    graphics::abline(v = seq_len(n_per - 1L), col = "grey55", lwd = 1)
  }
  if (isTRUE(frame)) graphics::box()

  # Ticks mark period boundaries; labels sit at block centres. With
  # fill = "pad" every slot is a fixed position, so it gets a minor tick,
  # up to 60 slots in all (past that the ticks merge into a solid band).
  graphics::axis(1, at = 0:n_per, labels = FALSE,
                 lwd = if (isTRUE(frame)) 1 else 0, lwd.ticks = 1)
  if (fill == "pad" && lay$width > 1L && n_per * lay$width <= 60L) {
    slots <- outer((seq_len(lay$width) - 0.5) / lay$width,
                   seq_len(n_per) - 1L, `+`)
    graphics::axis(1, at = as.vector(slots), labels = FALSE, lwd = 0,
                   lwd.ticks = 0.6, tcl = -0.2)
  }
  labs <- .tick_positions(n_per, tick, lay$period_levels)
  graphics::axis(1, at = labs$at - 0.5, labels = labs$labels, tick = FALSE,
                 mgp = c(1, 0.5, 0))
  if (!is.null(time_label) && nzchar(time_label)) {
    graphics::mtext(time_label, side = 1, line = 1.7)
  }
  invisible(NULL)
}
