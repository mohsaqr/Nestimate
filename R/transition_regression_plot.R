# Plots of transition_effects(): the change network (cograph::splot, guarded, since cograph
# is only suggested) and the differences with their intervals (ggplot).

# `parts`: the effects table split by contrast. The fill names the value at which the
# transition is more probable ("higher at p75"); contrasts with different values share the
# generic wording. A star at the outer end of an interval marks one that excludes zero.
.tr_plot_bars <- function(parts, top_n) {
  d <- do.call(rbind, lapply(parts, function(part) {
    part <- structure(part, class = "data.frame")
    # the `top_n` largest differences, in the order of the table
    part[rank(-abs(part$difference), ties.method = "first", na.last = TRUE) <= top_n, , drop = FALSE]
  }))
  if (is.null(d) || !nrow(d)) {
    stop(errorCondition("No tested transitions to draw.", class = "nestimate_bad_input", call = NULL))
  }
  single <- length(parts) == 1L
  shared <- length(unique(d$comparison)) == 1L && length(unique(d$reference)) == 1L
  higher <- if (shared) sprintf("higher at %s", c(d$comparison[1], d$reference[1])) else
    c("higher at the comparison value", "higher at the reference value")
  d$panel <- sprintf("%s: %s - %s", d$term, d$comparison, d$reference)
  d$panel <- factor(d$panel, levels = unique(d$panel))
  # each facet keeps its own order of edges: the factor is prefixed by the panel
  d$edge <- paste(d$panel, paste(d$from, "->", d$to), sep = "\r")
  d$edge <- factor(d$edge, levels = rev(unique(d$edge)))
  d$direction <- factor(ifelse(d$difference > 0, higher[1], higher[2]), levels = higher)
  d$evidence <- factor(ifelse(is.na(d$excludes_zero), "Interval unavailable",
                             ifelse(d$excludes_zero, "Interval excludes 0", "Interval includes 0")),
                       levels = c("Interval excludes 0", "Interval includes 0", "Interval unavailable"))
  d$star <- ifelse(d$excludes_zero %in% TRUE, "*", "")
  d$star_at <- ifelse(d$difference > 0, d$upper, d$lower)
  d$star_side <- ifelse(d$difference > 0, -0.4, 1.4)
  g <- ggplot2::ggplot(d, ggplot2::aes(x = difference, y = edge, fill = direction)) +
    ggplot2::geom_col(ggplot2::aes(alpha = evidence), width = 0.7) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lower, xmax = upper), width = 0.25, orientation = "y") +
    ggplot2::geom_text(ggplot2::aes(x = star_at, label = star, hjust = star_side), vjust = 0.75, size = 5,
                       na.rm = TRUE) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.08)) +
    ggplot2::scale_y_discrete(labels = function(v) sub("^.*\r", "", v)) +
    ggplot2::scale_fill_manual(values = stats::setNames(c("#4A6FE3", "#D33F6A"), higher), drop = FALSE) +
    ggplot2::scale_alpha_manual(values = c("Interval excludes 0" = 1, "Interval includes 0" = 0.35,
                                          "Interval unavailable" = 0.2)) +
    ggplot2::labs(x = if (single) sprintf("Difference in transition probability (%s - %s)", d$comparison[1],
                                          d$reference[1]) else "Difference in transition probability",
                  y = NULL, fill = NULL, alpha = NULL, title = if (single) d$term[1] else NULL,
                  caption = "* interval excludes 0") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom")
  if (single) g else g + ggplot2::facet_wrap(~panel, scales = "free_y")
}

# The layout of `n` networks drawn side by side: up to four share one row, so each is as
# large as the device allows; more fall back to a near-square grid.
.tr_grid <- function(n) {
  columns <- if (n <= 4L) n else ceiling(sqrt(n))
  c(ceiling(n / columns), columns)
}

# Dumbbell: one row per transition whose interval excludes zero, from its probability at
# the reference value (open circle) to its probability at the comparison value (filled
# circle), the signed difference printed beside the row. Direction is read from which end is
# filled, not from the colour alone. Several contrasts are stacked, one per row of panels,
# so each has the full width and every panel shares one probability scale.
.tr_plot_dumbbell <- function(parts, top_n) {
  d <- do.call(rbind, lapply(parts, function(part) {
    info <- attr(part, "contrast")
    level <- attr(part, "level")
    part <- structure(part, class = "data.frame")
    part$direction <- .tr_direction(part)
    # the two values compared, each with its label when the label is not the value ("50.6 (p25)")
    values <- if (is.null(info)) c(part$reference[1], part$comparison[1]) else c(info$reference_value, info$comparison_value)
    labels <- c(part$reference[1], part$comparison[1])
    shown <- ifelse(labels == values, labels, sprintf("%s (%s)", values, labels))
    part$panel <- sprintf("%s: %s \u2192 %s", part$term, shown[1], shown[2])
    part$level <- level %||% NA_real_
    part <- part[part$direction %in% c("rises", "falls"), , drop = FALSE]
    part[rank(-abs(part$difference), ties.method = "first") <= top_n, , drop = FALSE]
  }))
  if (!nrow(d)) {
    stop(errorCondition("No transition to draw: no interval excludes zero. Use type = \"bars\".",
                        class = "nestimate_bad_input", call = NULL))
  }
  single <- length(parts) == 1L
  # contrasts between the same two values name them in the legend and the caption
  shared <- length(unique(d$comparison)) == 1L && length(unique(d$reference)) == 1L
  ends <- if (shared) c(d$reference[1], d$comparison[1]) else c("the reference value", "the comparison value")
  words <- c(rises = sprintf("higher at %s", ends[2]), falls = sprintf("lower at %s", ends[2]))
  # the facets follow the order of the contrasts in the table
  d$panel <- factor(d$panel, levels = unique(d$panel))
  # each facet keeps its own order of edges (largest rise on top): the factor is prefixed by the panel
  d <- d[order(as.integer(d$panel), d$difference), , drop = FALSE]
  d$edge <- paste(d$panel, paste(d$from, "\u2192", d$to), sep = "\r")
  d$edge <- factor(d$edge, levels = unique(d$edge))
  d$direction <- factor(d$direction, levels = c("rises", "falls"))
  # the difference with its interval, so that a wide interval is not read as a sure change
  d$label <- sprintf("%+.2f [%.2f, %.2f]", d$difference, d$lower, d$upper)
  d$label_at <- pmax(d$prob_reference, d$prob_comparison)
  coverage <- if (length(unique(d$level)) == 1L && !is.na(d$level[1])) sprintf("%s%% ", format(100 * d$level[1])) else ""
  g <- ggplot2::ggplot(d, ggplot2::aes(y = edge, colour = direction)) +
    ggplot2::geom_segment(ggplot2::aes(x = prob_reference, xend = prob_comparison, yend = edge),
                          linewidth = 2, alpha = 0.45, lineend = "round", show.legend = FALSE) +
    ggplot2::geom_point(ggplot2::aes(x = prob_reference), shape = 21, fill = "white", size = 3.2, stroke = 1.2,
                        show.legend = FALSE) +
    ggplot2::geom_point(ggplot2::aes(x = prob_comparison), shape = 16, size = 3.4) +
    ggplot2::geom_text(ggplot2::aes(x = label_at, label = label), hjust = -0.12, size = 3.4, show.legend = FALSE) +
    # probabilities are read from zero; room on the right for the labels
    ggplot2::scale_x_continuous(limits = c(0, NA), expand = ggplot2::expansion(mult = c(0.02, 0.34))) +
    ggplot2::scale_y_discrete(labels = function(v) sub("^.*\r", "", v)) +
    ggplot2::scale_colour_manual(values = .tr_change_colours[c("rises", "falls")], labels = words, drop = FALSE) +
    ggplot2::labs(x = "Transition probability", y = NULL, colour = NULL,
                  caption = sprintf("Open circle: %s. Filled circle: %s.\nNumber: the difference, %s minus %s, with its %sinterval.",
                                    ends[1], ends[2], ends[2], ends[1], coverage),
                  title = if (single) as.character(d$panel[1]) else NULL) +
    ggplot2::theme_minimal(base_size = 13) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(hjust = 0, face = "bold", size = ggplot2::rel(1.05)),
                   plot.caption = ggplot2::element_text(hjust = 0, colour = "grey30"))
  if (single) g else g + ggplot2::facet_wrap(~panel, ncol = 1, scales = "free_y")
}

# The same transitions under every contrast of the table, each difference with its
# interval: which covariate moves which transition. Needs at least two contrasts.
.tr_plot_terms <- function(parts, top_n) {
  if (length(parts) < 2L) {
    stop(errorCondition("type = \"terms\" compares covariates: the table holds one contrast. Use type = \"bars\".",
                        class = "nestimate_bad_input", call = NULL))
  }
  d <- do.call(rbind, lapply(parts, function(part) structure(part, class = "data.frame")))
  one_each <- !anyDuplicated(vapply(parts, function(part) part$term[1], character(1)))
  d$contrast <- if (one_each) d$term else sprintf("%s: %s - %s", d$term, d$comparison, d$reference)
  d$contrast <- factor(d$contrast, levels = unique(d$contrast))
  d$edge <- paste(d$from, "\u2192", d$to)
  largest <- tapply(abs(d$difference), d$edge, function(v) if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE))
  keep <- names(largest)[rank(-largest, ties.method = "first") <= top_n]
  d <- d[d$edge %in% keep, , drop = FALSE]
  d$edge <- factor(d$edge, levels = names(sort(largest[keep], na.last = FALSE)))
  n <- nlevels(d$contrast)
  dodge <- ggplot2::position_dodge(width = 0.6)
  ggplot2::ggplot(d, ggplot2::aes(x = difference, y = edge, colour = contrast, shape = contrast)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted") +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lower, xmax = upper), width = 0.3, orientation = "y", position = dodge) +
    ggplot2::geom_point(size = 2.4, position = dodge) +
    ggplot2::scale_colour_manual(values = rep(.okabe_ito[c(1, 5, 3, 6, 7, 2, 8, 9)], length.out = n)) +
    ggplot2::scale_shape_manual(values = rep(.tr_shapes, length.out = n)) +
    ggplot2::labs(x = "Difference in transition probability (comparison - reference)", y = NULL, colour = NULL,
                  shape = NULL) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom")
}

# Point shapes that stay apart in print; recycled with the colours and line types.
.tr_shapes <- c(16, 17, 15, 3, 4, 8, 18, 1, 0, 2)
.tr_linetypes <- c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")

# Small multiples of a curve: one panel per transition, on its own scale, with its
# interval; blue and solid when the change over the range rises, red and dashed when it
# falls, grey and dotted when its interval includes zero.
.tr_curve_panels <- function(x, top_n) {
  changes <- structure(utils::head(summary(x), top_n), class = "data.frame")
  changes$edge <- paste(changes$from, "\u2192", changes$to)
  changes$direction <- ifelse(is.na(changes$excludes_zero) | !changes$excludes_zero, "unclear",
                              ifelse(changes$change > 0, "rises", "falls"))
  d <- structure(x, class = "data.frame")
  d$edge <- paste(d$from, "\u2192", d$to)
  d <- d[d$edge %in% changes$edge, , drop = FALSE]
  d$direction <- factor(changes$direction[match(d$edge, changes$edge)], levels = c("rises", "falls", "unclear"))
  d$edge <- factor(d$edge, levels = changes$edge)
  ggplot2::ggplot(d, ggplot2::aes(x = value, y = probability, colour = direction, fill = direction,
                                  linetype = direction)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), alpha = 0.18, colour = NA) +
    ggplot2::geom_line(linewidth = 0.9) +
    ggplot2::facet_wrap(~edge, scales = "free_y") +
    ggplot2::scale_colour_manual(values = .tr_change_colours[c("rises", "falls", "unclear")], drop = FALSE) +
    ggplot2::scale_fill_manual(values = .tr_change_colours[c("rises", "falls", "unclear")], drop = FALSE) +
    ggplot2::scale_linetype_manual(values = c(rises = "solid", falls = "dashed", unclear = "dotted"), drop = FALSE) +
    ggplot2::labs(x = d$term[1], y = "Transition probability", colour = NULL, fill = NULL, linetype = NULL) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank())
}

# Composition of a curve: for each origin state in `from`, where its departures go along
# the covariate. The next states of one origin sum to one, so the stacked areas fill the
# panel. The seven most probable next states keep their own colour; the rest are "other".
.tr_curve_composition <- function(x, from, top_n) {
  d <- structure(x, class = "data.frame")
  if (is.null(from)) from <- unique(utils::head(structure(summary(x), class = "data.frame")$from, top_n))
  if (!is.character(from) || !length(from) || anyNA(from) || !all(from %in% d$from)) {
    stop(errorCondition(sprintf("`from` must name origin states of the curve: %s.",
                                paste(sort(unique(d$from)), collapse = ", ")),
                        class = "nestimate_bad_input", call = NULL))
  }
  d <- d[d$from %in% from, , drop = FALSE]
  size <- sort(tapply(d$probability, d$to, mean), decreasing = TRUE)
  kept <- names(size)[seq_len(min(7L, length(size)))]
  other <- utils::tail(make.unique(c(kept, "other"), sep = " "), 1L)   # a state may itself be called "other"
  d$next_state <- ifelse(d$to %in% kept, d$to, other)
  d <- stats::aggregate(probability ~ from + value + next_state, data = d, FUN = sum)
  levels_shown <- c(kept, if (other %in% d$next_state) other)
  d$next_state <- factor(d$next_state, levels = levels_shown)
  d$from <- factor(d$from, levels = from)
  fills <- stats::setNames(c(.okabe_ito[seq_along(kept)], "#BBBBBB")[seq_along(levels_shown)], levels_shown)
  ggplot2::ggplot(d, ggplot2::aes(x = value, y = probability, fill = next_state)) +
    ggplot2::geom_area(colour = "white", linewidth = 0.3) +
    ggplot2::facet_wrap(~from) +
    ggplot2::scale_fill_manual(values = fills) +
    ggplot2::labs(x = structure(x, class = "data.frame")$term[1], y = "Share of departures", fill = "Next state") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom", panel.grid.minor = ggplot2::element_blank())
}

utils::globalVariables(c("prob_reference", "prob_comparison", "direction", "difference", "contrast", "probability",
                         "next_state", "evidence", "panel", "star", "star_at", "star_side", "label", "label_at"))

.tr_plot_change <- function(x, width, minimum, show_top, label_top, title, label_with = "difference",
                            key = TRUE, ...) {
  if (!requireNamespace("cograph", quietly = TRUE)) {
    stop(errorCondition("The change network needs the cograph package; use type = \"bars\" without it.",
                        class = "nestimate_missing_package", call = NULL))
  }
  states <- attr(x, "states") %||% sort(unique(c(x$from, x$to)))
  e <- data.frame(from = x$from, to = x$to, prob_reference = x$prob_reference,
                  prob_comparison = x$prob_comparison, difference = x$difference)
  e$direction <- .tr_direction(x)
  e <- e[which(pmax(e$prob_reference, e$prob_comparison) >= minimum), , drop = FALSE]
  if (identical(width, "change")) e <- e[e$direction %in% c("rises", "falls"), , drop = FALSE]
  e <- e[rank(-abs(e$difference), ties.method = "first") <= show_top, , drop = FALSE]
  if (!nrow(e)) {
    stop(errorCondition("No transition to draw: no interval excludes zero. Use width = \"probability\".",
                        class = "nestimate_bad_input", call = NULL))
  }
  w <- matrix(0, length(states), length(states), dimnames = list(states, states))
  w[cbind(match(e$from, states), match(e$to, states))] <- if (identical(width, "change")) abs(e$difference) else
    (e$prob_reference + e$prob_comparison) / 2
  # splot draws the edges in the order of its own edge list: align every attribute to it
  # `directed` is declared: read from the weights, a symmetric matrix would lose an edge
  net <- cograph::as_cograph(w, directed = TRUE)
  drawn <- cograph::get_edges(net)
  e <- e[match(paste(states[drawn$from], states[drawn$to], sep = "\r"), paste(e$from, e$to, sep = "\r")), , drop = FALSE]
  colour <- unname(.tr_change_colours[e$direction])
  style <- unname(.tr_change_styles[e$direction])
  labelled <- e$direction %in% c("rises", "falls") & rank(-abs(e$difference), ties.method = "first") <= label_top
  # the signed difference cannot be read as a rise when it is a fall; the two probabilities
  # always read reference first, whichever way the edge runs on screen
  label <- .tr_change_labels(e, label_with)
  loop <- e$from == e$to
  # loops have no direction to follow: splot labels them; the other labels are drawn below
  # the key is drawn under the network, in a bottom margin kept free for it
  passed <- list(...)
  if (isTRUE(key) && is.null(passed$margins)) passed$margins <- c(3.5, 0.1, 0.1, 0.1)
  g <- do.call(cograph::splot, c(list(
    w, directed = TRUE, tna_styling = TRUE, minimum = 0, edge_color = colour, edge_style = style,
    edge_labels = ifelse(labelled & loop, label, ""), edge_label_style = "none", edge_start_length = 0,
    edge_label_color = colour, edge_label_fontface = "bold", edge_label_size = 0.55,
    title = title %||% sprintf("%s: %s \u2192 %s", x$term[1], x$reference[1], x$comparison[1])), passed))
  .tr_labels_along_edges(g, label, labelled & !loop, colour, priority = abs(e$difference))
  if (isTRUE(key)) .tr_change_key(e$direction, x$reference[1], x$comparison[1], label_with)
  rownames(e) <- NULL
  invisible(e)
}

# The label of each edge of a change network: the signed difference, or the two
# probabilities with the reference first.
.tr_change_labels <- function(e, label_with) {
  if (identical(label_with, "difference")) return(sprintf("%+.2f", e$difference))
  sprintf("%.2f \u2192 %.2f", e$prob_reference, e$prob_comparison)
}

# Colour and line type of an edge by the direction of its change: never colour alone.
.tr_change_colours <- c(rises = "#4A6FE3", falls = "#D33F6A", unclear = "#999999", unavailable = "#999999")
.tr_change_styles <- c(rises = 1, falls = 2, unclear = 3, unavailable = 4)

# The key of a change network, under the plot: what each colour and line type means, for
# the directions drawn, and what the edge labels are.
.tr_change_key <- function(direction, reference, comparison, label_with) {
  meaning <- c(rises = sprintf("higher at %s", comparison), falls = sprintf("lower at %s", comparison),
               unclear = "interval includes zero", unavailable = "interval unavailable")
  shown <- names(meaning)[names(meaning) %in% direction]
  what <- if (identical(label_with, "difference")) {
    sprintf("Labels: difference in probability (%s - %s)", comparison, reference)
  } else {
    sprintf("Labels: probability at %s \u2192 at %s", reference, comparison)
  }
  usr <- graphics::par("usr")
  graphics::legend(x = mean(usr[1:2]), y = usr[3], xjust = 0.5, yjust = 1, legend = unname(meaning[shown]),
                   col = unname(.tr_change_colours[shown]), lty = unname(.tr_change_styles[shown]), lwd = 2,
                   horiz = TRUE, bty = "n", cex = 0.8, title = what, xpd = NA)
  invisible()
}

# One label per edge, rotated along it, just off the line on the side the edge bows to
# (each edge of a reciprocal pair bows to its own side, which separates the two labels).
# A label sits at the middle of its edge unless a node or another label is in the way;
# it then moves along the edge to the first clear spot, or to the clearest one. The
# largest changes are placed first. The text always reads left to right.
.tr_labels_along_edges <- function(g, label, which, colour, priority) {
  if (!any(which)) return(invisible())
  cex <- 0.85
  x <- g$nodes$plot_x
  y <- g$nodes$plot_y
  radius <- g$nodes$node_size %||% rep(0, length(x))
  from <- g$edges$from[which]
  to <- g$edges$to[which]
  curve <- g$edges$curve[which] %||% rep(0, sum(which))
  label <- label[which]
  dx <- x[to] - x[from]
  dy <- y[to] - y[from]
  len <- sqrt(dx^2 + dy^2)
  bow <- curve * len * 0.25
  small <- abs(bow) > 0 & abs(bow) < abs(curve) * 0.15
  bow[small] <- sign(bow[small]) * abs(curve[small]) * 0.15
  height <- graphics::strheight("0", cex = cex)
  half <- graphics::strwidth(label, cex = cex) / 2
  # seven points along the label of edge `i` at share `t` of the edge, end to end; the
  # bow of a curved edge is largest at the middle of the edge
  spots <- function(i, t) {
    off <- bow[i] * 4 * t * (1 - t) + height * 0.9
    cx <- x[from[i]] + dx[i] * t - off * dy[i] / len[i]
    cy <- y[from[i]] + dy[i] * t + off * dx[i] / len[i]
    along <- seq(-1, 1, length.out = 7) * half[i]
    cbind(cx + along * dx[i] / len[i], cy + along * dy[i] / len[i])
  }
  # the room around a label: its distance to the nearest node rim or placed label
  clearance <- function(p, placed) {
    to_nodes <- sqrt(outer(p[, 1], x, "-")^2 + outer(p[, 2], y, "-")^2)
    room <- min(sweep(to_nodes, 2, radius) - height * 0.8)
    others <- do.call(rbind, placed)
    if (is.null(others)) return(room)
    min(room, sqrt(outer(p[, 1], others[, 1], "-")^2 + outer(p[, 2], others[, 2], "-")^2) - height * 1.3)
  }
  share <- c(0.5, 0.4, 0.6, 0.3, 0.7)
  turn <- order(-priority[which])
  # each label depends on the ones placed before it, so the placement is sequential
  placed <- Reduce(function(done, i) {
    candidates <- lapply(share, function(t) spots(i, t))
    room <- vapply(candidates, clearance, numeric(1), placed = done)
    c(done, list(candidates[[if (any(room > 0)) which(room > 0)[1] else which.max(room)]]))
  }, turn, list())
  centre <- do.call(rbind, lapply(placed, function(p) p[4, ]))[order(turn), , drop = FALSE]
  usr <- graphics::par("usr")
  pin <- graphics::par("pin")
  angle <- atan2(dy * pin[2] / diff(usr[3:4]), dx * pin[1] / diff(usr[1:2])) * 180 / pi
  flip <- angle > 90 | angle < -90
  angle[flip] <- angle[flip] - sign(angle[flip]) * 180
  halo <- expand.grid(hx = c(-1, 0, 1), hy = c(-1, 0, 1))
  nudge_x <- graphics::strwidth("0", cex = cex) * 0.12
  nudge_y <- height * 0.12
  # text() takes one rotation per call: one call per label, a white halo first
  invisible(Map(function(lx, ly, lab, a, col) {
    graphics::text(lx + halo$hx * nudge_x, ly + halo$hy * nudge_y, lab, srt = a, col = "white",
                   cex = cex, font = 2)
    graphics::text(lx, ly, lab, srt = a, col = col, cex = cex, font = 2)
  }, centre[, 1], centre[, 2], label, angle, colour[which]))
}
