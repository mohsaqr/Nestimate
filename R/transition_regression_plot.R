# Plots of transition_effects(): the change network (cograph::splot, guarded, since cograph
# is only suggested) and the differences with their intervals (ggplot).

# `parts`: the effects table split by contrast. One contrast keeps its own labels ("High
# higher"); several are drawn in facets, the fill then saying only which value is higher.
.tr_plot_bars <- function(parts, top_n) {
  d <- do.call(rbind, lapply(parts, function(part) utils::head(structure(part, class = "data.frame"), top_n)))
  if (!nrow(d)) {
    stop(errorCondition("No tested transitions to draw.", class = "nestimate_bad_input", call = NULL))
  }
  single <- length(parts) == 1L
  higher <- if (single) c(paste(d$comparison[1], "higher"), paste(d$reference[1], "higher")) else
    c("higher at the comparison", "higher at the reference")
  d$panel <- sprintf("%s: %s - %s", d$term, d$comparison, d$reference)
  # each facet keeps its own order of edges: the factor is prefixed by the panel
  d$edge <- paste(d$panel, paste(d$from, "->", d$to), sep = "\r")
  d$edge <- factor(d$edge, levels = rev(unique(d$edge)))
  d$direction <- factor(ifelse(d$difference > 0, higher[1], higher[2]), levels = higher)
  d$evidence <- factor(ifelse(is.na(d$excludes_zero), "Interval unavailable",
                             ifelse(d$excludes_zero, "Interval excludes 0", "Interval includes 0")),
                       levels = c("Interval excludes 0", "Interval includes 0", "Interval unavailable"))
  g <- ggplot2::ggplot(d, ggplot2::aes(x = difference, y = edge, fill = direction)) +
    ggplot2::geom_col(ggplot2::aes(alpha = evidence), width = 0.7) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lower, xmax = upper), width = 0.25, orientation = "y") +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted") +
    ggplot2::scale_y_discrete(labels = function(v) sub("^.*\r", "", v)) +
    ggplot2::scale_fill_manual(values = stats::setNames(c("#4A6FE3", "#D33F6A"), higher), drop = FALSE) +
    ggplot2::scale_alpha_manual(values = c("Interval excludes 0" = 1, "Interval includes 0" = 0.35,
                                          "Interval unavailable" = 0.2)) +
    ggplot2::labs(x = if (single) sprintf("Difference in transition probability (%s - %s)", d$comparison[1],
                                          d$reference[1]) else "Difference in transition probability",
                  y = NULL, fill = NULL, alpha = NULL) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom")
  if (single) g else g + ggplot2::facet_wrap(~panel, scales = "free_y")
}

.tr_plot_change <- function(x, width, minimum, show_top, label_top, title, ...) {
  if (!requireNamespace("cograph", quietly = TRUE)) {
    stop(errorCondition("The change network needs the cograph package; use type = \"bars\" without it.",
                        class = "nestimate_missing_package", call = NULL))
  }
  states <- attr(x, "states") %||% sort(unique(c(x$from, x$to)))
  e <- data.frame(from = x$from, to = x$to, prob_reference = x$prob_reference,
                  prob_comparison = x$prob_comparison, difference = x$difference)
  e$direction <- ifelse(is.na(x$excludes_zero), "unavailable",
                        ifelse(x$excludes_zero & x$lower > 0, "rises",
                               ifelse(x$excludes_zero & x$upper < 0, "falls", "unclear")))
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
  drawn <- cograph::get_edges(cograph::as_cograph(w))
  e <- e[match(paste(states[drawn$from], states[drawn$to]), paste(e$from, e$to)), , drop = FALSE]
  colour <- unname(c(rises = "#4A6FE3", falls = "#D33F6A", unclear = "#999999", unavailable = "#999999")[e$direction])
  style <- unname(c(rises = 1, falls = 2, unclear = 3, unavailable = 4)[e$direction])
  labelled <- e$direction %in% c("rises", "falls") & rank(-abs(e$difference), ties.method = "first") <= label_top
  loop <- e$from == e$to
  # loops have no direction to follow: splot labels them; the other labels are drawn below
  loop_label <- ifelse(labelled & loop, sprintf("%.2f \u2192 %.2f", e$prob_reference, e$prob_comparison), "")
  g <- cograph::splot(w, tna_styling = TRUE, minimum = 0, edge_color = colour, edge_style = style,
                      edge_labels = loop_label, edge_label_style = "none", edge_start_length = 0,
                      edge_label_color = colour, edge_label_fontface = "bold", edge_label_size = 0.55,
                      title = title %||% sprintf("%s: %s \u2192 %s", x$term[1], x$reference[1], x$comparison[1]),
                      ...)
  .tr_labels_along_edges(g, e, labelled & !loop, colour)
  rownames(e) <- NULL
  invisible(e)
}

# One label per edge, at its middle, rotated along it, just off the line on the side the
# edge bows to (each edge of a reciprocal pair bows to its own side, which separates the
# two labels). The arrow in the label points the way the edge runs on screen.
.tr_labels_along_edges <- function(g, e, which, colour) {
  if (!any(which)) return(invisible())
  x <- g$nodes$plot_x
  y <- g$nodes$plot_y
  from <- g$edges$from[which]
  to <- g$edges$to[which]
  curve <- g$edges$curve[which] %||% rep(0, sum(which))
  dx <- x[to] - x[from]
  dy <- y[to] - y[from]
  len <- sqrt(dx^2 + dy^2)
  off <- curve * len * 0.25
  small <- abs(off) > 0 & abs(off) < abs(curve) * 0.15
  off[small] <- sign(off[small]) * abs(curve[small]) * 0.15
  off <- off + graphics::strheight("0", cex = 0.85) * 0.9
  mx <- x[from] + dx / 2 - off * dy / len
  my <- y[from] + dy / 2 + off * dx / len
  usr <- graphics::par("usr")
  pin <- graphics::par("pin")
  angle <- atan2(dy * pin[2] / diff(usr[3:4]), dx * pin[1] / diff(usr[1:2])) * 180 / pi
  flip <- angle > 90 | angle < -90
  angle[flip] <- angle[flip] - sign(angle[flip]) * 180
  d <- e[which, , drop = FALSE]
  label <- ifelse(flip, sprintf("%.2f \u2190 %.2f", d$prob_comparison, d$prob_reference),
                  sprintf("%.2f \u2192 %.2f", d$prob_reference, d$prob_comparison))
  halo <- expand.grid(hx = c(-1, 0, 1), hy = c(-1, 0, 1))
  nudge_x <- graphics::strwidth("0", cex = 0.85) * 0.12
  nudge_y <- graphics::strheight("0", cex = 0.85) * 0.12
  # text() takes one rotation per call: one call per label, a white halo first
  invisible(Map(function(lx, ly, lab, a, col) {
    graphics::text(lx + halo$hx * nudge_x, ly + halo$hy * nudge_y, lab, srt = a, col = "white",
                   cex = 0.85, font = 2)
    graphics::text(lx, ly, lab, srt = a, col = col, cex = 0.85, font = 2)
  }, mx, my, label, angle, colour[which]))
}
