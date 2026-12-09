# Flow views of landscape_trend(): the occupancy surface with its net
# circulation, a timeline of state rows, the same on concentric rings, and a
# circular index plot. All draw the windows (or slices) of one fitted trend:
# the blocks come from its heights, the arrows from its flows table.

utils::globalVariables(c("x", "y", "r", "label", "side", "half", "pos", "direction",
                         "id", "hjust", "x_label", "y_label"))

# Blocks of a trend: one row per network, position and state, with the size
# a block is drawn at (the cup depth, or the stationary share for an
# occupancy trend) and its position along the second axis.
#' @noRd
.ls_flow_blocks <- function(x) {
  s <- x$table[x$table$feature == "well", ]
  size <- if (x$depth == "stay") s$depth else exp(-s$potential)
  data.frame(group = s$group, value = s$value, label = s$label, state = s$state,
             lane = match(s$state, x$states), pos = .ls_positions(s$group, s$value),
             size = ifelse(is.finite(size), size, NA_real_))
}

# Positions along the second axis, numbered within each network: networks
# traced along a covariate each have a grid of their own.
#' @noRd
.ls_positions <- function(group, value) {
  as.integer(stats::ave(value, group, FUN = \(v) match(v, sort(unique(v)))))
}

# The first and the last position of every network, for the end caps: a
# network with fewer windows ends earlier.
#' @noRd
.ls_end_rows <- function(b) {
  last <- stats::ave(b$pos, b$group, FUN = max)
  out <- b[b$pos == 1L | b$pos == last, , drop = FALSE]
  out$end <- ifelse(out$pos == 1L, "first", "last")
  out
}

# Labels of the positions of every network; `shared` when every network has
# the same label at every position, so that one axis serves all panels.
#' @noRd
.ls_position_labels <- function(b) {
  labels <- unique(b[order(b$group, b$pos), c("group", "pos", "label")])
  per_pos <- tapply(labels$label, labels$pos, \(l) length(unique(l)))
  list(labels = labels, shared = all(per_pos == 1L))
}

# Sectors of a set of blocks, or an empty frame when no block has a size.
#' @noRd
.ls_sectors <- function(r_in, r_out, theta, half_width, state, group) {
  if (!length(r_in)) {
    return(data.frame(x = numeric(0), y = numeric(0), id = integer(0),
                      state = character(0), group = character(0)))
  }
  do.call(rbind, Map(\(r0, r1, th, id, st, g)
    data.frame(.ls_sector(r0, r1, th - half_width, th + half_width),
               id = id, state = st, group = g),
    r_in, r_out, theta, seq_along(r_in), state, group))
}

# Arrows of a trend: one row per network, position and pair with a net
# movement, from the state it leaves to the state it reaches.
#' @noRd
.ls_flow_arrows <- function(x, arrows) {
  f <- x$flows
  if (is.null(f)) .ls_bad("This object predates the flows table; refit it.")
  wells <- x$table[x$table$feature == "well", ]
  lookup <- unique(data.frame(key = paste(wells$group, wells$value),
                              pos = .ls_positions(wells$group, wells$value)))
  f <- f[is.finite(f$net) & f$net != 0, ]
  from <- match(f$from, x$states)
  to <- match(f$to, x$states)
  up <- f$net > 0
  out <- data.frame(group = f$group, pos = lookup$pos[match(paste(f$group, f$value), lookup$key)],
                    source = ifelse(up, from, to), target = ifelse(up, to, from),
                    size = abs(f$net), supported = f$excludes_zero %in% TRUE)
  switch(arrows, supported = out[out$supported, ], all = out, none = out[0, ])
}

#' @noRd
.ls_flow_direction <- function(x, up) {
  kk <- length(x$states)
  factor(ifelse(up, sprintf("towards %s", x$states[kk]), sprintf("towards %s", x$states[1L])),
         levels = sprintf("towards %s", x$states[c(kk, 1L)]))
}

#' @noRd
.ls_flow_fill <- function(x, pal) {
  kk <- length(x$states)
  c(pal, stats::setNames(c("#4A6FE3", "#D33F6A"),
                         sprintf("towards %s", x$states[c(kk, 1L)])))
}

# Outline of a straight arrow from (x, y0) to the tip at (x, y1), tapering
# from half-width h0 at its start to a thin shaft, with an arrowhead.
# The state and direction colours; with nothing drawn the scale gets fixed
# limits, or ggplot warns that no value matches.
#' @noRd
.ls_fill_scale <- function(fill, empty) {
  ggplot2::scale_fill_manual(values = fill, breaks = names(fill),
                             limits = if (empty) names(fill) else NULL, name = NULL)
}

# Half-thickness of each block on a scale where the largest fills `share` of
# the row; 0 for every block when no size is positive.
#' @noRd
.ls_half <- function(size, share) {
  top <- suppressWarnings(max(size, na.rm = TRUE))
  if (!is.finite(top) || top <= 0) return(ifelse(is.finite(size), 0, NA_real_))
  share * size / top
}

#' @noRd
.ls_tapered_arrow <- function(x, y0, y1, h0) {
  s <- sign(y1 - y0)
  h2 <- 0.25 * h0
  head_len <- min(0.14, 0.5 * abs(y1 - y0))
  hh <- max(2.4 * h2, 0.045)
  neck <- y1 - s * head_len
  data.frame(x = c(x - h0, x - h2, x - hh, x, x + hh, x + h2, x + h0),
             y = c(y0, neck, neck, y1, neck, neck, y0))
}

# A point at radius r and angle theta (clockwise from the top), moved w
# across the radius.
#' @noRd
.ls_polar <- function(r, theta, w = 0) {
  data.frame(x = r * sin(theta) + w * cos(theta), y = r * cos(theta) - w * sin(theta))
}

#' @noRd
.ls_sector <- function(r_in, r_out, a0, a1, n = 24L) {
  arc <- seq(a0, a1, length.out = n)
  rbind(.ls_polar(r_out, arc), .ls_polar(r_in, rev(arc)))
}

#' @noRd
.ls_radial_arrow <- function(theta, r0, r1, h0) {
  s <- sign(r1 - r0)
  h2 <- 0.25 * h0
  head_len <- min(0.14, 0.5 * abs(r1 - r0))
  hh <- max(2.4 * h2, 0.045)
  neck <- r1 - s * head_len
  .ls_polar(c(r0, neck, neck, r1, neck, neck, r0), theta,
            c(-h0, -h2, -hh, 0, hh, h2, h0))
}

# Where the arrows of a column stand. One between neighbouring states sits
# left of the middle, in the gap between their blocks. Longer ones pass other
# states, so each gets its own place right of the middle. `shrink` narrows
# every arrow of the figure alike when a column holds many.
#' @noRd
.ls_place_arrows <- function(a) {
  span <- abs(a$target - a$source)
  column <- paste(a$group, a$pos, span > 1L, sep = "\r")
  n <- stats::ave(span, column, FUN = length)
  i <- stats::ave(pmin(a$source, a$target) + span / 100, column,
                  FUN = \(v) rank(v, ties.method = "first"))
  step <- pmin(0.2, 0.46 / n)
  a$offset <- ifelse(span == 1L, -0.15, 0.2 + (i - (n + 1) / 2) * step)
  a$shrink <- min(1, step[span > 1L] / 0.2)
  a
}

# State colours for text: a light one (yellow) is darkened to a contrast of
# at least 3 with white.
#' @noRd
.ls_text_colors <- function(pal) {
  rgb <- grDevices::col2rgb(pal) / 255
  linear <- ifelse(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055)^2.4)
  light <- colSums(linear * c(0.2126, 0.7152, 0.0722))
  f <- pmin(1, 0.3 / pmax(light, 0.01))^(1 / 2.2)
  out <- grDevices::rgb(t(rgb) * f)
  stats::setNames(out, names(pal))
}

# Long state names on several lines.
#' @noRd
.ls_wrap <- function(states, width = 13L) {
  vapply(strwrap(states, width, simplify = FALSE), paste, character(1),
         collapse = "\n")
}

#' @noRd
.ls_arrow_polygons <- function(a, outline) {
  if (!nrow(a)) return(data.frame(x = numeric(0), y = numeric(0), id = integer(0),
                                  group = character(0), direction = factor()))
  a$id <- seq_len(nrow(a))
  do.call(rbind, Map(\(x0, y0, y1, h0, id, group, direction)
    data.frame(outline(x0, y0, y1, h0), id = id, group = group, direction = direction),
    a$x0, a$y0, a$y1, a$h0, a$id, a$group, a$direction))
}

# One panel per network, titled only when there are several.
#' @noRd
.ls_facets <- function(x, ...) {
  if (length(x$groups) > 1L) ggplot2::facet_wrap(~ group, ...) else NULL
}

#' @noRd
.ls_flow_caption <- function(x, arrows, missing) {
  .ls_caption(
    if (missing > 0L) sprintf("%d block%s not estimable, not drawn.", missing,
                              if (missing == 1L) "" else "s"),
    if (arrows == "supported" && x$iter == 0L)
      "No resamples (iter = 0), so no arrows; arrows = \"all\" draws them.",
    if (!is.null(x$drawn_every)) sprintf(
      "One window drawn every %d time steps.", as.integer(x$drawn_every)),
    .ls_sparse_text(x))
}

#' @noRd
.ls_end_names <- function(x) {
  if (.ls_is_phase(x) || !is.null(x$periods)) c("Start", "End") else c("Lowest", "Highest")
}

# Timeline: one row of blocks per state, the second axis left to right, a
# cap at each end with the first and last value, arrows between the rows.
#' @noRd
.ls_plot_timeline <- function(x, arrows, pal) {
  kk <- length(x$states)
  row_gap <- 1.2
  b <- .ls_flow_blocks(x)
  b$y <- b$lane * row_gap
  b$half <- .ls_half(b$size, 0.45 * row_gap)
  half_at <- function(g, lane, p) {
    h <- b$half[match(paste(g, lane, p), paste(b$group, b$lane, b$pos))]
    ifelse(is.finite(h), h, 0)
  }
  a <- .ls_flow_arrows(x, arrows)
  if (nrow(a)) {
    a <- .ls_place_arrows(a)
    s <- sign(a$target - a$source)
    a$h0 <- a$shrink * (0.012 + 0.085 * a$size / max(a$size))
    a$y0 <- a$source * row_gap + s * (half_at(a$group, a$source, a$pos) + 0.02)
    a$y1 <- a$target * row_gap - s * (half_at(a$group, a$target, a$pos) + 0.02)
    a$x0 <- a$pos + a$offset
    a$direction <- .ls_flow_direction(x, s > 0)
  }
  shapes <- .ls_arrow_polygons(a, .ls_tapered_arrow)
  n_pos <- max(b$pos)
  ends_name <- .ls_end_names(x)
  # caps wide enough for their values when many positions share the width
  cap_half <- 0.42 * max(1, n_pos / 14)
  cap_x <- c(0.32 - cap_half, n_pos + 0.68 + cap_half)
  caps <- data.frame(group = rep(x$groups, each = 2L), label = rep(ends_name, length(x$groups)),
                     x = rep(cap_x, length(x$groups)))
  y_low <- row_gap - 0.55 * row_gap
  y_high <- kk * row_gap + 0.55 * row_gap
  ends <- .ls_end_rows(b)
  ends$x <- ifelse(ends$end == "first", cap_x[1L], cap_x[2L])
  ends$label <- ifelse(is.finite(ends$size), sprintf("%.2f", round(ends$size, 2) + 0), "")
  b$state <- factor(b$state, levels = x$states)
  ends$state <- factor(ends$state, levels = x$states)
  fill <- .ls_flow_fill(x, pal)
  # one axis when the networks share their positions; otherwise each panel
  # carries its own labels under its bottom row
  pl <- .ls_position_labels(b)
  axis_labels <- unique(pl$labels[, c("pos", "label")])
  panel_labels <- if (pl$shared) pl$labels[0, ] else pl$labels
  ggplot2::ggplot() +
    ggplot2::geom_rect(data = b, ggplot2::aes(xmin = pos - 0.47, xmax = pos + 0.47,
                                              ymin = y - half, ymax = y + half, fill = state),
                       alpha = 0.9, na.rm = TRUE) +
    ggplot2::geom_polygon(data = shapes, ggplot2::aes(x, y, group = id, fill = direction),
                          colour = NA) +
    ggplot2::geom_rect(data = caps, ggplot2::aes(xmin = x - cap_half, xmax = x + cap_half),
                       ymin = y_low, ymax = y_high, fill = "grey92", colour = "grey60",
                       linewidth = 0.3) +
    ggplot2::geom_text(data = caps, ggplot2::aes(x, label = label), y = y_high + 0.12,
                       vjust = 0, size = 3.6, fontface = "bold", colour = "grey25") +
    ggplot2::geom_text(data = ends, ggplot2::aes(x, y, label = label, colour = state),
                       size = 3.4, fontface = "bold", show.legend = FALSE) +
    ggplot2::geom_text(data = panel_labels, ggplot2::aes(pos, label = label), y = y_low,
                       vjust = 1, size = 3, colour = "grey30") +
    .ls_facets(x, ncol = 1L) +
    ggplot2::scale_y_continuous(breaks = seq_len(kk) * row_gap, labels = x$states,
                                expand = ggplot2::expansion(add = c(0.1, 0.45))) +
    ggplot2::scale_x_continuous(breaks = if (pl$shared) axis_labels$pos else NULL,
                                labels = if (pl$shared) axis_labels$label else NULL,
                                guide = ggplot2::guide_axis(check.overlap = TRUE),
                                expand = ggplot2::expansion(add = 0.2)) +
    .ls_fill_scale(fill, empty = !nrow(shapes) && !any(is.finite(b$size) & b$size > 0)) +
    ggplot2::scale_colour_manual(values = .ls_text_colors(pal), guide = "none") +
    # square blocks, until many periods would flatten the rows to nothing
    (if (n_pos <= 20L) ggplot2::coord_fixed(ratio = 1) else
      ggplot2::coord_cartesian()) +
    ggplot2::labs(x = if (.ls_is_phase(x)) sprintf(
      "Window (%d time steps)", x$window) else x$along, y = NULL,
      caption = .ls_flow_caption(x, arrows, sum(!is.finite(b$size)))) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), legend.position = "bottom",
                   strip.text = ggplot2::element_text(face = "bold"))
}

# Positions on a circle: clockwise from the top, with a gap of `gap` slots
# at the top and `reserved` slots on each side of it.
#' @noRd
.ls_circle_angles <- function(n_pos, gap, reserved = 0) {
  slot <- 2 * pi / (n_pos + 2 * reserved + gap)
  list(slot = slot, angle = (seq_len(n_pos) - 0.5 + reserved + gap / 2) * slot,
       ends = c((reserved / 2 + gap / 2) * slot,
                (n_pos + 1.5 * reserved + gap / 2) * slot))
}

# Slots of the gap at the top that holds the state names: two, or a little
# over a fifth of the circle.
#' @noRd
.ls_gap_slots <- function(n) max(2, 0.27 * n)

# Rings: one ring per state, the first state inside, the second axis
# clockwise from the top; a sector is as thick as the state's attraction.
#' @noRd
.ls_plot_rings <- function(x, arrows, pal) {
  kk <- length(x$states)
  inner <- 1.5
  ring_gap <- 1
  b <- .ls_flow_blocks(x)
  n_pos <- max(b$pos)
  ang <- .ls_circle_angles(n_pos, gap = .ls_gap_slots(n_pos))
  b$r <- inner + (b$lane - 1) * ring_gap
  b$half <- .ls_half(b$size, 0.45 * ring_gap)
  b$theta <- ang$angle[b$pos]
  shown <- b[is.finite(b$half) & b$half > 0, ]
  sectors <- .ls_sectors(shown$r - shown$half, shown$r + shown$half, shown$theta,
                         0.47 * ang$slot, shown$state, shown$group)
  half_at <- function(g, lane, p) {
    h <- b$half[match(paste(g, lane, p), paste(b$group, b$lane, b$pos))]
    ifelse(is.finite(h), h, 0)
  }
  a <- .ls_flow_arrows(x, arrows)
  if (nrow(a)) {
    a <- .ls_place_arrows(a)
    s <- sign(a$target - a$source)
    a$h0 <- a$shrink * (0.012 + 0.085 * a$size / max(a$size))
    a$y0 <- inner + (a$source - 1) * ring_gap + s * (half_at(a$group, a$source, a$pos) + 0.02)
    a$y1 <- inner + (a$target - 1) * ring_gap - s * (half_at(a$group, a$target, a$pos) + 0.02)
    a$x0 <- ang$angle[a$pos] + a$offset * ang$slot
    a$direction <- .ls_flow_direction(x, s > 0)
  }
  shapes <- .ls_arrow_polygons(a, .ls_radial_arrow)
  outer_r <- inner + (kk - 1) * ring_gap + 0.45 * ring_gap + 0.45
  labels <- .ls_position_labels(b)$labels
  position_labels <- data.frame(.ls_polar(outer_r, ang$angle[labels$pos]), label = labels$label,
                                group = labels$group)
  # the state names and their first and last values sit in the gap at the top:
  # the first position is right of the gap, the last left of it
  ends <- .ls_end_rows(b)
  ends$side <- ifelse(ends$end == "first", 1, -1)
  ends <- cbind(ends, .ls_polar(ends$r, 0, ends$side * 0.08))
  ends$label <- ifelse(is.finite(ends$size), sprintf("%.2f", round(ends$size, 2) + 0), "")
  names_d <- data.frame(x = 0, y = inner + (seq_len(kk) - 1) * ring_gap + 0.18,
                        label = .ls_wrap(x$states), state = factor(x$states, levels = x$states))
  end_words <- data.frame(x = c(-0.08, 0.08), y = inner - 0.55,
                          label = rev(tolower(.ls_end_names(x))), hjust = c(1, 0))
  sectors$state <- factor(sectors$state, levels = x$states)
  ends$state <- factor(ends$state, levels = x$states)
  fill <- .ls_flow_fill(x, pal)
  ggplot2::ggplot() +
    ggplot2::geom_polygon(data = sectors, ggplot2::aes(x, y, group = id, fill = state), alpha = 0.9) +
    ggplot2::geom_polygon(data = shapes, ggplot2::aes(x, y, group = id, fill = direction),
                          colour = NA) +
    ggplot2::geom_text(data = position_labels, ggplot2::aes(x, y, label = label), size = 3.2,
                       colour = "grey30") +
    ggplot2::geom_text(data = names_d, ggplot2::aes(x, y, label = label, colour = state),
                       size = 3, vjust = 0, lineheight = 0.85, show.legend = FALSE) +
    ggplot2::geom_text(data = ends, ggplot2::aes(x, y, label = label, colour = state,
                                                 hjust = ifelse(side < 0, 1, 0)),
                       size = 2.9, fontface = "bold", show.legend = FALSE) +
    ggplot2::geom_text(data = end_words, ggplot2::aes(x, y, label = label, hjust = hjust),
                       size = 3, colour = "grey40") +
    .ls_facets(x) +
    .ls_fill_scale(fill, empty = !nrow(shapes) && !any(is.finite(b$size) & b$size > 0)) +
    ggplot2::scale_colour_manual(values = .ls_text_colors(pal), guide = "none") +
    ggplot2::coord_fixed() +
    ggplot2::labs(caption = .ls_flow_caption(x, arrows, sum(!is.finite(b$size)))) +
    ggplot2::theme_void(base_size = 12) +
    ggplot2::theme(legend.position = "bottom",
                   strip.text = ggplot2::element_text(size = 13, face = "bold"))
}

# Circular index plot: one wedge per position, each a stack of touching
# blocks, the first state inside; every wedge has the same length and a
# block takes its state's share of the wedge.
#' @noRd
.ls_plot_wheel <- function(x, arrows, pal) {
  inner <- 1.2
  span <- 2.8
  b <- .ls_flow_blocks(x)
  n_pos <- max(b$pos)
  # the gap at the top holds the state names
  ang <- .ls_circle_angles(n_pos, gap = .ls_gap_slots(n_pos + 2), reserved = 1)
  b <- b[order(b$group, b$pos, b$lane), ]
  height <- ifelse(is.finite(b$size), b$size, 0)
  total <- stats::ave(height, b$group, b$pos, FUN = sum)
  b$share <- ifelse(total > 0, height / total, 0)
  b$r_out <- inner + span * stats::ave(b$share, b$group, b$pos, FUN = cumsum)
  b$r_in <- b$r_out - span * b$share
  b$r_mid <- (b$r_in + b$r_out) / 2
  b$theta <- ang$angle[b$pos]
  shown <- b[b$share > 0, ]
  sectors <- .ls_sectors(shown$r_in, shown$r_out, shown$theta, 0.5 * ang$slot,
                         shown$state, shown$group)
  mid_at <- function(g, lane, p) b$r_mid[match(paste(g, lane, p), paste(b$group, b$lane, b$pos))]
  a <- .ls_flow_arrows(x, arrows)
  if (nrow(a)) {
    a <- .ls_place_arrows(a)
    s <- sign(a$target - a$source)
    a$h0 <- a$shrink * (0.012 + 0.085 * a$size / max(a$size))
    a$y0 <- mid_at(a$group, a$source, a$pos)
    a$y1 <- mid_at(a$group, a$target, a$pos)
    a$x0 <- ang$angle[a$pos] + a$offset * ang$slot
    a$direction <- .ls_flow_direction(x, s > 0)
    a <- a[is.finite(a$y0) & is.finite(a$y1) & a$y0 != a$y1, ]
  }
  shapes <- .ls_arrow_polygons(a, .ls_radial_arrow)
  # end caps: half a wedge wide, beside the first and the last wedge
  end_names <- .ls_end_names(x)
  cap_theta <- ang$ends + c(0.25, -0.25) * ang$slot
  caps <- do.call(rbind, Map(\(g, side, th)
    data.frame(.ls_sector(inner, inner + span, th - 0.25 * ang$slot, th + 0.25 * ang$slot),
               group = g, id = paste(g, side)),
    rep(x$groups, each = 2L), rep(end_names, length(x$groups)),
    rep(cap_theta, length(x$groups))))
  cap_names <- data.frame(group = rep(x$groups, each = 2L), label = rep(end_names, length(x$groups)),
                          .ls_polar(inner + span + 0.3, rep(cap_theta, length(x$groups))))
  ends <- .ls_end_rows(b)
  ends$side <- ifelse(ends$end == "first", 1L, 2L)
  ends$label <- ifelse(is.finite(ends$size), sprintf("%.2f", round(ends$size, 2) + 0), "")
  ends$r <- ifelse(ends$share > 0, ends$r_mid, ends$r_in)
  # values of thin blocks would overlap in a cap: keep them apart, inside out
  gap <- 0.06 * span * max(lengths(strsplit(.ls_wrap(x$states), "\n")))
  ends <- do.call(rbind, lapply(split(ends, list(ends$group, ends$side), drop = TRUE), \(e) {
    e <- e[order(e$r), ]
    e$r <- Reduce(\(prev, r) max(r, prev + gap), e$r[-1L], accumulate = TRUE,
                  init = max(e$r[1L], inner + gap / 2))
    e
  }))
  # the state names in the gap, level with their values in the start cap, so
  # that each block is named and not told apart by colour alone
  names_d <- ends[ends$side == 1L, c("group", "state", "r")]
  names_d$x <- 0
  ends <- cbind(ends, .ls_polar(ends$r, cap_theta[ends$side]))
  labels <- .ls_position_labels(b)$labels
  position_labels <- data.frame(.ls_polar(inner + span + 0.3, ang$angle[labels$pos]),
                                label = labels$label, group = labels$group)
  sectors$state <- factor(sectors$state, levels = x$states)
  ends$state <- factor(ends$state, levels = x$states)
  names_d$state <- factor(names_d$state, levels = x$states)
  fill <- .ls_flow_fill(x, pal)
  ggplot2::ggplot() +
    ggplot2::geom_polygon(data = caps, ggplot2::aes(x, y, group = id), fill = "grey92",
                          colour = "grey60", linewidth = 0.3) +
    ggplot2::geom_polygon(data = sectors, ggplot2::aes(x, y, group = id, fill = state),
                          colour = "white", linewidth = 0.6) +
    ggplot2::geom_polygon(data = shapes, ggplot2::aes(x, y, group = id, fill = direction),
                          colour = "white", linewidth = 0.35) +
    ggplot2::geom_text(data = position_labels, ggplot2::aes(x, y, label = label), size = 3.2,
                       colour = "grey30") +
    ggplot2::geom_text(data = cap_names, ggplot2::aes(x, y, label = label), size = 3.4,
                       fontface = "bold", colour = "grey25") +
    ggplot2::geom_text(data = ends, ggplot2::aes(x, y, label = label, colour = state), size = 2.8,
                       fontface = "bold", show.legend = FALSE) +
    ggplot2::geom_text(data = names_d, ggplot2::aes(x, r, label = .ls_wrap(as.character(state)),
                                                    colour = state), size = 2.7, lineheight = 0.85,
                       show.legend = FALSE) +
    .ls_facets(x) +
    .ls_fill_scale(fill, empty = !nrow(shapes) && !any(is.finite(b$size) & b$size > 0)) +
    ggplot2::scale_colour_manual(values = .ls_text_colors(pal), guide = "none") +
    ggplot2::coord_fixed() +
    ggplot2::labs(caption = .ls_flow_caption(x, arrows, sum(!is.finite(b$size)))) +
    ggplot2::theme_void(base_size = 12) +
    ggplot2::theme(legend.position = "bottom",
                   strip.text = ggplot2::element_text(size = 13, face = "bold"))
}

# Occupancy surface with each cup's floor traced over the second axis and
# the net circulation drawn as arrows over the ridges between neighbouring
# states. One persp() panel per network.
#' @noRd
.ls_plot_circulation <- function(x, theta, phi, arrows, pal) {
  if (x$depth != "occupancy") {
    .ls_bad("`type = \"circulation\"` draws the occupancy landscape; refit with `depth = \"occupancy\"`.")
  }
  circ <- x$circulation
  if (is.null(circ)) .ls_bad("This object predates the circulation table; refit it.")
  kk <- length(x$states)
  grids <- lapply(x$groups, \(g) .ls_trend_grid(x, g))
  heights <- unlist(lapply(grids, \(s) s$z))
  zlim <- if (any(is.finite(heights))) range(heights, finite = TRUE) else c(0, 1)
  if (diff(zlim) == 0) zlim <- zlim + c(-0.5, 0.5)   # a flat surface
  old_par <- graphics::par(mfrow = c(1L, length(grids)), mar = c(3, 3, 3, 3))
  on.exit(graphics::par(old_par), add = TRUE)
  ylab <- if (.ls_is_phase(x)) "Time step" else x$along
  ink <- .ls_text_colors(pal)
  invisible(Map(\(s, g) {
    # a surface needs two positions with a height, as in plot(type = "surface")
    if (length(s$y) < 2L || !any(is.finite(s$z))) {
      graphics::plot.new()
      graphics::title(main = if (length(x$groups) > 1L) g else "")
      graphics::text(0.5, 0.5, cex = 0.9, labels = sprintf(
        "Not estimable:\nfewer than two %s with a value for every state.",
        if (.ls_is_phase(x)) "windows" else "slices"))
      return(NULL)
    }
    pm <- .ls_persp(s$x, s$y, s$z, zlim, width = .ls_box_width(kk),
                    theta = theta, phi = phi,
                    col = grDevices::adjustcolor("grey90", 0.9), border = "grey70",
                    lwd = 0.3, shade = 0.2, axes = FALSE,
                    main = if (length(x$groups) > 1L) g else "")
    .ls_persp_axes(x, s, zlim, pm, ylab, "Potential")
    tab <- x$table[x$table$group == g, ]
    wells <- vapply(s$y, \(v) tab$potential[tab$value == v & tab$feature == "well"], numeric(kk))
    wells[!is.finite(wells)] <- NA_real_
    # each cup's floor over the second axis, with its first and last value
    invisible(lapply(seq_len(kk), \(i) {
      p <- grDevices::trans3d(i - 1, s$y, wells[i, ], pm)
      graphics::lines(p, col = pal[i], lwd = 4, lty = i)
      ends <- c(1L, length(s$y))
      graphics::text(p$x[ends], p$y[ends], ifelse(is.na(wells[i, ends]), "",
                                                 sprintf("%.2f", wells[i, ends])),
                     col = ink[i], font = 2, cex = 0.85, pos = c(2, 3))
    }))
    graphics::text(grDevices::trans3d(seq(0, kk - 1), min(s$y), zlim[1], pm),
                   labels = .ls_wrap(x$states), col = ink, font = 2,
                   cex = if (length(x$groups) > 1L) 0.65 else 0.9,
                   adj = c(0.5, 1.4), xpd = NA)
    # circulation over the ridges between neighbouring states (not the outer wall)
    cg <- circ[circ$group == g & match(circ$to, x$states) == match(circ$from, x$states) + 1L, ]
    cg <- cg[is.finite(cg$net) & cg$net != 0, ]
    cg <- switch(arrows, supported = cg[cg$excludes_zero %in% TRUE, ], all = cg, none = cg[0, ])
    if (nrow(cg)) {
      ridge <- tab[tab$feature == "ridge", ]
      cg$z <- ridge$potential[match(paste(cg$value, cg$from, cg$to, sep = "|"),
                                    paste(ridge$value, sub(" \\| .*$", "", ridge$state),
                                          sub("^.* \\| ", "", ridge$state), sep = "|"))]
      cg$i <- match(cg$from, x$states) - 1
      width <- 0.8 + 4 * abs(cg$net) / max(abs(cg$net))
      invisible(Map(\(y, j, lw, z, i) {
        if (!is.finite(z)) return(NULL)
        ends <- if (j > 0) c(i + 0.2, i + 0.8) else c(i + 0.8, i + 0.2)
        p <- grDevices::trans3d(ends, y, z, pm)
        graphics::arrows(p$x[1], p$y[1], p$x[2], p$y[2], lwd = lw, length = 0.09,
                         col = if (j > 0) "#4A6FE3" else "#D33F6A")
      }, cg$value, cg$net, width, cg$z, cg$i))
    }
    NULL
  }, grids, x$groups))
  graphics::mtext(.ls_flow_caption(x, arrows, 0L) %||% "", side = 1, line = 1,
                  cex = 0.7, adj = 1)
  invisible(x)
}
