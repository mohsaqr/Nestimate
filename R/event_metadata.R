# ==============================================================================
# The metadata of every event of a network
#
# `$metadata` holds one value per sequence: the mean of a numeric column, the
# most frequent value of any other. A column that changes within a sequence
# (the month of a student's records) is lost there. `$event_metadata` keeps
# it, one row per event, so `periods =` can read a network that was not built
# with the period column in `session`.
# ==============================================================================

# One row per event of a prepared event log: `.row` and `.position`, its cell
# in the sequence data, then the columns that can hold a period. A text
# column whose values mostly occur once holds ids or free text and is left
# out; so is a list column.
#' @noRd
.event_metadata <- function(prepared, action, actor, session) {
  long <- as.data.frame(prepared$long_data)
  cols <- setdiff(names(long), c(action, actor, session,
                                 grep("^\\.", names(long), value = TRUE)))
  holds_period <- vapply(long[cols], \(v) is.atomic(v) && is.null(dim(v)) &&
    (!is.character(v) || length(unique(v)) <= length(v) / 2), logical(1))
  cols <- cols[holds_period]
  if (length(cols) == 0L) return(NULL)
  out <- data.frame(
    .row = match(long$.session_id, prepared$meta_data$.session_id),
    .position = long$.sequence)
  out[cols] <- long[cols]
  out
}

# The events of some sequences, renumbered: `rows` is a logical vector.
#' @noRd
.event_rows <- function(events, rows) {
  if (is.null(events)) return(NULL)
  events$.row <- match(events$.row, which(rows))
  events <- events[!is.na(events$.row), , drop = FALSE]
  rownames(events) <- NULL
  events
}

# The events of several networks whose sequences are stacked in order.
#' @noRd
.stack_events <- function(nets) {
  events <- unname(lapply(nets, `[[`, "event_metadata"))
  if (any(vapply(events, is.null, logical(1)))) return(NULL)
  rows <- vapply(nets, \(net) nrow(net$data), integer(1), USE.NAMES = FALSE)
  before <- cumsum(c(0L, rows))[seq_along(rows)]
  shared <- Reduce(intersect, lapply(events, names))
  do.call(rbind, Map(\(e, n) {
    e$.row <- e$.row + n
    e[shared]
  }, events, before))
}

# Split every sequence of a state matrix into one sequence per period, the
# events of a period in their order, as `session = periods` would. A start
# marker (`begin`, the first column) goes with the sequence's first event, an
# end marker (the cell after its last event) with its last. Returns the
# states, and for every new sequence the row it comes from and its period.
#' @noRd
.split_by_period <- function(states, events, periods, begin = FALSE) {
  col <- events$.position + as.integer(begin)
  first <- which(events$.position == 1L)
  last <- which(events$.position == tabulate(events$.row)[events$.row])
  cells <- data.frame(
    event = c(seq_along(col), if (begin) first, last),
    col = c(col, if (begin) rep(1L, length(first)), col[last] + 1L))
  cells <- cells[cells$col <= ncol(states), ]
  period <- events[[periods]]
  row <- events$.row[cells$event]
  o <- order(row, match(period, unique(period))[cells$event], cells$col)
  cells <- cells[o, ]
  row <- row[o]
  key <- paste(row, match(period, unique(period))[cells$event])
  new_row <- match(key, unique(key))
  starts <- !duplicated(new_row)
  new_col <- sequence(tabulate(new_row))
  out <- matrix(NA_character_, sum(starts), max(new_col),
                dimnames = list(NULL, paste0("T", seq_len(max(new_col)))))
  out[cbind(new_row, new_col)] <- states[cbind(row, cells$col)]
  # the end column reserved for a marker can be empty in every sequence
  filled <- max(which(colSums(!is.na(out)) > 0L), 1L)
  list(states = out[, seq_len(filled), drop = FALSE], row = row[starts],
       period = period[cells$event[starts]])
}
