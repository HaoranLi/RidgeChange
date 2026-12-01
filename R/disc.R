# A DISC shape gives the gap to the split, the gap to the end, and the
# last admissible start. Each shape includes every start from zero to
# last_start, so the scan can slide its windows without storing triples.
.disc_shapes <- function(n, varepsilon) {
    increment <- n * varepsilon
    tolerance <- 8 * .Machine$double.eps * n
    max_units <- floor((n + tolerance) / increment)

    shapes <- lapply(seq.int(2L, max_units), function(total_units) {
        split_offset <- seq_len(total_units - 1L) * increment
        end_offset <- total_units * increment

        # As the start moves within one observation interval, the floored
        # split and end can each advance once. Include both crossing phases.
        split_phase <- ceiling(split_offset - tolerance) - split_offset
        end_phase <- ceiling(end_offset - tolerance) - end_offset
        split_crosses <- split_phase > tolerance
        phase <- c(rep.int(0, length(split_offset)), split_phase[split_crosses])
        split_at_phase <- c(split_offset, split_offset[split_crosses])
        if (end_phase > tolerance) {
            phase <- c(phase, rep.int(end_phase, length(split_offset)))
            split_at_phase <- c(split_at_phase, split_offset)
        }

        left_gap <- as.integer(floor(split_at_phase + phase + tolerance))
        total_gap <- as.integer(floor(end_offset + phase + tolerance))
        last_start <- as.integer(n - ceiling(end_offset + phase - tolerance))
        valid <- left_gap > 0L & total_gap > left_gap & last_start >= 0L
        cbind(left_gap, total_gap, last_start)[valid, , drop = FALSE]
    })
    shapes <- do.call(rbind, shapes)

    # Equal gaps generate nested sets of starts, so keep the longest one.
    gap_key <- shapes[, "left_gap"] + (as.double(n) + 1) * shapes[, "total_gap"]
    by_gap <- order(gap_key, -shapes[, "last_start"])
    shapes[sort(by_gap[!duplicated(gap_key[by_gap])]), , drop = FALSE]
}
