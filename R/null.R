.null_grid <- function(grid, size) {
    cumulative <- cumsum(grid$counts)
    total <- cumulative[length(cumulative)]
    points <- min(total, size)
    if (points > 4096L) {
        stop("The selected Gaussian null grid has more than 4096 points. ",
             "Use a smaller null_grid_size or B = 0 for the statistic alone.",
             call. = FALSE)
    }
    if (points == total) {
        ranks <- seq_len(points)
    } else {
        # Choose one point per equal-count stratum with a deterministic
        # offset to avoid repeating a pattern in the scan order.
        i <- seq_len(points)
        offsets <- (i * ((sqrt(5) - 1) / 2)) %% 1
        ranks <- floor((i - 1 + offsets) * total / points) + 1
    }
    group <- findInterval(ranks - 1, c(0, cumulative))
    .grid_coordinates(grid, group, ranks - 1 - c(0, cumulative)[group])
}

.time_kernel <- function(triples) {
    start <- triples[, 1L]
    split <- triples[, 2L]
    end <- triples[, 3L]
    left <- split - start
    right <- end - split
    scale <- sqrt(left * (right / (left + right)))
    left_weight <- scale / left
    right_weight <- scale / right
    overlap <- function(a, b, c, d) {
        pmax(outer(b, d, pmin) - outer(a, c, pmax), 0)
    }
    left_right <- overlap(start, split, split, end) * tcrossprod(left_weight, right_weight)
    correlation <- overlap(start, split, start, split) * tcrossprod(left_weight) +
        overlap(split, end, split, end) * tcrossprod(right_weight) -
        left_right - t(left_right)
    covariance <- correlation^2
    diag(covariance) <- 1
    covariance
}

.correlation_factor <- function(covariance) {
    factor <- tryCatch(chol(covariance), error = function(e) NULL)
    if (!is.null(factor)) return(t(factor))

    # The eigenvalue projection handles both roundoff and singular kernels.
    decomposition <- eigen(covariance, symmetric = TRUE)
    positive <- decomposition$values > 0
    sweep(decomposition$vectors[, positive, drop = FALSE], 2L,
          sqrt(decomposition$values[positive]), `*`)
}

.null_maxima <- function(triples, ridge_factor, B) {
    time_factor <- .correlation_factor(.time_kernel(triples))
    time_rank <- ncol(time_factor)
    ridge_rank <- ncol(ridge_factor)
    batch_size <- max(1, floor(1e6 / (nrow(time_factor) * ridge_rank)))
    maxima <- numeric(B)
    ridge_transpose <- t(ridge_factor)
    for (first in seq.int(1L, B, by = batch_size)) {
        last <- min(B, first + batch_size - 1L)
        size <- last - first + 1L
        innovations <- matrix(stats::rnorm(time_rank * ridge_rank * size), nrow = time_rank)
        draws <- time_factor %*% innovations
        maxima[first:last] <- vapply(seq_len(size), function(i) {
            columns <- seq.int((i - 1L) * ridge_rank + 1L, i * ridge_rank)
            max(draws[, columns, drop = FALSE] %*% ridge_transpose)
        }, numeric(1))
    }
    maxima
}
