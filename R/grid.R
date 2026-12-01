.scan_grid <- function(method, n, varepsilon) {
    delta <- n * varepsilon
    tol <- 8 * .Machine$double.eps * n
    if (abs(delta - round(delta)) <= tol) delta <- round(delta)

    # Each row is a rectangular group of candidates: initial start, split
    # and end, followed by the counts of the primary and secondary offsets.
    if (method == "SC") {
        first <- max(1, floor(delta))
        last <- min(n - 1L, floor(n - delta + tol))
        groups <- matrix(c(0, first, n, last - first + 1, 1), nrow = 1L)
        slide <- c(0, 1, 0)
    } else if (method == "DISC" && delta > 0.5) {
        shapes <- .disc_shapes(n, varepsilon)
        groups <- cbind(0, shapes[, 1L], shapes[, 2L], shapes[, 3L] + 1L, 1)
        slide <- c(1, 1, 1)
    } else {
        groups <- .mc_groups(n, delta, tol)
        slide <- c(1, 0, 0)
    }

    counts <- groups[, 4L] * as.double(groups[, 5L])
    if (!length(counts)) stop("The scan has no admissible candidates.", call. = FALSE)
    list(groups = groups, counts = counts, slide = slide)
}

.mc_groups <- function(n, delta, tol) {
    # If the first segment uses integer boundaries that are too close,
    # move the middle boundary right by the shortfall inside its sample cell.
    # That move also increases the required length of the second segment.
    min_gap <- max(1L, ceiling(delta))
    split <- seq_len(n - 1L)

    make_groups <- function(left_count, required) {
        right_gap <- max(1L, floor(required + tol))
        first_end <- split + right_gap
        # The endpoint at n cannot be moved inside a sample cell.
        last_end <- ifelse(n - split + tol < required, n - 1L, n)
        right_count <- last_end - first_end + 1L
        keep <- left_count > 0 & right_count > 0
        groups <- cbind(start = 0, split, end = first_end, left_count, right_count)
        groups[keep, , drop = FALSE]
    }

    regular <- make_groups(split - min_gap + 1, delta)
    if (min_gap == 1L || delta == min_gap) return(regular)

    # Each split has at most one possible shorter left segment.
    short_gap <- min_gap - 1L
    short <- make_groups(as.integer(split >= short_gap), delta + (delta - short_gap))
    short[, 1L] <- short[, 2L] - short_gap
    groups <- rbind(regular, short)
    groups[order(groups[, 2L], groups[, 1L]), , drop = FALSE]
}

.grid_coordinates <- function(grid, group, offsets) {
    g <- grid$groups[group, , drop = FALSE]
    first <- offsets %/% g[, 5L]
    second <- offsets %% g[, 5L]
    cbind(g[, 1L] + first * grid$slide[1L],
          g[, 2L] + first * grid$slide[2L],
          g[, 3L] + first * grid$slide[3L] + second)
}

.scan_maximum <- function(grid, cumul, method) {
    n <- ncol(cumul) - 1L
    dimension <- nrow(cumul)
    use_gram <- method != "SC" && n <= 4096L && sum(grid$counts) >= 5 * n
    if (use_gram) gram <- crossprod(cumul)
    batch_size <- if (use_gram || method == "SC") 65536L else
        max(1, min(65536, floor(1e6 / dimension)))

    best_value <- -Inf
    for (i in seq_along(grid$counts)) {
        count <- grid$counts[i]
        for (first in seq.int(0, count - 1, by = batch_size)) {
            offsets <- seq.int(first, min(count, first + batch_size) - 1)
            triples <- .grid_coordinates(grid, i, offsets)
            start <- triples[, 1L] + 1L
            split <- triples[, 2L] + 1L
            end <- triples[, 3L] + 1L
            left <- split - start
            right <- end - split
            effective <- left * (right / (left + right))

            if (method == "SC") {
                prefix <- cumul[, split, drop = FALSE]
                values <- colSums(prefix^2) / effective
            } else if (use_gram) {
                values <- effective * .contrast_gram(gram, start, split, end, left, right)
            } else {
                left_mean <- sweep(cumul[, split, drop = FALSE] -
                                       cumul[, start, drop = FALSE], 2L, left, `/`)
                right_mean <- sweep(cumul[, end, drop = FALSE] -
                                        cumul[, split, drop = FALSE], 2L, right, `/`)
                values <- effective * colSums((right_mean - left_mean)^2)
            }

            winner <- which.max(values)
            if (values[winner] > best_value) {
                best_value <- values[winner]
                best_triple <- triples[winner, ]
            }
        }
    }
    list(value = best_value, triple = best_triple)
}

.contrast_gram <- function(gram, start, split, end, left, right) {
    a <- 1 / left
    b <- -(1 / left + 1 / right)
    c <- 1 / right
    stride <- nrow(gram)
    aa <- gram[start + (start - 1) * stride]
    bb <- gram[split + (split - 1) * stride]
    cc <- gram[end + (end - 1) * stride]
    ab <- gram[start + (split - 1) * stride]
    ac <- gram[start + (end - 1) * stride]
    bc <- gram[split + (end - 1) * stride]
    pmax(0, a^2 * aa + b^2 * bb + c^2 * cc +
             2 * (a * b * ab + a * c * ac + b * c * bc))
}
