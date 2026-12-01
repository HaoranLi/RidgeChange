RidgeCP <- function(X, scan = "SC", Lambda = NULL, varepsilon = NULL, a = 0.6,
                    B = 999L, alpha = 0.05, null_grid_size = 1024L) {
    if (!is.character(scan) || length(scan) != 1L || !is.null(dim(scan)) ||
        !scan %in% c("SC", "MC", "DISC")) {
        stop('scan must be one of "SC", "MC", or "DISC".', call. = FALSE)
    }
    if (is.numeric(X) && is.null(dim(X))) X <- matrix(X, nrow = 1L)
    if (!is.matrix(X) || !is.numeric(X) || nrow(X) < 1L || ncol(X) < 3L ||
        any(!is.finite(X))) {
        stop("X must be a finite numeric p x n matrix (or a vector) with n >= 3.",
             call. = FALSE)
    }
    n <- ncol(X)
    if (is.null(varepsilon)) varepsilon <- min(50 / n, 0.4)
    if (!.scalar_number(varepsilon) || varepsilon <= 0 || varepsilon >= 0.5) {
        stop("varepsilon must be in (0, 0.5).", call. = FALSE)
    }
    if (!is.null(Lambda) && (!is.numeric(Lambda) || !is.null(dim(Lambda)) ||
        !length(Lambda) || any(!is.finite(Lambda) | Lambda <= 0))) {
        stop("Lambda must be a nonempty numeric vector of finite positive values.",
             call. = FALSE)
    }
    if (!.scalar_number(a) || a < 0.5 || a > 1) {
        stop("a must be in [0.5, 1].", call. = FALSE)
    }
    if (!.scalar_number(B) || B < 0 || B != floor(B) || B >= .Machine$integer.max) {
        stop("B must be a nonnegative integer less than the R integer limit.", call. = FALSE)
    }
    if (!.scalar_number(alpha) || alpha <= 0 || alpha >= 1) {
        stop("alpha must be in (0, 1).", call. = FALSE)
    }
    if (!identical(null_grid_size, Inf) &&
        (!.scalar_number(null_grid_size) || null_grid_size < 1 ||
         null_grid_size != floor(null_grid_size))) {
        stop("null_grid_size must be a positive integer or Inf.", call. = FALSE)
    }

    grid <- .scan_grid(scan, n, varepsilon)
    prep <- .ridge_preprocess(X, Lambda, simulate_null = B > 0L)
    Lambda <- prep$Lambda
    p <- nrow(X)
    B <- as.integer(B)
    null_triples <- if (B > 0L) .null_grid(grid, null_grid_size)

    best_score <- -Inf
    for (j in seq_along(Lambda)) {
        # The rotated data have zero mean, and the unused directions are zero.
        weights <- sqrt(n / (1 + (sqrt(Lambda[j]) / prep$singular)^2))
        Y <- sweep(t(prep$rotation), 1L, weights, `*`)
        cumul <- cbind(0, t(vapply(seq_len(nrow(Y)), function(i) cumsum(Y[i, ]),
                                   numeric(n))))
        cumul[, n + 1L] <- 0
        maximum <- .scan_maximum(grid, cumul, scan)
        theta <- prep$theta[j]
        ratio <- (maximum$value / p) / theta
        # expm1 avoids cancellation when the observed value is near theta.
        score <- (sqrt(p) * theta / prep$scale[j]) * expm1(a * log(ratio)) / a
        if (!is.finite(score)) {
            stop("The standardized statistic is non-finite. Rescale X or adjust Lambda.",
                 call. = FALSE)
        }
        if (score > best_score) {
            best_score <- score
            best_triple <- maximum$triple
            best_lambda <- j
        }
    }

    change_point <- as.integer(best_triple[2L])
    result <- list(
        method = scan,
        statistic = best_score,
        change_point = change_point,
        window = stats::setNames(as.integer(best_triple), c("start", "split", "end")),
        change_fraction = change_point / n,
        lambda = Lambda[best_lambda],
        Lambda = Lambda,
        varepsilon = varepsilon,
        a = a,
        p_value = NA_real_,
        critical_value = NA_real_,
        reject = NA,
        alpha = alpha,
        B = B,
        null_grid_points = 0L
    )
    if (B > 0L) {
        draws <- .null_maxima(null_triples, prep$ridge_factor, B)
        p_value <- (1 + sum(draws >= best_score)) / (B + 1)
        allowed <- floor(alpha * (B + 1))
        if ((allowed + 1) / (B + 1) <= alpha) allowed <- allowed + 1
        if (allowed / (B + 1) > alpha) allowed <- allowed - 1
        result$p_value <- p_value
        result$critical_value <- if (allowed == 0) Inf else sort(draws)[B + 1 - allowed]
        result$reject <- p_value <= alpha
        result$null_grid_points <- nrow(null_triples)
    }
    result
}

.scalar_number <- function(x) {
    is.numeric(x) && length(x) == 1L && is.null(dim(x)) && is.finite(x)
}

.ridge_preprocess <- function(X, Lambda, simulate_null) {
    p <- nrow(X)
    n <- ncol(X)
    d <- min(p, n - 1L)
    centered <- X - rowMeans(X)
    if (any(!is.finite(centered))) {
        stop("Centering X overflowed. Rescale X.", call. = FALSE)
    }
    # SVD of X / sqrt(n) gives the nonzero spectrum of S_n. The right
    # singular vectors give the coordinates of the observations up to scaling.
    fit <- svd(centered / sqrt(n), nu = 0L, nv = d)
    singular <- fit$d[seq_len(d)]
    tolerance <- max(p, n) * .Machine$double.eps * singular[1L]
    keep <- singular > tolerance
    if (!any(keep)) stop("X has zero sample variance.", call. = FALSE)
    singular <- singular[keep]
    padding <- n - 1L - length(singular)
    if (padding == 0L && diff(range(singular)) <= tolerance) {
        stop("The sample spectrum gives zero estimated null variance.", call. = FALSE)
    }

    if (is.null(Lambda)) {
        tail_scale <- if (length(singular) > 1L) {
            sum(singular[-1L]^2) / (p - 1L)
        } else {
            singular[1L]^2 / p
        }
        Lambda <- signif(tail_scale, 2L) * c(0.1 * max(p / n, 1), 1, 10)
        if (any(!is.finite(Lambda) | Lambda <= 0)) {
            stop("The default Lambda is outside the numeric range. Rescale X.",
                 call. = FALSE)
        }
    }
    Lambda <- unique(as.double(Lambda))

    # s_i are eigenvalues of n/(n-1) S_n and q_ij = s_i/(s_i+lambda_j).
    # Gamma_hat is 2/p times the Gram matrix of these q columns centered
    # across n-1 rows, padding the observed spectrum with zeros as needed.
    ratio <- outer(singular * sqrt(n / (n - 1)), sqrt(Lambda), `/`)
    q <- 1 / (1 + (1 / ratio)^2)
    totals <- colSums(q)
    theta <- totals / p
    means <- totals / (n - 1)
    centered_q <- sweep(q, 2L, means, `-`)
    if (padding > 0L) {
        # The omitted zero-spectrum rows all have the same centered value.
        centered_q <- rbind(centered_q, -sqrt(padding) * means)
    } else {
        # At very small ridges, center the negative complements to preserve
        # differences between q values close to one.
        near_one <- which(means > 0.5)
        complements <- -1 / (1 + ratio[, near_one, drop = FALSE]^2)
        centered_q[, near_one] <- sweep(complements, 2L, colMeans(complements), `-`)
    }

    magnitude <- apply(abs(centered_q), 2L, max)
    if (any(theta <= 0 | magnitude <= 0)) {
        stop("Null variance is zero for at least one ridge. Adjust Lambda or check X.",
             call. = FALSE)
    }
    scaled <- sweep(centered_q, 2L, magnitude, `/`)
    norms <- sqrt(colSums(scaled^2))
    scale <- magnitude * norms * sqrt(2 / p)
    ridge_factor <- if (simulate_null) {
        .correlation_factor(crossprod(sweep(scaled, 2L, norms, `/`)))
    }
    list(Lambda = Lambda, singular = singular, rotation = fit$v[, keep, drop = FALSE],
         theta = theta, scale = scale, ridge_factor = ridge_factor)
}
