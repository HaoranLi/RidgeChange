library(RidgeChange)

reference_triples <- function(method, n, varepsilon) {
    trim <- n * varepsilon
    if (method == "SC") {
        splits <- seq.int(max(1L, floor(trim)), min(n - 1L, floor(n - trim)))
        return(cbind(start = 0L, split = splits, end = n))
    }

    if (method == "MC") {
        triples <- t(utils::combn(0L:n, 3L))
        first <- triples[, 2L] - triples[, 1L]
        second <- triples[, 3L] - triples[, 2L]
        # The fractional parts of the endpoints can add less than one
        # observation to either gap or their sum. At the final boundary,
        # the second gap and the total length cannot gain any fraction.
        interior <- triples[, 3L] < n & second + 1 > trim &
            first + second + 1 > 2 * trim
        final <- triples[, 3L] == n & second >= trim & first + second >= 2 * trim
        return(triples[first + 1 > trim & (interior | final), , drop = FALSE])
    }

    # For the integer and quarter-observation spacings used below, a finer
    # grid of starting times hits every interval between endpoint crossings.
    windows <- list()
    for (total_units in seq.int(2L, floor(1 / varepsilon))) {
        for (left_units in seq_len(total_units - 1L)) {
            start <- seq(0, n - total_units * trim, by = 1 / 16)
            windows[[length(windows) + 1L]] <- floor(cbind(
                start, start + left_units * trim, start + total_units * trim
            ))
        }
    }
    unique(do.call(rbind, windows))
}

reference_maximum <- function(X, method, Lambda, varepsilon, a) {
    p <- nrow(X)
    n <- ncol(X)
    centered <- X - rowMeans(X)
    S <- tcrossprod(centered) / n
    s <- eigen(n * S / (n - 1L), symmetric = TRUE, only.values = TRUE)$values
    gamma_n <- p / (n - 1L)
    triples <- reference_triples(method, n, varepsilon)

    scores <- vapply(Lambda, function(lambda) {
        z <- -lambda
        m <- mean(1 / (s - z))
        m_derivative <- mean(1 / (s - z)^2)
        theta <- 1 + z * m
        omega <- 1 / (1 - gamma_n - gamma_n * z * m)
        omega_derivative <- gamma_n * (m + z * m_derivative) * omega^2
        variance <- 2 * (omega + z * omega_derivative - 1) / (gamma_n * omega^2)
        inverse <- solve(S + diag(lambda, p))

        vapply(seq_len(nrow(triples)), function(i) {
            start <- triples[i, 1L]
            split <- triples[i, 2L]
            end <- triples[i, 3L]
            left <- rowMeans(X[, seq.int(start + 1L, split), drop = FALSE])
            right <- rowMeans(X[, seq.int(split + 1L, end), drop = FALSE])
            difference <- right - left
            effective_n <- (split - start) * (end - split) / (end - start)
            V <- effective_n * drop(crossprod(difference, inverse %*% difference))
            sqrt(p) * ((V / p)^a - theta^a) / (a * theta^(a - 1) * sqrt(variance))
        }, numeric(1))
    }, numeric(nrow(triples)))
    names <- c("start", "split", "end")
    list(triples = setNames(as.data.frame(triples), names), scores = scores)
}

set.seed(347)
X <- matrix(rnorm(4 * 20), nrow = 4L)
X[1:3, 8:13] <- X[1:3, 8:13] + 1.7
ridge <- c(0.13, 0.8, 4)
methods <- c("SC", "MC", "DISC")

for (varepsilon in c(0.15, 0.1875)) {
    for (method in methods) {
        fit <- RidgeCP(X, scan = method, Lambda = ridge, varepsilon = varepsilon,
                       a = 0.57, B = 0L)
        manual <- reference_maximum(X, method, ridge, varepsilon, a = 0.57)
        observed_row <- which(rowSums(sweep(as.matrix(manual$triples), 2L,
                                            fit$window, `==`)) == 3L)
        observed_column <- match(fit$lambda, ridge)
        stopifnot(
            identical(fit$method, method),
            identical(names(fit$window), c("start", "split", "end")),
            length(observed_row) == 1L,
            !is.na(observed_column),
            abs(fit$statistic - max(manual$scores)) < 1e-8,
            abs(fit$statistic - manual$scores[observed_row, observed_column]) < 1e-8,
            fit$change_point == fit$window[["split"]],
            fit$change_fraction == fit$change_point / ncol(X),
            is.na(fit$p_value), is.na(fit$critical_value), is.na(fit$reject),
            fit$null_grid_points == 0L
        )
    }
}

# At 3.75 observations of trimming, a floored gap of three observations
# can be admissible, but two adjacent gaps of three cannot be.
set.seed(1)
short_changes <- matrix(rnorm(4 * 20), nrow = 4L)
short_changes[1:3, 7:9] <- short_changes[1:3, 7:9] + 3
short_changes[1:3, 10:12] <- short_changes[1:3, 10:12] - 3
fit_mc <- function(varepsilon) {
    RidgeCP(short_changes, scan = "MC", Lambda = ridge, varepsilon = varepsilon,
            a = 0.57, B = 0L)
}
fractional_mc <- fit_mc(0.1875)
stopifnot(
    identical(unname(fractional_mc$window), c(5L, 9L, 12L)),
    fit_mc(0.15)$statistic > fractional_mc$statistic,
    fractional_mc$statistic > fit_mc(0.2)$statistic
)

default <- RidgeCP(X, B = 0L)
spectrum <- eigen(tcrossprod(X - rowMeans(X)) / ncol(X), symmetric = TRUE,
                  only.values = TRUE)$values
expected_ridge <- c(0.1, 1, 10) * signif(mean(spectrum[-1L]), 2)
stopifnot(identical(default, RidgeCP(X, scan = "SC", B = 0L)),
          default$method == "SC", default$varepsilon == 0.4, default$a == 0.6,
          isTRUE(all.equal(default$Lambda, expected_ridge)))

longer <- matrix(rnorm(3 * 150), nrow = 3L)
stopifnot(RidgeCP(longer, B = 0L)$varepsilon == 50 / ncol(longer))
univariate <- RidgeCP(X[1L, ], B = 0L)
stopifnot(is.finite(univariate$statistic), all(univariate$Lambda > 0))
untransformed <- RidgeCP(X, Lambda = default$Lambda, a = 1, B = 0L)
stopifnot(default$statistic <= untransformed$statistic + 1e-12)

for (method in methods) {
    set.seed(130)
    fit <- RidgeCP(X, scan = method, Lambda = ridge, varepsilon = 0.1875, B = 39L,
                   alpha = 0.15, null_grid_size = 64L)
    set.seed(130)
    replay <- RidgeCP(X, scan = method, Lambda = ridge, varepsilon = 0.1875, B = 39L,
                      alpha = 0.15, null_grid_size = 64L)
    stopifnot(identical(fit, replay), fit$B == 39L, fit$alpha == 0.15,
              fit$p_value > 0, fit$p_value <= 1, is.finite(fit$critical_value),
              identical(fit$reject, fit$p_value <= fit$alpha),
              identical(fit$reject, fit$statistic > fit$critical_value),
              fit$null_grid_points > 0L, fit$null_grid_points <= 64L)

    full <- RidgeCP(X[, 1:12], scan = method, Lambda = ridge, varepsilon = 0.1875,
                    B = 1L, null_grid_size = Inf)
    stopifnot(full$null_grid_points == nrow(reference_triples(method, 12L, 0.1875)),
              identical(full$critical_value, Inf), identical(full$reject, FALSE))
}

wide <- matrix(rnorm(25 * 20), nrow = 25L)
stopifnot(is.finite(RidgeCP(wide, scan = "DISC", Lambda = c(0.1, 0.1 + 1e-12),
                            varepsilon = 0.1875, B = 0L)$statistic))

expect_error <- function(expr) stopifnot(inherits(try(expr, silent = TRUE), "try-error"))
expect_error(RidgeCP(X, scan = "D", B = 0L))
expect_error(RidgeCP(X, scan = "sc", B = 0L))
expect_error(RidgeCP(X, scan = "unknown", B = 0L))
expect_error(RidgeCP(X, scan = NA_character_, B = 0L))
expect_error(RidgeCP(X, scan = c("SC", "MC"), B = 0L))
expect_error(RidgeCP(X, Lambda = numeric(0L), B = 0L))
expect_error(RidgeCP(X, Lambda = c(0, 1), B = 0L))
expect_error(RidgeCP(X, varepsilon = 0.5, B = 0L))
expect_error(RidgeCP(X, a = 0.49, B = 0L))
expect_error(RidgeCP(X, B = -1L))
expect_error(RidgeCP(replace(X, 1L, NA_real_), B = 0L))
expect_error(RidgeCP(matrix(1, nrow = 2L, ncol = 20L), B = 0L))
