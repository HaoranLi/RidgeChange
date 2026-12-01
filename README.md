# RidgeChange

RidgeChange tests for changes in the mean of independent high-dimensional observations using the ridge-regularized CUSUM methods of Haoran Li and Haotian Xu. The `RidgeCP()` function runs the single-change, full multiple-change, or discretized multiple-change scan.

## Installation

Run this command from the package directory.

```sh
R CMD INSTALL .
```

GitHub users with repository access can install the package with `remotes`.

```r
remotes::install_github("HaoranLi/RidgeChange")
```

## Example

This example adds a mean shift after observation 64. Supply one observation per column. Use `t(X)` if your data have observations in rows.

```r
library(RidgeChange)

set.seed(42)
p <- 80L
n <- 128L
X <- matrix(rnorm(p * n), nrow = p, ncol = n)
X[, 65:128] <- X[, 65:128] + 0.8

fit <- RidgeCP(X)
fit[c("statistic", "p_value", "critical_value", "reject")]
fit[c("change_point", "window", "lambda")]

RidgeCP(X, scan = "MC", B = 0L)$statistic
RidgeCP(X, scan = "DISC", Lambda = c(0.1, 1, 10), varepsilon = 0.20,
        a = 0.5, B = 199L)
```

## Arguments

```r
RidgeCP(X, scan = "SC", Lambda = NULL, varepsilon = NULL, a = 0.6,
        B = 999L, alpha = 0.05, null_grid_size = 1024L)
```

| Argument | Default | Meaning |
| --- | --- | --- |
| `X` | Required | Finite numeric matrix with `p` variables in rows and `n` observations in time order in columns. A numeric vector is treated as one variable. At least three observations and nonzero sample variation are required. |
| `scan` | `"SC"` | `"SC"` scans splits of the full sequence. `"MC"` scans all admissible pairs of adjacent segments, including interior windows. `"DISC"` scans sliding pairs whose segment lengths are multiples of `varepsilon` on the fractional time scale. |
| `Lambda` | `NULL` | Nonempty numeric vector of finite positive ridge parameters. Duplicate values are removed. `NULL` uses the recommended pool described below. |
| `varepsilon` | `NULL` | Trimming fraction in `(0, 0.5)`. `NULL` uses `min(50 / n, 0.4)` to target a minimum segment length of about 50 observations, with a cap for short series. |
| `a` | `0.6` | Power applied to the dimension-normalized quadratic CUSUM before centering and scaling. Must be in `[0.5, 1]`. |
| `B` | `999L` | Number of Gaussian null simulations. Use a nonnegative integer. Set `B = 0L` for the scan statistic alone. |
| `alpha` | `0.05` | Significance level in `(0, 1)` for the critical value and rejection decision. |
| `null_grid_size` | `1024L` | Maximum number of candidate windows used for Gaussian calibration. Use a positive integer or `Inf`. Calibration supports up to 4,096 windows. |

The default ridge pool is `c(0.1 * max(p / n, 1), 1, 10) * s`. Compute `s` from the sample covariance with divisor `n` by dropping the largest eigenvalue and rounding the mean of the remaining eigenvalues to two significant digits. If the trimmed mean is zero or undefined, the rounded full spectral mean is used. The manuscript derives the Gaussian approximation for a fixed trimming fraction.

## Returned values

`RidgeCP()` returns a named list.

| Field | Meaning |
| --- | --- |
| `method` | Selected scan mode, `"SC"`, `"MC"`, or `"DISC"`. |
| `statistic` | Maximum calibrated CUSUM across the candidate windows and ridge parameters. |
| `change_point` | Column index of the last observation before the maximizing split. |
| `window` | Named boundaries `start`, `split`, and `end`, measured as counts of preceding observations. |
| `change_fraction` | `change_point / n`. |
| `lambda` | Ridge parameter that attained the maximum. |
| `Lambda` | Full ridge parameter set used. |
| `varepsilon` | Trimming fraction used. |
| `a` | Power-calibration exponent used. |
| `p_value` | Simulated p-value for the global null hypothesis of a constant mean. |
| `critical_value` | Simulated cutoff at significance level `alpha`. |
| `reject` | Logical value indicating whether `p_value <= alpha`. |
| `alpha` | Significance level used. |
| `B` | Number of Gaussian null simulations used. |
| `null_grid_points` | Number of windows used for Gaussian calibration. |

For example, `window = c(start = 20, split = 64, end = 100)` compares columns 21 through 64 with columns 65 through 100. The returned `change_point` is 64.

## Gaussian calibration

Each null simulation records the maximum of the limiting Gaussian process over the calibration windows and ridge parameters. The process uses normalized contrasts at the observed sample boundaries. The p-value is `(1 + number of simulated maxima at or above statistic) / (B + 1)`. The critical value is chosen so that a statistic strictly above it has `p_value <= alpha`. If `alpha` is smaller than `1 / (B + 1)`, `critical_value` is `Inf`. Use `set.seed()` to reproduce the simulation.

When `B = 0L`, `p_value`, `critical_value`, and `reject` are `NA`, and `null_grid_points` is zero. The observed statistic always uses the full selected scan. Gaussian calibration uses a deterministic subset if the number of candidates exceeds `null_grid_size`. Set `null_grid_size = Inf` to use every candidate when there are at most 4,096.

The full MC scan grows cubically in the number of observations. DISC can be faster for long series, particularly when the trimming fraction stays fixed. Reducing `null_grid_size` reduces the work of the Gaussian calibration.

See `?RidgeCP` for the R help page.

## Reference

Haoran Li and Haotian Xu. *Adaptable High-Dimensional Change Point Detection via Ridge Regularization*. Manuscript.
