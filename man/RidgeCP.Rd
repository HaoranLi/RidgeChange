\name{RidgeCP}
\alias{RidgeCP}
\title{Ridge-regularized scans for mean changes}
\description{
Test the hypothesis of a constant mean in an independent sequence of
multivariate observations. Each method maximizes a calibrated,
ridge-regularized CUSUM statistic over a set of candidate segment pairs
and ridge parameters.
}
\usage{
RidgeCP(X, scan = "SC", Lambda = NULL,
        varepsilon = NULL, a = 0.6, B = 999L, alpha = 0.05,
        null_grid_size = 1024L)
}
\arguments{
  \item{X}{A finite numeric matrix with \eqn{p} variables in rows and
    \eqn{n \geq 3}{n >= 3} observations in time order in columns.
    A numeric vector is treated as a one-row matrix. The observations
    must have nonzero sample variation.}
  \item{scan}{The scan to run. Use \code{"SC"} for the single-change
    scan (the default), \code{"MC"} for the full multiple-change scan,
    or \code{"DISC"} for the discretized multiple-change scan.}
  \item{Lambda}{A nonempty numeric vector of strictly positive, finite
    ridge parameters. \code{NULL} selects the recommended spectral grid.}
  \item{varepsilon}{The trimming fraction in \eqn{(0, 1/2)}.
    \code{NULL} uses \code{min(50 / n, 0.4)}.}
  \item{a}{The calibration power in \eqn{[1/2, 1]}.
    The default is \code{0.6}.}
  \item{B}{A nonnegative integer giving the number of Gaussian null draws.
    Use \code{0L} to compute
    the scan statistic alone. Use \code{set.seed()} for reproducible
    draws.}
  \item{alpha}{The test significance level in \eqn{(0, 1)}.}
  \item{null_grid_size}{A positive integer giving the maximum number of
    observed candidate windows used in the Gaussian null simulation, or
    \code{Inf} to use all candidates. The null grid can contain up to
    4,096 points. The observed scan always uses every candidate in the
    method's scan set.}
}
\details{
\code{scan = "SC"} compares the two segments on either side of each
split of the full observation sequence. \code{scan = "MC"} scans all
admissible pairs of adjacent segments, including interior windows.
\code{scan = "DISC"} scans sliding pairs whose lengths on the
fractional time scale are positive
integer multiples of \code{varepsilon}, with boundaries mapped to
sample indices.

The default ridge pool is
\code{c(0.1 * max(p / n, 1), 1, 10) * s}, where \code{s}
is the mean of the eigenvalues of the sample covariance with divisor
\eqn{n}, after dropping the largest eigenvalue and rounding the mean to
two significant digits. If the trimmed mean is zero or undefined, the
full spectral mean is used.

The trimming fraction controls the shortest segment scale in the
scan. The default targets a minimum of about 50 observations per
segment and caps the fraction at 0.4 for short sequences. The
manuscript's asymptotic null theory assumes a fixed positive trimming
fraction as \eqn{n} increases.

The scan normalizes each quadratic CUSUM by the dimension and applies
the power \code{a} before centering and scaling it. The calibration requires
positive estimated null variance at every ridge parameter. With
\code{B > 0}, the function simulates maxima of the limiting Gaussian
process using normalized contrasts at observed sample boundaries. It
selects a deterministic subset of the candidate windows when the
number of windows exceeds \code{null_grid_size}. The dense covariance
calculation requires at most 4,096 selected windows.
}
\value{
A list with the following elements.
\describe{
  \item{\code{method}}{The selected scan, \code{"SC"}, \code{"MC"}, or
    \code{"DISC"}.}
  \item{\code{statistic}}{The maximum calibrated CUSUM statistic.}
  \item{\code{change_point}}{The split attaining the maximum, expressed
    as the index of the last observation before the split.}
  \item{\code{window}}{The named vector of zero-based boundaries
    \code{start}, \code{split}, and \code{end} attaining the maximum.
    The first segment comprises columns \code{start + 1} through
    \code{split}, and the second comprises columns \code{split + 1}
    through \code{end}.}
  \item{\code{change_fraction}}{The maximizing split divided by
    \eqn{n}.}
  \item{\code{lambda}, \code{Lambda}}{The maximizing ridge parameter
    and the full ridge parameter set used.}
  \item{\code{varepsilon}, \code{a}}{The trimming fraction and
    calibration power used.}
  \item{\code{p_value}, \code{critical_value}, \code{reject}}{The
    simulated p-value with a plus-one correction, the critical value,
    and the test decision. These are \code{NA} when \code{B = 0L}.
    If \code{alpha} is below the minimum attainable p-value
    \code{1 / (B + 1)}, the critical value is \code{Inf}.}
  \item{\code{alpha}, \code{B}}{The significance level and number of
    null draws.}
  \item{\code{null_grid_points}}{The number of candidate windows used
    for null simulation, or zero when \code{B = 0L}.}
}
The maximizing split and window describe the scan maximum. The test
targets the global null across the observation sequence.
}
\references{
Li, H. and Xu, H. Adaptable High-Dimensional Change Point Detection via
Ridge Regularization. Manuscript.
}
\examples{
set.seed(42)
X <- matrix(rnorm(40 * 128), nrow = 40)
X[, 65:128] <- X[, 65:128] + 0.8
RidgeCP(X, B = 99L)
RidgeCP(X, scan = "MC", B = 0L)
RidgeCP(X, scan = "DISC", Lambda = c(0.1, 1, 10), varepsilon = 0.25,
        a = 0.5, B = 99L)
}
