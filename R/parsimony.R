#' Probability of parsimony and the connection limit
#'
#' Computes the probability that haplotypes differing by `j` steps are
#' connected parsimoniously (no hidden multiple hits), using Equations 6-8 of
#' Templeton, Crandall and Sing (1992) with the Pitman estimator under a
#' uniform prior, and returns the largest `j` whose probability is at least
#' `prob`. This is the "95% connection limit" of TCS.
#'
#' Integration is done on the log scale around the mode of the likelihood,
#' so it stays stable for long alignments (tens of thousands of sites).
#'
#' @param seqlength Number of sites compared (alignment length).
#' @param prob Probability threshold, 0.95 by default.
#' @param b,r Parameters of Templeton et al. (1992): b is the number of
#'   alternative states per site and r the number of nucleotides per site
#'   (1 for sequence data). The defaults (b = 2, r = 1) follow the
#'   sequence-data case used by pegas and haplotypes.
#' @param max_steps Hard cap on the number of steps examined.
#' @return A list with `limit` (integer) and `probs`, a data frame of steps
#'   `j` and their cumulative parsimony probabilities.
#' @references Templeton AR, Crandall KA, Sing CF (1992) Genetics 132:619-633.
#' @export
#' @examples
#' parsimony_limit(500)$limit
parsimony_limit <- function(seqlength, prob = 0.95, b = 2, r = 1,
                            max_steps = 200L) {
  stopifnot(seqlength >= 2, prob > 0, prob < 1)
  p <- numeric(0)
  cum <- 1
  j <- 0L
  repeat {
    j <- j + 1L
    if (j > max_steps || j >= seqlength) break
    qhat <- .pitman_q(j, seqlength - j, b * r)
    cum <- cum * (1 - qhat)
    p <- c(p, cum)
    if (cum < prob) break
  }
  ok <- which(p >= prob)
  list(limit = if (length(ok)) max(ok) else 0L,
       probs = data.frame(steps = seq_along(p), probability = p))
}

# log of Equation 6 (Templeton et al. 1992), sequence-data form.
.log_L <- function(q, j, m, br) {
  (j - 1) * log(2 * q) + (2 * m + 1) * log1p(-q) + log1p(-q / br) +
    (j - 1) * log(2 - q * (br + 1) / br) + log(1 - 2 * q * (1 - q / br))
}

# Largest q for which Equation 6 is still a probability. Its last factor,
# 1 - 2q(1 - q/br), is an approximation that turns negative above the smaller
# root of (2/br)q^2 - 2q + 1 = 0 whenever br > 2. For br = 2 (the sequence-data
# case of pegas and haplotypes) that root is exactly 1 and the whole unit
# interval is available; for br = 3 (TCS 1.21) it is about 0.634, so the
# posterior of Equation 7 is taken over the region where Equation 6 is defined.
.q_upper <- function(br) {
  if (br <= 2) return(1 - 1e-9)
  min(1 - 1e-9, br * (1 - sqrt(1 - 2 / br)) / 2 - 1e-9)
}

# Pitman estimator (posterior mean of q under a uniform prior), Equation 7.
.pitman_q <- function(j, m, br) {
  f <- function(q) .log_L(q, j, m, br)
  qmax <- .q_upper(br)
  mode <- stats::optimize(f, c(1e-12, qmax), maximum = TRUE)
  lmax <- mode$objective
  # Upper bound where the scaled likelihood is negligible.
  g <- function(q) f(q) - lmax + 60
  hi <- if (g(qmax) < 0) {
    stats::uniroot(g, c(mode$maximum, qmax))$root
  } else qmax
  dens <- function(q) exp(f(q) - lmax)
  num <- stats::integrate(function(q) q * dens(q), 0, hi,
                          rel.tol = 1e-10, subdivisions = 500L)$value
  den <- stats::integrate(dens, 0, hi, rel.tol = 1e-10,
                          subdivisions = 500L)$value
  num / den
}
