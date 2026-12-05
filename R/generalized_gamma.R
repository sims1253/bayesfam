#' Generalized gamma distribution
#'
#' @source Bases on flexsurv
#' (<https://github.com/chjackson/flexsurv/tree/master>) by Christopher
#' Jackson <chris.jackson@@mrc-bsu.cam.ac.uk>. Inspired by a blog post by
#' Demetri Pananos (\url{https://dpananos.github.io/posts/2023-12-02-gen-gamma/})
#' and code by Krzysztof Sakrejda (<https://github.com/sakrejda/tooling>).
#'
#' @param x Value, x > 0.
#' @param n number of observations.
#' @param mu Vector of ``location'' parameters.
#' @param sigma Vector of ``scale'' parameters.  Note the inconsistent
#' meanings of the term ``scale'' - this parameter is analogous to the
#' (log-scale) standard deviation of the log-normal distribution, ``sdlog'' in
#' [dlnorm()], rather than the ``scale'' parameter of the gamma
#' distribution [dgamma()]. Constrained to be positive.
#' @param Q Vector of shape parameters.
#' @param log logical; if TRUE the log-pdf is returned
#' @param link Link function for mu
#' @param link_sigma Link function for sigma
#' @param link_Q Link function for Q
#'
#' @return `dgeneralized_gamma` gives the density,
#' `rgeneralized_gamma` generates random deviates,
#'
#' @references Prentice, R. L. (1974). A log gamma model and its maximum
#' likelihood estimation. Biometrika 61(3):539-544.
#'
#' Farewell, V. T. and Prentice, R. L. (1977). A study of
#' distributional shape in life testing. Technometrics 19(1):69-75.
#'
#' Lawless, J. F. (1980). Inference in the generalized gamma and log
#' gamma distributions.  Technometrics 22(3):409-419.
#'
#' Cox, C., Chu, H., Schneider, M. F. and Muñoz, A. (2007).
#' Parametric survival analysis and taxonomy of hazard functions for
#' the generalized gamma distribution.  Statistics in Medicine
#' 26:4252-4374
#'
#' Stacy, E. W. (1962). A generalization of the gamma distribution.
#' Annals of Mathematical Statistics 33:1187-92
#' @name generalized_gamma
NULL

##' @export
##' @rdname generalized_gamma
dgeneralized_gamma <- function(x, mu = 0, sigma = 1, Q, log = FALSE) {
  # check the arguments
  if (isTRUE(any(x <= 0))) {
    stop("The generalized gamma distribution is only defined for x > 0")
  }
  if (isTRUE(any(sigma <= 0))) {
    stop("The generalized gamma distribution is only defined for sigma > 0")
  }

  # w = (log(x) - mu) / sigma
  # lpdf = (k - 0.5) * log(k) - log(sigma) - lgamma(k) +
  #        (sqrt(k) * w - k * exp(1 / sqrt(k) * w)) - log(x)

  # recycle all arguments to a common length and evaluate the zero-Q and
  # nonzero-Q cases separately, so the singular nonzero-Q formula is never
  # evaluated at Q = 0
  n <- max(length(x), length(mu), length(sigma), length(Q))
  x <- rep(x, length.out = n)
  mu <- rep(mu, length.out = n)
  sigma <- rep(sigma, length.out = n)
  Q <- rep(Q, length.out = n)

  lpdf <- rep(NA_real_, n)
  zero_q <- Q == 0
  lpdf[zero_q] <- dlnorm(x[zero_q], mu[zero_q], sigma[zero_q], log = TRUE)
  nonzero_q <- !zero_q
  if (any(nonzero_q)) {
    qi <- 1 / (Q[nonzero_q]^2)
    qw <- Q[nonzero_q] * ((log(x[nonzero_q]) - mu[nonzero_q]) / sigma[nonzero_q])
    lpdf[nonzero_q] <- -log(sigma[nonzero_q] * x[nonzero_q]) +
      log(abs(Q[nonzero_q])) * (1 - 2 * qi) +
      qi * (qw - exp(qw)) -
      lgamma(qi)
  }

  # return either the log or the pdf itself, given the log-value
  if (log) {
    return(lpdf)
  } else {
    return(exp(lpdf))
  }
}

#' @export
#' @rdname generalized_gamma
rgeneralized_gamma <- function(n, mu = 0, sigma = 1, Q) {
  if (length(mu) == 1) {
    mu <- rep(mu, n)
  }
  if (length(sigma) == 1) {
    sigma <- rep(sigma, n)
  }
  if (length(Q) == 1) {
    Q <- rep(Q, n)
  }
  if (any(sigma <= 0)) {
    stop(
      "The generalized gamma distribution is only defined for positive values
         of sigma!"
    )
  }

  q0 <- Q == 0
  out <- vector(mode = "numeric", length = n)
  out[which(q0)] <- rlnorm(sum(q0), mu[which(q0)], sigma[which(q0)])

  out[which(!q0)] <- exp(
    mu[which(!q0)] +
      sigma[which(!q0)] *
        (log(
          Q[which(!q0)]^2 *
            rgamma(
              sum(!q0),
              1 / Q[which(!q0)]^2,
              1
            )
        ) /
          Q[which(!q0)])
  )

  # This sometimes results in zeroes, which we don't want, so we truncate at
  # machine precision

  out[which(out == 0)] <- .Machine$double.xmin * 1e8
  return(out)
}

#' Log-Likelihood of the generalized gamma distribution
#'
#' @param i brms indices
#' @param prep brms data
#'
#' @return Log-Likelihood of generalized gamma given data in prep
log_lik_generalized_gamma <- function(i, prep) {
  mu <- brms::get_dpar(prep, "mu", i = i)
  sigma <- brms::get_dpar(prep, "sigma", i = i)
  Q <- brms::get_dpar(prep, "Q", i = i)
  y <- prep$data$Y[i]
  return(dgeneralized_gamma(x = y, mu = mu, sigma = sigma, Q = Q, log = TRUE))
}

#' posterior_predict for the generalized gamma distribution
#'
#' @param i brms indices
#' @param prep brms data
#' @param ... Catchall argument
#'
#' @return Draws from the Posterior Predictive Distribution
posterior_predict_generalized_gamma <- function(i, prep, ...) {
  mu <- brms::get_dpar(prep, "mu", i = i)
  sigma <- brms::get_dpar(prep, "sigma", i = i)
  Q <- brms::get_dpar(prep, "Q", i = i)
  return(rgeneralized_gamma(n = prep$ndraws, mu = mu, sigma = sigma, Q = Q))
}

#' Mean of the generalized gamma distribution (Prentice parametrization)
#'
#' For Q != 0, Y = exp(mu) * (Q^2 * G)^(sigma / Q) with G ~ Gamma(1 / Q^2, 1),
#' so E[Y] = exp(mu) * (Q^2)^(sigma / Q) * gamma(1 / Q^2 + sigma / Q) /
#' gamma(1 / Q^2). For Q = 0 (lognormal) it is exp(mu + sigma^2 / 2).
#' The mean is infinite for Q * sigma <= -1, and `Inf` is returned there.
#'
#' For k = 1 / Q^2 >= 10, lgamma(k + a) - lgamma(k) - a * log(k) with
#' a = sigma / Q cancels, so it is evaluated through Stirling's series as
#' sigma^2 g(t) + (a - 1/2) log1p(t) + B(k + a) - B(k), with t = sigma * Q,
#' g(t) = (log1p(t) - t) / t^2 and B the series' correction terms. The
#' truncation error of B is below 2e-14 for arguments >= 10.
#'
#' @param mu Location parameter
#' @param sigma Scale parameter, sigma > 0
#' @param Q Shape parameter
#'
#' @return Mean, with the dimensions of the recycled arguments.
#' @noRd
generalized_gamma_mean <- function(mu, sigma, Q) {
  zero <- 0 * mu + 0 * sigma + 0 * Q
  mu <- mu + zero
  sigma <- sigma + zero
  Q <- Q + zero
  t <- sigma * Q
  k <- 1 / Q^2
  a <- sigma / Q
  # log(E[Y]) - mu; the lognormal limit at Q = 0
  d <- sigma^2 / 2
  direct <- is.finite(k) & is.finite(a) & Q != 0 & t > -1 & (k < 10 | k + a < 10)
  d[direct] <- lgamma(k[direct] + a[direct]) - lgamma(k[direct]) -
    a[direct] * log(k[direct])
  series <- is.finite(a) & Q != 0 & t > -1 & !direct
  ts <- t[series]
  g <- (log1p(ts) - ts) / ts^2
  small <- abs(ts) < 0.2
  # g(t) = sum_j (-1)^(j + 1) t^j / (j + 2)
  g[small] <- 0
  for (j in 24:0) {
    g[small] <- g[small] * ts[small] + (-1)^(j + 1) / (j + 2)
  }
  stirling <- function(z) {
    z2 <- 1 / z^2
    (1 / 12 - z2 * (1 / 360 - z2 * (1 / 1260 - z2 * (1 / 1680 - z2 / 1188)))) / z
  }
  d[series] <- sigma[series]^2 * g + (a[series] - 0.5) * log1p(ts) +
    stirling(k[series] + a[series]) - stirling(k[series])
  out <- exp(mu + d)
  out[Q != 0 & t <= -1] <- Inf
  return(out)
}

#' posterior_epred for the generalized gamma distribution
#'
#' The mean does not exist for Q <= -1 / sigma, those draws are `Inf`.
#'
#' @param prep brms data
#'
#' @return Expected Values of the Posterior Predictive Distribution
posterior_epred_generalized_gamma <- function(prep) {
  mu <- brms::get_dpar(prep, "mu")
  sigma <- brms::get_dpar(prep, "sigma")
  Q <- brms::get_dpar(prep, "Q")
  return(generalized_gamma_mean(mu, sigma, Q))
}


#' @export
#' @rdname generalized_gamma
generalized_gamma <- function(
  link = "log",
  link_sigma = "log",
  link_Q = "log"
) {
  family <- brms::custom_family(
    "generalized_gamma",
    dpars = c("mu", "sigma", "Q"),
    links = c(link, link_sigma, link_Q),
    lb = c(-NA, 0, -NA),
    ub = c(NA, NA, NA),
    type = "real",
    log_lik = log_lik_generalized_gamma,
    posterior_predict = posterior_predict_generalized_gamma,
    posterior_epred = posterior_epred_generalized_gamma
  )
  family$stanvars <- brms::stanvar(
    scode = "
    real generalized_gamma_lpdf(real y, real mu, real sigma, real Q) {
      if (Q!=0) {
        real qi = 1/(Q * Q);
        real qw = Q * ((log(y) - mu) / sigma);
        return -log(sigma*y) +
          log(abs(Q)) * (1 - 2 * qi) +
          qi * (qw - exp(qw)) - lgamma(qi);
      } else {
        return lognormal_lpdf(y| mu, sigma);
      }
  }

    real generalized_gamma_rng(real mu, real sigma, real Q) {
      real y;
      if (Q != 0) {
        y = exp(mu + sigma * log(Q * Q * gamma_rng(1 / (Q * Q), 1)) / Q);
      } else {
        y = lognormal_rng(mu, sigma);
      }
      // as rgeneralized_gamma, replace draws that underflow to zero
      if (y == 0) {
        y = 2.2250738585072014e-300;
      }
      return y;
  }",
    block = "functions"
  )
  return(family)
}
