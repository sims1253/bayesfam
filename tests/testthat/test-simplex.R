test_that("custom-simplex", {
  # Setup of testing space
  n <- 10000
  eps <- 1e-6
  x <- seq(from = eps, to = 1 - eps, length.out = n)
  n_small <- 10
  mu_list <- seq(from = eps, to = 1 - eps, length.out = n_small)
  sigma_list <- seq(from = eps, to = 10, length.out = n_small)
  accepted_relative_error <- 1e-6
  accepted_rng_error <- 0.05
  accepred_rng_failures <- 0.1

  # Check lengths
  expect_equal(n, length(dsimplex(x, mu = 0.5, sigma = 2)))
  expect_equal(n, length(rsimplex(n, mu = 0.5, sigma = 2)))

  # Compare density to reference implementation
  for (mu in mu_list) {
    for (sigma in sigma_list) {
      expect_eps(
        dsimplex(x, mu = mu, sigma = sigma),
        rmutil::dsimplex(x, m = mu, s = sigma^2),
        eps,
        relative = TRUE
      )
    }
  }

  # check if the RNG is close enough to the true mean in most cases
  test_rng(
    rng_fun = rsimplex,
    metric_mu = mean,
    n = n,
    mu_list = mu_list,
    aux_list = sigma_list,
    mu_eps = accepted_rng_error,
    p_acceptable_failures = accepred_rng_failures,
    relative = TRUE
  )

  # Check if the RNG can recover the quantiles
  warning("No quantile function available to test rng quantile recovery.")

  # Check density function for errors
  expect_error(dsimplex(1, 0.8)) # to few arguments
  expect_error(dsimplex(1, 0.8, 3, 4, 5)) # to many arguments
  expect_error(dsimplex(-1, mu = 0.8, sigma = 2)) # x is not allowed to be smaller 0
  # expect_error(dsimplex("r", mu = 0.8, sigma = 2)) # non-numeric arguments are disallowed
  expect_error(dsimplex(1, mu = 0, sigma = 2)) # mu is not allowed to be 0 or smaller
  expect_error(dsimplex(1, mu = 1, sigma = 2)) # mu is not allowed to be 1 or bigger
  expect_error(dsimplex(1, mu = 0.8, sigma = 0)) # p is not allowed to be 1 or smaller

  # Check rng for errors
  expect_error(rsimplex(100.82, 3, 4, 5)) # to many arguments
  expect_error(rsimplex(-1, mu = 0.8, sigma = 2)) # number of drawn samples cannot be smaller 0
  # expect_warning(expect_error(rsimplex("r", mu = 0.8, sigma = 2))) # non-numeric arguments are disallowed
  expect_error(rsimplex(100, mu = 0, sigma = 2)) # mu is not allowed to be 0 or smaller
  expect_error(rsimplex(100, mu = 1, sigma = 2)) # mu is not allowed to be 1 or bigger
  expect_error(rsimplex(100, mu = 0.8, sigma = 0)) # p is not allowed to be 0 or smaller

  # Check of brms can fit the custom family and recover the intercept and shape
  expect_brms_family(
    intercept = 0.5,
    aux_par = 2,
    ref_intercept = 0.5,
    rng_link = identity,
    parameter_link = logit,
    family = simplex,
    rng = rsimplex,
    aux_name = "sigma"
  )
})

test_that("simplex requires sigma > 0 (#27)", {
  expect_error(dsimplex(0.5, mu = 0.5, sigma = -1), "sigma > 0")
  expect_error(dsimplex(c(0.3, 0.7), mu = 0.5, sigma = c(1, -2)), "sigma > 0")
  expect_error(rsimplex(5, mu = 0.5, sigma = -1), "sigma > 0")
  expect_error(rsimplex(5, mu = 0.5, sigma = 0), "sigma > 0")

  fam <- simplex()
  expect_equal(fam$link_sigma, "log")
  expect_equal(as.numeric(fam$lb[["sigma"]]), 0)
})

test_that("simplex mu policy: strict (0, 1) in d/r, no clamping", {
  for (mu in c(0, 1, -0.1, 1.1)) {
    expect_error(dsimplex(0.5, mu = mu, sigma = 2), "mean must be in")
    expect_error(rsimplex(10, mu = mu, sigma = 2), "mean must be in")
  }
  # mu is used as-is (like the Stan lpdf), not clamped to 1 - 1e-6
  expect_eps(
    dsimplex(1 - 1e-7, mu = 1 - 1e-7, sigma = 2, log = TRUE),
    rmutil::dsimplex(1 - 1e-7, m = 1 - 1e-7, s = 4, log = TRUE),
    eps = 1e-8,
    relative = TRUE
  )
})

test_that("rsimplex keeps every draw inside (0, 1) for a large sigma", {
  # the smaller root of the inverse Gaussian draw in rIG cancelled to 0
  set.seed(1)
  y <- rsimplex(2e4, mu = 0.5, sigma = 1e4)
  expect_true(all(is.finite(y) & y > 0 & y < 1))
})

test_that("rsimplex propagates NA parameters and handles n = 0 cleanly", {
  set.seed(1)
  draws <- rsimplex(2, mu = c(0.5, NA_real_), sigma = 1)
  expect_length(draws, 2)
  expect_true(is.finite(draws[1]) && draws[1] > 0 && draws[1] < 1)
  expect_true(is.na(draws[2]))
  expect_identical(rsimplex(0), numeric(0))
})
