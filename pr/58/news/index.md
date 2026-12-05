# Changelog

## bayesfam (development version)

### Breaking changes

- [`lomax()`](https://sims1253.github.io/bayesfam/pr/58/reference/lomax.md)
  now uses `link_alpha = "logm1"` by default; the old default was
  `"log1p"`. The old link let `alpha` fall below 1, where the Lomax
  density is undefined. Code that calls
  [`lomax()`](https://sims1253.github.io/bayesfam/pr/58/reference/lomax.md)
  without `link_alpha` now fits `alpha` on a different link scale, which
  changes its priors and coefficients; pass `link_alpha = "log1p"` to
  get the old behaviour.

### Bug fixes

- [`rlomax()`](https://sims1253.github.io/bayesfam/pr/58/reference/rlomax.md)
  now rejects `alpha <= 1`, like
  [`dlomax()`](https://sims1253.github.io/bayesfam/pr/58/reference/dlomax.md)
  and
  [`qlomax()`](https://sims1253.github.io/bayesfam/pr/58/reference/qlomax.md).
- [`cauchitnormal()`](https://sims1253.github.io/bayesfam/pr/58/reference/cauchitnormal.md),
  [`cloglognormal()`](https://sims1253.github.io/bayesfam/pr/58/reference/cloglognormal.md),
  [`logitnormal()`](https://sims1253.github.io/bayesfam/pr/58/reference/logitnormal.md)
  and
  [`softplusnormal()`](https://sims1253.github.io/bayesfam/pr/58/reference/softplusnormal.md)
  no longer bound `mu`. It is the location of the normal variable before
  the transform, so it can take any real value.
- [`dgompertz()`](https://sims1253.github.io/bayesfam/pr/58/reference/dgompertz.md),
  [`qgompertz()`](https://sims1253.github.io/bayesfam/pr/58/reference/qgompertz.md)
  and
  [`rgompertz()`](https://sims1253.github.io/bayesfam/pr/58/reference/rgompertz.md)
  (`mu`, `beta`),
  [`dsoftplusnormal()`](https://sims1253.github.io/bayesfam/pr/58/reference/dsoftplusnormal.md)
  and
  [`rsoftplusnormal()`](https://sims1253.github.io/bayesfam/pr/58/reference/rsoftplusnormal.md)
  (`sigma`),
  [`dlomax()`](https://sims1253.github.io/bayesfam/pr/58/reference/dlomax.md),
  [`qlomax()`](https://sims1253.github.io/bayesfam/pr/58/reference/qlomax.md)
  and
  [`rlomax()`](https://sims1253.github.io/bayesfam/pr/58/reference/rlomax.md)
  (`mu`, `alpha`), and
  [`dfrechet_median()`](https://sims1253.github.io/bayesfam/pr/58/reference/dfrechet_median.md)
  and
  [`rfrechet_median()`](https://sims1253.github.io/bayesfam/pr/58/reference/rfrechet_median.md)
  (`mu`, `nu`) checked these parameters with a scalar test that let any
  vector longer than one through, even one whose every element broke the
  bound (the Frechet functions then failed inside brms, with a message
  about its `scale` or `shape`). They now reject a vector when any
  element breaks it, with their own message.
- [`qbetaprime()`](https://sims1253.github.io/bayesfam/pr/58/reference/qbetaprime.md)
  and
  [`rbetaprime()`](https://sims1253.github.io/bayesfam/pr/58/reference/rbetaprime.md)
  (`mu`, `phi`),
  [`dgamma_mean()`](https://sims1253.github.io/bayesfam/pr/58/reference/dgamma_mean.md)
  and
  [`rgamma_mean()`](https://sims1253.github.io/bayesfam/pr/58/reference/rgamma_mean.md)
  (`mu`, `a`),
  [`dlognormal()`](https://sims1253.github.io/bayesfam/pr/58/reference/dlognormal.md)
  and
  [`rlognormal()`](https://sims1253.github.io/bayesfam/pr/58/reference/rlognormal.md)
  (`sigma`), and
  [`dweibull_median()`](https://sims1253.github.io/bayesfam/pr/58/reference/dweibull_median.md)
  and
  [`rweibull_median()`](https://sims1253.github.io/bayesfam/pr/58/reference/rweibull_median.md)
  (`mu`, `k`) now reject a vector argument when any element breaks the
  parameter bound, instead of letting vectors of length greater than one
  through.
  [`qlomax()`](https://sims1253.github.io/bayesfam/pr/58/reference/qlomax.md)
  also rejects `p > 1`, and
  [`dgeneralized_gamma()`](https://sims1253.github.io/bayesfam/pr/58/reference/generalized_gamma.md),
  [`rgeneralized_gamma()`](https://sims1253.github.io/bayesfam/pr/58/reference/generalized_gamma.md),
  and
  [`rsimplex()`](https://sims1253.github.io/bayesfam/pr/58/reference/rsimplex.md)
  propagate `NA` parameter entries cleanly instead of failing in bound
  or subscript checks.
- `posterior_epred` for
  [`generalized_gamma()`](https://sims1253.github.io/bayesfam/pr/58/reference/generalized_gamma.md)
  now computes the asymptotic series directly in terms of `Q * sigma`
  without evaluating `sigma / Q` (avoiding overflow and cancellation for
  very small `Q`), handles large finite `Q` where `Q^2` overflows, and
  preserves infinite inputs when recycling before checking
  `Q * sigma <= -1`.
- [`dgompertz()`](https://sims1253.github.io/bayesfam/pr/58/reference/dgompertz.md),
  [`qgompertz()`](https://sims1253.github.io/bayesfam/pr/58/reference/qgompertz.md),
  [`rgompertz()`](https://sims1253.github.io/bayesfam/pr/58/reference/rgompertz.md)
  and the Gompertz Stan code use
  [`expm1()`](https://rdrr.io/r/base/Log.html), so they stay accurate
  when `mu * beta` is small; before, `qgompertz(0.5, 1, 1e-16)` gave 0
  instead of the median 1.
- [`runit_lindley()`](https://sims1253.github.io/bayesfam/pr/58/reference/runit_lindley.md)
  and the unit Lindley Stan RNG draw from a gamma mixture; for `mu`
  below about 0.0013 every draw was `NaN`.
- [`rshifted_inv_gaussian()`](https://sims1253.github.io/bayesfam/pr/58/reference/rshifted_inv_gaussian.md),
  [`rsimplex()`](https://sims1253.github.io/bayesfam/pr/58/reference/rsimplex.md)
  and their Stan RNGs compute the smaller inverse Gaussian root without
  cancellation; for small shapes or large `sigma`, draws landed at or
  below the shift, or at 0.
- [`inv_cloglog()`](https://sims1253.github.io/bayesfam/pr/58/reference/inv_cloglog.md)
  uses [`expm1()`](https://rdrr.io/r/base/Log.html), so results stay
  nonzero down to `x` of about -745, not about -37.
- [`lomax()`](https://sims1253.github.io/bayesfam/pr/58/reference/lomax.md)
  includes brms’ `logm1` Stan functions only when `link` or `link_alpha`
  is `"logm1"`, and `bayesfam` now requires `brms (>= 2.22.0)` so
  multivariate models combining
  [`lomax()`](https://sims1253.github.io/bayesfam/pr/58/reference/lomax.md)
  with built-in `logm1` families such as
  [`student()`](https://paulbuerkner.com/brms/reference/brmsfamily.html)
  deduplicate the Stan include cleanly.
- [`cloglog()`](https://sims1253.github.io/bayesfam/pr/58/reference/cloglog.md)
  and
  [`cauchit()`](https://sims1253.github.io/bayesfam/pr/58/reference/cauchit.md)
  give their own name in their error messages; before, both said “logit
  link”.
- The unit Lindley `posterior_predict` reads `mu` through
  [`brms::get_dpar()`](https://paulbuerkner.com/brms/reference/get_dpar.html).

### New features

- `posterior_epred` is now implemented for
  [`gompertz()`](https://sims1253.github.io/bayesfam/pr/58/reference/gompertz.md),
  [`generalized_gamma()`](https://sims1253.github.io/bayesfam/pr/58/reference/generalized_gamma.md),
  [`cauchitnormal()`](https://sims1253.github.io/bayesfam/pr/58/reference/cauchitnormal.md),
  [`cloglognormal()`](https://sims1253.github.io/bayesfam/pr/58/reference/cloglognormal.md)
  and
  [`softplusnormal()`](https://sims1253.github.io/bayesfam/pr/58/reference/softplusnormal.md).
  The generalized gamma mean is `Inf` where it does not exist, for
  `Q * sigma <= -1`, and stays accurate as `Q` approaches 0. The
  Gompertz mean stays finite where `expm1(mu * beta)` overflows, as long
  as the product `mu * beta` is itself finite.
- [`unit_lindley()`](https://sims1253.github.io/bayesfam/pr/58/reference/unit_lindley.md),
  [`generalized_gamma()`](https://sims1253.github.io/bayesfam/pr/58/reference/generalized_gamma.md),
  [`simplex()`](https://sims1253.github.io/bayesfam/pr/58/reference/simplex.md),
  [`shifted_inv_gaussian()`](https://sims1253.github.io/bayesfam/pr/58/reference/shifted_inv_gaussian.md)
  and
  [`shifted_lognormal_uniform()`](https://sims1253.github.io/bayesfam/pr/58/reference/shifted_lognormal_uniform.md)
  now define a Stan `_rng` function.
- [`dfrechet_median()`](https://sims1253.github.io/bayesfam/pr/58/reference/dfrechet_median.md)
  gains a `log` argument.
