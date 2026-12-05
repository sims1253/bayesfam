# bayesfam (development version)

## Breaking changes

* `lomax()` now uses `link_alpha = "logm1"` by default; the old default was
  `"log1p"`. The old link let `alpha` fall below 1, where the Lomax density
  is undefined. Code that calls `lomax()` without `link_alpha` now fits
  `alpha` on a different link scale, which changes its priors and
  coefficients; pass `link_alpha = "log1p"` to get the old behaviour.

## Bug fixes

* `rlomax()` now rejects `alpha <= 1`, like `dlomax()` and `qlomax()`.
* `cauchitnormal()`, `cloglognormal()`, `logitnormal()` and
  `softplusnormal()` no longer bound `mu`. It is the location of the normal
  variable before the transform, so it can take any real value.
* `dgompertz()`, `qgompertz()` and `rgompertz()` (`mu`, `beta`),
  `dsoftplusnormal()` and `rsoftplusnormal()` (`sigma`), `dlomax()`,
  `qlomax()` and `rlomax()` (`mu`, `alpha`), and `dfrechet_median()` and
  `rfrechet_median()` (`mu`, `nu`) checked these parameters with a scalar
  test that let any vector longer than one through, even one whose every
  element broke the bound (the Frechet functions then failed inside brms,
  with a message about its `scale` or `shape`). They now reject a vector
  when any element breaks it, with their own message.
* `qbetaprime()` and `rbetaprime()` (`mu`, `phi`), `dgamma_mean()` and
  `rgamma_mean()` (`mu`, `a`), `dlognormal()` and `rlognormal()` (`sigma`),
  and `dweibull_median()` and `rweibull_median()` (`mu`, `k`) now reject a
  vector argument when any element breaks the parameter bound, instead of
  letting vectors of length greater than one through. `qlomax()` also
  rejects `p > 1`, and `dgeneralized_gamma()`, `rgeneralized_gamma()`, and
  `rsimplex()` propagate `NA` parameter entries cleanly instead of failing in
  bound or subscript checks.
* `posterior_epred` for `generalized_gamma()` now computes the asymptotic
  series directly in terms of `Q * sigma` without evaluating `sigma / Q`
  (avoiding overflow and cancellation for very small `Q`), handles large
  finite `Q` where `Q^2` overflows, and preserves infinite inputs when
  recycling before checking `Q * sigma <= -1`.
* `dgompertz()`, `qgompertz()`, `rgompertz()` and the Gompertz Stan code use
  `expm1()`, so they stay accurate when `mu * beta` is small; before,
  `qgompertz(0.5, 1, 1e-16)` gave 0 instead of the median 1.
* `runit_lindley()` and the unit Lindley Stan RNG draw from a gamma
  mixture; for `mu` below about 0.0013 every draw was `NaN`.
* `rshifted_inv_gaussian()`, `rsimplex()` and their Stan RNGs compute the
  smaller inverse Gaussian root without cancellation; for small shapes or
  large `sigma`, draws landed at or below the shift, or at 0.
* `inv_cloglog()` uses `expm1()`, so results stay nonzero down to `x` of
  about -745, not about -37.
* `lomax()` includes brms' `logm1` Stan functions only when `link` or
  `link_alpha` is `"logm1"`, and `bayesfam` now requires `brms (>= 2.22.0)`
  so multivariate models combining `lomax()` with built-in `logm1` families
  such as `student()` deduplicate the Stan include cleanly.
* `cloglog()` and `cauchit()` give their own name in their error messages;
  before, both said "logit link".
* The unit Lindley `posterior_predict` reads `mu` through `brms::get_dpar()`.

## New features

* `posterior_epred` is now implemented for `gompertz()`,
  `generalized_gamma()`, `cauchitnormal()`, `cloglognormal()` and
  `softplusnormal()`. The generalized gamma mean is `Inf` where it does not
  exist, for `Q * sigma <= -1`, and stays accurate as `Q` approaches 0. The
  Gompertz mean stays finite where `expm1(mu * beta)` overflows, as long as
  the product `mu * beta` is itself finite.
* `unit_lindley()`, `generalized_gamma()`, `simplex()`,
  `shifted_inv_gaussian()` and `shifted_lognormal_uniform()` now define a
  Stan `_rng` function.
* `dfrechet_median()` gains a `log` argument.
