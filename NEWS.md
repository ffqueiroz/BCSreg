# BCSreg 1.2.0

## Breaking changes

* `influence()` is now an S3 method for the `stats::influence()` generic
  (`influence.BCSreg()`), so the package no longer masks `stats::influence()`.
  Calls such as `influence(fit)` work as before, but the first argument is now
  named `model` instead of `object`.
* `influence()` now returns the total local influence `C_i` on its original scale
  (it was previously standardized), and its index plot shows the cut-off
  `2 * mean(C_i)` suggested by Lesaffre and Verbeke (1998). The computation is
  also much faster for large samples.

## Bug fixes

* `influence()`: in zero-adjusted models, the rows of the perturbation matrix were not in the
  same parameter order as the covariance matrix, which produced incorrect local influence
  measures. The direction of maximum curvature is now the eigenvector associated with the
  eigenvalue of largest absolute value. `influence()` also failed when `lambda` was fixed
  (e.g., `lambda = 0`). All these cases are now handled correctly.
* `summary()`: the standard error of `lambda` was taken from the last row of the covariance
  matrix, which is wrong for zero-adjusted models. The BIC used the penalty `n` instead of `log(n)`.
* `AIC()` and `BIC()` now work correctly for `"BCSreg"` objects (`logLik()` now carries the
  number of observations).
* The quantile function of the type I logistic generator returned `NA` at `p = 0.5`, so fitted
  values (medians) of `family = "LOI"` models were `NA`.
* Numerically stable evaluation of the sinh-normal density and of quantities used in the
  type II logistic and sinh-normal fits when `lambda` is close to zero, which previously
  produced `NaN` standard errors.

# BCSreg 1.1.1

* Revised unit tests to avoid relying on warnings, ensuring robustness across R-devel and CRAN checks.

# BCSreg 1.1.0

* Initial CRAN submission.
