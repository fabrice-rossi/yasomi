# Describe a fitted GTM

Print and summary methods for fitted generative topographic mappings.
[`print()`](https://rdrr.io/r/base/print.html) describes the map: its
prior structure, its basis functions and its fit.
[`summary()`](https://rdrr.io/r/base/summary.html) adds the
log-likelihood and the information criteria, the quantisation error and
the number of observations and of empty units.

## Usage

``` r
# S3 method for class 'gtm_fit'
format(x, ...)

# S3 method for class 'gtm_fit'
print(x, ...)

# S3 method for class 'gtm_fit'
summary(object, ...)

# S3 method for class 'summary_gtm_fit'
format(x, ...)

# S3 method for class 'summary_gtm_fit'
print(x, ...)
```

## Arguments

- x, object:

  a fitted GTM, an object of class `"gtm_fit"`, or for
  `format.summary_gtm_fit()` and `print.summary_gtm_fit()` its summary,
  an object of class `"summary_gtm_fit"`.

- ...:

  not used.

## Value

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly and
[`format()`](https://rdrr.io/r/base/format.html) a character vector.
[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `"summary_gtm_fit"`, a list with components `model`,
`log_likelihood`, `aic`, `bic`, `beta`, `iterations`, `converged`,
`error` (the quantisation error), `n` (the number of observations) and
`empty` (the number of units with no observation).

## See also

Other GTM:
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md),
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
[`logLik.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/logLik.gtm_fit.md),
[`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md),
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)

## Examples

``` r
X <- scale(iris[1:4])
gtm <- fit(gtm_model(som_grid(8, 8)), X)
#> Warning: The EM algorithm did not converge in 100 iterations
#> ℹ Increase `max_iter` or `tol` in `gtm_model()`.
gtm
#> 
#> ── Generative topographic mapping ──
#> 
#> • Grid: rectangular grid of 8 x 8 units, diameter 11.31.
#> • Basis: 4 Gaussian functions and a constant, on a rectangular grid of 2 x 2
#> units, diameter 2.828, standard deviation 7 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, 100 iterations, did not converge.
#> • Variance of the Gaussians: 0.05987.
summary(gtm)
#> 
#> ── Generative topographic mapping ──
#> 
#> • Log-likelihood: -480.228, AIC 1002.46, BIC 1065.68.
#> • Quantisation error: 0.186701.
#> • 150 observations, 19 empty units.
#> • Grid: rectangular grid of 8 x 8 units, diameter 11.31.
#> • Basis: 4 Gaussian functions and a constant, on a rectangular grid of 2 x 2
#> units, diameter 2.828, standard deviation 7 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, 100 iterations, did not converge.
#> • Variance of the Gaussians: 0.05987.
```
