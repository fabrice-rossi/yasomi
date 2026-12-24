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
`log_likelihood`, `aic`, `bic`, `beta`, `nu` (the degrees of freedom of
a robust noise, or `NULL`), `saliency` and `variances` (the saliencies
of the variables and the variances of their noise, see
[`gtm_saliency()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md),
or `NULL`), `trace`, `converged`, `error` (the quantisation error), `n`
(the number of observations), `empty` (the number of units with no
observation), `type` (the type of the data: `"numerical"`,
`"relational"` or `"kernel"`), `dimension` (the dimension of the space
of the data), `scale` (the factor dividing the dissimilarities, 1 for
vector data) and `reduction` (the reduction of principal coordinates,
see
[`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md),
or `NULL`).

## See also

Other GTM:
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md),
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
[`gtm_robust()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md),
[`gtm_saliency()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md),
[`logLik.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/logLik.gtm_fit.md),
[`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md),
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md),
[`som_girafe.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.gtm_fit.md),
[`som_plotly.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.gtm_fit.md)

## Examples

``` r
X <- scale(iris[1:4])
gtm <- fit(gtm_model(som_grid(20, 20)), X)
gtm
#> 
#> ── Generative topographic mapping ──
#> 
#> • Grid: rectangular grid of 20 x 20 units, diameter 28.28.
#> • Basis: 9 Gaussian functions and a constant, on a rectangular grid of 3 x 3
#> units, diameter 4.243, standard deviation 9.5 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, 119 iterations, converged.
#> • Variance of the Gaussians: 0.03181.
summary(gtm)
#> 
#> ── Generative topographic mapping ──
#> 
#> • Log-likelihood: -404.036, AIC 890.072, BIC 1013.51.
#> • Quantisation error: 0.0762474.
#> • 150 observations, 294 empty units.
#> • Grid: rectangular grid of 20 x 20 units, diameter 28.28.
#> • Basis: 9 Gaussian functions and a constant, on a rectangular grid of 3 x 3
#> units, diameter 4.243, standard deviation 9.5 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, 119 iterations, converged.
#> • Variance of the Gaussians: 0.03181.
```
