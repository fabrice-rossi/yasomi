# Log-likelihood of a GTM

[`logLik()`](https://rdrr.io/r/stats/logLik.html) gives the
log-likelihood of a fitted generative topographic mapping, on the
training observations (by default) or on new ones, as an object of class
`"logLik"`, from which [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
[`BIC()`](https://rdrr.io/r/stats/AIC.html) compute the information
criteria.

## Usage

``` r
# S3 method for class 'gtm_fit'
logLik(object, new_data = NULL, ...)
```

## Arguments

- object:

  a fitted GTM, an object of class `"gtm_fit"` (see
  [`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)).

- new_data:

  optional new observations (see
  [`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)).

- ...:

  not used.

## Value

An object of class `"logLik"`.

## Details

The log-likelihood of an observation is that of the mixture of the
Gaussians centred on the prototypes, of equal priors and of variance
\\\beta^{-1}\\, on its observed variables. The log-likelihood of the
training observations is weighted by their weights (the number of
observations, `nobs`, being the sum of the weights) and does not include
the penalty of the prior of the mapping; that of new observations is not
weighted. The number of parameters, `df`, is the number of weights of
the mapping (the number of basis functions, plus one, times the number
of variables), plus one for \\\beta\\, without accounting for the
regularisation.

The log-likelihood of new data measures how well the map generalises, to
compare maps of different sizes or basis functions.

## See also

Other GTM:
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md),
[`format.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/format.gtm_fit.md),
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
[`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md),
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)

## Examples

``` r
X <- scale(iris[1:4])
train <- seq(1, 150, by = 2)
small <- fit(gtm_model(som_grid(5, 5)), X[train, ])
large <- fit(gtm_model(som_grid(10, 10), basis = som_grid(5, 5)), X[train, ])
BIC(small, large)
#>        df      BIC
#> small  21 605.4648
#> large 105 666.8293
# on the other observations
c(logLik(small, X[-train, ]), logLik(large, X[-train, ]))
#> [1] -284.5738 -712.0648
```
