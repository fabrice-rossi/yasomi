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
logLik(object, new_data = NULL, weights = NULL, ...)
```

## Arguments

- object:

  a fitted GTM, an object of class `"gtm_fit"` (see
  [`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)).

- new_data:

  optional new observations (see
  [`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)).

- weights:

  optional weights of the observations: of the training observations
  without `new_data` (replacing those of the fit), of the new
  observations otherwise.

- ...:

  for a GTM of a kernel with `new_data`, `new_data_norms` (see
  [`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)).

## Value

An object of class `"logLik"`.

## Details

The log-likelihood of an observation is that of the mixture of the
Gaussians centred on the prototypes, of equal priors and of variance
\\\beta^{-1}\\, on its observed variables. The log-likelihood of the
training observations is weighted by their weights (the number of
observations, `nobs`, being the sum of the weights) and does not include
the penalty of the prior of the mapping; that of new observations is not
weighted by default. `weights` gives other weights: without new data,
they replace those of the training observations, e.g. 1 for the
observations left out of the fit by zero weights and 0 for the others,
which gives the log-likelihood of the observations left out (see the
section "Cross-validation" of
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md));
with new data, they weight the new observations. The number of
parameters, `df`, is the number of weights of the mapping (the number of
basis functions, plus one, times the number of variables), plus one for
\\\beta\\, without accounting for the regularisation. For a GTM of
dissimilarities or of a kernel, the number of variables is the dimension
of the space of the data (see the section "Dissimilarities and kernels"
of
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)).

The log-likelihood of a GTM of dissimilarities or of a kernel is that of
the observations embedded in a Euclidean space of this dimension: it is
the log-likelihood of the vector GTM when the dissimilarities are the
Euclidean distances between vectors.

For a GTM with multinomial factors (see the section "Multinomial
factors" of
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)),
the density of an observation at a latent point is the Gaussian density
of its observed numerical variables times the probabilities of its
observed levels. A factor counts in `df` for its number of levels minus
one, as its probabilities sum to one, and \\\beta\\ only when there are
numerical variables.

With a robust noise (see
[`gtm_robust()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md)),
Student distributions replace the Gaussians, and their degrees of
freedom count for one more parameter when they are estimated.

With saliencies (see
[`gtm_saliency()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md)),
the density of an observation at a latent point is the product of the
mixtures of its observed variables. `df` counts the parameters of the
distributions that the model uses: the weights of the mapping and the
variance of each column of a variable of positive saliency, the mean and
the variance of the common distribution of each column of a variable of
saliency below 1, and each estimated saliency strictly between 0 and 1.

The log-likelihood of new data measures how well the map generalises, to
compare maps of different sizes or basis functions.

## See also

Other GTM:
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md),
[`format.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/format.gtm_fit.md),
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
[`gtm_robust()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md),
[`gtm_saliency()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md),
[`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md),
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md),
[`som_girafe.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.gtm_fit.md),
[`som_plotly.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.gtm_fit.md)

## Examples

``` r
X <- scale(iris[1:4])
train <- seq(1, 150, by = 2)
model <- gtm_model(som_grid(20, 20))
smooth <- fit(update(model, basis = som_grid(2, 2)), X[train, ])
flexible <- fit(update(model, basis = som_grid(3, 3)), X[train, ])
BIC(smooth, flexible)
#>          df      BIC
#> smooth   21 614.6315
#> flexible 41 566.5313
# on the other observations
c(logLik(smooth, X[-train, ]), logLik(flexible, X[-train, ]))
#> [1] -294.1684 -398.3547
```
