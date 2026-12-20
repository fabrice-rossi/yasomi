# Fit a generative topographic mapping to data

The [`fit()`](https://generics.r-lib.org/reference/fit.html) method for
the specifications created by
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md):
fits the generative topographic mapping to vector data by the EM
algorithm (Bishop, Svensén and Williams, 1998).

## Usage

``` r
# S3 method for class 'gtm_model'
fit(
  object,
  data,
  ...,
  weights = NULL,
  keep_data = TRUE,
  keep_history = FALSE,
  verbose = FALSE
)
```

## Arguments

- object:

  a GTM specification, created by
  [`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md).

- data:

  the data: a numeric matrix or data frame.

- ...:

  not used.

- weights:

  optional weights of the observations (see Details).

- keep_data:

  whether the data are stored in the fitted mapping, which some
  functions need (e.g.
  [`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)
  and [`augment()`](https://generics.r-lib.org/reference/augment.html)
  without new data).

- keep_history:

  whether the prototypes of each iteration are stored in the fitted
  mapping.

- verbose:

  whether to report the fit at its end, in a message of class
  `"yasomi_message_training"`.

## Value

A fitted mapping, an object of class `"gtm_fit"` (and `"gtm_numeric"`,
`"som_numeric"` and `"som_fit"`): a list with the components of a
self-organising map fitted to vector data (see
[`fit()`](https://generics.r-lib.org/reference/fit.html)), whose `trace`
has one row per E step, with columns `iteration` (0 for the initial
mapping), `log_likelihood`, `penalised_log_likelihood`, `beta`, `error`
(the quantisation error of the best matching units) and `stable`
(whether they did not change), and the components

- `mapping`: the weights \\W\\ of the mapping, one row per basis
  function (the last one for the constant) and one column per variable,
  named as the variables;

- `beta`: the inverse of the variance of the Gaussians;

- `converged`: whether the fit converged before `max_iter` iterations.

## Details

Each iteration computes the responsibilities of the units for the
observations given the current mapping (E step), then the weights of the
mapping that maximise the expected penalised log-likelihood, by a
regularised least squares fit, and the variance of the Gaussians (M
step). The responsibilities are computed by blocks of observations, so
that the units x observations matrix is never stored. The fit stops when
an iteration increases the penalised log-likelihood by less than `tol`
per observation, or after `max_iter` iterations, with a warning of class
`"yasomi_warning_not_converged"`. The EM algorithm increases the
penalised log-likelihood at each iteration, and may stop in a local
maximum.

The latent points sample the latent space (see the section "Prior
structures" of
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)):
when the prototypes of neighbouring units are more than three standard
deviations of the noise apart (the median over the pairs of neighbours,
`prototype_step` in
[glance()](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)),
the fit warns that the grid is too coarse for the mapping, with a
warning of class `"yasomi_warning_coarse_grid"`.

The optional `weights` of the observations act as replication counts, as
for the self-organising map. Missing values (`NA`) are integrated out by
the EM algorithm (Bishop, Svensén and Williams, 1998b): the
responsibilities use the observed variables only, and the M step the
expected values of the missing ones given each unit. Each observation
and each variable must have an observed value.

The best matching unit of an observation, the unit of its closest
prototype, is the mode of its responsibilities: `unit` holds them, so
that
[predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md),
the quality measures and the displays of a self-organising map apply.

## References

Bishop, C. M., Svensén, M. and Williams, C. K. I. (1998) GTM: the
generative topographic mapping, *Neural Computation*, 10(1), 215–234.

Bishop, C. M., Svensén, M. and Williams, C. K. I. (1998b) Developments
of the generative topographic mapping, *Neurocomputing*, 21(1–3),
203–224.

## See also

Other GTM:
[`format.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/format.gtm_fit.md),
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
[`logLik.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/logLik.gtm_fit.md),
[`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md),
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md),
[`som_girafe.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.gtm_fit.md),
[`som_plotly.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.gtm_fit.md)

## Examples

``` r
X <- scale(iris[1:4])
gtm <- fit(gtm_model(som_grid(20, 20, topology = "hexagonal")), X)
gtm
#> 
#> ── Generative topographic mapping ──
#> 
#> • Grid: hexagonal grid of 20 x 20 units, diameter 25.51.
#> • Basis: 9 Gaussian functions and a constant, on a hexagonal grid of 3 x 3
#> units, diameter 2.646, standard deviation 8.616 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, 118 iterations, converged.
#> • Variance of the Gaussians: 0.03602.
summary(gtm)
#> 
#> ── Generative topographic mapping ──
#> 
#> • Log-likelihood: -399.148, AIC 880.296, BIC 1003.73.
#> • Quantisation error: 0.0835596.
#> • 150 observations, 291 empty units.
#> • Grid: hexagonal grid of 20 x 20 units, diameter 25.51.
#> • Basis: 9 Gaussian functions and a constant, on a hexagonal grid of 3 x 3
#> units, diameter 2.646, standard deviation 8.616 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, 118 iterations, converged.
#> • Variance of the Gaussians: 0.03602.
logLik(gtm)
#> 'log Lik.' -399.148 (df=41)
table(predict(gtm, X)$.unit == gtm$unit)
#> 
#> TRUE 
#>  150 
ggplot2::autoplot(gtm, colour = iris$Species)
```
