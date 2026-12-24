# Robust noise of a generative topographic mapping

The noise of a GTM is Gaussian by default: an observation far from the
mapping pulls it as the square of its distance, and the variance of the
noise grows with the outliers. `gtm_robust()` specifies the *t-GTM* of
Vellido (2006), whose noise follows Student distributions: their heavy
tails leave room for the outliers, which weigh less in the mapping and
in the scale of the noise.

## Usage

``` r
gtm_robust(nu = NULL, range = c(1, 100))
```

## Arguments

- nu:

  the degrees of freedom of the Student distributions, a positive
  number, or `NULL` (default) to estimate them.

- range:

  when `nu` is estimated, the smallest and the largest values it can
  take.

## Value

An object of class `"gtm_robust"`, a list with components `nu` (`NULL`
when estimated) and `range`.

## Details

Each latent point is the centre of a Student distribution with `nu`
degrees of freedom and the scale matrix \\\beta^{-1} I\\, in place of a
Gaussian of variance \\\beta^{-1}\\. Such a distribution is a Gaussian
whose precision is multiplied by a hidden factor, which follows a gamma
distribution: the EM algorithm estimates this factor for each
observation and each latent point, by \$\$u = \frac{\nu + D}{\nu + \beta
d^2}\$\$ where \\d\\ is the distance between the observation and the
centre of the latent point and \\D\\ the number of variables observed.
The factors weight the observations in the updates of the mapping and of
\\\beta\\: an observation at the scale of the noise has a factor close
to 1, an outlier a factor close to 0.

The fitted map has the component `robust_weights`: the factor of each
observation, averaged over the latent points by its responsibilities.
The observations of low weight are the outliers of the model. The
component `nu` holds the degrees of freedom.

The smaller `nu`, the heavier the tails; the Gaussian GTM is the limit
of large values. By default, `nu` is estimated with the other
parameters, by maximum likelihood, between the two values of `range`: it
counts for one more parameter in
[logLik()](https://fabrice-rossi.github.io/yasomi/reference/logLik.gtm_fit.md).
A map fitted to data without outliers then has a large `nu`, and its
noise is close to the Gaussian one. With a single value common to all
the latent points, as here, the estimation needs many observations to be
accurate; a value can also be chosen by the log-likelihood of
observations left out
([`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
with `folds`).

The variance of a Student distribution is \\\beta^{-1} \nu / (\nu - 2)\\
for more than two degrees of freedom, and infinite otherwise:
\\\beta^{-1}\\ is the squared scale of the bulk of the noise, not its
variance.

With heavy tails, the likelihood of the model can be unbounded. A
mapping with \\m\\ basis functions (the constant included) can go
exactly through \\m\\ observations: when the scale of the noise shrinks
to zero around them, they gain more than the \\n - m\\ other
observations lose as soon as \\m D \ge \nu (n - m)\\, which happens with
few observations or many variables. The Gaussian GTM has no such limit.
Estimated degrees of freedom therefore stay at twice this limit or
above, whatever the smallest value of `range`, and
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)
warns when the degrees of freedom given are at the limit or under it (a
warning of class `"yasomi_warning_unbounded_likelihood"`).

The start of the map is robust as well. The principal components of the
default initialisation follow the outliers grouped on one side of the
data, and a mapping started on them stays on them, whatever its noise. A
robust GTM therefore computes its initialisation with the observations
weighted by a first fit, that of a single Student distribution with the
same scale in every direction (the noise of a map of one latent point,
with `nu` degrees of freedom, or 4 when they are estimated). Initial
prototypes given to
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)
are used as they are. This start is not in the paper. As the EM
algorithm ends at a local maximum of the likelihood, which depends on
its start, the robust map of data without outliers can differ from their
Gaussian map by more than the noise: give both the same initial
prototypes to compare them.

The robust noise applies to every type of data of a GTM. The
dissimilarities and the kernels use the distances of their relational
formulas and the dimension of their embedding (see
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)).
With `factors = "multinomial"`, the Student distributions are those of
the numerical variables, and the factors keep their multinomial
distributions.

## References

Vellido, A. (2006) Missing data imputation through GTM as a mixture of
t-distributions, *Neural Networks*, 19(10), 1624–1635.
[doi:10.1016/j.neunet.2005.11.003](https://doi.org/10.1016/j.neunet.2005.11.003)

Peel, D. and McLachlan, G. J. (2000) Robust mixture modelling using the
t distribution, *Statistics and Computing*, 10(4), 339–348.
[doi:10.1023/A:1008981510081](https://doi.org/10.1023/A%3A1008981510081)

## See also

[`som_robust()`](https://fabrice-rossi.github.io/yasomi/reference/som_robust.md)
for the robust updates of a self-organising map.

Other GTM:
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md),
[`format.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/format.gtm_fit.md),
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
[`gtm_saliency()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md),
[`logLik.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/logLik.gtm_fit.md),
[`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md),
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md),
[`som_girafe.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.gtm_fit.md),
[`som_plotly.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.gtm_fit.md)

## Examples

``` r
gtm_robust()
#> Robust noise: Student distributions, degrees of freedom estimated between 1 and
#> 100.
gtm_robust(nu = 3)
#> Robust noise: Student distributions, 3 degrees of freedom.
# three flowers moved far away
X <- scale(iris[1:4])
X[c(10, 60, 110), ] <- X[c(10, 60, 110), ] + 8
model <- gtm_model(som_grid(14, 10), robust = TRUE)
map <- fit(model, X)
map
#> 
#> ── Generative topographic mapping ──
#> 
#> • Grid: rectangular grid of 14 x 10 units, diameter 17.2.
#> • Basis: 4 Gaussian functions and a constant, on a rectangular grid of 2 x 2
#> units, diameter 2.828, standard deviation 11 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, 81 iterations, converged.
#> • Noise: Student distributions, 1.807 degrees of freedom (estimated), squared
#> scale 0.03024.
head(sort(map$robust_weights), 5)
#> [1] 0.0005222669 0.0008230701 0.0009717564 0.0407174745 0.0439354218
```
