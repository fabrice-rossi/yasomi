# Saliency of the variables of a generative topographic mapping

A GTM gives every variable the same role and the same noise. With
`gtm_saliency()`, each variable has a noise variance of its own and a
*saliency*: the probability that its values are related to the map. A
variable unrelated to the others, such as pure noise, gets a saliency
close to 0 and no longer shapes the map. The model is the feature
saliency of Law, Figueiredo and Jain (2004), applied to the GTM by
Maniyar and Nabney (2006) and by Vellido (2006).

## Usage

``` r
gtm_saliency(saliency = NULL, penalty = TRUE, prior = 1)
```

## Arguments

- saliency:

  `NULL` (default) to estimate the saliencies, or the saliencies to
  keep: a number between 0 and 1 for all the variables, or one number
  per variable, in their order or with their names.

- penalty:

  whether the update of the saliencies is penalised by the number of
  parameters of the relevant distributions (`TRUE`, default) or is the
  maximum likelihood one (`FALSE`). Unused with given saliencies.

- prior:

  the number of observations that the prior of each variance counts for,
  0 for no prior.

## Value

An object of class `"gtm_saliency"`, a list with components `saliency`,
`penalty` and `prior`.

## Details

Given a latent point, the variables are independent, and the density of
a variable is a mixture of two distributions: \$\$\rho\\ N(x; y,
\sigma^2) + (1 - \rho)\\ N(x; \mu, s^2)\$\$ The first one is *relevant*:
a Gaussian centred on the mapping \\y\\ of the latent point, with a
variance \\\sigma^2\\ of its own (the noise of a GTM has otherwise the
same variance for all the variables). The second one is *common* to all
the latent points: the Gaussian with the mean \\\mu\\ and the variance
\\s^2\\ of all the observations of the variable, which does not depend
on the map. The saliency \\\rho\\ is the weight of the relevant
distribution. The EM algorithm estimates the saliencies and the
variances with the mapping.

The mixture applies observation by observation: the saliency of a
variable is also the share of the observations whose value the map
explains. A variable related to the map for a part of the observations
only has an intermediate saliency, and a small variance \\\sigma^2\\:
read both.

The variables are those of the user: the columns of a term of a formula
share one saliency, and are relevant or common together. Missing values
are left out of the densities.

## Estimation

With `penalty = FALSE`, the saliencies are the maximum likelihood
estimates of Maniyar and Nabney. They do not tell a noise variable from
the others reliably: the mapping can fit a noise variable a little, and
when it does not, both distributions are the same and the likelihood
does not depend on the saliency. With `penalty = TRUE` (default), their
update is that of Law, Figueiredo and Jain, derived from the minimum
message length: for a variable whose relevant distributions hold the
total weight \\U\\ of the \\N\\ observations, \$\$\rho = \frac{\max(U -
P / 2, 0)}{\max(U - P / 2, 0) + N - U}\$\$ where \\P\\ is the number of
parameters of the relevant distributions: for each column of the
variable, the weights of the basis functions and the variance. A
saliency can then be exactly 0. Mumtaz et al. (2015) count two
parameters for each latent point, which suits a mixture of free
components, not the latent points of a GTM: with a fine grid, this count
exceeds the number of observations.

The likelihood of the published models is unbounded, and yasomi departs
from them in two ways. Their common distributions are estimated, and
settle on tied values with a variance close to zero, such as a rate at
100% for many observations: those of yasomi are fixed. Their variances
\\\sigma^2\\ are free, and a relevant distribution can shrink around a
few observations: those of yasomi have a prior, an inverse gamma
distribution that counts for `prior` observations at the variance
\\s^2\\ of the variable. With `prior = 0`, the variances are only kept
above a millionth of \\s^2\\.

## Given saliencies

`saliency` gives saliencies that the training keeps. With
`saliency = 1`, every variable is relevant and the model is a GTM with a
variance per variable: the map then follows the variables that it
explains well more than the others, and the share of the variance of a
variable that it explains is one minus the ratio of the `variances` of
the fitted map to the variances of its `common` distributions, which
`autoplot(type = "saliency")` draws. A variable of saliency 0 stays in
the data and does not shape the map.

## What a saliency says

A saliency compares two descriptions of the values of a variable, and is
high when the relevant one is better, whatever the reason:

- a variable unrelated to the others gets a saliency close to 0 when its
  distribution is close to a Gaussian. With two modes, or with many tied
  values, the relevant distributions describe it better than a single
  Gaussian without any relation to the map, and its saliency is
  intermediate;

- a map of two dimensions can always follow two variables: the
  saliencies of data made of noise only are not all 0;

- a variable that the map explains for a part of the observations only
  has an intermediate saliency, as do skewed variables: a low saliency
  is not a proof that a variable is noise.

The variances help: the map explains little of a variable whose variance
\\\sigma^2\\ is close to the variance of its common distribution. With
`saliency = 1`, this share does not depend on the shape of the
distribution of an unrelated variable, whose mapping is flat: compare
both displays. The map of the variables kept is in any case better
fitted again without the others, by a GTM without saliencies: with them,
the map is less faithful to the distances between the observations.

## The fitted map

The fitted map has the components `saliency` (one value per variable),
`variances` (the variance of the relevant distribution of each column),
`common` (the mean and the variance of the common distribution of each
column) and `saliency_history` (the saliencies at each iteration). The
variances are in the units of the scaled data, as the prototypes of the
map. Its `beta` is the inverse of the mean of the variances, weighted by
the saliencies. The prototypes of a variable of saliency 0 are the mean
of its common distribution: the map says nothing else about it.

The other outputs follow the model. The responsibilities, the
log-likelihood and the posterior means are those of the mixtures. The
best matching unit of an observation is its most probable latent point,
and its squared distance to a prototype is its deviance divided by
`beta`: twice the logarithm of the ratio of its density at a prototype
equal to it to its density at the prototype, so that a variable of
saliency 0 does not count. The distances between prototypes and the
magnification factors weight each column by its saliency over its
variance, the Fisher information of the model when the origin of each
value is known.

The saliency applies to numerical variables with Gaussian noise: it is
not available with a robust noise, dissimilarities, kernels or principal
coordinates, nor with factors, whose indicators are tied values on which
the variances shrink.

## References

Law, M. H. C., Figueiredo, M. A. T. and Jain, A. K. (2004) Simultaneous
feature selection and clustering using mixture models, *IEEE
Transactions on Pattern Analysis and Machine Intelligence*, 26(9),
1154–1166.
[doi:10.1109/TPAMI.2004.71](https://doi.org/10.1109/TPAMI.2004.71)

Maniyar, D. M. and Nabney, I. T. (2006) Data visualization with
simultaneous feature selection, *IEEE Symposium on Computational
Intelligence in Bioinformatics and Computational Biology*.
[doi:10.1109/CIBCB.2006.330985](https://doi.org/10.1109/CIBCB.2006.330985)

Vellido, A. (2006) Assessment of an unsupervised feature selection
method for generative topographic mapping, *ICANN 2006*, Lecture Notes
in Computer Science 4132, 361–370.
[doi:10.1007/11840930_37](https://doi.org/10.1007/11840930_37)

Mumtaz, S., Randrianandrasana, M. F., Bassi, G. and Nabney, I. T. (2015)
Visualisation of heterogeneous data with simultaneous feature saliency
using generalised generative topographic mapping, *Workshop New
Challenges in Neural Computation*.

## See also

[`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md)
for the adaptive and sparse weights of the variables of a
self-organising map.

Other GTM:
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md),
[`format.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/format.gtm_fit.md),
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
[`gtm_robust()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md),
[`logLik.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/logLik.gtm_fit.md),
[`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md),
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md),
[`som_girafe.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.gtm_fit.md),
[`som_plotly.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.gtm_fit.md)

## Examples

``` r
gtm_saliency()
#> Saliency of the variables: penalised estimates.
# two noise variables beside the measurements of the flowers
set.seed(42)
X <- scale(cbind(iris[1:4], noise1 = rnorm(150), noise2 = rnorm(150)))
model <- gtm_model(som_grid(14, 10), saliency = TRUE)
map <- fit(model, X)
round(map$saliency, 2)
#> Sepal.Length  Sepal.Width Petal.Length  Petal.Width       noise1       noise2 
#>         1.00         0.94         1.00         1.00         0.00         0.00 
# a variance per variable, and the share of each one that the map
# explains
model <- gtm_model(som_grid(14, 10), saliency = gtm_saliency(1))
map <- fit(model, X)
round(1 - map$variances / map$common$variance, 2)
#> Sepal.Length  Sepal.Width Petal.Length  Petal.Width       noise1       noise2 
#>         0.90         0.69         0.97         0.97         0.13         0.02 
```
