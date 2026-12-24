# Responsibilities and posterior means of a GTM

`responsibilities()` gives the posterior probabilities of the units of a
fitted generative topographic mapping given each observation, their
*responsibilities* for it; `posterior_means()` the means of the latent
points under these probabilities, the positions of the observations on
the map, which spread them continuously where the best matching units
put them on the units.

## Usage

``` r
responsibilities(object, new_data = NULL, ...)

posterior_means(object, new_data = NULL, ...)
```

## Arguments

- object:

  a fitted GTM, an object of class `"gtm_fit"` (see
  [`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md));
  for `responsibilities()`, also the super-clusters of a GTM, an object
  of class `"som_super_cluster"` with a cut.

- new_data:

  optional new observations, represented as for
  [predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md):
  for a GTM of vector data, a numeric matrix or data frame with the
  variables of the data (the original variables for principal
  coordinates, see
  [`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md)),
  for a GTM of dissimilarities, their dissimilarities with the
  observations used to fit the map (in rows), for a GTM of a kernel, its
  values; by default, the observations used to fit the map, which must
  have been kept (`keep_data = TRUE`) for vector data and kernels.

- ...:

  for a GTM of a kernel with `new_data`, `new_data_norms`: the squared
  norms of the new observations in the feature space of the kernel (see
  [predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)).

## Value

`responsibilities()` returns a matrix with one row per observation and
one column per unit (per super-cluster for the super-clusters of a GTM),
whose rows sum to one. `posterior_means()` returns a data frame with one
row per observation and columns `x` and `y`.

## Details

The posterior means are given in the coordinates of the displays of the
map
([autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md),
[`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md)).
Along a direction that wraps (a cylinder, a torus, a ring), they are
circular means, within the period drawn; on a sphere, the normalised
mean of the points of the sphere, drawn with the projection of the map
(the latent point of the largest responsibility when the mean is the
centre of the sphere). The responsibilities of the observations far from
the map are concentrated on a few units: their posterior means are then
close to these units.

The super-clusters of a GTM (see
[`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md))
group its units: the probability of a super-cluster given an observation
is the sum of the responsibilities of its units, which
`responsibilities()` gives for the super-clusters of a GTM. The
super-cluster of an observation is its most probable one (see
[predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_super_cluster.md)).

## References

Bishop, C. M., Svensén, M. and Williams, C. K. I. (1998) GTM: the
generative topographic mapping, *Neural Computation*, 10(1), 215–234.

## See also

Other GTM:
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md),
[`format.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/format.gtm_fit.md),
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
[`gtm_robust()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md),
[`gtm_saliency()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md),
[`logLik.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/logLik.gtm_fit.md),
[`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md),
[`som_girafe.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.gtm_fit.md),
[`som_plotly.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.gtm_fit.md)

## Examples

``` r
X <- scale(iris[1:4])
gtm <- fit(gtm_model(som_grid(20, 20, topology = "hexagonal")), X)
r <- responsibilities(gtm)
# the responsibilities of the units for the first observation
round(sort(r[1, ], decreasing = TRUE)[1:5], 3)
#>    63   103   163   182   123 
#> 0.097 0.096 0.088 0.073 0.072 
means <- posterior_means(gtm)
head(means)
#>          x         y
#> 1 2.735263 10.392544
#> 2 4.760320 10.502254
#> 3 2.961049  5.793161
#> 4 3.280786  5.211837
#> 5 2.162958  9.047944
#> 6 1.780305 12.720333
library(ggplot2)
# the posterior means, over the magnification factors
autoplot(gtm, colour = iris$Species)

# the responsibilities for the first observation
autoplot(gtm, type = "responsibilities", observation = 1)

# the probabilities of three super-clusters
clusters <- super_cluster(gtm, k = 3)
round(responsibilities(clusters)[c(1, 51, 101), ], 3)
#>      1 2 3
#> [1,] 1 0 0
#> [2,] 0 0 1
#> [3,] 0 0 1
```
