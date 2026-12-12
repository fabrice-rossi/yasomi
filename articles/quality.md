# Quality of a map

A self-organising map (SOM) is good when its prototypes represent the
data well, as the centres of a clustering would, and when its grid
reflects the organisation of the data: observations close in the data
space should be mapped to close units, and close units should have
similar prototypes. The first quality is measured by the *quantisation*
of the data, the second by the *topology preservation* of the map. The
two conflict: the radius of the neighbourhoods, which ties the
prototypes of neighbouring units together, improves the organisation of
the map at the expense of its quantisation. This vignette presents the
measures of yasomi on the `countries` data, and how they help to choose
the parameters of a map.

``` r

library(yasomi)
library(ggplot2)
```

## Development indicators of countries

The `countries` data give 19 development indicators of the World Bank
for 172 countries (demography, health, economy, education, environment;
see
[`?countries`](https://fabrice-rossi.github.io/yasomi/reference/countries.md)).
To keep things simple, we keep the 121 countries without missing values
(the SOM of yasomi can also be fitted to data with missing values, see
[`vignette("vectors", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/vectors.md)).
Four positive indicators are very skewed (a few countries have very
large values): we take their logarithms, then standardise all the
indicators, so that each one counts equally in the distances.

``` r

indicators <- names(countries)[8:26]
complete <- countries[complete.cases(countries[indicators]), ]
skewed <- c("gdp_per_capita", "co2_per_capita", "trade", "infant_mortality")
complete[skewed] <- log(complete[skewed])
X <- scale(complete[indicators])
dim(X)
#> [1] 121  19
```

## Two maps

We fit two maps with 48 units on a hexagonal grid, about 2.5 countries
per unit. Both are initialised by a principal component analysis and
trained with the batch algorithm; they differ by the final radius of the
neighbourhoods: 0 (the default) for the first one, 1 for the second one.

``` r

grid <- som_grid(8, 6, topology = "hexagonal")
sharp <- fit(som_model(grid), X)
smooth <- fit(som_model(grid, min_radius = 1), X)
rbind(sharp = glance(sharp), smooth = glance(smooth))
#>        units observations empty_units quantisation_error topographic_error
#> sharp     48          121           3           2.547765       0.132231405
#> smooth    48          121           3           3.746213       0.008264463
#>        kaski_lagus_error    energy
#> sharp           3.815316  2.967398
#> smooth          3.005976 13.292778
```

[`glance()`](https://generics.r-lib.org/reference/glance.html) gathers
the main measures of a map:

- the *quantisation error*,
  [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md),
  the mean squared distance between the observations and the prototypes
  of their units;
- the *topographic error*,
  [`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md),
  the proportion of the observations whose two closest prototypes belong
  to units that are not neighbours on the grid;
- *Kaski and Lagus’ error*,
  [`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md),
  which adds to the distance between an observation and its closest
  prototype the length of the shortest path to its second closest
  prototype along the grid, the edges of the path being weighted by the
  distances between the prototypes they join;
- the *energy* of the map,
  [`som_energy()`](https://fabrice-rossi.github.io/yasomi/reference/som_energy.md),
  Heskes’ criterion, a quantisation error in which each observation is
  represented by the neighbourhood of a unit rather than by a single
  prototype; it depends on the radius of the neighbourhoods, by default
  the final radius of the training, so that the energies of the two maps
  are not comparable.

With a final radius of 0, the last steps of the training ignore the
neighbours of the units: the batch SOM becomes a k-means, which lowers
the quantisation error but disorganises the map: the topographic error
of the first map is more than ten times that of the second one. Kaski
and Lagus’ error, which balances the two qualities, prefers the second
map.

All the measures apply to new data, with `new_data`, and use the weights
of the observations: those of the training data, or `weights` with new
data. For maps fitted to dissimilarities or kernels, the distances
between the observations and the prototypes are computed by the
relational formula or in the feature space, and the measures agree with
those of the numerical map when the dissimilarities are Euclidean
distances (see
[`vignette("dissimilarities", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/dissimilarities.md)).

## Topology preservation

### Connectivity

The topographic error is a single number.
[`connectivity()`](https://fabrice-rossi.github.io/yasomi/reference/connectivity.md)
shows where the map is folded: it connects the two units of the closest
prototypes of each observation. In a well organised map, connected units
are neighbours on the grid; a connection between units that are not
neighbours is a *topology violation*, a fold of the map in the data
space. The display of the connectivity draws the connections on the
grid, with widths that grow with the numbers of observations behind
them, and the violations in orange.

``` r

sharp_links <- connectivity(sharp)
sharp_links
#> Connectivity of a self-organising map with 48 units
#> • 59 pairs of connected units
#> • 12 topology violations (connected units that are not neighbours), 13.2% of
#> the strength of the connections
autoplot(sharp_links)
```

![The connections between the units of the map with a final radius of 0,
drawn as segments between the centres of the hexagonal cells of a grid
of 6 rows of 8 units. Most segments join neighbouring cells; about a
dozen orange segments join units that are not neighbours, some of them
across a third of the
map.](quality_files/figure-html/connectivity-sharp-1.png)

``` r

smooth_links <- connectivity(smooth)
smooth_links
#> Connectivity of a self-organising map with 48 units
#> • 66 pairs of connected units
#> • 1 topology violation (connected units that are not neighbours), 0.826% of the
#> strength of the connections
autoplot(smooth_links)
```

![The connections between the units of the map with a final radius of 1.
All the segments but one join neighbouring cells, forming a mesh that
covers most of the grid; a single short orange segment joins two units
two steps apart.](quality_files/figure-html/connectivity-smooth-1.png)

The proportion of the strength of the connections that the violations
represent is the topographic error: both count the observations whose
two closest prototypes belong to units that are not neighbours. The
connectivity also gives the violations of each unit (`units`) and the
connected pairs (`edges`), from which the connectivity matrix `conn` can
be used as a graph of the prototypes, for instance to cluster them.

### Topographic function

The topographic function of Villmann et al. (1997) summarises the
violations by their lengths. For a positive `k`, it gives the mean
number per unit of the units connected to it but more than `k` steps
away on the grid: long range folds give large values at large `k`. For a
negative `k`, it gives the mean number per unit of its neighbours on the
grid that are more than `|k|` connections away in the graph of the
connections.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
gives the data of the displays: the two topographic functions can be
drawn together.

``` r

profiles <- rbind(
  cbind(fortify(topographic_function(sharp)), map = "final radius 0"),
  cbind(fortify(topographic_function(smooth)), map = "final radius 1")
)
ggplot(profiles, aes(k, value)) +
  geom_col() +
  facet_wrap(vars(map), ncol = 1) +
  labs(y = "topographic function")
```

![Bar charts of the topographic functions of the two maps, one panel per
map, for k from -13 to 10. For positive k, the map with a final radius
of 0 has a bar of 0.5 at k = 1 and a small one at k = 2, the map with a
final radius of 1 a tiny bar at k = 1. For negative k, both maps have
large bars, decreasing with the absolute value of k, down to k = -8 and
k = -6.](quality_files/figure-html/topographic-function-1.png)

The folds of the first map connect units up to three steps apart, while
the second map has a single violation, between units two steps apart.
The negative side is large for both maps: with 121 countries for 48
units, many neighbouring units have no observation between them, and the
graph of the connections misses many edges of the grid. The negative
side of the topographic function needs much more observations than units
to be interpreted.

### Trustworthiness and continuity

A map can also be seen as a projection of the data onto its grid, each
observation being placed at its unit.
[`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md)
measures two qualities of this projection, for neighbourhoods of `k`
observations (Venna and Kaski, 2001): its *trustworthiness*, low when
observations far apart in the data space are brought together on the
map, and its *continuity*, low when close observations are torn apart.

``` r

projections <- rbind(
  cbind(fortify(trustworthiness(sharp)), map = "final radius 0"),
  cbind(fortify(trustworthiness(smooth)), map = "final radius 1")
)
ggplot(projections, aes(k, value, colour = map)) +
  geom_line() +
  facet_wrap(vars(measure)) +
  labs(x = "size of the neighbourhoods", y = NULL, colour = NULL)
```

![Trustworthiness and continuity of the two maps against the size of the
neighbourhoods, from 1 to 20, in two panels. All the values lie between
0.915 and 0.945. The map with a final radius of 0 is more trustworthy
for neighbourhoods of up to 4 observations, the map with a final radius
of 1 for those of 7 observations or more; their continuities are almost
equal.](quality_files/figure-html/trustworthiness-1.png)

The two maps project the countries in much the same way: all the values
are close to 0.93. The map with a final radius of 0, whose prototypes
follow the data more closely, is more trustworthy for the smallest
neighbourhoods; the better organised map with a final radius of 1 for
the larger ones, which its folds would otherwise mix up. Their
continuities are almost equal: neither map tears apart the
neighbourhoods of the countries much.

### Topographic product and the shape of the grid

The topographic product of Bauer and Pawelzik (1992) compares, for each
unit, the order of the other units on the grid and by the distances
between their prototypes. It needs only the prototypes. It is negative
when the grid has too few dimensions for the data, which then fold it,
positive when it has too many. It helps to choose the shape of the grid:
we compare grids of 48 units.

``` r

shapes <- list(
  "chain of 48" = som_grid(48, 1),
  "16 x 3" = som_grid(16, 3, topology = "hexagonal"),
  "8 x 6" = grid,
  "12 x 4" = som_grid(12, 4, topology = "hexagonal")
)
sapply(shapes, function(shape) {
  topographic_product(fit(som_model(shape, min_radius = 1), X))
})
#>  chain of 48       16 x 3        8 x 6       12 x 4 
#> -0.034319994 -0.005772405 -0.004499069 -0.003962538
```

The chain is much too short for the data, which fold it. The
two-dimensional grids are much closer to 0, the elongated 16 x 3 grid
being the farthest. The indicators are strongly correlated: their first
two principal components explain about two thirds of their variance,
which a two-dimensional grid can represent.

``` r

summary(prcomp(X))$importance["Cumulative Proportion", 1:4]
#>     PC1     PC2     PC3     PC4 
#> 0.58761 0.68122 0.75238 0.80090
```

## Following the training

The quantisation error of each assignment of the observations to the
units during the training is recorded in the `trace` of every map. With
`keep_history = TRUE`,
[`fit()`](https://generics.r-lib.org/reference/fit.html) keeps the
prototypes of each assignment as well, and
[`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md)
computes the other measures along the training. We train the second map
with the stepwise annealing, which repeats the epochs with the same
radius until the assignment is stable.

``` r

stepwise <- som_model(grid, min_radius = 1, algorithm = som_batch("stepwise"))
history <- fit(stepwise, X, keep_history = TRUE)
autoplot(training_quality(history))
```

![Five panels against the index of the assignment, from 1 to 60: the
radius, which decreases by steps from about 6 to 1; the quantisation
error, which jumps at the second assignment then decreases with the
radius; the topographic error, which jumps from 0.02 to about 0.26 at
the second assignment, stays around 0.1 for twenty assignments, then
decreases to about 0.01; Kaski and Lagus' error, which falls quickly
then slowly, and rises slightly at the end; and the energy, which
decreases with the radius.](quality_files/figure-html/training-1.png)

The PCA initialisation lays the prototypes on the plane of the first two
principal components: the initial map is well organised, but it
represents the data poorly. The first update, with a large radius, draws
all the prototypes towards the centre of the data: the quantisation
error and the topographic error jump, as the units of the compressed map
are hard to tell apart. The map then unfolds while the radius decreases:
the topographic error falls, slowly at first, and the quantisation error
decreases with the radius. With a final radius of 0, the last steps
would raise the topographic error again, as the first map shows. Open
points mark the assignments that did not change the partition of the
observations, after which the annealing moves to the next radius.

## Choosing the final radius

The measures quantify the trade-off between the quantisation and the
organisation of a map, controlled by the final radius of the
neighbourhoods:

``` r

radii <- seq(0, 3, by = 0.5)
tradeoff <- do.call(rbind, lapply(radii, function(radius) {
  map <- fit(som_model(grid, min_radius = radius), X)
  data.frame(
    radius = radius,
    measure = c("quantisation error", "topographic error"),
    value = c(quantisation_error(map), topographic_error(map))
  )
}))
ggplot(tradeoff, aes(radius, value)) +
  geom_line() +
  geom_point() +
  facet_wrap(vars(measure), scales = "free_y") +
  labs(x = "final radius", y = NULL)
```

![Two panels against the final radius, from 0 to 3: the quantisation
error increases steadily from about 2.5 to 5.4; the topographic error
falls from about 0.13 at radius 0 to 0.03 at radius 0.5 and about 0.01
at radius 1, then stays below
0.02.](quality_files/figure-html/radius-1.png)

A final radius between 0.5 and 1 keeps the map organised at a moderate
cost in quantisation.
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
automates such searches with any criterion, for instance Kaski and
Lagus’ error, or a combination of the quantisation and topographic
errors.

## The initialisation

The batch algorithm is deterministic: a map depends only on its
initialisation. The PCA initialisation gives the same map at each fit,
laid out along the first two principal components; the prototypes leave
the plane of these components during the training, but the arrangement
of the map stays that of its initialisation. Random initialisations
([`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md))
lead to other maps, other local optima of the training. The online
algorithm
([`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md),
see
[`vignette("online", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/online.md))
gives a different map at each fit, even from the same initialisation, as
it presents the observations in a random order.

[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
fits a map with each initialisation for each final radius, `n_init`
times with the random one; with the topographic error as its criterion,
its results give both errors of each map. We add 20 maps trained by the
online algorithm from the PCA initialisation, and compare the medians of
the errors.

``` r

set.seed(1)
starts <- som_tune(som_model(grid), X,
  min_radius = c(0, 1),
  init = list(som_init_pca(), som_init_random()),
  n_init = 20, criterion = topographic_error
)
batch <- data.frame(
  training = ifelse(starts$results$init == "principal component analysis",
    "batch, PCA", "batch, random"
  ),
  starts$results[c("min_radius", "quantisation_error")],
  topographic_error = starts$results$criterion
)
online <- data.frame(
  training = "online, PCA", min_radius = rep(c(0, 1), each = 20)
)
online_maps <- lapply(online$min_radius, function(radius) {
  fit(som_model(grid, min_radius = radius, algorithm = som_online()), X)
})
online$quantisation_error <- sapply(online_maps, quantisation_error)
online$topographic_error <- sapply(online_maps, topographic_error)
maps <- rbind(batch, online)
aggregate(cbind(quantisation_error, topographic_error) ~ training + min_radius,
  data = maps, FUN = median
)
#>        training min_radius quantisation_error topographic_error
#> 1    batch, PCA          0           2.547765       0.132231405
#> 2 batch, random          0           2.562513       0.194214876
#> 3   online, PCA          0           2.334196       0.161157025
#> 4    batch, PCA          1           3.746213       0.008264463
#> 5 batch, random          1           3.733356       0.033057851
#> 6   online, PCA          1           3.607407       0.024793388
```

``` r

ggplot(maps, aes(quantisation_error, topographic_error, colour = training)) +
  geom_point(alpha = 0.7) +
  geom_point(data = maps[maps$training == "batch, PCA", ], size = 4) +
  facet_wrap(vars(min_radius), scales = "free", labeller = label_both) +
  labs(x = "quantisation error", y = "topographic error")
```

![Two scatter plots of the topographic error against the quantisation
error of 41 maps, for final radii of 0 and 1, coloured by training. With
a final radius of 0, the map of the PCA initialisation, a large red
point, has a quantisation error of 2.55 and a topographic error of 0.13,
at the bottom of the plot; the 20 maps of random initialisations, in
green, spread from 2.4 to 2.8 and from 0.12 to 0.34; the 20 maps of the
online algorithm, in blue, lie on the left, from 2.25 to 2.45, with
topographic errors from 0.11 to 0.24. With a final radius of 1, the map
of the PCA initialisation has a quantisation error of 3.75 and a
topographic error of 0.008, near the bottom; the random initialisations
spread from 3.58 to 3.86 and up to 0.06, and the online maps lie on the
left, from 3.53 to 3.72.](quality_files/figure-html/starts-plot-1.png)

With either final radius, the quantisation error of the PCA
initialisation lies in the middle of those of the random
initialisations, and its topographic error among the lowest: a single
random initialisation gives a map better on both errors with a final
radius of 0, none with a final radius of 1. The PCA initialisation
constrains the map, but to a good one, and makes the fit reproducible.
The online algorithm explores more: from the same initialisation, all
its maps have a lower quantisation error, and their topographic errors
are higher in the median, some of them being better on both errors.
Random initialisations or the online algorithm are worth trying when the
first two principal components summarise the data poorly, for instance
with separated groups of observations or curved structures;
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
then keeps the best of several random initialisations.

## References

Bauer, H.-U. and Pawelzik, K. R. (1992) Quantifying the neighborhood
preservation of self-organizing feature maps, *IEEE Transactions on
Neural Networks*, 3(4), 570–579.

Heskes, T. (1999) Energy functions for self-organizing maps, in: E. Oja
and S. Kaski (eds.), *Kohonen Maps*, Elsevier, pp. 303–315.

Kaski, S. and Lagus, K. (1996) Comparing self-organizing maps, in:
*Proceedings of the International Conference on Artificial Neural
Networks (ICANN’96)*, vol. 1112 of Lecture Notes in Computer Science,
Springer, pp. 809–814.

Kiviluoto, K. (1996) Topology preservation in self-organizing maps, in:
*Proceedings of the International Conference on Neural Networks
(ICNN’96)*, IEEE, vol. 1, pp. 294–299.

Pölzlbauer, G. (2004) Survey and comparison of quality measures for
self-organizing maps, in: *Proceedings of the Fifth Workshop on Data
Analysis (WDA’04)*, Elfa Academic Press, pp. 67–82.

Taşdemir, K. and Merényi, E. (2009) Exploiting data topology in
visualization and clustering of self-organizing maps, *IEEE Transactions
on Neural Networks*, 20(4), 549–562.

Venna, J. and Kaski, S. (2001) Neighborhood preservation in nonlinear
projection methods: an experimental study, in: *Artificial Neural
Networks — ICANN 2001*, vol. 2130 of Lecture Notes in Computer Science,
Springer, pp. 485–491.

Villmann, T., Der, R., Herrmann, M. and Martinetz, T. M. (1997) Topology
preservation in self-organizing feature maps: exact definition and
measurement, *IEEE Transactions on Neural Networks*, 8(2), 256–266.
