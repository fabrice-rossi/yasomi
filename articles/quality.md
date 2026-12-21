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
library(patchwork)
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
#>        kaski_lagus_error   energy
#> sharp           3.815316 2.852383
#> smooth          3.005976 5.762164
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

The topographic error, Kaski and Lagus’ error and the measures of the
topology preservation below count as the neighbours of a unit the six
units around it on a hexagonal grid and its four direct neighbours on a
rectangular one, whatever the distance of the grid (see
[`vignette("grids", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/grids.md)).
With `diagonals = TRUE`, the diagonal units of a rectangular grid are
neighbours too, eight per unit: the topographic error is then lower, as
more pairs of units are neighbours, and the paths of Kaski and Lagus’
error are shorter. Maps are compared with the same `diagonals`.

## Quantisation and organisation: the terms of the distortion

The energy mixes the two qualities of a map, and so does its
*distortion*, in which each observation is represented by the
neighbourhood of its best matching unit, rather than by the
neighbourhood that represents it best (Heskes’ rule): the distortion is
never smaller than the energy. Vesanto, Sulkava and Hollmén (2003) split
the distortion exactly into three terms, which
[`distortion_decomposition()`](https://fabrice-rossi.github.io/yasomi/reference/distortion_decomposition.md)
computes unit by unit, on the observations of each unit:

- the *local data variance* is the spread of the observations around
  their mean: the quantisation of the data, whatever the organisation of
  the map;
- the *neighbourhood variance* is the spread of the prototypes of the
  neighbourhood of the unit, weighted by their influences: the cost of
  the organisation of the map, which grows when neighbouring units have
  distant prototypes;
- the *neighbourhood bias* is the distance between the mean of the
  observations and the weighted mean of the prototypes of the
  neighbourhood.

The terms depend on the radius, on the neighbourhood kernel and on its
normalisation, which
[`glance()`](https://generics.r-lib.org/reference/glance.html) reports:
the decompositions of two maps are comparable when these are the same.
With normalised influences, the default, all the units count the same,
and the local variance is the sum of squares within the units, a
quantisation error measured from the means of the units rather than from
their prototypes; with unnormalised ones (`normalised = FALSE` in
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)),
the units of the border of the grid, which have fewer neighbours, count
less.

``` r

decompositions <- lapply(list(sharp = sharp, smooth = smooth),
  distortion_decomposition,
  radius = 1
)
do.call(rbind, lapply(decompositions, glance))
#>        radius neighbourhood normalised distortion local_variance
#> sharp       1      gaussian       TRUE   7.169070       2.536725
#> smooth      1      gaussian       TRUE   5.834064       2.817806
#>        neighbourhood_variance neighbourhood_bias
#> sharp                3.281281           1.351065
#> smooth               1.295504           1.720754
```

At radius 1, the first map has the lower local variance, as its
prototypes follow the data more closely, but its neighbourhood variance
is more than twice that of the second map: its neighbouring units have
more distant prototypes.
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
draws the three terms of a map on its grid, here those of the two maps
on a common scale.

``` r

contributions <- unlist(lapply(decompositions, function(decomposition) {
  fortify(decomposition)$value
}))
wrap_plots(lapply(names(decompositions), function(name) {
  autoplot(decompositions[[name]]) + ggtitle(name)
}), ncol = 1, guides = "collect") &
  scale_fill_viridis_c("contribution", limits = range(contributions))
```

![The three terms of the distortion of the two maps at radius 1, the map
with a final radius of 0 (sharp, top row) and the map with a final
radius of 1 (smooth, bottom row), from left to right the local variance,
the neighbourhood variance and the neighbourhood bias, each on the
hexagonal grid of 6 rows of 8 units, coloured by the contribution of
each unit on a common scale from 0 (dark purple) to 0.43 (yellow). The
local variances of both maps are dark but for a few cells of the border:
the bottom right one, yellow on the first map and light green on the
second, and the top left one, teal on both. The neighbourhood variance
of the first map is blue, with teal cells in its bottom row and on its
right; that of the second map is dark purple everywhere. The
neighbourhood biases of both maps are dark purple, with a few blue
cells.](quality_files/figure-html/distortion-map-1.png)

The first map pays for its organisation all over the grid, most along
its bottom edge; the second one pays much less everywhere. Both quantise
the countries of the corners of the grid least well, as their local
variances show.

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
two closest prototypes belong to units that are not neighbours, with the
same `diagonals`. The connectivity also gives the violations of each
unit (`units`) and the connected pairs (`edges`), from which the
connectivity matrix `conn` can be used as a graph of the prototypes, for
instance to cluster them.

The u-matrix (see
[`vignette("yasomi", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md))
shows the boundaries between groups of units in another way: the mean
distance between the prototype of each unit and those of its neighbours,
whatever the observations between them.

``` r

autoplot(smooth, type = "u_matrix")
```

![The u-matrix of the map with a final radius of 1: the hexagonal cells
are coloured from dark purple, for a mean distance of about 1 to the
neighbouring prototypes, to yellow, for 2.4. The cells are darkest in
the bottom left part and the centre of the grid, teal on its right edge
and in its top left corner, and light green to yellow in its bottom
right corner.](quality_files/figure-html/u-matrix-smooth-1.png)

The two views agree on the whole: the neighbouring units that are not
connected have, on average, more distant prototypes than the connected
ones, and the largest values of the u-matrix, in the bottom right
corner, are those of units whose prototypes are far apart, in a sparse
region of the data. The connectivity shows in addition where the
observations lie: an empty unit of that corner has no connection at all,
while its prototype, interpolated between those of its neighbours, has
large distances to them; and a few neighbouring units with close
prototypes are not connected, as no observation lies between them, which
the u-matrix cannot show.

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

### Neighbourhoods of all sizes: the co-ranking

[`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md)
compares the neighbourhoods of all sizes \\K\\ (Lee and Verleysen,
2009): the ranks of the other points by their distances to each point,
in the data space and on the map, are counted in a *co-ranking matrix*.
Its curves measure the overlap of the \\K\\ nearest neighbours in the
data space and on the map, \\R\_{NX}(K)\\, from 0 for a random
projection to 1 when they are the same, and whether the map brings
together points far apart in the data, as a fold does (\\B\_{NX}(K)\\
positive, an *intrusive* map), or tears apart close points
(\\B\_{NX}(K)\\ negative, an *extrusive* one). The observations of a
unit are at the same place on the map: these ties are broken at random,
and the curves are their expected values.

With `level = "prototypes"`, the points are the prototypes, placed at
their units, instead of the observations: the curves then measure the
organisation of the prototypes alone, whatever the quantisation of the
data
([`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md)
has the same option).
[`glance()`](https://generics.r-lib.org/reference/glance.html)
summarises the curves by the area under \\R\_{NX}(K)\\ against \\\log
K\\, which favours the small neighbourhoods, the size \\K\_{max}\\ where
the map does best compared with a random projection, and the mean of
\\B\_{NX}(K)\\.

``` r

maps <- list("final radius 0" = sharp, "final radius 1" = smooth)
cases <- expand.grid(
  level = c("observations", "prototypes"), map = names(maps),
  stringsAsFactors = FALSE
)
ranks <- Map(function(map, level) {
  co_ranking(maps[[map]], level = level, keep_matrix = TRUE)
}, cases$map, cases$level, USE.NAMES = FALSE)
cbind(map = cases$map, do.call(rbind, lapply(ranks, glance)))
#>              map        level size       auc k_max    mean_b_nx
#> 1 final radius 0 observations  121 0.4262419    15  0.030505033
#> 2 final radius 0   prototypes   48 0.4680016     6  0.031001547
#> 3 final radius 1 observations  121 0.4191598    16  0.025692752
#> 4 final radius 1   prototypes   48 0.5602888     6 -0.001686102
```

``` r

curves <- do.call(rbind, Map(function(rank, map) {
  cbind(fortify(rank), map = map, level = rank$level)
}, ranks, cases$map))
ggplot(curves, aes(k, value, colour = map)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_line() +
  scale_x_log10() +
  facet_grid(rows = vars(measure), cols = vars(level), scales = "free") +
  labs(x = "size of the neighbourhoods", y = NULL, colour = NULL)
```

![R_NX and B_NX of the two maps against the size of the neighbourhoods,
on a logarithmic scale, in four panels: R_NX in the top row, B_NX in the
bottom one, for the 121 observations on the left and the 48 prototypes
on the right. For the observations, the curves of the two maps almost
coincide: R_NX rises from 0.18 to about 0.67 for 70 neighbours, then
falls; B_NX dips to -0.02 for 3 to 7 neighbours, then is mostly
positive, up to 0.055 for 96 neighbours. For the prototypes, R_NX of the
map with a final radius of 1 is above that of the map with a final
radius of 0 at all sizes, reaching 0.79 for 6 neighbours against 0.6;
B_NX of the map with a final radius of 0 stays positive, between 0.015
and 0.057, while that of the other map falls below 0 beyond 15
neighbours.](quality_files/figure-html/co-ranking-curves-1.png)

For the observations, the two maps have almost the same curves and
areas, 0.43 and 0.42: the smallest neighbourhoods, in which the
neighbours of a country mostly share its unit, measure the quantisation,
slightly better for the map with a final radius of 0. For the
prototypes, the map with a final radius of 1 is much better organised:
its \\R\_{NX}(K)\\ is higher at all sizes, and its area is 0.56 against
0.47. Its prototypes are about as intrusive as extrusive (a mean
\\B\_{NX}(K)\\ close to 0), while those of the map with a final radius
of 0 are intrusive: its folds bring together prototypes far apart in the
data space. The co-ranking matrices of the prototypes show it: the pairs
of the second map gather along the diagonal, while many pairs of the
first map lie far below it, prototypes far apart in the data space being
neighbours on the map. The co-ranking of the prototypes thus measures
the organisation of a map apart from its quantisation, which the
topographic error and Kaski and Lagus’ error mix.

``` r

prototypes <- which(cases$level == "prototypes")
pairs <- unlist(lapply(ranks[prototypes], function(ranking) {
  fortify(ranking, type = "matrix")$pairs
}))
wrap_plots(lapply(prototypes, function(i) {
  autoplot(ranks[[i]], type = "matrix") + ggtitle(cases$map[i])
}), guides = "collect") &
  scale_fill_viridis_c("pairs", transform = "log1p", limits = range(pairs))
```

![The expected co-ranking matrices of the prototypes of the two maps,
side by side, as heat maps of the numbers of pairs of prototypes, from
dark purple (none) to yellow (15), with the rank on the map from left to
right and the rank in the data space downwards, from 1 to 47. The pairs
of the map with a final radius of 1 gather in a band along the diagonal;
those of the map with a final radius of 0 spread more widely, many of
them far below the diagonal on the left: prototypes ranked beyond 20 in
the data space but among the 10 nearest on the
map.](quality_files/figure-html/co-ranking-matrix-1.png)

Any other projection of the countries is measured the same way, from its
coordinates and the data:
[`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md)
and
[`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md)
take a matrix of coordinates, one row per observation, and the data
(`co_ranking(coordinates, X)`). The first two principal components of
the indicators carry 68% of their variance; we compare them with the map
with a final radius of 1.

``` r

components <- prcomp(X)$x[, 1:2]
rbind(
  map = glance(co_ranking(smooth)),
  pca = glance(co_ranking(components, X))
)
#>            level size       auc k_max  mean_b_nx
#> map observations  121 0.4191598    16 0.02569275
#> pca observations  121 0.4715936    23 0.14350414
rbind(
  map = trustworthiness(smooth, k = c(5, 10, 20)),
  pca = trustworthiness(components, X, k = c(5, 10, 20))
)
#>        k trustworthiness continuity
#> map.1  5       0.9171298  0.9296775
#> map.2 10       0.9257054  0.9306919
#> map.3 20       0.9240081  0.9298100
#> pca.1  5       0.9087691  0.9502962
#> pca.2 10       0.9217265  0.9571580
#> pca.3 20       0.9370942  0.9626273
```

On these data, dominated by their first principal component, the plane
of the first two preserves the neighbourhoods better than the map, by
the area under \\R\_{NX}(K)\\ (0.47 against 0.42) and by the continuity
at all sizes. The map is a little more trustworthy for the smaller
neighbourhoods (0.917 against 0.909 for 5 neighbours): the plane crushes
the other components, and brings together countries far apart along
them, as its mean \\B\_{NX}(K)\\ of 0.14 shows, an intrusive projection.
The map is a projection on a grid of 48 units, about 2.5 countries per
unit, which also summarises the countries by its prototypes.

The countries coloured by their third principal component show what the
plane crushes. On the map, `values` draws them around the centres of
their units, over its u-matrix in grey, and the same colour scale is
given to both plots (`&`):

``` r

third <- prcomp(X)$x[, 3]
in_plane <- data.frame(x = components[, 1], y = components[, 2], third = third)
plane <- ggplot(in_plane, aes(x, y, colour = third)) +
  geom_point(size = 2) +
  labs(x = "first principal component", y = "second principal component") +
  ggtitle("principal components")
on_map <- autoplot(smooth, type = "u_matrix", values = third) +
  guides(fill = "none") +
  ggtitle("map")
plane + on_map + plot_layout(guides = "collect") &
  scale_colour_gradient2("third\nprincipal\ncomponent")
```

![Two plots of the 121 countries coloured by their third principal
component, from dark red (about -4) through white (0) to dark blue
(about 3): on the left a scatter plot in the plane of the first two
principal components, on the right the map, each country a point around
the centre of its unit over the u-matrix in grey. On the plane, red,
white and blue countries lie side by side everywhere. On the map, the
blue countries gather along the left edge and in the bottom right
corner, the red ones at the top right and at the bottom, in the
middle.](quality_files/figure-html/co-ranking-pca-plot-1.png)

The plane mixes the countries whatever their third component: two
neighbours on the plane can be far apart along it. The map, whose
prototypes leave the plane during the training, gathers them by their
third component too, at the price of the larger distortions of a grid.

The co-ranking and the trustworthiness apply to new data too: with
`new_data`, each new observation, placed at its best matching unit,
ranks the training observations in the data space and on the map. We fit
the map with a final radius of 1 to two thirds of the countries, and
compare the co-ranking of its training countries with that of the other
ones, and their quantisation errors:

``` r

set.seed(1)
train <- sort(sample(nrow(X), 81))
held <- fit(som_model(grid, min_radius = 1), X[train, ])
rbind(
  training = glance(co_ranking(held)),
  new = glance(co_ranking(held, new_data = X[-train, ]))
)
#>                     level size       auc k_max   mean_b_nx
#> training     observations   81 0.4548600    11  0.00693581
#> new      new observations   40 0.4403096    13 -0.02440676
c(
  training = quantisation_error(held),
  new = quantisation_error(held, new_data = X[-train, ])
)
#> training      new 
#> 3.310761 5.208449
```

``` r

curves <- rbind(
  cbind(fortify(co_ranking(held)), data = "training"),
  cbind(fortify(co_ranking(held, new_data = X[-train, ])), data = "new")
)
ggplot(curves[curves$measure == "R_NX", ], aes(k, value, colour = data)) +
  geom_line() +
  scale_x_log10() +
  labs(x = "size of the neighbourhoods", y = "R_NX", colour = NULL)
```

![R_NX against the size of the neighbourhoods, on a logarithmic scale,
for the 81 training countries and the 40 new ones. The two curves rise
from about 0.2 to a maximum around 40 neighbours, about 0.7 for the
training countries and 0.64 for the new ones, then fall; the curve of
the new countries is slightly above the other for 2 to 5 neighbours, and
below it beyond 6.](quality_files/figure-html/co-ranking-new-plot-1.png)

The quantisation error of the new countries is much larger than that of
the training ones (5.2 against 3.3): the prototypes fit their training
data. Their co-ranking is almost as good (an area of 0.44 against 0.45):
the map places new data among its training data nearly as well as it
arranges them, its organisation generalising much better than its
quantisation.

### Topographic product and the shape of the grid

The topographic product of Bauer and Pawelzik (1992) compares, for each
unit, the order of the other units on the grid and by the distances
between their prototypes. It needs only the prototypes. It is negative
when the grid has too few dimensions for the data, which then fold it,
positive when it has too many. It helps to choose the shape of the grid:
we compare grids of 48 units, and the grid of about 48 units that
[`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md)
suggests. As the SOM Toolbox for Matlab (Vesanto et al., 2000), it gives
the grid the proportions of the data, the ratio of their standard
deviations along their first two principal axes, here 2.5: 10 x 5
hexagonal units.

``` r

shapes <- list(
  "chain of 48" = som_grid(48, 1),
  "16 x 3" = som_grid(16, 3, topology = "hexagonal"),
  "8 x 6" = grid,
  "12 x 4" = som_grid(12, 4, topology = "hexagonal"),
  "suggested" = suggest_grid(X, units = 48, topology = "hexagonal")
)
shapes$suggested
#> Prior structure for a self-organising map: hexagonal grid of 10 x 5 units,
#> diameter 9.644.
shape_maps <- lapply(shapes, function(shape) {
  fit(som_model(shape, min_radius = 1), X)
})
sapply(shape_maps, topographic_product)
#>  chain of 48       16 x 3        8 x 6       12 x 4    suggested 
#> -0.034319994 -0.005772405 -0.004499069 -0.003962538 -0.003240696
```

Their projections on the first two principal components
(`autoplot(map, type = "projection")`, put together by patchwork) show
how the data fold the chain:

``` r

wrap_plots(lapply(names(shape_maps), function(name) {
  autoplot(shape_maps[[name]], type = "projection") + ggtitle(name)
}), ncol = 3) &
  labs(x = NULL, y = NULL)
```

![Five panels, one per grid, each showing the countries as grey points
in the plane of their first two principal components (horizontal and
vertical axes), with the prototypes as black points joined to those of
their neighbouring units by black segments. The chain of 48 units winds
through the cloud of the countries, back and forth, from the left to the
right. The four two-dimensional grids, 16 x 3, 8 x 6, 12 x 4 and the
suggested one, cover the cloud as nets stretched from the left to the
right, their segments crossing where they leave the
plane.](quality_files/figure-html/topographic-product-plot-1.png)

The chain is much too short for the data, which fold it: it winds
through the cloud to cover it. The two-dimensional grids are much closer
to 0, the elongated 16 x 3 grid being the farthest and the suggested
grid the closest, although the differences between them are small. The
indicators are strongly correlated: their first two principal components
explain about two thirds of their variance, which a two-dimensional grid
can represent.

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
then slowly, and rises slightly at the end; and the energy, which falls
from 18 to 13 at the second assignment, then decreases with the
radius.](quality_files/figure-html/training-1.png)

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

On request,
[`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md)
follows the distortion and its three terms too:

``` r

autoplot(training_quality(history, c(
  "distortion", "local_variance", "neighbourhood_variance",
  "neighbourhood_bias"
)))
```

![Five panels against the index of the assignment, from 1 to 60: the
radius, which decreases by steps from about 6 to 1; the distortion,
which falls from 21 to 14 at the second assignment, then decreases with
the radius to about 6; the local variance, which rises from 4.0 to 4.5
at the second assignment, then decreases by steps to 2.7; the
neighbourhood variance, which falls from 12 to 1.6 at the second
assignment, stays near 2.2 for forty assignments, then decreases to 1.3;
and the neighbourhood bias, which rises from 4.8 to 7.7 at the second
assignment, then decreases to
1.9.](quality_files/figure-html/training-distortion-1.png)

The terms explain the first update: it divides the neighbourhood
variance by almost eight, as it draws together the prototypes that the
initialisation spread on the plane of the first two principal
components, while the local variance and the bias increase: the
compressed map pays much less for its organisation, and quantises the
data worse. While the map unfolds, its neighbourhood variance hardly
changes and its local variance decreases with the radius; the
neighbourhood variance only decreases with the last radii.

## Choosing the radii

### The final radius

The measures quantify the trade-off between the quantisation and the
organisation of a map, controlled by the final radius of the
neighbourhoods.
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
fits a map for each final radius and, besides its criterion (the
quantisation error by default), records the measures given in
`measures`: here the organisation of the prototypes, the area under the
\\R\_{NX}(K)\\ curve of their co-ranking (see above), and the
topographic error.

``` r

final <- som_tune(som_model(grid), X,
  min_radius = seq(0, 3, by = 0.25),
  measures = c("organisation", "topographic_error")
)
autoplot(final)
```

![Three panels against the final radius, from 0 to 3. The quantisation
error increases steadily from 2.5 to 5.4. The organisation of the
prototypes increases quickly from 0.47 at radius 0 to 0.55 at radius 0.5
and 0.56 at radius 1, peaks at 0.563 at radius 1.5, then decreases
slowly to 0.554 at radius 3. The topographic error falls from 0.13 at
radius 0 to 0.03 at radius 0.5 and 0.008 at radius 1, then stays below
0.02. The map with a final radius of 0, the best for the quantisation
error, is circled.](quality_files/figure-html/radius-1.png)

No final radius is best for the three measures. A map *dominates*
another one when it is at least as good for every measure and better for
one of them; the maps that no other map dominates form the *Pareto
front* of the tuning, the best compromises, among which the choice is
ours. The results give the rank of the front of each map (removing the
first front, the maps that no other map dominates form the second one,
and so on), and
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
draws the front in the plane of two measures, by default the criterion
and the first measure:

``` r

autoplot(final, type = "pareto")
```

![The organisation of the prototypes against the quantisation error, one
point per final radius, coloured from dark purple (0) to yellow (3). A
staircase joins the maps with a final radius of 0, 0.25, 0.5, 0.75, 1
and 1.5, rising steeply from a quantisation error of 2.5 to 3.3
(organisation from 0.47 to 0.55), then almost flat up to 4.3 (0.563).
The maps of the front are circled: those of the staircase and those with
a final radius of 1.75 and 2, to the right of the staircase and slightly
below it. The maps with a radius of 1.25 and from 2.25 to 3 are not
circled, the last ones down to the
right.](quality_files/figure-html/pareto-1.png)

``` r

subset(
  final$results, pareto,
  c(min_radius, quantisation_error, organisation, topographic_error)
)
#>   min_radius quantisation_error organisation topographic_error
#> 1       0.00           2.547765    0.4680016       0.132231405
#> 2       0.25           2.914581    0.5220168       0.066115702
#> 3       0.50           3.287539    0.5475449       0.033057851
#> 4       0.75           3.500110    0.5528299       0.041322314
#> 5       1.00           3.746213    0.5602888       0.008264463
#> 7       1.50           4.301005    0.5632822       0.008264463
#> 8       1.75           4.482969    0.5609113       0.000000000
#> 9       2.00           4.681220    0.5612944       0.000000000
```

Along the staircase, each map buys organisation with quantisation. From
a final radius of 0 to 0.5, the area under \\R\_{NX}(K)\\ grows from
0.47 to 0.55 for a quantisation error growing from 2.5 to 3.3; from 1 to
1.5, it barely moves (from 0.560 to 0.563) for an error growing from 3.7
to 4.3. The knee of the front, between 0.5 and 1, is the best
compromise: a final radius between 0.5 and 1 keeps the map organised at
a moderate cost in quantisation. The maps with a final radius of 1.75
and 2 are on the front by their topographic error of 0 only, and larger
radii are dominated: they degrade the quantisation and the organisation
of the prototypes together. The maps of the front are kept, in
`final$front_maps`. When the prior structure is tuned too
(`grid = list(...)`), `measures = "size"` makes the number of units an
objective: the quantisation error always decreases with it.

### The initial radius

The initial radius is set by `max_radius`, by default two thirds of the
diameter of the grid plus one, here 6.8: with the default `"power"`
schedule, the radii decrease from `max_radius - 1` to `min_radius` (see
[`vignette("grids", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/grids.md)).
As the training of the previous section showed, the first update with a
large radius draws the prototypes towards the centre of the data, and
the map then unfolds. The *spread* of the prototypes, the root mean
squared distance between the prototypes and their centre of mass,
measures this contraction along the training:
[`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md)
computes it on request, for a map fitted with `keep_history = TRUE`. We
compare maps with a final radius of 1 and three values of `max_radius`
(with `max_radius = 2`, the radius stays at 1).

``` r

initial <- list("2" = 2, "4" = 4, "6.8 (default)" = NULL)
spreads <- do.call(rbind, lapply(names(initial), function(radius) {
  model <- som_model(grid, min_radius = 1, max_radius = initial[[radius]])
  map <- fit(model, X, keep_history = TRUE)
  data.frame(
    max_radius = radius,
    training_quality(map, "spread")[c("assignment", "spread")]
  )
}))
ggplot(spreads, aes(assignment, spread, colour = max_radius)) +
  geom_line() +
  geom_point(size = 0.8)
```

![The spread of the prototypes against the index of the assignment, for
three values of max_radius. All the maps start from a spread of 4.5,
that of the PCA initialisation. With max_radius = 2, the spread falls to
3.7 within four assignments and stays there; with 4, it falls to 2.9,
then rises to 3.4; with the default, 6.8, it falls to 1.8, then rises
slowly to 3.3 over 35
assignments.](quality_files/figure-html/spread-1.png)

``` r

# the smallest spread, relative to the initial one
round(tapply(spreads$spread, spreads$max_radius, function(s) {
  min(s) / s[1]
}), 2)
#>             2             4 6.8 (default) 
#>          0.82          0.64          0.40
```

With the default `max_radius`, the map contracts to 40% of the spread of
its initialisation before it unfolds; with `max_radius = 2`, it keeps
82% of it.
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
compares the values of `max_radius` and `min_radius` together, here with
Kaski and Lagus’ error, its results giving the quantisation error of
each map too.

``` r

radii <- som_tune(som_model(grid), X,
  max_radius = 2:8, min_radius = c(0, 0.5, 1),
  criterion = kaski_lagus_error
)
radii
#> 
#> ── Tuning of a self-organising map ──
#> 
#> • 21 fits, tuning `max_radius` and `min_radius`.
#> • Best fit: 20, with kaski_lagus_error 2.99791 and quantisation error 3.80749.
#> • Best setting: `max_radius = 7, min_radius = 1`.
#> Best map:
#>   • Grid: hexagonal grid of 8 x 6 units, diameter 8.66.
#>   • Training: batch algorithm, continuous annealing with 35 radii from 6 down
#>   to 1.
#>   • Neighbourhood: gaussian kernel, normalised, single assignment rule.
errors <- rbind(
  data.frame(radii$results[c("max_radius", "min_radius")],
    measure = "Kaski and Lagus' error", value = radii$results$criterion
  ),
  data.frame(radii$results[c("max_radius", "min_radius")],
    measure = "quantisation error",
    value = radii$results$quantisation_error
  )
)
ggplot(errors, aes(max_radius, value, colour = factor(min_radius))) +
  geom_vline(xintercept = 2 / 3 * grid$diam + 1, linetype = "dashed") +
  geom_line() +
  geom_point() +
  facet_wrap(vars(measure), scales = "free_y") +
  labs(y = NULL, colour = "min_radius")
```

![Two panels against max_radius, from 2 to 8, with one line per final
radius (0, 0.5 and 1), a dashed vertical line marking the default
max_radius. Kaski and Lagus' error is about 3.8 to 4.1 with a final
radius of 0, 3.2 with 0.5 and 3.0 with 1, and varies little and
irregularly with max_radius. The quantisation error is about 2.5 to 2.7,
3.0 to 3.3 and 3.7 to 3.8 respectively, with irregular variations
too.](quality_files/figure-html/radii-1.png)

The final radius sets the trade-off between the quantisation and the
organisation of the map; the initial radius matters much less, and its
effect is irregular. Here, the best map according to Kaski and Lagus’
error has `max_radius = 7`, close to the default, and a final radius of
1: the contraction of the first steps does not harm the final map, the
batch algorithm rebuilding its organisation as the radius decreases.

The contraction is a uniform shrinkage of the initial map: the map keeps
the arrangement of its PCA initialisation, in the plane of the first two
principal components, and unfolds from it. After a random
initialisation, the large initial radius is what organises the map. With
ten random initialisations for each value of `max_radius`, the median of
Kaski and Lagus’ error grows from 3.03 with the default to 3.28 with
`max_radius = 4` and 3.95 with `max_radius = 2`, whereas the maps
initialised by the PCA above changed little.

``` r

set.seed(3)
random_radii <- som_tune(
  som_model(grid, init = som_init_random(), min_radius = 1), X,
  max_radius = c(2, 4, 2 / 3 * grid$diam + 1), n_init = 10,
  criterion = kaski_lagus_error
)
aggregate(cbind(criterion, quantisation_error) ~ max_radius,
  data = random_radii$results, FUN = median
)
#>   max_radius criterion quantisation_error
#> 1   2.000000  3.947466           4.047228
#> 2   4.000000  3.284596           3.765924
#> 3   6.773503  3.034435           3.746892
```

The component plane of GDP per capita shows the difference. Three random
initialisations (each fit draws its initial prototypes:
[`set.seed()`](https://rdrr.io/r/base/Random.html) before each fit gives
the same start to the three radii) are trained with the three initial
radii:

``` r

initial_radii <- c(2, 4, 2 / 3 * grid$diam + 1)
radius_maps <- unlist(lapply(1:3, function(start) {
  lapply(initial_radii, function(radius) {
    model <- som_model(grid,
      init = som_init_random(), min_radius = 1, max_radius = radius
    )
    set.seed(start)
    fit(model, X)
  })
}), recursive = FALSE)
names(radius_maps) <- paste0(
  "random start ", rep(1:3, each = 3), ", max_radius ", round(initial_radii, 1)
)
gdp <- unlist(lapply(radius_maps, function(map) {
  fortify(map, type = "components", variables = "gdp_per_capita")$value
}))
wrap_plots(lapply(names(radius_maps), function(name) {
  autoplot(radius_maps[[name]],
    type = "components", variables = "gdp_per_capita", common_scale = TRUE
  ) + ggtitle(name)
}), ncol = 3, guides = "collect") &
  scale_fill_viridis_c("GDP per capita\n(standardised\nlogarithm)",
    limits = range(gdp)
  ) &
  theme(strip.text = element_blank(), plot.title = element_text(size = 9))
```

![Nine component planes of GDP per capita, from dark purple (the lowest)
to yellow (the highest), in three rows, one per random initialisation,
and three columns, max_radius 2, 4 and 6.8, the default. With max_radius
2, the highest values are split in the first and third rows: at the top
right and along the left edge of the first map, along the left and
bottom edges of the third one, around its lowest values; with max_radius
4, the first map is split too. With the default max_radius, GDP per
capita varies from one side or corner of the map to the opposite one in
all three rows.](quality_files/figure-html/random-radii-plot-1.png)

With the small initial radius, the map keeps the disorder of its random
start: the richest countries can take two regions, a fold that no later
step undoes. The default radius first gathers all the prototypes, then
unfolds the map with a single gradient of GDP per capita.

The default `max_radius` thus suits both initialisations. After the PCA
initialisation, a smaller initial radius shortens the training, lowers
the quantisation error a little and raises the topographic error,
without improving the map consistently; after a random initialisation,
it leaves the map poorly organised.

## The size of the map

The quantisation error decreases with the number of units, down to zero
when every observation has a unit of its own: it cannot choose the size
of a map. We fit hexagonal maps of 12 to 1200 units, about ten units per
country for the largest one, with a final radius of 1 as the second map
above, and measure them; the quantisation error of new data is that of
the 40 countries left out of the maps fitted to the 81 others, as in the
section on the co-ranking.

``` r

sizes <- list(c(4, 3), c(8, 6), c(12, 9), c(20, 15), c(40, 30))
size_maps <- lapply(sizes, function(dims) {
  grid <- som_grid(dims[1], dims[2], topology = "hexagonal")
  fit(som_model(grid, min_radius = 1), X)
})
names(size_maps) <- paste(sapply(sizes, prod), "units")
by_size <- do.call(rbind, lapply(size_maps, function(map) {
  grid <- map$model$grid
  held <- fit(som_model(grid, min_radius = 1), X[train, ])
  projection <- trustworthiness(map, k = 10)
  data.frame(
    units = grid$size,
    empty = glance(map)$empty_units / grid$size,
    quantisation = quantisation_error(map),
    new_data = quantisation_error(held, new_data = X[-train, ]),
    topographic = topographic_error(map),
    kaski_lagus = kaski_lagus_error(map),
    trustworthiness = projection$trustworthiness,
    continuity = projection$continuity,
    area = glance(co_ranking(map))$auc
  )
}))
round(by_size, 3)
#>            units empty quantisation new_data topographic kaski_lagus
#> 12 units      12 0.000        6.097    6.591       0.008       3.917
#> 48 units      48 0.062        3.746    5.208       0.008       3.006
#> 108 units    108 0.287        2.322    4.757       0.000       2.489
#> 300 units    300 0.640        0.615    4.384       0.000       1.566
#> 1200 units  1200 0.899        0.000    4.290       0.017       0.046
#>            trustworthiness continuity  area
#> 12 units             0.891      0.892 0.318
#> 48 units             0.926      0.931 0.419
#> 108 units            0.938      0.937 0.464
#> 300 units            0.936      0.921 0.485
#> 1200 units           0.934      0.911 0.460
```

The quantisation error falls from 6.1 with 12 units to almost 0 with
1200, nine units in ten being empty, and Kaski and Lagus’ error with it.
On new countries, the quantisation error decreases much more slowly,
from 4.8 with 108 units to 4.3 with 1200: the prototypes fit the
training countries more and more closely, not the new ones. The measures
of the projection have a maximum: the trustworthiness grows up to 108
units, then stays close to 0.935; the continuity is the highest with 108
units and decreases on the larger maps, which spread neighbouring
countries apart, across empty units; the area under \\R\_{NX}(K)\\ is
the largest with 300 units. The topographic error is zero with 108 and
300 units. Here, maps of one to three units per country give the best
projections;
[`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md)
proposes 55 units, two countries per unit, a map that also summarises
the countries by its units. Larger maps, emergent maps, are read through
their u-matrix (see
[`vignette("large-maps", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/large-maps.md)),
and the reliability of the maps of several sizes (see
[`vignette("clustering", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md))
measures how reproducible their organisation is.

The u-matrices of the five maps, each in grey levels from light (the
smallest mean distance of the map) to dark (its largest), with the
countries coloured by income group, drawn by `values` around the centres
of their units, show what the measures summarise:

``` r

wrap_plots(lapply(names(size_maps), function(name) {
  autoplot(size_maps[[name]], type = "u_matrix", values = complete$income) +
    ggtitle(name)
}), ncol = 3, guides = "collect") &
  guides(fill = "none") &
  labs(colour = "income")
```

![The u-matrices of five hexagonal maps, of 12, 48, 108, 300 and 1200
units, drawn at the same width, in grey levels, with the countries as
points coloured by income group around the centres of their units. With
12 units, each cell holds about ten countries, the high income ones in
the left cells and the low income ones in the dark cell on the right.
With 48 and 108 units, the countries are ordered by income from the left
to the right, in cells of medium grey, a few dark cells isolating single
countries. With 300 units, most cells are empty, light on the left,
where the high income countries lie, with darker patches between the
others. With 1200 units, each country lies in a light cell ringed by
darker empty units, the left of the map, where the high income countries
lie, being the lightest.](quality_files/figure-html/sizes-plot-1.png)

A small map summarises the countries by a few groups ordered by income;
as it grows, the units separate the countries. On the largest map, each
country has a unit of its own, and the u-matrix draws the distances
between them: light where the countries are close to one another, as the
high income ones, darker around the others.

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
times when the fit is random: with the random initialisation, or with
the online algorithm, even from the PCA initialisation. With the
topographic error as its criterion, its results give both errors of each
map. We compare the medians of the errors of the batch maps and of 20
maps trained by the online algorithm from the PCA initialisation.

``` r

set.seed(1)
starts <- som_tune(som_model(grid), X,
  min_radius = c(0, 1),
  init = list(som_init_pca(), som_init_random()),
  n_init = 20, criterion = topographic_error
)
online <- som_tune(som_model(grid, algorithm = som_online()), X,
  min_radius = c(0, 1), n_init = 20, criterion = topographic_error
)
errors <- function(results, training) {
  data.frame(
    training = training,
    results[c("min_radius", "quantisation_error")],
    topographic_error = results$criterion
  )
}
maps <- rbind(
  errors(starts$results, ifelse(
    starts$results$init == "principal component analysis",
    "batch, PCA", "batch, random"
  )),
  errors(online$results, "online, PCA")
)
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

Lee, J. A. and Verleysen, M. (2009) Quality assessment of dimensionality
reduction: rank-based criteria, *Neurocomputing*, 72(7–9), 1431–1443.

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

Vesanto, J., Himberg, J., Alhoniemi, E. and Parhankangas, J. (2000) *SOM
Toolbox for Matlab 5*, Report A57, Helsinki University of Technology.

Vesanto, J., Sulkava, M. and Hollmén, J. (2003) On the decomposition of
the self-organizing map distortion measure, in: *Proceedings of the
Workshop on Self-Organizing Maps (WSOM’03)*, Hibikino, Kitakyushu,
Japan, pp. 11–16.

Villmann, T., Der, R., Herrmann, M. and Martinetz, T. M. (1997) Topology
preservation in self-organizing feature maps: exact definition and
measurement, *IEEE Transactions on Neural Networks*, 8(2), 256–266.
