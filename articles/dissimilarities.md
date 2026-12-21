# Maps of dissimilarity and kernel data

The self-organising map (SOM) of vector data uses the observations only
through the distances between them and the prototypes of the map. It can
therefore be adapted to data described by dissimilarities between the
observations, with the *relational* SOM (Hammer and Hasenfuss, 2010), or
by a kernel, with the *kernel* SOM (Boulet et al., 2008). In both
variants, the prototypes are linear combinations of the observations.
yasomi implements the batch version of both variants:
[`fit()`](https://generics.r-lib.org/reference/fit.html) chooses the
variant according to the class of the data, a `"dist"` object for the
relational SOM and a `"kernel_matrix"` object for the kernel SOM. It
also implements the median SOM, whose prototypes are observations, and
the SOM of several dissimilarities between the same observations. The
specification of the map is the same as for vector data (see
[`vignette("yasomi", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md)
and
[`vignette("grids", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/grids.md)).

``` r

library(yasomi)
library(ggplot2)
library(patchwork)
```

## The relational SOM

Let \\D\\ be the matrix of the squared dissimilarities between \\N\\
observations, \\D\_{ij} = d(x_i, x_j)^2\\. When the dissimilarities are
Euclidean distances, the squared distance between an observation \\x_j\\
and a linear combination of the observations \\p = \sum\_{i=1}^N
\alpha_i x_i\\ with \\\sum\_{i=1}^N \alpha_i = 1\\ is given by the
*relational formula* \\ \\x_j - p\\^2 = (D\alpha)\_j -
\frac{1}{2}\alpha^T D \alpha, \\ which involves only the
dissimilarities. The relational SOM represents each prototype \\p_u\\ by
its coefficients \\\alpha_u\\ and uses this formula for any
dissimilarities: the best matching unit of an observation minimises the
relational formula, and the batch update of the prototypes gives the
coefficients \\ \alpha\_{ui} = \frac{w_i K_r(\delta(c(i), u))}
{\sum\_{k=1}^N w_k K_r(\delta(c(k), u))}, \\ which are the weights of
the weighted mean of the vector SOM. When the dissimilarities are
Euclidean distances between vectors, the relational SOM gives therefore
the same map as the SOM of the vectors (exactly so when the vector SOM
takes all the influences into account, with `cut = 0` in
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
and from the same initial prototypes, which the initialisations by
principal component analysis give: they orient the principal components
in the same way for the three types of data).

### A map of European cities

The `eurodist` data set gives the road distances (in km) between 21
cities in Europe. Fitting a map to a `"dist"` object gives a relational
map.

``` r

grid <- som_grid(4, 3, topology = "hexagonal")
cities <- fit(som_model(grid), eurodist)
#> Warning in fit(som_model(grid), eurodist): Negative squared dissimilarities replaced by zero during the training
#> ℹ The smallest value is -259340.451038972: the dissimilarities may not be
#>   Euclidean.
cities
#> 
#> ── Relational self-organising map (dissimilarity data) ──
#> 
#> • Grid: hexagonal grid of 4 x 3 units, diameter 3.464.
#> • Training: batch algorithm, continuous annealing with 20 radii from 2.309 down
#> to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
```

Road distances are not Euclidean: for some coefficients, the relational
formula gives negative squared dissimilarities. They are replaced by
zero during the training, and
[`fit()`](https://generics.r-lib.org/reference/fit.html) warns about
them once, with the smallest value met. The map remains meaningful, as
the units of the cities show.

``` r

split(labels(eurodist), cities$unit)
#> $`1`
#> [1] "Cherbourg" "Paris"    
#> 
#> $`2`
#> [1] "Brussels" "Calais"  
#> 
#> $`3`
#> [1] "Cologne"         "Hook of Holland"
#> 
#> $`4`
#> [1] "Copenhagen" "Hamburg"    "Stockholm" 
#> 
#> $`6`
#> [1] "Lyons"
#> 
#> $`7`
#> [1] "Munich"
#> 
#> $`8`
#> [1] "Vienna"
#> 
#> $`9`
#> [1] "Gibraltar" "Lisbon"    "Madrid"   
#> 
#> $`10`
#> [1] "Barcelona"  "Marseilles"
#> 
#> $`11`
#> [1] "Geneva" "Milan" 
#> 
#> $`12`
#> [1] "Athens" "Rome"
```

The displays that do not need the prototypes as vectors are available
for relational maps. The `"labels"` display writes the names of the
observations, here the labels of the `"dist"` object, in the cells of
their units.

``` r

autoplot(cities, type = "labels")
```

![A hexagonal grid of 3 rows of 4 cells, with the names of the cities of
each unit. Top row: Cherbourg and Paris; Brussels and Calais; Cologne
and Hook of Holland; Copenhagen, Hamburg and Stockholm. Middle row: an
empty cell; Lyons; Munich; Vienna. Bottom row: Gibraltar, Lisbon and
Madrid; Barcelona and Marseilles; Geneva and Milan; Athens and
Rome.](dissimilarities_files/figure-html/cities-map-1.png)

The map reproduces roughly the geography of Europe, with the north on
the top row and the south on the bottom row, the west on the left and
the east on the right. The u-matrix of the map shows the mean distance
(in km) between the prototype of each unit and those of its neighbours.

``` r

autoplot(cities, type = "u_matrix")
```

![The hexagonal grid of 3 rows of 4 cells, coloured from dark purple,
for a mean distance of 520 km between neighbouring prototypes, to
yellow, for 1640 km. The bottom right cell, Athens and Rome, is yellow;
the cells of Gibraltar, Lisbon and Madrid, of Vienna, and of Copenhagen,
Hamburg and Stockholm are green; the other cells, in the centre and on
the top left, are
dark.](dissimilarities_files/figure-html/cities-u-matrix-1.png)

The prototypes of the remote cities are far from their neighbours on the
map, while the cities of western and central Europe are close to each
other.

### Predictions

The prototypes of a relational map are not vectors: new observations are
also described by their dissimilarities, with the observations used to
fit the map. [`predict()`](https://rdrr.io/r/stats/predict.html) takes
them as a matrix with one row per training observation and one column
per new observation. Here, a map is fitted without three cities, which
are then assigned to its units.

``` r

distances <- as.matrix(eurodist)
new <- c("Lisbon", "Stockholm", "Vienna")
known <- setdiff(labels(eurodist), new)
map <- fit(som_model(grid), as.dist(distances[known, known]))
#> Warning in fit(som_model(grid), as.dist(distances[known, known])): Negative squared dissimilarities replaced by zero during the training
#> ℹ The smallest value is -329823.808669469: the dissimilarities may not be
#>   Euclidean.
split(known, map$unit)
#> $`1`
#> [1] "Calais"    "Cherbourg" "Paris"    
#> 
#> $`2`
#> [1] "Brussels"        "Cologne"         "Hook of Holland"
#> 
#> $`3`
#> [1] "Copenhagen" "Hamburg"   
#> 
#> $`7`
#> [1] "Munich"
#> 
#> $`8`
#> [1] "Athens"
#> 
#> $`9`
#> [1] "Gibraltar" "Madrid"   
#> 
#> $`10`
#> [1] "Barcelona"  "Marseilles"
#> 
#> $`11`
#> [1] "Geneva" "Lyons"  "Milan" 
#> 
#> $`12`
#> [1] "Rome"
predict(map, distances[known, new])
#>   .unit .distance
#> 1     9  580.3956
#> 2     3  797.4179
#> 3     7  452.1497
```

Lisbon goes to the unit of Gibraltar and Madrid, Stockholm to the unit
of Copenhagen and Hamburg and Vienna to the unit of Munich.

### Dissimilarities that are not Euclidean

The relational formula holds for Euclidean distances only.
Dissimilarities that are not Euclidean can be corrected beforehand
(Schleif and Tino, 2015).
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)
turns dissimilarities into a kernel matrix by double centring their
squares, as in classical multidimensional scaling (see below): this
matrix is positive semi-definite only when the dissimilarities are
Euclidean, and its negative eigenvalues measure how far from Euclidean
they are. Its `spectrum` argument corrects them: `"clip"` sets them to
zero, `"flip"` replaces them by their absolute values and `"shift"`
subtracts the smallest one from all the eigenvalues (which adds a
constant to all the squared dissimilarities, and keeps their order).
[`as.dist()`](https://rdrr.io/r/stats/dist.html) turns the corrected
kernel matrix into the Euclidean distances that it induces.

``` r

range(eigen(as_kernel_matrix(eurodist))$values)
#> [1] -2251844 19538377
clipped <- as.dist(as_kernel_matrix(eurodist, spectrum = "clip"))
cor(c(eurodist), c(clipped))
#> [1] 0.9874319
clipped_cities <- fit(som_model(grid), clipped)
split(labels(eurodist), clipped_cities$unit)
#> $`1`
#> [1] "Cherbourg"
#> 
#> $`2`
#> [1] "Brussels" "Calais"   "Paris"   
#> 
#> $`3`
#> [1] "Cologne"         "Hook of Holland"
#> 
#> $`4`
#> [1] "Copenhagen" "Hamburg"    "Stockholm" 
#> 
#> $`6`
#> [1] "Lyons"
#> 
#> $`7`
#> [1] "Munich"
#> 
#> $`8`
#> [1] "Vienna"
#> 
#> $`9`
#> [1] "Gibraltar" "Lisbon"    "Madrid"   
#> 
#> $`10`
#> [1] "Barcelona"  "Marseilles"
#> 
#> $`11`
#> [1] "Geneva" "Milan" 
#> 
#> $`12`
#> [1] "Athens" "Rome"
```

The clipped distances are very close to the road distances, and the map
fitted to them, without negative squared distances, is almost the same:
only Paris has moved, to the unit of Brussels and Calais. The labels of
the two maps (the `"labels"` display, side by side), the cities that
moved in capitals, show it:

``` r

moved <- cities$unit != clipped_cities$unit
city_names <- labels(eurodist)
city_names[moved] <- toupper(city_names[moved])
city_labels <- function(map, title) {
  autoplot(map, type = "labels", values = city_names) + ggtitle(title)
}
city_labels(cities, "road distances") +
  city_labels(clipped_cities, "clipped distances")
```

![Two hexagonal grids of 3 rows of 4 cells side by side, the maps fitted
to the road distances and to the clipped distances, with the names of
the cities in the cells of their units. The two maps are the same but
for Paris, written in capitals: in the top left cell with Cherbourg on
the first map, in the next cell with Brussels and Calais on the
second.](dissimilarities_files/figure-html/spectrum-maps-1.png)

## The median SOM

The prototypes of the relational SOM are virtual observations, linear
combinations of the observations. The median SOM (Kohonen and Somervuo,
1998, 2002) restricts them to the observations themselves: at each
epoch, after the assignment of the observations, the prototype of each
unit becomes the *generalised median* of the observations, the one that
minimises the sum of its dissimilarities to the others, weighted by
their influences on the unit. It needs no property of the
dissimilarities, and its prototypes, being actual observations, are easy
to interpret.
[`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md)
gives this algorithm, for
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md).

The Gower dissimilarity (Gower, 1971) compares two observations on the
variables observed in both: it is the mean of the absolute differences
of their values, divided by the ranges of the variables. Computed by
`daisy()` of the cluster package on the indicators of the `countries`
data (the skewed ones on a logarithmic scale, see
[`vignette("yasomi", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md)),
it compares all the countries, including those with missing values.

``` r

indicators <- names(countries)[8:26]
skewed <- c("gdp_per_capita", "co2_per_capita", "trade", "infant_mortality")
profiles <- countries[indicators]
profiles[skewed] <- log(profiles[skewed])
rownames(profiles) <- countries$country
gower <- as.dist(cluster::daisy(profiles, metric = "gower"))
median_grid <- som_grid(6, 5, topology = "hexagonal")
medians <- fit(som_model(median_grid, algorithm = som_median()), gower)
medians
#> 
#> ── Relational self-organising map (dissimilarity data) ──
#> 
#> • Grid: hexagonal grid of 6 x 5 units, diameter 6.083.
#> • Training: median algorithm, continuous annealing with 26 radii from 4.055
#> down to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
```

The fitted map holds the indices of the observations that are its
prototypes in its `medians` component. The displays of the grid can be
completed with ggplot2 layers, here with the names of the prototypes at
the positions of the units (the `pts` component of the grid).

``` r

prototype_names <- rownames(profiles)[medians$medians]
autoplot(median_grid) +
  geom_text(
    aes(x, y, label = label),
    data = data.frame(median_grid$pts, label = prototype_names),
    size = 2.5, inherit.aes = FALSE
  )
```

![A hexagonal grid of 5 rows of 6 cells, with the name of the country
that is the prototype of each unit. Top row, from left to right: Spain,
Lithuania, Georgia, Ghana, Togo and Togo. Second row: Czechia, Georgia,
Ecuador, Ghana, Togo, Cameroon. Third row: Bahrain, Serbia, Ecuador, the
Philippines, the Philippines, Senegal. Fourth row: Cyprus, Armenia,
Mexico, the Philippines, Senegal, Senegal. Bottom row: Cyprus, Armenia,
Azerbaijan, Morocco, Morocco,
Senegal.](dissimilarities_files/figure-html/median-map-1.png)

The map goes from the rich countries, on the left, to the poorest ones,
on the right, through middle income countries of Latin America, Asia and
Africa. Neighbouring units can share their prototype: the observations
are then assigned to the first of them, and the others are empty (13
units here). A median map is a relational map whose prototypes have a
single non-zero coefficient:
[`predict()`](https://rdrr.io/r/stats/predict.html), the quality
measures and the displays of relational maps apply to it.

## The kernel SOM

A kernel \\K\\ is a function of pairs of observations, symmetric and
positive semi-definite, which is the inner product of the images of the
observations in a feature space, \\K(x, y) = \langle \phi(x), \phi(y)
\rangle\\. The kernel SOM fits a map in this feature space, whose
prototypes are linear combinations of the images of the observations,
\\p_u = \sum\_{i=1}^N \alpha\_{ui} \phi(x_i)\\. The squared distance
between an observation and a prototype is computed with the kernel only,
from the matrix \\K\\ of its values on the pairs of observations,
\\K\_{ij} = K(x_i, x_j)\\: \\ \\\phi(x_j) - p_u\\^2 = K\_{jj} - 2
(K\alpha_u)\_j + \alpha_u^T K \alpha_u. \\ The coefficients are updated
as in the relational SOM.
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)
turns the matrix of the values of a kernel into a `"kernel_matrix"`
object, which [`fit()`](https://generics.r-lib.org/reference/fit.html)
uses to fit a kernel map. Here, the Gaussian kernel \\K(x, y) =
\exp(-\\x - y\\^2 / 2)\\ (not to be confused with the Gaussian
neighbourhood kernel of the grid) is computed on the scaled `iris` data.

``` r

X <- scale(iris[1:4])
K <- as_kernel_matrix(exp(-as.matrix(dist(X))^2 / 2))
kernel_map <- fit(som_model(som_grid(8, 8, topology = "hexagonal")), K)
kernel_map
#> 
#> ── Kernel self-organising map ──
#> 
#> • Grid: hexagonal grid of 8 x 8 units, diameter 9.644.
#> • Training: batch algorithm, continuous annealing with 38 radii from 6.429 down
#> to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
species <- iris$Species
autoplot(kernel_map, type = "data", values = species)
```

![A hexagonal grid of 8 by 8 cells with, in each non-empty cell, bars of
the numbers of setosa (red), versicolor (green) and virginica (blue)
irises of the unit. The setosa irises are in the two right columns, the
versicolor irises in the bottom left part of the grid and the virginica
irises in its top left part, a few units of the middle having both
versicolor and virginica
irises.](dissimilarities_files/figure-html/kernel-1.png)

[`predict()`](https://rdrr.io/r/stats/predict.html) assigns new
observations to the units of a kernel map from the values of the kernel
between the training observations (in rows) and the new observations (in
columns), and from the values of the kernel on the new observations
themselves, \\K(y, y)\\, their squared norms in the feature space
(always 1 for the Gaussian kernel). Here for three of the training
observations:

``` r

predict(kernel_map, K[, c(1, 51, 101)], new_data_norms = rep(1, 3))
#>   .unit .distance
#> 1    32 0.2059299
#> 2    17 0.4667406
#> 3     1 0.2888914
```

## Several dissimilarities

The observations can be described by several dissimilarities, computed
for instance from different sources of data. Fitted to a list of
`"dist"` objects, a map is the multiple relational SOM (Olteanu and
Villa-Vialaneix, 2015): the relational map of the combined
dissimilarities \\d^2 = \sum_m \alpha_m d_m^2\\. The weights
\\\alpha_m\\ are 1, or, with `som_batch(adaptive = TRUE)`, adapted
during the training as the weights of the variables of vector data (see
[`vignette("vectors", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/vectors.md)):
the weight of a dissimilarity is inversely proportional to its
dispersion within the neighbourhoods of the map, the product of the
weights being 1.

Here, the countries are described by their indicators, with the Gower
dissimilarity, and by their positions, with the great-circle distances
between their capitals. Neither is Euclidean: their spectra are clipped.
The adaptive weights compensate for the scales of the dissimilarities:
to make them comparable, each dissimilarity is divided by its root mean
square. The West Bank and Gaza, whose capital has no coordinates in the
data, is left out.

``` r

great_circle <- function(longitude, latitude, radius = 6371) {
  lon <- longitude * pi / 180
  lat <- latitude * pi / 180
  a <- sin(outer(lat, lat, "-") / 2)^2 +
    outer(cos(lat), cos(lat)) * sin(outer(lon, lon, "-") / 2)^2
  2 * radius * asin(pmin(sqrt(a), 1))
}
euclidean <- function(d) {
  d <- as.dist(as_kernel_matrix(d, spectrum = "clip"))
  d / sqrt(mean(d^2))
}
located <- countries[!is.na(countries$longitude), ]
positions <- great_circle(located$longitude, located$latitude)
dimnames(positions) <- list(located$country, located$country)
profiles_gower <- as.matrix(gower)[located$country, located$country]
sources <- list(
  indicators = euclidean(as.dist(profiles_gower)),
  geography = euclidean(as.dist(positions))
)
mixed <- fit(
  som_model(som_grid(8, 6, topology = "hexagonal"),
    algorithm = som_batch(adaptive = TRUE)
  ),
  sources
)
mixed$dissimilarity_weights
#> indicators  geography 
#>  0.6542955  1.5283614
```

The geography weighs more than the indicators. The hit map, with each
unit coloured by the main region of its countries, shows that the
regions of the world occupy contiguous areas of the map, which the
indicators order from the richest countries, on the left, to the poorest
ones, on the right.

``` r

units <- factor(mixed$unit, levels = seq_len(mixed$model$grid$size))
main_region <- tapply(located$region, units, function(region) {
  names(which.max(table(region)))
})
autoplot(mixed, fill = factor(main_region, levels(located$region))) +
  labs(fill = "main region") +
  guides(fill = guide_legend(ncol = 2)) +
  theme(legend.position = "bottom")
```

![A hexagonal grid of 6 rows of 8 cells, each cell drawn with an area
proportional to the number of countries of its unit and coloured by the
main region of its countries. Europe and Central Asia fill the top left
corner; North America one unit and Latin America and the Caribbean four
units of the top two rows, in the middle; sub-Saharan Africa the right
side. The Middle East and North Africa are in the centre and at the left
end of the fifth row, South Asia in two units of the fifth row, and East
Asia and the Pacific in most of the bottom
row.](dissimilarities_files/figure-html/multiple-map-1.png)

## Relations between the variants

A dissimilarity matrix can be turned into a kernel matrix by double
centring the squared dissimilarities, as in classical multidimensional
scaling:
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)
does this for a `"dist"` object. The kernel SOM of the resulting matrix
is then equivalent to the relational SOM of the dissimilarities, even
when they are not Euclidean (the kernel matrix is then not positive
semi-definite, and its initialisation by principal component analysis
warns about it).

``` r

kernel_cities <- suppressWarnings(
  fit(som_model(grid), as_kernel_matrix(eurodist))
)
identical(kernel_cities$unit, cities$unit)
#> [1] TRUE
```

Similarly, for vector data, the relational SOM of the Euclidean
distances and the kernel SOM of the linear kernel (the matrix of the
inner products, `tcrossprod(X)`) give the same map as the SOM of the
vectors (with `cut = 0`). The vector SOM is however much faster, as the
cost of the relational and kernel SOMs grows with the square of the
number of observations.

## Displays and quality measures

The relational and kernel maps have the displays of yasomi that do not
need the prototypes as vectors: the hit map, the u-matrix, the
multidimensional scaling of the prototypes (`type = "mds"`), the labels
of the observations, and the glyphs of values given for each unit or for
each observation (the `values` argument of
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)).
The component planes and the projection of the map need vector data. The
quality measures
([`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md),
[`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md),
[`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md),
[`som_energy()`](https://fabrice-rossi.github.io/yasomi/reference/som_energy.md),
and those of the topology preservation, see
[`vignette("quality", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/quality.md))
are available for all the maps.

The displays built on the distances between the prototypes
([`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md):
the u-matrix, the multidimensional scaling, the super-clusters) use the
geometry in which the map was trained. With the notations of the
relational SOM above, the squared distance between the prototypes
\\p_u\\ and \\p_v\\ of a relational map is given by the relational
formula too (Rossi, 2014): \\ \\p_u - p_v\\^2 = -\frac{1}{2} (\alpha_u -
\alpha_v)^T D (\alpha_u - \alpha_v). \\ It is the distance between the
two combinations of the observations when the dissimilarities are
Euclidean distances; otherwise, negative squared distances can appear,
which the displays and the measures replace by zero with a warning, as
the training does. The prototypes of a kernel map are compared in the
feature space, \\\\p_u - p_v\\^2 = (\alpha_u - \alpha_v)^T K (\alpha_u -
\alpha_v)\\, which gives the same distances as the relational formula
for the kernel derived from the dissimilarities by
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md).
The prototypes of a median map are observations: the distances between
them are the dissimilarities between these observations. Those of a map
of several dissimilarities are computed on their combination, weighted
by the weights of the map (`dissimilarity_weights`, see above).

## References

Boulet, R., Jouve, B., Rossi, F. and Villa, N. (2008) Batch kernel SOM
and related Laplacian methods for social network analysis,
*Neurocomputing*, 71(7–9), 1257–1273.

Gower, J. C. (1971) A general coefficient of similarity and some of its
properties, *Biometrics*, 27(4), 857–871.

Hammer, B. and Hasenfuss, A. (2010) Topographic mapping of large
dissimilarity data sets, *Neural Computation*, 22(9), 2229–2284.

Kohonen, T. and Somervuo, P. (1998) Self-organizing maps of symbol
strings, *Neurocomputing*, 21(1–3), 19–30.

Kohonen, T. and Somervuo, P. (2002) How to make large self-organizing
maps for nonvectorial data, *Neural Networks*, 15(8–9), 945–952.

Olteanu, M. and Villa-Vialaneix, N. (2015) On-line relational and
multiple relational SOM, *Neurocomputing*, 147, 15–30.

Rossi, F. (2014) How many dissimilarity/kernel self organizing map
variants do we need?, in: T. Villmann, F.-M. Schleif, M. Kaden and M.
Lange (eds.), *Advances in Self-Organizing Maps and Learning Vector
Quantization (WSOM 2014)*, vol. 295 of Advances in Intelligent Systems
and Computing, Springer, pp. 3–23.

Schleif, F.-M. and Tino, P. (2015) Indefinite proximity learning: a
review, *Neural Computation*, 27(10), 2039–2096.
