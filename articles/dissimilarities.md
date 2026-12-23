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
also implements the median SOM, whose prototypes are observations, the
SOM of several dissimilarities between the same observations, and an
approximation for large data. The specification of the map is the same
as for vector data (see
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
#> ℹ The smallest value is -259000: the dissimilarities may not be Euclidean.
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
#> ℹ The smallest value is -330000: the dissimilarities may not be Euclidean.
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
the two maps show it (the `"labels"` display, side by side), with the
cities that moved in capitals:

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
of their values, divided by the ranges of the variables. It is computed
by `daisy()` of the cluster package on the indicators of the `countries`
data (the skewed ones on a logarithmic scale, see
[`vignette("yasomi", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md)),
and compares all the countries, including those with missing values.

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

## Robust maps

The batch update makes each prototype a weighted mean of the
observations: an observation far from the others pulls the prototype of
its unit, and those of the neighbouring units, towards it.
`som_batch(robust = som_robust(...))` turns the updates into those of
M-estimators, as for vector data (see
[`vignette("vectors", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/vectors.md)).
After each assignment, each observation gets a robust weight, which
decreases with its distance to the prototype of its unit and multiplies
its weight in the next update. The relational and kernel maps apply
these weights to the coefficients of their prototypes. On Euclidean
distances, they give the robust map of the vectors that the distances
describe; for a kernel, the prototypes are M-estimators in its feature
space (Kim and Scott, 2012).

The Gower dissimilarity is not Euclidean, and the relational formula
gives small negative squared distances, which count as zero. The map
below is fitted to the clipped dissimilarities instead, with Tukey’s
biweight:

``` r

euclidean_gower <- as.dist(as_kernel_matrix(gower, spectrum = "clip"))
robust_map <- fit(
  som_model(median_grid,
    algorithm = som_batch(robust = som_robust("bisquare"))
  ),
  euclidean_gower
)
weights <- robust_map$robust_weights
missing <- rowSums(is.na(profiles))
lowest <- order(weights)[1:5]
data.frame(
  weight = round(weights[lowest], 2), missing = missing[lowest],
  row.names = rownames(profiles)[lowest]
)
#>                           weight missing
#> South Sudan                 0.77       5
#> Somalia, Fed. Rep.          0.81       1
#> Kosovo                      0.84       9
#> Korea, Dem. People's Rep.   0.87       6
#> Gabon                       0.87       0
round(tapply(weights, pmin(missing, 3), mean), 3)
#>     0     1     2     3 
#> 0.960 0.932 0.936 0.873
```

The countries of lowest weight are South Sudan, Somalia, Kosovo and
North Korea, three of which lack many indicators. Their Gower
dissimilarities average the differences over the indicators that both
countries have, fewer for them, and are therefore noisier. The map knows
nothing of the missing values, yet the robust weights decrease with
their number: 0.96 on average for the 121 complete countries, 0.93 for
the 44 that lack one or two indicators and 0.87 for the 7 that lack
more. The map displays these weights over its hits, one point per
country:

``` r

autoplot(robust_map, values = weights) +
  labs(colour = "robust weight") +
  theme(legend.position = "bottom")
```

![A hexagonal grid of 5 rows of 6 cells, each cell holding a grey
hexagon whose size grows with the number of countries of its unit, and
one point per country around it, coloured by its robust weight from dark
purple (0.77) to yellow (0.99). Most points are yellow. The green and
blue points gather in the top right part of the map: the two lowest,
dark purple and dark blue, in the last cell of the second row, and a
blue one in the third cell of the top
row.](dissimilarities_files/figure-html/robust-weights-1.png)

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
\exp(-\\x - y\\^2 / 2)\\ is computed on the scaled `iris` data. It is
not to be confused with the Gaussian neighbourhood kernel of the grid.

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

## Large data: the Nyström approximation

The relational and kernel SOMs need the dissimilarities, or the kernel
values, between all the pairs of observations: their memory grows as the
square of the number \\N\\ of observations, and each iteration costs
\\N^2\\ operations per unit. The Nyström method (Williams and Seeger,
2001) approximates them from \\m\\ of the observations, the *landmarks*.
[`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md)
gives each observation coordinates computed from its dissimilarities to
the landmarks only. These are the coordinates of landmark
multidimensional scaling (de Silva and Tenenbaum, 2004): the classical
multidimensional scaling of the landmarks, which every other observation
joins through its dissimilarities to them (Platt, 2005).
[`fit()`](https://generics.r-lib.org/reference/fit.html) then fits the
map of vector data to the coordinates, at a cost linear in \\N\\. With
all the observations as landmarks and Euclidean distances, this map is
the relational map. The landmarks are drawn by the seeding of k-means++,
which spreads them over the data (Oglic and Gärtner, 2017).

Forty landmarks approximate the Gower dissimilarity of the 172
countries. The dissimilarity is not Euclidean: the negative eigenvalues
of the landmarks are dropped, as `spectrum = "clip"` does in
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md).
The approximation is therefore compared with the dissimilarity clipped
in the same way. The positive eigenvalues below a thousandth of the
largest one are dropped too. The coordinates of a country that is not a
landmark are its projections divided by the square roots of the
eigenvalues: the small ones would magnify the part of its
dissimilarities that the landmarks do not explain, and fold the map.
With `tolerance = 0`, the approximation keeps them, and it reproduces
the clipped dissimilarity exactly when all the countries are landmarks.

``` r

set.seed(1)
approximation <- nystrom_data(gower, landmarks = 40)
approximation
#> 
#> ── Nyström approximation of dissimilarities ──
#> 
#> • 172 observations, 40 landmarks.
#> • 20 coordinates.
#> • 17 negative eigenvalues, dropped.
#> • 2 small eigenvalues, below 0.001 times the largest one, dropped.
clipped <- as.dist(as_kernel_matrix(gower, spectrum = "clip"))
cor(c(clipped), c(dist(approximation$coordinates)))
#> [1] 0.986553
```

The relational map of the clipped dissimilarity and the map of the
approximation are fitted on the same grid.

``` r

nystrom_model <- som_model(som_grid(8, 6, topology = "hexagonal"))
nystrom_maps <- list(
  relational = fit(nystrom_model, clipped),
  "Nyström, 40 landmarks" = fit(nystrom_model, approximation)
)
region_plots <- lapply(names(nystrom_maps), function(name) {
  autoplot(nystrom_maps[[name]],
    type = "components", planes = ~ main(region), data = countries
  ) +
    ggtitle(name)
})
wrap_plots(region_plots, guides = "collect") &
  labs(fill = "main region") &
  guides(fill = guide_legend(ncol = 2)) &
  theme(legend.position = "bottom", strip.text = element_blank())
```

![Two hexagonal grids of 6 rows of 8 cells side by side, the relational
map and the map of the approximation, each cell coloured by the main
region of the countries of its unit, its area proportional to the share
of that region. On both maps, Europe and Central Asia fill the left
side, sub-Saharan Africa the right side and Latin America and the
Caribbean the centre, East Asia and the Pacific being scattered between
them. The map of the approximation is nearly the relational map upside
down. On the relational map, Latin America is in the top rows, the
Middle East and North Africa fill the bottom row and South Asia two
units of the fourth and fifth rows. On the map of the approximation,
Latin America is in the third and fourth rows, the Middle East and North
Africa fill the top row, East Asia and the Pacific most of the bottom
row, and no unit is mainly South
Asian.](dissimilarities_files/figure-html/nystrom-maps-1.png)

The correlation between the distances of the pairs of countries on the
two grids measures how far the two maps agree.

``` r

grid_distances <- function(map) dist(map$model$grid$pts[map$unit, ])
agreement <- cor(
  c(grid_distances(nystrom_maps$relational)),
  c(grid_distances(nystrom_maps[[2]]))
)
agreement
#> [1] 0.9200871
```

The map of the approximation is nearly the relational map upside down,
which preserves the distances on the grid. The two maps agree on the
main structure: Europe and Central Asia on one side, sub-Saharan Africa
on the other, Latin America between them and the Middle East and North
Africa along an edge. They differ on the smaller regions, East Asia and
the Pacific and South Asia, whose countries are spread over the map. The
positions of the countries on the two maps correlate at 0.92, and at
about 0.97 with 100 landmarks.

For large data,
[`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md)
takes the matrix of the dissimilarities between the landmarks, in rows,
and all the observations, in columns, with the indices of the landmarks.
The 53940 diamonds of ggplot2 are described by four numerical variables
and three ordered factors, which Gower’s dissimilarity compares
together: the absolute difference of two values (or of the ranks of two
levels), divided by the range of the variable, averaged over the
variables. The matrix of all their dissimilarities would hold
1,454,734,830 values; `gower_to_landmarks()` computes those to 100
landmarks drawn at random. `rank` keeps the 10 leading coordinates.

``` r

gower_to_landmarks <- function(data, landmarks) {
  total <- 0
  for (x in data) {
    if (is.factor(x)) {
      x <- as.integer(x)
    }
    total <- total + abs(outer(x[landmarks], x, "-")) / diff(range(x))
  }
  total / length(data)
}
gems <- as.data.frame(
  ggplot2::diamonds[c("carat", "cut", "color", "clarity", "depth", "price")]
)
landmarks <- sample(nrow(gems), 100)
gem_data <- nystrom_data(gower_to_landmarks(gems, landmarks), landmarks,
  type = "dissimilarities", rank = 10
)
gem_map <- fit(som_model(som_grid(10, 8, topology = "hexagonal")), gem_data)
gem_map
#> 
#> ── Self-organising map ──
#> 
#> • Nyström approximation of dissimilarities: 100 landmarks, 10 coordinates.
#> • Grid: hexagonal grid of 10 x 8 units, diameter 11.27.
#> • Training: batch algorithm, continuous annealing with 43 radii from 7.513 down
#> to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
```

The component planes of the map summarise the diamonds of each unit.

``` r

autoplot(gem_map,
  type = "components", data = gems,
  planes = ~ mean(carat) + mean(log10(price)) + main(cut) + main(clarity)
) &
  theme(legend.position = "bottom", legend.box = "vertical")
```

![Four hexagonal grids of 8 rows of 10 cells: the mean carat and the
mean logarithm of the price of the diamonds of each unit, each from its
minimum to its maximum, then the main cut and the main clarity, each
cell coloured by the main level, its area proportional to its share. Two
units on the left of the second and third rows from the bottom are
empty, in grey. The left half holds the light and cheap diamonds, about
half a carat; the weight and the price increase to the right, up to two
carats on the right edge. The ideal cut fills the upper left part and
the top right corner, the premium cut a band through the centre, the
very good and good cuts the bottom right part. The purest clarities, IF,
VVS1 and VVS2, are on the left edge; SI1 and SI2 fill the centre, VS1
and VS2 the
rest.](dissimilarities_files/figure-html/nystrom-diamond-planes-1.png)

The map orders the diamonds by their weight, from about half a carat on
the left to two carats on the right, their price following. The cut and
the clarity sort the light diamonds: those of the best cut on the top
left, and those of the purest clarities on the left edge.

## Several dissimilarities

The observations can be described by several dissimilarities, computed
for instance from different sources of data. Given a list of `"dist"`
objects, [`fit()`](https://generics.r-lib.org/reference/fit.html)
combines them into a single dissimilarity and fits the relational SOM of
this combination: \\ d^2(x_i, x_j) = \sum\_{m=1}^M \lambda_m d_m^2(x_i,
x_j). \\ When each \\d_m\\ is the Euclidean distance computed on a group
of variables, \\d\\ is the Euclidean distance on all the variables, each
weighted by its group (see the next section).

Without adaptive weights, the weights \\\lambda_m\\ are 1, and the
dissimilarities on the largest scales dominate the combination. With
`som_batch(adaptive = TRUE)`, the weights are adapted during the
training, as the weights of the variables of vector data (de Carvalho et
al., 2016; see
[`vignette("vectors", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/vectors.md)).
After each update of the prototypes, the weights minimise the energy of
the map under the constraint that their product is 1: \\ \lambda_m =
\frac{\left(\prod\_{l=1}^M S_l\right)^{1/M}}{S_m}, \qquad S_m =
\sum\_{i=1}^N \sum_u w_i K_r(\delta(c(i), u))\\ d_m^2(x_i, p_u). \\
\\S_m\\ is the dispersion of the dissimilarity \\m\\ within the
neighbourhoods of the map: \\d_m^2(x_i, p_u)\\ is given by the
relational formula with the squared dissimilarities \\d_m^2\\ alone.
Every dissimilarity then contributes the same amount \\\lambda_m S_m\\
to the energy. A dissimilarity receives a large weight when it varies
little within the neighbourhoods: the map therefore organises it well.

With adaptive weights, the map does not depend on the scales of the
dissimilarities. The weights start inversely proportional to the total
dispersions of the dissimilarities, half their weighted mean squares:
these are the weights of a map of a single unit. The initialisation uses
the combination with these weights, so that the dissimilarities start
standardised. Multiplying a dissimilarity by a constant then changes its
weight, not the map. The weights themselves still depend on the scales.

The multiple relational SOM of Olteanu and Villa-Vialaneix (2015)
combines the dissimilarities in the same way, with another constraint:
its weights sum to 1, and they are updated by projected gradient steps
during the online training. The constraint decides the weights, because
the energy is linear in them when the prototypes are fixed. Under a sum
of 1, its minimum puts all the weight on the dissimilarity of smallest
dispersion; Olteanu and Villa-Vialaneix take small gradient steps
instead. Under a product of 1, the minimum keeps every dissimilarity,
has a closed form and does not depend on the scales. yasomi implements
the product only, in the batch algorithm:
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md)
keeps the weights 1.

Here, the countries are described by their indicators, with the Gower
dissimilarity, and by their positions, with the great-circle distances
between their capitals. Neither is Euclidean: their spectra are clipped.
Each dissimilarity is then divided by its root mean square, so that both
have the same total dispersion. Their adaptive weights then compare the
shares of their dispersions left within the neighbourhoods of the map,
and the map with weights 1 gives them the same importance. The West Bank
and Gaza is left out: its capital has no coordinates in the data.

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
multiple_model <- som_model(som_grid(8, 6, topology = "hexagonal"))
mixed <- fit(
  update(multiple_model, algorithm = som_batch(adaptive = TRUE)),
  sources
)
mixed$dissimilarity_weights
#> indicators  geography 
#>  0.6542955  1.5283614
```

The weight of the geography is more than twice that of the indicators:
the share of its dispersion that the map leaves within its
neighbourhoods is less than half that of the indicators. The maps of
each source alone and of both with weights 1 show what the combination
does. The main region of the countries of each unit (`main()` in the
formula of the component planes) shows how each map arranges the world.

``` r

multiple_maps <- list(
  indicators = fit(multiple_model, sources$indicators),
  geography = fit(multiple_model, sources$geography),
  "both, weights 1" = fit(multiple_model, sources),
  "both, adaptive weights" = mixed
)
plot_maps <- function(planes, ...) {
  lapply(names(multiple_maps), function(name) {
    autoplot(multiple_maps[[name]],
      type = "components", planes = planes, data = located, ...
    ) +
      ggtitle(name)
  })
}
```

``` r

wrap_plots(plot_maps(~ main(region)), ncol = 2, guides = "collect") &
  labs(fill = "main region") &
  guides(fill = guide_legend(ncol = 2)) &
  theme(legend.position = "bottom", strip.text = element_blank())
```

![Four hexagonal grids of 6 rows of 8 cells, each cell coloured by the
main region of the countries of its unit, its area proportional to the
share of that region. On the map of the indicators, Europe and Central
Asia fill the top left corner, Latin America and the Caribbean are
scattered in the top rows, sub-Saharan Africa fills the right side and
the Middle East and North Africa the bottom row, East Asia and the
Pacific being scattered. On the map of the geography, the regions occupy
large areas: East Asia and the Pacific the top left corner, Europe and
Central Asia the centre, the Americas the top right corner, sub-Saharan
Africa the bottom left corner and the right side. On both maps of the
two sources, Europe and Central Asia fill the left side, North America
one unit and Latin America and the Caribbean the top centre, sub-Saharan
Africa the right side and East Asia and the Pacific most of the bottom
row; with the adaptive weights, the Middle East and North Africa form a
group in the centre, and South Asia two units of the fifth
row.](dissimilarities_files/figure-html/multiple-regions-1.png)

The geography alone gathers the regions in large areas, which the
indicators alone break up, except for Europe and sub-Saharan Africa.
Both sources together keep most regions together, and the adaptive
weights, which favour the geography, gather the Middle East and North
Africa and South Asia more than the weights 1. The mean logarithm of the
GDP per capita of the countries of each unit shows what the indicators
bring.

``` r

gdp_plots <- plot_maps(~ log(gdp_per_capita), common_scale = TRUE)
wrap_plots(share_scales(gdp_plots), ncol = 2, guides = "collect") &
  labs(fill = "GDP per capita\n(logarithm)") &
  theme(legend.position = "bottom", strip.text = element_blank())
```

![Four hexagonal grids of 6 rows of 8 cells, coloured by the mean
logarithm of the GDP per capita of the countries of each unit, on a
common scale, empty units in grey. On the map of the indicators, it
decreases from the left side to the right side. On the map of the
geography, it follows no such order, the richest units being in the
centre. On both maps of the two sources, it decreases from the left side
to the right side, as on the map of the
indicators.](dissimilarities_files/figure-html/multiple-gdp-1.png)

The combined maps order the countries from the richest, on the left, to
the poorest, on the right, as the indicators do, within the regions
given by the geography.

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
distances and the kernel SOM of the linear kernel give the same map as
the SOM of the vectors (with `cut = 0`). The linear kernel is the matrix
of the inner products, `tcrossprod(X)`. The vector SOM is however much
faster, as the cost of the relational and kernel SOMs grows with the
square of the number of observations.

The same holds for several dissimilarities. When each is the Euclidean
distance computed on a group of variables, the map of the list with
adaptive weights is the map of the vectors with the adaptive weights of
the groups (with `cut = 0`). Here, the indicators of the countries
observed completely form three groups:

``` r

observed <- scale(na.omit(profiles))
groups <- list(
  population = c(
    "life_expectancy", "fertility", "infant_mortality",
    "adolescent_fertility", "over_65", "population_growth", "urban"
  ),
  economy = c(
    "gdp_per_capita", "agriculture", "trade", "secondary_enrolment",
    "internet", "electricity", "drinking_water", "health_expenditure",
    "female_labour"
  ),
  environment = c("co2_per_capita", "renewable_energy", "forest")
)
group_model <- som_model(som_grid(6, 5, topology = "hexagonal"))
by_dissimilarity <- fit(
  update(group_model, algorithm = som_batch(adaptive = TRUE)),
  lapply(groups, function(group) dist(observed[, group]))
)
group_of <- rep(names(groups), lengths(groups))
by_variable <- fit(
  update(group_model,
    algorithm = som_batch(adaptive = som_adaptive(group_of), cut = 0)
  ),
  observed[, unlist(groups)]
)
identical(by_dissimilarity$unit, by_variable$unit)
#> [1] TRUE
by_dissimilarity$dissimilarity_weights
#>  population     economy environment 
#>   0.9003238   0.4569841   2.4305252
```

## Displays and quality measures

The relational and kernel maps have the displays of yasomi that do not
need the prototypes as vectors: the hit map, the u-matrix, the
multidimensional scaling of the prototypes (`type = "mds"`), the labels
of the observations, and the glyphs of values given for each unit or for
each observation (the `values` argument of
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)).
The component planes and the projection of the map need vector data. The
quality measures are available for all the maps:
[`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md),
[`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md),
[`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md),
[`som_energy()`](https://fabrice-rossi.github.io/yasomi/reference/som_energy.md),
and those of the topology preservation (see
[`vignette("quality", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/quality.md)).

The displays built on the distances between the prototypes
([`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md))
use the geometry in which the map was trained. These are the u-matrix,
the multidimensional scaling and the super-clusters. With the notations
of the relational SOM above, the squared distance between the prototypes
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

de Carvalho, F. A. T., Bertrand, P. and Simões, E. C. (2016) Batch SOM
algorithms for interval-valued data with automatic weighting of the
variables, *Neurocomputing*, 182, 66–81.

de Silva, V. and Tenenbaum, J. B. (2004) *Sparse multidimensional
scaling using landmark points*, technical report, Stanford University.

Gower, J. C. (1971) A general coefficient of similarity and some of its
properties, *Biometrics*, 27(4), 857–871.

Hammer, B. and Hasenfuss, A. (2010) Topographic mapping of large
dissimilarity data sets, *Neural Computation*, 22(9), 2229–2284.

Kim, J. and Scott, C. D. (2012) Robust kernel density estimation,
*Journal of Machine Learning Research*, 13, 2529–2565.

Kohonen, T. and Somervuo, P. (1998) Self-organizing maps of symbol
strings, *Neurocomputing*, 21(1–3), 19–30.

Kohonen, T. and Somervuo, P. (2002) How to make large self-organizing
maps for nonvectorial data, *Neural Networks*, 15(8–9), 945–952.

Oglic, D. and Gärtner, T. (2017) Nyström method with kernel k-means++
samples as landmarks, *Proceedings of the 34th International Conference
on Machine Learning*, PMLR 70, 2652–2660.

Olteanu, M. and Villa-Vialaneix, N. (2015) On-line relational and
multiple relational SOM, *Neurocomputing*, 147, 15–30.

Platt, J. C. (2005) FastMap, MetricMap, and Landmark MDS are all Nyström
algorithms, *Proceedings of the Tenth International Workshop on
Artificial Intelligence and Statistics*, PMLR R5, 261–268.

Rossi, F. (2014) How many dissimilarity/kernel self organizing map
variants do we need?, in: T. Villmann, F.-M. Schleif, M. Kaden and M.
Lange (eds.), *Advances in Self-Organizing Maps and Learning Vector
Quantization (WSOM 2014)*, vol. 295 of Advances in Intelligent Systems
and Computing, Springer, pp. 3–23.

Schleif, F.-M. and Tino, P. (2015) Indefinite proximity learning: a
review, *Neural Computation*, 27(10), 2039–2096.

Williams, C. K. I. and Seeger, M. (2001) Using the Nyström method to
speed up kernel machines, *Advances in Neural Information Processing
Systems 13*, 682–688.
