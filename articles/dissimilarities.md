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
relational SOM and a `"kernel_matrix"` object for the kernel SOM. The
specification of the map is the same as for vector data (see
[`vignette("yasomi", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md)
and
[`vignette("grids", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/grids.md)).

``` r

library(yasomi)
library(ggplot2)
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
and from the same initial prototypes: the initialisations by principal
component analysis can orient the principal components differently,
which gives the same map up to a symmetry of the grid).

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
#> • Neighbourhood: gaussian kernel, not normalised, single assignment rule.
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
#> [1] "Gibraltar" "Lisbon"    "Madrid"   
#> 
#> $`2`
#> [1] "Barcelona"  "Marseilles"
#> 
#> $`3`
#> [1] "Geneva" "Milan" 
#> 
#> $`4`
#> [1] "Athens" "Rome"  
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
#> [1] "Cherbourg" "Paris"    
#> 
#> $`10`
#> [1] "Brussels" "Calais"  
#> 
#> $`11`
#> [1] "Cologne"         "Hook of Holland"
#> 
#> $`12`
#> [1] "Copenhagen" "Hamburg"    "Stockholm"
```

The displays that do not need the prototypes as vectors are available
for relational maps. The displays of the cells of the grid can also be
completed with ggplot2 layers, here with the names of the cities of each
unit placed at the positions of the units (the `pts` component of the
grid).

``` r

city_names <- vapply(
  seq_len(grid$size),
  function(u) paste(labels(eurodist)[cities$unit == u], collapse = "\n"),
  character(1)
)
autoplot(grid) +
  geom_text(
    aes(x, y, label = label),
    data = data.frame(grid$pts, label = city_names),
    size = 3, inherit.aes = FALSE
  )
```

![A hexagonal grid of 3 rows of 4 cells, with the names of the cities of
each unit. Top row: Gibraltar, Lisbon and Madrid; Barcelona and
Marseilles; Geneva and Milan; Athens and Rome. Middle row: an empty
cell; Lyons; Munich; Vienna. Bottom row: Cherbourg and Paris; Brussels
and Calais; Cologne and Hook of Holland; Copenhagen, Hamburg and
Stockholm.](dissimilarities_files/figure-html/cities-map-1.png)

The map reproduces roughly the geography of Europe, with the south on
the top row and the north on the bottom row, the west on the left and
the east on the right. The u-matrix of the map shows the mean distance
(in km) between the prototype of each unit and those of its neighbours.

``` r

autoplot(cities, type = "u_matrix")
```

![The hexagonal grid of 3 rows of 4 cells, coloured from dark purple,
for a mean distance of 520 km between neighbouring prototypes, to
yellow, for 1640 km. The top right cell, Athens and Rome, is yellow; the
cells of Gibraltar, Lisbon and Madrid, of Vienna, and of Copenhagen,
Hamburg and Stockholm are green; the other cells, in the centre and on
the bottom left, are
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
#> [1] "Gibraltar" "Madrid"   
#> 
#> $`2`
#> [1] "Barcelona"  "Marseilles"
#> 
#> $`3`
#> [1] "Geneva" "Lyons"  "Milan" 
#> 
#> $`4`
#> [1] "Rome"
#> 
#> $`7`
#> [1] "Munich"
#> 
#> $`8`
#> [1] "Athens"
#> 
#> $`9`
#> [1] "Calais"    "Cherbourg" "Paris"    
#> 
#> $`10`
#> [1] "Brussels"        "Cologne"         "Hook of Holland"
#> 
#> $`11`
#> [1] "Copenhagen" "Hamburg"
predict(map, distances[known, new])
#>   .unit .distance
#> 1     1  580.3956
#> 2    11  797.4179
#> 3     7  452.1497
```

Lisbon goes to the unit of Gibraltar and Madrid, Stockholm to the unit
of Copenhagen and Hamburg and Vienna to the unit of Munich.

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
#> • Neighbourhood: gaussian kernel, not normalised, single assignment rule.
species <- iris$Species
autoplot(kernel_map, type = "data", values = species)
```

![A hexagonal grid of 8 by 8 cells with, in each non-empty cell, bars of
the numbers of setosa (red), versicolor (green) and virginica (blue)
irises of the unit. The setosa irises are in the two left columns, the
versicolor irises in the top right part of the grid and the virginica
irises in its bottom right part, a few units of the middle having both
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
#> 1    33 0.2059299
#> 2    48 0.4667406
#> 3    64 0.2888914
```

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
vectors (with `cut = 0`, up to a symmetry of the grid). The vector SOM
is however much faster, as the cost of the relational and kernel SOMs
grows with the square of the number of observations.

## Displays and quality measures

The relational and kernel maps have the displays of yasomi that do not
need the prototypes as vectors: the hit map, the u-matrix, and the
glyphs of values given for each unit or for each observation (the
`values` argument of
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)).
The component planes and the projection of the map need vector data. The
distances between the prototypes
([`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md))
are computed by the relational formula or with the kernel, and the
quality measures,
[`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md)
and
[`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md),
are available for all the maps; like the training, they replace negative
squared distances by zero with a warning.

## References

Boulet, R., Jouve, B., Rossi, F. and Villa, N. (2008) Batch kernel SOM
and related Laplacian methods for social network analysis,
*Neurocomputing*, 71(7–9), 1257–1273.

Hammer, B. and Hasenfuss, A. (2010) Topographic mapping of large
dissimilarity data sets, *Neural Computation*, 22(9), 2229–2284.
