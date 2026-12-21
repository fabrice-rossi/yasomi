# Co-ranking of the data and of a self-organising map or a projection

`co_ranking()` compares the neighbourhoods of the points in the data
space and on a fitted self-organising map, seen as a projection of the
data onto the prior structure, by the co-ranking matrix of Lee and
Verleysen (2009, 2010): the points are the observations placed at their
units, or the prototypes. Its curves measure how well the map preserves
the neighbourhoods of `K` points, for all `K`. It measures any other
projection of the observations the same way, from their coordinates.

## Usage

``` r
co_ranking(object, ...)

# S3 method for class 'som_fit'
co_ranking(
  object,
  level = c("observations", "prototypes"),
  keep_matrix = FALSE,
  new_data = NULL,
  ...
)

# Default S3 method
co_ranking(object, data, keep_matrix = FALSE, ...)
```

## Arguments

- object:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)), which must
  have kept its training data (`keep_data = TRUE`, the default) with
  `level = "observations"`; or a projection of the observations of
  `data`, in the same order: their coordinates, a numeric matrix or data
  frame with one row per observation (or a numeric vector), or a
  `"dist"` object of their distances in the projection.

- ...:

  for a fitted map, `new_data_norms` for a kernel map with `new_data`
  (see
  [predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)),
  nothing otherwise; nothing for a projection.

- level:

  for a fitted map, the points whose neighbourhoods are compared,
  `"observations"` (default), the training observations placed at their
  units, or `"prototypes"`, the prototypes placed at their units.

- keep_matrix:

  whether to keep the expected co-ranking matrix, of size \\(N - 1)^2\\
  (\\N^2\\ with `new_data`; `FALSE` by default: the curves are computed
  without it).

- new_data:

  for a fitted map, optional new observations, represented as for
  [predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md),
  whose neighbourhoods among the training observations are compared (see
  Details), with `level = "observations"`.

- data:

  for a projection, the observations: a numeric matrix or data frame, a
  `"dist"` object of their dissimilarities or a kernel matrix (see
  [`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)),
  without missing values.

## Value

An object of class `"som_co_ranking"`, a list with components:

- `curves`: a data frame with columns `k`, from 1 to the number of
  candidate neighbours (\\N - 1\\, or \\N\\ with `new_data`), `q_nx`,
  `lcmc`, `b_nx` and `r_nx` (`NA` for the largest `k`);

- `level` (`"new observations"` with `new_data`, `"observations"` for a
  projection) and `size`, the number of points (of new observations with
  `new_data`);

- `projection`: whether the points were placed by a projection rather
  than by a map;

- `matrix`: the expected co-ranking matrix, its rows indexed by the
  ranks in the data space and its columns by the ranks on the map, or
  `NULL`.

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives the
curves, [`glance()`](https://generics.r-lib.org/reference/glance.html)
their summaries,
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
([`autoplot.som_co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_co_ranking.md))
displays them or the matrix.

## Details

Let \\\rho\_{ij}\\ be the rank of the point \\j\\ among the neighbours
of the point \\i\\ in the data space, and \\r\_{ij}\\ its rank on the
map, from 1 to \\N - 1\\ for \\N\\ points. The co-ranking matrix \\Q\\
counts the pairs of points by their two ranks: \\Q\_{kl}\\ is the number
of pairs \\(i, j)\\ with \\\rho\_{ij} = k\\ and \\r\_{ij} = l\\. A pair
brought closer by the map (\\r\_{ij} \< \rho\_{ij}\\) is an *intrusion*,
below the diagonal of \\Q\\; a pair taken apart (\\r\_{ij} \>
\rho\_{ij}\\) is an *extrusion*, above it. For each size \\K\\ of the
neighbourhoods:

- \\Q\_{NX}(K)\\ is the mean proportion of the \\K\\ nearest neighbours
  of a point in the data space that are among its \\K\\ nearest
  neighbours on the map: the sum of the first \\K\\ rows and columns of
  \\Q\\ divided by \\KN\\;

- \\LCMC(K) = Q\_{NX}(K) - K / (N - 1)\\ subtracts the mean overlap of a
  random projection: it is the local continuity meta-criterion of Chen
  and Buja (2009);

- \\R\_{NX}(K) = ((N - 1) Q\_{NX}(K) - K) / (N - 1 - K)\\ rescales it,
  from 0 for a random projection to 1 for a perfect one (Lee,
  Peluffo-Ordóñez and Verleysen, 2015), for \\K \< N - 1\\;

- \\B\_{NX}(K)\\ is the number of extrusions minus the number of
  intrusions among the pairs of the first \\K\\ rows and columns,
  divided by \\KN\\: positive when the map brings together points far
  apart in the data (it is folded or crushes the data), whose intrusions
  into the neighbourhoods push the close points down the ranks, negative
  when it takes apart close points (it tears the data).

The ranks in the data space come from the distances between the
observations (the Euclidean distances for vector data, the
dissimilarities for a relational map, the distances in the feature space
for a kernel map) or from the distances between the prototypes
([`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md));
their ties are broken by the order of the points, as in Lee and
Verleysen (2009). The ranks on the map come from the distances between
the units in the prior structure, which have many ties: the observations
of a unit are at the same place, and so are the units at the same
distance of a unit. The curves are their expected values when these ties
are broken at random, all the orders being equally likely. They are
computed exactly (the curves are linear in \\Q\\); `keep_matrix = TRUE`
keeps the expected co-ranking matrix. The trustworthiness and the
continuity of
[`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md)
are weighted sums of the blocks of the same matrix outside the first
\\K\\ rows and columns.

With `level = "observations"`, the neighbours of an observation in its
own unit tie on the map: \\R\_{NX}(K)\\ for small \\K\\ mostly measures
whether the neighbours of an observation in the data share its unit,
that is the quantisation of the data, and for large \\K\\ the
organisation of the map. With `level = "prototypes"`, the curves assess
the organisation of the prototypes alone, all the units counting, those
without observations included.

With `new_data`, the points are new observations, placed at their best
matching units (see
[predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)),
and their neighbours are the training observations, which the map must
have kept (except a relational map, given the dissimilarities between
the training and the new observations): the curves measure how well the
map places new data among its training data, as the out-of-sample errors
of
[`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md).
Each new observation ranks the \\N\\ training observations, from 1 to
\\N\\: the formulas above hold with \\N\\ candidate neighbours instead
of \\N - 1\\, and the number of new observations instead of \\N\\ in
\\Q\_{NX}(K)\\ and \\B\_{NX}(K)\\. The missing values of new vectors are
completed by the prototypes of their units, as those of the training
observations.

Any projection of the observations is measured the same way, so that a
map and the projections it is compared with get the same measures. The
projection can be made by a principal component analysis,
multidimensional scaling, t-SNE, UMAP or another map. `object` gives the
coordinates of the observations in the projection, or their distances
there, and `data` the observations. The ranks in the data space come
from the distances between the observations of `data` (Euclidean
distances, dissimilarities or distances in the feature space of a
kernel), with their ties broken by the order of the observations, and
the ranks in the projection from the Euclidean distances between their
coordinates, with their ties, rare in a continuous projection, handled
as those of a map. To compare a projection with a map, give the data the
map was fitted to, as the map sees them (scaled, with
`som_model(scaling = )`). A projection has no level, and no new data:
most projections have no model that places new points.

The curves are summarised (see
[`glance.som_co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/tidy.som_co_ranking.md))
by the area under \\R\_{NX}(K)\\ against \\\log K\\, the mean of
\\R\_{NX}(K)\\ with weights \\1/K\\, which favours the small
neighbourhoods (Lee, Peluffo-Ordóñez and Verleysen, 2015), by
\\K\_{max}\\, the size of the neighbourhoods where the \\LCMC\\ is the
largest, where the map does best compared with a random projection (Lee
and Verleysen, 2010), and by the mean of \\B\_{NX}(K)\\. The weights of
the observations are not used. The distances between all the pairs of
points are computed: their matrices take \\8 N^2\\ bytes each.

## References

Chen, L. and Buja, A. (2009) Local multidimensional scaling for
nonlinear dimension reduction, graph drawing, and proximity analysis,
*Journal of the American Statistical Association*, 104(485), 209–219.

Lee, J. A. and Verleysen, M. (2009) Quality assessment of dimensionality
reduction: rank-based criteria, *Neurocomputing*, 72(7–9), 1431–1443.

Lee, J. A. and Verleysen, M. (2010) Scale-independent quality criteria
for dimensionality reduction, *Pattern Recognition Letters*, 31,
2248–2257.

Lee, J. A., Peluffo-Ordóñez, D. H. and Verleysen, M. (2015) Multi-scale
similarities in stochastic neighbour embedding: reducing dimensionality
while preserving both local and global structure, *Neurocomputing*, 169,
246–261.

## See also

Other topology preservation measures:
[`connectivity()`](https://fabrice-rossi.github.io/yasomi/reference/connectivity.md),
[`topographic_function()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_function.md),
[`topographic_product()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_product.md),
[`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md)

## Examples

``` r
X <- scale(na.omit(countries[, 8:26]))
grid <- som_grid(8, 6, topology = "hexagonal")
map <- fit(som_model(grid, min_radius = 1), X)
ranks <- co_ranking(map)
ranks
#> 
#> ── Co-ranking of the data and of a self-organising map ──
#> 
#> • 121 observations.
#> • Area under R_NX(K) against log K: 0.401.
#> • Largest LCMC: 0.4649, for neighbourhoods of 20 observations.
#> • Mean B_NX(K): 0.03931 (intrusive).
head(tidy(ranks))
#>   k      q_nx      lcmc       b_nx      r_nx
#> 1 1 0.1638933 0.1555600 0.00000000 0.1568672
#> 2 2 0.2627044 0.2460377 0.01437485 0.2502078
#> 3 3 0.3307308 0.3057308 0.03450688 0.3135700
#> 4 4 0.3724641 0.3391308 0.01326900 0.3508249
#> 5 5 0.3943542 0.3526876 0.00589709 0.3680218
#> 6 6 0.4138464 0.3638464 0.01142637 0.3829962

# the organisation of the prototypes alone
glance(co_ranking(map, level = "prototypes"))
#>        level size       auc k_max  mean_b_nx
#> 1 prototypes   48 0.5361801     6 0.02291254

# new observations, among the training ones
train <- seq(1, nrow(X), by = 2)
half <- fit(som_model(grid, min_radius = 1), X[train, ])
glance(co_ranking(half, new_data = X[-train, ]))
#>              level size       auc k_max  mean_b_nx
#> 1 new observations   60 0.4927344     9 0.02244461

# the prototypes of a map trained with a final radius of 0 are less
# organised
glance(co_ranking(fit(som_model(grid), X), level = "prototypes"))
#>        level size       auc k_max  mean_b_nx
#> 1 prototypes   48 0.4434215     6 0.01753798

# the map against the first two principal components
components <- prcomp(X)$x[, 1:2]
rbind(map = glance(ranks), pca = glance(co_ranking(components, X)))
#>            level size       auc k_max  mean_b_nx
#> map observations  121 0.4009950    20 0.03930521
#> pca observations  121 0.4702946    30 0.14000002
ggplot2::autoplot(ranks)


# the curves of both
curves <- rbind(
  cbind(tidy(ranks), projection = "map"),
  cbind(tidy(co_ranking(components, X)), projection = "PCA")
)
ggplot2::ggplot(curves, ggplot2::aes(k, r_nx, colour = projection)) +
  ggplot2::geom_line(na.rm = TRUE) +
  ggplot2::scale_x_log10()
```
