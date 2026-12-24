# Initialisations of the prototypes of a self-organising map

These functions give the method that initialises the prototypes of a
self-organising map, for the `init` argument of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md).
The prototypes are computed by
[`fit()`](https://generics.r-lib.org/reference/fit.html), or by
`initial_prototypes()` outside a fit.

## Usage

``` r
som_init_pca(method = c("auto", "exact", "randomised"))

som_init_random(
  method = c("observations", "partition", "uniform", "kmeans++"),
  candidates = 1,
  cap = 0
)

som_init_given(prototypes)

som_init_layout(layout, neighbours = 10)

initial_prototypes(init, data, grid, weights = NULL)
```

## Arguments

- method:

  for `som_init_pca()`, the computation of the principal axes, `"auto"`
  (default), `"exact"` or `"randomised"`; for `som_init_random()`, the
  random initialisation method, `"observations"` (default),
  `"partition"`, `"uniform"` or `"kmeans++"` (see Details).

- candidates:

  for `"kmeans++"`, the number of observations drawn at each step: 1
  (default) for the original algorithm, more for the greedy variant (see
  Details).

- cap:

  for `"kmeans++"`, the share of the largest squared distances that are
  capped, between 0 (default, none) and 1 (see Details).

- prototypes:

  a matrix of prototypes, one per row, or a fitted map or k-means
  clustering, whose prototypes are used.

- layout:

  the coordinates of the observations in the plane, a numeric matrix or
  data frame with two columns and one row per observation, without
  missing values.

- neighbours:

  the number of observations whose mean starts each unit (10 by
  default).

- init:

  an initialisation, given by `som_init_pca()`, `som_init_random()`,
  `som_init_given()` or `som_init_layout()`.

- data:

  the data: a numeric matrix or data frame, a `"dist"` object or a
  kernel matrix (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)).

- grid:

  the prior structure of the map (see
  [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)).

- weights:

  optional weights of the observations.

## Value

`som_init_pca()`, `som_init_random()`, `som_init_given()` and
`som_init_layout()` return an initialisation, an object of class
`"som_init"`.

`initial_prototypes()` returns the initial prototypes, a matrix with one
row per unit of `grid`: vectors for vector data, coefficients over the
observations for dissimilarities and kernels.

## Details

`som_init_pca()` positions the prototypes regularly, according to the
prior structure, in the plane spanned by the first two principal axes of
the data. For vector data, they are given by a principal component
analysis; for dissimilarities, by a classical multidimensional scaling;
for a kernel, by a kernel principal component analysis. The three are
weighted by the weights of the observations: the mean, the variances and
the covariances are weighted, with the total weight as denominator, so
that unit weights give the same prototypes as no weights and integer
weights the same prototypes as replicated observations. They are
equivalent when the dissimilarities are the Euclidean distances between
the vectors and the kernel is their inner product. The first principal
axis goes along the longest side of the grid, within two standard
deviations of the centre of the data, and the second one along the other
side. The sign of a principal axis is arbitrary: each axis is oriented
so that the observation farthest from the centre along it has a positive
coordinate, which makes the initialisation independent of the platform
(of the linear algebra library). A grid with a single row or column is
centred on the second axis, and the grid of data with a single principal
axis (such as data of one variable) is laid along this axis.

A cylinder or a torus (see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md))
cannot be laid in a plane without tearing it apart. The units of a torus
are laid regularly on a flat torus, the product of two ellipses, each
within two standard deviations of the centre of the data along its axes:
the ellipse of the longest side of the grid is in the plane of the first
two principal axes, that of the other side in the plane of the next two.
The units of a cylinder are laid regularly on an elliptic cylinder, the
product of an ellipse (the side that wraps) and a segment (the other
side), within two standard deviations of the centre. Data that turn
around a circle have two principal axes of about the same standard
deviation: the ellipse is in the plane of the first two principal axes
or of the second and third ones, whichever have the closest standard
deviations, and the segment along the remaining one of the first three
axes. A ring is laid on the ellipse of the first two axes. Data without
enough principal axes of positive variance get the layout of the sheet:
a torus needs four, a cylinder three and a ring two. The units of a
sphere (see
[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md))
are laid on the ellipsoid of the first three principal axes, within two
standard deviations of the centre along each of them, its poles on the
third axis; a missing axis (in data of one or two variables) flattens
the ellipsoid.

The exact principal axes need the eigendecomposition of a matrix whose
size is the number of variables for vector data, and the number of
observations for dissimilarities and kernels: its cost grows as the cube
of that size, about 1 s for 2000 observations and half a minute for
8000. `method = "randomised"` computes only the axes that the grid needs
(two for a sheet or a ring, three for a cylinder or a sphere, four for a
torus) by the randomised subspace iteration of Halko, Martinsson and
Tropp (2011): the matrix is multiplied by random directions (ten more
than the axes needed), four more times by the result, and the axes are
those of the matrix restricted to the subspace found. Its cost grows as
the square of the size only (as the product of the numbers of
observations and of variables for vector data). Its axes are within
\\10^{-4}\\ radian of the exact ones on the countries, whose second and
third principal axes have close variances (0.43 and 0.40 times the first
one): such axes converge the most slowly. The random directions are
drawn from a fixed seed, without changing the random numbers of the
session: the initialisation is deterministic. For a kernel, the
randomised method does not check that the matrix is positive
semi-definite, which needs its whole spectrum. By default,
`method = "auto"` computes the exact axes when the matrix has at most
2000 rows, and the randomised ones beyond.

`som_init_random()` draws the prototypes at random, with one of four
methods:

- `"observations"` (default): a random subset of the observations (drawn
  with replacement when the grid is larger than the data set). When
  there are weights, the probability of choosing an observation is
  proportional to its weight.

- `"partition"`: a random partition of the observations into balanced
  clusters, whose centres of mass are the prototypes. The weights
  balance the clusters: the clusters have approximately equal total
  weights.

- `"uniform"`: for vector data, points drawn uniformly in the hypercube
  spanned by the observations (the weights do not change this
  hypercube). For dissimilarities and kernels, random convex
  combinations of the observations, in which the weights give the prior
  importance of the observations: if the first observation has weight 2
  and the second weight 1, the coefficient of the first observation is
  on average twice that of the second.

- `"kmeans++"`: the seeding of k-means++ (Arthur and Vassilvitskii,
  2007), spread over the data. The first prototype is an observation
  drawn at random. Each next one is an observation drawn with a
  probability proportional to its squared distance to the closest
  prototype already drawn (times its weight, when there are weights).
  With `candidates` greater than 1, each step draws that many
  observations and keeps the one that lowers most the sum of the squared
  distances of the observations to their closest prototypes: the greedy
  variant of scikit-learn, whose default is \\2 + \lfloor \log k
  \rfloor\\ candidates for \\k\\ prototypes. It is the default
  initialisation of
  [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md).
  Its prototypes are observations placed on the grid in a random order:
  a map is better started by the PCA.

  k-means++ draws the outliers, which are far from the other
  observations. With `cap`, the squared distances are capped at their
  quantile of order `1 - cap` at each step, so that the farthest
  observations are drawn no more often than the others: a simpler form
  of the thresholded seeding of Bhaskara, Vadgama and Xu (2019), which
  needs the number of outliers. `cap` should be at least the share of
  the outliers; with `cap = 0.2`, the seeding is as spread as k-means++
  on data without outliers. It is the default of a k-means with robust
  updates.

`som_init_given()` uses given prototypes: a matrix with one row per unit
of the prior structure, or the prototypes of a fitted map (for instance
to resume a training). For vector data, the prototypes are vectors with
one value per variable; for dissimilarities and kernels, they are given
by their coefficients over the observations, one column per observation
(see [`fit()`](https://generics.r-lib.org/reference/fit.html)).

`som_init_layout()` starts the map from a layout of the observations in
the plane computed beforehand, by UMAP, t-SNE, multidimensional scaling
or the positions of the observations on another map: a layout already
organised at the large scale, which the training then refines. The
layout is turned onto its principal axes (weighted by the weights of the
observations, and oriented as those of `som_init_pca()`), the first one
along the longest side of the grid, and each axis is stretched linearly
onto the extent of the grid, which changes the aspect ratio of the
layout. Each unit then starts from the weighted mean of the `neighbours`
observations closest to it in that plane, among those of positive weight
(ties broken by the order of the observations): a vector for vector
data, a convex combination of the observations for dissimilarities and
kernels. The units in the empty regions of the layout, between its
groups, get the means of the observations at their edges, and form the
ridges of the u-matrix. The layout has one row per observation of the
data given to [`fit()`](https://generics.r-lib.org/reference/fit.html),
in the same order; for a contingency table (see
[`fit()`](https://generics.r-lib.org/reference/fit.html)), one row per
row of the table, then one per column. A planar layout suits a sheet: on
a cylinder or a torus, it is laid on the rectangle of the grid, whose
edges are glued, and a sphere is not supported. The map starts
organised: train it from a smaller radius than the default, for instance
a tenth of the diameter of the grid, with fewer steps (`max_radius` and
`steps` of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)).

## References

Arthur, D. and Vassilvitskii, S. (2007) k-means++: the advantages of
careful seeding, in: *Proceedings of the 18th Annual ACM-SIAM Symposium
on Discrete Algorithms (SODA 2007)*, pp. 1027–1035.

Bhaskara, A., Vadgama, S. and Xu, H. (2019) Greedy sampling for
approximate clustering in the presence of outliers, in: *Advances in
Neural Information Processing Systems 32 (NeurIPS 2019)*, pp.
11148–11157.

Halko, N., Martinsson, P. G. and Tropp, J. A. (2011) Finding structure
with randomness: probabilistic algorithms for constructing approximate
matrix decompositions, *SIAM Review*, 53(2), 217–288.

## See also

Other SOM fitting:
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md),
[`fit.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md),
[`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md),
[`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md),
[`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md),
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md),
[`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md),
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md),
[`som_robust()`](https://fabrice-rossi.github.io/yasomi/reference/som_robust.md),
[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md),
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md),
[`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md),
[`update.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/update.som_model.md)

## Examples

``` r
X <- cbind(rnorm(500), rnorm(500))
grid <- som_grid(7, 7)
proto <- initial_prototypes(som_init_pca(), X, grid)
plot(X,
  pch = "+", col = "red", xlim = range(X[, 1], proto[, 1]),
  ylim = range(X[, 2], proto[, 2])
)
points(proto, pch = 20)


# centres of mass of a random partition
proto <- initial_prototypes(som_init_random("partition"), X, grid)

# a model initialised randomly
model <- som_model(grid, init = som_init_random())

# the principal axes computed by the randomised method, for large
# dissimilarity or kernel data
model <- som_model(grid, init = som_init_pca("randomised"))

# a map of the countries started from a layout of them in the plane,
# here by multidimensional scaling of their Manhattan distances, and
# trained from a smaller radius
X <- scale(na.omit(countries[, 8:26]))
layout <- cmdscale(dist(X, method = "manhattan"))
large <- som_grid(20, 12, topology = "hexagonal")
started <- som_model(large,
  init = som_init_layout(layout), max_radius = 3, min_radius = 1
)
fit(started, X)
#> 
#> ── Self-organising map ──
#> 
#> • Grid: hexagonal grid of 20 x 12 units, diameter 21.7.
#> • Training: batch algorithm, continuous annealing with 20 radii from 2 down to
#> 1.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
```
