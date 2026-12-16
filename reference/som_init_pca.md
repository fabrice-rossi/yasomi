# Initialisations of the prototypes of a self-organising map

These functions give the method that initialises the prototypes of a
self-organising map, for the `init` argument of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md).
The prototypes are computed by
[`fit()`](https://generics.r-lib.org/reference/fit.html), or by
`initial_prototypes()` outside a fit.

## Usage

``` r
som_init_pca()

som_init_random(method = c("observations", "partition", "uniform"))

som_init_given(prototypes)

initial_prototypes(init, data, grid, weights = NULL)
```

## Arguments

- method:

  the random initialisation method, `"observations"` (default),
  `"partition"` or `"uniform"` (see Details).

- prototypes:

  a matrix of prototypes, one per row, or a fitted map, whose prototypes
  are used.

- init:

  an initialisation, given by `som_init_pca()`, `som_init_random()` or
  `som_init_given()`.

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

`som_init_pca()`, `som_init_random()` and `som_init_given()` return an
initialisation, an object of class `"som_init"`.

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
enough principal axes of positive variance (four for a torus, three for
a cylinder, two for a ring) get the layout of the sheet. The units of a
sphere (see
[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md))
are laid on the ellipsoid of the first three principal axes, within two
standard deviations of the centre along each of them, its poles on the
third axis; a missing axis (in data of one or two variables) flattens
the ellipsoid.

`som_init_random()` draws the prototypes at random, with one of three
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

`som_init_given()` uses given prototypes: a matrix with one row per unit
of the prior structure, or the prototypes of a fitted map (for instance
to resume a training). For vector data, the prototypes are vectors with
one value per variable; for dissimilarities and kernels, they are given
by their coefficients over the observations, one column per observation
(see [`fit()`](https://generics.r-lib.org/reference/fit.html)).

## See also

Other SOM fitting:
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md),
[`fit.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md),
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md),
[`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md),
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md),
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
```
