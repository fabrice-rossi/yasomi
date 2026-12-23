# Approximate dissimilarities or a kernel from landmarks (Nyström)

`nystrom_data()` approximates dissimilarity or kernel data from a subset
of the observations, the landmarks, by the Nyström method (Williams and
Seeger, 2001): each observation is given coordinates computed from its
dissimilarities (or kernel values) to the landmarks only.
[`fit()`](https://generics.r-lib.org/reference/fit.html) fits a map of
vector data to these coordinates, at the cost of the standard
self-organising map, linear in the number of observations, where the
relational and kernel maps cost the square of this number at each
iteration (Rossi, 2014).

## Usage

``` r
nystrom_data(
  data,
  landmarks = 500,
  method = c("kmeans++", "random"),
  type = NULL,
  spectrum = c("clip", "flip"),
  rank = NULL,
  tolerance = 0.001
)
```

## Arguments

- data:

  the data: a `"dist"` object, a kernel matrix (see
  [`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)),
  or a numeric matrix of the dissimilarities or of the kernel values
  between the landmarks (in rows) and all the observations (in columns),
  see Details.

- landmarks:

  the number of landmarks, or their indices among the observations.
  Indices are needed when `data` is a matrix of the landmarks. The
  number is at most the number of observations: all the observations as
  landmarks give the classical multidimensional scaling of the
  dissimilarities, or the kernel principal coordinates.

- method:

  how the landmarks are drawn: `"kmeans++"` (default) or `"random"`
  (uniformly, without replacement); ignored when the indices of the
  landmarks are given.

- type:

  the type of a matrix of the landmarks, `"dissimilarities"` or
  `"kernel"`; ignored for a `"dist"` object (dissimilarities) and a
  kernel matrix.

- spectrum:

  the handling of the negative eigenvalues, `"clip"` (default) or
  `"flip"` (see Details).

- rank:

  the number of coordinates kept, the leading ones; all the coordinates
  of positive eigenvalues (non-zero with `spectrum = "flip"`) above
  `tolerance` by default.

- tolerance:

  the smallest eigenvalue kept, relative to the largest one in absolute
  value (see Details): a number smaller than 1, 0.001 by default.
  Eigenvalues below \\10^{-10}\\ times the largest one are always
  dropped.

## Value

An object of class `"nystrom_data"`, a list with components

- `coordinates`: a matrix with one row per observation and one column
  per coordinate, named `axis_1`, `axis_2`, ...;

- `landmarks`: the indices of the landmarks among the observations
  (k-means++ draws fewer landmarks than asked when the data have fewer
  distinct observations);

- `eigenvalues`: all the eigenvalues of the matrix of the landmarks (see
  Details), in decreasing order, which show how much of the spectrum the
  coordinates keep or drop;

- `type`, `spectrum`, `tolerance`: the arguments;

- `projection`, `centre`: what computes the coordinates of new
  observations (internal).

## Details

For dissimilarities, the coordinates are those of landmark
multidimensional scaling (de Silva and Tenenbaum, 2004), the Nyström
approximation of classical multidimensional scaling (Platt, 2005). With
\\\Delta\\ the matrix of the squared dissimilarities between the
landmarks, \\\mu\\ the vector of its column means and \\U \Lambda U^T\\
the eigendecomposition of \\-\frac{1}{2} J \Delta J\\ (\\J\\ the
centring matrix), an observation whose squared dissimilarities to the
landmarks are \\\delta\\ has the coordinates \\-\frac{1}{2}
\|\Lambda\|^{-1/2} U^T (\delta - \mu)\\. The landmarks get the
coordinates of their classical multidimensional scaling, and Euclidean
distances between observations that span the same space as the landmarks
are recovered exactly.

For a kernel, the coordinates are \\\|\Lambda\|^{-1/2} U^T k\\, with \\U
\Lambda U^T\\ the eigendecomposition of the kernel matrix of the
landmarks and \\k\\ the values of the kernel between the observation and
the landmarks: the inner products of the coordinates approximate the
kernel by \\K\_{nm} K\_{mm}^{-1} K\_{mn}\\.

The coordinates are given along the eigenvectors, in decreasing order of
their eigenvalues (their absolute values with `spectrum = "flip"`): they
are approximate principal coordinates. Dissimilarities that are not
Euclidean, or a kernel that is not positive semi-definite, give negative
eigenvalues: `spectrum = "clip"` drops their eigenvectors, and
`spectrum = "flip"` keeps them with the absolute values of their
eigenvalues (see
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)).
Eigenvalues smaller than `tolerance` times the largest one, in absolute
value, are dropped as well, and `rank` keeps only the leading
coordinates. The coordinates of an observation that is not a landmark
are its projections on the eigenvectors divided by the square roots of
the eigenvalues: small eigenvalues amplify the part of its
dissimilarities that the landmarks do not explain, above all the part
that is not Euclidean, and fold the map. The default `tolerance` bounds
this amplification at about 30 times (the square root of 1000) that of
the first coordinate. A smaller `tolerance` keeps more coordinates, for
instance to recover the relational map exactly with all the observations
as landmarks.

The landmarks are drawn by the seeding of k-means++ (Arthur and
Vassilvitskii, 2007; Oglic and Gärtner, 2017): each one with a
probability proportional to its squared dissimilarity (or its squared
distance in the feature space of the kernel) to the closest landmark
already drawn, so that they spread over the data. They can also be drawn
uniformly (`method = "random"`), or given by their indices. Set the seed
of the random number generator of R with
[`set.seed()`](https://rdrr.io/r/base/Random.html) to reproduce the
landmarks.

For large data, the full matrix of the dissimilarities (or of the
kernel) is not needed: `data` can be the matrix of the dissimilarities
(or kernel values) between the landmarks, in rows, and all the
observations, in columns, `landmarks` giving then the indices of the
landmarks among the observations, so that `data[, landmarks]` is the
square matrix of the landmarks. The landmarks must then be chosen
beforehand, for instance at random.

A map fitted to the result has class `"som_nystrom"`, before those of a
map of vector data, whose variables are the coordinates.
[`predict()`](https://rdrr.io/r/stats/predict.html) and the quality
measures take as new data the dissimilarities (or the kernel values)
between the landmarks, in rows, and the new observations, in columns, as
for a relational map. The quality measures, the distances between the
prototypes and the displays are computed from the approximated
dissimilarities.

## References

Arthur, D. and Vassilvitskii, S. (2007) k-means++: the advantages of
careful seeding, *Proceedings of the Eighteenth Annual ACM-SIAM
Symposium on Discrete Algorithms (SODA '07)*, 1027–1035.

de Silva, V. and Tenenbaum, J. B. (2004) *Sparse multidimensional
scaling using landmark points*, technical report, Stanford University.

Oglic, D. and Gärtner, T. (2017) Nyström method with kernel k-means++
samples as landmarks, *Proceedings of the 34th International Conference
on Machine Learning*, PMLR 70, 2652–2660.

Platt, J. C. (2005) FastMap, MetricMap, and Landmark MDS are all Nyström
algorithms, *Proceedings of the Tenth International Workshop on
Artificial Intelligence and Statistics*, PMLR R5, 261–268.

Rossi, F. (2014) How many dissimilarity/kernel self organizing map
variants do we need?, in: T. Villmann, F.-M. Schleif, M. Kaden and M.
Lange (eds.), *Advances in Self-Organizing Maps and Learning Vector
Quantization (WSOM 2014)*, vol. 295 of Advances in Intelligent Systems
and Computing, Springer, pp. 3–23.

Williams, C. K. I. and Seeger, M. (2001) Using the Nyström method to
speed up kernel machines, *Advances in Neural Information Processing
Systems 13*, 682–688.

## See also

Other SOM fitting:
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md),
[`fit.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md),
[`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md),
[`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md),
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md),
[`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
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
X <- scale(iris[1:4])
# 30 landmarks drawn by k-means++
set.seed(1)
approximation <- nystrom_data(dist(X), landmarks = 30)
approximation
#> 
#> ── Nyström approximation of dissimilarities ──
#> 
#> • 150 observations, 30 landmarks.
#> • 4 coordinates.
map <- fit(som_model(som_grid(5, 4)), approximation)
map
#> 
#> ── Self-organising map ──
#> 
#> • Nyström approximation of dissimilarities: 30 landmarks, 4 coordinates.
#> • Grid: rectangular grid of 5 x 4 units, diameter 6.403.
#> • Training: batch algorithm, continuous annealing with 27 radii from 4.269 down
#> to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.

# the dissimilarities of new observations to the landmarks
cross <- as.matrix(dist(X))[approximation$landmarks, 1:5]
predict(map, cross)
#>   .unit  .distance
#> 1     6 0.09318131
#> 2    16 0.27816997
#> 3    11 0.27728675
#> 4    16 0.17502309
#> 5     6 0.28369344

# only the dissimilarities to the landmarks are needed
landmarks <- sample(nrow(X), 30)
to_landmarks <- as.matrix(dist(X))[landmarks, ]
fit(som_model(som_grid(5, 4)), nystrom_data(to_landmarks, landmarks,
  type = "dissimilarities"
))
#> 
#> ── Self-organising map ──
#> 
#> • Nyström approximation of dissimilarities: 30 landmarks, 4 coordinates.
#> • Grid: rectangular grid of 5 x 4 units, diameter 6.403.
#> • Training: batch algorithm, continuous annealing with 27 radii from 4.269 down
#> to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
```
