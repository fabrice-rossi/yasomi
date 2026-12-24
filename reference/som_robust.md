# Robust updates of the batch algorithm

`som_robust()` specifies the robust updates of the prototypes of the
batch algorithm, for the `robust` argument of
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md).
They limit the influence of the outliers on the prototypes of a map, or
of a k-means
([`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)).

## Usage

``` r
som_robust(
  method = c("huber", "bisquare", "absolute", "median"),
  tuning = NULL
)
```

## Arguments

- method:

  the robust update: `"huber"` (default), `"bisquare"` or `"absolute"`
  (robust weights), or `"median"` (coordinate-wise medians).

- tuning:

  the tuning constant of the robust weights (2 for `"huber"` and 7 for
  `"bisquare"` by default; not used by the other methods).

## Value

An object of class `"som_robust"`, a list with components `method` and
`tuning` (`NA` for the methods without a tuning constant).

## Details

The batch algorithm minimises the weighted sum of the squared distances
between the observations and the prototypes, weighted by the influences
of the units: an outlier can pull the prototypes of its unit and of its
neighbours far from the other observations. The robust updates are those
of an M-estimator, computed by iteratively reweighted means (López-Rubio
et al., 2015): after each assignment, every observation \\i\\ receives a
robust weight \\\rho(u_i)\\, which multiplies its weight in the next
update, where \\u_i\\ is the distance between the observation and the
prototype of its unit divided by the weighted median of these distances
over all the observations, and \\c\\ = `tuning`:

- `"huber"` (Huber's weights): \\\rho(u) = 1\\ for \\u \le c\\, \\c /
  u\\ otherwise (`tuning` 2 by default);

- `"bisquare"` (Tukey's biweight): \\\rho(u) = (1 - (u/c)^2)^2\\ for \\u
  \< c\\, 0 otherwise: the observations too far from their prototypes
  are ignored (`tuning` 7 by default);

- `"absolute"`: \\\rho(u) = 1 / \max(u, 0.001)\\, so that the algorithm
  minimises the weighted sum of the distances (not squared) between the
  observations and the prototypes, whose minima are spatial medians, by
  the iterations of Weiszfeld (`tuning` is not used). The bound stops an
  observation that reaches its prototype from taking over the update:
  these weights are those of `"huber"` with `tuning = 0.001`, up to a
  factor that the updates cancel, and the prototypes are spatial medians
  up to a thousandth of the median distance.

- `"median"`: each variable of a prototype is the weighted median of
  this variable over the observations, weighted by the influences of
  their units and by their weights: the coordinate-wise median, which
  minimises the weighted sum of the absolute differences between the
  observations and the prototype, variable by variable (their L1
  distances). When the cumulative weight of the sorted values reaches
  exactly half the total weight, every value between two of them is a
  median, and the update takes their midpoint. The medians are computed
  directly, without robust weights, and `tuning` is not used.

For a single variable with Gaussian residuals, the default `tuning`
values are close to the classical constants 1.345 (Huber) and 4.685
(bisquare) in standard deviations: the median absolute value of these
residuals is about 0.674 standard deviations. The fitted map holds the
robust weights of the observations computed from the final assignment,
`robust_weights`: the observations of low weight are the outliers of the
map.

Whatever the update, the observations are assigned to the closest
prototype in the Euclidean distance. The coordinate-wise medians are
implemented for vector data only (with missing values, the median of a
variable is that of its observed values): they depend on the variables,
which principal coordinates (see
[`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md)
and
[`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md))
rotate, and dissimilarities and kernels have none. The median algorithm,
[`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md),
is their counterpart for dissimilarities.

The other robust updates are implemented for vector, dissimilarity and
kernel data, but not for contingency tables. The prototypes of
dissimilarity and kernel data are combinations of the observations,
whose coefficients the robust weights multiply as the weights of the
observations: their maps are the robust maps of the vector data that the
dissimilarities or the kernel describe. For a kernel, the prototypes are
M-estimators in its feature space (Kim and Scott, 2012). The distances
between the observations and the prototypes come from the relational
formula, whose negative values on dissimilarities that are not Euclidean
count as zero:
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)
with `spectrum` corrects such dissimilarities first.

The robust updates cannot be combined with the adaptive weights of
[`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md).

## References

López-Rubio, E., Palomo, E. J. and Domínguez, E. (2015) Robust
self-organization with M-estimators, *Neurocomputing*, 151, 408–423.

Kim, J. and Scott, C. D. (2012) Robust kernel density estimation,
*Journal of Machine Learning Research*, 13, 2529–2565.

## See also

Other SOM fitting:
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md),
[`fit.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md),
[`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md),
[`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md),
[`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md),
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md),
[`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
[`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md),
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md),
[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md),
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md),
[`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md),
[`update.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/update.som_model.md)

## Examples

``` r
som_robust()
#> Robust updates: Huber's robust weights (tuning 2).
som_robust("bisquare", tuning = 5)
#> Robust updates: bisquare robust weights (tuning 5).
median <- som_batch(robust = som_robust("median"))
map <- fit(
  som_model(som_grid(6, 5), algorithm = median),
  scale(iris[1:4])
)
map
#> 
#> ── Self-organising map ──
#> 
#> • Grid: rectangular grid of 6 x 5 units, diameter 7.81.
#> • Training: batch algorithm, continuous annealing, coordinate-wise medians with
#> 32 radii from 5.207 down to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
summary(map$robust_weights)
#> Length  Class   Mode 
#>      0   NULL   NULL 
```
