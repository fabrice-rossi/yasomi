# Batch training algorithm of a self-organising map

`som_batch()` gives the batch training algorithm of a self-organising
map and its parameters, for
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md).
At each epoch, every observation is assigned to its best matching unit,
then every prototype is replaced by a weighted mean of the observations,
the weights being the influences of the units of the observations on the
unit of the prototype (Kohonen, 2001).

## Usage

``` r
som_batch(
  annealing = c("continuous", "stepwise"),
  max_iter = NULL,
  cut = 1e-07,
  robust = c("none", "huber", "bisquare", "absolute", "median"),
  tuning = NULL,
  adaptive = FALSE
)
```

## Arguments

- annealing:

  the annealing mode, `"continuous"` (default) or `"stepwise"`.

- max_iter:

  the maximum number of epochs for one radius in the `"stepwise"`
  annealing (75 by default; 1, its only meaningful value, in the
  `"continuous"` annealing).

- cut:

  the minimal influence taken into account by the SOM for vector data
  (the variants for dissimilarities and kernels use all the influences).

- robust:

  the robust updates, `"none"` (default), `"huber"`, `"bisquare"` or
  `"absolute"` (robust weights), or `"median"` (coordinate-wise medians,
  see the section "Robust updates").

- tuning:

  the tuning constant of the robust weights (2 for `"huber"` and 7 for
  `"bisquare"` by default).

- adaptive:

  whether the weights of the variables of vector data, or of several
  dissimilarities, are adapted during the training: `FALSE` (default),
  `TRUE` (one weight per variable or dissimilarity, the indicators of a
  factor sharing one), or a vector giving the group of each variable or
  dissimilarity (one weight per group, see the section "Adaptive weights
  of the variables").

## Value

An object of class `"som_batch"` and `"som_algorithm"`, a list with
components `annealing`, `max_iter`, `cut`, `robust`, `tuning` and
`adaptive`.

## Details

In the `"continuous"` annealing (default), the algorithm performs one
epoch for each radius. In the `"stepwise"` annealing, it performs epochs
with the same radius until the assignment of the observations to the
units no longer changes, for at most `max_iter` epochs, then moves to
the next radius. The training always ends with an assignment: the unit
of each observation in the fitted map is its best matching unit for the
final prototypes. In the `"continuous"` annealing, a final assignment
follows the last update of the prototypes; in the `"stepwise"`
annealing, the prototypes are not updated after the last epoch, and a
final assignment, which repeats it, is recorded in the training trace
when this epoch changed the assignment.

## Robust updates

The batch algorithm minimises the weighted sum of the squared distances
between the observations and the prototypes, weighted by the influences
of the units: an outlier can pull the prototypes of its unit and of its
neighbours far from the other observations. With `robust`, the updates
are those of an M-estimator, computed by iteratively reweighted means
(López-Rubio et al., 2015): after each assignment, every observation
\\i\\ receives a robust weight \\\rho(u_i)\\, which multiplies its
weight in the next update, where \\u_i\\ is the distance between the
observation and the prototype of its unit divided by the weighted median
of these distances over all the observations, and \\c\\ = `tuning`:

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

## Adaptive weights of the variables

With `adaptive = TRUE`, the squared distances between the observations
and the prototypes of vector data are weighted sums of the squared
differences of their variables, \\\sum_j \lambda_j (x_j - m_j)^2\\,
whose weights are adapted during the training (de Carvalho et al.,
2016): after each update of the prototypes, the weights minimise the sum
over the observations and the units of the influences times the weighted
squared distances, under the constraint that their product is 1, which
gives \\\lambda_j = (\prod_l S_l)^{1/p} / S_j\\, where \\S_j\\ is this
sum restricted to the variable \\j\\ and \\p\\ the number of variables.
A variable that varies little within the neighbourhoods of the map,
which it therefore organises well, receives a large weight. The fitted
map holds the weights in its `variable_weights` component; its
prototypes and data are in the space of the weighted variables (each
variable multiplied by the square root of its weight), as the scaling of
the data (see the `scaling` argument of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)),
which includes these weights, so that
[`predict()`](https://rdrr.io/r/stats/predict.html) and the quality
measures use the weighted distances.

The weights start from those that this formula gives to the total
dispersions of the variables, their variances weighted by the weights of
the observations. These are the dispersions of a map of a single unit:
the initial weights are inversely proportional to the variances, with a
product of 1, and the variables start standardised. The initialisation
of the model is computed on the variables weighted in the same way
(given prototypes are used as they are). The map therefore does not
depend on the units of the variables: multiplying a variable by a
constant changes its weight, not the map. The weights themselves depend
on the units.

`adaptive` can also be a vector giving the group of each variable, in
the order of the columns of the data: a group holds for instance the
indicators coming from the same source, or the dummy variables coding
the same factor. The variables of a group share their weight, adapted in
the same way from the sum of their dispersions, under the constraint
that the product of the weights of the groups is 1. The groups start
standardised: multiplying all the variables of a group by the same
constant does not change the map.

The variables are those of the user: with factors or a formula (see the
section "Factors" of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)),
the columns of a variable, the indicators of a factor or the columns of
a term such as `poly(x, 2)`, share one weight, and `adaptive` gives the
group of each variable of the data frame or term of the formula. The
`variable_weights` component of the map still has one weight per column.

The adaptive weights are implemented for vector data without missing
values, with the single assignment rule and without robust updates. A
variable that is constant within the neighbourhoods would receive an
infinite weight (it is bounded): remove the constant variables.

The weights favour the variables that the map makes nearly constant
within its neighbourhoods, and this can go too far. A variable with a
few distinct values, such as a binary variable or the indicators of a
factor, can become constant within the units. Its dispersion then
approaches zero, it takes almost all the weight, and the map is
organised by it alone. Look at the weights after the training: when one
variable or group holds most of them, fit the map with equal weights, or
put this variable in a group with related ones.

The adaptive weights reduce the influence of noise variables, unrelated
to the others, but do not remove it: in experiments with added noise
variables, these kept about a tenth of the weight that equal weights
would give them. Two approaches remove them before the training. When
the other variables are redundant, the leading principal coordinates of
[`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md)
hold their structure and leave out most of the noise. A parallel
analysis (Horn, 1965) chooses their number: it keeps the axes whose
variance exceeds the variance of the same axis on copies of the data
whose variables are permuted independently. Otherwise, fit a map without
each variable in turn, and test the association of the variable with the
units of that map by
[`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md):
a variable that the other variables do not organise can be left out.

The same weights combine several dissimilarities of the same
observations, given to
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md)
as a list of `"dist"` objects: each dissimilarity takes the place of a
variable, and its dispersion is computed by the relational formula. The
section "Several dissimilarities" of
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md)
describes them.

## References

Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition, Springer Series
in Information Sciences 30, Springer.

López-Rubio, E., Palomo, E. J. and Domínguez, E. (2015) Robust
self-organization with M-estimators, *Neurocomputing*, 151, 408–423.

Kim, J. and Scott, C. D. (2012) Robust kernel density estimation,
*Journal of Machine Learning Research*, 13, 2529–2565.

de Carvalho, F. A. T., Bertrand, P. and Simões, E. C. (2016) Batch SOM
algorithms for interval-valued data with automatic weighting of the
variables, *Neurocomputing*, 182, 66–81.

Horn, J. L. (1965) A rationale and test for the number of factors in
factor analysis, *Psychometrika*, 30, 179–185.

## See also

Other SOM fitting:
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md),
[`fit.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md),
[`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md),
[`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md),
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
som_batch()
#> Batch algorithm, continuous annealing (one epoch per radius).
model <- som_model(som_grid(6, 5), algorithm = som_batch("stepwise"))

# robust updates
som_batch(robust = "huber")
#> Batch algorithm, continuous annealing (one epoch per radius), Huber's robust
#> weights (tuning 2).
map <- fit(
  som_model(som_grid(6, 5), algorithm = som_batch(robust = "median")),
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

# adaptive weights of the variables
model <- som_model(som_grid(6, 5),
  algorithm = som_batch(adaptive = TRUE),
  scaling = "unit_variance"
)
map <- fit(model, iris[1:4])
map$variable_weights
#> Sepal.Length  Sepal.Width Petal.Length  Petal.Width 
#>    0.7517867    0.3171728    2.2584705    1.8569276 
```
