# Median training algorithm of a self-organising map

`som_median()` gives the median training algorithm of a self-organising
map of dissimilarities, for
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md):
the prototypes are observations (Kohonen and Somervuo, 1998, 2002). It
is a batch algorithm: at each epoch, every observation is assigned to
the unit of its least dissimilar prototype, then the prototype of every
unit \\u\\ becomes the *generalised median* of the observations weighted
by the influences of their units on \\u\\, the observation \\x_j\\ that
minimises \$\$\sum\_{i=1}^n w_i h(c(i), u) d(x_i, x_j),\$\$ where
\\w_i\\ is the weight of the observation \\x_i\\, \\c(i)\\ its unit,
\\h\\ the neighbourhood kernel and \\d\\ the dissimilarity. Grouping the
observations by unit, these sums are computed in \\O(n^2 + n K^2)\\
operations for \\n\\ observations and \\K\\ units (Conan-Guez et al.,
2006).

## Usage

``` r
som_median(
  annealing = c("continuous", "stepwise"),
  max_iter = NULL,
  cut = 1e-07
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

  the minimal total influence of the observations on a unit for its
  prototype to be updated.

## Value

An object of class `"som_median"` and `"som_algorithm"`, a list with
components `annealing`, `max_iter` and `cut`.

## Details

The median algorithm needs no property of the dissimilarities: unlike
the relational map (see
[`fit()`](https://generics.r-lib.org/reference/fit.html)), it applies to
dissimilarities that are not Euclidean, and its prototypes are actual
observations, which is easier to interpret. As in the batch algorithm
([`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md)),
the annealing is `"continuous"` (one epoch per radius) or `"stepwise"`,
and the training ends with an assignment. The initial prototypes are the
observations closest to those of the initialisation of the specification
(by the relational formula, see
[`fit()`](https://generics.r-lib.org/reference/fit.html)); with
`som_init_random("observations")` or `som_init_random("kmeans++")`, they
are observations drawn at random.

A fitted median map is a relational map (class `"som_relational"`) whose
prototypes have a single coefficient equal to one, that of their
observation, so that the squared dissimilarities between the
observations and the prototypes given by the relational formula are the
squared dissimilarities to these observations:
[`predict()`](https://rdrr.io/r/stats/predict.html), the quality
measures and the displays of relational maps apply to it. The fitted map
has an additional component, `medians`, the indices of the observations
that are the prototypes.

## References

Kohonen, T. and Somervuo, P. (1998) Self-organizing maps of symbol
strings, *Neurocomputing*, 21(1–3), 19–30.

Kohonen, T. and Somervuo, P. (2002) How to make large self-organizing
maps for nonvectorial data, *Neural Networks*, 15(8–9), 945–952.

Conan-Guez, B., Rossi, F. and El Golli, A. (2006) Fast algorithm and
implementation of dissimilarity self-organizing maps, *Neural Networks*,
19(6–7), 855–863.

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
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md),
[`som_robust()`](https://fabrice-rossi.github.io/yasomi/reference/som_robust.md),
[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md),
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md),
[`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md),
[`update.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/update.som_model.md)

## Examples

``` r
model <- som_model(som_grid(4, 3), algorithm = som_median())
cities <- fit(model, eurodist)
# the prototypes are cities
matrix(labels(eurodist)[cities$medians], 3, byrow = TRUE)
#>      [,1]    [,2]       [,3]       [,4]             
#> [1,] "Lyons" "Lyons"    "Paris"    "Hook of Holland"
#> [2,] "Lyons" "Brussels" "Brussels" "Copenhagen"     
#> [3,] "Rome"  "Munich"   "Cologne"  "Hamburg"        
```
