# Fit a self-organising map to data

[`fit()`](https://generics.r-lib.org/reference/fit.html) fits a
self-organising map, specified by
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
to data. The type of the data selects the variant of the map:

## Usage

``` r
# S3 method for class 'som_model'
fit(object, data, ..., weights = NULL, keep_data = TRUE, verbose = FALSE)
```

## Arguments

- object:

  a SOM specification, created by
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md).

- data:

  the data: a numeric matrix or data frame, a `"dist"` object or a
  kernel matrix (see Details).

- ...:

  not used.

- weights:

  optional weights of the observations (see Details).

- keep_data:

  whether the data (and their weights) are stored in the fitted map,
  which some functions need (e.g.
  [`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)
  without new data, the `"data"` and `"projection"` displays of
  [autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)).

- verbose:

  whether to report the training at its end, in messages of class
  `"yasomi_message_training"`: the quantisation error reached with each
  radius and, with the stepwise annealing, the number of epochs and
  whether the partition was stable.

## Value

A fitted map, an object of class `"som_fit"` and of a class specific to
the data, `"som_numeric"`, `"som_relational"` or `"som_kernel"`: a list
with components

- `model`: the specification of the map, with its radii (`radii`);

- `prototypes`: the prototypes, one row per unit (see Details for their
  representation);

- `unit`: the index of the best matching unit of each observation;

- `trace`: the training trace, a data frame with one row per assignment
  of the observations to the units, with columns `step` (the index of
  the radius), `radius`, `iteration` (the epoch for this radius, `NA`
  for the final assignment), `error` (the quantisation error of the
  assignment), `stable` (whether the assignment did not change) and, for
  dissimilarities and kernels, `oscillating` (whether it came back to
  the previous one);

- `data` and `weights`: the data (a numeric matrix for vector data) and
  their weights (`NULL` without weights), when `keep_data` is `TRUE`;

- `cache`: intermediate results reused by the computations of distances
  to the prototypes of relational and kernel maps.

## Details

- a numeric matrix or a data frame of numeric variables (vector data):
  the standard self-organising map (Kohonen, 2001), whose prototypes are
  vectors;

- a `"dist"` object (dissimilarities between the observations): the
  *relational* self-organising map (Hammer and Hasenfuss, 2010), whose
  prototypes are virtual linear combinations of the observations, the
  dissimilarities between the observations and the prototypes being
  computed from the dissimilarities between the observations by the
  relational formula;

- a kernel matrix (a `"kernel_matrix"` object, see
  [`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)),
  holding all the evaluations of a positive semi-definite kernel on
  pairs of observations: the *kernel* self-organising map (Boulet et
  al., 2008), which (implicitly) fits a map in the feature space of the
  kernel, whose prototypes are also linear combinations of the
  observations.

For dissimilarities and kernels, the prototypes are given by their
coefficients over the observations, one row per unit and one column per
observation. The coefficients of each prototype sum to one, as the
relational formula needs: given initial coefficients that do not sum to
one are taken as coefficients over the observations centred on their
centre of mass, and completed accordingly. Heskes' assignment rule is
implemented for vector data only.

The optional `weights` of the observations act as replication counts: an
observation of weight 2 has the same influence on the fit as two copies
of this observation.

## References

Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition, Springer Series
in Information Sciences 30, Springer.

Hammer, B. and Hasenfuss, A. (2010) Topographic mapping of large
dissimilarity data sets, *Neural Computation*, 22(9), 2229–2284.

Boulet, R., Jouve, B., Rossi, F. and Villa, N. (2008) Batch kernel SOM
and related Laplacian methods for social network analysis,
*Neurocomputing*, 71(7–9), 1257–1273.

## See also

[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
for the specification of the map,
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)
to display a fitted map,
[`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md)
for its quality.

Other SOM fitting:
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md),
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md),
[`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md),
[`update.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/update.som_model.md)

## Examples

``` r
X <- scale(iris[1:4])
model <- som_model(som_grid(7, 7, topology = "hexagonal"))
map <- fit(model, X)
map
#> 
#> ── Self-organising map ──
#> 
#> • Grid: hexagonal grid of 7 x 7 units, diameter 7.937.
#> • Training: batch algorithm, continuous annealing with 32 radii from 5.292 down
#> to 0.
#> • Neighbourhood: gaussian kernel, not normalised, single assignment rule.
summary(map)
#> 
#> ── Self-organising map ──
#> 
#> • Quantisation error: 0.090129.
#> • 150 observations, 5 empty units.
#> • Grid: hexagonal grid of 7 x 7 units, diameter 7.937.
#> • Training: batch algorithm, continuous annealing with radii 5.292, 4.929,
#> 4.588, 4.266, 3.962, 3.677, 3.407, 3.153, 2.914, 2.689, 2.476, 2.276, 2.087,
#> 1.909, 1.742, 1.584, 1.435, 1.295, …, 0.06112, and 0.
#> • Neighbourhood: gaussian kernel, not normalised, single assignment rule.

# the relational SOM on the Euclidean distances
rmap <- fit(update(model, init = som_init_random("partition")), dist(X))
head(u_matrix(rmap))
#>   unit x        y  distance
#> 1    1 1 6.196152 0.4416712
#> 2    2 2 6.196152 0.4539390
#> 3    3 3 6.196152 0.6997157
#> 4    4 4 6.196152 1.5267557
#> 5    5 5 6.196152 1.5316435
#> 6    6 6 6.196152 1.0270304
ggplot2::autoplot(map)

ggplot2::autoplot(rmap, type = "u_matrix")
```
