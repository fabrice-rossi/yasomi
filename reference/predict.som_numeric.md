# Assign new observations to the units of a self-organising map

[`predict()`](https://rdrr.io/r/stats/predict.html) assigns new
observations to the units of a fitted self-organising map: each
observation goes to the unit of its closest prototype, its best matching
unit.

## Usage

``` r
# S3 method for class 'som_numeric'
predict(object, new_data, ..., second_unit = FALSE)

# S3 method for class 'som_relational'
predict(object, new_data, ..., second_unit = FALSE)

# S3 method for class 'som_kernel'
predict(object, new_data, new_data_norms, ..., second_unit = FALSE)
```

## Arguments

- object:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)).

- new_data:

  the new observations, whose representation depends on the type of the
  map (see Details).

- ...:

  not used.

- second_unit:

  whether to give also the second best matching unit of each
  observation, the unit of its second closest prototype.

- new_data_norms:

  the squared norms of the new observations in the feature space of the
  kernel (kernel maps only, see Details).

## Value

A data frame with one row per new observation and columns

- `.unit`: the index of the best matching unit of the observation;

- `.distance`: the distance between the observation and the prototype of
  this unit;

- `.second_unit`: the index of the second best matching unit, when
  `second_unit` is `TRUE`.

## Details

The representation of the new observations depends on the type of the
map:

- a map fitted to vector data takes a matrix or a data frame of new
  observations, with the same variables: they are selected by name when
  the data used to fit the map had distinct, non-empty column names,
  each naming exactly one column of `new_data`, and taken in order
  otherwise;

- a relational map (fitted to dissimilarities) takes the dissimilarities
  between the observations used to fit the map (in rows) and the new
  observations (in columns), a matrix, for instance a block of
  `as.matrix(dist(rbind(training_data, new_observations)))`; the
  dissimilarities between the new observations and the prototypes are
  given by the relational formula;

- a kernel map takes the values of the kernel between the observations
  used to fit the map and the new observations, `new_data[i, j]` being
  \\K(x_i, y_j)\\, where \\x_i\\ is the i-th training observation and
  \\y_j\\ the j-th new observation, and the squared norms of the new
  observations in the feature space of the kernel, \\K(y_j, y_j)\\, in
  `new_data_norms`;

- a map of a Nyström approximation (see
  [`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md))
  takes the dissimilarities or the kernel values between the landmarks
  (in rows) and the new observations (in columns), from which it
  computes their coordinates;

- a map of principal coordinates (see
  [`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md))
  takes the new observations in the original variables, as a numeric
  matrix or data frame, or a matrix of the Matrix package, and reduces
  them on the axes of the training data.

For relational and kernel maps, the squared distances between the
observations and the prototypes can be negative, when the
dissimilarities are not Euclidean or the kernel is not positive
semi-definite: they are replaced by zero, with a warning.

## See also

[augment()](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)
to add the units to a data frame,
[`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md)
for the mean of the squared distances.

Other fitted map tools:
[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md),
[`format.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/format.som_fit.md),
[`level_deviations()`](https://fabrice-rossi.github.io/yasomi/reference/level_deviations.md),
[`project_graph()`](https://fabrice-rossi.github.io/yasomi/reference/project_graph.md),
[`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md),
[`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md),
[`som_impute()`](https://fabrice-rossi.github.io/yasomi/reference/som_impute.md),
[`split_by_unit()`](https://fabrice-rossi.github.io/yasomi/reference/split_by_unit.md),
[`tidiers`](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md),
[`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)

## Examples

``` r
X <- scale(iris[1:4])
train <- sample(nrow(X), 100)
model <- som_model(som_grid(5, 5, topology = "hexagonal"))

# vector data
map <- fit(model, X[train, ])
head(predict(map, X[-train, ]))
#>   .unit .distance
#> 1    16 0.3289285
#> 2     6 0.2326349
#> 3    16 0.1353965
#> 4     2 0.4898250
#> 5    16 0.2915070
#> 6     2 0.5706197

# dissimilarities: between the training and the new observations
rmap <- fit(model, dist(X[train, ]))
cross <- as.matrix(dist(X))[train, -train]
head(predict(rmap, cross, second_unit = TRUE))
#>   .unit .distance .second_unit
#> 1    16 0.3289285           21
#> 2     6 0.2326349           11
#> 3    16 0.1353965           21
#> 4     2 0.4898250            6
#> 5    16 0.2915070           21
#> 6     2 0.5706197            1

# linear kernel
kmap <- fit(model, as_kernel_matrix(tcrossprod(X[train, ])))
head(predict(kmap, tcrossprod(X[train, ], X[-train, ]),
  new_data_norms = rowSums(X[-train, ]^2)
))
#>   .unit .distance
#> 1    16 0.3289285
#> 2     6 0.2326349
#> 3    16 0.1353965
#> 4     2 0.4898250
#> 5    16 0.2915070
#> 6     2 0.5706197
```
