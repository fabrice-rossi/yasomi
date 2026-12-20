# Fit a self-organising map to data

[`fit()`](https://generics.r-lib.org/reference/fit.html) fits a
self-organising map, specified by
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
to data. The type of the data selects the variant of the map:

## Usage

``` r
# S3 method for class 'som_model'
fit(
  object,
  data,
  formula = NULL,
  ...,
  weights = NULL,
  keep_data = TRUE,
  keep_history = FALSE,
  verbose = FALSE
)
```

## Arguments

- object:

  a SOM specification, created by
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md).

- data:

  the data: a numeric matrix, a data frame (whose factors are coded), a
  `"dist"` object, a list of `"dist"` objects, a kernel matrix or a
  contingency table (see Details).

- formula:

  an optional one-sided formula, the variables of `data` (a data frame)
  to which the map is fitted (see Details).

- ...:

  not used.

- weights:

  optional weights of the observations (see Details).

- keep_data:

  whether the data are stored in the fitted map, which some functions
  need (e.g.
  [`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)
  without new data, the `"data"` and `"projection"` displays of
  [autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)).

- keep_history:

  whether the prototypes used by each assignment of the observations
  during the training are stored in the fitted map, for
  [`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md).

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
  representation), the columns of vector prototypes named as the
  variables;

- `unit`: the index of the best matching unit of each observation;

- `trace`: the training trace, a data frame with one row per assignment
  of the observations to the units, with columns `step` (the index of
  the radius), `radius`, `iteration` (the epoch for this radius, `NA`
  for the final assignment; with
  [`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md),
  the number of presentations of observations so far, the last row being
  the final assignment), `error` (the quantisation error of the
  assignment), `stable` (whether the assignment did not change) and, for
  dissimilarities, kernels and the online algorithm, `oscillating`
  (whether it came back to the previous one);

- `data`: the data (a numeric matrix for vector data, scaled when the
  specification scales them; for a data frame with factors or a formula,
  the coded matrix, with one column per numerical variable or term and
  one per level of a factor, see the section "Factors" of
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)),
  when `keep_data` is `TRUE`;

- `weights`: the weights of the observations (`NULL` without weights);

- `history`: when `keep_history` is `TRUE`, the prototypes used by each
  assignment, an array with one slice per row of `trace` (units x
  variables x assignments for vector data, units x observations x
  assignments for dissimilarities and kernels);

- `cache`: intermediate results reused by the computations of distances
  to the prototypes of relational and kernel maps;

- `scaling`: for vector data scaled by the specification (the `scaling`
  argument of
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md))
  or with factors, a list with components `centre` and `scale`, the
  values subtracted from and dividing the variables (and the indicators
  of the factors);

- `coding`: for a data frame with factors or a formula, the coding of
  the variables, which
  [`predict()`](https://rdrr.io/r/stats/predict.html) applies to new
  data (`NULL` otherwise): an internal description of the levels of the
  factors and of the terms of the formula, whose content may change; the
  names of the columns of the prototypes give the variable of each
  column;

- `robust_weights`: with the robust updates of
  [`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
  the robust weights of the observations computed from the final
  assignment;

- `variable_weights`: with the adaptive weights of the variables of
  [`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
  the final weights of the variables, one per column of the prototypes,
  named as them (the columns of a group, or the indicators of a factor,
  sharing their weight);

- `medians`: for the median algorithm
  ([`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md)),
  the indices of the observations that are the prototypes;

- `dissimilarity_weights`: for a map fitted to several dissimilarities,
  the weights of the dissimilarities (1 without adaptive weights), named
  as the elements of the list.

## Details

- a numeric matrix or a data frame (vector data): the standard
  self-organising map (Kohonen, 2001), whose prototypes are vectors; the
  factors of a data frame, and its character and logical columns, are
  coded by the indicators of their levels (see the section "Factors" of
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md));

- a `"dist"` object (dissimilarities between the observations): the
  *relational* self-organising map (Hammer and Hasenfuss, 2010), whose
  prototypes are virtual linear combinations of the observations, the
  dissimilarities between the observations and the prototypes being
  computed from the dissimilarities between the observations by the
  relational formula;

- a list of `"dist"` objects, several dissimilarities between the same
  observations (e.g. computed from different sources of data): the
  *multiple* relational self-organising map (Olteanu and
  Villa-Vialaneix, 2015), the relational map of the dissimilarities
  \\\sqrt{\sum_m \alpha_m d_m^2}\\, with \\\alpha_m = 1\\ or, with
  `som_batch(adaptive = TRUE)`, weights adapted during the training (see
  Details);

- a kernel matrix (a `"kernel_matrix"` object, see
  [`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)),
  holding all the evaluations of a positive semi-definite kernel on
  pairs of observations: the *kernel* self-organising map (Boulet et
  al., 2008), which (implicitly) fits a map in the feature space of the
  kernel, whose prototypes are also linear combinations of the
  observations;

- a two-dimensional contingency table (a `"table"` object): KORRESP,
  which maps the rows and the columns of the table on the same grid (see
  the section "Contingency tables").

For dissimilarities and kernels, the prototypes are given by their
coefficients over the observations, one row per unit and one column per
observation. The coefficients of each prototype sum to one, as the
relational formula needs: given initial coefficients that do not sum to
one are taken as coefficients over the observations centred on their
centre of mass, and completed accordingly. Heskes' assignment rule is
implemented for vector data only.

A one-sided `formula` selects and transforms the variables of a data
frame, as in [`lm()`](https://rdrr.io/r/stats/lm.html):
`fit(model, ~ log(gdp) + fertility + region, data = df)` fits the map to
the logarithm of `gdp`, `fertility` and the indicators of the factor
`region`, and `~ .` takes all the columns. The formula cannot contain
interactions. Missing values are kept (see below). The fitted map keeps
its terms, so that [`predict()`](https://rdrr.io/r/stats/predict.html)
and the measures evaluate it on new data, which must then be a data
frame holding the variables of the formula. `fit(model, formula, data)`,
the order of tidyclust and parsnip, is accepted too.

The optional `weights` of the observations act as replication counts: an
observation of weight 2 has the same influence on the fit as two copies
of this observation.

Vector data may contain missing values (`NA`), as long as each
observation and each variable has an observed value (Cottrell and
Letrémy, 2005): the distances between an observation and the prototypes
are computed on its observed variables only, and each variable of a
prototype is updated from the observed values of this variable (by the
batch and the online algorithms). The initialisations replace the
missing values by the (weighted) means of their variables.
[`predict()`](https://rdrr.io/r/stats/predict.html) and the quality
measures compute the distances in the same way, and
[`som_impute()`](https://fabrice-rossi.github.io/yasomi/reference/som_impute.md)
fills the missing values from the prototypes; the measures and displays
that need the observations themselves (sums of squares of
[`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md),
[`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md),
the `"data"` and `"projection"` displays) use the data completed in this
way.

The weights of several dissimilarities are adapted with
`som_batch(adaptive = TRUE)` as the weights of the variables of vector
data (see the section "Adaptive weights of the variables" of
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md)),
the dispersion of a dissimilarity being computed by the relational
formula; Olteanu and Villa-Vialaneix (2015) adapt the weights of a
convex combination during the online training instead. The fitted map
holds the weights in its `dissimilarity_weights` component, and
[`predict()`](https://rdrr.io/r/stats/predict.html) then needs a list of
matrices, one per dissimilarity (in the same order, or with the same
names).

The online algorithm
([`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md))
presents the observations in a random order: set the seed of the random
number generator of R with
[`set.seed()`](https://rdrr.io/r/base/Random.html) to reproduce a fit.
The batch algorithm is deterministic, except for the random
initialisations
([`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)).

## Contingency tables

A two-dimensional contingency table (a `"table"` object, given e.g. by
[`table()`](https://rdrr.io/r/base/table.html) or
[`xtabs()`](https://rdrr.io/r/stats/xtabs.html), or a matrix of counts
turned into a table by
[`as.table()`](https://rdrr.io/r/base/table.html)) is analysed by
KORRESP (Cottrell et al., 2004; Cottrell and Letrémy, 2005), which maps
its rows and its columns on the same grid. With \\p\_{ij}\\ the relative
frequencies of the table and \\r_i\\ and \\c_j\\ their margins, the row
\\i\\ is described, as in correspondence analysis, by the vector
\\p\_{ij} / (r_i \sqrt{c_j})\\, whose Euclidean distances are the
chi-squared distances between the profiles of the rows, and the columns
symmetrically. Each row is extended by the mean of the vectors of the
columns given the row, weighted by the conditional frequencies \\p\_{ij}
/ r_i\\, and each column by the mean of the vectors of the rows given
the column: the prototypes have both parts, but a row is compared with
the prototypes on its own part only, and a column on the other part. The
batch algorithm updates the prototypes with the extended vectors of the
rows and of the columns, weighted by their margins; the online algorithm
([`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md))
presents alternately a row and a column drawn according to their
margins, the row being extended by the vector of a column drawn from its
conditional distribution given the row (and the column by a row drawn in
the same way), as in the original KORRESP.

The fitted map, of class `"som_korresp"` (and `"som_numeric"`), holds
the extended vectors of the rows, then of the columns, in `data` (always
kept), their margins in `weights`, and their units in `unit`, named by
the labels of the table.
[augment()](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)
gives the unit of each row and column, and the `"labels"` display of
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)
writes them in the cells of the map. The quality measures compare each
row and column with the prototypes on its own part;
[`predict()`](https://rdrr.io/r/stats/predict.html) and the measures on
new data are not implemented. The margins weight the table: `weights`
cannot be given.

## References

Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition, Springer Series
in Information Sciences 30, Springer.

Hammer, B. and Hasenfuss, A. (2010) Topographic mapping of large
dissimilarity data sets, *Neural Computation*, 22(9), 2229–2284.

Olteanu, M. and Villa-Vialaneix, N. (2015) On-line relational and
multiple relational SOM, *Neurocomputing*, 147, 15–30.

Cottrell, M. and Letrémy, P. (2005) Missing values: processing with the
Kohonen algorithm, in: *Proceedings of Applied Stochastic Models and
Data Analysis (ASMDA 2005)*, pp. 489–496.

Cottrell, M., Ibbou, S. and Letrémy, P. (2004) SOM-based algorithms for
qualitative variables, *Neural Networks*, 17(8–9), 1149–1167.

Cottrell, M. and Letrémy, P. (2005) How to use the Kohonen algorithm to
simultaneously analyze individuals and modalities in a survey,
*Neurocomputing*, 63, 193–207.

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
[`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md),
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md),
[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md),
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md),
[`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md),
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
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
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
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.

# the relational SOM on the Euclidean distances
rmap <- fit(update(model, init = som_init_random("partition")), dist(X))
head(u_matrix(rmap))
#>   unit x        y  distance
#> 1    1 1 6.196152 1.3688070
#> 2    2 2 6.196152 1.7461726
#> 3    3 3 6.196152 0.9636360
#> 4    4 4 6.196152 0.5581687
#> 5    5 5 6.196152 0.7672415
#> 6    6 6 6.196152 1.6563412

# a formula, with a factor coded by the indicators of its levels
fmap <- fit(
  update(model, scaling = "unit_variance"),
  ~ log(Sepal.Length) + Petal.Width + Species,
  data = iris
)
colnames(fmap$prototypes)
#> [1] "log(Sepal.Length)"  "Petal.Width"        "Species_setosa"    
#> [4] "Species_versicolor" "Species_virginica" 
predict(fmap, iris[c(1, 51, 101), ])
#>   .unit .distance
#> 1    48 0.0458485
#> 2     1 0.2291980
#> 3    22 0.1671702
ggplot2::autoplot(map)

ggplot2::autoplot(rmap, type = "u_matrix")
```
