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
  `"dist"` object, a list of `"dist"` objects, a kernel matrix, a
  Nyström approximation, principal coordinates, a contingency table or a
  disjunctive table (see Details).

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

- `data`: the data, when `keep_data` is `TRUE` (a numeric matrix for
  vector data, scaled when the specification scales them; for a data
  frame with factors or a formula, the coded matrix, with one column per
  numerical variable or term and one per level of a factor, see the
  section "Factors" of
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md);
  for several dissimilarities, the `"dist"` object of their combination
  with the final weights);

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

- `variable_weights`: with the adaptive weights of the variables
  ([`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md)),
  the final weights of the variables, one per column of the prototypes,
  named as them (the columns of a group, or the indicators of a factor,
  sharing their weight);

- `medians`: for the median algorithm
  ([`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md)),
  the indices of the observations that are the prototypes;

- `dissimilarity_weights`: for a map fitted to several dissimilarities,
  the weights of the dissimilarities (1 without adaptive weights), named
  as the elements of the list;

- `weight_history`: with adaptive weights, a matrix of their values
  during the training, one row per update and one column per weight of
  `variable_weights` or `dissimilarity_weights`. The first row holds the
  initial weights, and the row `k + 1` the weights computed after the
  assignment `k` of `trace` (of `sparse$trace` for sparse weights
  refitted). `autoplot(map, type = "weights")` draws it;

- `sparse`: with sparse adaptive weights
  ([`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md)),
  a list describing the sparse training: `weights`, the weights at its
  end, as `variable_weights` or `dissimilarity_weights`; `views`, a data
  frame with one row per view (variable, group or dissimilarity) and
  columns `view` (its name), `kept` (whether it is kept) and `ratio`
  (the ratio of its between dispersion to its threshold at the last
  update); `margin`; and `trace`, the training trace of the sparse
  training (`trace` being that of the refit).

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
  relational self-organising map of their weighted combination, whose
  weights can be adapted during the training (see the section "Several
  dissimilarities");

- a kernel matrix (a `"kernel_matrix"` object, see
  [`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)),
  holding all the evaluations of a positive semi-definite kernel on
  pairs of observations: the *kernel* self-organising map (Boulet et
  al., 2008), which (implicitly) fits a map in the feature space of the
  kernel, whose prototypes are also linear combinations of the
  observations;

- a Nyström approximation of dissimilarities or of a kernel (a
  `"nystrom_data"` object, see
  [`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md)),
  computed from a subset of the observations, the landmarks: the map of
  vector data fitted to the coordinates of the approximation, for data
  too large for the relational and kernel maps, whose cost grows as the
  square of the number of observations;

- the principal coordinates of vector data (a `"reduced_data"` object,
  see
  [`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md)):
  the map of vector data fitted to the coordinates, for data with many
  variables, such as the sparse matrices of documents described by their
  terms;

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
that need the observations themselves use the data completed in this
way: the sums of squares of
[`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md),
[`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md),
the `"data"` and `"projection"` displays.

The online algorithm
([`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md))
presents the observations in a random order: set the seed of the random
number generator of R with
[`set.seed()`](https://rdrr.io/r/base/Random.html) to reproduce a fit.
The batch algorithm is deterministic, except for the random
initialisations
([`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)).

## Several dissimilarities

A list of `"dist"` objects describing the same observations is combined
into a single dissimilarity, to which a relational map is fitted:
\$\$d(x_i, x_j) = \sqrt{\sum_m \lambda_m d_m^2(x_i, x_j)}.\$\$ Olteanu
and Villa-Vialaneix (2015) combine the dissimilarities in the same way
in their multiple relational self-organising map, but adapt the weights
differently (see below).

Without adaptive weights, the weights \\\lambda_m\\ are 1, with every
algorithm
([`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md)
and
[`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md)).
The dissimilarities on the largest scales then dominate the combination:
bring them to a common scale first, e.g. by dividing each by its root
mean square. To give a dissimilarity the weight \\w\\, multiply it by
\\\sqrt{w}\\.

With `som_batch(adaptive = TRUE)`, the weights are adapted during the
training, as the weights of the variables of vector data (de Carvalho et
al., 2016; see
[`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md)).
After each update of the prototypes, they minimise the energy of the map
under the constraint that their product is 1: \$\$\lambda_m =
\frac{(\prod_l S_l)^{1/M}}{S_m},\$\$ where \\M\\ is the number of
dissimilarities and \\S_m\\ the dispersion of the dissimilarity \\m\\
within the neighbourhoods of the map: \$\$S_m = \sum_i \sum_u w_i h\_{u
c(i)} d_m^2(x_i, p_u).\$\$ Here \\w_i\\ is the weight of the observation
\\i\\, \\h\_{u c(i)}\\ the influence of its unit \\c(i)\\ on the unit
\\u\\, and \\d_m^2(x_i, p_u)\\ the squared dissimilarity between the
observation and the prototype of \\u\\, computed by the relational
formula from the dissimilarity \\m\\ alone. Every dissimilarity then
contributes the same amount, \\\lambda_m S_m\\, to the energy. A
dissimilarity that varies little within the neighbourhoods, which the
map therefore organises well, receives a large weight. With
`som_adaptive(groups = )` giving the group of each dissimilarity, in the
order of the list, the dissimilarities of a group share their weight.

With adaptive weights, the map does not depend on the scales of the
dissimilarities. The weights start from those that the formula above
gives to the total dispersions of the dissimilarities, half their
weighted mean squares: \$\$T_m = \frac{\sum_i \sum_j w_i w_j d_m^2(x_i,
x_j)}{2 (\sum_i w_i)^2}.\$\$ These are the dispersions of a map of a
single unit: the initial weights are inversely proportional to them,
with a product of 1, and the dissimilarities start standardised. The
initialisation uses their combination with these weights. Multiplying a
dissimilarity by a constant then changes its weight, not the map. The
weights themselves depend on the scales: bring the dissimilarities to a
common scale to compare them. A dissimilarity that the map makes nearly
constant within its neighbourhoods can take almost all the weight (see
[`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md)).

When each dissimilarity is the Euclidean distance computed on a group of
variables, the combination is the Euclidean distance of all the
variables, each weighted by its group. With adaptive weights, the map is
then the map of the vector data with the adaptive weights of these
groups (`som_batch(adaptive = som_adaptive(groups), cut = 0)`).

Olteanu and Villa-Vialaneix (2015) give the weights a sum of 1 and
update them by projected stochastic gradient steps during the online
training. yasomi adapts them in the batch algorithm only:
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md)
keeps the weights 1.

The fitted map is relational. It holds the weights in its
`dissimilarity_weights` component, named as the elements of the list
(`dissimilarity_1`, ... when the list has no names).
[`predict()`](https://rdrr.io/r/stats/predict.html) needs a list of
matrices, one per dissimilarity, between the training and the new
observations, in the same order or with the same names.

## Contingency tables

A two-dimensional contingency table is analysed by KORRESP (Cottrell et
al., 2004; Cottrell and Letrémy, 2005), which maps its rows and its
columns on the same grid. The table is a `"table"` object, given e.g. by
[`table()`](https://rdrr.io/r/base/table.html) or
[`xtabs()`](https://rdrr.io/r/stats/xtabs.html), or a matrix of counts
turned into a table by
[`as.table()`](https://rdrr.io/r/base/table.html). With \\p\_{ij}\\ the
relative frequencies of the table and \\r_i\\ and \\c_j\\ their margins,
the row \\i\\ is described, as in correspondence analysis, by the vector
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

The fitted map has class `"som_korresp"` (and `"som_numeric"`). It holds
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

## Disjunctive tables

A survey, whose individuals are described by factors, is analysed by
KDISJ (Cottrell, Ibbou and Letrémy, 2004; Cottrell and Letrémy, 2005),
which maps the individuals and the levels of the factors on the same
grid. The survey is given as a complete disjunctive table, built by
[`disjunctive_table()`](https://fabrice-rossi.github.io/yasomi/reference/disjunctive_table.md):
a data frame of factors is otherwise coded as vector data (see the
section "Factors" of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)).
With \\d\_{ij}\\ the indicator of the level \\j\\ for the individual
\\i\\, \\K\\ the number of factors and \\b_j\\ the number of individuals
of the level \\j\\, the table is corrected as in multiple correspondence
analysis, into \\d\_{ij} / \sqrt{K b_j}\\. An individual is described by
its row of the corrected table, and a level by its column: all the
levels have the same norm, and two levels are close when their
individuals overlap, whatever their frequencies. Each individual is
extended by the column of its rarest level, the most characteristic of
it (the mean of the columns of its rarest levels when several are
equally rare); the levels are not extended. A prototype has both parts,
but an individual is compared with the prototypes on its own part only,
and a level on the other part.

The batch algorithm updates the first part of the prototypes with the
individuals, and the second part with the extensions of the individuals
and with the levels. The \\n\\ individuals weigh \\1 / n\\ each and the
\\m\\ levels \\1 / m\\: the individuals and the levels count as many
presentations. The online algorithm
([`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md))
presents alternately an individual and a level, drawn uniformly, as in
the original KDISJ: an individual is extended by its rarest level (drawn
at random among those equally rare) and updates the whole prototypes, a
level updates their second part only.

The fitted map has class `"som_kdisj"`, and the classes of a map of a
contingency table, the individuals being its rows and the levels its
columns. Its `data` hold the extended vectors of the individuals, then
the vectors of the levels (whose first part is missing), and its `unit`
the units of the individuals, then of the levels, named by the row names
of the survey and by `<variable>_<level>`.
[augment()](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)
gives them, the `"labels"` display of
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)
writes them in the cells of the map, and
[`level_deviations()`](https://fabrice-rossi.github.io/yasomi/reference/level_deviations.md)
checks the positions of the levels against their individuals. As for
contingency tables, [`predict()`](https://rdrr.io/r/stats/predict.html)
and the measures on new data are not implemented, and `weights` cannot
be given.

## References

Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition, Springer Series
in Information Sciences 30, Springer.

Hammer, B. and Hasenfuss, A. (2010) Topographic mapping of large
dissimilarity data sets, *Neural Computation*, 22(9), 2229–2284.

Olteanu, M. and Villa-Vialaneix, N. (2015) On-line relational and
multiple relational SOM, *Neurocomputing*, 147, 15–30.

de Carvalho, F. A. T., Bertrand, P. and Simões, E. C. (2016) Batch SOM
algorithms for interval-valued data with automatic weighting of the
variables, *Neurocomputing*, 182, 66–81.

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
[`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md),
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
#> 1    1 1 6.196152 0.3379001
#> 2    2 2 6.196152 0.7770125
#> 3    3 3 6.196152 1.5510901
#> 4    4 4 6.196152 1.0726177
#> 5    5 5 6.196152 0.5905708
#> 6    6 6 6.196152 0.9858682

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
