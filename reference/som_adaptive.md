# Adaptive weights of the variables

`som_adaptive()` specifies the weights of the variables of vector data,
or of several dissimilarities, adapted during the batch training, for
the `adaptive` argument of
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md).
A variable that the map organises well receives a large weight. They
also apply to a k-means
([`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)),
a map without neighbourhood, whose help page describes the sparse
weights of a k-means.

## Usage

``` r
som_adaptive(
  groups = NULL,
  sparse = FALSE,
  margin = 2,
  refit = TRUE,
  refit_radius = 1
)
```

## Arguments

- groups:

  `NULL` (default) for one weight per variable or dissimilarity (the
  indicators of a factor sharing one), or a vector giving the group of
  each variable or dissimilarity (character, factor or numeric, without
  missing values): the members of a group share their weight.

- sparse:

  whether the weights are sparse: the views that do not organise the map
  more than chance are left out (see the section "Sparse weights").

- margin:

  for sparse weights, the number of standard deviations of the chance
  level that a view must exceed.

- refit:

  for sparse weights, whether the map is refitted with equal weights on
  the views kept (on the standardised views), from the prototypes of the
  sparse map.

- refit_radius:

  for sparse weights refitted, the initial radius of the refit.

## Value

An object of class `"som_adaptive"`, a list with components `groups`,
`sparse`, `margin`, `refit` and `refit_radius`.

## Details

The squared distances between the observations and the prototypes of
vector data are weighted sums of the squared differences of their
variables, \\\sum_j \lambda_j (x_j - m_j)^2\\, whose weights are adapted
during the training (de Carvalho et al., 2016): after each update of the
prototypes, the weights minimise the sum over the observations and the
units of the influences times the weighted squared distances, under the
constraint that their product is 1, which gives \\\lambda_j = (\prod_l
S_l)^{1/p} / S_j\\, where \\S_j\\ is this sum restricted to the variable
\\j\\ and \\p\\ the number of variables. A variable that varies little
within the neighbourhoods of the map, which it therefore organises well,
receives a large weight. The fitted map holds the weights in its
`variable_weights` component; its prototypes and data are in the space
of the weighted variables (each variable multiplied by the square root
of its weight), as the scaling of the data (see the `scaling` argument
of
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

`groups` gives the group of each variable, in the order of the columns
of the data: a group holds for instance the indicators coming from the
same source, or the dummy variables coding the same factor. The
variables of a group share their weight, adapted in the same way from
the sum of their dispersions, under the constraint that the product of
the weights of the groups is 1. The groups start standardised:
multiplying all the variables of a group by the same constant does not
change the map.

The variables are those of the user: with factors or a formula (see the
section "Factors" of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)),
the columns of a variable, the indicators of a factor or the columns of
a term such as `poly(x, 2)`, share one weight, and `groups` gives the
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

## Sparse weights

With `sparse = TRUE`, the weights leave out the views that the map does
not organise more than chance, such as noise variables. A view is a
variable, a group of variables or a dissimilarity. After each update of
the prototypes, the between dispersion of each view is compared with its
chance level. The between dispersion of a view is the dispersion of the
prototypes of the neighbourhoods around the centre of the data, each
weighted by the total influence of its neighbourhood: \\B_v = \sum_u N_u
\\p_u - m\\^2\\, computed on the variables of the view (or by the
relational formula from its dissimilarity). Its chance level comes from
random permutations of the observations of the view, which break its
relation with the map: the threshold \\s_v\\ is the mean of \\B_v\\
under these permutations plus `margin` standard deviations. \\B_v\\ is a
Mantel statistic (Mantel, 1967), whose mean and variance under the
permutations have closed forms: no permutation is drawn.

The views whose between dispersion does not exceed their threshold
receive a null weight (for vector data, \\10^{-12}\\ times the largest
weight, so that the scaling of the map stays finite). The other views
receive weights proportional to their excess over the threshold,
relative to their total dispersion \\T_v\\: \\\lambda_v \propto (B_v -
s_v) / T_v^2\\, with a product of 1 over the views kept. The share of a
view in the dispersion of the weighted data, \\\lambda_v T_v\\, is then
proportional to its relative excess \\(B_v - s_v) / T_v\\, whatever the
units of the views. This excess is at most 1: unlike the weights of de
Carvalho et al., the sparse weights cannot give almost all the weight to
a view that the map makes constant within its neighbourhoods. When no
view exceeds its threshold, the weights do not change.

With `refit = TRUE` (default), the map is then refitted with equal
weights on the views kept. These weights are the initial weights of the
views kept, those of standardised views. The training restarts from the
prototypes of the sparse map, with radii decreasing from `refit_radius`
(1 by default) to the final radius of the model, by the default number
of radii: a narrow neighbourhood keeps the organisation of the sparse
map, without the contraction of the prototypes under a large radius. The
fitted map holds the weights of the refit in `variable_weights` (or
`dissimilarity_weights`); its `trace` and `history` are those of the
refit, and its `sparse` component describes the sparse training (see the
section "Value" of
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md)).
With `refit = FALSE`, the map is the sparse map.

The views kept depend on the map at the start. In experiments with added
noise variables, the sparse weights started from the principal
components kept all the views related to the others and left out about
97% of the noise, whereas from random prototypes, they left out 4 to 8%
of the related views.
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md)
warns when sparse weights start from random prototypes (class
`yasomi_warning_random_sparse`).

At each update, the thresholds take a number of operations of the order
of \\M M_o^2\\, for a map of \\M\\ units of which \\M_o\\ hold
observations: the sparse weights suit maps of a few hundred units.

## References

de Carvalho, F. A. T., Bertrand, P. and Simões, E. C. (2016) Batch SOM
algorithms for interval-valued data with automatic weighting of the
variables, *Neurocomputing*, 182, 66–81.

Horn, J. L. (1965) A rationale and test for the number of factors in
factor analysis, *Psychometrika*, 30, 179–185.

Mantel, N. (1967) The detection of disease clustering and a generalized
regression approach, *Cancer Research*, 27(2), 209–220.

## See also

Other SOM fitting:
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md),
[`fit.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md),
[`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md),
[`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md),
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
som_adaptive()
#> Adaptive weights of the variables.
model <- som_model(som_grid(6, 5),
  algorithm = som_batch(adaptive = TRUE),
  scaling = "unit_variance"
)
map <- fit(model, iris[1:4])
map$variable_weights
#> Sepal.Length  Sepal.Width Petal.Length  Petal.Width 
#>    0.7517867    0.3171728    2.2584705    1.8569276 

# one weight for the sepals and one for the petals
grouped <- update(model,
  algorithm = som_batch(
    adaptive = som_adaptive(groups = c("sepal", "sepal", "petal", "petal"))
  )
)
fit(grouped, iris[1:4])$variable_weights
#> Sepal.Length  Sepal.Width Petal.Length  Petal.Width 
#>    0.4466087    0.4466087    2.2390965    2.2390965 

# sparse weights leave out a noise variable
noisy <- cbind(iris[1:4], noise = stats::rnorm(150))
sparse <- update(model,
  algorithm = som_batch(adaptive = som_adaptive(sparse = TRUE))
)
map <- fit(sparse, noisy)
map$sparse$views
#>           view  kept     ratio
#> 1 Sepal.Length  TRUE 3.7747543
#> 2  Sepal.Width  TRUE 3.7433028
#> 3 Petal.Length  TRUE 3.9240214
#> 4  Petal.Width  TRUE 3.8720391
#> 5        noise FALSE 0.8302615
```
