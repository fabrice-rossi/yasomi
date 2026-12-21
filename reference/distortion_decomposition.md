# Decomposition of the distortion of a self-organising map

`distortion_decomposition()` computes the distortion of a fitted
self-organising map and splits it into three terms, unit by unit
(Vesanto, Sulkava and Hollmén, 2003): the local data variance, which
measures the quantisation of the data, the neighbourhood variance, which
measures the cost of the organisation of the map, and the neighbourhood
bias, the stress between the two.

## Usage

``` r
distortion_decomposition(
  object,
  new_data = NULL,
  weights = NULL,
  radius = NULL,
  ...
)

# S3 method for class 'som_distortion_decomposition'
format(x, ...)

# S3 method for class 'som_distortion_decomposition'
print(x, ...)

# S3 method for class 'som_distortion_decomposition'
glance(x, ...)

# S3 method for class 'som_distortion_decomposition'
tidy(x, ...)
```

## Arguments

- object:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)).

- new_data:

  optional new observations, represented as for
  [predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md).

- weights:

  optional weights of the observations, which act as replication counts,
  as in [`fit()`](https://generics.r-lib.org/reference/fit.html):
  weights of the observations of `new_data` or, without `new_data`, of
  the training observations, replacing those used to fit the map (by
  default, the weights of the training data are used).

- radius:

  the radius of the neighbourhood (by default, the last radius of the
  training).

- ...:

  additional arguments passed to
  [predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)
  with `new_data`: `new_data_norms` for a kernel map.

- x:

  an object of class `"som_distortion_decomposition"`.

## Value

An object of class `"som_distortion_decomposition"`, a list with
components:

- `units`: a data frame with one row per unit and columns `unit`,
  `weight` (the share of the total weight of the observations in the
  cell of the unit), `local_variance`, `neighbourhood_variance`,
  `neighbourhood_bias` and `distortion` (the contribution of the cell to
  the distortion), the last four divided by the total weight;

- `radius`: the radius of the neighbourhood;

- `neighbourhood`: the neighbourhood kernel of the map;

- `normalised`: whether its influences are normalised;

- `grid`: the prior structure of the map.

[`glance()`](https://generics.r-lib.org/reference/glance.html) gives the
radius, the kernel, its normalisation and the totals of the distortion
and of its terms (one row),
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) the units;
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_distortion_decomposition.md)
draws the terms on the map.

## Details

The distortion is the weighted mean over the observations of \$\$\sum_j
h\_{b_i j} \\x_i - m_j\\^2,\$\$ where \\b_i\\ is the best matching unit
of the observation \\x_i\\, the unit of its closest prototype (for the
training data, its unit in the map), \\m_j\\ the prototype of unit `j`
and \\h\_{cj}\\ the influence of unit `j` on unit `c` at the given
radius, computed with the neighbourhood kernel and the normalisation of
the map (see the section "Neighbourhood kernels" of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)).
The energy of
[`som_energy()`](https://fabrice-rossi.github.io/yasomi/reference/som_energy.md)
(Heskes, 1999) replaces the best matching unit by the unit that
minimises the sum: the distortion is never smaller than the energy, and
equals it when the best matching unit of each observation minimises its
sum, as at radius 0 with the `"linear"` and `"zero_one"` kernels, where
both are the quantisation error.

The cell of a unit \\c\\ holds the observations of which it is the best
matching unit. The contribution of the cell to the distortion is the sum
of three terms, where \\W_c\\ is the total weight of the observations of
the cell, \\\bar{x}\_c\\ their weighted mean, \\H_c = \sum_j h\_{cj}\\
the sum of the influences on the unit and \\\bar{m}\_c = \sum_j h\_{cj}
m_j / H_c\\ the mean of the prototypes weighted by these influences:

- the local data variance, \\H_c \sum_i w_i \\x_i - \bar{x}\_c\\^2\\,
  the spread of the observations of the cell around their mean: the
  quantisation of the data, whatever the organisation of the map;

- the neighbourhood variance, \\W_c \sum_j h\_{cj} \\m_j -
  \bar{m}\_c\\^2\\, the spread of the prototypes in the neighbourhood of
  the unit: the cost of the organisation, which grows when neighbouring
  units have distant prototypes, and with the radius;

- the neighbourhood bias, \\W_c H_c \\\bar{x}\_c - \bar{m}\_c\\^2\\, the
  distance between the mean of the observations of the cell and the
  weighted mean of the prototypes of its neighbourhood.

The sum \\H_c\\ weights the local data variance and the bias of the
cell. With normalised influences (`normalised = TRUE` in
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
the default), \\H_c = 1\\: all the cells count the same, and the local
data variance is the sum of squares within the cells, a quantisation
error measured from the means of the cells rather than from their
prototypes. With unnormalised influences (`normalised = FALSE`, as in
Vesanto et al.), \\H_c\\ is smaller for the units of the border of the
grid, which have fewer neighbours: their cells count less than those of
the centre, a border effect that Vesanto et al. observe on these two
terms. The normalisation is part of the specification of the map, given
to
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
before the training.

The terms depend on the neighbourhood kernel, on its normalisation and
on the radius: the decompositions of two maps are comparable when these
are the same, which
[`glance()`](https://generics.r-lib.org/reference/glance.html) reports.

The identity is exact: it applies twice the decomposition of a sum of
squares into a variance and a squared bias. As in
[`som_energy()`](https://fabrice-rossi.github.io/yasomi/reference/som_energy.md),
the contributions are divided by the total weight of the observations,
so that the distortion is the sum of the three terms over the units.
With missing values, the terms are computed variable by variable on the
observed values, as the distances skip the missing ones, and their sum
is still the distortion.

For relational and kernel maps, the terms are computed from the
coefficients of the prototypes, with the squared dissimilarities or the
kernel between the training observations: the map must keep its data
(`keep_data = TRUE` in
[`fit()`](https://generics.r-lib.org/reference/fit.html)), and new data
are not supported, as they do not give the dissimilarities between the
new observations. When the dissimilarities are not Euclidean (or the
kernel not positive semi-definite), the terms can be negative, and their
sum differs from the distortion, which replaces the negative squared
distances by zero.

## References

Vesanto, J., Sulkava, M. and Hollmén, J. (2003) On the decomposition of
the self-organizing map distortion measure, in: *Proceedings of the
Workshop on Self-Organizing Maps (WSOM'03)*, Hibikino, Kitakyushu,
Japan, pp. 11–16.

Heskes, T. (1999) Energy functions for self-organizing maps, in: E. Oja
and S. Kaski (eds.), *Kohonen Maps*, Elsevier, pp. 303–315.

## See also

Other quality measures:
[`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md),
[`quantisation_error.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md),
[`som_energy()`](https://fabrice-rossi.github.io/yasomi/reference/som_energy.md),
[`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md),
[`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md),
[`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md)

## Examples

``` r
X <- scale(na.omit(countries[, 8:26]))
model <- som_model(som_grid(8, 6, topology = "hexagonal"), min_radius = 1)
map <- fit(model, X)
decomposition <- distortion_decomposition(map)
decomposition
#> 
#> ── Decomposition of the distortion of a self-organising map ──
#> 
#> • 48 units, radius 1.
#> • Neighbourhood: gaussian kernel, normalised.
#> • Distortion: 6.223.
#> • Local data variance (quantisation): 3.004 (48.3%).
#> • Neighbourhood variance (organisation): 1.338 (21.5%).
#> • Neighbourhood bias: 1.881 (30.2%).
glance(decomposition)
#>   radius neighbourhood normalised distortion local_variance
#> 1      1      gaussian       TRUE   6.222744       3.003717
#>   neighbourhood_variance neighbourhood_bias
#> 1               1.337708           1.881318
head(tidy(decomposition))
#>   unit      weight local_variance neighbourhood_variance neighbourhood_bias
#> 1    1 0.024793388     0.43692127             0.03874279         0.13478154
#> 2    2 0.033057851     0.09589618             0.07491776         0.11440513
#> 3    3 0.008264463     0.00000000             0.01732113         0.04575174
#> 4    4 0.033057851     0.06017184             0.04483589         0.06119700
#> 5    5 0.016528926     0.02523692             0.02728231         0.02177586
#> 6    6 0.016528926     0.05260436             0.03940682         0.03518620
#>   distortion
#> 1 0.61044560
#> 2 0.28521907
#> 3 0.06307287
#> 4 0.16620472
#> 5 0.07429510
#> 6 0.12719738

# the distortion is never smaller than the energy
som_energy(map)
#> [1] 6.186275

# the cost of the organisation grows with the radius
do.call(rbind, lapply(c(0, 1, 2, 3), function(radius) {
  glance(distortion_decomposition(map, radius = radius))
}))
#>   radius neighbourhood normalised distortion local_variance
#> 1      0      gaussian       TRUE   4.187474       3.003717
#> 2      1      gaussian       TRUE   6.222744       3.003717
#> 3      2      gaussian       TRUE   8.341070       3.003717
#> 4      3      gaussian       TRUE  10.619168       3.003717
#>   neighbourhood_variance neighbourhood_bias
#> 1             0.08983284           1.093924
#> 2             1.33770832           1.881318
#> 3             2.59838127           2.738971
#> 4             3.89017429           3.725276
```
