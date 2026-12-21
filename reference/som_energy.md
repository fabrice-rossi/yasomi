# Energy of a self-organising map

`som_energy()` computes the energy of a fitted self-organising map,
Heskes' (1999) criterion: the weighted mean over the observations of
\$\$\min_j \sum_k h\_{jk} \\x_i - m_k\\^2,\$\$ where \\m_k\\ is the
prototype of unit `k` and \\h\_{jk}\\ the influence of unit `k` on unit
`j` at the given radius, computed with the neighbourhood kernel and the
normalisation of the map (see the section "Neighbourhood kernels" of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)).
The energy is a quantisation error in which each observation is
represented by the neighbourhood of a unit rather than by a single
prototype: it accounts both for the quantisation and for the
organisation of the map. The distortion of
[`distortion_decomposition()`](https://fabrice-rossi.github.io/yasomi/reference/distortion_decomposition.md)
(Vesanto, Sulkava and Hollmén, 2003) keeps instead the best matching
unit of each observation, the unit of its closest prototype: it is never
smaller than the energy.

## Usage

``` r
som_energy(object, new_data = NULL, weights = NULL, radius = NULL, ...)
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

## Value

The energy (a single number) of the map on the data used to fit it if
`new_data` is `NULL`, on `new_data` otherwise. Those data must have been
kept in the fitted map, with `keep_data = TRUE` in
[`fit()`](https://generics.r-lib.org/reference/fit.html), except for a
relational map.

## Details

The unit `j` that minimises the sum is the best matching unit of Heskes'
assignment rule (`assignment = "heskes"` in
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)):
with this rule and unnormalised influences (`normalised = FALSE`), the
batch algorithm minimises the energy at a fixed radius, which decreases
from an assignment to the next (Heskes, 1999); with normalised
influences, the batch update is not the one that minimises the energy,
which can then increase slightly (see the section "Neighbourhood
kernels" of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)).
With unnormalised influences, the sums of the units of the border of the
grid, which have fewer neighbours, have fewer terms: these units
minimise the sum more often than those of the centre. Normalised
influences (the default) avoid this border effect: their sums are
weighted means of the squared distances. The energy depends on the
radius: when the neighbourhood of each unit reduces to the unit itself
(radius 0 with the `"linear"` and `"zero_one"` kernels), it is the
quantisation error of the best matching units (that of
[`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md)
with `new_data`). The distances are computed as for
[`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md);
negative squared distances are replaced by zero, with a warning. They
are given by the relational formula or by a kernel that is not positive
semi-definite.

## References

Heskes, T. (1999) Energy functions for self-organizing maps, in: E. Oja
and S. Kaski (eds.), *Kohonen Maps*, Elsevier, pp. 303–315.

Vesanto, J., Sulkava, M. and Hollmén, J. (2003) On the decomposition of
the self-organizing map distortion measure, in: *Proceedings of the
Workshop on Self-Organizing Maps (WSOM'03)*, Hibikino, Kitakyushu,
Japan, pp. 11–16.

## See also

Other quality measures:
[`distortion_decomposition()`](https://fabrice-rossi.github.io/yasomi/reference/distortion_decomposition.md),
[`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md),
[`quantisation_error.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md),
[`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md),
[`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md),
[`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md)

## Examples

``` r
X <- scale(na.omit(countries[, 8:26]))
model <- som_model(som_grid(8, 6, topology = "hexagonal"),
  neighbourhood = "linear", assignment = "heskes", min_radius = 1
)
map <- fit(model, X)
som_energy(map)
#> [1] 7.397586

# the energy decreases with the radius, down to the quantisation error
sapply(c(3, 2, 1, 0), function(radius) som_energy(map, radius = radius))
#> [1] 12.016968  9.249814  7.397586  5.842335
quantisation_error(map, X)
#> [1] 5.842335
```
