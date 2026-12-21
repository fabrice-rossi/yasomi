# Quality of a self-organising map along its training

`training_quality()` follows the training of a self-organising map: for
each assignment of the observations to the units, it gives the radius of
the neighbourhood and quality measures of the prototypes used by the
assignment. The assignments are recorded in the `trace` of the fitted
map (see [`fit()`](https://generics.r-lib.org/reference/fit.html)).
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_training.md)
displays them.

## Usage

``` r
training_quality(object, measures = NULL, diagonals = FALSE)
```

## Arguments

- object:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)).

- measures:

  `NULL` (default) for the quantisation error, the topographic error,
  the error of Kaski and Lagus and the energy, the quantisation error
  alone when the map was fitted without `keep_history = TRUE`; or a
  subset of `"quantisation_error"`, `"topographic_error"`,
  `"kaski_lagus_error"`, `"energy"`, `"distortion"`, `"local_variance"`,
  `"neighbourhood_variance"`, `"neighbourhood_bias"` and `"spread"`.

- diagonals:

  whether the diagonal units of a rectangular grid are neighbours, for
  the topographic error and the error of Kaski and Lagus (see
  [`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md)).

## Value

An object of class `c("som_training", "data.frame")`, with one row per
assignment and columns `assignment` (its index), `step`, `radius`,
`iteration` and `stable` (from the trace of the map, see
[`fit()`](https://generics.r-lib.org/reference/fit.html); for a GTM,
`iteration`, `log_likelihood` and `stable`), then one column per
measure.

## Details

The quantisation error is recorded during the training, in the trace of
every fitted map. The other measures are
[`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md),
[`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)
and
[`som_energy()`](https://fabrice-rossi.github.io/yasomi/reference/som_energy.md).
They are computed from the prototypes used by each assignment, which a
map keeps when it is fitted with `keep_history = TRUE`, and from the
training data, which it must also keep (`keep_data = TRUE`, the
default). The energy is computed at the radius of each assignment: with
Heskes' rule, unnormalised influences (`normalised = FALSE`) and the
stepwise annealing, it decreases from an epoch to the next as long as
the radius does not change (Heskes, 1999).

The distortion (`"distortion"`) and its three terms separate the
quantisation of the data from the cost of the organisation of the map,
at the radius of each assignment. The terms are `"local_variance"`,
`"neighbourhood_variance"` and `"neighbourhood_bias"`. The distortion
and its terms are computed on request only (see
[`distortion_decomposition()`](https://fabrice-rossi.github.io/yasomi/reference/distortion_decomposition.md)).

The spread of the prototypes (`"spread"`) is computed on request only.
It is the root mean squared distance between the prototypes and their
centre of mass, computed from the distances between the prototypes (see
[`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md)),
for every type of data. It shows the contraction of a map in the first
steps of its training: with the default initial radius (see the section
"Annealing and radii" of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)),
the first update draws the prototypes towards the centre of the data, to
less than half of the spread of a PCA initialisation, then the map
unfolds as the radius decreases.

For a generative topographic mapping (see
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)),
each row is an E step of its EM algorithm, which assigns the
observations to their best matching units, the modes of their
responsibilities: the log-likelihood replaces the radius, and the energy
and the distortion, which need a neighbourhood, are not available.

The measures show how the map unfolds: the topographic error is high in
the first assignments, when the prototypes are still close to their
initial values, and decreases while the map organises; in the last
assignments, with small radii, the quantisation error decreases further
while the topographic error can increase again, as the units ignore more
and more their neighbours.

## References

Heskes, T. (1999) Energy functions for self-organizing maps, in: E. Oja
and S. Kaski (eds.), *Kohonen Maps*, Elsevier, pp. 303–315.

## See also

[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_training.md)
to display them.

Other quality measures:
[`distortion_decomposition()`](https://fabrice-rossi.github.io/yasomi/reference/distortion_decomposition.md),
[`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md),
[`quantisation_error.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md),
[`som_energy()`](https://fabrice-rossi.github.io/yasomi/reference/som_energy.md),
[`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md),
[`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md)

## Examples

``` r
X <- scale(na.omit(countries[, 8:26]))
model <- som_model(som_grid(8, 6, topology = "hexagonal"),
  algorithm = som_batch("stepwise")
)
map <- fit(model, X, keep_history = TRUE)
head(training_quality(map))
#>   assignment step   radius iteration stable quantisation_error
#> 1          1    1 5.773503         1  FALSE           7.333012
#> 2          2    1 5.773503         2  FALSE           9.240562
#> 3          3    1 5.773503         3  FALSE           8.219938
#> 4          4    1 5.773503         4  FALSE           8.008919
#> 5          5    1 5.773503         5  FALSE           7.982503
#> 6          6    1 5.773503         6  FALSE           7.945812
#>   topographic_error kaski_lagus_error   energy
#> 1        0.01652893          4.002642 18.90924
#> 2        0.28099174          3.340827 13.88230
#> 3        0.10743802          3.124043 13.37566
#> 4        0.08264463          3.087285 13.37321
#> 5        0.08264463          3.081310 13.38129
#> 6        0.08264463          3.078897 13.39180
tail(training_quality(map, c("quantisation_error", "topographic_error")))
#>    assignment step    radius iteration stable quantisation_error
#> 42         42   11 0.5549848         3   TRUE           3.341481
#> 43         43   12 0.3422006         1  FALSE           2.995783
#> 44         44   12 0.3422006         2   TRUE           2.982960
#> 45         45   13 0.1585338         1  FALSE           2.739116
#> 46         46   13 0.1585338         2   TRUE           2.719291
#> 47         47   14 0.0000000         1   TRUE           2.625070
#>    topographic_error
#> 42        0.09090909
#> 43        0.13223140
#> 44        0.12396694
#> 45        0.22314050
#> 46        0.23966942
#> 47        0.25619835
# the contraction of the map in its first steps
head(training_quality(map, "spread"))
#>   assignment step   radius iteration stable   spread
#> 1          1    1 5.773503         1  FALSE 4.353698
#> 2          2    1 5.773503         2  FALSE 1.732411
#> 3          3    1 5.773503         3  FALSE 2.057388
#> 4          4    1 5.773503         4  FALSE 2.063602
#> 5          5    1 5.773503         5  FALSE 2.061824
#> 6          6    1 5.773503         6  FALSE 2.054879
# the distortion and its terms
tail(training_quality(map, c(
  "distortion", "local_variance", "neighbourhood_variance",
  "neighbourhood_bias"
)))
#>    assignment step    radius iteration stable distortion local_variance
#> 42         42   11 0.5549848         3   TRUE   5.168857       2.646092
#> 43         43   12 0.3422006         1  FALSE   4.418026       2.630212
#> 44         44   12 0.3422006         2   TRUE   4.413811       2.630212
#> 45         45   13 0.1585338         1  FALSE   3.602427       2.609453
#> 46         46   13 0.1585338         2   TRUE   3.591409       2.609453
#> 47         47   14 0.0000000         1   TRUE   2.970524       2.609453
#>    neighbourhood_variance neighbourhood_bias
#> 42              1.1643174         1.35844763
#> 43              1.0163207         0.77149366
#> 44              1.0228342         0.76076520
#> 45              0.7179365         0.27503807
#> 46              0.7259037         0.25605228
#> 47              0.3233688         0.03770276
```
