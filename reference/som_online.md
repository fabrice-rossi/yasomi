# Online training algorithm of a self-organising map

`som_online()` gives the online (stochastic) training algorithm of a
self-organising map and its parameters, for
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md).
The observations are presented one at a time, drawn at random with
replacement (with probabilities proportional to their weights): each one
is assigned to its best matching unit \\c\\, then the prototype of every
unit \\v\\ moves towards it, \$\$m_v \leftarrow m_v + \alpha_t h_r(c, v)
(x - m_v),\$\$ where \\\alpha_t\\ is the learning rate of the
presentation \\t\\ and \\h_r(c, v)\\ the influence of \\c\\ on \\v\\ for
the current radius \\r\\ (Kohonen, 2001).

## Usage

``` r
som_online(
  iterations = NULL,
  learning_rate = 0.3,
  decay = c("inverse", "linear"),
  half_life = NULL,
  cut = 1e-07
)
```

## Arguments

- iterations:

  the number of presentations of observations; by default, the largest
  of 500 times the number of units and 5 times the number of
  observations, resolved by
  [`fit()`](https://generics.r-lib.org/reference/fit.html).

- learning_rate:

  the initial learning rate, in \\(0, 1\]\\.

- decay:

  the decrease of the learning rate, `"inverse"` (default) or
  `"linear"`.

- half_life:

  the number of presentations after which the learning rate is halved,
  with `decay = "inverse"`; by default, a tenth of the number of
  presentations.

- cut:

  the smallest influence taken into account in the updates of the
  prototypes.

## Value

An object of class `"som_online"` and `"som_algorithm"`, a list with
components `iterations`, `learning_rate`, `decay`, `half_life` and `cut`
(`iterations` and `half_life` may be `NULL`, their defaults being
resolved by [`fit()`](https://generics.r-lib.org/reference/fit.html)).

## Details

The `iterations` presentations are divided evenly between the radii of
the annealing schedule of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
from the largest to the smallest. After the presentations of each
radius, all the observations are assigned to the units, which gives a
row of the training trace of the fitted map (see
[`fit()`](https://generics.r-lib.org/reference/fit.html)); the last one
is the final assignment.

The learning rate decreases from `learning_rate` with the number \\t\\
of presentations (starting at 0): with `decay = "inverse"` (default),
\\\alpha_t = \alpha_0 / (1 + t / \tau)\\, where \\\tau\\ = `half_life`
is the number of presentations after which the rate is halved; with
`decay = "linear"`, \\\alpha_t = \alpha_0 (1 - t / T)\\ for \\T\\
presentations.

The updates use the neighbourhood kernel of the specification without
normalisation, so that the prototype of the best matching unit moves by
\\\alpha_t\\; in the training, `normalised` applies to Heskes'
assignment rule only. For dissimilarities and kernels, the prototypes
are linear combinations of the observations, and moving a prototype
towards an observation updates its coefficients; the distances between
the observations and the prototypes are updated incrementally, in
\\O(n)\\ operations per prototype for \\n\\ observations (Olteanu and
Villa-Vialaneix, 2015; Mariette et al., 2017).

The training depends on the random number generator of R: set its seed
with [`set.seed()`](https://rdrr.io/r/base/Random.html) to reproduce a
fit.

## References

Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition, Springer Series
in Information Sciences 30, Springer.

Olteanu, M. and Villa-Vialaneix, N. (2015) On-line relational and
multiple relational SOM, *Neurocomputing*, 147, 15–30.

Mariette, J., Rossi, F., Olteanu, M. and Villa-Vialaneix, N. (2017)
Accelerating stochastic kernel SOM, in: *Proceedings of the 25th
European Symposium on Artificial Neural Networks (ESANN 2017)*, pp.
269–274.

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
[`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md),
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
[`som_robust()`](https://fabrice-rossi.github.io/yasomi/reference/som_robust.md),
[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md),
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md),
[`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md),
[`update.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/update.som_model.md)

## Examples

``` r
som_online()
#> Online algorithm, default number of presentations, learning rate 0.3 with
#> inverse decay.
model <- som_model(som_grid(6, 5, topology = "hexagonal"),
  algorithm = som_online()
)
set.seed(1)
map <- fit(model, scale(iris[1:4]))
map
#> 
#> ── Self-organising map ──
#> 
#> • Grid: hexagonal grid of 6 x 5 units, diameter 6.083.
#> • Training: online algorithm with 26 radii from 4.055 down to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
```
