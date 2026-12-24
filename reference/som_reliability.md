# Reliability of a self-organising map

`som_reliability()` assesses how reproducible a self-organising map is,
by fitting it to bootstrap samples of the data (de Bodt, Cottrell and
Verleysen, 2002): a reliable map keeps the observations that are close
on its grid together, has a stable quantisation error, and, when the
units are grouped into super-clusters, stable super-clusters.

## Usage

``` r
som_reliability(
  model,
  data,
  n_boot = 100,
  weights = NULL,
  radius = 1,
  clusters = NULL,
  measures = c("quantisation_error", "topographic_error", "kaski_lagus_error"),
  diagonals = FALSE,
  verbose = FALSE
)

# S3 method for class 'som_reliability'
format(x, ...)

# S3 method for class 'som_reliability'
glance(x, ...)

# S3 method for class 'som_reliability'
print(x, ...)
```

## Arguments

- model:

  the specification of the map, created by
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
  or
  [`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)
  (see the section "Generative topographic mapping"), or of a k-means,
  created by
  [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)
  (see the section "k-means").

- data:

  the data, as for
  [`fit()`](https://generics.r-lib.org/reference/fit.html): a matrix or
  data frame of observations (whose factors are coded as by
  [`fit()`](https://generics.r-lib.org/reference/fit.html)), a `"dist"`
  object or a kernel matrix.

- n_boot:

  the number of bootstrap samples.

- weights:

  optional weights of the observations, as for
  [`fit()`](https://generics.r-lib.org/reference/fit.html).

- radius:

  the largest distance on the grid between the units of two observations
  that are neighbours; for a GTM, between their posterior means (by
  default a tenth of the diameter of the grid).

- clusters:

  `NULL` (default) or a function that groups the units of a fitted map
  into super-clusters: it takes a fitted map and returns an object of
  class `"som_super_cluster"` with a cut (see
  [`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md))
  or a vector with the super-cluster of each unit.

- measures:

  the errors computed on the bootstrap maps: one or more of
  `"quantisation_error"`, `"topographic_error"` and
  `"kaski_lagus_error"` (default, all of them); for a GTM, see its
  section.

- diagonals:

  whether the diagonal units of a rectangular grid are neighbours, for
  the topographic error and the error of Kaski and Lagus (see
  [`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md)).
  The neighbourhood frequencies depend on `radius` only.

- verbose:

  whether to show a progress bar.

- x:

  an object of class `"som_reliability"`.

- ...:

  not used.

## Value

`som_reliability()` returns an object of class `"som_reliability"`, a
list with components

- `reference`: the map fitted to the whole data;

- `frequency`: the square matrix of the neighbourhood frequencies of the
  pairs of observations;

- `chance`: the probability that two observations are neighbours by
  chance, averaged over the bootstrap maps;

- `significant`: the proportion of the pairs of observations whose
  neighbourhood frequency differs significantly from chance;

- `observations`: a data frame with one row per observation (named as
  the observations of `data`, when they have unique names), with its
  index (`observation`), its unit on the reference map (`unit`) and its
  `stability` (`NA` without neighbours on the reference map);

- `errors`: a data frame with one row per measure and bootstrap map and
  columns `boot`, `measure` (one of `measures`), `in_bag` and
  `out_of_bag` (the errors on the observations of the sample and on the
  other ones, `NA` when the sample contains all the observations);

- `clusters`: with `clusters`, a data frame with one row per
  super-cluster of the reference map and columns `super_cluster`,
  `jaccard` (the mean Jaccard similarity) and `dissolved` (the
  proportion of the bootstrap maps on which the similarity is below
  0.5); `NULL` otherwise;

- `jaccard`: with `clusters`, the matrix of the Jaccard similarities,
  one row per bootstrap map and one column per super-cluster;

- `n_boot`, `radius` and `diagonals`: the arguments.

[`glance()`](https://generics.r-lib.org/reference/glance.html) returns a
data frame with one row and columns `n_boot`, `radius`, `chance`,
`significant`, `stability` (the mean stability of the observations),
then for each measure (`quantisation_error`, `topographic_error` and
`kaski_lagus_error`) its value on the reference map and its means over
the bootstrap maps in and out of the bag (e.g.
`quantisation_error_in_bag` and `quantisation_error_out_of_bag`), `NA`
when it is not in `measures`, and `jaccard` (the mean stability of the
super-clusters, `NA` without `clusters`).

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly and
[`format()`](https://rdrr.io/r/base/format.html) a character vector.

## Details

Each bootstrap sample draws `n` observations with replacement among the
`n` observations of `data`; the map specified by `model` is fitted to
it, as the numbers of times the observations are drawn multiply their
weights (the observations left out of the sample have a null weight,
which is equivalent to removing them). All the observations are then
assigned to the units of the map, which gives:

- the *neighbourhood frequencies*: for each pair of observations, the
  proportion of the maps on which their units are at most `radius` apart
  on the grid (0: the same unit; 1: the same or neighbouring units).
  Under a random assignment to the units, this frequency would follow a
  binomial distribution, with the probability that two observations are
  neighbours by chance given by the numbers of observations of the
  units; the proportion of the pairs whose frequency differs from chance
  (a two-sided binomial test at the 5% level) measures the stability of
  the map as a whole, following de Bodt et al. (2002);

- the *stability of each observation*: the mean frequency with which the
  observations that are its neighbours on the map fitted to the whole
  data (the reference map) remain its neighbours on the bootstrap maps,
  1 when they always stay together;

- the *errors* of the bootstrap maps (`measures`): the quantisation
  error, which measures how well the prototypes represent the
  observations, and the topographic error and the error of Kaski and
  Lagus, which measure how well the map preserves the topology of the
  data (see
  [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md),
  [`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md)
  and
  [`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)),
  on the observations of the sample and on those left out of it (out of
  the bag), to compare with the errors of the reference map: a map whose
  errors grow out of the bag fits the particular sample rather than the
  data;

- with `clusters`, the *stability of the super-clusters* of the
  reference map: for each one, the mean over the bootstrap maps of its
  largest Jaccard similarity with their super-clusters, computed on the
  observations of the sample (Hennig, 2007). A super-cluster whose mean
  similarity is below 0.5 is dissolved, one above 0.75 is stable, as a
  rule of thumb.

[`glance()`](https://generics.r-lib.org/reference/glance.html)
summarises the results in one row, to compare maps, for instance of
different sizes: larger maps have smaller quantisation errors, but their
neighbourhoods are less stable and the gap between the errors in and out
of the bag grows.

The test of the neighbourhood frequencies needs enough bootstrap
samples: a pair of observations that are never neighbours differs from
chance only when \\(1 - p)^B \< 0.025\\, for a probability \\p\\ of
being neighbours by chance and \\B\\ samples (e.g. at least 57 samples
when \\p = 0.0625\\), so that the proportion of pairs that differ from
chance is only comparable between maps with the same number of samples.
The neighbourhood frequencies form a square matrix with one row and one
column per observation, which limits the method to data sets of a few
thousand observations. The error of Kaski and Lagus needs the shortest
paths between all the units, whose cost grows as the cube of their
number: on large maps, leave it out of `measures`.

## k-means

With a specification created by
[`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md),
the bootstrap measures the stability of the clusters of a k-means. Two
observations are then neighbours when they are in the same cluster:

- `frequency` holds, for each pair of observations, the proportion of
  the bootstrap clusterings that put them in the same cluster;

- the stability of an observation is the mean of these frequencies over
  the other observations of its cluster in the clustering of the whole
  data;

- the stability of each cluster is its mean Jaccard similarity with the
  clusters of the bootstrap clusterings, as for the super-clusters of a
  map (Hennig, 2007). `clusters` is not needed: it can group the
  clusters, as the units of a map;

- only the quantisation error is measured. `radius`, `measures` and
  `diagonals` are not used.

Each clustering is the best of the starts of the specification (see
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.kmeans_model.md)).
The result has class `"kmeans_reliability"` before `"som_reliability"`.
Its `reference` is the k-means of the whole data, and the columns `unit`
of `observations` and `super_cluster` of `clusters` are named `cluster`.
Compare numbers of clusters by the stabilities of their clusters: a
cluster of stability below 0.5 is not found again in the samples.

## Generative topographic mapping

With a specification created by
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
the observations are placed at their posterior means (see
[`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)),
which use all their responsibilities, where a self-organising map places
them on their units:

- two observations are neighbours when their posterior means are at most
  `radius` apart in the latent space, in spacings of the latent grid
  (between the nearest copies along a direction that wraps, along the
  great circle on a sphere). By default, `radius` is a tenth of the
  diameter of the grid: the grid of a GTM is much finer than that of a
  self-organising map, and a radius of 1 would leave almost no
  neighbours;

- the probability that two observations are neighbours by chance is the
  proportion of the pairs of observations that are neighbours on each
  map, as for a self-organising map;

- `measures` are `"log_likelihood"`, the mean log-likelihood of the
  observations (see
  [logLik()](https://fabrice-rossi.github.io/yasomi/reference/logLik.gtm_fit.md)),
  and `"quantisation_error"` by default; `"topographic_error"` and
  `"kaski_lagus_error"` on request. A GTM whose log-likelihood falls out
  of the bag fits the sample rather than the data;

- the super-cluster of an observation is its most probable one (see
  [predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_super_cluster.md)).

The reference map gives the warnings of
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md);
those of the bootstrap maps are not shown. The result has class
`"gtm_reliability"` before `"som_reliability"`, and
[`glance()`](https://generics.r-lib.org/reference/glance.html) gives the
columns `log_likelihood`, `log_likelihood_in_bag` and
`log_likelihood_out_of_bag` before those of the errors.

## References

de Bodt, E., Cottrell, M. and Verleysen, M. (2002) Statistical tools to
assess the reliability of self-organizing maps, *Neural Networks*,
15(8–9), 967–978.

Hennig, C. (2007) Cluster-wise assessment of cluster stability,
*Computational Statistics & Data Analysis*, 52(1), 258–271.

## See also

[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_reliability.md)
to display the results.

Other quality measures:
[`distortion_decomposition()`](https://fabrice-rossi.github.io/yasomi/reference/distortion_decomposition.md),
[`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md),
[`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md),
[`som_energy()`](https://fabrice-rossi.github.io/yasomi/reference/som_energy.md),
[`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md),
[`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md)

## Examples

``` r
X <- scale(iris[1:4])
model <- som_model(som_grid(6, 5, topology = "hexagonal"))
reliability <- som_reliability(model, X,
  n_boot = 20,
  clusters = function(map) super_cluster(map, k = 3)
)
reliability
#> 
#> ── Reliability of a self-organising map ──
#> 
#> • 20 bootstrap samples; neighbours: units at most 1 apart.
#> • Pairs of observations neighbours by chance: 18.7%; pairs whose neighbourhood
#>   differs from chance: 82.5%.
#> • Mean stability of the neighbourhoods of the observations: 0.764.
#> • Quantisation error: 0.14 (whole data), 0.1295 in the bag and 0.2632 out of
#>   the bag (means).
#> • Topographic error: 0.03333 (whole data), 0.07867 in the bag and 0.1176 out of
#>   the bag (means).
#> • Kaski-Lagus error: 1.048 (whole data), 1.039 in the bag and 1.274 out of the
#>   bag (means).
#> • Stability of the super-clusters (mean Jaccard similarity): 0.97, 0.74, and
#>   0.52.
reliability$clusters
#>   super_cluster   jaccard dissolved
#> 1             1 0.9715931       0.0
#> 2             2 0.7383967       0.2
#> 3             3 0.5209298       0.5
glance(reliability)
#>   n_boot radius  chance significant stability quantisation_error
#> 1     20      1 0.18728   0.8246085 0.7640998          0.1399841
#>   quantisation_error_in_bag quantisation_error_out_of_bag topographic_error
#> 1                 0.1295159                     0.2631911        0.03333333
#>   topographic_error_in_bag topographic_error_out_of_bag kaski_lagus_error
#> 1               0.07866667                    0.1175786          1.048003
#>   kaski_lagus_error_in_bag kaski_lagus_error_out_of_bag   jaccard
#> 1                 1.039095                     1.274066 0.7436399

# the stability of the clusters of a k-means
som_reliability(kmeans_model(3), X, n_boot = 20)
#> 
#> ── Reliability of a k-means clustering ──
#> 
#> • 20 bootstrap samples.
#> • Pairs of observations in the same cluster by chance: 34.1%; pairs that differ
#>   from chance: 90.9%.
#> • Mean stability of the observations, which stay with those of their cluster:
#>   0.928.
#> • Quantisation error: 0.9259 (whole data), 0.9145 in the bag and 1.005 out of
#>   the bag (means).
#> • Stability of the clusters (mean Jaccard similarity): 1.00, 0.86, and 0.87.

# a generative topographic mapping
som_reliability(gtm_model(som_grid(14, 10)), X, n_boot = 10)
#> 
#> ── Reliability of a generative topographic mapping ──
#> 
#> • 10 bootstrap samples; neighbours: posterior means at most 1.72 apart.
#> • Pairs of observations neighbours by chance: 12.1%; pairs whose neighbourhood
#>   differs from chance: 13.3%.
#> • Mean stability of the neighbourhoods of the observations: 0.697.
#> • Log-likelihood: -3.208 (whole data), -3.132 in the bag and -3.965 out of the
#>   bag (means).
#> • Quantisation error: 0.1611 (whole data), 0.1601 in the bag and 0.2436 out of
#>   the bag (means).
```
