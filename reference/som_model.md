# Specify a self-organising map

`som_model()` describes a self-organising map (SOM) independently of the
data: its prior structure, its neighbourhood, the schedule of its radii,
its training algorithm and the initialisation of its prototypes.
[`fit()`](https://generics.r-lib.org/reference/fit.html) fits the map to
data; [`update()`](https://rdrr.io/r/stats/update.html) changes some of
its arguments.

## Usage

``` r
som_model(
  grid,
  neighbourhood = c("gaussian", "linear", "zero_one"),
  normalised = TRUE,
  assignment = c("single", "heskes"),
  max_radius = NULL,
  min_radius = 0,
  steps = NULL,
  decrease = c("power", "linear", "letremy"),
  algorithm = som_batch(),
  init = som_init_pca(),
  scaling = c("none", "centre", "unit_variance"),
  factors = c("balanced", "raw", "standardised", "famd"),
  ordered = c("indicators", "integer")
)
```

## Arguments

- grid:

  the prior structure of the map, an object of class `"som_grid"` (see
  [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)).

- neighbourhood:

  the neighbourhood kernel that transforms distances in the prior
  structure into influences, `"gaussian"` (default), `"linear"` or
  `"zero_one"` (see the section "Neighbourhood kernels").

- normalised:

  whether the influences are normalised (default, see the section
  "Neighbourhood kernels"). With the `"single"` assignment rule, it
  changes the energy and the distortion of the map, not its training.

- assignment:

  the rule that computes the best matching unit of an observation during
  training, `"single"` (default) or `"heskes"` (see the section
  "Assignment rules").

- max_radius:

  the initial neighbourhood radius (two thirds of the diameter of the
  prior structure plus one by default, half its largest dimension with
  Letrémy's schedule).

- min_radius:

  the final neighbourhood radius (0 by default), at most
  `max_radius - 1` with the `"power"` decrease and 0 with the
  `"letremy"` one (see the section "Annealing and radii").

- steps:

  the number of radii used during the annealing (by default, it depends
  on the algorithm, see the section "Annealing and radii").

- decrease:

  the formula that generates the `steps` radii from `max_radius` to
  `min_radius`, `"power"` (default), `"linear"` or `"letremy"` (see the
  section "Annealing and radii").

- algorithm:

  the training algorithm, as given by
  [`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md)
  (default),
  [`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md)
  or, for dissimilarities,
  [`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md).

- init:

  the initialisation of the prototypes, as given by
  [`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
  (default),
  [`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
  [`som_init_layout()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
  or
  [`som_init_given()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md);
  a matrix of prototypes or a fitted map are also accepted, as with
  [`som_init_given()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md).

- scaling:

  the scaling of vector data before the training (see the section
  "Scaling"): `"none"` (default), `"centre"` or `"unit_variance"`.

- factors:

  the coding of the factors of the data (see the section "Factors"):
  their indicators `"balanced"` (default), `"raw"`, `"standardised"` or
  weighted as in the factorial analysis of mixed data (`"famd"`).

- ordered:

  the coding of the ordered factors: the indicators of their levels, as
  the other factors (`"indicators"`, default), or their integer codes
  (`"integer"`).

## Value

An object of class `"som_model"`, a list with components `grid`,
`neighbourhood`, `normalised`, `assignment`, `max_radius`, `min_radius`,
`steps`, `decrease`, `algorithm`, `init`, `scaling`, `factors` and
`ordered`, with their defaults resolved, `radii`, the radii of the
annealing, and `args`, the arguments as given (used by
[`update()`](https://rdrr.io/r/stats/update.html)).

## Details

The batch algorithm (Kohonen, 2001), the default, alternates the
assignment of every observation to its best matching unit and the
replacement of every prototype by a weighted mean of the observations,
in which the weight of an observation depends on the distance in the
prior structure between the unit of the prototype and the unit of the
observation (see
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md)).
The online algorithm presents the observations one at a time and moves
the prototypes towards each one (see
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md)).
[`fit()`](https://generics.r-lib.org/reference/fit.html) gives the
variants for dissimilarities and kernels.

Some defaults depend on the other arguments: the radii, the number of
radii, the normalisation. They are resolved when the specification is
created, and again by [`update()`](https://rdrr.io/r/stats/update.html),
so that printing a specification shows the radii that will be used.

## Annealing and radii

The neighbourhood radius decreases from `max_radius` to `min_radius`
through \\S\\ = `steps` values \\r_1, \ldots, r_S\\, stored in the
`radii` component of the specification. With \\R\_{max}\\ =
`max_radius`, \\R\_{min}\\ = `min_radius` and `decrease = "power"`
(default), \$\$r_k = R\_{max}\left(\frac{R\_{min} + 1}{R\_{max}}
\right)^{(k - 1)/(S - 1)} - 1,\$\$ which decreases geometrically from
\\R\_{max} - 1\\ to \\R\_{min}\\, so that `min_radius` must not exceed
`max_radius - 1`; with `decrease = "linear"`, the radii are evenly
spaced from \\R\_{max}\\ to \\R\_{min}\\.

With `decrease = "letremy"`, the radii follow the schedule of Letrémy's
SAS programs (Letrémy, 2005), as in SOMbrero. Step \\k\\ starts at the
fraction \\u = (k - 1) / S\\ of the training, and its radius is \$\$r_k
= \left\lceil \frac{R\_{max}}{1 + 4 (R\_{max} - 1) u} \right\rceil\$\$
in the first half of the training (\\u \< 1/2\\), from \\R\_{max}\\ down
to 1, then 1/2 until \\u = 3/4\\, then 0: the radii repeat, and the last
quarter of the training updates the best matching units only.
`min_radius` must be 0. With the zero-one kernel and Letrémy's distance
(see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)),
the radius 1/2 moves a unit and its four direct neighbours. Letrémy's
online algorithm, for `n` observations, is \`som_model(som_grid(xdim,
ydim, distance = "letremy"), neighbourhood = "zero_one", decrease =
"letremy", algorithm = som_online(iterations = 5

- n, half_life = 5 \* xdim \*
  ydim))`, whose learning rate at presentation \eqn{t} is \eqn{0.3 / (1 + 0.2 t / K)}{0.3 / (1 + 0.2 t / K)} for \eqn{K} units. Its radius changes at each presentation, the radii of yasomi at each of the `steps`steps: a larger`steps\`
  follows the schedule more closely.

The default `max_radius` is two thirds of the diameter of the prior
structure plus one (see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)),
or, with `decrease = "letremy"`, half the largest dimension of the grid
rounded down (at least 1, as in Letrémy's programs); the default
`min_radius` is 0. The default number of radii depends on the algorithm:
`max(20, ceiling(5 * max_radius))` with the `"continuous"` annealing of
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md)
and with
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md),
and `max(2, ceiling(2 * max_radius))` with the `"stepwise"` annealing of
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md).

The default `max_radius` is large: the first updates draw the prototypes
towards the centre of the data, to less than half of the spread of a PCA
initialisation, then the map unfolds as the radius decreases (see the
spread of the prototypes in
[`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md)).
This contraction keeps the arrangement of the PCA initialisation, and it
is what organises a map initialised at random. After a PCA
initialisation, a smaller `max_radius` shortens the training, lowers the
quantisation error a little and raises the topographic error, without
improving the map consistently (see
[`vignette("quality", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/quality.md)).

## Neighbourhood kernels

The influence of a unit on another unit at distance \\d\\ in the prior
structure, for a radius \\r\\, is given by the neighbourhood kernel:

- `"gaussian"` (default): \\\exp(\ln(0.01) d^2 / (r + 1)^2)\\, which
  equals 0.01 at \\d = r + 1\\;

- `"linear"`: \\1 - d / (r + 1)\\ when \\d \< r + 1\\, 0 otherwise;

- `"zero_one"`: 1 when \\d \le r\\, 0 otherwise.

The distances \\d\\ are those of the prior structure (see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)).
The zero-one kernel with Letrémy's distance
(`som_grid(distance = "letremy")`) gives Letrémy's neighbourhood
(Letrémy, 2005; SOMbrero): the units within the radius, in the maximum
distance, all move by the full learning rate, and the radius 1/2 keeps
the four direct neighbours of a unit only.

When `normalised` is `TRUE` (default), the influences of the units on a
given unit are divided by their sum, in Heskes' assignment rule (see the
section "Assignment rules"), in the energy
([`som_energy()`](https://fabrice-rossi.github.io/yasomi/reference/som_energy.md))
and in the distortion
([`distortion_decomposition()`](https://fabrice-rossi.github.io/yasomi/reference/distortion_decomposition.md)),
so that the units of the border of the grid, which have fewer
neighbours, count as much as the others. With unnormalised influences,
the sums of Heskes' rule and of the energy have fewer terms for the
units of the border, which minimise them more often, and the cells of
these units weigh less in the distortion. The updates of the prototypes,
batch and online, use the unnormalised influences: the batch update of a
prototype is a mean of the observations weighted by the influences on
its unit, in which dividing these influences by their sum would change
nothing. With the single assignment rule, `normalised` therefore changes
the energy and the distortion of a map, not its training. The update
that minimises the energy with normalised influences for fixed
assignments would instead weight each observation by the inverse of the
sum of the influences of its own unit (Heskes, 1999), giving more weight
to the units of the border of the grid, which have fewer neighbours;
yasomi does not implement it, so that with normalised influences the
energy can increase slightly from an epoch to the next at a fixed
radius. The vignette on grids
([`vignette("grids", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/grids.md))
illustrates the three kernels.

## Assignment rules

With the `"single"` assignment rule (default), the best matching unit of
an observation is the unit of its closest prototype. With Heskes' rule
(`"heskes"`, Heskes, 1999), it is the unit \\u\\ that minimises the sum
over the units \\v\\ of the influence of \\u\\ on \\v\\ times the
squared distance between the observation and the prototype of \\v\\: the
prototype of the best matching unit and the prototypes of its neighbours
must all be close to the observation. Heskes' rule is implemented for
vector data only. With unnormalised influences (`normalised = FALSE`),
the setting of Heskes (1999), the batch algorithm minimises the energy
at a fixed radius (see
[`som_energy()`](https://fabrice-rossi.github.io/yasomi/reference/som_energy.md)),
but the units of the border of the grid, which have fewer neighbours,
have smaller sums and attract the observations.

## Scaling

With `scaling = "centre"`,
[`fit()`](https://generics.r-lib.org/reference/fit.html) centres the
variables of vector data on their (weighted) means before the training;
with `scaling = "unit_variance"`, it also divides them by their
(weighted) standard deviations, so that all the variables have the same
influence on the map (a constant variable is only centred). The fitted
map keeps these centres and scales in its `scaling` component: its
prototypes, and the data it keeps, are in the space of the scaled data,
and [`predict()`](https://rdrr.io/r/stats/predict.html) and the measures
computed on new data scale them in the same way. Given initial
prototypes
([`som_init_given()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md))
must be in the space of the scaled data. Dissimilarities and kernel
matrices cannot be scaled (see the `cosine` argument of
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)).

## Factors

[`fit()`](https://generics.r-lib.org/reference/fit.html) codes the
factors of a data frame (or of a formula), and its character and logical
columns, by the indicators of their levels: one column per level present
in the training data, named `<variable>_<level>`, all missing when the
factor is missing. The weight of a factor against the numerical
variables depends on the coding of its indicators \\I_k\\, with \\p_k\\
the (weighted) proportion of the level \\k\\:

- `"balanced"` (default): the indicators divided by the square root of
  the sum of their variances (about \\1 - \sum_l p_l^2\\), so that every
  factor has the total variance of a standardised numerical variable,
  whatever its number of levels, and that all its levels are at the same
  distance from each other;

- `"raw"`: the indicators themselves, the simple matching of Gower's
  coefficient; a factor weighs \\1 - \sum_l p_l^2\\, at most 1, less
  when one level dominates;

- `"standardised"`: the indicators centred and divided by their standard
  deviations, as [`scale()`](https://rdrr.io/r/base/scale.html) does: a
  factor of \\K\\ levels weighs \\K\\ standardised variables;

- `"famd"`: \\(I_k - p_k) / \sqrt{p_k}\\, the coding of the factorial
  analysis of mixed data (Pagès, 2004), whose distances are those of all
  its axes: a factor weighs \\K - 1\\ standardised variables, and the
  levels are as far apart as in correspondence analysis (the chi-squared
  distance), rare levels far from all the others.

The variances are those of the section "Scaling". The indicators are not
scaled by `scaling`, which scales the numerical variables only: with
`scaling = "unit_variance"`, the balanced coding gives every variable,
numerical or factor, the same weight. With `ordered = "integer"`, an
ordered factor is replaced by the integer codes of its levels (1 to
\\K\\, in their order, equally spaced), a numerical variable for
`scaling`. The prototypes hold, for the indicators of a factor, the
(weighted, coded) frequencies of its levels around their units.

The fitted map keeps the coding in its `coding` component, and the
centres and scales of the indicators in its `scaling` component:
[`predict()`](https://rdrr.io/r/stats/predict.html) and the measures
computed on new data code them in the same way. A level unknown to the
map is coded as a missing value, with a warning of class
`"yasomi_warning_novel_level"`, and the observation is assigned by its
other variables. Rare levels are best merged before the fit (e.g. by
[`recipes::step_other()`](https://recipes.tidymodels.org/reference/step_other.html)
or `forcats::fct_lump()`). Other codings are left to dedicated packages:
the factorial coordinates of FactoMineR or PCAmixdata are numerical
data, and Gower's dissimilarity
([`cluster::daisy()`](https://rdrr.io/pkg/cluster/man/daisy.html)) is
fitted by the relational map of
[`fit()`](https://generics.r-lib.org/reference/fit.html).

The tools that work variable by variable take the variables of the user,
a factor as a whole: the adaptive weights of
[`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md)
(one weight per factor),
[`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)
(a factor permuted as a whole),
[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
and
[`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md)
without `data` (a factor described by its levels), and
[`som_impute()`](https://fabrice-rossi.github.io/yasomi/reference/som_impute.md)
(a missing factor imputed by the level of largest proportion in the
prototype).

## References

Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition, Springer Series
in Information Sciences 30, Springer.

Heskes, T. (1999) Energy functions for self-organizing maps, in: E. Oja
and S. Kaski (eds.), *Kohonen Maps*, Elsevier, pp. 303–315.

Letrémy, P. (2005) Programmes basés sur l'algorithme de Kohonen et
dédiés à l'analyse des données, SAS/IML programs.

Pagès, J. (2004) Analyse factorielle de données mixtes, *Revue de
Statistique Appliquée*, 52(4), 93–111.

## See also

[`fit()`](https://generics.r-lib.org/reference/fit.html) to fit the map
to data,
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
to choose its parameters.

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
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md),
[`som_robust()`](https://fabrice-rossi.github.io/yasomi/reference/som_robust.md),
[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md),
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md),
[`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md),
[`update.som_model()`](https://fabrice-rossi.github.io/yasomi/reference/update.som_model.md)

## Examples

``` r
grid <- som_grid(6, 5, topology = "hexagonal")
model <- som_model(grid, max_radius = 3)
model
#> 
#> ── Self-organising map specification ──
#> 
#> • Grid: hexagonal grid of 6 x 5 units, diameter 6.083.
#> • Training: batch algorithm, continuous annealing with 20 radii from 2 down to
#> 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
#> • Initialisation: principal component analysis.
map <- fit(model, scale(iris[1:4]))

# the same model with the stepwise annealing
update(model, algorithm = som_batch(annealing = "stepwise"))
#> 
#> ── Self-organising map specification ──
#> 
#> • Grid: hexagonal grid of 6 x 5 units, diameter 6.083.
#> • Training: batch algorithm, stepwise annealing with 6 radii from 2 down to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
#> • Initialisation: principal component analysis.
```
