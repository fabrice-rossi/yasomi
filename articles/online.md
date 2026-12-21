# Online training and large data

yasomi fits self-organising maps (SOM) with the batch algorithm by
default (see
[`vignette("grids", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/grids.md)):
at each epoch, all the observations are assigned to the units, then all
the prototypes are updated at once. Kohonen’s original algorithm is
*online*: it presents the observations one at a time, and moves the
prototypes after each one. This vignette describes the online algorithm,
compares it with the batch one, and fits maps to a larger data set.

``` r

library(yasomi)
library(ggplot2)
library(patchwork)
```

## The online algorithm

[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md)
gives the online algorithm to
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md).
At the presentation \\t\\, an observation \\x\\ is drawn at random among
the \\n\\ observations (with probabilities proportional to their
weights), and assigned to its best matching unit \\c\\; then the
prototype \\m_v\\ of every unit \\v\\ moves towards it: \\ m_v \gets
m_v + \alpha_t \\ h_r(c, v) \\ (x - m_v), \\ where \\h_r(c, v)\\ is the
influence of \\c\\ on \\v\\ for the current radius \\r\\ (the
neighbourhood kernel of the specification, equal to 1 for \\v = c\\),
and \\\alpha_t\\ the learning rate. The learning rate decreases with the
number of presentations, from its initial value \\\alpha_0\\
(`learning_rate`, 0.3 by default): with the default inverse decay, \\
\alpha_t = \frac{\alpha_0}{1 + t / \tau}, \\ where \\\tau\\
(`half_life`) is the number of presentations after which the rate is
halved, a tenth of the presentations by default; with the linear decay,
\\\alpha_t = \alpha_0 (1 - t / T)\\ for \\T\\ presentations. The
presentations are divided evenly between the radii of the annealing
schedule, from the largest to the smallest. The number of presentations
\\T\\ (`iterations`) is by default the largest of 500 times the number
of units and 5 times the number of observations.

The batch algorithm replaces each prototype by the mean of the
observations weighted by the influences of their units, the point where
the average online update vanishes: both algorithms aim at the same
maps, but the online algorithm reaches them through a random sequence of
small steps, whose size decreases. Its result depends on the random
number generator: [`set.seed()`](https://rdrr.io/r/base/Random.html)
makes it reproducible.

## Batch and online maps

We use the `countries` data, as in
[`vignette("yasomi", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md):
19 development indicators for 121 countries, four of them replaced by
their logarithms, all standardised.

``` r

indicators <- names(countries)[8:26]
complete <- countries[complete.cases(countries[indicators]), ]
skewed <- c("gdp_per_capita", "co2_per_capita", "trade", "infant_mortality")
complete[skewed] <- log(complete[skewed])
X <- scale(complete[indicators])
```

The two algorithms fit the same specification, a hexagonal grid of 48
units with the default radii.

``` r

grid <- som_grid(8, 6, topology = "hexagonal")
batch <- fit(som_model(grid), X)
online_model <- som_model(grid, algorithm = som_online())
online_model
#> 
#> ── Self-organising map specification ──
#> 
#> • Grid: hexagonal grid of 8 x 6 units, diameter 8.66.
#> • Training: online algorithm with 34 radii from 5.774 down to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
#> • Initialisation: principal component analysis.
set.seed(1)
online <- fit(online_model, X, keep_history = TRUE)
rbind(batch = glance(batch), online = glance(online))
#>        units observations empty_units quantisation_error topographic_error
#> batch     48          121           3           2.547765         0.1322314
#> online    48          121           1           2.340262         0.1487603
#>        kaski_lagus_error   energy
#> batch           3.815316 2.852383
#> online          3.938526 2.636206
```

The two maps have similar qualities: the online map quantises the data
slightly better, with a slightly larger topographic error. Their full
u-matrices (see
[`vignette("yasomi", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md)),
drawn side by side by patchwork, `&` giving them the same scale, compare
their structures: a small cell per unit, coloured by the mean distance
between its prototype and those of its neighbours, and a cell between
each pair of neighbouring units, coloured by the distance between their
prototypes.

``` r

u_matrices <- function(maps, nrow = 1) {
  distances <- unlist(lapply(maps, function(map) {
    fortify(map, type = "u_matrix", form = "full")$distance
  }))
  wrap_plots(lapply(names(maps), function(name) {
    autoplot(maps[[name]], type = "u_matrix", form = "full") + ggtitle(name)
  }), nrow = nrow, guides = "collect") &
    scale_fill_viridis_c("distance", limits = range(distances))
}
u_matrices(list(batch = batch, online = online))
```

![The full u-matrices of the batch and online maps side by side, small
hexagonal cells from dark purple (small distances) to yellow (large
distances) on a common scale. Both have a valley of small distances on
the left and larger distances on the right. The largest distances of the
batch map, in yellow and green, are at the bottom, left of the middle;
those of the online map, in green, left of the middle and at the bottom
right.](online_files/figure-html/u-matrices-1.png)

Both maps have a valley of small distances on the left, where the rich
countries lie, and larger distances on the right; they place their
largest distances differently, the batch map at the bottom, the online
map in the middle: the two algorithms find the same organisation, not
the same borders.

After the presentations of each radius, all the observations are
assigned to the units: these assignments form the training trace of the
map, and, with `keep_history = TRUE`, the quality measures can be
computed along the training.

``` r

autoplot(online, type = "training")
```

![Five line plots against the 34 assignments of the training: the
radius, decreasing from 5.8 to 0; the quantisation error, decreasing
from about 7.2 to 2.3; the topographic error, irregular between 0 and
0.18 during the first half of the training, then growing to about 0.15;
the error of Kaski and Lagus, close to 3 during the first two thirds of
the training, then growing to 3.9; and the energy, decreasing steadily
from 13 to 2.6. The partition does not change at some of the last
assignments.](online_files/figure-html/training-1.png)

The quantisation error decreases with the radius, while the topology is
best preserved at intermediate radii: the error of Kaski and Lagus and
the topographic error grow during the last radii, when the prototypes
adapt to the local structure of the data.

The online algorithm is random: different seeds give different maps. Ten
online fits have the following quality measures, while the batch
algorithm, initialised on the principal plane of the data, always gives
the same map.

``` r

set.seed(2)
online_maps <- lapply(1:10, function(i) fit(online_model, X))
fits <- do.call(rbind, lapply(online_maps, glance))
summary(fits[c("quantisation_error", "topographic_error", "kaski_lagus_error")])
#>  quantisation_error topographic_error kaski_lagus_error
#>  Min.   :2.201      Min.   :0.1322    Min.   :3.672    
#>  1st Qu.:2.299      1st Qu.:0.1488    1st Qu.:3.925    
#>  Median :2.335      Median :0.1736    Median :4.054    
#>  Mean   :2.339      Mean   :0.1727    Mean   :4.024    
#>  3rd Qu.:2.409      3rd Qu.:0.1901    3rd Qu.:4.184    
#>  Max.   :2.436      Max.   :0.2231    Max.   :4.262
```

The ten online maps quantise the data better than the batch map, with
quantisation errors between 2.20 and 2.44 against 2.55, and have
topographic errors between 0.13 and 0.22, against 0.13. Their component
planes of GDP per capita, beside that of the batch map, show how much
they differ:

``` r

gdp_maps <- c(list(batch = batch), online_maps)
names(gdp_maps)[-1] <- paste("online", 1:10)
gdp <- unlist(lapply(gdp_maps, function(map) {
  fortify(map, type = "components", variables = "gdp_per_capita")$value
}))
wrap_plots(lapply(names(gdp_maps), function(name) {
  autoplot(gdp_maps[[name]],
    type = "components", variables = "gdp_per_capita", common_scale = TRUE
  ) + ggtitle(name)
}), ncol = 4, guides = "collect") &
  scale_fill_viridis_c("GDP per capita\n(standardised\nlogarithm)",
    limits = range(gdp)
  ) &
  theme(strip.text = element_blank())
```

![Eleven component planes of GDP per capita, the batch map and ten
online maps, in rows of four, each hexagonal cell coloured from dark
purple (the lowest GDP) to yellow (the highest) on a common scale. In
all of them GDP per capita decreases from the left to the bottom right
corner; the highest values are in the top left corner of the batch map
and of several online maps, on the left side or at the bottom left
corner of the
others.](online_files/figure-html/variability-planes-1.png)

All the maps start from the same principal plane of the data (the
default initialisation,
[`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)),
and keep its orientation: the richest countries on the left, the poorest
at the bottom right. The random order of the presentations only moves
the details, such as the corner of the richest countries.

The learning rate controls the size of the steps. With a short
half-life, the rate is small when the radius becomes small: the
prototypes hardly move during the last radii, and the map stays close to
the smooth map of the large radii, with a lower topographic error and a
higher quantisation error. A larger initial rate has the opposite
effect.

``` r

schedules <- list(
  "half-life 1/10" = som_online(),
  "half-life 1/100" = som_online(half_life = 240),
  "linear decay" = som_online(decay = "linear"),
  "rate 0.6" = som_online(learning_rate = 0.6)
)
set.seed(3)
schedule_maps <- lapply(schedules, function(algorithm) {
  fit(update(online_model, algorithm = algorithm), X)
})
do.call(rbind, lapply(schedule_maps, glance))[c(
  "quantisation_error", "topographic_error", "kaski_lagus_error"
)]
#>                 quantisation_error topographic_error kaski_lagus_error
#> half-life 1/10            2.295467        0.20661157          4.135732
#> half-life 1/100           3.256080        0.04958678          3.204245
#> linear decay              2.266593        0.13223140          3.761231
#> rate 0.6                  2.101243        0.18181818          4.358329
```

Their full u-matrices, on the same scale, show the effect of the
schedule on the map:

``` r

u_matrices(schedule_maps, nrow = 2)
```

![The full u-matrices of four online maps, in two rows of two, small
hexagonal cells from dark purple (small distances) to yellow (large
distances) on a common scale. The map of the half-life 1/100 is dark
everywhere. The map of the default half-life 1/10 and that of the linear
decay have a valley on the left and lighter cells in the middle and on
the right, a yellow cell at the bottom right for the former. The map of
the rate 0.6 is the lightest, with green and yellow cells across its top
right half.](online_files/figure-html/learning-rate-u-matrices-1.png)

With the short half-life, the prototypes stay close to one another, as
in the smooth map of the large radii: the distances are small
everywhere, and the map shows no group. The large rate moves them
further, towards the groups of countries, and draws the most contrasted
map.

## Letrémy’s algorithm

SOMbrero (Villa-Vialaneix et al.) offers, besides the Gaussian
neighbourhood, the online algorithm of Patrick Letrémy’s SAS programs
(Letrémy, 2005). yasomi gives it with three options of
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
and
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md):

- Letrémy’s distance on a rectangular grid (`distance = "letremy"`): the
  maximum distance, except between the four direct neighbours of a unit,
  at distance 1/2;
- the zero-one kernel: all the units within the radius move by the full
  learning rate;
- Letrémy’s schedule (`decrease = "letremy"`): the radius decreases from
  half the largest dimension of the grid to 1 during the first half of
  the training, then the radius 1/2 moves a unit and its four direct
  neighbours during the third quarter, and the radius 0 the best
  matching unit alone during the last quarter (see
  [`vignette("grids", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/grids.md)).

The learning rate is \\0.3 / (1 + 0.2\\ t / K)\\ for \\K\\ units, a
half-life of \\5K\\ presentations, and the training has \\5n\\
presentations for \\n\\ observations.

``` r

rect <- som_grid(8, 6, distance = "letremy")
letremy_model <- som_model(rect,
  neighbourhood = "zero_one", decrease = "letremy",
  algorithm = som_online(iterations = 5 * nrow(X), half_life = 5 * rect$size)
)
letremy_model
#> 
#> ── Self-organising map specification ──
#> 
#> • Grid: rectangular grid of 8 x 6 units (Letrémy's distance), diameter 8.
#> • Training: online algorithm with 20 radii from 4 down to 0 (Letrémy's
#> schedule).
#> • Neighbourhood: zero_one kernel, normalised, single assignment rule.
#> • Initialisation: principal component analysis.
letremy_model$radii
#>  [1] 4.0 3.0 2.0 2.0 2.0 1.0 1.0 1.0 1.0 1.0 0.5 0.5 0.5 0.5 0.5 0.0 0.0 0.0 0.0
#> [20] 0.0
```

Ten fits of Letrémy’s algorithm are compared below with ten fits of the
default online algorithm on the same grid, with the Euclidean distance,
and with ten fits of Letrémy’s algorithm with the default number of
presentations and the default half-life (a tenth of the presentations).

The measures of the organisation of these maps count the same neighbours
on both grids: the four direct neighbours of a unit, whatever the
distance of the grid (see
[`vignette("quality", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/quality.md)).
With Letrémy’s distance, the diagonal units are at distance 1 too, and
the training moves them with the direct neighbours at the radius 1:
`topographic_error(diagonals = TRUE)` counts them as neighbours, on both
grids (`diagonal_error` below), each unit then having eight neighbours,
which lowers the errors. The paths of the error of Kaski and Lagus
follow the direct neighbours. The table gives the median of each
measure.

``` r

specifications <- list(
  default = som_model(som_grid(8, 6), algorithm = som_online()),
  "Letrémy" = letremy_model,
  "Letrémy, longer" = update(letremy_model, algorithm = som_online())
)
set.seed(5)
fits <- lapply(specifications, function(model) {
  lapply(1:10, function(i) fit(model, X))
})
runs <- do.call(rbind, lapply(names(fits), function(name) {
  data.frame(
    algorithm = factor(name, levels = names(fits)),
    quantisation_error = sapply(fits[[name]], quantisation_error),
    topographic_error = sapply(fits[[name]], topographic_error),
    diagonal_error = sapply(fits[[name]], topographic_error,
      diagonals = TRUE
    ),
    kaski_lagus_error = sapply(fits[[name]], kaski_lagus_error)
  )
}))
aggregate(. ~ algorithm, data = runs, FUN = median)
#>         algorithm quantisation_error topographic_error diagonal_error
#> 1         default           2.270431         0.3016529     0.11570248
#> 2         Letrémy           3.703644         0.2190083     0.07024793
#> 3 Letrémy, longer           2.239108         0.2851240     0.15289256
#>   kaski_lagus_error
#> 1          4.587482
#> 2          3.657844
#> 3          4.890373
```

Letrémy’s maps are better organised than the default ones, with
topographic errors of 0.22 against 0.30 (0.07 against 0.12 with eight
neighbours), and their error of Kaski and Lagus is the lowest, 3.7
against 4.6, but they quantise the data less well. Each fit is a point
of the figure below, in the plane of its quantisation error and of its
topographic error: the default algorithm and Letrémy’s lie at the two
ends of the trade-off between the quantisation of the data and the
organisation of the map. Relative to their medians, the topographic
errors of the ten fits of an algorithm vary much more than their
quantisation errors.

``` r

ggplot(runs, aes(quantisation_error, topographic_error,
  colour = algorithm, shape = algorithm
)) +
  geom_point(size = 2.5) +
  labs(x = "quantisation error", y = "topographic error")
```

![A scatter plot of the 30 fits, with the quantisation error on the
horizontal axis and the topographic error with the direct neighbours on
the vertical axis. The ten default fits (red circles) and the ten longer
fits of Letrémy's algorithm (blue squares) mix on the left, with
quantisation errors between 2.1 and 2.4 and topographic errors between
0.21 and 0.36. The ten fits of Letrémy's algorithm (green triangles)
form a separate cloud on the right, with quantisation errors between 3.4
and 3.8 and lower topographic errors, between 0.16 and
0.28.](online_files/figure-html/letremy-trade-off-1.png)

The component planes of a typical map of each algorithm, the fit whose
topographic error is closest to the median one, show this trade-off on
the maps.

``` r

variables <- c("gdp_per_capita", "life_expectancy", "fertility")
typical <- sapply(c("default", "Letrémy"), function(name) {
  errors <- runs$topographic_error[runs$algorithm == name]
  fits[[name]][[which.min(abs(errors - median(errors)))]]
}, simplify = FALSE)
plane_values <- unlist(lapply(typical, function(map) {
  fortify(map, type = "components", variables = variables)$value
}))
wrap_plots(lapply(names(typical), function(name) {
  autoplot(typical[[name]],
    type = "components", variables = variables, common_scale = TRUE
  ) + ggtitle(name)
}), ncol = 1, guides = "collect") &
  scale_fill_viridis_c("standardised\nvalue", limits = range(plane_values))
```

![Component planes of three variables in columns, the GDP per capita,
the life expectancy and the fertility, for a typical default map (top)
and a typical map of Letrémy's algorithm (bottom), on rectangular grids
of 8 by 6 units coloured from dark blue (low standardised values) to
yellow (high values). On both maps, the GDP per capita and the life
expectancy are high on the left and low in the bottom right corner,
where the fertility is high. The default planes reach more extreme
values, such as the yellow fertility of the bottom right unit, with
abrupt changes between some neighbouring units; the planes of Letrémy's
map vary more gradually, within a narrower
range.](online_files/figure-html/letremy-components-1.png)

Both maps place the rich countries, with long lives and few children, on
their left, and the poorest ones in their bottom right corner. The
planes of Letrémy’s map vary more gradually, but over a narrower range:
its prototypes do not reach the most extreme countries, such as the
highest fertility of the bottom right unit of the default map. The mean
difference between the values of neighbouring units measures the
smoothness of each plane, and the range of the values its extent.

``` r

edges <- grid_edges(som_grid(8, 6))
sapply(typical, function(map) {
  values <- map$prototypes[, variables]
  c(
    jump = mean(abs(values[edges$from, ] - values[edges$to, ])),
    range = mean(apply(values, 2, function(v) diff(range(v))))
  )
})
#>         default   Letrémy
#> jump  0.3377439 0.2566101
#> range 3.4570810 2.9055418
```

From one unit to its neighbour, the values of Letrémy’s map change by a
quarter less than those of the default map (0.26 standard deviations
against 0.34), but they span 2.9 standard deviations against 3.5, where
the countries span 4.2: Letrémy’s map pays for its organisation with the
contraction of its prototypes towards the centre of the data, hence its
larger quantisation error.

The 605 presentations of Letrémy’s algorithm are few: during the last
quarter of the training, with the radius 0, each unit is the best
matching unit of about three presentations, with a learning rate close
to 0.1, so that the prototypes still move when the training ends. The
quantisation error of the trace still decreases at the last assignments.

``` r

set.seed(4)
letremy <- fit(letremy_model, X, keep_history = TRUE)
autoplot(letremy, type = "training")
```

![Five line plots against the 20 assignments of the training: the
radius, from 4 down to 1 at the sixth assignment, then 0.5 from the
eleventh and 0 from the sixteenth; the quantisation error, decreasing
from 9.1 to 3.6 and still decreasing at the last assignments; the
topographic error, from 0.04 at the first assignment to 0.21 at the
fourth, then between 0.07 and 0.19; the error of Kaski and Lagus,
between 3.0 and 3.5, growing from 3.2 to 3.5 during the second half of
the training; and the energy, decreasing irregularly from 16 to 3.6. The
partition changes at every
assignment.](online_files/figure-html/letremy-training-1.png)

With more presentations and a slower decrease of the learning rate, the
last quarter of the training, with the radius 0, refines the prototypes:
Letrémy’s schedule then quantises the data as well as the default one,
but loses most of its organisation, with a topographic error of 0.29,
close to that of the default maps, among which its fits mix in the
figure above, and the largest error of Kaski and Lagus. As with the
half-life above, the learning rate and the number of presentations trade
the quantisation of the data against the organisation of the map.

## Dissimilarities and kernels

The online algorithm also fits maps of dissimilarities and of kernel
matrices (see
[`vignette("dissimilarities", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/dissimilarities.md)),
whose prototypes are linear combinations of the observations, \\m_v =
\sum\_{i=1}^n \beta\_{v,i} x_i\\. Moving \\m_v\\ towards the observation
\\x_j\\ by \\\lambda = \alpha_t h_r(c, v)\\ multiplies its coefficients
by \\1 - \lambda\\ and adds \\\lambda\\ to \\\beta\_{v,j}\\; the
products of the dissimilarities with the coefficients, and the norms of
the prototypes, which give the distances between the observations and
the prototypes, are updated in the same way, in \\O(n)\\ operations per
prototype (Olteanu and Villa-Vialaneix, 2015; Mariette et al., 2017).
With the Euclidean distances between the countries, the relational map
is the map of the vectors, given the same initial prototypes and the
same presentations.

``` r

coefficients <- initial_prototypes(som_init_pca(), dist(X), grid)
relational_model <- update(online_model, init = coefficients)
set.seed(4)
relational <- fit(relational_model, dist(X))
vector_model <- update(online_model, init = coefficients %*% X)
set.seed(4)
vectors <- fit(vector_model, X)
all.equal(relational$prototypes %*% X, vectors$prototypes,
  check.attributes = FALSE
)
#> [1] TRUE
```

Each presentation costs \\O(n)\\ operations per prototype instead of
\\O(p)\\ for vector data with \\p\\ variables, so that the online
relational algorithm is slower than the batch one on large data sets,
but its memory needs are those of the dissimilarity matrix.

## Larger data

The `diamonds` data of ggplot2 describe 53,940 diamonds. We map their
price and weight (in carats), both on a logarithmic scale, and the depth
and table (the width of the top) of their cut, in percent.

``` r

diamond_data <- with(diamonds, cbind(
  log_price = log(price), log_carat = log(carat), depth = depth,
  table = table
))
Y <- scale(diamond_data)
diamond_grid <- som_grid(12, 10, topology = "hexagonal")
system.time(diamond_map <- fit(som_model(diamond_grid), Y))
#>    user  system elapsed 
#>   1.082   0.002   1.084
```

Most of the time of the batch algorithm goes to the search of the best
matching units, which runs in parallel when the option `yasomi.threads`
gives more than one thread (if yasomi was compiled with OpenMP). The
observations are handled independently, so that the map does not depend
on the number of threads.

``` r

previous <- options(yasomi.threads = 2)
system.time(parallel_map <- fit(som_model(diamond_grid), Y))
#>    user  system elapsed 
#>   1.130   0.000   0.568
identical(parallel_map$prototypes, diamond_map$prototypes)
#> [1] TRUE
options(previous)
```

By default, the online algorithm makes the largest of 500 presentations
per unit and 5 per observation: here 5 per diamond, 269,700 in all. Each
presentation draws a diamond at random, so that the training amounts to
five passes over the data. It gives a map of a similar quality.

``` r

online_diamond_model <- som_model(diamond_grid, algorithm = som_online())
set.seed(5)
system.time(online_diamonds <- fit(online_diamond_model, Y))
#>    user  system elapsed 
#>   1.843   0.004   1.847
rbind(batch = glance(diamond_map), online = glance(online_diamonds))
#>        units observations empty_units quantisation_error topographic_error
#> batch    120        53940           0          0.2648075         0.2301631
#> online   120        53940           0          0.2632565         0.2363367
#>        kaski_lagus_error    energy
#> batch           1.649546 0.3081350
#> online          1.699995 0.3044327
```

The component planes of the two maps, each rescaled within its map, show
the strong relation between the price and the weight of the diamonds;
the depth and the table of their cut vary across the maps independently
of them.

``` r

(autoplot(diamond_map, type = "components") + ggtitle("batch")) /
  (autoplot(online_diamonds, type = "components") + ggtitle("online")) +
  plot_layout(guides = "collect") &
  facet_wrap(vars(variable), nrow = 1)
```

![The component planes of the batch map (top row) and of the online map
(bottom row), hexagonal maps of 12 by 10 units, for the logarithms of
the price and of the weight, the depth and the table of the diamonds,
each from its minimum (dark purple) to its maximum (yellow) within its
map. In both maps the price and the weight vary together, from low
values on the left to high values on the right of the batch map and at
the top right of the online map; the depth is largest at the bottom of
both maps, in the middle for the batch map and at the bottom right
corner for the online map; the table is largest at the top of
both.](online_files/figure-html/components-1.png)

The two algorithms organise the diamonds alike, the price and the weight
growing towards the top right of the online map rather than towards the
right: the random order of the presentations does not change the
structure that a map of this size shows.

## References

Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition, Springer Series
in Information Sciences 30, Springer.

Letrémy, P. (2005) Programmes basés sur l’algorithme de Kohonen et
dédiés à l’analyse des données, SAS/IML programs.

Mariette, J., Rossi, F., Olteanu, M. and Villa-Vialaneix, N. (2017)
Accelerating stochastic kernel SOM, in: *Proceedings of the 25th
European Symposium on Artificial Neural Networks (ESANN 2017)*,
pp. 269–274.

Olteanu, M. and Villa-Vialaneix, N. (2015) On-line relational and
multiple relational SOM, *Neurocomputing*, 147, 15–30.

Villa-Vialaneix, N. et al. SOMbrero: SOM bound to realize Euclidean and
relational outputs, R package,
<https://CRAN.R-project.org/package=SOMbrero>.
