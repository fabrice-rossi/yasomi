# The generative topographic mapping

The generative topographic mapping (GTM, Bishop, Svensén and Williams,
1998) is the probabilistic counterpart of the self-organising map. Its
units are the points of a latent space, laid out on a grid, which a
smooth mapping sends into the space of the data; the data are modelled
by a mixture of Gaussians of equal variance centred on the images of the
units, its prototypes. The mapping is a combination of Gaussian basis
functions centred on a coarser grid: few or wide basis functions give a
smooth map, without the neighbourhood and its annealing of the
self-organising map (SOM). The fit maximises the likelihood of the data,
by the EM algorithm.

This vignette fits a GTM to the `countries` data, displays it with the
tools of the SOM, shows the outputs of the GTM itself and chooses its
basis functions.

``` r

library(yasomi)
library(ggplot2)
```

## A first GTM

As in
[`vignette("yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md),
we keep the countries without missing values, take the logarithms of
four skewed indicators and standardise them all: the prior of the
mapping, as the Euclidean distance, depends on the scales of the
variables.

``` r

indicators <- names(countries)[8:26]
complete <- countries[complete.cases(countries[indicators]), ]
skewed <- c("gdp_per_capita", "co2_per_capita", "trade", "infant_mortality")
complete[skewed] <- log(complete[skewed])
X <- scale(complete[indicators])
rownames(X) <- complete$country
income <- complete$income
```

[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)
specifies a GTM, as
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
specifies a SOM, from its grid of latent points. The grid of the GTM is
finer than that of a SOM of the same data: it only samples the latent
space, whose smoothness comes from the basis functions, by default on a
grid four times coarser along each side.
[`fit()`](https://generics.r-lib.org/reference/fit.html) fits it.

``` r

model <- gtm_model(som_grid(12, 9, topology = "hexagonal"))
model
#> 
#> ── Generative topographic mapping specification ──
#> 
#> • Grid: hexagonal grid of 12 x 9 units, diameter 13.
#> • Basis: 9 Gaussian functions and a constant, on a hexagonal grid of 3 x 3
#> units, diameter 2.646, standard deviation 4.324 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, at most 100 iterations, tolerance 1e-04.
#> • Initialisation: principal component analysis.
gtm <- fit(model, X)
gtm
#> 
#> ── Generative topographic mapping ──
#> 
#> • Grid: hexagonal grid of 12 x 9 units, diameter 13.
#> • Basis: 9 Gaussian functions and a constant, on a hexagonal grid of 3 x 3
#> units, diameter 2.646, standard deviation 4.324 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, 94 iterations, converged.
#> • Variance of the Gaussians: 0.2076.
```

The fitted GTM is a map of vector data: the best matching unit of an
observation, the unit of its closest prototype, is also the unit of
largest posterior probability given the observation. The displays and
the measures of the SOM apply. Here, the u-matrix and the hit map.

``` r

autoplot(gtm, type = "u_matrix")
```

![The u-matrix of a hexagonal GTM of 12 by 9 units, smooth: dark, for
small distances, over the left two thirds of the map, then lighter and
lighter up to yellow along its right edge. Then its hit map, where many
units, scattered among the others, have no
country.](gtm_files/figure-html/u-matrix-1.png)

``` r

autoplot(gtm)
```

![The u-matrix of a hexagonal GTM of 12 by 9 units, smooth: dark, for
small distances, over the left two thirds of the map, then lighter and
lighter up to yellow along its right edge. Then its hit map, where many
units, scattered among the others, have no
country.](gtm_files/figure-html/u-matrix-2.png)

``` r

glance(gtm)[c("empty_units", "quantisation_error", "topographic_error")]
#>   empty_units quantisation_error topographic_error
#> 1          43           3.741034        0.05785124
```

The u-matrix is as smooth as the mapping: the distances between the
prototypes of neighbouring units grow steadily towards the right of the
map. The prototypes lie on a smooth surface, the centres of Gaussians of
the same variance, and 43 of the 108 units hold no country.

## Posterior means

The posterior probabilities of the units given an observation, their
*responsibilities* for it, are a distribution over the map:
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)
gives them. Their mean is the position of the observation on the map, a
continuous projection of the data, which
[`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)
gives in the coordinates of the displays
([`augment()`](https://generics.r-lib.org/reference/augment.html) adds
it to the data, in `.x` and `.y`). The function below draws them over
the u-matrix, in grey levels from its data (see
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)).

``` r

## the posterior means of the observations of a map over its u-matrix,
## coloured by their group
draw_means <- function(map, group, shape = NULL) {
  cells <- fortify(map, type = "u_matrix")
  means <- posterior_means(map)
  means$group <- group
  means$shape <- shape
  points <- if (is.null(shape)) {
    geom_point(aes(colour = .data$group), data = means)
  } else {
    geom_point(aes(colour = .data$group, shape = .data$shape), data = means)
  }
  ggplot(cells, aes(.data$x, .data$y)) +
    geom_polygon(aes(group = .data$cell, fill = .data$distance)) +
    points +
    scale_fill_gradient("mean\ndistance", low = "white", high = "grey40") +
    scale_colour_manual(NULL,
      values = c("#D55E00", "#E69F00", "#56B4E9", "#0072B2")
    ) +
    coord_equal() +
    theme_void()
}
```

The countries spread along the map by income.

``` r

draw_means(gtm, income)
```

![The u-matrix of the GTM in grey levels, darker on the right, with a
point for each country at its posterior mean, coloured by its income
group: the high income countries on the left, the upper middle income
ones in the middle, the lower middle income ones right of the middle and
the low income ones along the right
edge.](gtm_files/figure-html/posterior-means-1.png)

The responsibilities of the units for a country show how sure its
position is: those for France are concentrated on a few neighbouring
units, drawn here on the cells of the grid (see
[`autoplot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_grid.md)).

``` r

r <- responsibilities(gtm)
autoplot(gtm$model$grid, fill = r["France", ]) +
  labs(fill = "responsibility")
```

![The cells of the grid of the GTM filled by the responsibilities of its
units for France: one unit near the bottom left corner, at 0.5, its
neighbour on the left at 0.2, a few other neighbours below 0.1, all the
other units near zero.](gtm_files/figure-html/responsibilities-1.png)

## Magnification factors

The mapping of a GTM is smooth: its Jacobian gives the magnification
factors of the map (Bishop, Svensén and Williams, 1997), the ratio
between the area of a small region of the map and that of its image in
the space of the data. They show where the map stretches, as the
u-matrix, from the mapping itself rather than from the prototypes of
neighbouring units.

``` r

autoplot(gtm$model$grid, fill = log10(magnification(gtm))) +
  labs(fill = "magnification\n(log10)")
```

![The cells of the grid of the GTM filled by the logarithm of its
magnification factors, from -0.4 just left of the centre of the map to
0.8 in its top right corner, large along its right edge, as the
u-matrix.](gtm_files/figure-html/magnification-1.png)

The map stretches most on the right, among the low income countries,
which differ more from each other than the high income ones.

## Choosing the basis functions

The number of basis functions and their width set the flexibility of the
mapping, and the regularisation shrinks it: a flexible mapping fits the
data better, and generalises less. As a probabilistic model, the GTM is
chosen by its likelihood:
[`logLik()`](https://rdrr.io/r/stats/logLik.html) gives it, and
[`BIC()`](https://rdrr.io/r/stats/AIC.html) the Bayesian information
criterion, which penalises the number of weights of the mapping; the
log-likelihood of data left out of the fit measures the generalisation
directly.

``` r

set.seed(1)
train <- sample(nrow(X), 81)
grid <- som_grid(12, 9, topology = "hexagonal")
candidates <- expand.grid(side = 2:5, width = c(1, 2))
scores <- t(apply(candidates, 1, function(candidate) {
  model <- gtm_model(grid,
    basis = som_grid(candidate["side"], candidate["side"],
      topology = "hexagonal"
    ),
    width = candidate["width"]
  )
  all <- fit(model, X)
  part <- fit(model, X[train, ])
  c(
    BIC = BIC(all), train = logLik(part),
    test = logLik(part, X[-train, ])
  )
}))
cbind(candidates, round(scores, 1))
#>   side width    BIC   train   test
#> 1    2     1 4710.1 -1386.6 -764.0
#> 2    3     1 4723.8 -1221.6 -753.7
#> 3    4     1 4895.4 -1054.6 -820.2
#> 4    5     1 5363.6  -836.5 -928.6
#> 5    2     2 4737.6 -1401.7 -764.0
#> 6    3     2 4928.1 -1313.0 -753.7
#> 7    4     2 5329.4 -1205.5 -757.6
#> 8    5     2 5940.4 -1120.4 -796.3
```

The log-likelihood of the training data increases with the number of
basis functions, while that of the other countries is largest with 3 x 3
basis functions of width 2, and decreases beyond: the larger bases
overfit the 81 countries of the fit. The BIC of the fits to all the
countries, smallest with 2 x 2 basis functions of width 1, also favours
the small bases.

## Comparison with the SOM

The measures of the quality of a map (see
[`vignette("quality")`](https://fabrice-rossi.github.io/yasomi/articles/quality.md))
compare the GTM with a SOM of the same grid.

``` r

som <- fit(som_model(grid), X)
measures <- function(map) {
  neighbours <- trustworthiness(map, k = 5)
  c(
    quantisation_error = quantisation_error(map),
    topographic_error = topographic_error(map),
    trustworthiness = neighbours$trustworthiness,
    continuity = neighbours$continuity
  )
}
comparison <- rbind(SOM = measures(som), GTM = measures(gtm))
round(comparison, 3)
#>     quantisation_error topographic_error trustworthiness continuity
#> SOM              1.157             0.116           0.940      0.936
#> GTM              3.741             0.058           0.939      0.910
```

The SOM quantises the data much more finely: its quantisation error is
3.2 times smaller, as its prototypes are not tied to a smooth surface,
and it leaves fewer units empty. The GTM has a smaller topographic
error, its neighbouring units having close prototypes, and the
trustworthiness of both maps is the same, while the continuity of the
GTM is lower: the smooth surface keeps together the countries that are
close on the map, but separates more of those that are close in the
data.

## Missing values

The EM algorithm integrates the missing values out: the responsibilities
use the observed variables of each observation, and the fit the expected
values of the missing ones. The GTM is fitted to all the countries, the
incomplete ones included: they spread among the others, by income as the
complete ones.

``` r

all_countries <- countries
all_countries[skewed] <- log(all_countries[skewed])
Y <- scale(all_countries[indicators])
incomplete <- !complete.cases(Y)
sum(incomplete)
#> [1] 51
full <- fit(gtm_model(grid), Y)
draw_means(full, all_countries$income,
  shape = ifelse(incomplete, "missing values", "complete")
) +
  scale_shape_manual(NULL, values = c(16, 2))
```

![The u-matrix of a GTM of all the countries in grey levels, darker on
the right, with a point for each country at its posterior mean, coloured
by its income group, from the high income countries on the left to the
low income ones on the right. The countries with missing values, drawn
as triangles, are spread among the
others.](gtm_files/figure-html/missing-1.png)

## Other prior structures

Every prior structure of yasomi serves: along a direction that wraps (a
cylinder, a torus, a ring), the basis functions are periodic, and on a
sphere they are centred on a coarser sphere. The posterior means are
then circular means, or means on the sphere. The spherical GTM of the
countries needs more iterations than the default.

``` r

sphere <- fit(gtm_model(som_sphere(5), max_iter = 200), X)
sphere
#> 
#> ── Generative topographic mapping ──
#> 
#> • Grid: geodesic sphere of 252 units (5 subdivisions), diameter 13.09.
#> • Basis: 12 Gaussian functions and a constant, on a geodesic sphere of 12 units
#> (1 subdivision), diameter 2.838, standard deviation 4.614 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, 104 iterations, converged.
#> • Variance of the Gaussians: 0.1755.
```

The projection of the sphere cuts it along a meridian, here across the
high income countries:
[`with_projection()`](https://fabrice-rossi.github.io/yasomi/reference/with_projection.md)
centres the map on the opposite meridian.

``` r

draw_means(with_projection(sphere, centre = c(180, 0)), income)
```

![The u-matrix of a spherical GTM of the countries in grey levels, drawn
with the Equal Earth projection, with a point for each country at its
posterior mean, coloured by its income group: the high income countries
in a light valley in the middle of the map, surrounded by the upper
middle income ones, the lower middle and low income ones towards the
left and right edges, which meet on the sphere, in darker
regions.](gtm_files/figure-html/sphere-means-1.png)

## References

Bishop, C. M., Svensén, M. and Williams, C. K. I. (1997) Magnification
factors for the GTM algorithm, in: *Proceedings of the IEE Fifth
International Conference on Artificial Neural Networks*, pp. 64–69.

Bishop, C. M., Svensén, M. and Williams, C. K. I. (1998) GTM: the
generative topographic mapping, *Neural Computation*, 10(1), 215–234.
