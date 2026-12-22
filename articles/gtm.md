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

This vignette fits a GTM to the `countries` data, shows its outputs and
its displays, chooses its basis functions and compares it with the SOM.
How a GTM works is shown on data in the plane in [How the generative
topographic mapping
works](https://fabrice-rossi.github.io/yasomi/articles/gtm-explained.md)
([`vignette("gtm-explained", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/gtm-explained.md)),
with its two grids and its responsibilities.

``` r

library(yasomi)
library(ggplot2)
library(patchwork)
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
specifies a SOM, from its grid of latent points. The grid of a GTM only
samples its latent space, whose smoothness comes from the basis
functions, by default on a grid eight times coarser along each side: it
is finer than that of a SOM of the same data (see
[`vignette("gtm-explained")`](https://fabrice-rossi.github.io/yasomi/articles/gtm-explained.md)).
[`fit()`](https://generics.r-lib.org/reference/fit.html) fits it.

``` r

grid <- som_grid(24, 18, topology = "hexagonal")
model <- gtm_model(grid)
model
#> 
#> ── Generative topographic mapping specification ──
#> 
#> • Grid: hexagonal grid of 24 x 18 units, diameter 27.73.
#> • Basis: 9 Gaussian functions and a constant, on a hexagonal grid of 3 x 3
#> units, diameter 2.646, standard deviation 8.984 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, at most 500 iterations, tolerance 1e-04.
#> • Initialisation: principal component analysis.
gtm <- fit(model, X)
gtm
#> 
#> ── Generative topographic mapping ──
#> 
#> • Grid: hexagonal grid of 24 x 18 units, diameter 27.73.
#> • Basis: 9 Gaussian functions and a constant, on a hexagonal grid of 3 x 3
#> units, diameter 2.646, standard deviation 8.984 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, 60 iterations, converged.
#> • Variance of the Gaussians: 0.2065.
```

The fitted GTM is a map of vector data: the best matching unit of an
observation, the unit of its closest prototype, is also the unit of
largest posterior probability given the observation. The measures of the
SOM apply.

``` r

glance(gtm)[c(
  "empty_units", "quantisation_error", "topographic_error",
  "prototype_step"
)]
#>   empty_units quantisation_error topographic_error prototype_step
#> 1         331           3.576097       0.008264463          1.393
```

The prototypes lie on a smooth surface, the centres of Gaussians of the
same variance, and 331 of the 432 units are the best matching unit of no
country: the grid samples the latent space more finely than the
countries do. `prototype_step` checks that it samples it finely enough:
the prototypes of neighbouring units are 1.4 standard deviations of the
noise apart (the median over the pairs of neighbours), so that their
Gaussians overlap and the mixture is smooth.
[`fit()`](https://generics.r-lib.org/reference/fit.html) warns above
three, when the grid is too coarse for the mapping. The GTM has displays
of its own (see
[`autoplot.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md)),
which replace the u-matrix and the hit map of the SOM. Its hit map
shares each observation among the units by their posterior
probabilities: the *posterior mass* of a unit is its expected number of
observations. The units only sample the latent space of the GTM, and
their cells mean nothing: the display smooths the masses over the map,
by a Gaussian of a standard deviation of half a unit spacing
(`form = "cells"` draws them in the cells of the units).

``` r

autoplot(gtm, type = "mass")
```

![The posterior mass smoothed over the map, from almost 0 to about 1.2
countries: its largest peak towards the right edge at mid-height,
smaller patches of about 0.6 along the left edge, in the bottom left
corner and below the centre, and little mass in the centre, in the top
right corner and in the lower right part of the
map.](gtm_files/figure-html/mass-1.png)

## Posterior means

The posterior probabilities of the units given an observation, their
*responsibilities* for it, are a distribution over the map:
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)
gives them. Their mean is the position of the observation on the map, a
continuous projection of the data, which
[`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)
gives in the coordinates of the displays
([`augment()`](https://generics.r-lib.org/reference/augment.html) adds
it to the data, in `.x` and `.y`). They are the default display of a
GTM, over its magnification factors (see below) in grey levels, and
`colour` colours them, here by income.

``` r

autoplot(gtm, colour = income)
```

![A point for each country at its posterior mean, coloured by its income
group, over the magnification factors of the map in grey bands: the high
income countries on the left, many along the left edge, the upper middle
income ones in the middle, the lower middle income ones right of the
middle and the low income ones on the right, at mid-height. The
magnification is lightest (0.1 to 0.15) left of the centre and grows
towards the right, up to about 1.5 in the top right
corner.](gtm_files/figure-html/posterior-means-1.png)

The countries spread along the map by income. The responsibilities of
the units for a country show how sure its position is: those for France,
smoothed as the posterior mass, are concentrated around its posterior
mean, the white dot.

``` r

autoplot(gtm, type = "responsibilities", observation = "France")
```

![The responsibilities of the units for France smoothed over the map: a
single bump near the bottom left corner, reaching about 0.12 around the
white dot of the posterior mean of France, and almost zero
elsewhere.](gtm_files/figure-html/responsibilities-1.png)

A posterior distribution may be spread over the map. That of Georgia has
a mode among countries such as Romania, North Macedonia, Ukraine and
Armenia, and stretches towards countries such as Mexico, Ecuador and El
Salvador, where the responsibilities of the units, before smoothing,
have a second and smaller mode. Its posterior mean falls between them,
away from the mode: the mean summarises the position of a country, which
the responsibilities show.

``` r

autoplot(gtm, type = "responsibilities", observation = "Georgia")
```

![The responsibilities of the units for Georgia smoothed over the map: a
bump left of the centre, slightly above mid-height, reaching about 0.04,
and a ridge of about 0.027 stretching from it towards the bottom right,
to below the centre; the white dot of the posterior mean of Georgia lies
on this ridge.](gtm_files/figure-html/responsibilities-two-modes-1.png)

## Magnification factors

The mapping of a GTM is smooth: its Jacobian gives the magnification
factors of the map (Bishop, Svensén and Williams, 1997), the ratio
between the area of the image in the space of the data of a small region
of the map and the area of that region. They show where the map
stretches, as the u-matrix of a SOM, from the mapping itself rather than
from the prototypes of neighbouring units.

The mapping is defined over the whole map, not only at the units: the
display computes the magnification factors at the nodes of a fine
regular grid and draws them in bands of a geometric scale
(`form = "cells"` draws those of the units in their cells).

``` r

autoplot(gtm, type = "magnification")
```

![The magnification factors of the GTM in filled bands: from 0.1 to 0.15
in a patch left of the centre of the map, 0.15 to 0.3 around it over
most of the left half, 0.3 to 0.5 across the top and the middle, 0.5 to
1 in the top left corner and over the right third, 1 to 1.5 in the top
right corner and up to 1.5 on the right
edge.](gtm_files/figure-html/magnification-1.png)

The map stretches most on the right, among the low income countries,
which differ more from each other than the high income ones.

## Component planes

The component planes of a SOM show the value of each variable in each
unit, the coordinate of its prototype. Those of a GTM show the
coordinates of the mapping, the mean of the observations generated at
each place of the map, computed over the whole map as the magnification.
They are as detailed as the basis functions allow: the noise has the
same variance for every variable, so a plane does not show how well the
map explains its variable. The title of each plane gives it, as the
share of the variance of the variable explained by the reconstructions
of the countries (the means of the prototypes weighted by their
responsibilities). Where no country lies, between groups or in the
corners, the mapping only interpolates or extrapolates, as the prototype
of an empty unit of a SOM: the planes are faded there (`fade = FALSE`
leaves them as they are).

``` r

autoplot(gtm,
  type = "components",
  variables = c(
    "gdp_per_capita", "infant_mortality", "trade", "forest",
    "female_labour", "urban"
  )
) +
  theme(legend.position = "bottom")
```

![Six smooth component planes, each from its minimum in dark blue to its
maximum in yellow, with the share of variance explained in their titles.
GDP per capita (0.94) decreases from the left to the right of the map,
infant mortality (0.92) increases. Trade (0.69) is highest in the top
left corner and lowest on the right; forest (0.66) is highest in the
bottom right corner and lowest at the top; the participation of women in
the labour force (0.77) is high over most of the map, highest in the
bottom right corner and lowest at the top, right of the middle; urban
population (0.74) is highest in the top left corner and lowest on the
right. The planes are faded in patches on the right of the map and below
the centre.](gtm_files/figure-html/components-1.png)

Income orders the map: GDP per capita and infant mortality, whose planes
vary from left to right, are the best explained variables. Trade,
forest, the participation of women in the labour force and the urban
population vary across the map, and are less well explained. The planes
are faded where few countries lie, in patches on the right of the map,
where it stretches most, and below the centre.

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

The grid must sample the latent space finely enough for each candidate:
on the grid of the GTM, the bases of up to 4 x 4 functions have about
six latent points or more per spacing between their centres.

``` r

set.seed(1)
train <- sample(nrow(X), 81)
candidates <- expand.grid(side = 2:4, width = c(1, 2))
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
#> 1    2     1 4707.8 -1385.4 -763.5
#> 2    3     1 4712.9 -1224.6 -743.2
#> 3    4     1 4789.8 -1007.5 -857.4
#> 4    2     2 4738.5 -1402.2 -764.0
#> 5    3     2 4936.4 -1315.3 -747.7
#> 6    4     2 5308.9 -1196.7 -771.4
```

The log-likelihood of the training data increases with the number of
basis functions, while that of the other countries is largest with 3 x 3
basis functions of width 1, and decreases beyond: the larger bases
overfit the 81 countries of the fit. The BIC of the fits to all the
countries also favours the small bases: it is smallest with 2 x 2 basis
functions of width 1.

The component planes show what the larger bases do. Those of GDP per
capita and of forest are drawn without fading, each from its minimum to
its maximum, one map per row, for bases of 2 x 2, 3 x 3 and 4 x 4
functions of width 1 fitted to the same 81 countries:

``` r

sides <- 2:4
wrap_plots(lapply(sides, function(side) {
  model <- gtm_model(grid,
    basis = som_grid(side, side, topology = "hexagonal"), width = 1
  )
  part <- fit(model, X[train, ])
  autoplot(part,
    type = "components", variables = c("gdp_per_capita", "forest"),
    fade = FALSE
  ) + ggtitle(paste(side, "x", side, "basis functions"))
}), ncol = 1, guides = "collect")
```

![Six smooth component planes in two columns, GDP per capita on the left
and forest on the right, of GTMs with bases of 2 x 2, 3 x 3 and 4 x 4
functions in three rows, each from its minimum in dark blue to its
maximum in yellow, and titled by its variable and its R squared. GDP per
capita decreases from the left to the right in the three maps, in
straight bands with 2 x 2 functions, slightly curved ones with 3 x 3 and
4 x 4; its R squared stays near 0.95. Forest has a single broad maximum
at the bottom with 2 x 2 functions, a maximum in the bottom right corner
with 3 x 3, and several small maxima along the bottom edge and bumps
elsewhere with 4 x 4; its R squared grows from 0.48 to
0.83.](gtm_files/figure-html/basis-planes-1.png)

With 2 x 2 functions, the planes are simple: a gradient, a single broad
maximum. With 4 x 4 functions, it bends to follow the countries of the
fit, and its planes have bumps of their own, which the other countries
do not share: the overfitting seen in their likelihood.

## Comparison with the SOM

The measures of the quality of a map (see
[`vignette("quality")`](https://fabrice-rossi.github.io/yasomi/articles/quality.md))
compare the GTM with a SOM of 12 x 9 units, a usual size for 121
countries: on the grid of the GTM, the SOM would leave most units empty
and almost interpolate the countries.

``` r

som <- fit(som_model(som_grid(12, 9, topology = "hexagonal")), X)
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
#> GTM              3.576             0.008           0.948      0.935
```

The SOM quantises the data much more finely, with four times fewer
units: its quantisation error is 3.1 times smaller, as its prototypes
are not tied to a smooth surface. The GTM has a much smaller topographic
error, its neighbouring units having close prototypes, and the
trustworthiness and the continuity of both maps are close: they preserve
the neighbourhoods of the countries equally well.

The projections of the two maps on the first two principal components of
the countries show why (`autoplot(map, type = "projection")`, side by
side):

``` r

(autoplot(som, type = "projection") + ggtitle("SOM")) +
  (autoplot(gtm, type = "projection") + ggtitle("GTM"))
```

![Two panels side by side, the SOM and the GTM, each showing the
countries as grey points in the plane of their first two principal
components, with the prototypes as black points joined to those of their
neighbouring units by black segments. The grid of the SOM is folded
through the cloud of the countries, its segments crossing each other,
and reaches most countries. The grid of the GTM is a smooth curved
sheet, its segments regular, from the dense group of countries on the
left to the right; a few countries at the extremes lie beyond it, at the
bottom left and on the far
right.](gtm_files/figure-html/comparison-projection-1.png)

The prototypes of the SOM follow the countries wherever they are, its
grid folding through the cloud: the price of its smaller quantisation
error is a less regular map. Those of the GTM lie on a smooth surface,
which leaves the most extreme countries away from it: its prototypes are
an image of the latent grid by a smooth mapping, and its neighbouring
units stay close in the data space.

The component planes of a SOM can be smooth surfaces too
(`form = "smooth"`): the values of its units are interpolated over the
map, as those of its smooth u-matrix. The planes of the two maps can
then be compared directly:

``` r

variables <- c("gdp_per_capita", "trade")
som_planes <- autoplot(som,
  type = "components", variables = variables, form = "smooth"
)
gtm_planes <- autoplot(gtm,
  type = "components", variables = variables, fade = FALSE
)
(som_planes + ggtitle("SOM")) / (gtm_planes + ggtitle("GTM")) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
```

![Four smooth component planes in two rows, the SOM above and the GTM
below, GDP per capita on the left and trade on the right, each from its
minimum in dark blue to its maximum in yellow. On both maps GDP per
capita decreases from left to right: smoothly on the GTM, with small
bumps on the SOM. Trade is highest on the left of both maps and lowest
on their right; on the GTM it is highest in the top left corner, while
the SOM has a bright patch left of the middle and several small dark and
bright spots elsewhere.](gtm_files/figure-html/comparison-planes-1.png)

The planes of the SOM follow the prototypes of its units, which stay
close to the countries: they have more detail than those of the GTM,
whose mapping is as smooth as its basis functions allow.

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
means <- fortify(full)
autoplot(full, colour = all_countries$income) +
  geom_point(aes(.data$x, .data$y),
    data = means[incomplete, ], shape = 1, size = 3, inherit.aes = FALSE
  )
```

![A point for each of the 172 countries at its posterior mean in a GTM
of all of them, coloured by its income group, over its magnification
factors in grey bands: from the high income countries on the left to the
low income ones on the right, the magnification lightest left of the
centre and darkest in the right corners. The countries with missing
values, circled, are spread among the
others.](gtm_files/figure-html/missing-1.png)

The countries with missing values are circled.

## Other prior structures

Every prior structure of yasomi serves: along a direction that wraps (a
cylinder, a torus, a ring), the basis functions are periodic, and on a
sphere they are centred on a coarser sphere. The posterior means are
then circular means, or means on the sphere.

``` r

sphere <- fit(gtm_model(som_sphere(8)), X)
sphere
#> 
#> ── Generative topographic mapping ──
#> 
#> • Grid: geodesic sphere of 642 units (8 subdivisions), diameter 20.91.
#> • Basis: 12 Gaussian functions and a constant, on a geodesic sphere of 12 units
#> (1 subdivision), diameter 2.838, standard deviation 7.37 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, 156 iterations, converged.
#> • Variance of the Gaussians: 0.173.
```

The projection of the sphere cuts it along a meridian, here across the
high income countries:
[`with_projection()`](https://fabrice-rossi.github.io/yasomi/reference/with_projection.md)
centres the map on the opposite meridian.

``` r

autoplot(with_projection(sphere, centre = c(180, 0)), colour = income)
```

![The posterior means of the countries on a spherical GTM, drawn with
the Equal Earth projection, coloured by their income group, over its
magnification factors in grey bands: the high income countries in light
regions, of small magnification, in the middle of the map, surrounded by
the upper middle income ones, which also line the top and bottom edges,
the lower middle and low income ones towards the left and right edges,
which meet on the sphere, in darker
regions.](gtm_files/figure-html/sphere-means-1.png)

## Dissimilarities

[`fit()`](https://generics.r-lib.org/reference/fit.html) fits a GTM to
dissimilarities too (Gisbrecht, Mokbel and Hammer, 2011): as those of a
relational SOM (see
[`vignette("dissimilarities")`](https://fabrice-rossi.github.io/yasomi/articles/dissimilarities.md)),
its prototypes are combinations of the countries. On the Euclidean
distances between the rows of `X`, it is the GTM above. The Manhattan
distance sums the absolute differences of the indicators: a country far
from the others on a single indicator is less isolated than with the
Euclidean distance.

The Gaussians of the GTM live in a Euclidean space in which the
countries are embedded according to their distances. The Manhattan
distances are not Euclidean: the doubly centred matrix of their squares
has negative eigenvalues, the directions of negative squared length of
the embedding, which the fit ignores.

``` r

distances <- dist(X, method = "manhattan")
n <- nrow(X)
centring <- diag(n) - 1 / n
values <- eigen(-centring %*% as.matrix(distances)^2 %*% centring / 2,
  symmetric = TRUE, only.values = TRUE
)$values
positive <- values[values > 1e-10 * max(values)]
c(positive = length(positive), negative = sum(values < 0))
#> positive negative 
#>       54       66
round(sum(positive[1:19]) / sum(positive), 2)
#> [1] 0.95
```

The dimension of the embedding sets the variance of the noise: by
default, it is the number of directions of positive variance, 54 here,
against 19 indicators. Most of these directions hold little variance:
the first 19 hold 95% of it. Spread over 54 dimensions, the noise would
be small and the responsibilities sharp, so we give the GTM the
dimension of the indicators. `scaling = "unit_variance"` scales the
distances as a whole, as the standardised indicators, and the fit warns
that the relational formula gave negative squared distances, replaced by
zero.

``` r

manhattan <- fit(
  gtm_model(grid, scaling = "unit_variance", dimension = 19), distances
)
#> Warning in fit(gtm_model(grid, scaling = "unit_variance", dimension = 19), : Negative squared dissimilarities replaced by zero during the training
#> ℹ The smallest value is -3.6: the dissimilarities may not be Euclidean.
manhattan
#> 
#> ── Generative topographic mapping ──
#> 
#> • Grid: hexagonal grid of 24 x 18 units, diameter 27.73.
#> • Data: dissimilarities, embedded in 19 dimensions.
#> • Basis: 9 Gaussian functions and a constant, on a hexagonal grid of 3 x 3
#> units, diameter 2.646, standard deviation 8.984 (width 1).
#> • Regularisation: 0.001.
#> • Scaling: dissimilarities divided by 3.929 (unit mean variance along the axes
#> of the embedding).
#> • Training: EM algorithm, 168 iterations, converged.
#> • Variance of the Gaussians: 1.499.
```

The displays of the posterior apply, side by side here without the
magnification factors, whose units differ between the two distances:

``` r

euclidean_means <- autoplot(gtm, colour = income, background = "none") +
  ggtitle("Euclidean")
manhattan_means <- autoplot(manhattan, colour = income, background = "none") +
  ggtitle("Manhattan")
euclidean_means + manhattan_means + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
```

![Two panels side by side, the GTMs of the Euclidean and of the
Manhattan distances, each showing a point for each country at its
posterior mean, coloured by its income group, within the outline of the
map. On both maps, the high income countries are on the left and the low
income ones on the right edge. On the Euclidean map, the upper middle
income countries fill the centre from top to bottom, and the lower
middle income ones are right of them. On the Manhattan map, the high
income countries also line the bottom edge, and the middle income ones
gather in the centre and in the upper right corner, among the low income
ones.](gtm_files/figure-html/manhattan-means-1.png)

The two maps order the countries alike, from the high incomes to the low
ones: the horizontal coordinates of their posterior means correlate at
0.9. The component planes, the prototypes and the projection need
vectors: the prototypes of the relational GTM are combinations of the
countries.

## References

Bishop, C. M., Svensén, M. and Williams, C. K. I. (1997) Magnification
factors for the GTM algorithm, in: *Proceedings of the IEE Fifth
International Conference on Artificial Neural Networks*, pp. 64–69.

Bishop, C. M., Svensén, M. and Williams, C. K. I. (1998) GTM: the
generative topographic mapping, *Neural Computation*, 10(1), 215–234.

Gisbrecht, A., Mokbel, B. and Hammer, B. (2011) Relational generative
topographic mapping, *Neurocomputing*, 74(9), 1359–1371.
