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

## Super-clusters

[`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)
groups the units of a GTM as those of a SOM, by a hierarchical
clustering of their prototypes (see
[`vignette("clustering")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md)).
The super-clusters are drawn by the displays of the GTM, by default over
the posterior means: the countries are coloured by their most probable
super-cluster.

``` r

clusters <- super_cluster(gtm, k = 4)
autoplot(clusters)
```

![The posterior means of the countries, coloured by super-cluster, over
the magnification factors in grey bands, with the borders of the four
super-clusters as black lines. Super-cluster 1 covers the left of the
map, super-cluster 2 its centre, super-clusters 3 and 4 its right, where
the grey is darkest. The border between 1 and 2 crosses the light region
of the left half, the two others are in darker ones. A few points lie
just across a border from the region of their
super-cluster.](gtm_files/figure-html/super-clusters-1.png)

The first super-cluster holds 40 of the high income countries, and the
last one nine African countries, seven of them of low income. The
magnification factors tell how to read the borders. The border between
the first two super-clusters crosses the region where the map stretches
least: it cuts a continuum of countries, and another method could place
it elsewhere. The last two super-clusters lie where the map stretches
most, and their countries differ more.

A GTM shares each country among its units, hence among the
super-clusters.
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)
gives the probability of each super-cluster for each country, the sum of
the responsibilities of its units, and the super-cluster of a country is
its most probable one:

``` r

probabilities <- responsibilities(clusters)
round(probabilities[c("France", "Albania", "Angola", "Hungary"), ], 2)
#>            1    2    3    4
#> France  1.00 0.00 0.00 0.00
#> Albania 0.15 0.85 0.00 0.00
#> Angola  0.00 0.00 0.84 0.16
#> Hungary 0.54 0.46 0.00 0.00
certain <- apply(probabilities, 1, max)
table(cut(certain, c(0, 0.6, 0.9, 1)))
#> 
#>   (0,0.6] (0.6,0.9]   (0.9,1] 
#>         6        23        92
```

France belongs to the first super-cluster for certain, whereas Hungary
is shared between the first two. The most probable super-cluster of 92
of the 121 countries has a probability above 0.9, and that of 6
countries a probability of 0.6 at most: their posterior means lie close
to a border, sometimes across it.
[`predict()`](https://rdrr.io/r/stats/predict.html) returns the most
probable super-cluster of each country with its probability, and
[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
and
[`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md)
weight the countries by these probabilities (see
[`vignette("interpretation")`](https://fabrice-rossi.github.io/yasomi/articles/interpretation.md)).

The other displays of the GTM show the borders too, e.g.
`autoplot(clusters, type = "mass")`.

## Reliability

[`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)
fits the GTM to bootstrap samples of the countries, as it does for a SOM
(see
[`vignette("clustering")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md)).
It places the countries at their posterior means: two countries are
neighbours on a map when their posterior means are at most `radius`
apart, by default a tenth of the diameter of the latent grid, 2.8
spacings here.

``` r

set.seed(2)
reliability <- som_reliability(model, X,
  n_boot = 20,
  clusters = function(map) super_cluster(map, k = 4)
)
reliability
#> 
#> ── Reliability of a generative topographic mapping ──
#> 
#> • 20 bootstrap samples; neighbours: posterior means at most 2.77 apart.
#> • Pairs of observations neighbours by chance: 9.37%; pairs whose neighbourhood
#>   differs from chance: 11.8%.
#> • Mean stability of the neighbourhoods of the observations: 0.641.
#> • Log-likelihood: -15.69 (whole data), -14.23 in the bag and -20.21 out of the
#>   bag (means).
#> • Quantisation error: 3.576 (whole data), 2.935 in the bag and 4.915 out of the
#>   bag (means).
#> • Stability of the super-clusters (mean Jaccard similarity): 0.63, 0.46, 0.39,
#>   and 0.55.
autoplot(reliability) +
  theme(legend.position = "bottom", legend.box = "vertical")
```

![The posterior means of the countries, coloured by their stability,
from dark purple (0.2) to yellow (0.9), over the magnification factors
in grey bands. Most countries are green, between 0.5 and 0.8. The yellow
ones are at the top edge and in the left half of the map, the few blue
and purple ones in its centre and on its right. Three countries are
grey, in the corners of the right edge and at the
bottom.](gtm_files/figure-html/reliability-1.png)

The stability of a country is the frequency with which its neighbours on
the map above are still its neighbours on the bootstrap maps. Three
countries, in grey, have no neighbour within this radius, hence no
stability. The log-likelihood of the countries left out of a sample is
much lower than that of the countries of the sample: with 121 countries,
the mapping fits its sample better than other countries, which the
cross-validation of the section “Choosing the basis functions” measures.
The super-clusters are not stable: their mean Jaccard similarities with
those of the bootstrap maps are around 0.5, the value below which a
cluster is considered dissolved, and below the 0.75 of a stable one. As
the probabilities above suggested, their borders cut a continuum of
countries.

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

## Property landscapes

The planes also show properties of the countries that the map did not
use, as the property landscapes that Lin et al. (2018) draw for chemical
compounds. `planes` chooses them by a formula, as for a SOM (see
[`vignette("interpretation")`](https://fabrice-rossi.github.io/yasomi/articles/interpretation.md)),
and `data` gives the variables, one row per country of the fit. A
numerical property takes at each place of the map the mean of its
values, weighted by the responsibilities of the place for the countries
and smoothed as the posterior mass. Its title gives the share of its
variance explained by the map, by leave-one-out: each country is
predicted by the landscape of the others. A factor shows its main level,
the level of largest posterior count (the sum of the responsibilities
for its countries), whose colour fades to white where several levels
mix. All are faded where few countries lie, as the planes of the
indicators.

``` r

properties <- complete[c("region", "income", "latitude", "population")]
levels(properties$region) <- c(
  "East Asia & Pacific", "Europe & Central Asia", "Latin America",
  "Middle East", "North America", "South Asia", "Sub-Saharan Africa"
)
autoplot(gtm,
  type = "components", data = properties,
  planes = ~ region + income + abs(latitude) + log10(population)
) &
  theme(legend.position = "bottom", legend.box = "vertical")
```

![Four smooth planes in two rows. The region: Europe and Central Asia
fills the left half of the map, the Middle East the top, from the top
left corner to the middle, Latin America the bottom middle and
Sub-Saharan Africa the right part; East Asia and the Pacific takes
patches at the top left corner and around the centre, South Asia a patch
right of the top middle. The income group: high on the left, upper
middle in a band across the middle, lower middle right of it and low
along the right edge. Both fade to white along the borders between their
levels. The distance to the equator (R squared 0.70) is highest on the
left and lowest right of the centre and at the bottom right. The
logarithm of the population (R squared 0.09) is patchy, highest right of
the top middle. The planes are faded at the bottom right and in the top
right corner.](gtm_files/figure-html/properties-1.png)

The income groups follow each other from left to right, as the posterior
means showed, and the regions take parts of the map: Europe and Central
Asia the left half, the Middle East the top, Latin America the bottom
middle and Sub-Saharan Africa the right. East Asia and the Pacific is
scattered over several patches. North America, with two countries, is
the main level only on a strip of the bottom edge, where no level
dominates: the landscape of a factor favours its frequent levels. The
map explains the distance to the equator well (R squared 0.70): it is
largest on the left, among the European countries. It does not explain
the population (0.09): none of its indicators depends on the size of a
country, and the plane only shows which countries dominate each place,
India, Pakistan and Bangladesh at its maximum.

`main(region, balanced = TRUE)` rebalances the regions: the posterior
count of each region is divided by its number of countries, as if all
the regions had the same size. Each place of the map then takes the
region most over-represented there, relatively to the whole data, as in
the class landscapes of Lin et al. (2018). Side by side:

``` r

autoplot(gtm,
  type = "components", data = properties,
  planes = ~ main(region) + main(region, balanced = TRUE)
) &
  theme(legend.position = "bottom")
```

![Two smooth planes of the main region side by side, the raw counts on
the left and the rebalanced counts on the right. On the right, Europe
and Central Asia holds less of the left half, North America takes the
bottom left corner, where it only touched the bottom edge on the left,
East Asia and the Pacific spreads over the centre and takes a patch
inside Europe, and South Asia takes three patches, above the centre, at
the top right of the centre and below the right of the centre. The
Middle East along the top, Latin America at the bottom middle and
Sub-Saharan Africa on the right keep their
places.](gtm_files/figure-html/balanced-1.png)

The large regions keep their places, and the small ones appear: North
America takes the bottom left corner, next to Europe, South Asia three
patches, and East Asia and the Pacific spreads over the centre. A region
of a few countries is amplified most, and its landscape rests on these
countries alone: the two countries of North America weigh as much as the
44 of Europe and Central Asia.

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

[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
compares them by cross-validation. With `folds = 5`, it splits the
countries into five folds at random and fits each candidate five times,
each fold being left out once; the criterion is minus the log-likelihood
per country of the countries left out, to minimise. Each candidate is
then fitted to all the countries, whose log-likelihood per country and
BIC are recorded as measures:

``` r

set.seed(1)
bases <- lapply(2:4, function(side) {
  som_grid(side, side, topology = "hexagonal")
})
tuned <- som_tune(model, X,
  basis = bases, width = c(1, 2), folds = 5,
  measures = list("log_likelihood", BIC = BIC)
)
tuned$results[c("basis", "width", "criterion", "log_likelihood", "BIC")]
#>             basis width criterion log_likelihood      BIC
#> 1 2 x 2 hexagonal     1  18.93545      -17.55124 4707.796
#> 2 3 x 3 hexagonal     1  19.23063      -15.68969 4712.900
#> 3 4 x 4 hexagonal     1  21.80064      -13.37164 4789.774
#> 4 2 x 2 hexagonal     2  18.96597      -17.67799 4738.469
#> 5 3 x 3 hexagonal     2  18.52652      -16.61325 4936.402
#> 6 4 x 4 hexagonal     2  19.12885      -15.51678 5308.896
```

``` r

autoplot(tuned) + theme(legend.position = "bottom")
```

![Four panels of measures of the six candidates against their basis
functions, 2 x 2, 3 x 3 and 4 x 4, with a point per width, purple for
width 1 and green for width 2, the best candidate (3 x 3 functions of
width 2) circled in orange: the quantisation error, the held-out
negative log-likelihood, the log-likelihood and the BIC. The
quantisation error decreases with the number of functions, and the
log-likelihood of the fits increases with it, more with width 1. The
held-out negative log-likelihood is lowest for 3 x 3 functions of width
2, and highest by far for 4 x 4 functions of width 1. The BIC is lowest
for 2 x 2 functions of width 1 and grows with the number of functions,
faster with width 2.](gtm_files/figure-html/basis-tuning-1.png)

The log-likelihood of the countries of the fit increases with the number
of basis functions, while that of the countries left out is largest with
3 x 3 basis functions of width 2, and decreases beyond: the larger bases
overfit the countries of their fits, the more so with narrow functions.
The BIC also favours the small bases: it is smallest with 2 x 2 basis
functions of width 1.

The component planes show what the larger bases do. Those of GDP per
capita and of forest are drawn without fading, each from its minimum to
its maximum, one map per row, for bases of 2 x 2, 3 x 3 and 4 x 4
functions of width 1 fitted to 81 countries drawn at random, a third of
the countries being left out:

``` r

set.seed(1)
train <- sample(nrow(X), 81)
sides <- 2:4
parts <- lapply(sides, function(side) {
  model <- gtm_model(grid,
    basis = som_grid(side, side, topology = "hexagonal"), width = 1
  )
  fit(model, X[train, ])
})
wrap_plots(lapply(seq_along(sides), function(k) {
  autoplot(parts[[k]],
    type = "components", variables = c("gdp_per_capita", "forest"),
    fade = FALSE
  ) + ggtitle(paste(sides[k], "x", sides[k], "basis functions"))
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

The log-likelihood of each observation tells how well the map represents
it: an observation far from the mapping has a low log-likelihood.
[`augment()`](https://generics.r-lib.org/reference/augment.html) gives
those of the observations of the fit, and
[`logLik()`](https://rdrr.io/r/stats/logLik.html) that of a new
observation. Lin et al. (2018) check that a map covers the observations
left out of its fit: no more than 15% of them should have a
log-likelihood below the 5% quantile of those of the observations of the
fit. Below this threshold, an observation lies where the map
extrapolates the observations of its fit, and the map represents it
badly. The share of such countries grows with the number of basis
functions:

``` r

left_out <- X[-train, ]
below <- lapply(parts, function(part) {
  threshold <- quantile(augment(part)$.log_likelihood, 0.05)
  likelihood <- vapply(seq_len(nrow(left_out)), function(i) {
    as.numeric(logLik(part, left_out[i, , drop = FALSE]))
  }, numeric(1))
  likelihood < threshold
})
setNames(vapply(below, mean, numeric(1)), paste(sides, "x", sides))
#> 2 x 2 3 x 3 4 x 4 
#> 0.075 0.100 0.300
```

Only the 4 x 4 basis exceeds the limit of 15%. The posterior means of
the countries left out show those that the 2 x 2 and 4 x 4 bases
represent badly:

``` r

coverage_map <- function(k) {
  covered <- ifelse(below[[k]], "below", "above")
  autoplot(parts[[k]],
    new_data = left_out, colour = covered, background = "none",
    labels = ifelse(below[[k]], rownames(left_out), NA)
  ) +
    labs(colour = "log-likelihood") +
    ggtitle(paste(sides[k], "x", sides[k], "basis functions"))
}
(coverage_map(1) | coverage_map(3)) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
```

![Two maps side by side, drawn as their outlines, of the GTMs with 2 x 2
and 4 x 4 basis functions fitted to 81 countries, with the posterior
means of the 40 countries left out, in blue when their log-likelihood is
below the 5% quantile of those of the countries of the fit and in red
otherwise, the blue ones named. With 2 x 2 functions, three countries
are below it: the United States in the bottom left corner, and Ukraine
and Timor-Leste in the lower half, left and right of the centre. With 4
x 4 functions, twelve countries are below it, spread over the map: the
same three, South Africa, Mongolia, Bangladesh, Kenya, Angola, Fiji,
Bolivia, the Maldives and
Tanzania.](gtm_files/figure-html/coverage-maps-1.png)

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

The countries with missing values can also be projected onto the GTM of
the complete countries, as new data. With `new_data`, the planes
describe new observations instead of the training ones, and `data` gives
their variables. The two collections stacked, all the countries, give
their comparative landscape (Lin et al., 2018): the collection
over-represented at each place of the map, relatively to its size, by
the rebalanced main level of a factor that tells them apart.

``` r

projected <- scale(all_countries[indicators],
  center = attr(X, "scaled:center"), scale = attr(X, "scaled:scale")
)
collection <- data.frame(
  countries = ifelse(incomplete, "with missing values", "complete")
)
autoplot(gtm,
  type = "components", new_data = projected, data = collection,
  planes = ~ main(countries, balanced = TRUE)
) +
  theme(legend.position = "bottom")
```

![A smooth plane of the two collections of countries, each place
coloured by the collection over-represented there and fading to white
where they mix. The complete countries hold the left half of the map and
the bottom left corner; the countries with missing values hold the right
third, a large patch at the bottom middle, another at the top middle and
two small patches on the left.](gtm_files/figure-html/collections-1.png)

The countries with missing values are over-represented on the right of
the map, among the low income countries, at the bottom middle, where
Latin America lies, and at the top middle, where the Middle East lies:
11 of the 25 countries of Latin America and the Caribbean and 19 of the
46 of Sub-Saharan Africa have missing values, against 4 of the 48 of
Europe and Central Asia, whose high income countries hold the left of
the map.

## Robust noise

The Gaussian noise of the GTM makes its mapping sensitive to outliers:
an observation far from the map pulls it as the square of its distance,
and inflates the variance of the noise. With `robust = TRUE` in
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
the noise follows Student distributions instead, whose heavy tails leave
room for such observations: this is the t-GTM of Vellido (2006). The
degrees of freedom of the distributions are estimated with the other
parameters, unless
[`gtm_robust()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md)
gives them: the fewer they are, the heavier the tails, and the Gaussian
GTM is the limit of large values.

``` r

robust_gtm <- fit(update(model, robust = TRUE), X)
robust_gtm
#> 
#> ── Generative topographic mapping ──
#> 
#> • Grid: hexagonal grid of 24 x 18 units, diameter 27.73.
#> • Basis: 9 Gaussian functions and a constant, on a hexagonal grid of 3 x 3
#> units, diameter 2.646, standard deviation 8.984 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, 54 iterations, converged.
#> • Noise: Student distributions, 3.585 degrees of freedom (estimated), squared
#> scale 0.1167.
c(gaussian = 1 / gtm$beta, student = 1 / robust_gtm$beta)
#>  gaussian   student 
#> 0.2065400 0.1167475
```

The degrees of freedom are few, far from the Gaussian limit: some
countries are far from the map. They are close to the smallest value
allowed here, 3.42. With 121 countries, 19 indicators and 10 basis
functions, heavier tails would let the noise shrink around a few
countries (see
[`?gtm_robust`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md)).
The squared scale of the noise is a little more than half the variance
of the Gaussian noise: it describes the bulk of the countries, and the
outliers no longer inflate it.

Each observation has a robust weight, by which it counts in the mapping
and in the scale of the noise: about 1 for a country at the scale of the
noise, close to 0 for an outlier. The countries of lowest weights are
those that the map represents least well.

``` r

robust_weights <- setNames(robust_gtm$robust_weights, rownames(X))
outliers <- order(robust_weights)[1:6]
data.frame(
  code = complete$iso3,
  weight = round(robust_weights, 2),
  gaussian = round(augment(gtm)$.distance, 2),
  student = round(augment(robust_gtm)$.distance, 2)
)[outliers, ]
#>                  code weight gaussian student
#> Ukraine           UKR   0.09     4.57    5.19
#> Afghanistan       AFG   0.13     1.96    4.32
#> Gabon             GAB   0.15     2.08    3.95
#> Congo, Dem. Rep.  COD   0.16     1.68    3.87
#> Timor-Leste       TLS   0.16     3.30    3.80
#> Sri Lanka         LKA   0.20     3.33    3.31
```

The last two columns are the distances between each country and the
prototype of its unit, in both maps, the indicators being standardised.
The Gaussian GTM bends its mapping towards Afghanistan, Gabon and the
Democratic Republic of the Congo, which end at a distance of about 2
from it. The robust GTM leaves them about twice as far: the other
countries shape its mapping.

``` r

codes <- replace(rep(NA, nrow(X)), outliers, complete$iso3[outliers])
named <- function(map, title) {
  autoplot(map,
    colour = pmin(robust_weights, 1), labels = codes, background = "none"
  ) +
    labs(title = title, colour = "robust weight (at most 1)")
}
wrap_plots(
  named(gtm, "Gaussian noise"), named(robust_gtm, "Student noise"),
  guides = "collect"
) &
  theme(legend.position = "bottom")
```

![The posterior means of the countries in the Gaussian GTM and in the
robust GTM, side by side, within the outline of each map, coloured by
their robust weights from dark purple (close to 0) to yellow (1 or
more). The six countries of lowest weights are labelled by their codes.
In the Gaussian GTM, Afghanistan is in the top right corner, Gabon and
the Democratic Republic of the Congo on the bottom border, on the right;
Ukraine is left of the centre, Sri Lanka and Timor-Leste right of it. In
the robust GTM, Afghanistan stays near the top right corner; Gabon and
the Democratic Republic of the Congo are on the right, at mid-height,
close to Timor-Leste and Sri Lanka; Ukraine is at the
centre.](gtm_files/figure-html/robust-means-1.png)

In the Gaussian GTM, Gabon and the Democratic Republic of the Congo are
alone on the bottom border of the map, which stretches to reach them. In
the robust GTM, they are among the other countries of the right of the
map, far from their prototypes. The two maps differ by more than their
noise, though. A robust GTM also starts from weighted observations:
outliers grouped on one side of the data would otherwise turn the
principal axes from which a map starts (see
[`?gtm_robust`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md),
and
[`vignette("gtm-explained")`](https://fabrice-rossi.github.io/yasomi/articles/gtm-explained.md)
for a curve with outliers).

The robust noise applies to every type of data of a GTM: the
dissimilarities and the kernels of the last section, and the numerical
variables of data with multinomial factors.

## Saliency of the variables

A GTM gives every variable the same role and the same noise. With
`saliency = TRUE` in
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
each variable has a variance of the noise of its own and a *saliency*,
the probability that its values are related to the map: the feature
saliency of Law, Figueiredo and Jain (2004), which Maniyar and Nabney
(2006) applied to the GTM. A value unrelated to the map follows the
distribution of all the observations of its variable. To see what the
saliencies tell, we add five variables of pure noise to the indicators.

``` r

set.seed(229)
noise <- matrix(rnorm(5 * nrow(X)),
  ncol = 5, dimnames = list(NULL, paste0("noise", 1:5))
)
noisy <- cbind(X, noise)
salient <- fit(update(model, saliency = TRUE), noisy)
salient
#> 
#> ── Generative topographic mapping ──
#> 
#> • Grid: hexagonal grid of 24 x 18 units, diameter 27.73.
#> • Basis: 9 Gaussian functions and a constant, on a hexagonal grid of 3 x 3
#> units, diameter 2.646, standard deviation 8.984 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, 143 iterations, converged.
#> • Variances of the Gaussians: one per variable, from 0.01502 to 0.2698.
#> • Saliency of the 24 variables: from 0 to 1, 2 at 0.
```

The saliencies are estimated with the other parameters. The model also
takes saliencies that it keeps: with `gtm_saliency(1)`, every variable
is related to the map and only the variances differ. The display of the
saliencies then draws the share of the variance of each variable that
the map explains.

``` r

variance <- fit(update(model, saliency = gtm_saliency(1)), noisy)
wrap_plots(
  autoplot(salient, type = "saliency") + labs(title = "Saliencies"),
  autoplot(variance, type = "saliency") +
    labs(title = "A variance per variable")
)
```

![Two bar charts side by side, one bar per variable, the 19 indicators
and the five noise variables, sorted. Left, the saliencies: the five
noise variables are at the bottom, two at 0 and three between 0.2 and
0.3; the labour force participation of women, the trade and the forest
area follow, between 0.4 and 0.5; the other 16 indicators are above
0.75, and five of them at 1. Right, the share of the variance that a GTM
with a variance per variable explains: the five noise variables are at
the bottom, below 0.2; the trade and the forest area follow, at 0.34 and
0.42; the other indicators are at 0.5 or above, and 11 of them above
0.8.](gtm_files/figure-html/saliency-bars-1.png)

Both models put the five noise variables last, and two saliencies are
exactly 0: these variables have left the map. Neither gives a verdict,
though. Three noise variables keep a saliency between 0.2 and 0.3, and
three indicators are not far above them: the labour force participation
of women, the trade and the forest area, which are among the four
indicators that the second map explains least. With 121 countries, the
saliencies are uncertain, and a variable with two modes or with tied
values has an intermediate saliency without any relation to the map (see
[`?gtm_saliency`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md)).

The saliencies are a diagnostic of the variables more than a better map.
Once the noise variables are known, the map to read is the GTM of the
other variables, here the first map of this vignette. The sparse weights
of a SOM (see
[`vignette("vectors")`](https://fabrice-rossi.github.io/yasomi/articles/vectors.md))
answer the same question by a test of each variable against the
permutations of the observations. On these data, they leave out the five
noise variables and keep the 19 indicators:

``` r

sparse <- fit(
  som_model(
    suggest_grid(noisy),
    algorithm = som_batch(adaptive = som_adaptive(sparse = TRUE))
  ),
  noisy
)
subset(sparse$sparse$views, !kept)
#>      view  kept     ratio
#> 20 noise1 FALSE 0.8095626
#> 21 noise2 FALSE 0.9198470
#> 22 noise3 FALSE 0.8686537
#> 23 noise4 FALSE 0.6299535
#> 24 noise5 FALSE 0.7759162
```

## Factors and formulas

[`fit()`](https://generics.r-lib.org/reference/fit.html) also takes a
data frame with factors, or a formula and its data, as for a SOM (see
[`vignette("mixed-data")`](https://fabrice-rossi.github.io/yasomi/articles/mixed-data.md)).
Each factor is coded by the indicators of its levels, weighted as the
argument `factors` of
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)
says, and `scaling` standardises the numerical variables. Here the
region and the income group of the countries take part in the map, with
the 19 indicators.

``` r

mixed <- cbind(complete[indicators], properties[c("region", "income")])
mixed_gtm <- fit(gtm_model(grid, scaling = "unit_variance"), mixed)
mixed_gtm
#> 
#> ── Generative topographic mapping ──
#> 
#> • Grid: hexagonal grid of 24 x 18 units, diameter 27.73.
#> • Basis: 9 Gaussian functions and a constant, on a hexagonal grid of 3 x 3
#> units, diameter 2.646, standard deviation 8.984 (width 1).
#> • Regularisation: 0.001.
#> • Scaling: centred variables of unit variance.
#> • Factors coded by balanced indicators: region and income.
#> • Training: EM algorithm, 178 iterations, converged.
#> • Variance of the Gaussians: 0.1489.
```

A formula chooses and transforms the variables, as in
`fit(model, ~ log(gdp_per_capita) + urban + region, countries)`.
[`predict()`](https://rdrr.io/r/stats/predict.html),
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md),
[`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)
and [`logLik()`](https://rdrr.io/r/stats/logLik.html) take new countries
as the training ones, in a data frame with the same variables.

The component planes show one plane per variable. A numerical variable
is drawn as before. A factor is drawn whole: the mapping gives the
proportions of its levels at each place of the map, and the plane shows
the main one, whose colour fades to white as its proportion decreases.
The title of a factor gives the share of the variance of its indicators
that the map explains.

``` r

autoplot(mixed_gtm,
  type = "components",
  variables = c("gdp_per_capita", "infant_mortality", "region", "income")
) &
  theme(legend.position = "bottom", legend.box = "vertical")
```

![Four smooth planes in two rows. GDP per capita (R squared 0.94)
decreases from the left to the right of the map, infant mortality (0.91)
increases. The region (0.61): Europe and Central Asia holds the left of
the map at mid-height, the Middle East the top, Latin America the
bottom, left of the middle, East Asia and the Pacific a pale patch in
the centre and Sub-Saharan Africa the right; North America and South
Asia appear nowhere. The income group (0.75) forms four vertical bands,
from the high incomes on the left to the low ones along the right edge.
The planes are faded at the bottom right and in an arc below the
centre.](gtm_files/figure-html/factor-planes-1.png)

The map keeps the layout of the first one, from the high incomes on the
left to the low ones on the right, and the regions lie where their
countries were. These planes are not the property landscapes of the
first map, which counted the countries of each level around each place:
the levels are now variables of the model, and the planes draw its
mapping. North America, with two countries, and South Asia, with six,
are the main level nowhere. The map explains the factors less well than
most indicators: an indicator takes the values 0 and 1 only, which a
smooth mapping with a Gaussian noise approximates. For the same reason,
the proportions of the levels sum to one but can leave the interval from
0 to 1, as those that
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives for the
units:

``` r

proportions <- tidy(mixed_gtm)
range(proportions[startsWith(names(proportions), "region_")])
#> [1] -0.8842763  1.3035535
```

The planes clip them to this interval.

### Multinomial factors

With `factors = "multinomial"`, the factors are no longer coded as
numerical variables. The numerical variables keep their Gaussian noise,
and each factor has a multinomial distribution, whose probabilities the
mapping gives at each place of the map. This model is the generalised
GTM of Randrianandrasana, Mumtaz and Nabney (2015).

``` r

multinomial_gtm <- fit(
  gtm_model(grid, scaling = "unit_variance", factors = "multinomial"), mixed
)
multinomial_gtm
#> 
#> ── Generative topographic mapping ──
#> 
#> • Grid: hexagonal grid of 24 x 18 units, diameter 27.73.
#> • Basis: 9 Gaussian functions and a constant, on a hexagonal grid of 3 x 3
#> units, diameter 2.646, standard deviation 8.984 (width 1).
#> • Regularisation: 0.001.
#> • Scaling: centred variables of unit variance.
#> • Factors with multinomial distributions: region and income.
#> • Training: EM algorithm, 101 iterations, converged.
#> • Variance of the Gaussians: 0.2052.
probabilities <- tidy(multinomial_gtm)
range(probabilities[startsWith(names(probabilities), "region_")])
#> [1] 1.486498e-10 9.999988e-01
```

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) now gives
probabilities, which stay between 0 and 1. The planes of the two factors
show what changes, for the map of the coded factors on the left and for
the multinomial one on the right.

``` r

plane <- function(map, variable) {
  autoplot(map, type = "components", variables = variable)
}
wrap_plots(
  plane(mixed_gtm, "region") + labs(title = "Coded factors"),
  plane(multinomial_gtm, "region") + labs(title = "Multinomial factors"),
  plane(mixed_gtm, "income"),
  plane(multinomial_gtm, "income"),
  ncol = 2, guides = "collect"
) &
  theme(legend.position = "bottom", legend.box = "vertical")
```

![Four smooth planes, the map of the coded factors on the left and the
map of the multinomial factors on the right. The region, top row (R
squared 0.61 and 0.71): both maps have Europe and Central Asia on the
left, the Middle East along the top, Latin America at the bottom, East
Asia and the Pacific in the centre and Sub-Saharan Africa on the right.
On the right map, the colours are more saturated, South Asia has a small
region right of the top middle and North America a sliver at the bottom
edge. The income group, bottom row (0.75 and 0.83): four bands from the
high incomes on the left to the low ones on the right in both maps. On
the right map, the high incomes also run along the bottom, and the band
of the low incomes is wider and more
saturated.](gtm_files/figure-html/multinomial-planes-1.png)

The two maps have the same layout. The multinomial one explains the
factors better, as the titles of the planes say, and its regions are
more marked: a probability can come close to 0 or 1, where a proportion
fitted with a Gaussian noise is pulled towards the middle. South Asia
now has a region of its own, and North America a sliver at the bottom
edge.

The functions for fitted maps follow the model. The squared distance
between a country and a prototype is defined from the likelihood: it is
minus the logarithm of the density of the country at this latent point,
times twice the variance of the noise, up to a constant. For the
numerical variables, this is their squared distance, as in any GTM. Each
factor adds minus the logarithm of the probability of the level of the
country, on the same scale
([`vignette("gtm-explained")`](https://fabrice-rossi.github.io/yasomi/articles/gtm-explained.md)
computes it on two factors). The closest unit, which
[`predict()`](https://rdrr.io/r/stats/predict.html) gives, is then the
most probable one. The magnification factors measure the changes of the
probabilities on the same scale. The model defines no distance between
distant prototypes, nor between two countries: the functions that need
one, as
[`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md),
refuse this map (see the section “Multinomial factors” of
[`?fit.gtm_model`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)).
The log-likelihood is that of the data themselves: the density of the
numerical variables times the probabilities of the levels. It cannot be
compared with that of the first map, in which the coded factors have a
density too.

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

A list of dissimilarities is combined into one, the square root of the
sum of their squares, as for a SOM, with weights 1: a GTM does not adapt
them. On many observations, the GTM of the whole dissimilarities is
costly, as its prototypes have one coefficient per observation:
[`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md)
places the observations by their dissimilarities to a few landmarks, and
[`fit()`](https://generics.r-lib.org/reference/fit.html) fits the GTM of
vector data to these coordinates (see
[`vignette("dissimilarities")`](https://fabrice-rossi.github.io/yasomi/articles/dissimilarities.md)).

## References

Bishop, C. M., Svensén, M. and Williams, C. K. I. (1997) Magnification
factors for the GTM algorithm, in: *Proceedings of the IEE Fifth
International Conference on Artificial Neural Networks*, pp. 64–69.

Bishop, C. M., Svensén, M. and Williams, C. K. I. (1998) GTM: the
generative topographic mapping, *Neural Computation*, 10(1), 215–234.

Gisbrecht, A., Mokbel, B. and Hammer, B. (2011) Relational generative
topographic mapping, *Neurocomputing*, 74(9), 1359–1371.

Law, M. H. C., Figueiredo, M. A. T. and Jain, A. K. (2004) Simultaneous
feature selection and clustering using mixture models, *IEEE
Transactions on Pattern Analysis and Machine Intelligence*, 26(9),
1154–1166.

Lin, A., Horvath, D., Afonina, V., Marcou, G., Reymond, J.-L. and
Varnek, A. (2018) Mapping of the available chemical space versus the
chemical universe of lead-like compounds, *ChemMedChem*, 13, 540–554.

Maniyar, D. M. and Nabney, I. T. (2006) Data visualization with
simultaneous feature selection, in: *IEEE Symposium on Computational
Intelligence in Bioinformatics and Computational Biology*.

Randrianandrasana, M. F., Mumtaz, S. and Nabney, I. T. (2015)
Visualisation of heterogeneous data with the generalised generative
topographic mapping, in: *Proceedings of the 6th International
Conference on Information Visualization Theory and Applications*,
pp. 233–238.

Vellido, A. (2006) Missing data imputation through GTM as a mixture of
t-distributions, *Neural Networks*, 19(10), 1624–1635.
