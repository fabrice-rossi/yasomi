
<!-- README.md is generated from README.Rmd. Please edit that file -->

# yasomi: Yet Another Self-Organising Map Implementation <a href="https://fabrice-rossi.github.io/yasomi/"><img src="man/figures/logo.svg" align="right" height="139" alt="yasomi website" /></a>

<!-- badges: start -->

[![R-CMD-check](https://github.com/fabrice-rossi/yasomi/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/fabrice-rossi/yasomi/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/fabrice-rossi/yasomi/graph/badge.svg)](https://app.codecov.io/gh/fabrice-rossi/yasomi)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![yasomi
version](https://fabrice-rossi.r-universe.dev/yasomi/badges/version)](https://fabrice-rossi.r-universe.dev/yasomi)
[![yasomi
status](https://fabrice-rossi.r-universe.dev/yasomi/badges/checks)](https://fabrice-rossi.r-universe.dev/yasomi)
<!-- badges: end -->

`yasomi` aims to cover the state of the art of **self-organising maps**
(SOM) and of related topographic models, above all the **generative
topographic mapping** (GTM). Each method is implemented from its
original publication, cited in its documentation, behind a single
interface: a map is specified, fitted to the data, then used to predict,
describe and display.

A self-organising map clusters the data into units arranged on a grid,
its prior structure, so that units that are close on the grid have
similar prototypes: it summarises the data and shows their structure in
two dimensions.

## Features

- **Models.** Kohonen’s SOM, trained by the [batch or the online
  algorithm](https://fabrice-rossi.github.io/yasomi/articles/online.html),
  with [robust updates and adaptive or sparse weights of the
  variables](https://fabrice-rossi.github.io/yasomi/articles/vectors.html);
  the [GTM](https://fabrice-rossi.github.io/yasomi/articles/gtm.html),
  its probabilistic counterpart, [explained on data in the
  plane](https://fabrice-rossi.github.io/yasomi/articles/gtm-explained.html),
  with a Student noise against outliers, saliencies of the variables and
  multinomial factors; the
  [k-means](https://fabrice-rossi.github.io/yasomi/articles/kmeans.html),
  trained by the algorithms of the maps, with the same robust updates
  and weights of the variables.
- **Prior structures and scale.** Rectangular and hexagonal grids,
  [cylinders, tori, spheres, lines and
  rings](https://fabrice-rossi.github.io/yasomi/articles/structures.html),
  with their [neighbourhoods and
  annealing](https://fabrice-rossi.github.io/yasomi/articles/grids.html);
  [emergent maps of thousands of
  units](https://fabrice-rossi.github.io/yasomi/articles/large-maps.html),
  trained in parallel and [compared with UMAP and
  t-SNE](https://fabrice-rossi.github.io/yasomi/articles/emergent-maps.html).
- **Types of data.** Vectors with [missing
  values](https://fabrice-rossi.github.io/yasomi/articles/vectors.html),
  [factors, through
  formulas](https://fabrice-rossi.github.io/yasomi/articles/mixed-data.html),
  [dissimilarities and kernels, large ones through the Nyström
  approximation](https://fabrice-rossi.github.io/yasomi/articles/dissimilarities.html),
  [sparse data such as documents, through their principal
  coordinates](https://fabrice-rossi.github.io/yasomi/articles/documents.html),
  [contingency tables and
  surveys](https://fabrice-rossi.github.io/yasomi/articles/contingency.html).
  The GTM and the k-means take the same data, tables and surveys
  excepted.
- **Visualisation.** Displays of the maps with ggplot2: hit maps and
  densities, the u-matrix and its variants, gradient fields, component
  planes, glyphs, labels and images of the prototypes, each built on a
  data frame for custom displays; the displays of a GTM, with its
  posterior means, its magnification factors and landscapes of any
  variable; charts of the clusters of a k-means; [interactive
  displays](https://fabrice-rossi.github.io/yasomi/articles/interactive.html)
  with plotly and ggiraph, linked to other views, with an editor of
  groups of units; landscapes and globes in three dimensions with plotly
  and rgl.
- **Quality and choice of a map.** [Measures of the quantisation and of
  the topology
  preservation](https://fabrice-rossi.github.io/yasomi/articles/quality.html),
  the co-ranking of any projection, the quality of a map along its
  training, the reliability of a map, a GTM or a k-means by bootstrap,
  and a grid search over their parameters, with cross-validation.
- **Clustering and interpretation.** [Super-clusters of the
  units](https://fabrice-rossi.github.io/yasomi/articles/clustering.html)
  and their stability, with their probabilities for a GTM; [descriptions
  of the units and of the clusters by the variables, their
  importance](https://fabrice-rossi.github.io/yasomi/articles/interpretation.html)
  and graphs projected onto a map; a [case
  study](https://fabrice-rossi.github.io/yasomi/articles/departements.html)
  of the French presidential election of 2022.
- **tidymodels.** `predict()`, `augment()`, `tidy()` and `glance()`
  methods, and a [tidyclust
  model](https://fabrice-rossi.github.io/yasomi/articles/tidyclust.html)
  to tune maps in workflows.

## Installation

`yasomi` is not on CRAN yet. You can install the development version
from [R-universe](https://r-universe.dev/), which provides binary
packages for Windows and macOS, with:

``` r
install.packages("yasomi",
  repos = c("https://fabrice-rossi.r-universe.dev", "https://cloud.r-project.org")
)
```

or from GitHub with:

``` r
# install.packages("pak")
pak::pak("fabrice-rossi/yasomi")
```

The package contains C++ code: installing it from GitHub needs a
compiler (Rtools on Windows, the command line tools of Xcode on macOS).

## Example

The `countries` data hold 19 development indicators of the World Bank
for 172 countries. The 121 countries without missing values are kept,
the logarithms of four skewed indicators taken and all of them
standardised.

``` r
library(yasomi)
library(ggplot2)
indicators <- names(countries)[8:26]
complete <- countries[complete.cases(countries[indicators]), ]
skewed <- c("gdp_per_capita", "co2_per_capita", "trade", "infant_mortality")
complete[skewed] <- log(complete[skewed])
X <- scale(complete[indicators])
rownames(X) <- complete$country
```

A map is specified by `som_model()`, on a prior structure created by
`som_grid()`, and fitted to the data by `fit()`.

``` r
som <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), X)
som
#> 
#> ── Self-organising map ──
#> 
#> • Grid: hexagonal grid of 8 x 6 units, diameter 8.66.
#> • Training: batch algorithm, continuous annealing with 34 radii from 5.774 down
#> to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
glance(som)
#>   units observations empty_units quantisation_error topographic_error
#> 1    48          121           3           2.547765         0.1322314
#>   kaski_lagus_error   energy
#> 1          3.815316 2.852383
```

`autoplot()` displays the fitted map, here with the ISO codes of the
countries in the cells of their units.

``` r
autoplot(som, type = "labels", values = complete$iso3)
```

<img src="man/figures/README-labels-1.png" alt="A hexagonal grid of 8 by 6 cells with, in each cell, the ISO codes of the countries of its unit, up to seven, and three empty cells. The bottom left cell holds Finland, Japan, South Korea and Sweden, the bottom right one Burkina Faso, Chad, the Democratic Republic of the Congo, Madagascar, Malawi, Mali and Niger; the top left cell holds Bahrain, Oman, Qatar, Saudi Arabia and the United Arab Emirates, the top right one Bangladesh and Nepal." width="100%" />

The component planes show the indicators over the prototypes of the map.

``` r
autoplot(som,
  type = "components",
  variables = c(
    "life_expectancy", "fertility", "gdp_per_capita",
    "internet", "agriculture", "forest"
  )
)
```

<img src="man/figures/README-components-1.png" alt="Six hexagonal grids, one per indicator, with cells coloured from dark purple (minimum) to yellow (maximum). Life expectancy, GDP per capita and the use of the internet are high in the left columns and low in the right ones, the lowest in the bottom right corner; fertility and the share of agriculture are low on the left and high on the right edge. The forest cover is high in the bottom rows and low in the top ones." width="100%" />

The prototypes are clustered into super-clusters of units, which follow
the income groups of the World Bank, although the map did not use them.

``` r
clusters <- super_cluster(som, k = 4)
autoplot(clusters)
```

<img src="man/figures/README-super-clusters-1.png" alt="The hexagonal grid with, in each non-empty cell, a hexagon whose area is proportional to the number of countries of the unit, coloured by four super-clusters, with thick lines between them. Super-cluster 1 covers the three left columns, super-cluster 2 a band in the middle of the map from its top to its bottom, super-cluster 3 two groups of cells on the right, in the top right corner and at the bottom, and super-cluster 4 the lower part of the right edge and the bottom right corner." width="100%" />

``` r
table(super_cluster = clusters$cluster[som$unit], income = complete$income)
#>              income
#> super_cluster Low income Lower middle income Upper middle income High income
#>             1          0                   0                   6          46
#>             2          0                   7                  26           1
#>             3          1                  11                   4           0
#>             4         10                   9                   0           0
```

A GTM is specified and fitted in the same way, on a finer grid, which
only samples its latent space. Its default display places each country
at its posterior mean on the map, over the magnification factors of its
mapping: light where the mapping compresses the latent space, dark where
it stretches it.

``` r
gtm <- fit(gtm_model(som_grid(24, 18, topology = "hexagonal")), X)
autoplot(gtm, colour = complete$income)
```

<img src="man/figures/README-gtm-1.png" alt="Grey filled contours of the magnification factors over the latent rectangle, from light (0.1 to 0.15) to dark grey (1.5 to 2), with the 121 countries as points coloured by income group. The lightest region lies left of the middle, the darkest one in the top right corner. The high income countries are on the left, many along the left edge, the upper middle income ones in the middle, the lower middle income ones further right and the low income ones on the right, in darker grey." width="100%" />

## Learn more

- [Get
  started](https://fabrice-rossi.github.io/yasomi/articles/yasomi.html)
  presents a map of the countries step by step, the
  [articles](https://fabrice-rossi.github.io/yasomi/articles/index.html)
  cover each model and each type of data, with three case studies, and
  the
  [reference](https://fabrice-rossi.github.io/yasomi/reference/index.html)
  groups the functions by task.
- Other packages implement self-organising maps:
  [kohonen](https://CRAN.R-project.org/package=kohonen) (supervised and
  multi-layer maps),
  [SOMbrero](https://CRAN.R-project.org/package=SOMbrero) (the
  stochastic SOM for numerical data, contingency tables and
  dissimilarities) and
  [aweSOM](https://CRAN.R-project.org/package=aweSOM) (interactive
  displays).
