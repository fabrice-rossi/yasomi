# Incomplete data, outliers and the weights of the variables

The self-organising map (SOM) of vector data compares the observations
with the prototypes of its units by the Euclidean distance. It therefore
assumes that every variable is observed, that the variables have
comparable scales, and that they matter equally; and as its prototypes
are weighted means of observations, a few atypical observations can pull
them. This vignette presents the options of yasomi that relax these
assumptions, on the `countries` data (see
[`vignette("yasomi", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md)):

- the scaling of the variables by the specification of the map;
- the training on data with missing values, and their imputation;
- the robust updates, which limit the influence of the outliers;
- the adaptive weights of the variables, which measure how much each of
  them organises the map.

``` r

library(yasomi)
library(ggplot2)
library(patchwork)
```

## Data and scaling

The 19 indicators of the `countries` data have very different scales. As
in the other vignettes, we take the logarithms of the four very skewed
ones, but we keep all the countries, including those with missing
values.

``` r

indicators <- names(countries)[8:26]
skewed <- c("gdp_per_capita", "co2_per_capita", "trade", "infant_mortality")
X <- as.matrix(countries[indicators])
X[, skewed] <- log(X[, skewed])
rownames(X) <- countries$country
c(
  missing_values = sum(is.na(X)),
  incomplete_countries = sum(!complete.cases(X))
)
#>       missing_values incomplete_countries 
#>                   83                   51
```

Instead of scaling the data before fitting the map, the specification
can scale them itself, with its `scaling` argument: `"centre"` centres
the variables, `"unit_variance"` also divides them by their standard
deviations (both weighted by the weights of the observations, when they
are given). The fitted map keeps the centres and the scales:
[`predict()`](https://rdrr.io/r/stats/predict.html) and the quality
measures apply them to new data, given in their original units.

``` r

model <- som_model(som_grid(8, 6, topology = "hexagonal"),
  scaling = "unit_variance"
)
model
#> 
#> ── Self-organising map specification ──
#> 
#> • Grid: hexagonal grid of 8 x 6 units, diameter 8.66.
#> • Training: batch algorithm, continuous annealing with 34 radii from 5.774 down
#> to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
#> • Scaling: centred variables of unit variance.
#> • Initialisation: principal component analysis.
```

## Missing values

### Training with missing values

The SOM of yasomi accepts data with missing values (`NA`), as long as
each observation and each variable has an observed value (Cottrell and
Letrémy, 2005): the distance between an observation and a prototype is
computed on the observed variables of the observation only, and each
variable of a prototype is updated from the observed values of this
variable. The initialisations replace the missing values by the means of
their variables.

``` r

map <- fit(model, X)
glance(map)
#>   units observations empty_units quantisation_error topographic_error
#> 1    48          172           0           2.793045         0.1337209
#>   kaski_lagus_error   energy
#> 1          4.019864 3.074794
```

The quality measures and
[`predict()`](https://rdrr.io/r/stats/predict.html) compute the
distances in the same way. The next display colours each unit by its
number of incomplete countries: they are found all over the map, but
more of them in the units of its left side.

``` r

incomplete <- tabulate(map$unit[!complete.cases(X)], map$model$grid$size)
autoplot(map, fill = incomplete) +
  labs(fill = "incomplete\ncountries")
```

![A hexagonal grid of 6 rows of 8 cells, each cell drawn with an area
proportional to the number of countries of its unit and coloured by the
number of countries with missing values in the unit, from 0 (dark
purple) to 6 (yellow). Most units have at most two incomplete countries;
the unit of the bottom right corner has six, the last unit of the fourth
row four, and two units of the top row and one of the fifth row
three.](vectors_files/figure-html/missing-hits-1.png)

The incomplete countries do not disorganise the map. Its component
planes are close to those of the map of the 121 complete countries. The
next display shows the planes of four indicators, each rescaled from its
minimum to its maximum on its map. To compare maps, patchwork puts their
planes one above the other.

``` r

compare_components <- function(maps, variables) {
  wrap_plots(lapply(names(maps), function(name) {
    autoplot(maps[[name]], type = "components", variables = variables) +
      ggtitle(name)
  }), ncol = 1, guides = "collect") &
    facet_wrap(vars(.data$variable), nrow = 1) &
    theme(legend.position = "bottom")
}
complete_data <- X[complete.cases(X), ]
standard <- fit(model, complete_data)
compare_components(
  list("complete countries" = standard, "all countries" = map),
  c("gdp_per_capita", "life_expectancy", "fertility", "forest")
)
```

![Two rows of four component planes, of GDP per capita, life expectancy,
fertility and forest, coloured from dark purple (minimum) to yellow
(maximum): on top for the map of the complete countries, below for the
map of all the countries. The two rows are alike: GDP per capita and
life expectancy are highest on the left of the maps and lowest in their
bottom right corner, fertility the reverse, and the share of forest is
patchy, with its highest values in the lower half of the
maps.](vectors_files/figure-html/missing-components-1.png)

### Imputation

[`som_impute()`](https://fabrice-rossi.github.io/yasomi/reference/som_impute.md)
fills the missing values of the training data (or of new data) with the
values of the prototypes of the units of the observations, in the
original units of the data.

``` r

imputed <- som_impute(map)
missing_gdp <- is.na(X[, "gdp_per_capita"])
round(exp(imputed[missing_gdp, "gdp_per_capita"]))
#>                      Cuba                   Eritrea Korea, Dem. People's Rep. 
#>                     23563                      3649                     13274 
#>               South Sudan             Venezuela, RB               Yemen, Rep. 
#>                      1605                     15930                      3844
```

An imputed value is the value of the variable in the countries of the
same unit, which resemble the country on its observed indicators: it is
as good as the relation between the observed indicators and the missing
one. We can estimate its accuracy on values that we hide: in the
complete countries, we remove 10% of the values at random, fit the map,
impute them, and compare the imputations with the hidden values, in
standard deviations of their variables. The imputation by the means of
the variables is the reference.

``` r

complete <- which(complete.cases(X))
centres <- colMeans(X, na.rm = TRUE)
scales <- apply(X, 2, sd, na.rm = TRUE)
set.seed(1)
trials <- lapply(1:5, function(trial) {
  cells <- cbind(
    sample(complete, 0.1 * length(complete) * ncol(X), replace = TRUE),
    sample(ncol(X), 0.1 * length(complete) * ncol(X), replace = TRUE)
  )
  cells <- unique(cells)
  hidden <- X
  hidden[cells] <- NA
  som <- som_impute(fit(model, hidden))[cells]
  means <- colMeans(hidden, na.rm = TRUE)[cells[, 2]]
  ## in standard deviations of the variables, from their means
  standard <- function(values) {
    (values - centres[cells[, 2]]) / scales[cells[, 2]]
  }
  error <- function(values) {
    sqrt(mean((standard(values) - standard(X[cells]))^2))
  }
  list(
    errors = c(som = error(som), means = error(means)),
    values = data.frame(
      hidden = standard(X[cells]),
      imputed = c(standard(som), standard(means)),
      method = rep(c("map", "means"), each = nrow(cells))
    )
  )
})
accuracy <- sapply(trials, `[[`, "errors")
rowMeans(accuracy)
#>       som     means 
#> 0.6885601 0.9630348
```

The map divides the error of the imputation by the means by about 1.4.
The imputed values of the five trials against the hidden ones show it:

``` r

imputations <- do.call(rbind, lapply(trials, `[[`, "values"))
ggplot(imputations, aes(hidden, imputed)) +
  geom_abline(colour = "grey50", linetype = "dashed") +
  geom_point(alpha = 0.3, size = 0.8) +
  facet_wrap(vars(method)) +
  coord_equal() +
  labs(
    x = "hidden value (standard deviations from the mean)",
    y = "imputed value"
  )
```

![Two scatter plots of the imputed values against the hidden ones, in
standard deviations from the means of their variables, for the five
trials, with the diagonal dashed. With the map, the points follow the
diagonal, spread around it by about half a standard deviation, a few of
them far below it (imputed values down to -5). With the means, all the
points lie on a horizontal line at
0.](vectors_files/figure-html/imputation-plot-1.png)

The imputations of the map follow the hidden values, although a few of
them are far off; the means impute the same value to every country.

## Outliers and robust updates

The batch update of a prototype is the mean of the observations of the
neighbourhood of its unit, weighted by their influences: an observation
far from all the prototypes pulls the prototype of its unit, and those
of the neighbouring units, towards it. With
`som_batch(robust = som_robust(...))`, the updates become those of
M-estimators (López-Rubio et al., 2015): after each assignment, each
observation gets a robust weight computed from its distance to the
prototype of its unit, divided by the median of these distances, and the
updates use the product of these weights and of the weights of the
observations. The method `"huber"` (the default of
[`som_robust()`](https://fabrice-rossi.github.io/yasomi/reference/som_robust.md))
gives the weight 1 to the observations up to `tuning` times the median
distance (2 by default), and decreasing weights beyond; `"bisquare"`
(Tukey’s biweight) decreases smoothly to 0 at `tuning` times the median
distance (7 by default); `"absolute"` makes the prototypes spatial
medians. `"median"` computes coordinate-wise medians instead, without
robust weights: each variable of a prototype is the median of this
variable over the observations of the neighbourhood of its unit,
weighted by their influences.

``` r

robust <- fit(
  update(model, algorithm = som_batch(robust = som_robust("bisquare"))), X
)
robust
#> 
#> ── Self-organising map ──
#> 
#> • Grid: hexagonal grid of 8 x 6 units, diameter 8.66.
#> • Training: batch algorithm, continuous annealing, bisquare robust weights
#> (tuning 7) with 34 radii from 5.774 down to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
#> • Scaling: centred variables of unit variance.
```

The fitted map holds the robust weights of the observations computed
from its final assignment: the countries of lowest weights are those
that the map represents least well.

``` r

robust_weights <- setNames(robust$robust_weights, rownames(X))
round(head(sort(robust_weights), 10), 2)
#>       Somalia, Fed. Rep.                    Sudan     Syrian Arab Republic 
#>                     0.67                     0.72                     0.76 
#> Central African Republic                  Liberia                  Ukraine 
#>                     0.77                     0.78                     0.78 
#>               Mauritania                    Qatar              South Sudan 
#>                     0.82                     0.82                     0.83 
#>                    Niger 
#>                     0.85
```

``` r

outliers <- rank(robust_weights) <= 10
autoplot(robust,
  type = "labels",
  values = ifelse(outliers, rownames(X), "")
)
```

![A hexagonal grid of 6 rows of 8 cells, with the names of the ten
countries of lowest robust weights in the cells of their units. The unit
of the bottom right corner holds the Central African Republic, Liberia,
Niger, Somalia and South Sudan; Mauritania and Sudan share a unit of the
right column, below that of the Syrian Arab Republic in the top right
corner; Ukraine is on the bottom row, on the left, and Qatar in the
second cell of the top row.](vectors_files/figure-html/robust-map-1.png)

They are some of the poorest countries, several of them at war, and
Qatar, whose indicators combine unusually; with the robust updates, they
influence the prototypes less than the other countries. The u-matrices
of the map without and with robust updates show the difference. On the
first one, the two largest values are near the top right corner, close
to the units of Sudan, of the Syrian Arab Republic and of Mauritania,
which pull the prototypes of their units away from those of their
neighbours; the robust updates lower them markedly. The rest of the two
u-matrices is alike.

The map of coordinate-wise medians differs more: its u-matrix has more
contrast, darker on the left and brighter in the top right corner, in
the unit of Afghanistan and of the Republic of Yemen. A median ignores
the observations of the neighbouring units as long as those of the unit
hold most of the weight, whereas a mean always mixes them in: the
medians smooth the map less.

``` r

median_map <- fit(
  update(model, algorithm = som_batch(robust = som_robust("median"))), X
)
robust_maps <- list(standard = map, robust = robust, median = median_map)
robust_plots <- lapply(names(robust_maps), function(name) {
  autoplot(robust_maps[[name]], type = "u_matrix") + ggtitle(name)
})
wrap_plots(share_scales(robust_plots), guides = "collect") &
  theme(legend.position = "bottom")
```

![Three u-matrices side by side, of the map without robust updates, of
the map with the bisquare robust updates and of the map of
coordinate-wise medians, coloured from dark purple (mean distance 1.2)
to yellow (4.5). The first two are alike, dark on the left and lighter
on the right, except near the top right corner: the third cell from the
right of the top row and the last cell of the second row are light green
on the first map, darker on the second one. The third u-matrix has more
contrast: darker on the left, darkest in the bottom left corner, with
light green cells at the bottom right and its only yellow cell in the
top right corner.](vectors_files/figure-html/robust-u-matrix-1.png)

## Adaptive weights of the variables

The Euclidean distance gives the same importance to all the (scaled)
variables. With `som_batch(adaptive = TRUE)`, the distance becomes a
weighted sum over the variables, whose weights are adapted during the
training (de Carvalho et al., 2016): after each update of the
prototypes, the weight of a variable is inversely proportional to its
dispersion within the neighbourhoods of the map, the product of the
weights being 1. A variable that varies little within the neighbourhoods
receives a large weight: the map organises it well. The adaptive weights
need complete data. They start from the weights of a map of a single
unit, inversely proportional to the variances of the variables, so that
the map does not depend on the units of the variables. Here the
variables are scaled, and their weights start from 1.

``` r

adaptive_model <- update(model, algorithm = som_batch(adaptive = TRUE))
adaptive <- fit(adaptive_model, complete_data)
round(sort(adaptive$variable_weights, decreasing = TRUE), 2)
#>             internet          electricity              over_65 
#>                 2.96                 2.82                 2.43 
#>       gdp_per_capita     infant_mortality      life_expectancy 
#>                 2.24                 2.08                 1.75 
#> adolescent_fertility       drinking_water       co2_per_capita 
#>                 1.53                 1.52                 1.44 
#>            fertility          agriculture  secondary_enrolment 
#>                 1.11                 0.93                 0.78 
#>    population_growth     renewable_energy                urban 
#>                 0.58                 0.58                 0.56 
#>   health_expenditure                trade        female_labour 
#>                 0.39                 0.36                 0.34 
#>               forest 
#>                 0.25
```

The `"weights"` display of
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
draws them as the share of each variable in the total dispersion of the
weighted data. The variables start standardised, with equal shares (the
dashed line); here, the variables being scaled, the shares are
proportional to the weights.

``` r

autoplot(adaptive, type = "weights", form = "bars")
```

![A horizontal bar chart of the shares of the 19 indicators in the
dispersion of the weighted data, sorted, with a dashed line at the equal
share, about 0.05. Internet, electricity, over 65 and GDP per capita
have the largest shares, between 0.09 and 0.12; trade, female labour and
forest the smallest ones, between 0.01 and
0.015.](vectors_files/figure-html/adaptive-weights-1.png)

The development indicators organise the map: access to the internet and
to electricity, age of the population, income. The share of forest, the
participation of women in the labour force and the openness to trade
vary within its neighbourhoods. The fitted map lives in the space of the
weighted variables: its prototypes and the data it keeps are multiplied
by the square roots of the weights, which its scaling includes, so that
[`predict()`](https://rdrr.io/r/stats/predict.html) and the quality
measures use the weighted distances (and are not comparable with those
of the map without weights).

The component planes explain the weights, on the map without weights of
the complete countries, as on the adaptive map: the two most weighted
indicators vary smoothly across the map, while the two least weighted
ones are patchier: they vary more within the neighbourhoods. The
adaptive weights change the map little here: its planes are close to
those of the map without weights, those of the most weighted indicators
slightly smoother.

``` r

ranked <- names(sort(adaptive$variable_weights, decreasing = TRUE))
compare_components(
  list(standard = standard, adaptive = adaptive),
  ranked[c(1, 2, length(ranked) - 1, length(ranked))]
)
```

![Two rows of four component planes, of internet, electricity, female
labour and forest, coloured from dark purple (minimum) to yellow
(maximum): on top for the map without weights of the complete countries,
below for the adaptive map. On both maps, internet and electricity are
high on most of the map and decrease smoothly towards its right edge,
while female labour and forest are patchier, with cells of quite
different colours side by
side.](vectors_files/figure-html/adaptive-components-1.png)

The weights can also be shared by groups of variables, given to
[`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md)
by a vector with the group of each variable: here, the domains of the
indicators. Each group starts with a weight inversely proportional to
its total variance, here to its number of indicators, so that every
domain starts with the same importance.

``` r

domains <- c(
  life_expectancy = "health", fertility = "demography",
  infant_mortality = "health", adolescent_fertility = "demography",
  over_65 = "demography", population_growth = "demography",
  urban = "economy", gdp_per_capita = "economy", agriculture = "economy",
  trade = "economy", secondary_enrolment = "education",
  internet = "education", electricity = "infrastructure",
  drinking_water = "infrastructure", health_expenditure = "health",
  female_labour = "economy", co2_per_capita = "environment",
  renewable_energy = "environment", forest = "environment"
)[indicators]
grouped <- fit(
  update(model,
    algorithm = som_batch(adaptive = som_adaptive(groups = domains))
  ),
  complete_data
)
domain_weights <- tapply(grouped$variable_weights, domains, unique)
round(sort(domain_weights, decreasing = TRUE), 2)
#> infrastructure      education         health     demography    environment 
#>           3.45           2.18           0.88           0.69           0.60 
#>        economy 
#>           0.36
```

The infrastructures and the education weigh most, the economy, whose
indicators are heterogeneous, least. The history of the weights shows
how they part from their equal start during the training. The education
gains its share in the first assignments, while the radius is large; the
infrastructures gain most of theirs at the end, when the radius becomes
small.

``` r

autoplot(grouped, type = "weights") +
  theme(legend.position = "bottom")
```

![Six lines giving the shares of the domains in the dispersion of the
weighted data from the start (assignment 0) to the last update, after
assignment 34, all starting at one sixth. Infrastructure rises to 0.20
within ten assignments, then to 0.34 at the end, most steeply over the
last fifteen. Education rises to about 0.21 within ten assignments and
stays there. Health and demography decrease slowly to about 0.13,
economy and environment steadily to about
0.09.](vectors_files/figure-html/groups-history-1.png)

The weights favour the variables that the map makes nearly constant
within its neighbourhoods, and this can go too far. A variable with a
few distinct values can become constant within the units and take almost
all the weight.
[`?som_adaptive`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md)
explains how to detect it. Noise variables, unrelated to the others,
keep a small weight but are not removed: the sparse weights remove them.

### Sparse weights

With `som_adaptive(sparse = TRUE)`, the weights leave out the variables
that the map does not organise more than chance. After each update, the
dispersion of the prototypes of each variable around its mean is
compared with its chance level: its mean plus two standard deviations
(`margin`) when the values of the variable are permuted at random among
the countries, which breaks their relation with the map. This mean and
this standard deviation have closed forms: no permutation is drawn. The
variables below their chance level get a null weight, the others a
weight that grows with their excess over it. The map is then refitted
with equal weights on the variables kept, from its prototypes and with a
narrow neighbourhood.

Three variables of pure noise are added to the indicators to show it.

``` r

set.seed(42)
noise <- matrix(rnorm(3 * nrow(complete_data)),
  ncol = 3, dimnames = list(NULL, paste0("noise_", 1:3))
)
noisy_data <- cbind(complete_data, noise)
sparse_model <- update(model,
  algorithm = som_batch(adaptive = som_adaptive(sparse = TRUE))
)
sparse <- fit(sparse_model, noisy_data)
views <- sparse$sparse$views
views[views$ratio < 1.6, ]
#>                 view  kept     ratio
#> 6  population_growth  TRUE 1.5283651
#> 10             trade  TRUE 1.5802665
#> 16     female_labour  TRUE 1.3943975
#> 19            forest  TRUE 1.1615201
#> 20           noise_1 FALSE 0.7324172
#> 21           noise_2 FALSE 0.7177761
#> 22           noise_3 FALSE 0.5418679
```

The noise variables are left out: their dispersion between the
neighbourhoods is 0.54 to 0.73 times their chance level. All the
indicators are kept, forest being the closest to its chance level, at
1.16 times it. The fitted map is the refit: its weights
(`variable_weights`) are 1 on the indicators, as for standardised
variables, and nearly zero on the noise. The `"weights"` display draws
the weights of the sparse training, the shares of the indicators growing
with their excess over their chance level. The adaptive weights of the
previous section, fitted to the same data, give each noise variable a
share close to that of forest.

``` r

adaptive_noisy <- fit(adaptive_model, noisy_data)
dense_bars <- autoplot(adaptive_noisy, type = "weights", form = "bars")
sparse_bars <- autoplot(sparse, type = "weights", form = "bars")
(dense_bars + ggtitle("adaptive weights")) |
  (sparse_bars + ggtitle("sparse weights"))
```

![Two horizontal bar charts of the shares of the 22 variables, 19
indicators and 3 noise variables, in the dispersion of the weighted
data, each sorted, with a dashed line at the equal share, about 0.045.
On the left, the adaptive weights: internet, electricity and GDP per
capita have the largest shares, about 0.10 to 0.11, decreasing to
forest, about 0.013, and the three noise variables just below it, about
0.008 to 0.01. On the right, the sparse weights: most indicators have
shares between 0.05 and 0.072, health expenditure, population growth and
trade about 0.03, female labour 0.02 and forest 0.01; the three noise
variables have no bar.](vectors_files/figure-html/sparse-weights-1.png)

The views kept depend on the map at the start: from random prototypes,
the sparse weights may leave out variables that organise the map, and
[`fit()`](https://generics.r-lib.org/reference/fit.html) warns. They
apply to groups of variables and to several dissimilarities in the same
way.

## References

Cottrell, M. and Letrémy, P. (2005) Missing values: processing with the
Kohonen algorithm, in: *Proceedings of Applied Stochastic Models and
Data Analysis (ASMDA 2005)*, pp. 489–496.

de Carvalho, F. A. T., Bertrand, P. and Simões, E. C. (2016) Batch SOM
algorithms for interval-valued data with automatic weighting of the
variables, *Neurocomputing*, 182, 66–81.

López-Rubio, E., Palomo, E. J. and Domínguez, E. (2015) Robust
self-organization with M-estimators, *Neurocomputing*, 151, 408–423.
