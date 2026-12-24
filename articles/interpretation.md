# Interpreting a map

A self-organising map (SOM) summarises the data by prototypes organised
on a grid. Its displays show how the variables vary across the map (see
[`vignette("yasomi", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md)),
but a map with many units and variables is easier to read with numbers
that say what characterises each region of the map. This vignette
describes the units and the super-clusters of a map by the variables,
tests the association of other variables with the map, measures the
importance of the variables, shows the geometry of the prototypes, and
projects graphs onto the map.

``` r

library(yasomi)
library(ggplot2)
library(patchwork)
```

## Data and map

The examples use the `countries` data: 19 development indicators of the
World Bank for the 121 countries without missing values, the four very
skewed indicators replaced by their logarithms. The map is that of the
other vignettes, with the standardisation of the variables done by the
map itself (`scaling = "unit_variance"`): the map is the same, but it
describes the units in the units of the variables, not in standard
deviations.

``` r

indicators <- names(countries)[8:26]
complete <- countries[complete.cases(countries[indicators]), ]
skewed <- c("gdp_per_capita", "co2_per_capita", "trade", "infant_mortality")
complete[skewed] <- log(complete[skewed])
X <- complete[indicators]
rownames(X) <- complete$country
grid <- som_grid(8, 6, topology = "hexagonal")
model <- som_model(grid,
  steps = 30, max_radius = 3.4, scaling = "unit_variance"
)
som <- fit(model, X)
clusters <- super_cluster(som, k = 4)
```

The four super-clusters of
[`vignette("clustering", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md)
group the units by the level of development of their countries.

``` r

table(super_cluster = clusters$cluster[som$unit], income = complete$income)
#>              income
#> super_cluster Low income Lower middle income Upper middle income High income
#>             1          0                   0                  11          44
#>             2          0                   6                  21           3
#>             3          2                  14                   4           0
#>             4          9                   7                   0           0
```

``` r

autoplot(clusters, type = "data", values = complete$income)
```

![The map of the 48 units with the borders of the four super-clusters,
each cell holding bars of the numbers of its countries in each income
group: low in red, lower middle in green, upper middle in blue, high in
purple. The high income countries fill the units of super-cluster 1, on
the left; the upper middle income ones those of super-cluster 2, the
band in the middle, with a few high income ones; the lower middle income
ones those of super-cluster 3, on the right, with some upper middle
income ones; the low income countries lie in super-cluster 4, at the
bottom right, with lower middle income ones, and in two units of
super-cluster 3 above it, near the right
edge.](interpretation_files/figure-html/income-map-1.png)

## Describing the units and the super-clusters

### Test values

[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
compares the observations of each unit, or of each super-cluster, with
all the observations, variable by variable. The *test value* (Lebart,
Piron and Morineau, 2006) of a group of \\n_g\\ observations among \\n\\
is \\ t_g = \frac{\bar{x}\_g - \bar{x}}{\sqrt{\frac{s^2}{n_g} \frac{n -
n_g}{n - 1}}}, \\ where \\\bar{x}\_g\\ is the mean of a variable in the
group, \\\bar{x}\\ the mean of all the observations and \\s^2\\ their
variance. It is the standardised deviation of the mean of the group from
the mean of a group of \\n_g\\ observations drawn at random without
replacement. Its absolute value is larger than 2 for a group whose mean
differs significantly from the overall mean, at a level of about 5%: the
larger, the more characteristic the variable. As for the F tests of the
super-clusters, the levels are descriptive, the groups being built from
the same data. The description also gives the *dispersion* of the
variable in the group relative to its overall dispersion: a variable
with a small dispersion is shared by the observations of the group, as
in the labels of LabelSOM (Rauber and Merkl, 1999).

``` r

description <- describe_units(som, clusters = clusters)
head(description[description$group == 4, ], 4)
#>    group size             variable level       mean   overall deviation
#> 58     4   16            fertility  <NA>   4.589525  2.287016  1.889194
#> 59     4   16 adolescent_fertility  <NA> 102.771500 35.247653  1.875115
#> 60     4   16     renewable_energy  <NA>  71.987500 30.263636  1.728451
#> 61     4   16          agriculture  <NA>  24.280796  9.306735  1.617772
#>    test_value      p_value dispersion
#> 58   8.078532 6.555084e-16  0.7417146
#> 59   8.018329 1.071934e-15  0.8676686
#> 60   7.391166 1.455463e-13  0.4518014
#> 61   6.917882 4.584448e-12  0.8466296
```

Super-cluster 4, the 16 poorest countries, has the highest fertility
(4.6 children per woman on average, against 2.3 for all the countries)
and the largest shares of renewable energy and of agriculture; its
lowest test values, at the end of its description, are those of the
access to electricity and to drinking water. The variables in the
description of the map are those of the training, in their own units
(the logarithms of the skewed ones).

### Labels on the map

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
writes the most characteristic variables of each super-cluster on the
map, preceded by `+` when the mean of the super-cluster is above the
overall mean and by `-` otherwise; `n` and `threshold` choose the number
of labels and their minimal test value. The labels are written where the
region of the super-cluster is widest, as large as it allows.

``` r

autoplot(description, n = 3)
```

![The hexagonal grid of 48 units with thick borders between four
super-clusters and three labels written in each of them, in red for the
variables above the mean and in blue for those below, larger in the
large super-cluster 1. Super-cluster 1, on the left, has the labels
-infant_mortality, +over_65 and +gdp_per_capita; super-cluster 2, in the
middle, +electricity, -over_65 and -renewable_energy; super-cluster 3,
on the right, +infant_mortality, -internet and -gdp_per_capita;
super-cluster 4, at the bottom right, -drinking_water, -electricity and
+fertility.](interpretation_files/figure-html/describe-clusters-1.png)

The heat map of the test values shows all the variables. The development
gradient of the map is clear: from super-cluster 4 to super-cluster 1,
the variables of health, education and infrastructure go from blue to
red, and those of fertility and agriculture from red to blue. The forest
area does not characterise any super-cluster.

``` r

autoplot(description, type = "heatmap")
```

![A heat map of the test values, with one row per indicator and one
column per super-cluster, from 1 to 4, coloured from blue (below the
mean) to red (above). Super-cluster 4 is dark red for the fertility, the
adolescent fertility, the renewable energy and the agriculture, and dark
blue for the internet, the electricity and the drinking water.
Super-cluster 1 has the opposite colours, red for the life expectancy,
the population over 65 and the GDP per capita. The columns of
super-clusters 2 and 3 are paler. The row of the forest area is almost
white.](interpretation_files/figure-html/describe-heatmap-1.png)

The units are described in the same way, without `clusters`. Their
descriptions rely on few observations, so that only large deviations
reach high test values. The description is a data frame: the names of
the variables can be shortened before writing them in the cells of the
map.

``` r

short <- c(
  life_expectancy = "life", fertility = "fertility",
  infant_mortality = "infant mort.", adolescent_fertility = "ado. fert.",
  over_65 = "over 65", population_growth = "pop. growth",
  urban = "urban", gdp_per_capita = "GDP", agriculture = "agriculture",
  trade = "trade", secondary_enrolment = "secondary",
  internet = "internet", electricity = "electricity",
  drinking_water = "water", health_expenditure = "health exp.",
  female_labour = "fem. labour", co2_per_capita = "CO2",
  renewable_energy = "renewable", forest = "forest"
)
unit_description <- describe_units(som)
unit_description$variable <- short[unit_description$variable]
autoplot(unit_description, n = 1)
```

![The hexagonal grid of 48 units, with the most characteristic indicator
of most units written in its cell, in red when above the mean and in
blue when below. The units of the bottom right corner have low access to
water or electricity, those of the top right corner a low female labour
participation, those of the left part of the map high proportions of
people over 65, health expenditures, trade or forest
areas.](interpretation_files/figure-html/describe-units-1.png)

## Other variables

### Describing the groups by other variables

[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
describes the groups by any variables given as `data`, one row per
training observation: a numerical variable as before, a categorical one
by the proportion of each of its levels, whose test value compares it
with the overall proportion (the level is described as the indicator
variable of its observations).

``` r

others <- data.frame(
  region = complete$region,
  income = complete$income,
  population = log10(complete$population),
  latitude = abs(complete$latitude)
)
other_description <- describe_units(som, others, clusters)
other_description[
  other_description$group == 4 & abs(other_description$test_value) > 2,
  c("variable", "level", "mean", "overall", "test_value")
]
#>    variable                 level     mean     overall test_value
#> 40   region    Sub-Saharan Africa 1.000000  0.22314050   7.978808
#> 41   income            Low income 0.562500  0.09090909   7.014780
#> 42   income   Lower middle income 0.437500  0.22314050   2.201599
#> 49   income   Upper middle income 0.000000  0.29752066  -2.782901
#> 50   region Europe & Central Asia 0.000000  0.36363636  -3.232488
#> 51   income           High income 0.000000  0.38842975  -3.407917
#> 52 latitude                  <NA> 8.677119 29.50752122  -5.150093
```

All the countries of super-cluster 4 are in Sub-Saharan Africa (against
22% of all the countries), 56% have a low income (against 9%), none has
a high income, and they are closer to the equator: the mean absolute
latitude of their capitals is 9°, against 30° overall.

### Association with the map

[`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md)
measures how much each variable is associated with the units (or the
super-clusters): by the correlation ratio \\\eta^2\\ for a numerical
variable, the proportion of its variance explained by the groups, and by
Cramér’s \\V\\ for a categorical one. Both are between 0 and 1. Their
p-values come from a permutation test: the groups of the observations
are permuted at random `n_perm` times (999 by default), and the p-value
is the proportion of the permutations whose association is at least that
of the data, counting the data themselves. The column `chance` is the
mean association under the permutations: many small groups explain much
of the variance of any variable.

``` r

set.seed(1)
som_association(som, others)
#>     variable        type association    chance p_value
#> 1     region categorical   0.7782652 0.6121313   0.001
#> 2     income categorical   0.9121382 0.6112837   0.001
#> 3 population   numerical   0.4740813 0.3745521   0.054
#> 4   latitude   numerical   0.8233938 0.3749943   0.001
som_association(som, others, clusters)
#>     variable        type association     chance p_value
#> 1     region categorical  0.60819934 0.21968846   0.001
#> 2     income categorical  0.64452262 0.15363137   0.001
#> 3 population   numerical  0.06000358 0.02404009   0.060
#> 4   latitude   numerical  0.53621834 0.02373672   0.001
```

The income group, the region and the latitude are strongly associated
with the map, the income group the most, although none of them was used
to train it. The association of the population is not significant at the
5% level: the size of a country says little about its development
indicators. The 48 units explain more of the variables than the four
super-clusters, as they would by chance (the column `chance`): the
p-values, not the values of the measures, compare variables between
groupings.

### Comparing subsets of the observations

The component planes of
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
can be chosen by a formula, `planes`, whose terms are evaluated on the
observations of each unit (see
[`?autoplot.som_fit`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)).
A term can therefore summarise a subset of them:
`mean(price[cut == "Ideal"])` is the mean price of the diamonds of an
ideal cut in the unit. The observations of a unit have similar profiles,
so the planes of several subsets compare them at an equal profile. Each
unit then needs many observations of each subset, more than the
countries give. The example takes 5000 diamonds of
[`ggplot2::diamonds`](https://ggplot2.tidyverse.org/reference/diamonds.html).
On average, those of an ideal cut, the best one, are the cheapest: 14%
cheaper than those of a good cut. They are also the smallest:

``` r

set.seed(1)
gems <- ggplot2::diamonds[sample(nrow(ggplot2::diamonds), 5000), ]
gems <- as.data.frame(gems)
aggregate(cbind(price, carat) ~ cut, gems, function(x) round(mean(x), 2))
#>         cut   price carat
#> 1      Fair 3945.19  1.01
#> 2      Good 3956.38  0.87
#> 3 Very Good 3814.04  0.79
#> 4   Premium 4668.06  0.90
#> 5     Ideal 3384.73  0.69
```

The map is fitted on the logarithm of the weight of the diamonds and on
their colour and clarity, which are ordered factors, coded by their
ranks (`ordered = "integer"`). Their cut and their price are left out.
Every unit holds diamonds of the three cuts compared below. The two
planes are the ratios of the mean price of the ideal diamonds of the
unit to those of the good and of the premium diamonds:

``` r

gem_model <- som_model(som_grid(8, 6, topology = "hexagonal"),
  scaling = "unit_variance", ordered = "integer"
)
gem_map <- fit(gem_model, ~ log(carat) + color + clarity, gems)
autoplot(gem_map,
  type = "components", data = gems, common_scale = TRUE,
  planes = ~ mean(price[cut == "Ideal"]) / mean(price[cut == "Good"]) +
    mean(price[cut == "Ideal"]) / mean(price[cut == "Premium"])
) +
  theme(legend.position = "bottom")
```

![Two maps of 48 units on a common scale, from 0.6 to 1.6. On the left,
the ratio of the mean prices of the ideal and the good diamonds of each
unit is above 1 in most units, up to 1.6, and as low as 0.64 in the unit
at the top left corner. On the right, the ratio of the mean prices of
the ideal and the premium diamonds stays between 0.8 and 1.2, around
1.](interpretation_files/figure-html/diamonds-map-1.png)

Among diamonds of similar weight, colour and clarity, the ideal ones
cost more than the good ones in 38 units of 48 (the median ratio is
1.14), and about as much as the premium ones (the median ratio is 1.00).
They were cheaper on average because they are smaller, not because of
their cut. A ratio is noisy where a unit holds few diamonds of a cut:
the unit at the top left corner, the lowest ratio, holds a single good
diamond.

## Importance of the variables

[`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)
permutes each variable of the training data at random, the others being
kept, assigns the permuted observations to the units, and measures how
the map responds (Scholbeck et al., 2023): by the proportion of the
observations assigned to another unit (`changed`) and by the relative
increase of the quantisation error (`error_increase`), averaged over
`n_perm` permutations (10 by default).

``` r

set.seed(2)
importance <- variable_importance(som)
head(importance[c("variable", "changed", "error_increase")], 5)
#>             variable   changed error_increase
#> 1             forest 0.2239669      0.4044254
#> 2              trade 0.1793388      0.4282340
#> 3      female_labour 0.1685950      0.4403759
#> 4 health_expenditure 0.1479339      0.4958795
#> 5            over_65 0.1454545      0.6645768
tail(importance[c("variable", "changed", "error_increase")], 3)
#>       variable    changed error_increase
#> 17 agriculture 0.05702479      0.6626606
#> 18    internet 0.05041322      0.7636325
#> 19   fertility 0.03884298      0.6932716
```

The two measures do not rank the variables in the same way. The
quantisation error increases most when the variables that vary most
between the units are permuted, as the access to the internet or the GDP
per capita: the map represents them well. But these variables are
strongly correlated with others, which still locate the observations
once one of them is permuted: few observations change their units. The
forest area is not correlated with the other indicators: permuting it
moves 22% of the observations to another unit, as it distinguishes
neighbouring units of the map (see the labels of the units above),
though the quantisation error increases less than for any other
variable.

``` r

autoplot(importance)
```

![A horizontal bar plot of the proportion of the observations assigned
to another unit when each indicator is permuted, with error bars. The
forest area comes first, at 0.22, followed by the trade, the female
labour participation and the health expenditure, at about 0.15; the GDP
per capita, the agriculture, the internet and the fertility come last,
at about 0.05.](interpretation_files/figure-html/importance-plot-1.png)

Drawn against each other, the two measures separate the variables that
the map represents well from those that place the observations on it:

``` r

measures <- as.data.frame(importance)
ggplot(measures, aes(changed, error_increase, label = variable)) +
  geom_point() +
  geom_text(hjust = -0.08, size = 3) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.35))) +
  labs(
    x = "proportion of the observations assigned to another unit",
    y = "relative increase of the quantisation error"
  )
```

![A scatter plot of the 19 indicators, the relative increase of the
quantisation error (vertically, from 0.40 to 0.76) against the
proportion of the observations assigned to another unit (horizontally,
from 0.04 to 0.22), each point labelled by its indicator. The points
fall from the top left to the bottom right: the internet, the GDP per
capita and the infant mortality at the top left, with the largest
increases of the error, about 0.75, and few changed observations, 0.05
to 0.09; the forest area, the trade and the female labour participation
at the bottom right, with the smallest increases, 0.40 to 0.44, and the
most changed observations, 0.17 to
0.22.](interpretation_files/figure-html/importance-measures-1.png)

The two measures are opposed: the variables at the top left, which the
map represents best, place few observations when permuted alone, as
their correlated variables still place them; those at the bottom right
are represented less closely, but each of them places the observations
between neighbouring units.

The component planes show these correlations. With
`order = "correlation"`, the planes that look alike are placed side by
side (Vesanto, 1999), in the order of the leaves of the average-linkage
tree of the distances \\1 - r\\ between the planes, \\r\\ being the
correlation of two variables over the prototypes: planes of opposite
patterns end up far apart.

``` r

autoplot(clusters, type = "components", order = "correlation") +
  theme(strip.text = element_text(size = 8), legend.position = "bottom")
```

![Nineteen hexagonal grids in four rows of five, one per indicator, with
cells coloured from dark purple (minimum) to yellow (maximum) and the
borders of the four super-clusters. The first five planes are high on
the right of the map: the population growth, the fertility, the
agriculture, the infant mortality and the adolescent fertility. The
renewable energy, the forest area, the female labour participation and
the trade come next, with other patterns: the renewable energy and the
forest area are high at the bottom of the map, the trade at its top
left. The last ten planes are high on the left of the map: from the
urban population to the health expenditure, through the access to the
internet, the GDP per capita, the life expectancy and the access to
electricity and drinking
water.](interpretation_files/figure-html/components-order-1.png)

The indicators of poverty come first, those of development last, and the
indicators that vary along other directions of the map in the middle.

The gradient fields of groups of variables (Pölzlbauer, Dittenbach and
Rauber, 2006) compare the structures that groups of variables give the
map. The gradient field of a map has an arrow per unit, pointing towards
the units whose prototypes are the closest to its own (see
[`vignette("clustering", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md)).
With a list of disjoint groups of variables in `variables`, the field of
each group is computed on the variables of the group only, and its
arrows are multiplied by its share of the variables. We compare the
first five planes, the indicators of poverty, with the next four, which
vary along other directions.

``` r

groups <- list(
  poverty = c(
    "population_growth", "fertility", "agriculture", "infant_mortality",
    "adolescent_fertility"
  ),
  other = c("renewable_energy", "forest", "female_labour", "trade")
)
autoplot(clusters, type = "gradient", variables = groups)
```

![The hexagonal grid of 48 units over its u-matrix in shades of grey,
with the borders of the four super-clusters and two arrows per unit,
blue for the five indicators of poverty and orange for the renewable
energy, the forest area, the female labour participation and the trade.
The blue arrows are mostly longer; in many units, the two arrows point
in different
directions.](interpretation_files/figure-html/gradient-groups-1.png)

Parallel arrows show groups that structure the map in the same way;
arrows in different directions, groups that explain different parts of
the structure. The `"difference"` form colours each unit by the length
of the difference between the vectors of the two groups (not weighted by
their shares of the variables).

``` r

autoplot(clusters, type = "gradient", form = "difference", variables = groups)
```

![The hexagonal grid of 48 units coloured from dark purple (difference
0) to yellow (1.06), with the borders of the four super-clusters. The
lightest cells are on the right of the map, near the border between
super-clusters 3 and 4, at the top of the border between super-clusters
2 and 3, and left of the middle; the four corners are dark purple, and
many cells of the edges are
dark.](interpretation_files/figure-html/gradient-difference-1.png)

The two groups differ most near the border between super-clusters 3 and
4, at the top of the border between super-clusters 2 and 3, and left of
the middle of the map. The corners are dark by construction: their two
vectors are 0, as the component of a vector across an edge of the map,
which also makes the differences smaller along the edges.

## Geometry of the prototypes

The prototypes live in the space of the data, whose geometry the grid
only partly preserves. The `"mds"` display places the prototypes by the
classical multidimensional scaling of their distances, which works for
every type of map: for vector data, it is the principal component
analysis of the prototypes. The segments join neighbouring units, the
points are sized by the numbers of observations and filled by `fill`,
here the super-clusters.

``` r

autoplot(som, type = "mds", fill = factor(clusters$cluster))
```

![A scatter plot of the 48 prototypes on the first two dimensions of the
scaling, which carry 63% and 10% of the variance, joined by segments
between neighbouring units, the points sized by the number of countries
and coloured by super-cluster. The prototypes of super-cluster 1 are
packed on the left, those of super-clusters 2, 3 and 4 follow from left
to right and are more and more spread; the grid is stretched on the
right.](interpretation_files/figure-html/mds-1.png)

The prototypes of the rich countries of super-cluster 1 are close to
each other, those of the poorer countries far apart: the map spends many
units on small differences between rich countries. The `"polygon"` form
of the u-matrix shows the same information on the grid: the polygon of
each unit has a vertex in the direction of each neighbour, at the middle
of the segment joining them for the closest prototypes, and pulled
towards the centre of the unit as the distance between the prototypes
grows. Groups of similar units touch, and gaps separate them.

The four forms of the u-matrix show these distances differently. The
classical u-matrix (the default `"mean"` form) colours each unit by the
mean distance between its prototype and those of its neighbours. The
full form adds a cell between each pair of neighbouring units, coloured
by the distance between their prototypes. The smooth form smooths these
distances over the grid, in bands. The polygon form keeps the colours of
the mean form and shows the distance to each neighbour by the shape of
the polygon: a unit close to some neighbours and far from others has an
average colour, but its polygon touches the first ones and is pulled
away from the others. The mean, full and polygon forms share their
scale, the smooth form has its own bands:

``` r

forms <- c("mean", "full", "smooth", "polygon")
u_forms <- lapply(forms, function(form) {
  autoplot(som, type = "u_matrix", form = form) + ggtitle(form)
})
names(u_forms) <- forms
shared <- c("mean", "full", "polygon")
u_forms[shared] <- share_scales(u_forms[shared])
u_forms$smooth <- u_forms$smooth + labs(fill = "smoothed\ndistance")
wrap_plots(u_forms, ncol = 2, guides = "collect") &
  theme(legend.position = "bottom", legend.box = "vertical")
```

![Four maps of the 48 units in two rows, with two legends below them.
Top left, the mean form: hexagons coloured from dark purple (mean
distance 1.5) to yellow green (5); the units of the left half are dark,
those of the right part lighter, and two units are bright, in the second
row from the bottom and at the top right corner. Top right, the full
form: smaller hexagons with a cell between each pair of neighbouring
units, bright green and yellow around these two units, dark on the left.
Bottom left, the smooth form: filled contours from dark purple (1 to
1.5) to yellow (5 to 5.5), with two peaks at the same two places and a
dark valley across the middle and the left. Bottom right, the polygon
form: polygons coloured as the mean form, large, dark and almost
touching on the left, smaller and separated by gaps on the right, the
two far units reduced to small slivers and their neighbours dented on
their side.](interpretation_files/figure-html/polygon-1.png)

Two units are far from all their neighbours. The full form surrounds
them with bright cells, they sit on peaks of the smooth form, and the
polygons of their neighbours are dented on their side. The dark units of
the left half look alike on the classical u-matrix, but their polygons
touch and form compact groups.

## Graphs and maps

### A graph projected onto a map

[`project_graph()`](https://fabrice-rossi.github.io/yasomi/reference/project_graph.md)
projects a graph between the observations onto the map (Olteanu and
Villa-Vialaneix, 2015): each non-empty unit, or each super-cluster,
becomes a vertex, and two vertices are joined by an edge weighted by the
number of edges (or their total weight) between their observations. The
graph can be an adjacency matrix, an edge list or an igraph object.

Here the graph joins each country to the three countries whose capitals
are the closest (great-circle distances). The map was trained on the
development indicators only: it is not geographic, but neighbouring
countries often have similar indicators.

``` r

radians <- pi / 180
latitude <- complete$latitude * radians
longitude <- complete$longitude * radians
cosines <- outer(sin(latitude), sin(latitude)) +
  outer(cos(latitude), cos(latitude)) * cos(outer(longitude, longitude, "-"))
distances <- 6371 * acos(pmin(pmax(cosines, -1), 1))
diag(distances) <- Inf
nearest <- t(apply(distances, 1, order))[, 1:3]
edges <- cbind(rep(seq_len(nrow(complete)), 3), c(nearest))
by_cluster <- project_graph(som, edges, clusters)
by_cluster
#> 
#> ── Graph projected on a self-organising map ──
#> 
#> • 4 vertices, one per non-empty super-cluster.
#> • 6 edges between them, of total weight 142; total weight of the edges within
#>   the super-clusters: 221.
by_cluster$edges[c("from", "to", "weight")]
#>   from to weight
#> 1    1  2     54
#> 2    1  3     13
#> 3    1  4      3
#> 4    2  3     46
#> 5    2  4      1
#> 6    3  4     25
```

61% of the edges join countries of the same super-cluster, against 31%
for random super-clusters of the same sizes, and 88% of the others join
consecutive super-clusters in the order of development (1 and 2, 2 and
3, 3 and 4): geographic neighbours have similar levels of development.
On the display, the width of the edges grows with their weight and the
area of the vertices with the number of observations.

``` r

autoplot(by_cluster)
```

![The hexagonal grid with the borders of the four super-clusters, a
point at the central unit of each super-cluster, sized by its number of
countries, and segments between them. The thickest segments join
super-clusters 1 and 2, and 2 and 3, thinner ones 3 and 4, and 1 and 3;
the segments from super-cluster 4 to super-clusters 1 and 2 are very
thin.](interpretation_files/figure-html/geography-plot-1.png)

### A map of the vertices of a graph

A map can also be trained on the vertices of a graph, by the kernel SOM
(see
[`vignette("dissimilarities", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/dissimilarities.md))
and a kernel between the vertices, as in Boulet et al. (2008). The
diffusion kernel (Kondor and Lafferty, 2002) \\K = \exp(-\beta L)\\ is
large for vertices joined by many short paths, where \\L = I - D^{-1/2}
A D^{-1/2}\\ is the normalised Laplacian of the graph of adjacency
matrix \\A\\ and degrees \\D\\. The example is the karate club of
Zachary (1977): 34 members, joined when they met outside the club, which
split in two around the instructor (vertex 1) and the administrator
(vertex 34).

``` r

karate <- igraph::make_graph("Zachary")
adjacency <- as.matrix(igraph::as_adjacency_matrix(karate))
degrees <- rowSums(adjacency)
laplacian <- diag(34) - adjacency / sqrt(outer(degrees, degrees))
spectrum <- eigen(laplacian, symmetric = TRUE)
diffusion <- spectrum$vectors %*% diag(exp(-5 * spectrum$values)) %*%
  t(spectrum$vectors)
karate_map <- fit(
  som_model(som_grid(4, 4, topology = "hexagonal")),
  as_kernel_matrix(diffusion)
)
karate_clusters <- super_cluster(karate_map, k = 2)
split <- karate_clusters$cluster[karate_map$unit]
split[c(1, 34)]
#> [1] 2 1
table(split)
#> split
#>  1  2 
#> 18 16
```

The two super-clusters separate the instructor and the administrator.
The projection of the graph shows that the members of each super-cluster
are densely connected, and the two super-clusters joined by few edges.

``` r

project_graph(karate_map, karate, karate_clusters)
#> 
#> ── Graph projected on a self-organising map ──
#> 
#> • 2 vertices, one per non-empty super-cluster.
#> • 1 edge between them, of total weight 10; total weight of the edges within the
#>   super-clusters: 68.
```

``` r

autoplot(project_graph(karate_map, karate))
```

![The hexagonal grid of 16 units with a point per non-empty unit, sized
by its number of members, and segments between the units whose members
are joined in the graph, their width growing with the number of edges.
The points form a web over the whole grid, with the thickest segments
between a few units of the left part of the
map.](interpretation_files/figure-html/karate-plot-1.png)

## References

- Boulet, R., Jouve, B., Rossi, F. and Villa, N. (2008) Batch kernel SOM
  and related Laplacian methods for social network analysis,
  *Neurocomputing*, 71(7–9), 1257–1273.
- Kondor, R. I. and Lafferty, J. (2002) Diffusion kernels on graphs and
  other discrete input spaces, in: *Proceedings of the 19th
  International Conference on Machine Learning (ICML 2002)*,
  pp. 315–322.
- Lebart, L., Piron, M. and Morineau, A. (2006) *Statistique
  exploratoire multidimensionnelle*, 4th edition, Dunod, Paris.
- Olteanu, M. and Villa-Vialaneix, N. (2015) Using SOMbrero for
  clustering and visualizing graphs, *Journal de la Société Française de
  Statistique*, 156(3), 95–119.
- Pölzlbauer, G., Dittenbach, M. and Rauber, A. (2006) Advanced
  visualization of self-organizing maps with vector fields, *Neural
  Networks*, 19(6–7), 911–922.
- Rauber, A. and Merkl, D. (1999) Automatic labeling of self-organizing
  maps: making a treasure-map reveal its secrets, in: *Methodologies for
  Knowledge Discovery and Data Mining (PAKDD 1999)*, Lecture Notes in
  Computer Science 1574, Springer, pp. 228–237.
- Scholbeck, C. A., Funk, H. and Casalicchio, G. (2023)
  Algorithm-agnostic feature attributions for clustering, in:
  *Explainable Artificial Intelligence (xAI 2023)*, Communications in
  Computer and Information Science 1901, Springer, pp. 217–240.
- Vesanto, J. (1999) SOM-based data visualization methods, *Intelligent
  Data Analysis*, 3(2), 111–126.
- Zachary, W. W. (1977) An information flow model for conflict and
  fission in small groups, *Journal of Anthropological Research*, 33(4),
  452–473.
