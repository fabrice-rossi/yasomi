# Getting started with yasomi

yasomi implements Kohonen’s self-organising map (SOM), trained by the
batch or the online algorithm, for vector data, possibly incomplete, for
data described by dissimilarities or by a kernel, for contingency tables
and for surveys. It includes the classical displays of the fitted maps,
measures of their quality and tools to choose their parameters, to
cluster their units and to interpret them. This vignette shows the main
features of the package on vector data; the other vignettes, listed [at
its end](#going-further), go further.

``` r

library(yasomi)
library(ggplot2)
```

## Data

The examples use the `countries` data: 19 development indicators of the
World Bank (demography, health, economy, education, environment; see
[`?countries`](https://fabrice-rossi.github.io/yasomi/reference/countries.md))
for 172 countries. To keep things simple, we keep the 121 countries
without missing values (the SOM of yasomi can also be fitted to data
with missing values, see
[`vignette("vectors", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/vectors.md)).
The SOM is based on the Euclidean distance and assumes therefore that
the variables have comparable scales: unless some prior knowledge
suggests to emphasise some of them, the data should be scaled. Four
positive indicators are very skewed, with a few very large values: we
take their logarithms before standardising all the indicators. The
income group and the region of the countries are kept aside to interpret
the maps.

``` r

indicators <- names(countries)[8:26]
complete <- countries[complete.cases(countries[indicators]), ]
skewed <- c("gdp_per_capita", "co2_per_capita", "trade", "infant_mortality")
complete[skewed] <- log(complete[skewed])
X <- scale(complete[indicators])
rownames(X) <- complete$country
income <- complete$income
dim(X)
#> [1] 121  19
```

## The prior structure

A self-organising map clusters the data into units arranged on a grid,
its prior structure, so that units that are close on the grid have
similar prototypes.
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
creates the grid: here, a hexagonal grid of 8 by 6 units, about 2.5
countries per unit.

``` r

grid <- som_grid(8, 6, topology = "hexagonal")
grid
#> Prior structure for a self-organising map: hexagonal grid of 8 x 6 units,
#> diameter 8.66.
autoplot(grid)
```

![A grid of 6 rows of 8 empty hexagonal cells, every other row shifted
by half a cell.](yasomi_files/figure-html/grid-1.png)

The grid alone is not very useful, but it supports the displays of the
fitted map: each cell is associated with a unit and its prototype, and
neighbouring cells correspond to similar prototypes. Filling the cells
with colours or glyphs computed from the prototypes or from the data
gives insights on the structure of the data set, as shown below.

## Fitting a map

[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
specifies a map on the grid: its neighbourhood kernel, the radii of the
neighbourhood during the training, the initialisation of its prototypes
and the training algorithm.
[`fit()`](https://generics.r-lib.org/reference/fit.html) fits it to the
data. The parameters with the strongest effect on the map are the radii:
the initial radius sets how far the influence of a unit extends at the
beginning of the training, before it shrinks.
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
fits a map for each value of some arguments of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
and keeps the best one according to a quality criterion: here, 20
initial radii are compared with Kaski and Lagus’ topographic error,
which accounts for both the quantisation of the data and the
preservation of their topology.

``` r

tuning <- som_tune(som_model(grid, steps = 30), X,
  max_radius = seq(2, grid$diam, length.out = 20),
  criterion = kaski_lagus_error
)
tuning
#> 
#> ── Tuning of a self-organising map ──
#> 
#> • 20 fits, tuning `max_radius`.
#> • Best fit: 5, with Kaski and Lagus' error 3.72784 and quantisation error
#> 2.51029.
#> • Best setting: `max_radius = 3.402159`.
#> Best map:
#>   • Grid: hexagonal grid of 8 x 6 units, diameter 8.66.
#>   • Training: batch algorithm, continuous annealing with 30 radii from 2.402
#>   down to 0.
#>   • Neighbourhood: gaussian kernel, normalised, single assignment rule.
autoplot(tuning)
```

![Two line plots of an error against the initial radius, from 2 to 8.7.
On the left, the quantisation error varies irregularly between 2.37 and
2.82; on the right, Kaski and Lagus' error varies irregularly between
3.73 and 4.25. The best map, circled in orange on both plots, has an
initial radius of about 3.4: it has the lowest Kaski and Lagus' error,
and a quantisation error in the middle of the
range.](yasomi_files/figure-html/tuning-1.png)

Both errors vary irregularly with the radius, and the best map according
to Kaski and Lagus’ error does not have the lowest quantisation error: a
map that represents the topology of the data faithfully generally
quantises them less precisely than a map with less topology
preservation.

The fitted map records the radius and the quantisation error of each
step of its training, which the `"training"` display shows.

``` r

som <- tuning$best
som
#> 
#> ── Self-organising map ──
#> 
#> • Grid: hexagonal grid of 8 x 6 units, diameter 8.66.
#> • Training: batch algorithm, continuous annealing with 30 radii from 2.402 down
#> to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
autoplot(som, type = "training")
```

![Two line plots against the assignment of the training, from 1 to 31.
On top, the radius decreases from 2.4 to 0. Below, the quantisation
error decreases from 6.5 to 2.5, quickly over the first three
assignments, then steadily. Filled points mark the assignments that
changed the partition of the data, empty points those that did not, such
as the last ones.](yasomi_files/figure-html/trace-1.png)

The first step is the assignment of the data to the initial prototypes,
which are spread over the principal plane of the data. As the radius
shrinks, the prototypes are less and less tied to their neighbours and
fit the data more and more closely: the quantisation error decreases.
[`vignette("quality", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/quality.md)
presents other measures of the quality of a map, and how to follow them
during the training.

## Displaying the map

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
displays the fitted map on its grid; its `type` argument chooses the
display. The simplest one shows the prototypes. As they are generally
high dimensional vectors, they are represented by glyphs: here star
glyphs, parallel coordinates and bar plots being the other choices.

``` r

autoplot(som, type = "prototypes", glyph = "stars")
```

![The hexagonal grid with a star glyph of the 19 indicators in each
cell. The glyphs of neighbouring cells are similar, and their shape
changes gradually across the grid: in the right columns, they are made
of long, thin spikes; towards the left, they become fuller polygons,
with a few long rays in the top left
corner.](yasomi_files/figure-html/prototypes-1.png)

The display shows the well-known ordering property of the SOM: the
prototypes of neighbouring units are similar, and they change gradually
from one side of the map to the other.

With 19 variables, the glyphs are hard to read. The component planes
give a colour-coded display of each variable over the prototypes of the
map, here for six of them.

``` r

autoplot(som,
  type = "components",
  variables = c(
    "life_expectancy", "fertility", "gdp_per_capita",
    "internet", "agriculture", "forest"
  )
) +
  theme(legend.position = "bottom")
```

![Six hexagonal grids, one per indicator, with cells coloured from dark
purple (minimum) to yellow (maximum). Life expectancy, GDP per capita
and the use of the internet increase from the right columns to the left
ones; fertility and the share of agriculture decrease in the same
direction. The forest cover follows another pattern: high in the bottom
rows, low in the top ones.](yasomi_files/figure-html/components-1.png)

The horizontal axis of the map is an axis of development: life
expectancy, wealth and the use of the internet increase from right to
left, while fertility and the share of agriculture in the economy
decrease. The vertical axis carries other indicators, such as the forest
cover, high in the bottom rows and low in the top ones.

While the SOM clusters the data, some units may have no observation.
Displaying the number of observations of each unit gives an idea of the
distribution of the data, by emphasising dense and empty areas. The
default display of a fitted map, the hit map, shows it by the area of
the cells.

``` r

autoplot(som)
```

![The hexagonal grid with a dark hexagon in 46 of the 48 cells, whose
area is proportional to the number of countries of the unit, from 1 to
7. The largest hexagons are in the bottom left and bottom right corners;
the two empty cells are the fourth cell of the second row and the
seventh cell of the fifth row.](yasomi_files/figure-html/hits-1.png)

The countries are spread rather evenly over the map: the bottom corners
gather the largest groups of similar countries, 7 at the bottom left and
6 at the bottom right, and only two units are empty.

The same display shows the distribution over the units of a variable
that was not used to fit the map, such as the income group of the
countries.

``` r

autoplot(som, type = "data", values = income)
```

![The hexagonal grid with, in each non-empty cell, bars of the numbers
of countries of the unit in each income group: low income (red), lower
middle income (green), upper middle income (blue) and high income
(purple). The low income countries are in the two right columns, the
lower middle income countries in the right half of the map, the upper
middle income countries in its middle and the high income countries in
its left columns.](yasomi_files/figure-html/income-1.png)

Without knowing the income groups of the World Bank, the map orders them
from right to left, consistently with the component planes; neighbouring
groups share some units at their boundaries.

The `"labels"` display writes labels of the observations (by default
their names) in the cells of their units, here the ISO codes of the
countries. Each display is built on a data frame, which
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
gives, with the same arguments, for custom displays.

``` r

autoplot(som, type = "labels", values = complete$iso3)
```

![The hexagonal grid with, in each cell, the ISO codes of the countries
of the unit. The bottom right cell holds Burkina Faso, Chad, the
Democratic Republic of the Congo, Madagascar, Malawi and Niger; the
bottom left cell Austria, Estonia, Finland, Japan, South Korea, Slovenia
and Sweden. The top row goes from Afghanistan, Nepal, Tajikistan, Egypt,
India and Sri Lanka on the right to Kazakhstan, Oman, Saudi Arabia,
Bahrain, Qatar, the United Arab Emirates, Luxembourg and Singapore on
the left.](yasomi_files/figure-html/names-1.png)

From right to left, the bottom row of the map goes from the poorest
countries of Africa to the richest countries of Europe and Asia, through
Latin America; the top row from Afghanistan, Nepal and India to North
Africa, the Gulf states and two wealthy city states, Luxembourg and
Singapore. At similar levels of development, the vertical axis of the
map separates countries of different structures: forested countries of
the tropics and of the north at the bottom, dry countries of the Middle
East and of Central Asia at the top.

## Clustering the prototypes

Another common practice is to cluster the prototypes of a fitted map,
for instance with a hierarchical clustering, into super-clusters of
units.
[`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)
clusters the prototypes with Ward’s criterion by default and cuts the
tree into `k` super-clusters.

``` r

clusters <- super_cluster(som, k = 4)
autoplot(clusters, type = "dendrogram")
```

![The dendrogram of Ward's clustering of the 48 prototypes, with two
main branches merged at a height of about 26. A dashed line at a height
of about 9.5 cuts the tree into four super-clusters, coloured
differently: the left branch splits into super-clusters 1 and 2, the
right one into super-clusters 3 and
4.](yasomi_files/figure-html/dendrogram-1.png)

The dendrogram has two clear clusters of prototypes, with some support
for four clusters. The hit map is coloured by these super-clusters, with
thick lines between them.

``` r

autoplot(clusters)
```

![The hit map, with the cells coloured by four super-clusters and thick
lines between them. Super-cluster 1 covers the left part of the map,
super-cluster 2 a band in its middle, from its top to its bottom,
super-cluster 3 the rest of the right part of the map, and super-cluster
4 the bottom right corner (five
cells).](yasomi_files/figure-html/hits-clusters-1.png)

``` r

table(super_cluster = clusters$cluster[som$unit], income = income)
#>              income
#> super_cluster Low income Lower middle income Upper middle income High income
#>             1          0                   0                  11          44
#>             2          0                   6                  21           3
#>             3          2                  14                   4           0
#>             4          9                   7                   0           0
```

The `"data"` display draws in each unit the numbers of its countries of
each income group, here with the borders of the super-clusters:

``` r

autoplot(clusters, type = "data", values = income)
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
edge.](yasomi_files/figure-html/income-map-1.png)

The super-clusters are contiguous regions of the map, and follow the
income groups closely: the first one gathers mostly high income
countries, the second one mostly upper middle income countries, the
third one mostly lower middle income countries and the fourth one low
and lower middle income countries. The two main branches of the
dendrogram are the first two and the last two.
[`vignette("clustering", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md)
describes the super-clusters further, chooses their number and assesses
their stability.

The countries can also be coloured by their super-clusters on a world
map, drawn by
[`ggplot2::map_data()`](https://ggplot2.tidyverse.org/reference/map_data.html)
(with the maps package) and located by the ISO codes of `countries`
(`iso3`), matched with those of the map by
[`maps::iso3166`](https://rdrr.io/pkg/maps/man/iso3166.html). The
super-clusters have the colours of the hit map; the countries in grey
have missing values, or are not in the data.

``` r

world <- map_data("world")
world$iso3 <- maps::iso3166$a3[
  match(world$region, sub("\\(\\?!.*", "", maps::iso3166$mapname))
]
country_cluster <- clusters$cluster[som$unit]
world$super_cluster <- factor(
  country_cluster[match(world$iso3, complete$iso3)],
  levels = seq_len(clusters$k)
)
ggplot(world, aes(long, lat, group = group, fill = super_cluster)) +
  geom_polygon(colour = "white", linewidth = 0.1) +
  scale_fill_discrete(
    na.value = "grey85",
    labels = function(breaks) ifelse(is.na(breaks), "not mapped", breaks)
  ) +
  coord_quickmap(ylim = c(-56, 84)) +
  labs(fill = "super-cluster") +
  theme_void()
```

![A map of the world without Antarctica, with the countries coloured by
their super-clusters. Super-cluster 1 covers North America, Europe
except Russia, Kazakhstan, Saudi Arabia and the Gulf states, Japan,
Korea, Thailand, Australia, New Zealand and Chile; super-cluster 2
Russia, Mongolia, Türkiye, Iran, Mexico, most of South America, Algeria,
Morocco, South Africa and most of South-East Asia; super-cluster 3 South
Asia, Egypt, Botswana, Namibia, Gabon and countries of West Africa;
super-cluster 4 most of the rest of sub-Saharan Africa. China,
Argentina, Venezuela, Ethiopia, Nigeria, Sudan, Libya, Greenland and
other countries are grey.](yasomi_files/figure-html/world-map-1.png)

The super-clusters draw a geography of development: super-cluster 1
gathers North America, Europe (except Russia), Japan, Korea, Australia,
New Zealand, the Gulf states and Chile, super-cluster 2 most of Latin
America, Russia, Türkiye, Iran, most of central and South-East Asia,
North Africa (except Egypt) and South Africa, super-cluster 3 South
Asia, Egypt, Guatemala, Honduras and countries of western and southern
Africa, and super-cluster 4 the other countries of sub-Saharan Africa.

## Comparison with a principal component analysis

A principal component analysis (PCA) of the same data gives a related
view: the observations are projected on the plane of the first two
principal components, the income groups being used to colour them.

``` r

pca <- prcomp(X)
ggplot(
  data.frame(pca$x[, 1:2], income = income),
  aes(PC1, PC2, colour = income)
) +
  geom_point() +
  coord_equal()
```

![A scatter plot of the countries on their first two principal
components, coloured by income group. The income groups follow one
another along the first component, from the low income countries on the
left to the high income countries on the right, with some overlap; the
second component spreads each group
vertically.](yasomi_files/figure-html/pca-1.png)

The first principal component explains 59% of the variance. It is the
axis of development found on the map, and orders the income groups in
the same way. The second one explains only 9% of the variance: the
principal plane is a rough summary of the 19 indicators, while the map
is not restricted to a plane, as it bends to follow the data.
Conversely, the map can be drawn in the data space: the projection
display shows the observations (grey) and the prototypes (black) on the
principal plane, the segments joining the prototypes of neighbouring
units.

``` r

autoplot(som, type = "projection")
```

![A scatter plot on the first two principal components of the data,
which explain 58.8% and 9.4% of the variance, with the countries as grey
dots and the prototypes as black dots, joined by segments between
neighbouring units. The map stretches along the first component, denser
on the left where the countries are many, and many of its segments
cross.](yasomi_files/figure-html/projection-1.png)

The map stretches along the first component, and its segments cross: its
second dimension does not follow the second principal component, but
other directions of the data space, which the principal plane does not
show. The signs of the principal components are arbitrary: the display
orients each of them so that the observation farthest from the centre
along it is on its positive side, which reverses here the first
component of the previous plot.

## Distances between the prototypes

The positions of the cells on the grid do not reflect the distances
between the prototypes in the data space, which carry information on the
relations between the clusters. The u-matrix shows, for each unit, the
mean distance between its prototype and those of its neighbours on the
grid.

``` r

autoplot(som, type = "u_matrix")
```

![The hexagonal grid with cells coloured from dark purple, for a mean
distance of 1.5 between neighbouring prototypes, to yellow, for 5. Two
isolated cells are yellow: the fourth cell of the fifth row and the last
cell of the top row. The right part of the map is lighter than its left
part, which is dark, especially at the bottom
left.](yasomi_files/figure-html/u-matrix-1.png)

The u-matrix shows no clear border between clusters: the countries
change progressively from one end of the map to the other. The largest
distances isolate two units of a single country each, Ukraine and
Afghanistan, whose indicators differ from those of all the other
countries; the prototypes are closer to each other in the left part of
the map, where the high income countries are many and similar.

The mean distance of a unit does not say which of its neighbours are
far. The full form of the u-matrix adds a cell between each pair of
neighbouring units, coloured by the distance between their prototypes,
and shrinks the cells of the units to the same size.

``` r

autoplot(som, type = "u_matrix", form = "full")
```

![The grid redrawn with hexagons of half size, 11 rows of 15: the cells
of the units alternate with cells between neighbouring units. The former
are coloured by their mean distance as in the previous figure, the
latter by the distance between their prototypes, from dark purple (1) to
yellow (5.8). Bright green and yellow cells surround the fourth unit of
the fifth row of units, near the bottom of the map, on all its sides,
and the last unit of the top row, in the top right corner. The other
cells are dark purple and blue on the left of the map, blue and teal on
its right.](yasomi_files/figure-html/u-matrix-full-1.png)

The two isolated units are far from each of their neighbours: the cells
around them are bright on every side. Elsewhere, no line of bright cells
crosses the map to separate clusters of units. The smooth form of the
u-matrix smooths the distances between neighbouring prototypes over the
whole grid: its peaks stand where the full form has bright cells.

``` r

autoplot(som, type = "u_matrix", form = "smooth")
```

![Filled contours of the distances between neighbouring prototypes over
the grid, from dark purple (1 to 1.5) to yellow (5 to 5.5). Two peaks of
yellow and green contours stand out, above the bottom edge left of the
middle, and in the top right corner; a dark valley covers most of the
left half of the map, around the first
peak.](yasomi_files/figure-html/u-matrix-smooth-1.png)

A map with many more units than countries draws a more detailed
landscape, as its empty units interpolate between the countries:
[`vignette("clustering", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md)
fits one of 1000 units.

## Colour coding

[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md)
gives an organised colour coding of the data, by fitting a
one-dimensional map to them: close observations receive close colours.
The colours link different views of the data, for instance a map of the
world, on which each country is drawn at the position of its capital.

``` r

code <- colour_code(X, 50)
ggplot(complete, aes(longitude, latitude, colour = code)) +
  geom_point(size = 2) +
  scale_colour_viridis_c() +
  coord_equal()
```

![A scatter plot of the capitals of the countries by longitude and
latitude, forming a rough map of the world, each point coloured by the
code of its country, from dark purple (1) to yellow (50). Sub-Saharan
Africa is yellow, South Asia and most of Latin America green, the Middle
East and East Asia green to blue, Europe blue and dark purple, and North
America, Chile, Uruguay, Japan, South Korea, Australia and New Zealand
dark purple.](yasomi_files/figure-html/colour-code-1.png)

The colour code is a one-dimensional summary of the 19 indicators, close
to the axis of development of the map: on the map of the world, it draws
the gradient from Sub-Saharan Africa to Europe, North America and
Oceania.

## Using the fitted map

The fitted map assigns new observations to their best matching units
with [`predict()`](https://rdrr.io/r/stats/predict.html), which also
gives the distance to the closest prototype (and the second best
matching unit with `second_unit = TRUE`).
[`split_by_unit()`](https://fabrice-rossi.github.io/yasomi/reference/split_by_unit.md)
splits a variable by unit, here the names of the countries of the four
corners of the map. The tidiers of the broom family describe the units
([`tidy()`](https://generics.r-lib.org/reference/tidy.html)), the map as
a whole ([`glance()`](https://generics.r-lib.org/reference/glance.html))
and the observations
([`augment()`](https://generics.r-lib.org/reference/augment.html)).

``` r

predict(som, X[c("France", "Brazil", "India"), ])
#>   .unit .distance
#> 1    25 0.7748354
#> 2    44 1.1230013
#> 3     6 1.1419276
split_by_unit(som, complete$country)[c(1, 8, 41, 48)]
#> [[1]]
#> [1] "Luxembourg" "Singapore" 
#> 
#> [[2]]
#> [1] "Afghanistan"
#> 
#> [[3]]
#> [1] "Austria"     "Estonia"     "Finland"     "Japan"       "Korea, Rep."
#> [6] "Slovenia"    "Sweden"     
#> 
#> [[4]]
#> [1] "Burkina Faso"     "Chad"             "Congo, Dem. Rep." "Madagascar"      
#> [5] "Malawi"           "Niger"
glance(som)
#>   units observations empty_units quantisation_error topographic_error
#> 1    48          121           2           2.510294         0.1239669
#>   kaski_lagus_error   energy
#> 1          3.727842 2.817497
head(tidy(som)[, 1:7])
#>   unit grid_x   grid_y size life_expectancy   fertility infant_mortality
#> 1    1      1 5.330127    2      1.25004247 -0.95470659      -1.48774420
#> 2    2      2 5.330127    3      1.09944690 -0.56680426      -0.59659897
#> 3    3      3 5.330127    3      0.45674409  0.24469549      -0.34497730
#> 4    4      4 5.330127    2      0.01657433 -0.14509980       0.08390872
#> 5    5      5 5.330127    4      0.30096911 -0.04157092       0.40487051
#> 6    6      6 5.330127    3     -0.13645419 -0.03799434       0.36757649
head(augment(som)[c("life_expectancy", "gdp_per_capita", ".unit", ".distance")])
#>             life_expectancy gdp_per_capita .unit .distance
#> Afghanistan      -1.2617244    -2.00178531     8 0.2284296
#> Albania           0.7249810     0.10443614    28 1.3183613
#> Algeria           0.2357363    -0.16781826     5 1.5364517
#> Angola           -1.4693716    -0.67928472    47 1.6205732
#> Armenia           0.4121710     0.05475373    20 1.4162568
#> Australia         1.2300730     1.08309889    33 1.4604157
```

## Going further

The other vignettes of yasomi, also opened from R with
[`vignette()`](https://rdrr.io/r/utils/vignette.html) (e.g.
[`vignette("grids", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/grids.md)),
present:

- [Prior structures and
  neighbourhoods](https://fabrice-rossi.github.io/yasomi/articles/grids.md)
  (`"grids"`): the prior structures, the neighbourhood kernels and the
  annealing of the radii;
- [Sheets, cylinders, tori, spheres, lines and
  rings](https://fabrice-rossi.github.io/yasomi/articles/structures.md)
  (`"structures"`): the shapes of the prior structures, and the data
  each of them suits;
- [Quality of a
  map](https://fabrice-rossi.github.io/yasomi/articles/quality.md)
  (`"quality"`): the measures of the quality and of the topology
  preservation of a map, and how to follow its training;
- [Clustering with a map, and its
  reliability](https://fabrice-rossi.github.io/yasomi/articles/clustering.md)
  (`"clustering"`): the super-clusters of the units of a map, and the
  reliability of a map and of its super-clusters by bootstrap;
- [Large
  maps](https://fabrice-rossi.github.io/yasomi/articles/large-maps.md)
  (`"large-maps"`): maps of as many units as observations or more, whose
  valleys show clusters of any shape, how to choose their structure and
  their final radius, and how to read them;
- [Interpreting a
  map](https://fabrice-rossi.github.io/yasomi/articles/interpretation.md)
  (`"interpretation"`): the descriptions of the units and of the
  super-clusters by the variables, the importance of the variables and
  the projection of graphs onto a map;
- [Incomplete data, outliers and the weights of the
  variables](https://fabrice-rossi.github.io/yasomi/articles/vectors.md)
  (`"vectors"`): maps of data with missing values or outliers, and
  adaptive weights of the variables;
- [Mixed data: numerical variables and
  factors](https://fabrice-rossi.github.io/yasomi/articles/mixed-data.md)
  (`"mixed-data"`): formulas, the coding of the factors and their
  weight, and the tools of the package on mixed data;
- [Maps of dissimilarity and kernel
  data](https://fabrice-rossi.github.io/yasomi/articles/dissimilarities.md)
  (`"dissimilarities"`): maps of data described by dissimilarities,
  several of them, or by a kernel, and their approximation for large
  data;
- [Maps of contingency and disjunctive
  tables](https://fabrice-rossi.github.io/yasomi/articles/contingency.md)
  (`"contingency"`): maps of the rows and the columns of a contingency
  table, and of the individuals and the levels of a survey;
- [Online training and large
  data](https://fabrice-rossi.github.io/yasomi/articles/online.md)
  (`"online"`): the online training algorithm, and maps of larger data;
- [The generative topographic
  mapping](https://fabrice-rossi.github.io/yasomi/articles/gtm.md)
  (`"gtm"`): the probabilistic counterpart of the SOM, its outputs and
  its displays;
- [How the generative topographic mapping
  works](https://fabrice-rossi.github.io/yasomi/articles/gtm-explained.md)
  (`"gtm-explained"`): its model, its basis functions and its latent
  points, on data in the plane.

The [package website](https://fabrice-rossi.github.io/yasomi/) also has
articles on a map of two-dimensional data and on the use of yasomi with
tidyclust, and the reference index of the functions, grouped by task.
