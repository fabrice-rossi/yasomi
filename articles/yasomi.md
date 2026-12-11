# Getting started with yasomi

yasomi implements Kohonen’s self-organising map (SOM) in its batch
version, for standard vector data and for data described by a
dissimilarity matrix or a kernel matrix. It includes the classical
displays of the fitted maps and tools to choose their parameters. This
vignette shows the main features of the package on vector data;
[`vignette("grids", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/grids.md)
defines the prior structures and the neighbourhoods of the maps, and
[`vignette("dissimilarities", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/dissimilarities.md)
the maps of dissimilarity and kernel data.

``` r

library(yasomi)
library(ggplot2)
```

## Data

The examples use the four numerical variables of the `iris` data set:
the species of the irises is kept aside to assess the maps. The SOM is
based on the Euclidean distance and assumes therefore that the variables
have comparable scales: unless some prior knowledge suggests to
emphasise some of the variables, the data should be scaled.

``` r

X <- scale(iris[1:4])
species <- iris$Species
```

## The prior structure

A self-organising map clusters the data into units arranged on a grid,
its prior structure, so that units that are close on the grid have
similar prototypes.
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
creates the grid: here, a hexagonal grid of 10 by 10 units.

``` r

grid <- som_grid(10, 10, topology = "hexagonal")
grid
#> Prior structure for a self-organising map: hexagonal grid of 10 x 10 units,
#> diameter 12.29.
autoplot(grid)
```

![A grid of 10 rows of 10 empty hexagonal cells, every other row shifted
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
#> • Best fit: 7, with kaski_lagus_error 0.636675 and quantisation error
#> 0.0482325.
#> • Best setting: `max_radius = 5.248907`.
#> Best map:
#>   • Grid: hexagonal grid of 10 x 10 units, diameter 12.29.
#>   • Training: batch algorithm, continuous annealing with 30 radii from 4.249
#>   down to 0.
#>   • Neighbourhood: gaussian kernel, not normalised, single assignment rule.
autoplot(tuning)
```

![Two line plots of an error against the initial radius, from 2 to 12.3.
On the left, the quantisation error varies irregularly between 0.030 and
0.048; on the right, Kaski and Lagus' error varies between 0.64 and
0.75. The best map, circled in orange on both plots, has an initial
radius of about 5.2: it has the lowest Kaski and Lagus' error and the
highest quantisation error.](yasomi_files/figure-html/tuning-1.png)

The best map according to Kaski and Lagus’ error has the highest
quantisation error of all the maps: a map that represents the topology
of the data faithfully generally quantises them less precisely than a
map with less topology preservation. The fitted map records the
quantisation error reached with each radius during its training.

``` r

som <- tuning$best
som
#> 
#> ── Self-organising map ──
#> 
#> • Grid: hexagonal grid of 10 x 10 units, diameter 12.29.
#> • Training: batch algorithm, continuous annealing with 30 radii from 4.249 down
#> to 0.
#> • Neighbourhood: gaussian kernel, not normalised, single assignment rule.
ggplot(som$trace, aes(step, error)) +
  geom_line() +
  geom_point() +
  labs(x = "Step", y = "Quantisation error")
```

![A line plot of the quantisation error against the step of the
training, from 1 to 30. The error rises from 0.23 to 0.33 between the
first two steps, then decreases steadily to
0.05.](yasomi_files/figure-html/trace-1.png)

The first step is the assignment of the data to the initial prototypes,
which are spread over the principal plane of the data. The large initial
radius then pulls all the prototypes towards the centre of the data,
which increases the error, before the shrinking radius lets the
prototypes spread again.

## Displaying the map

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
displays the fitted map on its grid; its `type` argument chooses the
display. The simplest one shows the prototypes. As they are generally
high dimensional vectors, they are represented by glyphs: here star
glyphs, parallel coordinates and bar plots being the other choices.

``` r

autoplot(som, type = "prototypes", glyph = "stars")
```

![The hexagonal grid with a star glyph in each cell. The glyphs grow
from left to right and from top to bottom. In the three left columns,
they are thin and elongated; in the other columns, they are larger and
more symmetric.](yasomi_files/figure-html/prototypes-1.png)

The display shows the well-known ordering property of the SOM: the
glyphs grow from left to right and from top to bottom. It also shows two
groups of glyphs: thin elongated ones in the three left columns, larger
and more symmetric ones on the right.

Star glyphs are not always easy to read, especially in high dimension.
The component planes give a colour-coded display of each variable over
the prototypes of the map.

``` r

autoplot(som, type = "components")
```

![Four hexagonal grids, one per variable, with cells coloured from dark
purple (minimum) to yellow (maximum). Petal length and petal width have
almost the same pattern: low values in the three left columns, high
values in the bottom right corner. Sepal length increases from the top
left corner to the bottom right one. Sepal width is high in the left
columns and in the bottom left corner, and low at the top of the middle
columns.](yasomi_files/figure-html/components-1.png)

The petal variables (lower row) are strongly correlated and separate the
three left columns from the rest of the map, consistently with the star
glyphs. The sepal width is somewhat negatively correlated with the petal
variables.

While the SOM clusters the data, some units may have no observation.
Displaying the number of observations of each unit gives an idea of the
distribution of the data, by emphasising dense and empty areas. The
default display of a fitted map, the hit map, shows it by the area of
the cells.

``` r

autoplot(som)
```

![The hexagonal grid with a dark hexagon in 76 of the 100 cells, whose
area is proportional to the number of observations of the unit. The
fourth column is almost empty; the other empty cells are scattered over
the right part of the grid.](yasomi_files/figure-html/hits-1.png)

The fourth column, almost empty, separates the three left columns from
the rest of the map. The right part has no such clear structure: its
empty units are scattered. Another view of the clustering shows the
observations assigned to each unit, here with parallel coordinates,
which are easier to read than superposed star glyphs.

``` r

autoplot(som, type = "data")
```

![The hexagonal grid with, in each non-empty cell, the parallel
coordinates of the observations of the unit, drawn as superposed broken
lines over the four variables. The lines of a cell are very close to
each other. In the three left columns, they rise from the first to the
second variable then fall; elsewhere, most of them rise from left to
right.](yasomi_files/figure-html/data-1.png)

The observations of each unit are very similar: the simplification done
by the map does not impair the understanding of the data. The same
display shows the distribution over the units of a variable that was not
used to fit the map, such as the species of the irises.

``` r

autoplot(som, type = "data", values = species)
```

![The hexagonal grid with, in each non-empty cell, bars of the numbers
of setosa (red), versicolor (green) and virginica (blue) irises of the
unit. The setosa irises are in the three left columns only, the
versicolor irises in the middle columns and the virginica irises in the
right ones; a few units at the boundary between the last two regions
have both versicolor and virginica
irises.](yasomi_files/figure-html/species-1.png)

Using only the measurements of the flowers, the map has organised the
species: the setosa irises occupy the three left columns, separated from
the others, while the versicolor and virginica irises occupy distinct
regions of the rest of the map, with a few units mixing them at their
boundary.

## Clustering the prototypes

Another common practice is to cluster the prototypes of a fitted map,
for instance with a hierarchical clustering.
[`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md)
gives the distances between the prototypes in the data space.

``` r

hc <- hclust(prototype_distances(som), method = "ward.D2")
op <- par(mfrow = c(1, 2))
plot(hc, labels = FALSE, hang = -1)
rect.hclust(hc, k = 5)
barplot(rev(hc$height)[1:20])
```

![On the left, the dendrogram of Ward's clustering of the 100
prototypes, with two main branches merged at a height of about 20 and
five rectangles marking the clusters. On the right, a bar plot of the
heights of the last 20 merges, decreasing quickly from 20.4 to 8.6, 6.3,
4.8 and 4.5, then slowly below
3.1.](yasomi_files/figure-html/dendrogram-1.png)

``` r

par(op)
```

The dendrogram has two clear clusters of prototypes, with some support
for up to five clusters. The hit map can be coloured by these clusters.

``` r

clusters <- factor(cutree(hc, k = 5))
autoplot(som, fill = clusters)
```

![The hit map, with the cells coloured by five clusters of prototypes.
Clusters 1 and 3 share the three left columns, cluster 1 at the top and
cluster 3 at the bottom. Cluster 2 covers the top of the right part of
the map, cluster 4 its middle and bottom, and cluster 5 its bottom right
corner.](yasomi_files/figure-html/hits-clusters-1.png)

``` r

table(cluster = clusters[som$unit], species = species)
#>        species
#> cluster setosa versicolor virginica
#>       1     18          0         0
#>       2      0         31        16
#>       3     32          0         0
#>       4      0         19         7
#>       5      0          0        27
```

The setosa irises are split into two clusters, and the clustering of the
prototypes does not recover the separation between the versicolor and
virginica irises: only the fifth cluster contains a single species.

## Comparison with a principal component analysis

A principal component analysis (PCA) of the same data gives a related
view: the observations are projected on the plane of the first two
principal components, the species being used to colour them.

``` r

pca <- prcomp(X)
ggplot(
  data.frame(pca$x[, 1:2], species = species),
  aes(PC1, PC2, colour = species)
) +
  geom_point() +
  coord_equal()
```

![A scatter plot of the irises on their first two principal components,
coloured by species. The setosa irises form a separate group on the
left; the versicolor and virginica irises form a second group on the
right, in which they overlap
partly.](yasomi_files/figure-html/pca-1.png)

Both analyses show two clearly separated groups and the partial overlap
of the versicolor and virginica irises. As the PCA projects the
observations, it can also introduce spurious neighbourhood relations
between them, while the SOM preserves the topology of the data more
closely. Conversely, the map can be drawn in the data space: the
projection display shows the observations (grey) and the prototypes
(black) on the principal plane, the segments joining the prototypes of
neighbouring units.

``` r

autoplot(som, type = "projection")
```

![A scatter plot on the first two principal components of the data,
which explain 73.0% and 22.9% of the variance, with the observations as
grey dots and the prototypes as black dots, joined by segments between
neighbouring units. The map covers both groups of observations and
stretches across the gap between
them.](yasomi_files/figure-html/projection-1.png)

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
distance of 0.4 between neighbouring prototypes, to yellow, for 1.3. A
band of green and yellow cells in the third and fourth columns separates
the two left columns from the rest of the map, which is mostly dark,
except for the bottom right
corner.](yasomi_files/figure-html/u-matrix-1.png)

The band of large distances confirms the separation of the setosa irises
from the other ones. The smooth form of the u-matrix interpolates the
distances between the prototypes over the whole grid.

``` r

autoplot(som, type = "u_matrix", form = "smooth")
```

![Filled contours of the distances between neighbouring prototypes over
the grid, from dark purple (0.2) to yellow (1.5). A vertical band of
green to yellow contours, in the left third of the map, separates a dark
region on the left from a large dark region on the right; lighter
contours also appear in the bottom right
corner.](yasomi_files/figure-html/u-matrix-smooth-1.png)

## Colour coding

[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md)
gives an organised colour coding of the data, by fitting a
one-dimensional map to them: close observations receive close colours.
The colours link different views of the data, for instance the scatter
plots of all the pairs of variables.

``` r

code <- colour_code(X, 50)
pairs(X, bg = hcl.colors(50)[code], pch = 21)
```

![A matrix of scatter plots of the four scaled variables, each point
coloured on a gradient from dark purple to yellow. The colours vary
consistently in all the plots: the setosa irises, separated in the plots
involving the petal variables, are dark purple, and the colour moves to
yellow as the petals and the sepals become
longer.](yasomi_files/figure-html/colour-code-1.png)

## Using the fitted map

The fitted map assigns new observations to their best matching units
with [`predict()`](https://rdrr.io/r/stats/predict.html), which also
gives the distance to the closest prototype (and the second best
matching unit with `second_unit = TRUE`). The tidiers of the broom
family describe the units
([`tidy()`](https://generics.r-lib.org/reference/tidy.html)), the map as
a whole ([`glance()`](https://generics.r-lib.org/reference/glance.html))
and the observations
([`augment()`](https://generics.r-lib.org/reference/augment.html)).

``` r

predict(som, X[c(1, 51, 101), ])
#>   .unit  .distance
#> 1    62 0.06305439
#> 2    75 0.28905754
#> 3    97 0.27783663
glance(som)
#>   units observations empty_units quantisation_error kaski_lagus_error
#> 1   100          150          24         0.04823246         0.6366748
head(tidy(som))
#>   unit grid_x   grid_y size Sepal.Length Sepal.Width Petal.Length Petal.Width
#> 1    1      1 8.794229    2   -1.8016047  -0.1315384   -1.4476446 -1.37599899
#> 2    2      2 8.794229    1   -1.7361146  -0.3631507   -1.3379094 -1.31230169
#> 3    3      3 8.794229    1   -1.6038496  -1.7134939   -1.3578700 -1.15736877
#> 4    4      4 8.794229    3   -1.0602855  -1.8859438   -0.2241116 -0.26107794
#> 5    5      5 8.794229    1   -1.1015285  -1.3018318    0.3813467  0.59304485
#> 6    6      6 8.794229    3   -0.4138312  -1.5793347    0.0450811 -0.08444351
head(augment(som))
#>   Sepal.Length Sepal.Width Petal.Length Petal.Width .unit   .distance
#> 1   -0.8976739  1.01560199    -1.335752   -1.311052    62 0.063054393
#> 2   -1.1392005 -0.13153881    -1.335752   -1.311052    23 0.056559077
#> 3   -1.3807271  0.32731751    -1.392399   -1.311052    31 0.086015231
#> 4   -1.5014904  0.09788935    -1.279104   -1.311052    11 0.009009653
#> 5   -1.0184372  1.24503015    -1.335752   -1.311052    61 0.211748626
#> 6   -0.5353840  1.93331463    -1.165809   -1.048667    82 0.112904439
```

## Going further

- [`vignette("grids", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/grids.md)
  defines the prior structures, the neighbourhood kernels and the
  annealing of the radii.
- [`vignette("dissimilarities", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/dissimilarities.md)
  fits maps to data described by dissimilarities or by a kernel.
- The [package website](https://fabrice-rossi.github.io/yasomi/) has
  articles on a map of two-dimensional data and on the use of yasomi
  with tidyclust, and the reference index of the functions, grouped by
  task.
