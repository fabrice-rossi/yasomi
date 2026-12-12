# Sheets, tori, lines and rings

The grid of a self-organising map, its *prior structure*, says which
units are neighbours, hence which prototypes should be close in the data
space.
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
gives four shapes of grids (see
[`vignette("grids", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/grids.md)
for their distances):

- a *sheet*, the rectangular or hexagonal grid by default, with its
  borders;
- a *torus* (`toroidal = TRUE`), whose opposite edges are glued, so that
  every unit has the same neighbourhood;
- a *line*, a grid of a single row or column;
- a *ring*, a line whose two ends are glued (a torus of a single row or
  column).

A map preserves the topology of the data only when their structure
resembles its own: elsewhere, it folds. This vignette compares the four
shapes on data that suit them, or not.

``` r

library(yasomi)
library(ggplot2)
```

The maps are compared by their quantisation error, which measures how
closely their prototypes represent the data, and by two measures of
their organisation (see
[`vignette("quality", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/quality.md)):
the topographic error, the proportion of the observations whose two
closest prototypes belong to units that are not neighbours, and the
error of Kaski and Lagus, which adds to the distance between each
observation and its prototype the length of the path on the grid to its
second closest prototype.

``` r

errors <- c("quantisation_error", "topographic_error", "kaski_lagus_error")
```

## A torus folds over a plane

On a sheet, the units of the borders have fewer neighbours than the
others. A torus has no border, but it imposes its own topology: going
straight along a row or a column brings back to the starting unit. Data
spread over a plane have no such structure, and a torus folds over them.
On 1000 points drawn uniformly in a square, the topographic error of a
torus of 10 by 10 units is ten times that of the sheet.

``` r

set.seed(1)
square <- cbind(x = runif(1000), y = runif(1000))
flat <- fit(som_model(som_grid(10, 10)), square)
round <- fit(som_model(som_grid(10, 10, toroidal = TRUE)), square)
rbind(sheet = glance(flat)[errors], torus = glance(round)[errors])
#>       quantisation_error topographic_error kaski_lagus_error
#> sheet        0.001323973             0.054         0.1286564
#> torus        0.001584892             0.611         0.2645980
```

The data have two variables: the prototypes are drawn in the plane of
the data, joined by segments between neighbouring units. The sheet
unfolds regularly over the square; the torus crumples, as the units
glued along its edges must also have close prototypes.

``` r

show_maps <- function(maps, data) {
  edges <- do.call(rbind, lapply(names(maps), function(name) {
    map <- maps[[name]]
    cbind(grid_edges(map, positions = map$prototypes), map = name)
  }))
  ggplot(as.data.frame(data), aes(.data$x, .data$y)) +
    geom_point(colour = "grey70", size = 0.5) +
    geom_segment(aes(xend = .data$xend, yend = .data$yend), data = edges) +
    facet_wrap(vars(.data$map)) +
    coord_equal() +
    labs(x = "x", y = "y")
}
show_maps(list(sheet = flat, torus = round), square)
```

![Two panels of 1000 grey points spread uniformly over the unit square,
with the prototypes of a map of 10 by 10 units joined by segments
between neighbouring units. On the left, the sheet forms a regular mesh
of quadrilaterals over the square. On the right, the torus forms a
tangled mesh, crossed by long segments that join the units glued along
its edges.](structures_files/figure-html/square-maps-1.png)

## A small torus of the countries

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

The countries are not periodic either: they spread mostly along a
gradient of development, from the poorest to the richest. On a hexagonal
grid of 8 by 6 units, the torus quantises them as well as the sheet, but
it is less well organised.

``` r

sheet <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), X)
small_torus <- som_grid(8, 6, topology = "hexagonal", toroidal = TRUE)
torus <- fit(som_model(small_torus), X)
rbind(sheet = glance(sheet)[errors], torus = glance(torus)[errors])
#>       quantisation_error topographic_error kaski_lagus_error
#> sheet           2.547765         0.1322314          3.815316
#> torus           2.562646         0.2644628          4.492159
```

The component planes of the GDP per capita and of the fertility show
why.

``` r

shown <- c("gdp_per_capita", "fertility")
planes <- rbind(
  cbind(fortify(sheet, type = "components", variables = shown), map = "sheet"),
  cbind(fortify(torus, type = "components", variables = shown), map = "torus")
)
ggplot(planes, aes(x, y, group = unit, fill = value)) +
  geom_polygon() +
  facet_grid(rows = vars(variable), cols = vars(map)) +
  scale_fill_viridis_c("standardised\nvalue") +
  coord_equal() +
  theme_void()
```

![Component planes of the GDP per capita (top) and of the fertility
(bottom) on the hexagonal sheet (left) and torus (right) of 8 by 6
units, coloured from dark blue (low standardised values) to yellow (high
values). On the sheet, the GDP per capita decreases from the left to the
right of the map, and the fertility is highest in its bottom right
corner. On the torus, the GDP per capita is highest in the middle of the
map and lowest on its left and right edges, where the fertility is
highest.](structures_files/figure-html/countries-planes-1.png)

The sheet orders the countries from the richest, on its left, to the
poorest, on its right, where the fertility is the highest. The torus
cannot leave the poorest countries on a border: it places them on its
left and right edges, which are glued, and the richest countries in its
middle. Its gradient of development is folded in two, the countries of
intermediate development being mapped on both sides of the richest ones:
a country whose closest prototype lies on one side often has its second
closest prototype on the other side, at a unit that is not a neighbour,
hence the larger topographic error.

The fold costs less on a larger map. With 240 units for 121 countries,
the torus is as well organised as the sheet, and quantises the countries
better.

``` r

large_sheet <- fit(som_model(som_grid(20, 12, topology = "hexagonal")), X)
large_grid <- som_grid(20, 12, topology = "hexagonal", toroidal = TRUE)
large_torus <- fit(som_model(large_grid), X)
rbind(
  sheet = glance(large_sheet)[errors], torus = glance(large_torus)[errors]
)
#>       quantisation_error topographic_error kaski_lagus_error
#> sheet          0.3271445        0.01652893          1.614351
#> torus          0.2118253        0.01652893          1.684340
```

The sheet gathers the most extreme countries on the units of its border,
which represent them less closely: 55 of the 121 countries lie on these
units, and make 99% of its quantisation error. The torus, without
border, spreads them over its units.

``` r

on_border <- function(map) {
  grid <- map$model$grid
  column <- (map$unit - 1) %% grid$xdim + 1
  row <- (map$unit - 1) %/% grid$xdim + 1
  column %in% c(1, grid$xdim) | row %in% c(1, grid$ydim)
}
border <- on_border(large_sheet)
squared <- predict(large_sheet, X)$.distance^2
c(countries = sum(border), error_share = sum(squared[border]) / sum(squared))
#>   countries error_share 
#>  55.0000000   0.9904723
```

[`vignette("clustering", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md)
fits an even larger torus, whose distances between prototypes show the
clusters of the countries without border, with a final radius of 3 that
smooths them: the torus then represents the most extreme countries less
closely than the border of the sheet.

## Data with two periodic components

Data that are periodic in two ways suit a torus. The observations below
are described by two angles, as measures would be by the time of the day
and the day of the year, each coded by its cosine and its sine: they lie
near a torus in four dimensions. The two circles have different radii,
as two cycles of a measure would have different amplitudes: with equal
radii, the principal axes, on which the initialisation lays the grid,
would mix the two angles.

``` r

set.seed(2)
first <- runif(1000, 0, 2 * pi)
second <- runif(1000, 0, 2 * pi)
cycles <- cbind(2 * cos(first), 2 * sin(first), cos(second), sin(second))
cycles <- cycles + matrix(rnorm(4000, sd = 0.05), 1000)
cycle_sheet <- fit(som_model(som_grid(12, 6, topology = "hexagonal")), cycles)
cycle_grid <- som_grid(12, 6, topology = "hexagonal", toroidal = TRUE)
cycle_torus <- fit(som_model(cycle_grid), cycles)
rbind(sheet = glance(cycle_sheet)[errors], torus = glance(cycle_torus)[errors])
#>       quantisation_error topographic_error kaski_lagus_error
#> sheet          0.1651956             0.172          1.880200
#> torus          0.1519435             0.000          1.344855
```

The angles of the prototypes, on a cyclic scale of colours, show how
each map lays the two cycles.

``` r

angles <- function(map, name) {
  prototypes <- map$prototypes
  degrees <- cbind(
    first = atan2(prototypes[, 2], prototypes[, 1]),
    second = atan2(prototypes[, 4], prototypes[, 3])
  ) * 180 / pi
  cells <- grid_cells(map)
  rbind(
    cbind(cells, angle = "first", degrees = degrees[cells$unit, 1]),
    cbind(cells, angle = "second", degrees = degrees[cells$unit, 2])
  ) |>
    cbind(map = name)
}
ggplot(
  rbind(angles(cycle_sheet, "sheet"), angles(cycle_torus, "torus")),
  aes(x, y, group = unit, fill = degrees)
) +
  geom_polygon() +
  facet_grid(rows = vars(map), cols = vars(angle)) +
  scale_fill_gradientn(
    colours = hcl(seq(0, 360, length.out = 13), c = 60, l = 70),
    limits = c(-180, 180), breaks = c(-180, -90, 0, 90, 180)
  ) +
  coord_equal() +
  theme_void()
```

![Four hexagonal grids of 12 by 6 units, whose cells are coloured by the
angles of their prototypes on a cyclic scale of hues: the first angle on
the left, the second on the right, for the sheet (top) and the torus
(bottom). On the torus, the first angle makes one turn along the rows,
from the left to the right, and is constant down the columns; the second
angle makes one turn down the columns, and is constant along the rows.
On the sheet, the first angle turns around the centre of the map, and
the second angle is broken into patches, the same angles coming back in
several places.](structures_files/figure-html/cycles-angles-1.png)

The torus lays each cycle along one of its directions, a full turn of
the first angle along its rows and a full turn of the second down its
columns: its neighbouring units are close on both cycles, and its
topographic error is zero. The sheet lays the first cycle around its
centre, and breaks the second into patches, in which the same angles
come back at units far apart.

## Lines

A grid of a single row or column is a line (a column is laid out as a
row). A map on a line orders the observations along a curve through the
data: it is a *seriation* of the observations. On a line of 20 units,
the countries go from the richest to the poorest.

``` r

line <- fit(som_model(som_grid(20, 1)), X)
by_unit <- split(complete$country, line$unit)
by_unit[c(1, 10, 20)]
#> $`1`
#>  [1] "Australia"      "Canada"         "Chile"          "France"        
#>  [5] "Germany"        "New Zealand"    "Norway"         "United Kingdom"
#>  [9] "United States"  "Uruguay"       
#> 
#> $`10`
#> [1] "Brazil"     "Colombia"   "Costa Rica" "Ecuador"    "Mexico"    
#> [6] "Peru"       "Turkiye"   
#> 
#> $`20`
#> [1] "Burkina Faso"     "Chad"             "Congo, Dem. Rep." "Madagascar"      
#> [5] "Malawi"           "Niger"
```

The order of the units follows the first principal axis of the
countries, as the rank correlation of the units of the countries with
their principal scores shows.

``` r

cor(line$unit, prcomp(X)$x[, 1], method = "spearman")
#> [1] -0.9361841
glance(line)[errors]
#>   quantisation_error topographic_error kaski_lagus_error
#> 1           3.999765         0.2892562          6.584711
```

The prototypes of a line are profiles along it.

``` r

along <- c("gdp_per_capita", "fertility", "internet", "forest")
profiles <- tidy(line)
ggplot(
  data.frame(
    unit = rep(profiles$unit, length(along)),
    variable = rep(along, each = nrow(profiles)),
    value = unlist(profiles[along], use.names = FALSE)
  ),
  aes(unit, value, colour = variable)
) +
  geom_line() +
  geom_point() +
  labs(y = "standardised value")
```

![Line plots of four variables of the prototypes against the 20 units of
the line. The GDP per capita and the internet use, about 1 on the first
units, decrease to about -2 on the last one; the fertility, between -0.9
and 0.1 on the first ten units, increases to 2.2 on the last one; the
forest area oscillates between -1.3 and 1.7 without
trend.](structures_files/figure-html/line-profiles-1.png)

The GDP per capita and the internet use decrease along the line, and the
fertility increases in its second half. The forest area, which does not
follow the development of the countries, oscillates from unit to unit: a
line has a single direction, which follows the main direction of the
data, and it zigzags across the other directions. Its topographic error
is therefore large, 0.29 here: a line suits data spread along a single
main direction, or the purpose of ordering them.

[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md)
fits such a line to code the observations by colours, so that close
observations have close colours (Vesanto, 2002): the colours link the
observations across several displays of the data.

## Rings

A torus of a single row or column is a ring, for cyclic data. On points
spread around a circle, a line must break the circle somewhere: its two
ends are close in the data, but far apart on the line. A ring closes the
circle.

``` r

set.seed(3)
angle <- runif(500, 0, 2 * pi)
circle <- cbind(x = cos(angle), y = sin(angle)) * (1 + rnorm(500, sd = 0.05))
open <- fit(som_model(som_grid(20, 1)), circle)
closed <- fit(som_model(som_grid(20, 1, toroidal = TRUE)), circle)
rbind(line = glance(open)[errors], ring = glance(closed)[errors])
#>      quantisation_error topographic_error kaski_lagus_error
#> line        0.009642597             0.028         0.5425773
#> ring        0.009453913             0.000         0.3949087
```

``` r

show_maps(list(line = open, ring = closed), circle)
```

![Two panels of 500 grey points spread around a circle of radius 1, with
the prototypes of a map of 20 units joined by segments between
neighbouring units. On the left, the line follows the circle but leaves
a gap on its left, between its two ends. On the right, the ring follows
the whole circle and closes
it.](structures_files/figure-html/circle-maps-1.png)

The observations of the gap left by the line are close to both of its
ends, which are 19 steps apart on the line: this increases both measures
of organisation, whereas the ring has no topographic error.

## Choosing the prior structure

- A sheet suits most data, which spread along a few main directions: it
  is the default.
- A torus suits data with two periodic components, and large maps, whose
  borders would distort the distances between the prototypes; on a small
  map of data without periodic components, it folds them.
- A line orders the observations along their main direction: it gives a
  seriation of the observations, or a colour code.
- A ring suits cyclic data, such as directions, or the times of a day or
  of a year.

The organisation of a map, measured by the topographic error and the
error of Kaski and Lagus, shows whether its structure suits the data:
compare the measures of maps of several structures with as many units.

## References

Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition, Springer Series
in Information Sciences 30, Springer.

Vesanto, J. (2002) *Data Exploration Process Based on the
Self-Organizing Map*, PhD thesis, Helsinki University of Technology,
Espoo (Finland), Acta Polytechnica Scandinavica, Mathematics and
Computing Series No. 115.
