# Sheets, cylinders, tori, spheres, lines and rings

The grid of a self-organising map, its *prior structure*, says which
units are neighbours, hence which prototypes should be close in the data
space.
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
gives five shapes of grids (see
[`vignette("grids", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/grids.md)
for their distances):

- a *sheet*, the rectangular or hexagonal grid by default, with its
  borders;
- a *cylinder*, whose left and right edges (`wrap = "horizontal"`) or
  top and bottom edges (`wrap = "vertical"`) are glued;
- a *torus* (`wrap = "both"`), whose opposite edges are all glued, so
  that every unit has the same neighbourhood;
- a *line*, a grid of a single row or column;
- a *ring*, a line whose two ends are glued (a single row that wraps).

[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md)
gives a sixth one, a *sphere*.

A map preserves the topology of the data only when their structure
resembles its own: elsewhere, it folds. This vignette compares the six
shapes on data that suit them, or not, and on the electricity demand of
a city.

``` r

library(yasomi)
library(ggplot2)
library(patchwork)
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
round <- fit(som_model(som_grid(10, 10, wrap = "both")), square)
rbind(sheet = glance(flat)[errors], torus = glance(round)[errors])
#>       quantisation_error topographic_error kaski_lagus_error
#> sheet        0.001323973             0.054         0.1330853
#> torus        0.001584892             0.611         0.3579741
```

The data have two variables: the prototypes are drawn in the plane of
the data, joined by segments between neighbouring units. The sheet
unfolds regularly over the square; the torus crumples, as the units
glued along its edges must also have close prototypes.

``` r

show_maps <- function(maps) {
  wrap_plots(lapply(names(maps), function(name) {
    autoplot(maps[[name]], type = "projection") + ggtitle(name)
  }))
}
show_maps(list(sheet = flat, torus = round))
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
small_torus <- som_grid(8, 6, topology = "hexagonal", wrap = "both")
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
shown_planes <- lapply(list(sheet = sheet, torus = torus), function(map) {
  autoplot(map, type = "components", variables = shown, common_scale = TRUE)
})
shown_planes <- share_scales(shown_planes)
(shown_planes$sheet + ggtitle("sheet")) /
  (shown_planes$torus + ggtitle("torus")) +
  plot_layout(guides = "collect") &
  labs(fill = "standardised value") &
  theme(legend.position = "bottom")
```

![Component planes of the GDP per capita (left) and of the fertility
(right) on the hexagonal sheet (top) and torus (bottom) of 8 by 6 units,
coloured from dark blue (low standardised values) to yellow (high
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
large_grid <- som_grid(20, 12, topology = "hexagonal", wrap = "both")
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

The hit maps of the two maps show where the error lies. Their cells are
coloured (`fill`) by the sum of the squared distances between the
countries of each unit and its prototype. patchwork puts them one above
the other, and
[`share_scales()`](https://fabrice-rossi.github.io/yasomi/reference/share_scales.md)
gives both the same scale:

``` r

unit_errors <- function(map) {
  units <- factor(map$unit, levels = seq_len(map$model$grid$size))
  tapply(predict(map, X)$.distance^2, units, sum)
}
border_errors <- list(
  sheet = unit_errors(large_sheet), torus = unit_errors(large_torus)
)
error_maps <- share_scales(list(
  autoplot(large_sheet, fill = border_errors$sheet) + ggtitle("sheet"),
  autoplot(large_torus, fill = border_errors$torus) + ggtitle("torus")
))
wrap_plots(error_maps, ncol = 1, guides = "collect") &
  labs(fill = "squared\ndistances")
```

![The hit maps of the hexagonal sheet (top) and torus (bottom) of 20 by
12 units fitted on the countries, each cell of a non-empty unit sized by
its number of countries and coloured by the sum of the squared distances
of these countries to their prototype, from dark purple (almost 0) to
yellow (about 22), over the grey outlines of all the cells. On the
sheet, the lighter cells, of larger errors, lie on the border: along the
left edge, and the largest, in yellow, in the bottom right corner. On
the torus, the cells of larger errors, in blue, are inside the
map.](structures_files/figure-html/countries-border-plot-1.png)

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
radii, the principal axes would mix the two angles, and the
initialisation lays the grid on these axes.

``` r

set.seed(2)
first <- runif(1000, 0, 2 * pi)
second <- runif(1000, 0, 2 * pi)
cycles <- cbind(2 * cos(first), 2 * sin(first), cos(second), sin(second))
cycles <- cycles + matrix(rnorm(4000, sd = 0.05), 1000)
cycle_sheet <- fit(som_model(som_grid(12, 6, topology = "hexagonal")), cycles)
cycle_grid <- som_grid(12, 6, topology = "hexagonal", wrap = "both")
cycle_torus <- fit(som_model(cycle_grid), cycles)
rbind(sheet = glance(cycle_sheet)[errors], torus = glance(cycle_torus)[errors])
#>       quantisation_error topographic_error kaski_lagus_error
#> sheet          0.1651956             0.172          1.880200
#> torus          0.1519435             0.000          1.344855
```

The angles of the prototypes, on a cyclic scale of colours, show how
each map lays the two cycles.

``` r

degrees <- function(prototypes, cosine, sine) {
  atan2(prototypes[, sine], prototypes[, cosine]) * 180 / pi
}
cyclic_scale <- function(name, limits) {
  scale_fill_gradientn(name,
    colours = hcl(seq(0, 360, length.out = 13), c = 60, l = 70),
    limits = limits, breaks = seq(limits[1], limits[2], length.out = 5)
  )
}
cycle_maps <- list(sheet = cycle_sheet, torus = cycle_torus)
wrap_plots(do.call(c, lapply(names(cycle_maps), function(name) {
  map <- cycle_maps[[name]]
  list(
    autoplot(map$model$grid, fill = degrees(map$prototypes, 1, 2)) +
      ggtitle(paste(name, "(first angle)")),
    autoplot(map$model$grid, fill = degrees(map$prototypes, 3, 4)) +
      ggtitle(paste(name, "(second angle)"))
  )
})), ncol = 2, guides = "collect") &
  cyclic_scale("degrees", c(-180, 180)) &
  theme(legend.position = "bottom")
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

## Data with one periodic component

Data that are periodic in one way only, and spread along another
direction, suit a cylinder. The observations below lie near the surface
of a tube: an angle, coded by its cosine and its sine on a circle of
radius 2, and a height between -1.5 and 1.5, as measures would be by the
time of the day and by a trend. A cylinder that wraps horizontally
(`wrap = "horizontal"`) glues the left and right edges of the map: each
row is a ring. It is compared with a sheet and a torus of the same size.

``` r

set.seed(4)
turn <- runif(1000, 0, 2 * pi)
height <- runif(1000, -1.5, 1.5)
tube <- cbind(2 * cos(turn), 2 * sin(turn), height)
tube <- tube + matrix(rnorm(3000, sd = 0.05), 1000)
shapes <- c(sheet = "none", cylinder = "horizontal", torus = "both")
tube_maps <- lapply(shapes, function(wrap) {
  fit(som_model(som_grid(12, 6, topology = "hexagonal", wrap = wrap)), tube)
})
do.call(rbind, lapply(tube_maps, function(map) glance(map)[errors]))
#>          quantisation_error topographic_error kaski_lagus_error
#> sheet            0.08753984             0.247         1.4729180
#> cylinder         0.07639681             0.030         0.9632581
#> torus            0.10170286             0.179         1.4323434
```

The cylinder is the best organised map, and quantises the data best. The
angles of the prototypes, on a cyclic scale of colours, show how each
map lays the periodic component.

``` r

wrap_plots(lapply(names(tube_maps), function(name) {
  map <- tube_maps[[name]]
  autoplot(map$model$grid, fill = degrees(map$prototypes, 1, 2)) +
    ggtitle(name)
}), ncol = 1, guides = "collect") &
  cyclic_scale("angle", c(-180, 180))
```

![Three hexagonal grids of 12 by 6 units, for the sheet (top), the
cylinder (middle) and the torus (bottom), whose cells are coloured by
the angle of their prototypes on a cyclic scale of hues. On the
cylinder, the angle makes one turn along the rows, from the left to the
right, and is constant down the columns. On the sheet and on the torus,
the angle turns around the centre of the map, from pink at the top left
to olive at the top right, and from purple at the bottom left to cyan
and green at the bottom
right.](structures_files/figure-html/tube-angles-1.png)

The heights of the prototypes show how each map lays the other
direction.

``` r

height_planes <- lapply(names(tube_maps), function(name) {
  autoplot(tube_maps[[name]],
    type = "components", variables = 3, common_scale = TRUE
  ) + ggtitle(name)
})
wrap_plots(share_scales(height_planes), ncol = 1, guides = "collect") &
  labs(fill = "height") &
  theme(strip.text = element_blank())
```

![The same three grids, whose cells are coloured by the height of their
prototypes, from dark blue (-1.2) to yellow (1.2). On the cylinder, the
height increases from the top row to the bottom one, and is constant
along the rows. On the sheet, the heights form patches and bands that
cross the map in several directions. On the torus, the height is high on
the left and right edges and low in the middle of the
map.](structures_files/figure-html/tube-heights-1.png)

The cylinder lays the angle around its rows and the height down its
columns: its neighbouring units are close in the data in both
directions. The sheet must curl the angle around a centre, and the
height then crosses the map in patches and bands. The torus wraps in two
directions, whereas the data have a single cycle: it curls the angle as
the sheet does, and folds the height, highest on both its left and right
edges, which are glued, and lowest in its middle.

[`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md)
suggests the proportions of a cylinder or a torus too (`wrap`): those of
the ellipses and of the segment on which the PCA initialisation lays
them, two standard deviations from the centre. For the 72 units of these
maps, the circumference of the cylinder is about five times its length:

``` r

suggest_grid(tube, units = 72, topology = "hexagonal", wrap = "horizontal")
#> Prior structure for a self-organising map: hexagonal grid of 18 x 4 units,
#> wrapped horizontally into a cylinder, diameter 9.165.
```

## Electricity demand

The `adelaide_demand` data give the electricity demand of Adelaide
(South Australia) every half-hour for two years, from April 2005 to
March 2007. The demand has several cycles: it follows the time of the
day, the day of the week and the seasons. Which of them can a cylinder
or a torus use?

### Daily curves

A usual analysis cuts the series into daily curves, here 730 curves of
48 half-hours (in gigawatts), and maps them. The seasons come back every
year, so that a cylinder that wraps them, or a torus, may seem natural.
Yet the sheet is the best organised map.

``` r

days <- matrix(adelaide_demand$demand / 1000, ncol = 48, byrow = TRUE)
# the half-hours, from 00:00 to 23:30
colnames(days) <- sprintf("%02d:%02d", (0:47) %/% 2, 30 * (0:47) %% 2)
day_shapes <- c(
  sheet = "none", "horizontal cylinder" = "horizontal",
  "vertical cylinder" = "vertical", torus = "both"
)
day_maps <- lapply(day_shapes, function(wrap) {
  fit(som_model(som_grid(8, 6, topology = "hexagonal", wrap = wrap)), days)
})
do.call(rbind, lapply(day_maps, function(map) glance(map)[errors]))
#>                     quantisation_error topographic_error kaski_lagus_error
#> sheet                        0.1210111        0.08082192         0.8727007
#> horizontal cylinder          0.1242082        0.19452055         0.9784054
#> vertical cylinder            0.1251958        0.11643836         0.9179578
#> torus                        0.1396975        0.29315068         1.0917508
```

The numbers of days of each season (of the southern hemisphere) in the
units of the sheet show why. The component planes summarise any variable
of the observations in each unit: `planes`, a formula, gives here the
counts of the levels of the season (`counts()`), evaluated in `data`.

``` r

month <- as.integer(format(unique(adelaide_demand$date), "%m"))
seasons <- c("summer", "autumn", "winter", "spring")
season <- factor(seasons[(month %/% 3) %% 4 + 1], levels = seasons)
autoplot(day_maps$sheet,
  type = "components", planes = ~ counts(season),
  data = data.frame(season), common_scale = TRUE
) +
  labs(fill = "days") +
  theme(legend.position = "bottom")
```

![Four copies of the hexagonal sheet of 8 by 6 units, one per season,
whose cells are coloured by the number of days of the season they hold,
from dark blue (none) to yellow (about 18). The summer days fill the top
three rows, the winter days the bottom two rows. The autumn and spring
days fill mostly the same units, in the middle rows, most of them in the
same two or three units left of the
centre.](structures_files/figure-html/demand-seasons-1.png)

The overlap of two seasons is the sum over the units of the smaller of
their proportions of days: it is 1 when they fill the units alike and 0
when they share none.

``` r

hits <- table(factor(day_maps$sheet$unit, levels = 1:48), season)
shares <- sweep(hits, 2, colSums(hits), "/")
overlap <- function(first, second) sum(pmin(shares[, first], shares[, second]))
overlaps <- outer(seasons, seasons, Vectorize(overlap))
dimnames(overlaps) <- list(seasons, seasons)
round(overlaps, 2)
#>        summer autumn winter spring
#> summer   1.00   0.41   0.01   0.38
#> autumn   0.41   1.00   0.22   0.70
#> winter   0.01   0.22   1.00   0.21
#> spring   0.38   0.70   0.21   1.00
```

Autumn and spring overlap much more than any two other seasons, and
summer and winter hardly at all. The demand follows the temperature,
which is about the same in autumn and in spring: the daily curves go
from summer to winter and back along the same path. The year is cyclic,
its daily curves are not: a sheet suits them, and a map that wraps the
year folds them. The main season of the days of each unit (`main()`), on
the four maps, shows the fold; the area of each cell is proportional to
the share of its days in that season:

``` r

season_colours <- c(
  summer = "#D55E00", autumn = "#E69F00", winter = "#0072B2",
  spring = "#009E73"
)
wrap_plots(lapply(names(day_maps), function(name) {
  autoplot(day_maps[[name]],
    type = "components", planes = ~ main(season), data = data.frame(season)
  ) +
    ggtitle(name)
}), guides = "collect") &
  scale_fill_manual("main season", values = season_colours, drop = FALSE) &
  theme(strip.text = element_blank(), legend.position = "bottom")
#> Scale for fill is already present.
#> Adding another scale for fill, which will replace the existing scale.
#> Scale for fill is already present.
#> Adding another scale for fill, which will replace the existing scale.
#> Scale for fill is already present.
#> Adding another scale for fill, which will replace the existing scale.
#> Scale for fill is already present.
#> Adding another scale for fill, which will replace the existing scale.
```

![The four maps of 8 by 6 units fitted on the daily curves, the sheet,
the horizontal and vertical cylinders and the torus, each cell coloured
by the season of most of its days, its area proportional to their share,
within the grey outline of the cell: summer in vermilion, autumn in
orange, winter in blue, spring in green. On the sheet, the summer fills
the top rows, the winter the bottom right, and autumn and spring
alternate in the rows between them. On the horizontal cylinder, the
summer fills the left and right edges, which are glued, the winter the
middle columns, and autumn and spring lie on both sides of the winter.
On the vertical cylinder, the summer fills the top rows, continued
across the bottom edge, which is glued to the top, the winter the middle
rows, and autumn and spring lie above and below the winter. On the
torus, the four seasons take several regions
each.](structures_files/figure-html/demand-main-season-1.png)

The sheet lays the path of the year once, from the summer to the winter,
the days of autumn and spring sharing its middle. The horizontal
cylinder wraps it, but the path comes back: the autumn and the spring
lie on both sides of the winter, and the map is folded in two. The
vertical cylinder folds it the same way across its rows, and the torus
folds it more.

### The prototypes as curves

The prototypes of the sheet are daily curves too. The parallel
coordinates of
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
(`type = "prototypes"`) draw each of them in its cell, the half-hours
from left to right: `"lines"` is the default glyph of this display. By
default, each variable is rescaled to the height of the glyphs
separately, which suits variables in different units, such as the
indicators of the countries, but distorts curves, each half-hour getting
its own scale. With `global_scale = TRUE`, all the half-hours share one
scale, and the glyphs are the curves themselves, comparable in level and
in shape.

``` r

autoplot(day_maps$sheet, type = "prototypes", global_scale = TRUE)
```

![The hexagonal sheet of 8 by 6 units, with the prototype of each unit
drawn in its cell as a curve over the day. Every curve falls from
midnight to a minimum at about four in the morning, then rises. The
curves are higher towards the right of the sheet. Those of the top rows
have a single broad peak in the afternoon, largest at the top right;
those of the bottom rows rise in the morning and peak in the evening.
The curves of the two left columns are the lowest and the
flattest.](structures_files/figure-html/demand-curves-1.png)

The level of the curves rises from the left of the sheet to its right,
from 1.3 to 2.2 gigawatts on average. The curves of the top rows peak in
the afternoon, from 13:30 to 16:00, the hot days of summer, most at the
top right; those of the bottom rows peak in the evening, from 18:30 to
19:30, the days of winter. The two left columns hold mostly the
Saturdays and the Sundays, whose demand is the lowest.

The observations of each unit can be drawn in the same way
(`type = "data"`): the days of a unit are close to its prototype, 0.03
to 0.05 gigawatt away on average (the root mean square of the
differences), except the hottest days, at the top right, which differ
most, by 0.09 to 0.13 gigawatt.

``` r

autoplot(day_maps$sheet, type = "data", global_scale = TRUE)
```

![The same sheet, with the daily curves of the days of each unit drawn
in its cell, in translucent black. In most cells, the curves form a thin
band around the shape of the prototype. In the cells of the top right
corner, the curves of the hot days spread out, with peaks of different
heights.](structures_files/figure-html/demand-day-curves-1.png)

The component planes of a few half-hours show the same organisation by
time of the day. They are drawn on a common scale
(`common_scale = TRUE`).

``` r

autoplot(day_maps$sheet,
  type = "components", common_scale = TRUE,
  variables = c("04:00", "08:00", "14:00", "19:00")
) +
  theme(legend.position = "bottom")
```

![Four copies of the sheet, for 04:00, 08:00, 14:00 and 19:00, whose
cells are coloured by the demand of their prototypes at that time, from
dark blue (about 1 gigawatt) to yellow (about 2.7). At 04:00, the whole
sheet is dark blue. At 08:00, the demand is higher on the right than on
the left two columns. At 14:00, it is highest at the top right, in
yellow and green. At 19:00, it is higher on the bottom rows than on the
top ones, and highest on the right edge, from the second row
down.](structures_files/figure-html/demand-components-1.png)

The demand is low everywhere at night. In the morning, it rises less on
the weekends, on the left, than on the working days. In the afternoon,
it is highest on the hot days of summer, at the top right; in the
evening, it is higher on the days of winter, at the bottom, than on
those of summer, except the hottest ones.

Star glyphs (`glyph = "stars"`) lay the values of each prototype around
a circle, further from its centre for larger values. With
`clock = TRUE`, they start at the top and turn clockwise, as the hands
of a clock: the daily curves become dials of 24 hours, with midnight at
the top, 06:00 on the right, noon at the bottom and 18:00 on the left.

``` r

autoplot(day_maps$sheet,
  type = "prototypes", glyph = "stars", global_scale = TRUE,
  clock = TRUE
)
```

![The hexagonal sheet of 8 by 6 units, with the prototype of each unit
drawn as a dial of 24 hours, a closed curve whose distance to the centre
of the cell gives the demand at each half-hour. The dials are larger
towards the right of the sheet. Each has a small peak at the top and a
dent just to its right. The dials of the top rows are round; those of
the bottom rows stretch to the
left.](structures_files/figure-html/demand-clocks-1.png)

The size of the dials gives the level of the days. All of them have a
small peak at midnight and a dent just after it, the minimum of the
night at about 04:00. The dials of the summer days, at the top, are
round, as their demand stays high from the late morning to the evening;
those of the winter days, at the bottom, stretch to the left, towards
the peak of the evening.

### Times of the day

The time of the day is a true cycle of the demand. The windows of 24
hours of the series, started every hour, are the vectors of past values
from which a series is forecast; as their start goes around the clock,
they come back to the same shape after a day, and turn around a loop.
Their level, the mean demand, changes with the season and the
temperature, and spreads them along another direction: they lie near the
surface of a cylinder. The windows of the first year are mapped by a
cylinder that wraps horizontally, a sheet and a torus.

``` r

series <- adelaide_demand$demand / 1000
starts <- seq(1, 365 * 48, by = 2)
windows <- t(vapply(starts, function(i) series[i:(i + 47)], numeric(48)))
start_hour <- (adelaide_demand$half_hour[starts] - 1) / 2
window_shapes <- c(sheet = "none", cylinder = "horizontal", torus = "both")
window_maps <- lapply(window_shapes, function(wrap) {
  fit(
    som_model(som_grid(12, 6, topology = "hexagonal", wrap = wrap)),
    windows
  )
})
do.call(rbind, lapply(window_maps, function(map) glance(map)[errors]))
#>          quantisation_error topographic_error kaski_lagus_error
#> sheet             0.4714902         0.2309361          2.326408
#> cylinder          0.4773111         0.1601598          1.786067
#> torus             0.4829803         0.2523973          2.048415
```

The cylinder is the best organised map. The mean start time of the
windows of each unit, on a cyclic scale of colours, shows how each map
lays the time of the day: a term of `planes` that gives a single value,
here a circular mean, is evaluated on the windows of each unit.

``` r

## the circular mean of times of the day, in hours
mean_hour <- function(hour) {
  angle <- 2 * pi * hour / 24
  (atan2(mean(sin(angle)), mean(cos(angle))) %% (2 * pi)) * 24 / (2 * pi)
}
wrap_plots(lapply(names(window_maps), function(name) {
  autoplot(window_maps[[name]],
    type = "components", planes = ~ mean_hour(start_hour),
    data = data.frame(start_hour), common_scale = TRUE
  ) +
    ggtitle(name)
}), ncol = 1, guides = "collect") &
  cyclic_scale("start (hour)", c(0, 24)) &
  theme(strip.text = element_blank())
```

![Three hexagonal grids of 12 by 6 units, for the sheet (top), the
cylinder (middle) and the torus (bottom), whose cells are coloured by
the mean start time of the windows of their units, on a cyclic scale of
hues from 0 to 24 hours. On the cylinder, the start time makes one turn
along the rows, decreasing from midnight on the left edge to 18, 12 and
6 hours and back to midnight on the right edge, and changes little down
the columns. On the sheet, the start time turns around the centre of the
map. On the torus, it forms bands that twist across the map, and one
grey unit holds no
window.](structures_files/figure-html/demand-hours-1.png)

The mean demand of the prototypes shows how they lay the level of the
windows.

``` r

demands <- lapply(window_maps, function(map) rowMeans(map$prototypes))
demand_maps <- lapply(names(window_maps), function(name) {
  autoplot(window_maps[[name]]$model$grid, fill = demands[[name]]) +
    ggtitle(name)
})
wrap_plots(share_scales(demand_maps), ncol = 1, guides = "collect") &
  labs(fill = "mean demand\n(GW)")
```

![The same three grids, whose cells are coloured by the mean demand of
their prototypes, from dark blue (1.3 gigawatts) to yellow (2.2
gigawatts). On the cylinder, the demand decreases from the top row,
about 2 gigawatts, to the bottom row, about 1.3, and is about constant
along the rows. On the sheet, the demand is lowest in the top left
corner and highest on the right edge. On the torus, it is highest on the
left and right edges and lowest in the middle of the
map.](structures_files/figure-html/demand-levels-1.png)

The cylinder lays the time of the day around its rows, one turn from the
left edge to the right one, and the level down its columns, from the
highest demand on the top row to the lowest on the bottom row: its
neighbouring units hold windows close in both time and level. The sheet
must curl the time of the day around a point. The torus wraps in two
directions, whereas the windows have a single cycle: it folds their
level, highest on both its left and right edges, which are glued.

The prototypes of the cylinder, drawn as curves, show the windows turn
around it: from one unit to the next along a row, the curve shifts by
about two hours, and a turn of the cylinder brings it back.

``` r

autoplot(window_maps$cylinder, type = "prototypes", global_scale = TRUE)
```

![The hexagonal cylinder of 12 by 6 units, with the prototype of each
unit drawn in its cell as a curve over 24 hours. Along each row, the
curves have about the same shape, shifted a little from one cell to the
next, so that their peaks and troughs move across the cells. The curves
of the top row have the largest swings; those of the bottom row are the
flattest.](structures_files/figure-html/demand-window-curves-1.png)

Drawn as dials, from their first half-hour at the top, the prototypes of
the cylinder show the same turn: the dial of a window that starts later
is a rotation of the dial of an earlier one. Along each row of the
cylinder, the dials turn a full turn, and their size, the level of the
windows, decreases from the top row to the bottom one.

``` r

autoplot(window_maps$cylinder,
  type = "prototypes", glyph = "stars", global_scale = TRUE,
  clock = TRUE
)
```

![The same cylinder, with the prototype of each unit drawn as a dial, a
closed curve whose distance to the centre of the cell gives the demand
at each half-hour of the window. The dials are large and round on the
top row and small on the bottom row. Their dents and bulges turn from
one cell to the next along each
row.](structures_files/figure-html/demand-window-stars-1.png)

Bar glyphs (`glyph = "bars"`) draw the half-hours as bars, which read as
the parallel coordinates; their colours, one per variable, cannot be
told apart beyond 12 variables, and are then drawn without a legend.

The demand has other cycles than the time of the day, but they are not
cycles of these windows or of the daily curves: the seasons come back
along the same path, as above, and the working days, the Saturdays and
the Sundays differ by their level and their shape, without a loop.

## Spheres

[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md)
lays the units on a sphere, at the vertices of a geodesic grid: the
faces of an icosahedron divided into triangles, each edge into
`subdivisions` segments, projected onto the sphere. Its \\10 f^2 + 2\\
units, for \\f\\ subdivisions, have six neighbours each, except twelve
of them, which have five. A sphere has no border, as a torus, but it is
the most regular grid on a closed surface. Its distances are those of
the great circles, scaled so that neighbours are at distance 1 on
average.

On directions in space, points spread over a sphere, a sheet must fold
or tear, and a torus too. A sphere of 92 units (3 subdivisions) is
compared with a sheet and a torus of 96 units.

``` r

set.seed(4)
points <- matrix(rnorm(3000), ncol = 3)
directions <- points / sqrt(rowSums(points^2))
colnames(directions) <- c("x", "y", "z")
on_sheet <- fit(
  som_model(som_grid(12, 8, topology = "hexagonal")), directions
)
on_torus <- fit(
  som_model(som_grid(12, 8, topology = "hexagonal", wrap = "both")),
  directions
)
on_sphere <- fit(som_model(som_sphere(3)), directions)
rbind(
  sheet = glance(on_sheet)[errors], torus = glance(on_torus)[errors],
  sphere = glance(on_sphere)[errors]
)
#>        quantisation_error topographic_error kaski_lagus_error
#> sheet          0.01814006             0.092         0.6449894
#> torus          0.02013787             0.181         0.6103715
#> sphere         0.01781505             0.000         0.4812797
```

The sphere has the smallest errors, and no topographic error: the
neighbours of each unit hold the neighbouring directions. The full
u-matrices of the three maps show the folds of the others, on the same
scale and the same width (the sphere is drawn as described below):

``` r

direction_maps <- list(sheet = on_sheet, torus = on_torus, sphere = on_sphere)
direction_plots <- lapply(names(direction_maps), function(name) {
  autoplot(direction_maps[[name]], type = "u_matrix", form = "full") +
    ggtitle(name)
})
wrap_plots(share_scales(direction_plots), nrow = 1, guides = "collect") &
  theme(legend.position = "bottom")
```

![The full u-matrices of the sheet, the torus and the sphere fitted to
directions in space, side by side, small cells coloured from dark purple
(small distances) to yellow (large distances) on a common scale. The
sheet and the sphere are dark and uniform. The torus has lines of green
cells, larger distances, across the map, and a yellow cell on the
right.](structures_files/figure-html/directions-u-matrices-1.png)

The torus folds the sphere along lines of larger distances, where
neighbouring units hold directions far apart, hence its topographic
error. The sheet is regular inside: it wraps the sphere, its border
gathering the directions farthest from the one that its middle faces,
which neighbour each other in the data but lie on opposite edges of the
sheet.

The displays draw the sphere on a map of the world, cut along a
meridian, with the Equal Earth projection, which keeps the areas: the
cells are hexagons, and twelve pentagons, and the cells of the poles are
bands along the top and the bottom of the map. The cells on the meridian
of the cut jut out of the map, and their neighbours are on the other
edge.

``` r

autoplot(on_sphere, type = "components") +
  theme(
    strip.text = element_text(margin = margin(4, 4, 4, 4)),
    legend.position = "bottom"
  )
```

![Three maps of the sphere of 92 units, drawn with the Equal Earth
projection, one per coordinate x, y and z, whose cells are coloured from
dark blue (the minimum) to yellow (the maximum). Each coordinate is
highest in one region of the sphere and lowest in the opposite one: x is
highest at the top right and lowest at the bottom left, y lowest in the
middle and highest on the left and right edges, z highest at the top
left and lowest below the centre, on the
right.](structures_files/figure-html/directions-planes-1.png)

Each coordinate has a single maximum and a single minimum, at opposite
points of the sphere, as a coordinate of the points of a globe: the
sphere of the map lies on the sphere of the data.
[`with_projection()`](https://fabrice-rossi.github.io/yasomi/reference/with_projection.md)
changes the centre of the map, for instance to show a region cut by the
edge, or the projection, given as a PROJ string when the sf package is
installed (`"+proj=moll"`, Mollweide’s projection, `"+proj=robin"`,
Robinson’s, …). The positions of the units on the sphere are in the
`sphere` component of the grid: they give the longitude and the latitude
of a unit, here the one whose prototype has the largest `z`.

``` r

grid <- on_sphere$model$grid
top <- grid$sphere[which.max(on_sphere$prototypes[, "z"]), ]
centre <- c(atan2(top[2], top[1]), asin(top[3])) * 180 / pi
centred <- with_projection(on_sphere, centre = centre)
autoplot(centred, type = "components", variables = "z")
```

![The map of the sphere centred on the unit whose prototype has the
largest z, its cells coloured by z from dark blue (the minimum) to
yellow (the maximum). The coordinate is highest in the middle of the map
and decreases in rings around it, down to its minimum on the left and
right edges, where the darkest cells are, most of them on the
right.](structures_files/figure-html/directions-centred-1.png)

The coordinate decreases in rings around the centre of the map, and its
minimum lies at the opposite point of the sphere, split between the left
and right edges. The 3D displays of `som_plotly(type = "surface")` and
[`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md)
avoid the cut: they draw the u-matrix of a sphere on a globe, which
turns with the mouse.

The directions above are spread uniformly, without clusters. On
directions grouped around the four vertices of a regular tetrahedron,
the gradient field of the map points towards the centres of the clusters
(see
[`vignette("clustering", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md)).

``` r

set.seed(5)
vertices <- rbind(c(1, 1, 1), c(1, -1, -1), c(-1, 1, -1), c(-1, -1, 1)) /
  sqrt(3)
points <- vertices[rep(1:4, each = 250), ] +
  matrix(rnorm(3000, sd = 0.3), ncol = 3)
clustered <- points / sqrt(rowSums(points^2))
colnames(clustered) <- c("x", "y", "z")
on_clusters <- fit(som_model(som_sphere(3)), clustered)
autoplot(super_cluster(on_clusters, k = 4), type = "gradient")
```

![The gradient field of a sphere of 92 units fitted to directions
grouped around the four vertices of a tetrahedron, drawn with the Equal
Earth projection: one black arrow per unit over the mean u-matrix in
shades of grey, and the borders of four super-clusters in black. The
arrows converge on four light regions: one at the top of the map, around
the unit of the north pole, drawn as a white dot, two side by side in
the middle, and one split between the left and right edges. The borders
run along the darker walls between
them.](structures_files/figure-html/directions-gradient-1.png)

The vectors are tangent to the sphere. A sphere has no east and no north
defined everywhere, and the field of a unit averages the contrasts in
six directions rather than along two axes, so that it does not depend on
a frame (see
[`?gradient_field`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md)).
The units of the two poles of the map have a white dot instead of an
arrow: every direction leaves a pole along a meridian, which the band of
the pole stretches into a line.

## Large spheres and tori

The maps above have fewer units than observations: each unit stands for
a group of observations. *Emergent* maps have as many units as
observations or more (see
[`vignette("large-maps", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/large-maps.md)):
the empty units interpolate between their neighbours, and the u-matrix
becomes a landscape whose valleys are the clusters and whose ridges, of
empty units, separate them. Such maps are usually closed, a torus or a
sphere: the units of the border of a sheet have fewer neighbours, which
pull their prototypes less towards the centre of the data.

On the directions grouped around the vertices of a tetrahedron, a sphere
of 1002 units (10 subdivisions) and a torus of 40 by 26 units are
trained down to a final radius of 1, which smooths their prototypes (see
the section “The final radius” of the large maps vignette).
[`with_shift()`](https://fabrice-rossi.github.io/yasomi/reference/with_shift.md)
moves the units of the torus so that its edges follow ridges of its
u-matrix.

``` r

large_sphere <- fit(som_model(som_sphere(10), min_radius = 1), clustered)
large_torus <- with_shift(fit(
  som_model(
    som_grid(40, 26, topology = "hexagonal", wrap = "both"),
    min_radius = 1
  ),
  clustered
))
columns <- c("units", "empty_units", errors)
rbind(
  small_sphere = glance(on_clusters)[columns],
  large_sphere = glance(large_sphere)[columns],
  large_torus = glance(large_torus)[columns]
)
#>              units empty_units quantisation_error topographic_error
#> small_sphere    92           2       0.0104069237             0.011
#> large_sphere  1002         355       0.0007670021             0.018
#> large_torus   1040         376       0.0010114920             0.021
#>              kaski_lagus_error
#> small_sphere        0.34708026
#> large_sphere        0.09275743
#> large_torus         0.09486878
```

More than a third of the units of the large maps are empty. Their
quantisation errors are more than ten times smaller than that of the
sphere of 92 units, and their errors of Kaski and Lagus more than three
times; their topographic errors are a little higher, about 2% instead of
1%. The smooth u-matrix shows the landscape, with the borders of four
super-clusters of Ward’s criterion (see
[`vignette("clustering", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md)).

``` r

large_clusters <- rep(1:4, each = 250)
sphere_groups <- super_cluster(large_sphere, k = 4)
autoplot(sphere_groups, type = "u_matrix", form = "smooth")
```

![The smooth u-matrix of a sphere of 1002 units fitted to directions
grouped around the four vertices of a tetrahedron, drawn with the Equal
Earth projection and coloured from dark purple (low distances) to yellow
(high distances), with the borders of four super-clusters in black. Four
dark valleys are separated by green and yellow ridges, along which the
borders run: an arc across the top of the map closes the valley of the
north, from the left edge to the right edge; a ridge goes down from the
middle of the arc to the bottom, between two valleys, and two others go
down from the arc near the left and right edges, the fourth valley lying
between them and the edges, split by the cut of the
map.](structures_files/figure-html/large-sphere-1.png)

``` r

table(
  super_cluster = sphere_groups$cluster[large_sphere$unit],
  vertex = large_clusters
)
#>              vertex
#> super_cluster   1   2   3   4
#>             1   2   3 249   0
#>             2   0   6   0 250
#>             3   3 241   1   0
#>             4 245   0   0   0
```

``` r

torus_groups <- super_cluster(large_torus, k = 4)
autoplot(torus_groups, type = "u_matrix", form = "smooth")
```

![The smooth u-matrix of a torus of 40 by 26 units fitted to the same
directions, coloured from dark purple to yellow, with the borders of
four super-clusters in black. Four dark valleys of different shapes are
separated by ridges, along which the borders run; the highest ridge, in
yellow, runs across the middle of the map from the centre left up to the
right, and the valleys continue across the edges of the
map.](structures_files/figure-html/large-torus-1.png)

``` r

table(
  super_cluster = torus_groups$cluster[large_torus$unit],
  vertex = large_clusters
)
#>              vertex
#> super_cluster   1   2   3   4
#>             1 247   0   0   1
#>             2   2 246   1   0
#>             3   0   1   0 249
#>             4   1   3 249   0
```

On both maps, each valley holds the directions of one vertex, and the
borders of the super-clusters run along the ridges: each super-cluster
gathers the directions of one vertex, but for a few of them. The errors
of the sphere are a little lower than those of the torus. The displays
cut a torus along two lines, and a sphere along a single meridian; the
3D displays of a sphere show it whole, on a globe: those of
`som_plotly(type = "surface")` and
[`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md).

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
the line. The GDP per capita and the internet use decrease from about 1
on the first units to about -2 on the last one; the fertility is between
-0.9 and 0.1 on the first ten units, and increases to 2.2 on the last
one; the forest area oscillates between -1.3 and 1.7 without
trend.](structures_files/figure-html/line-profiles-1.png)

The GDP per capita and the internet use decrease along the line, and the
fertility increases in its second half. The forest area does not follow
the development of the countries, and oscillates from unit to unit: a
line has a single direction, which follows the main direction of the
data, and it zigzags across the other directions. Its topographic error
is therefore large, 0.29 here: a line suits data spread along a single
main direction, or the purpose of ordering them.

[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md)
fits such a line to code the observations by colours, so that close
observations have close colours (Vesanto, 2002): the colours link the
observations across several displays of the data.

## Rings

A single row or column that wraps is a ring, for cyclic data. On points
spread around a circle, a line must break the circle somewhere: its two
ends are close in the data, but far apart on the line. A ring closes the
circle.

``` r

set.seed(3)
angle <- runif(500, 0, 2 * pi)
circle <- cbind(x = cos(angle), y = sin(angle)) * (1 + rnorm(500, sd = 0.05))
open <- fit(som_model(som_grid(20, 1)), circle)
closed <- fit(som_model(som_grid(20, 1, wrap = "horizontal")), circle)
rbind(line = glance(open)[errors], ring = glance(closed)[errors])
#>      quantisation_error topographic_error kaski_lagus_error
#> line        0.009642597             0.028         0.5425773
#> ring        0.009453913             0.000         0.3949087
```

``` r

show_maps(list(line = open, ring = closed))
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
- A cylinder suits data with one periodic component, such as the time of
  the day, spread along another direction.
- A torus suits data with two periodic components, and large maps, whose
  borders would distort the distances between the prototypes; on a small
  map of data without periodic components, it folds them.
- A cycle of the phenomenon is not always a cycle of the data: the
  seasons come back, but the daily curves of the electricity demand come
  back along the same path, and suit a sheet.
- A line orders the observations along their main direction: it gives a
  seriation of the observations, or a colour code.
- A ring suits cyclic data, such as directions in a plane, or the times
  of a day or of a year.
- A sphere suits directions in space, and large maps without borders: it
  is more regular than a torus, every unit having the same number of
  neighbours but twelve, and its displays cut it along a single line.

The organisation of a map shows whether its structure suits the data. It
is measured by the topographic error and the error of Kaski and Lagus:
compare the measures of maps of several structures with as many units.

## References

Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition, Springer Series
in Information Sciences 30, Springer.

Vesanto, J. (2002) *Data Exploration Process Based on the
Self-Organizing Map*, PhD thesis, Helsinki University of Technology,
Espoo (Finland), Acta Polytechnica Scandinavica, Mathematics and
Computing Series No. 115.
