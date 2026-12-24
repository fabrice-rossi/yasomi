# Interactive displays

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
draws the displays of a self-organising map as ggplot2 figures (see
[`vignette("yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md)).
[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
draws the same displays, with the same arguments, as interactive
[plotly](https://plotly.com/r/) figures: they can be zoomed and panned,
and their tooltips describe the units under the pointer, with the names
of their observations, the values of their prototype, their group and
the value displayed. On a touch screen, a tap shows the tooltip of a
unit (a tap on the tooltip hides it), a swipe over a figure scrolls the
page and two fingers zoom and move it; on a phone held upright, the
legends go below the maps, which take the whole width (see the section
“Touch screens” of
[`?som_plotly`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)).
It also draws the u-matrix as a landscape in three dimensions, which
[`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md)
draws with rgl too.
[`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)
draws the displays of
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
with ggiraph, lighter but simpler (see the section “Displays with
ggiraph”). Both draw the displays of a generative topographic mapping
too (see the last section).

plotly and rgl are suggested by yasomi, not required. Each page that
holds such a figure carries plotly.js, a script of several megabytes:
the interactive displays are therefore shown in this article of the
website, and not in the vignettes of the package.

``` r

library(yasomi)
```

The map is fitted to the complete World Bank indicators of the
`countries` data, prepared as in
[`vignette("yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md),
on a grid of 12 x 9 units with a final radius of 1. The prototypes are
grouped into five super-clusters (see
[`vignette("clustering")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md)):

``` r

indicators <- names(countries)[8:26]
complete <- countries[complete.cases(countries[indicators]), ]
skewed <- c("gdp_per_capita", "co2_per_capita", "trade", "infant_mortality")
complete[skewed] <- log(complete[skewed])
X <- scale(complete[indicators])
rownames(X) <- complete$country
grid <- som_grid(12, 9, topology = "hexagonal")
map <- fit(som_model(grid, min_radius = 1), X)
clusters <- super_cluster(map, k = 5)
super <- clusters$cluster
```

## Displays on the grid

The hit map, filled by the super-clusters, with the borders between
them. A click on a super-cluster in the legend hides its units, a double
click shows them alone. The tooltip of a unit names its first countries
and gives its super-cluster, and draws its prototype as a star: each
indicator on an axis, from the smallest value of the prototypes at the
centre to the largest at the end, the dashed polygon being the mean of
the prototypes:

``` r

som_plotly(map, fill = factor(super), borders = super)
```

The `tooltip` argument chooses the parts of the tooltips: here the
values of the first eight indicators of the prototypes instead of the
stars, and no names (`tooltip = NULL` keeps the index and the number of
countries of the units only):

``` r

som_plotly(map,
  fill = factor(super), borders = super,
  tooltip = c("group", "value", "prototype")
)
```

The u-matrix, with the same borders, shows the distances between
neighbouring prototypes (see
[`vignette("quality")`](https://fabrice-rossi.github.io/yasomi/articles/quality.md)):
they are small in the dark cells of the left half of the map, where most
countries of Europe and Central Asia lie, and larger in the lighter
cells of the right half. Its tooltips add the mean distance of each unit
to its neighbours, and draw the prototypes here as larger profiles over
parallel axes (`glyph` chooses the glyphs of the tooltips as those of
the prototypes in
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html):
stars, lines or bars, and `glyph_size` their width in pixels). The
`"data"` part of `tooltip` draws the countries of each unit behind its
profile, lighter, to show how much they spread around it:

``` r

som_plotly(map,
  type = "u_matrix", borders = super, glyph = "lines", glyph_size = 200,
  tooltip = c("observations", "group", "value", "glyph", "data")
)
```

The component planes show one indicator at a time, chosen in the menu at
the top left, each on its own colour scale (or on a scale common to all
of them with `common_scale = TRUE`); the stars of the tooltips highlight
the indicator shown:

``` r

som_plotly(map, type = "components")
```

The names of the countries are written in the cells of their units. They
are small, but they can be read by zooming on a part of the map (drag a
rectangle, and double click to come back; on a phone or a tablet, spread
two fingers on the map, and double tap):

``` r

som_plotly(map, type = "labels", borders = super)
```

The glyphs of the prototypes, by default profiles over the indicators,
are drawn in the cells, and the tooltips draw the glyph of each unit
larger. The buttons above the map, on the right, switch them to stars or
bars, and the tooltips follow. The menu on the left highlights an
indicator in every glyph, to compare it between the units: the profiles
are dimmed, a segment from their bottom marks the value of the
indicator, and the tooltips give it. With a mouse, moving the pointer
down the open list shows each indicator in turn; on a phone or a tablet,
the menu is a selection list above the map:

``` r

som_plotly(map, type = "prototypes", borders = super)
```

The glyphs of the data show the countries, or other values of them, here
the counts of their regions in each unit, which the tooltips list and
draw, as bars, or as profiles or stars chosen by the buttons. Hovering a
region in the legend dims the bars of the others, and a click keeps it
highlighted until a second click:

``` r

som_plotly(map, type = "data", values = complete$region, borders = super)
```

## The number of super-clusters

[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
also draws the super-clusters of
[`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md),
as [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
does: the cells of the hit map are coloured by super-cluster, and the
tooltip of each unit gives its super-cluster. With several numbers of
super-clusters in `k`, a slider below the map switches between the
partitions of the tree of the super-clusters, which are nested: moving
it by one step splits a super-cluster in two, or merges two, and leaves
the others as they are. The borders, the colours and the tooltips follow
the slider, which starts at the five super-clusters of `clusters`. The
colours convey the proximity of the super-clusters: close super-clusters
have close hues, and a super-cluster keeps its colour until it is split,
its two parts taking hues on either side of its own:

``` r

som_plotly(clusters, k = 2:8)
```

On the u-matrix, the slider compares the borders of each partition with
the ridges of the distances between the prototypes:

``` r

som_plotly(clusters, type = "u_matrix", k = 2:8)
```

## Rings, cylinders and tori

The edges of the drawing of a map that wraps (see
[`vignette("structures")`](https://fabrice-rossi.github.io/yasomi/articles/structures.md))
cut it at an arbitrary place: a group of units may be split between
them.
[`with_shift()`](https://fabrice-rossi.github.io/yasomi/reference/with_shift.md)
moves the cut before the figure is drawn, by default along the highest
ridges of the u-matrix. In the figures of
[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md),
the first of two buttons on the right of the toolbar turns a rotation
mode on, in which dragging the map, with the mouse or a finger, moves
its units around the directions in which it wraps, by whole columns and
rows; the second one takes the map back. The cells, the borders of the
groups, the glyphs and the tooltips follow their units. Here the full
u-matrix of a torus of 16 x 12 units, with its super-clusters, drawn
from the cut of
[`with_shift()`](https://fabrice-rossi.github.io/yasomi/reference/with_shift.md):

``` r

torus <- fit(
  som_model(
    som_grid(16, 12, topology = "hexagonal", wrap = "both"),
    min_radius = 1
  ),
  X
)
torus_super <- super_cluster(torus, k = 5)$cluster
som_plotly(
  with_shift(torus),
  type = "u_matrix", form = "full", borders = torus_super
)
```

## The u-matrix as a landscape

The `"surface"` display raises the smooth u-matrix into a landscape: the
groups of similar units lie in valleys, and ridges separate them, in the
spirit of the topographic maps of Thrun et al. (2016). It is coloured as
the u-matrix of
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
with contour lines at the levels of the bands of its smooth form (when
the countries are coloured by numbers, which take the same colours, the
landscape is grey). The countries are points on the surface, spread
around their units, here coloured by their region; their tooltips draw
the prototypes of their units. The landscape turns with the mouse, and
the legend hides or shows the regions:

``` r

som_plotly(map, type = "surface", values = complete$region)
```

## The landscape with rgl

[`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md)
draws the same landscape with [rgl](https://dmurdoch.github.io/rgl/), in
a scene that turns with the mouse in a window of R, and that can be
saved as an image
([`rgl::snapshot3d()`](https://dmurdoch.github.io/rgl/dev/reference/snapshot.html))
or embedded in a page, here by
[`rgl::rglwidget()`](https://dmurdoch.github.io/rgl/dev/reference/rglwidget.html).
`relief` sets the height of the ridges.

In a page, rgl draws its scenes at one pixel per pixel of the page,
while the screens of high density have two or more, as those of most
laptops and phones. There, the scenes below and the labels of their
legend are less sharp than in a window of R. The landscape of plotly
above is drawn at the density of the screen.

``` r

som_rgl(map, values = complete$region)
rgl::rglwidget()
```

The landscape can also be printed in three dimensions: `base` raises
walls from its edges down to a flat bottom, and
[`rgl::writeSTL()`](https://dmurdoch.github.io/rgl/dev/reference/readSTL.html)
exports this closed solid in the STL format read by the software of 3D
printers. The countries are left out, as they would print as small
bumps, and so are the contour lines, which would print as thin ridges:

``` r

som_rgl(map, observations = FALSE, contours = FALSE, base = 0.05)
rgl::rglwidget()
```

``` r

file <- tempfile(fileext = ".stl")
rgl::writeSTL(file)
```

## The globe of a sphere

On a sphere (see
[`vignette("structures")`](https://fabrice-rossi.github.io/yasomi/articles/structures.md)),
the landscape is a globe: the u-matrix of the units is smoothed over the
sphere, and the globe turns with the mouse, without the cut of the map
of the world drawn by the other displays. Its centre faces the viewer,
its north upwards, as on that map. On a sphere of 92 units, the
countries of Sub-Saharan Africa face the viewer, those of Latin America
and the Caribbean are on their left, those of the Middle East and North
Africa on their right, and those of Europe and Central Asia on the far
side of the globe:

``` r

on_sphere <- fit(som_model(som_sphere(3)), X)
som_plotly(on_sphere, type = "surface", values = complete$region)
```

The globe has no relief:
[`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md)
can raise its ridges, `relief` times its radius on the highest one.

``` r

som_rgl(on_sphere, values = complete$region, relief = 0.2)
rgl::rglwidget()
```

## The torus in space

On a cylinder or a torus, the landscape is rolled: a cylinder into a
tube, a torus into a ring torus, coloured by the u-matrix smoothed
across the edges of the flat displays, which disappear. The torus of 16
x 12 units of the section “Rings, cylinders and tori” goes around its
central circle along its rows, around its tube along its columns; the
centre of its flat displays faces the viewer. A flat torus cannot be
drawn in space without distortion: the inner side of the ring is
compressed and its outer side stretched, unlike a tube, which keeps the
distances of a cylinder.

``` r

som_plotly(torus, type = "surface", values = complete$region)
```

## Projection and scaling

The multidimensional scaling of the prototypes places them by their
distances, with the tooltips of their units. The projection of the map
on the first principal plane of the data (`type = "projection"`) has
them too, and the name and unit of each country on its observations.

``` r

som_plotly(map, type = "mds", fill = factor(super))
```

The training of the map (`type = "training"`) is converted from its
ggplot2 version by
[`plotly::ggplotly()`](https://rdrr.io/pkg/plotly/man/ggplotly.html).

## The training replayed

A map fitted with `keep_history = TRUE` keeps the prototypes of each
assignment, which `animate = TRUE` replays on its projection. The
training is deterministic: the map is the same as above. The slider
below the plot chooses the assignment and writes its radius; “Play”
replays the training from its start. The map starts from the principal
plane of the data, contracts towards their centre under the large
initial radius, then unfolds as the radius decreases (see
[`vignette("quality")`](https://fabrice-rossi.github.io/yasomi/articles/quality.md)).

``` r

trained <- fit(som_model(grid, min_radius = 1), X, keep_history = TRUE)
som_plotly(trained, type = "projection", animate = TRUE)
```

## Interpreting the map

[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
also draws the displays of the tools of
[`vignette("interpretation")`](https://fabrice-rossi.github.io/yasomi/articles/interpretation.md).
The labels of the description of the super-clusters are written on the
map; the tooltip of a unit draws the test values of all the indicators
in its super-cluster, red above the mean and blue below, pale within the
threshold of the labels (the dashed lines):

``` r

description <- describe_units(map, clusters = clusters)
som_plotly(description, n = 3)
```

The tooltips of the heat map give the mean of each indicator in each
super-cluster and over all the countries, the test value and its
p-value:

``` r

som_plotly(description, type = "heatmap")
```

A graph between the countries is projected onto the super-clusters. Its
edges go here from each country to the three whose capitals are the
closest; the tooltips of the vertices give their edges, and those at the
middle of the edges their weights:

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
som_plotly(project_graph(map, edges, clusters))
```

The tooltips of the importance of the indicators give both measures,
with their standard deviations:

``` r

set.seed(2)
som_plotly(variable_importance(map))
```

## Linked views

`link` links the map with other views of the countries in the same page,
through [crosstalk](https://rstudio.github.io/crosstalk/) and without a
server: other plotly figures, tables of DT, maps of leaflet. The views
share a
[`crosstalk::SharedData`](https://rdrr.io/pkg/crosstalk/man/SharedData.html)
object, here the complete countries identified by their names:

``` r

shared <- crosstalk::SharedData$new(complete,
  key = ~country, group = "countries"
)
```

Selecting units of the map with the box or the lasso of its toolbar
selects their countries on the world map below; on a touch screen, a tap
on a unit adds its countries to the selection, or removes them. The
countries selected, in any view, are marked by red dots, and the box
disappears once the selection is made. A double click (or a double tap)
on the map clears the selection, as does the eraser of its toolbar
(“Clear the selection”). The menu below the map selects the countries of
a whole super-cluster, among those of the number chosen with the slider,
and its item “no group” clears the selection too:

``` r

som_plotly(clusters, k = 2:8, link = shared)
```

Conversely, the countries selected on the world map are marked by red
dots in their units. Its markers are not faded outside the box of a
selection (`unselected`), which would otherwise stay faded when the
selection changes in another view:

``` r

plotly::plot_geo(shared,
  lon = ~longitude, lat = ~latitude, text = ~country, hoverinfo = "text"
) |>
  plotly::add_markers(
    color = I("#595959"), unselected = list(marker = list(opacity = 1))
  ) |>
  plotly::highlight(
    on = "plotly_selected", off = "plotly_deselect",
    selected = plotly::attrs_selected(marker = list(color = "#D62728"))
  ) |>
  plotly::layout(geo = list(
    projection = list(type = "natural earth"), showcountries = TRUE
  ))
#> Warning in .local(x, ...): No method asJSON S3 class: formula
#> Warning in .local(x, ...): No method asJSON S3 class: formula
#> Warning in .local(x, ...): No method asJSON S3 class: formula
#> Warning in .local(x, ...): No method asJSON S3 class: formula
#> Warning in .local(x, ...): No method asJSON S3 class: formula
```

The landscape of the u-matrix (`type = "surface"`) and the projection
link their points in the same way; in three dimensions, the countries
are selected by a click.

## Describing the selection

The `"selection"` display describes the countries selected in any view
of `shared`: the test values of the variables in the selected countries
against all of them, as
[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
computes them for a unit or a super-cluster (see
[`vignette("interpretation")`](https://fabrice-rossi.github.io/yasomi/articles/interpretation.md)),
sorted, with dashed lines at -2 and 2. Its `values` are here the
indicators, in the units of the training, and the region and the income
group of the countries, whose levels are over- or under-represented in
the selection. It is a figure of its own, placed next to a map here,
which describes the countries selected on the map, by the menu of the
groups or on the world map above:

``` r

described <- complete[c(indicators, "region", "income")]
htmltools::div(
  style = "display: flex; flex-wrap: wrap; gap: 1em;",
  htmltools::div(
    style = "flex: 1 1 360px; min-width: 0;",
    som_plotly(clusters, link = shared)
  ),
  htmltools::div(
    style = "flex: 1 1 360px; min-width: 0;",
    som_plotly(map, type = "selection", link = shared, values = described)
  )
)
```

## Groups defined by hand

`edit_groups = TRUE` adds an editor of groups of units on the left of
the map, which runs in the page: groups made by hand, to correct
super-clusters or to delimit regions of the map. With super-clusters,
the editor starts from those of the slider, and starts again from those
of another number when the slider moves. Units can be selected with the
box or the lasso, or tapped on a touch screen. The selected units make a
new group (“New group”), join the group checked in the list (“Add to”)
or leave their groups (“Remove”); “Merge” and “Delete” act on the groups
checked, whose names and colours the list changes, and “Reset” goes back
to the super-clusters. The borders, the markers of the groups, the
tooltips and the menu of the groups follow the changes, and the menu
selects the countries of a group on the world map and describes them in
the figure of the selection above:

``` r

som_plotly(clusters, k = 2:8, link = shared, edit_groups = TRUE)
```

“Copy R code” copies the group of each unit, a vector with `NA` for the
units of no group, which goes back to R as the clusters of
[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
or
[`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)
(where the units of no group form a super-cluster of their own); “CSV”
downloads it as a file:

``` r

edited <- c(1, 1, 1, 2, NA) # the code copied from the editor
describe_units(map, clusters = edited)
autoplot(super_cluster(map, clusters = edited))
```

## Large maps and further changes

The displays on the grid draw the cells filled by a numerical scale as
shapes of the layout, under a single layer of invisible points that
carries the tooltips and the colour bar: a map of 1000 units has as few
traces as a small one, where `plotly::ggplotly(autoplot(...))` would
make a trace per cell. The figures are plotly objects, which the
functions of plotly change further:

``` r

som_plotly(map, type = "u_matrix", form = "smooth") |>
  plotly::layout(title = "Smooth u-matrix of the countries")
```

## Displays with ggiraph

[`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)
draws the displays of
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html) as
interactive figures of [ggiraph](https://davidgohel.github.io/ggiraph/):
the figures of ggplot2 themselves, as SVG images, whose units have the
tooltips of
[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
and are outlined in vermilion when they are hovered or tapped. They keep
the look of
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
are lighter (a page needs a few hundred kilobytes of scripts) and work
with a finger as with a mouse: a tap shows the tooltip of a unit, a
swipe scrolls the page. The first magnifier of their toolbar turns the
zoom on and off: once on, two fingers (or the wheel of the mouse) zoom
the figure and one finger (or a drag) moves it; the second magnifier
resets the view. With `link`, they join the linked views of the page
(see the section “Linked views”): a click or a tap on a unit adds its
countries to the selection, or removes them; the units of the countries
selected in any view, such as the world map above, are veiled and
outlined (with a dashed line when only some of their countries are
selected); the button above the figure clears the selection, and the
menu beside it selects the countries of a super-cluster. With
`edit_groups = TRUE`, they have the editor of the groups of
[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
(see the section “Groups defined by hand”), on the left of the figure or
below it on a phone: a click or a tap on a unit selects it for the
editor, or unselects it, and, after the button “Rectangle”, a drag adds
the units of a rectangle to the selection. They have no slider or
highlight of the variables, which remain with
[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md).
The super-clusters, linked with the other views, with the editor:

``` r

som_girafe(clusters, link = shared, edit_groups = TRUE)
```

The component planes are drawn side by side, as by
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html):
the unit hovered is outlined in every plane, and its tooltip gives the
value of the indicator of the plane.

``` r

som_girafe(map,
  type = "components",
  variables = c("gdp_per_capita", "life_expectancy", "fertility", "internet")
)
```

With `ggplot = TRUE`,
[`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)
returns the ggplot object with its interactive layer, which ggplot2
changes further and patchwork combines with other figures, before
[`ggiraph::girafe()`](https://davidgohel.github.io/ggiraph/reference/girafe.html)
draws them. A unit hovered on the map is outlined on the projection too,
with its countries:

``` r

hits <- som_girafe(clusters,
  tooltip = c("observations", "group"), ggplot = TRUE
)
combined <- patchwork::wrap_plots(
  hits + ggplot2::theme(legend.position = "bottom"),
  som_girafe(map, type = "projection", ggplot = TRUE)
)
ggiraph::girafe(
  ggobj = combined, options = som_girafe_options(),
  width_svg = 10, height_svg = 5
)
```

The planes can also summarise other variables of the countries, unit by
unit: `planes` chooses them by a formula, evaluated on the countries of
each unit in `data` (see
[`?autoplot.som_fit`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)).
Here are the main region of each unit, the income groups of its
countries and the logarithm of its total population, from a copy of the
data whose levels are shortened. A cell of the main region is sized by
the share of that region, and the tooltips give it; those of the bars
give the counts of each income group. Planes of several kinds are plots
combined by patchwork: `ggplot = TRUE` returns the combination, and `&`
puts their legends below them.

``` r

short <- countries[complete.cases(countries[indicators]), ]
levels(short$region) <- c(
  "East Asia & Pacific", "Europe & Central Asia", "Latin America",
  "Middle East", "North America", "South Asia", "Sub-Saharan Africa"
)
levels(short$income) <- c("low", "lower middle", "upper middle", "high")
planes <- som_girafe(map,
  type = "components",
  planes = ~ main(region) + bars(income) + log10(sum(population)),
  data = short, ggplot = TRUE
)
below <- ggplot2::theme(legend.position = "bottom", legend.box = "vertical")
ggiraph::girafe(
  ggobj = planes & below, options = som_girafe_options(),
  width_svg = 10, height_svg = 4.5
)
```

A map fitted with factors, by the formula interface of
[`fit()`](https://generics.r-lib.org/reference/fit.html) (see
[`vignette("mixed-data")`](https://fabrice-rossi.github.io/yasomi/articles/mixed-data.md)),
has one plane per variable. A factor is drawn from the proportions of
its levels in the prototypes: by bars up to six levels, by its main
level beyond, and the tooltips give these proportions. The map below is
fitted to two indicators, the region and the income group. The planes of
the indicators show the prototypes as the map holds them, standardised
by `scaling = "unit_variance"`.

``` r

mixed <- fit(
  som_model(grid, min_radius = 1, scaling = "unit_variance"),
  ~ log(gdp_per_capita) + fertility + region + income,
  data = short
)
components <- som_girafe(mixed, type = "components", ggplot = TRUE)
ggiraph::girafe(
  ggobj = components & below, options = som_girafe_options(),
  width_svg = 8, height_svg = 8.5
)
```

The descriptions of the super-clusters have the tooltips of
[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md);
the units of the super-cluster hovered are outlined:

``` r

som_girafe(description, n = 3)
```

## Generative topographic mapping

[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
and
[`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)
also draw the displays of a generative topographic mapping (see
[`vignette("gtm")`](https://fabrice-rossi.github.io/yasomi/articles/gtm.md)),
its own rather than those of the self-organising map. A GTM of the same
countries, whose latent grid is finer than the grid of the map:

``` r

gtm <- fit(gtm_model(som_grid(24, 18, topology = "hexagonal")), X)
```

The posterior means of the countries are drawn over the magnification
factors of the mapping. The tooltip of a country gives its unit of
largest responsibility, with the glyph of its prototype. A click on a
country draws its responsibilities on the map, smoothed as in the
`"responsibilities"` display; a second click on it, or a double click,
draws the magnification factors again. The responsibilities of most
countries gather around their posterior mean, but those of Georgia
spread over two regions, and its posterior mean lies between them:

``` r

som_plotly(gtm, colour = complete$income)
```

The component planes show one indicator at a time, chosen in the menu,
and fade where the posterior mass is low. The latent grid is not drawn:
the tooltip of the unit nearest the pointer gives its prototype. Each
plane is a surface of a few thousand points, which the page holds: four
indicators are drawn here.

``` r

planes <- c("gdp_per_capita", "life_expectancy", "fertility", "internet")
som_plotly(gtm, type = "components", variables = planes)
```

The magnification factors of a GTM take the place of the u-matrix in its
landscape: the ridges are the regions that the map stretches, and the
countries lie at their posterior means. The heights and the colours
follow the logarithms of the factors:

``` r

som_plotly(gtm, type = "surface", colour = complete$region)
```

[`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md)
draws the same landscape:

``` r

som_rgl(gtm, values = complete$region)
rgl::rglwidget()
```

The super-clusters of a GTM are drawn by its own displays, here over its
posterior means:

``` r

som_plotly(super_cluster(gtm, k = 4))
```

With ggiraph, the tooltip of a country draws its responsibilities on a
small map of the latent space, a disc on each unit, whose area grows
with the responsibility. A country hovered shows its unit in each
component plane, and a unit hovered in a plane outlines its countries:

``` r

combined <- patchwork::wrap_plots(
  som_girafe(gtm, colour = complete$income, ggplot = TRUE) +
    ggplot2::guides(colour = ggplot2::guide_legend(order = 1, nrow = 2)) +
    ggplot2::theme(legend.position = "bottom", legend.box = "vertical"),
  som_girafe(gtm,
    type = "components", variables = planes, ggplot = TRUE
  )
)
ggiraph::girafe(
  ggobj = combined, options = som_girafe_options(),
  width_svg = 10, height_svg = 5
)
```

## References

Thrun, M. C., Lerch, F., Lötsch, J. and Ultsch, A. (2016) Visualization
and 3D printing of multivariate data of biomarkers, in: *International
Conference in Central Europe on Computer Graphics, Visualization and
Computer Vision (WSCG)*, Plzen.
