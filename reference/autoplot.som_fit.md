# Plot a fitted self-organising map

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
draws one of the classical displays of a fitted self-organising map
(Vesanto, 2002), on the prior structure: the cells of the units (see
[`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md))
or glyphs inside them.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
gives the data drawn by
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
for custom plots.

## Usage

``` r
# S3 method for class 'som_fit'
autoplot(
  object,
  type = c("hits", "u_matrix", "components", "prototypes", "data", "labels",
    "projection", "mds", "training", "smoothed_hits", "p_matrix", "u_star_matrix",
    "gradient", "weights"),
  fill = NULL,
  form = NULL,
  variables = NULL,
  planes = NULL,
  data = NULL,
  common_scale = FALSE,
  order = c("data", "correlation"),
  values = NULL,
  glyph = c("lines", "stars", "bars"),
  global_scale = FALSE,
  clock = FALSE,
  smoothing = 3,
  radius = NULL,
  sigma = NULL,
  neighbourhood = c("gaussian", "linear", "zero_one"),
  borders = NULL,
  ...
)

# S3 method for class 'som_fit'
fortify(
  model,
  data,
  type = c("hits", "u_matrix", "components", "prototypes", "data", "labels",
    "projection", "mds", "training", "smoothed_hits", "p_matrix", "u_star_matrix",
    "gradient", "weights"),
  fill = NULL,
  form = NULL,
  variables = NULL,
  planes = NULL,
  common_scale = FALSE,
  order = c("data", "correlation"),
  values = NULL,
  glyph = c("lines", "stars", "bars"),
  global_scale = FALSE,
  clock = FALSE,
  smoothing = 3,
  radius = NULL,
  sigma = NULL,
  neighbourhood = c("gaussian", "linear", "zero_one"),
  borders = NULL,
  ...
)
```

## Arguments

- object, model:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)).

- type:

  the display (see Details).

- fill:

  for `"hits"` and `"mds"`: `NULL` (default) or the values used to
  colour the cells or the points, one per unit (a numerical vector, a
  factor, or a character or logical vector turned into a factor).

- form:

  for `"u_matrix"`: `NULL` or `"mean"` (default), `"full"`, `"smooth"`
  or `"polygon"` (see
  [`autoplot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md)).
  For `"gradient"`: `NULL` or `"arrows"` (default), `"borderlines"`,
  `"both"` or `"difference"` (see Details). For `"components"`: `NULL`
  (default) or the form of the numerical planes, `"cells"` (default) or
  `"smooth"`, and that of the factors, `"bars"`, `"main"` or `"props"`,
  one of each at most (see Details). For `"weights"`: `NULL` or
  `"history"` (default), or `"bars"`.

- variables:

  for `"components"`: `NULL` (default, all the variables) or the names
  or indices of the variables to display (the variables of the data for
  a map fitted with factors). For `"gradient"`: `NULL` (default, the
  distances between the prototypes), the names or indices of the
  variables of the field, or a list of disjoint groups of them, one
  field per group (see
  [`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md)).

- planes:

  for `"components"`: `NULL` (default) or a one-sided formula of the
  planes to draw, training variables or summaries per unit of the
  variables of `data` (see Details), instead of `variables`, e.g.
  `~ gdp + mean(log(population)) + main(region)`.

- data:

  for `"components"` with `planes`: `NULL` (default, the training data
  kept in a map of vector data) or a data frame with one row per
  training observation, in which the terms of `planes` are evaluated.

- common_scale:

  for `"components"`: whether the values are shown on a common scale
  rather than rescaled variable by variable (default).

- order:

  for `"components"`: the order of the planes, `"data"` (default: the
  order of the variables, or of `variables`) or `"correlation"` (see
  Details).

- values:

  for `"prototypes"`: `NULL` (default, the prototypes) or a matrix or a
  data frame of numbers with one row per unit. For `"hits"`,
  `"u_matrix"`, `"components"`, `"smoothed_hits"`, `"p_matrix"` and
  `"u_star_matrix"`: `NULL` (default) or the values of the observations
  drawn over the display (see Details), one per training observation (a
  numerical vector, a factor, or a character or logical vector turned
  into a factor). For `"data"`: `NULL` (default, the observations kept
  in the map) or values with one element or row per training observation
  (see Details). For `"labels"`: `NULL` (default, the names of the
  observations) or the labels, one per training observation.

- glyph:

  for `"prototypes"` and `"data"`: `"lines"`, `"stars"` or `"bars"` (see
  Details).

- global_scale:

  for `"prototypes"` and `"data"`: whether all the values are rescaled
  together rather than variable by variable (the default, except for the
  numbers of observations of the levels of a factor).

- clock:

  for `"prototypes"` and `"data"` with the `"stars"` glyph: whether the
  stars start at the top and turn clockwise, as a clock, rather than on
  the right, turning anticlockwise (default).

- smoothing:

  for `"smoothed_hits"`: the number of units each observation votes for
  (3 by default, see
  [`smoothed_hits()`](https://fabrice-rossi.github.io/yasomi/reference/smoothed_hits.md)).

- radius:

  for `"p_matrix"` and `"u_star_matrix"`: `NULL` (default, the Pareto
  radius) or the radius of the spheres around the prototypes (see
  [`p_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md)).

- sigma:

  the standard deviation of a Gaussian kernel, in unit spacings. For
  `"gradient"`: `NULL` (default, one sixth of the number of units along
  the shorter side of the map, or of the diameter of a sphere) or the
  width of the kernel of the field (see
  [`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md)).
  For the smooth u-matrix (`"u_matrix"` with `form = "smooth"`): `NULL`
  (default, 0.3) or the width of the kernel that smooths the distances
  between neighbouring prototypes (see
  [`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md));
  a larger value smooths their variations, as on maps with many more
  units than observations.

- neighbourhood:

  for `"gradient"`: the kernel, `"gaussian"` (default), `"linear"` or
  `"zero_one"` (see
  [`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md)).

- borders:

  for the displays on the grid: `NULL` (default) or a group for each
  unit, a vector with one value per unit (see Details).

- ...:

  not used.

## Value

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
returns a data frame (which depends neither on `borders` nor on the
observations drawn over the displays on the grid):

- `"hits"`: the cells of
  [`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md)
  of the non-empty units, scaled, with a `size` column (the number of
  observations) and a `fill` column when `fill` is given;

- `"u_matrix"`: see
  [`fortify.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md);

- `"smoothed_hits"`, `"p_matrix"` and `"u_star_matrix"`: the cells of
  [`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md),
  with the value of their unit in a column `hits`, `density` or
  `distance`, as in
  [`smoothed_hits()`](https://fabrice-rossi.github.io/yasomi/reference/smoothed_hits.md),
  [`p_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md)
  and
  [`u_star_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md);

- `"gradient"`: the vectors of
  [`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md),
  weighted for groups of variables, with a column `length`, their length
  relative to the longest one; for `form = "difference"`, the cells of
  [`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md)
  with the length of the difference of their unit in a column
  `difference`;

- `"components"`: the cells of
  [`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md)
  for each variable, with columns `variable`, `value` and `relative`
  (the value rescaled to \[0, 1\] for the variable); with `planes`, or
  for a map fitted with factors, the polygons of each plane (`variable`,
  the term or the variable), with columns `group` (the polygon), `kind`
  (`"value"`, `"main"` or `"bars"`) and `level` (the level of the main
  level or of the bar), `value` being the proportion of the main level
  or the count (or the proportion in the prototype) of the bar. With
  `form = "smooth"`, the numerical planes are the nodes of their
  surfaces, with columns `x`, `y`, `variable`, `value` and `relative`
  (rescaled over the nodes), `NA` outside the map of a sphere (and
  `unit`, `group` and `level` missing among planes of several kinds);

- `"prototypes"` and `"data"`: one row per point of each glyph, with
  columns `group` (the glyph), `unit`, `variable` and `x` and `y` for
  lines and stars, or `xmin`, `xmax`, `ymin` and `ymax` for bars;

- `"labels"`: one row per label drawn, with columns `label`,
  `observation` (the index of the training observation), `unit`, `x` and
  `y` (the position of the label), and `type` (`"row"` or `"column"`)
  for a contingency table, `"individual"` or `"level"` for a disjunctive
  table;

- `"projection"`: one row per observation and per prototype, with
  columns `kind` (`"observation"` or `"prototype"`), `unit`, `x` and
  `y`;

- `"mds"`: one row per unit, with columns `unit`, `x` and `y` (its
  coordinates), `size` (its number of observations) and `fill` when
  `fill` is given;

- `"training"`: see
  [`fortify.som_training()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_training.md);

- `"weights"`: one row per view and per update of the weights
  (`"history"`, the first row of each view giving its initial weight) or
  per view (`"bars"`, the final weights), with columns `assignment` (the
  assignment before the update, 0 for the start), `view` (the variable,
  group or dissimilarity), `weight` (the weight of the view) and `share`
  (its share of the dispersion).

## Details

The display is chosen by `type`:

- `"hits"` (default): the hit map. Each unit is drawn as a cell whose
  area is proportional to its number of observations, inside the outline
  of the grid; empty units have no cell. `fill` colours the cells, e.g.
  by a clustering of the prototypes. Available for every map.

- `"u_matrix"`: the u-matrix, the mean distance between the prototype of
  each unit and those of its neighbours (see
  [`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)),
  in the form chosen by `form` (see
  [`autoplot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md)).
  Available for every map.

- `"smoothed_hits"`: the smoothed data histogram (see
  [`smoothed_hits()`](https://fabrice-rossi.github.io/yasomi/reference/smoothed_hits.md)),
  each cell coloured by the votes of the observations for their
  `smoothing` closest prototypes: the clusters of the data are islands
  of high values.

- `"p_matrix"`: the P-matrix (see
  [`p_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md)),
  each cell coloured by the density of the data at its prototype, the
  number of observations at distance at most `radius`.

- `"u_star_matrix"`: the U\*-matrix (see
  [`u_star_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md)),
  the u-matrix of the units corrected by the density of the data, which
  reduces the distances inside the clusters.

  These three displays need the training data, kept in the map
  (`keep_data = TRUE` in
  [`fit()`](https://generics.r-lib.org/reference/fit.html)) except for
  dissimilarities (and for the P- and U\*-matrices of dissimilarities,
  the radius); the P- and U\*-matrices are not available for contingency
  and disjunctive tables.

- `"gradient"`: the gradient field of the map (Pölzlbauer et al., 2006,
  see
  [`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md))
  over the mean u-matrix in shades of grey (light for small distances).
  Its kernel has the width `sigma`. With `form = "arrows"` (default),
  one arrow per unit points towards the centre of its cluster, the
  longest arrow being 0.8 units long; with `form = "borderlines"`, the
  arrows draw the borders between the clusters: they are turned by a
  right angle and centred on their units, wider when longer;
  `form = "both"` draws both. With a list of groups of variables in
  `variables`, the fields of the groups are drawn in different colours,
  on the same scale; `form = "difference"` then colours each unit by the
  length of the difference between the vectors of two groups (not
  weighted by their shares of the variables), small where the groups
  induce the same structure. On a sphere, the vectors are drawn by their
  chords on the map (see
  [`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md)),
  the borderlines clipped to the outline of the map, and the units whose
  cells are the bands of the poles have a white dot instead of an arrow
  (their vectors leave the poles along meridians, which the bands
  stretch into lines). `variables` needs a map fitted to vector data.

- `"components"`: the component planes, one facet per variable of the
  prototypes (or per variable of `variables`), each cell coloured by the
  value of the variable in its prototype. As the facets share the fill
  scale, the values are rescaled to \[0, 1\] variable by variable,
  unless `common_scale` is `TRUE` (e.g. for standardised data). With
  `order = "correlation"`, planes that look alike are placed side by
  side (Vesanto, 1999): the planes follow the optimal order of the
  leaves (Bar-Joseph et al., 2001) of the average-linkage tree of the
  distances \\1 - r\\ between them, \\r\\ being the correlation of two
  variables over the prototypes. Maps fitted to vector data only, but
  with `planes`. A map fitted to reduced data (see
  [`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md))
  shows the planes of the original variables, which `variables` names:
  give it when there are many, such as the words of documents.

  With `form = "smooth"`, the numerical planes are smooth surfaces
  rather than cells, as the smooth u-matrix and the planes of a GTM (see
  [`autoplot.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md)):
  the values of the units are interpolated at the nodes of a regular
  grid over the map (ten per unit spacing up to 1000 units, fewer
  beyond) by Gaussian radial basis functions, on overlapping boxes
  blended together (a simplified version of the algorithm of Pouderoux
  et al., 2004), across the edges of a cylinder, a torus or a sphere,
  and leaving out the units without a value (the empty units of a
  summary of `planes`). The surfaces cover the units, and the borders of
  `borders` stop at their edges.

  A map fitted with factors (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)) has one
  plane per variable of the data, and `variables` names these variables.
  The prototypes give the proportions of the levels of a factor around
  each unit, once their scaling is undone: its indicators averaged over
  the neighbourhood. `form` chooses how a factor is drawn, together with
  `"cells"` or `"smooth"` for the numerical planes (e.g.
  `form = c("smooth", "main")`):

  - `"bars"`: bars of the proportions, on a common scale from 0 to 1.
    The default up to six levels: the bars of more levels are too thin.

  - `"main"`: the level of the largest proportion, with the area of its
    cell proportional to this proportion. The default beyond six levels.

  - `"props"`: one plane per level, coloured by its proportion.

  The planes of the factors are plots of their own, combined with those
  of the numerical variables as below.

  `planes`, a one-sided formula, chooses the planes, in its order: each
  term separated by `+` gives one plane or more. A training variable
  shows its prototypes: a column of the prototypes, or a variable of the
  formula of [`fit()`](https://generics.r-lib.org/reference/fit.html), a
  factor being drawn by `form` as above. Any other term is evaluated in
  `data`, one row per training observation (by default the training
  data, in their units and with their factors, for a map that kept
  them), and summarised in each unit with the weights of the map:

  - a term giving one value per observation, such as `log(population)`,
    gives its weighted mean in each unit, or for a factor the bars of
    its counts (as `bars()`) or its main level (as `main()`), as `form`
    chooses (by default bars up to six levels); missing values are left
    out;

  - a term giving a single value, such as `median(gdp)` or `sum(error)`,
    is evaluated on the observations of each unit: `n()` gives the sum
    of their weights (their number without weights) and `.weights` their
    weights, e.g. `weighted.mean(gdp, .weights)`. Such a term can
    summarise a subset of the observations of the unit, such as
    `mean(price[cut == "Ideal"])`: the observations of a unit have
    similar profiles, so that the planes of several subsets compare them
    at an equal profile (see
    [`vignette("interpretation", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/interpretation.md));

  - `main(x)` colours each unit by the level of `x` that weighs most in
    it, its cell sized as in the hit map, its area proportional to the
    proportion of that level; `props(x)` gives one plane per level, its
    proportion in each unit, and `counts(x)` its weighted count;
    `bars(x)` draws the counts of the levels in each unit as bars, on a
    scale common to the units (as the `"data"` display). The frequent
    levels weigh most: with `balanced = TRUE`, e.g.
    `main(x, balanced = TRUE)`, the counts of each level are divided by
    its total, then multiplied by the mean total of the levels, as if
    all the levels had the same weight. A unit then takes the level most
    over-represented in it, relatively to the whole data.

  The empty units have no value. When all the planes are numerical, they
  are facets of one plot, as above, as is a single plane; otherwise each
  plane is a plot, the plots being combined by patchwork (in Suggests),
  their identical legends collected, and the numerical planes sharing
  their scale with `common_scale = TRUE` (see
  [`share_scales()`](https://fabrice-rossi.github.io/yasomi/reference/share_scales.md)).
  With `order = "correlation"`, the numerical planes are reordered in
  their places.

- `"prototypes"`: one glyph per unit, representing its prototype, or the
  row of `values` given for the unit. Maps fitted to vector data, or any
  map with `values`; the prototypes of a map fitted to reduced data are
  drawn in the original variables.

- `"data"`: glyphs inside each unit for the observations assigned to it,
  or for `values` given for each training observation. A numerical
  `values` gives one glyph per observation, whether it is a vector, a
  matrix or a data frame of numbers. A factor gives one glyph per unit,
  from the numbers of observations of each level (bars by default, on a
  common scale), as does a character or logical vector, or a data frame
  with one such column. Maps fitted to vector data and kept
  (`keep_data = TRUE` in
  [`fit()`](https://generics.r-lib.org/reference/fit.html)), or any map
  with `values`.

- `"labels"`: the labels of the observations written in the cells of
  their units, the rows and the columns of a contingency table, or the
  individuals and the levels of a disjunctive table, in two colours. The
  labels are by default the names of the observations (the row names of
  the data or the labels of the dissimilarities kept in the map), or
  `values`, one per training observation; the missing and empty ones are
  skipped. Available for every map.

- `"projection"`: the map in the data space, with the observations, the
  prototypes, and segments joining the prototypes of neighbouring units
  (see
  [`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md)).
  Two-dimensional data are shown as they are; other data are projected
  on their first two principal components, oriented as in
  [`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md).
  Maps fitted to vector data, with at least two variables (the
  observations are shown when they were kept).

- `"mds"`: the prototypes placed by the classical multidimensional
  scaling of their distances (see
  [`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md)),
  with segments joining the prototypes of neighbouring units (see
  [`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md)):
  how the grid folds in the space of the prototypes, for every type of
  data. Each prototype is a point whose area is proportional to the
  number of observations of its unit (empty units are crosses), filled
  by `fill` when given. The axes give the share of each dimension in the
  sum of the absolute values of the eigenvalues of the scaling (negative
  eigenvalues come from non-Euclidean dissimilarities).

- `"training"`: the radius and the quantisation error at each assignment
  of the observations during the training, and the other quality
  measures of
  [`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md)
  when the map was fitted with `keep_history = TRUE` (see
  [`autoplot.som_training()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_training.md)).
  Available for every map.

- `"weights"`: the adaptive weights of the map (see
  [`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md)),
  as the share of each view (a variable, a group of variables or a
  dissimilarity) in the total dispersion of the weighted data. The views
  start standardised, with equal shares. With `form = "history"`
  (default), the shares after each update of the training, from the
  start (assignment 0); with `form = "bars"`, the final shares, the
  dashed line marking equal shares. Available for maps fitted with
  adaptive weights.

The glyphs are chosen by `glyph`: parallel coordinates (`"lines"`, the
default), star plots (`"stars"`) or bar plots (`"bars"`, not available
for numerical observations). Each variable is rescaled to the size of
the glyphs separately, unless `global_scale` is `TRUE`, which suits
variables in the same unit, such as the values of a curve. The rays of a
star start on the right and turn anticlockwise, as in
[`graphics::stars()`](https://rdrr.io/r/graphics/stars.html); with
`clock = TRUE`, they start at the top and turn clockwise, as the hands
of a clock, which suits cyclic variables, such as the hours of a day.
The bars of the variables have different colours, without a legend when
there are more than 12 variables, whose colours could not be told apart
(`ggplot2::guides(fill = "legend")` restores it).

`borders` draws thick lines between the cells of neighbouring units of
different groups (see
[`grid_borders()`](https://fabrice-rossi.github.io/yasomi/reference/grid_borders.md)),
e.g. different super-clusters (see
[`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)
and
[`autoplot.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_super_cluster.md)),
thinner on maps more than 15 units wide, over the displays drawn on the
grid: `"hits"`, `"u_matrix"`, `"smoothed_hits"`, `"p_matrix"`,
`"u_star_matrix"`, `"gradient"`, `"components"`, `"prototypes"`,
`"data"` and `"labels"`.

`values`, given for each training observation, draws the observations
over the displays on the grid that colour the cells, `"hits"`,
`"u_matrix"`, `"components"`, `"smoothed_hits"`, `"p_matrix"` and
`"u_star_matrix"`, to show where the groups or the values of a variable
lie with respect to the structure of the map, its valleys and its
ridges, e.g. on a large map, whose units hold few observations each,
whereas the `"data"` display shows the values in each unit. Each
observation is a point with a black outline, coloured by its value (a
level, or a number on the viridis scale), spread with the others of its
unit on a spiral around the centre of its cell; the missing values are
not drawn. The points are smaller on wider maps and in crowded units,
sized for panels of about 5 cm, as in a figure combining several
displays with patchwork. The numerical fills of the cells then turn to
shades of grey, from light to dark grey.

The maps are drawn with equal scales on both axes and without axes.
Numerical fills use the viridis scale
([`ggplot2::scale_fill_viridis_c()`](https://ggplot2.tidyverse.org/reference/scale_viridis.html)),
other values the default scales of ggplot2: adding a scale to the plot
replaces them. An argument that does not apply to `type` is ignored with
a warning.

## References

Bar-Joseph, Z., Gifford, D. K. and Jaakkola, T. S. (2001) Fast optimal
leaf ordering for hierarchical clustering, *Bioinformatics*, 17(suppl.
1), S22–S29.

Pölzlbauer, G., Dittenbach, M. and Rauber, A. (2006) Advanced
visualization of self-organizing maps with vector fields, *Neural
Networks*, 19(6–7), 911–922.

Pouderoux, J., Tobor, I., Gonzato, J.-C. and Guitton, P. (2004) Adaptive
hierarchical RBF interpolation for creating smooth digital elevation
models, in: *Proceedings of the Twelfth ACM International Symposium on
Advances in Geographical Information Systems 2004*, pp. 232–240.

Vesanto, J. (1999) SOM-based data visualization methods, *Intelligent
Data Analysis*, 3(2), 111–126.

Vesanto, J. (2002) *Data Exploration Process Based on the
Self-Organizing Map*, PhD thesis, Helsinki University of Technology,
Espoo (Finland), Acta Polytechnica Scandinavica, Mathematics and
Computing Series No. 115.

## See also

[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
for interactive versions of these displays.

Other graphical tools:
[`autoplot.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md),
[`autoplot.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.kmeans_fit.md),
[`autoplot.som_co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_co_ranking.md),
[`autoplot.som_description()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_description.md),
[`autoplot.som_distortion_decomposition()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_distortion_decomposition.md),
[`autoplot.som_graph()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_graph.md),
[`autoplot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_grid.md),
[`autoplot.som_importance()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_importance.md),
[`autoplot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md),
[`autoplot.som_prototype_images()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_images.md),
[`autoplot.som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_reliability.md),
[`autoplot.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_super_cluster.md),
[`autoplot.som_training()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_training.md),
[`autoplot.som_trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_trustworthiness.md),
[`autoplot.som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_tune.md),
[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md),
[`prototype_images()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_images.md),
[`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md),
[`som_girafe.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.gtm_fit.md),
[`som_girafe.som_description()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.som_description.md),
[`som_girafe.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.som_super_cluster.md),
[`som_girafe_options()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe_options.md),
[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md),
[`som_plotly.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.gtm_fit.md),
[`som_plotly.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.kmeans_fit.md),
[`som_plotly.som_description()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.som_description.md),
[`som_plotly.som_super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.som_super_cluster.md),
[`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md)

## Examples

``` r
library(ggplot2)
X <- scale(iris[1:4])
map <- fit(som_model(som_grid(10, 7, topology = "hexagonal")), X)

autoplot(map)

autoplot(map, type = "u_matrix")

autoplot(map, type = "smoothed_hits")

autoplot(map, type = "u_star_matrix")

autoplot(map, type = "gradient")

autoplot(map, type = "gradient", form = "borderlines", sigma = 2)

autoplot(map, type = "components")

autoplot(map, type = "components", order = "correlation")

autoplot(map, type = "prototypes", glyph = "stars")

autoplot(map, type = "data", values = iris$Species)

# the flowers over the u-matrix
autoplot(map, type = "u_matrix", values = iris$Species)

# planes of a training variable and of summaries of the flowers
autoplot(map,
  type = "components", data = iris,
  planes = ~ Petal.Length + median(Sepal.Width) + n()
)

if (requireNamespace("patchwork", quietly = TRUE)) {
  autoplot(map,
    type = "components", data = iris,
    planes = ~ Petal.Length + main(Species) + bars(Species)
  )
}


# daily curves of electricity demand, drawn as curves and as clocks
days <- matrix(adelaide_demand$demand, ncol = 48, byrow = TRUE)
daily <- fit(som_model(som_grid(8, 6, topology = "hexagonal")), days)
autoplot(daily, type = "prototypes", global_scale = TRUE)

autoplot(daily,
  type = "prototypes", glyph = "stars", global_scale = TRUE,
  clock = TRUE
)

autoplot(map, type = "projection")


# the hit map coloured by a clustering of the prototypes
clusters <- cutree(hclust(prototype_distances(map), method = "ward.D2"), 3)
autoplot(map, fill = factor(clusters))


# a custom display of the u-matrix
ggplot(map, type = "u_matrix") +
  geom_polygon(aes(x, y, group = cell, fill = distance)) +
  scale_fill_distiller(palette = "Greys") +
  coord_equal()
```
