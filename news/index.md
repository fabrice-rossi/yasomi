# Changelog

## yasomi (development version)

### A new API: specify the map, then fit it

The API is redesigned in snake_case and around two steps, as in
tidymodels: a model specification describes the map independently of the
data, and [`fit()`](https://generics.r-lib.org/reference/fit.html) fits
it to data ([\#8](https://github.com/fabrice-rossi/yasomi/issues/8)).
yasomi had no users, so the old names are removed without deprecated
aliases.

- [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
  specifies a map: its prior structure, its neighbourhood kernel
  (`neighbourhood`, was `kernel`, with `"zero_one"` for `"zeroone"`),
  its assignment rule, the schedule of its radii (`max_radius`,
  `min_radius`, `steps`, `decrease`), its training algorithm and the
  initialisation of its prototypes. Its defaults are resolved at once,
  so that printing a specification shows the radii of the training;
  [`update()`](https://rdrr.io/r/stats/update.html) changes its
  arguments and resolves the defaults again (`NULL` restores the default
  of an argument).
- [`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md)
  gives the batch algorithm and its own parameters: `annealing` (was
  `mode`), `max_iter` (was `max.iter`) and `cut`.
- [`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
  [`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
  and
  [`som_init_given()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
  give the initialisation of the prototypes;
  [`initial_prototypes()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
  computes it outside a fit. They replace `sominit.pca()`,
  `sominit.random()` and the `init`, `prototypes` and `...` arguments of
  `batchsom()`. The random methods are renamed `"observations"` (was
  `"prototypes"`), `"partition"` (was `"cluster"`) and `"uniform"` (was
  `"random"`). The `with.princomp` argument of the PCA initialisation is
  removed. A fitted map can be given as initialisation, for instance to
  resume a training.
- [`fit()`](https://generics.r-lib.org/reference/fit.html) replaces
  `batchsom()` and `batchsom_control()`:
  `fit(som_model(grid, ...), data)`. It is the generic of the generics
  package, re-exported. The type of `data` selects the variant, as
  before; the factors of data frames are coded (see “Factors and
  formulas” below), and data with missing values are refused before the
  training. `keepdata` becomes `keep_data`.
- The fitted maps have classes `"som_numeric"`, `"som_relational"` or
  `"som_kernel"`, and `"som_fit"` (were `"somnum"`, `"relationalsom"`,
  `"kernelsom"` and `"som"`). Their components are `model` (the
  specification, which replaces `somgrid` and `control`), `prototypes`,
  `unit` (an integer vector, was `classif`), `trace` (the training
  trace, a data frame with one row per assignment, which replaces
  `errors`), `data`, `weights` (now `NULL` without weights for all the
  variants) and `cache` (the intermediate results of the relational and
  kernel maps, which were separate components).
  [`summary()`](https://rdrr.io/r/base/summary.html) returns an object
  of class `"summary_som_fit"`.
- [`predict()`](https://rdrr.io/r/stats/predict.html) returns a data
  frame with one row per new observation: its best matching unit
  `.unit`, its distance to the prototype of this unit `.distance` (not
  squared) and, with `second_unit = TRUE` (was `with.secondwinner`), its
  second best matching unit `.second_unit`. It replaces the list with
  components `classif`, `error`, `distances` and `winners`. The new data
  are given in `new_data` (was `newdata`) and, for kernel maps, their
  squared norms in `new_data_norms` (was `newdatanorms`); relational
  maps take any matrix of dissimilarities between the training and the
  new observations (not only a `"crossdist"` object), and maps fitted to
  vector data select the variables of the new data by name.
- [`augment()`](https://generics.r-lib.org/reference/augment.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`glance()`](https://generics.r-lib.org/reference/glance.html)
  describe a fitted map with data frames: the training observations with
  their units and distances, one row per unit with its position, its
  size and its prototype, and one row of quality measures. They are the
  generics of the generics package, re-exported.
- [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md)
  and
  [`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)
  replace `error.quantisation()` and `error.kaskilagus()`, with the new
  data given as for [`predict()`](https://rdrr.io/r/stats/predict.html).
- [`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md)
  replaces `prototype.distances()` and the
  [`as.dist()`](https://rdrr.io/r/stats/dist.html) and
  [`as.matrix()`](https://rdrr.io/r/base/matrix.html) methods for fitted
  maps: it returns the distances between all the prototypes, a `"dist"`
  object of class `"som_prototype_dist"` that also holds the prior
  structure (was the distances between neighbouring units, an object of
  class `"sompdist"`). Its documentation and that of the displays built
  on it describe the geometry of these distances for each type of map
  ([\#83](https://github.com/fabrice-rossi/yasomi/issues/83)).
  `as.matrix(x, path = TRUE)` gives the lengths of the shortest paths
  along the prior structure (was
  [`as.matrix()`](https://rdrr.io/r/base/matrix.html) with its
  `extended` argument), and the u-matrix is built on the new object (see
  “Graphics with ggplot2” below). The `check` argument is removed:
  negative squared distances are replaced by zero with a warning.
- `som_tune(model, data, ...)` replaces `som.tune()` and
  `som.tunecontrol()`: `...` gives the candidate values of any argument
  of
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
  (e.g. `max_radius = c(2, 3, 4)`,
  `neighbourhood = c("gaussian", "linear")` or
  `init = list(som_init_pca(), som_init_random())`), every combination
  is fitted (`n_init` times with a random initialisation or the online
  algorithm, [\#84](https://github.com/fabrice-rossi/yasomi/issues/84))
  and the best map according to `criterion` is kept. The result, of
  class `"som_tune"`, holds the best map in `best` (was `best.som`) and
  one row per fitted map in the data frame `results` (was separate
  vectors). It uses the assignment rule (`som.tune()` ignored it)
  ([\#30](https://github.com/fabrice-rossi/yasomi/issues/30)) and tunes
  several initialisation methods together (`som.tune()` failed)
  ([\#39](https://github.com/fabrice-rossi/yasomi/issues/39)).
- `kmeans_model(k, init, n_init, algorithm)` and
  [`fit()`](https://generics.r-lib.org/reference/fit.html) replace
  `batchkmeans()`: `fit(kmeans_model(3), data)` clusters vector data, or
  a kernel matrix with the kernel k-means. `k` was `ncenters`,
  `max.iter` is the `max_iter` of
  [`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
  given in `algorithm`, and the initial prototypes are given by `init`
  as for
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
  (a random method of
  [`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
  or a matrix). The result has classes `"kmeans_numeric"` or
  `"kmeans_kernel"` and `"kmeans_fit"` (were `"batchkmeansnum"`,
  `"kernelbatchkmeans"` and `"batchkmeans"`), with components `model`,
  `prototypes`, `cluster` (an integer vector, was `classif`), `trace`
  (replaces `errors`), `data`, `weights` and `cache` (`Kp` and `pnorms`,
  which were separate components).
- The other functions and their arguments are renamed in snake_case:
  [`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)
  (was `as.kernelmatrix()`, and the class `"kernel_matrix"` was
  `"kernelmatrix"`),
  [`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md)
  (was `colorCode()`, with `n_colours`) and
  [`split_by_unit()`](https://fabrice-rossi.github.io/yasomi/reference/split_by_unit.md)
  (was `mapToUnit()`).

### Graphics with ggplot2

The base graphics are replaced by displays drawn with ggplot2
([\#24](https://github.com/fabrice-rossi/yasomi/issues/24)). ggplot2 is
suggested, not required: the displays are methods of its
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
generic, registered when ggplot2 is loaded, and their data are given by
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
methods and by functions returning data frames.

- [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  on a fitted map gives, according to `type`, its hit map (`"hits"`, the
  default), its u-matrix (`"u_matrix"`), its component planes
  (`"components"`, one facet per variable), glyphs of its prototypes
  (`"prototypes"`) or of the observations of each unit (`"data"`), as
  lines, stars or bars, and the projection of the map and of the data on
  their first principal plane (`"projection"`). It replaces
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on fitted
  maps, `hitMap()`, `componentPlane()`, `umatrix()` and the overlay of
  `grid2lines()`. The hit map, the u-matrix and the glyphs of additional
  variables are available for every type of map. The cells of the hit
  map can be filled by values per unit (`fill`), e.g. a clustering of
  the prototypes; the glyphs show any values per unit or per observation
  (`values`), a factor being shown by its counts in each unit. The
  legend of a column of a data frame, `data$name` or `data[["name"]]`,
  is titled by its name.
- `values`, one per training observation, draws the observations over
  the hit map, the u-matrix, the component planes and the density
  displays of
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  and
  [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)
  ([\#153](https://github.com/fabrice-rossi/yasomi/issues/153)): each
  observation is a point spread around the centre of the cell of its
  unit, coloured by its value, over the cells in shades of grey. It
  shows where the groups or the values of a variable lie with respect to
  the valleys and the ridges of the map, also on large maps, whose units
  hold few observations each.
- The component planes of `autoplot(type = "components")` are chosen by
  a formula, `planes`, whose terms are training variables, drawn from
  the prototypes, or summaries per unit of the observations, evaluated
  in `data` (by default the training data, in their units) with the
  weights of the map: the mean of a variable (`log(population)`), any
  summary of one value (`median(gdp)`, `sum(error)`, `n()`), the main
  level of a factor (`main()`, its cell sized by its share, as in the
  hit map), the proportions or the counts of its levels (`props()`,
  `counts()`) or bars of the counts (`bars()`). A summary can take a
  subset of the observations of each unit
  (`mean(price[cut == "Ideal"])`), to compare subsets at an equal
  profile. Planes of several kinds are combined by patchwork
  ([\#153](https://github.com/fabrice-rossi/yasomi/issues/153)).
- `main()`, `props()`, `counts()` and `bars()` take `balanced`: with
  `balanced = TRUE`, the counts of each level are divided by its total,
  as if all the levels had the same weight, so that a rare level shows
  where it is over-represented instead of being hidden by the frequent
  ones. On a GTM, these are the class landscapes of Lin et al. (2018)
  ([\#157](https://github.com/fabrice-rossi/yasomi/issues/157)).
- The component planes of a map fitted with factors show one plane per
  variable. A factor is drawn from the proportions of its levels in the
  prototypes: as bars up to six levels, as its main level beyond, or as
  `form` chooses (`"bars"`, `"main"` or `"props"`)
  ([\#153](https://github.com/fabrice-rossi/yasomi/issues/153)).
- [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  and
  [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)
  draw the same component planes as
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html):
  one plane per variable of a map fitted with factors, and the planes of
  `planes` evaluated in `data`. In
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md),
  the menu shows the bars or the main level of a factor, with a colour
  bar of one band per level. The displays of super-clusters take
  `planes` and `data` too
  ([\#153](https://github.com/fabrice-rossi/yasomi/issues/153)).
- The component planes can be smooth surfaces rather than cells
  (`form = "smooth"` in
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  and
  [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)),
  as the smooth u-matrix and the planes of a GTM. The values of the
  units are interpolated over the map, across the edges of cylinders,
  tori and spheres, leaving out the units without a value (the empty
  units of a summary of `planes`). `form` takes the form of the
  numerical planes and that of the factors together,
  e.g. `form = c("smooth", "main")`;
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  draws the smooth planes as heatmaps, without factors.
- [`share_scales()`](https://fabrice-rossi.github.io/yasomi/reference/share_scales.md)
  gives several plots, such as the displays of several maps, the same
  limits for the scales of their fills and colours (the range of their
  limits, or the union of the levels of factors), each keeping its own
  palette: the legends are then identical, and patchwork collects them
  into one (`guides = "collect"`). It replaces the scale of each plot
  without the message of ggplot2; the bands of filled contours, computed
  plot by plot, are left as they are, with a warning. The component
  planes title their legend by
  [`labs()`](https://ggplot2.tidyverse.org/reference/labs.html), which
  `labs(fill = )` now replaces, also in a figure (`& labs(fill = )`).
- The glyphs of a single variable are a horizontal dash at the height of
  the value (lines), the observations of a unit piling up as a strip
  plot, or a ray from the centre (stars), in
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  and in the tooltips of
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  and
  [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md):
  a single point drew nothing. Such glyphs show, for instance, one
  number per observation in the `"data"` display.
- The borders between groups of units (`borders`) are thinner on maps
  more than 15 units wide, whose cells are smaller.
- Star glyphs can be drawn as clocks (`clock = TRUE` in
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)),
  starting at the top and turning clockwise, for cyclic variables such
  as the hours of a day; bar glyphs of more than 12 variables have no
  legend, as their colours could not be told apart
  ([\#101](https://github.com/fabrice-rossi/yasomi/issues/101)).
- The `"labels"` display of
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  writes the names of the observations (or any labels, the empty ones
  being skipped) in the cells of their units
  ([\#23](https://github.com/fabrice-rossi/yasomi/issues/23)).
- The `"mds"` display of
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  places the prototypes of any map by the classical multidimensional
  scaling of their distances, with the segments between neighbouring
  units, the points sized by the numbers of observations and filled by
  `fill` ([\#23](https://github.com/fabrice-rossi/yasomi/issues/23)).
- `order = "correlation"` places the component planes that look alike
  side by side (Vesanto, 1999), in
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  and
  [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md):
  the optimal order of the leaves of the average-linkage tree of the
  distances 1 - r between the planes
  ([\#23](https://github.com/fabrice-rossi/yasomi/issues/23)).
- Three displays show the density of the data on the map, for every type
  of map but those of contingency tables
  ([\#23](https://github.com/fabrice-rossi/yasomi/issues/23)): the
  smoothed data histogram of Pampalk et al. (2002),
  [`smoothed_hits()`](https://fabrice-rossi.github.io/yasomi/reference/smoothed_hits.md)
  and `type = "smoothed_hits"`, where each observation votes for its
  `smoothing` closest prototypes; the P-matrix of Ultsch (2003),
  [`p_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md)
  and `type = "p_matrix"`, the number of observations within `radius` of
  each prototype, by default the Pareto radius (the 18th percentile of
  the distances between observations); and the U\*-matrix,
  [`u_star_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md)
  and `type = "u_star_matrix"`, the u-matrix corrected by the density.
  They are displays of
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  and
  [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md),
  for fitted maps and super-clusters.
- The gradient fields of Pölzlbauer, Dittenbach and Rauber (2006) show
  the clusters of any map
  ([\#23](https://github.com/fabrice-rossi/yasomi/issues/23)). They are
  computed by
  [`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md)
  and drawn by `type = "gradient"` in
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  and
  [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md):
  one arrow per unit points towards the units whose prototypes are the
  closest, at the scale set by the width `sigma` of the kernel (one
  sixth of the shorter side of the map by default, with the kernels of
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)),
  over the u-matrix in shades of grey. `form = "borderlines"` turns the
  arrows into the borders between the clusters, `form = "both"` draws
  both. With a list of groups of variables in `variables`, the fields of
  the groups are drawn in different colours, and `form = "difference"`
  maps the differences between the fields of two groups. Cylinders and
  tori have no edge effect. On a sphere, the vectors are tangent to the
  sphere, averaged over six axes so that they do not depend on a frame,
  which a sphere lacks, and drawn by their chords on the map (`sigma` is
  one sixth of the diameter of the sphere by default). The `form`
  argument of these functions is now `NULL` by default, each display
  choosing its own (`"mean"` for the u-matrix, as before).
- [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  on a prior structure draws its cells, optionally filled by values per
  unit and labelled by the numbers of the units. It replaces
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`identify()`](https://rdrr.io/r/graphics/identify.html) on prior
  structures.
- [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  on prototype distances draws the u-matrix in four forms (`form`): the
  mean distance of each unit to its neighbours (`"mean"`), the distance
  between each pair of neighbouring units between their cells
  (`"full"`), a smooth interpolated surface (`"smooth"`) or polygons
  whose vertices move away from the neighbours whose prototypes are
  distant (`"polygon"`,
  [\#23](https://github.com/fabrice-rossi/yasomi/issues/23)). It
  replaces [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on
  these distances and the display of `distance.grid()` with
  [`filled.contour()`](https://rdrr.io/r/graphics/filled.contour.html).
- [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  on tuning results draws the quantisation error and the criterion of
  every fitted map against the tuned parameters, the best map being
  circled. It replaces
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on tuning
  results.
- The data of the displays are data frames, for custom displays:
  [`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md)
  gives the polygons of the cells of a grid,
  [`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md)
  the segments between neighbouring units, at their positions on the
  grid or at any positions such as a projection of the prototypes (it
  replaces `grid2lines()`),
  [`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)
  the distances of the u-matrix (`umatrix()` drew them) and
  [`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md)
  a smooth surface of these distances, in long format (it replaces
  `distance.grid()`, with `nx` and `ny` for `nxo` and `nyo`, see the bug
  fixes for its `sigma`).
  [`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
  gives the data of each display.
- Continuous values are coloured by the viridis scales, and every
  display has equal scales on both axes, so that hexagons are regular
  and squares square
  ([\#45](https://github.com/fabrice-rossi/yasomi/issues/45)).
- graphics and grDevices are no longer imported.
- [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  draws the displays of a fitted map as interactive plotly figures
  (plotly is suggested), with the types and the arguments of
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
  and tooltips that describe the units, with the parts chosen by
  `tooltip`: their observations, their group, the value displayed, their
  prototype drawn as a glyph (a star by default, or the profile or the
  bars of `glyph`, of size `glyph_size`, drawn by a script of the
  figure, as plotly writes only text in its tooltips; the glyphs
  displays draw their own glyphs of the unit, e.g. its observations) or
  the values of the prototype. The displays on the grid, glyphs
  included, the projection and the multidimensional scaling are built
  from their data with a few traces, whatever the size of the map; the
  component planes show one variable at a time, chosen in a menu, and
  the training is converted by
  [`plotly::ggplotly()`](https://rdrr.io/pkg/plotly/man/ggplotly.html).
  The `"surface"` display draws the u-matrix as a landscape in three
  dimensions, coloured as the u-matrix of
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  and with its contour lines, the observations lying on it around their
  units, coloured by `values`
  ([\#91](https://github.com/fabrice-rossi/yasomi/issues/91)).
- [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  also draws the descriptions of
  [`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md),
  whose tooltips draw the test values of all the variables in the unit
  or the super-cluster, or list the largest ones, the graphs projected
  by
  [`project_graph()`](https://fabrice-rossi.github.io/yasomi/reference/project_graph.md),
  with the edges of each vertex and the weight of each edge in the
  tooltips, and the importance of the variables of
  [`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md),
  with both measures in the tooltips
  ([\#91](https://github.com/fabrice-rossi/yasomi/issues/91)). The
  glyphs of the tooltips of a description draw 30 variables and levels
  at most: those of the largest test values of each group when there are
  more, such as the words of documents
  ([\#67](https://github.com/fabrice-rossi/yasomi/issues/67)).
- [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  links the map with other views of the training observations in a page,
  without shiny: with `link`, a
  [`crosstalk::SharedData`](https://rdrr.io/pkg/crosstalk/man/SharedData.html)
  object, selecting units selects their observations in the other views
  (plotly figures, tables of DT, maps of leaflet), and the observations
  selected there are marked in their units. With `borders`, a menu
  selects the observations of a whole group, such as a super-cluster
  ([\#92](https://github.com/fabrice-rossi/yasomi/issues/92)).
- [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  draws the super-clusters of
  [`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)
  as
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  does, the hit map filled by super-cluster and the tooltips giving the
  super-cluster of each unit. With several numbers of super-clusters in
  `k`, a slider below the map switches between the nested partitions of
  the tree of the super-clusters, computed beforehand: the borders, the
  colours, the tooltips and the menu of the groups follow it. The
  colours convey the proximity of the super-clusters: those of the
  finest partition are placed on a line in the optimal order of the
  leaves of the tree, spaced by their distances, and each super-cluster
  takes the hue of the mean position of its units, so that it keeps its
  colour until it is split
  ([\#128](https://github.com/fabrice-rossi/yasomi/issues/128)).
- The tooltips of
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  no longer give a group to the units of no group (`NA` in `borders`)
  ([\#129](https://github.com/fabrice-rossi/yasomi/issues/129)).
- [`grid_borders()`](https://fabrice-rossi.github.io/yasomi/reference/grid_borders.md),
  and the `borders` of the displays, separate the units of no group
  (`NA`) from the groups, as the editor of
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  does: they drew no border there, and ggplot2 warned about missing
  values ([\#129](https://github.com/fabrice-rossi/yasomi/issues/129)).
- `som_plotly(edit_groups = TRUE)` adds to the displays on the grid an
  editor of groups of units, which runs in the page: units selected with
  the box or the lasso make new groups or join or leave groups, groups
  are merged, deleted, renamed and recoloured, and the borders, the
  tooltips and the menu of the groups follow. The editor starts from
  `borders` or from the super-clusters of the slider, and copies the
  groups as R code (a vector with `NA` for the units of no group) or
  downloads them as a CSV file
  ([\#129](https://github.com/fabrice-rossi/yasomi/issues/129)).
- `som_plotly(type = "selection")` describes the observations selected
  in any view of the group of crosstalk of `link`, on the map, in
  another figure or by the menu of the groups: the test values of
  [`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
  of the variables in the selected observations, the training variables
  or any variables given in `values`, computed in the page and drawn as
  sorted bars
  ([\#130](https://github.com/fabrice-rossi/yasomi/issues/130)).
- The `"prototypes"` and `"data"` displays of
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  highlight a variable across their glyphs, chosen in a menu above the
  map or, for bars, by hovering or clicking the legend: the vertices of
  the variable are marked in colour on the lines and the stars, which
  are dimmed, or the bars of the other variables are dimmed, and the
  tooltips give its value and highlight it on their glyphs. The
  component planes highlight the variable shown on the glyphs of their
  tooltips in the same colour
  ([\#131](https://github.com/fabrice-rossi/yasomi/issues/131)).
- The `"prototypes"` and `"data"` displays of
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  switch between their glyphs by buttons above the map: lines, stars and
  bars for the prototypes and for the counts of the levels of a factor
  (bars first), lines and stars for numerical observations; `glyph`
  chooses the glyphs and their order, a single one leaving the buttons
  out. The tooltips draw the glyph shown, and the highlight of a
  variable follows it. The prototypes of a GTM have the same buttons.
  The legend of the bars lies below the map and stays, dimmed, with the
  other glyphs, and the axes keep their ranges, plotly narrowing the
  plot instead: the buttons jumped aside when the legend appeared on the
  right, and the map changed its size at each switch
  ([\#179](https://github.com/fabrice-rossi/yasomi/issues/179)).
- The displays on the grid of
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  rotate a ring, a cylinder or a torus: in the rotation mode, turned on
  by a button of the toolbar, dragging the map with the mouse or a
  finger moves its units around the directions in which it wraps, by
  whole columns and rows, as
  [`with_shift()`](https://fabrice-rossi.github.io/yasomi/reference/with_shift.md)
  does before the figure is built, and another button takes it back. The
  cells, glyphs, borders, labels, linked observations, groups of the
  editor and highlighted variables follow their units
  ([\#164](https://github.com/fabrice-rossi/yasomi/issues/164)).
- The `"data"` part of the tooltips of
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  draws the observations of each unit in the glyph of its prototype,
  lighter and behind it (ticks across the bars), on the scale of the
  observations, to show how much they spread around it. The figure holds
  them once, at most 50 per unit
  ([\#135](https://github.com/fabrice-rossi/yasomi/issues/135)).
- The linked figures of
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  no longer freeze the page when selections alternate between them and
  other plotly figures: plotly.js 2 keeps the box of a selection and
  sends it again whenever the figure is redrawn, and
  [`plotly::highlight()`](https://rdrr.io/pkg/plotly/man/highlight.html)
  turned it into a new selection. The box disappears once the selection
  is made, the selection is shown by red dots in every view, none of
  them faded, and a button of the toolbar clears it
  ([\#136](https://github.com/fabrice-rossi/yasomi/issues/136)).
- The examples of the linked views of
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  no longer open a page in the browser outside an interactive session:
  they build the page of
  [`crosstalk::bscols()`](https://rdrr.io/pkg/crosstalk/man/bscols.html)
  and print it only when the session is interactive.
- The figures of
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  work on touch screens
  ([\#147](https://github.com/fabrice-rossi/yasomi/issues/147)). A tap
  shows the tooltip of a unit (plotly.js shows none), which a tap on the
  tooltip hides, and on a linked map adds the observations of the unit
  to the selection, or removes them; a tap no longer clears the
  selection, nor resets the axes (plotly.js took it for a double click).
  On a phone or a tablet, a swipe over a figure in two dimensions
  scrolls the page instead of zooming it or selecting a box, and two
  fingers zoom and move it (the toolbar still zooms, pans and selects,
  for one gesture), the drop-down menus become the selection lists of
  the system, whose items plotly.js ignored when tapped, and the buttons
  of the editor of the groups are larger. On a phone held upright, the
  figures have a compact layout: the legends and the colour bars are
  horizontal, below the plot, so that the map takes the whole width, and
  the editor of the groups moves below the map. The buttons of the
  toolbar no longer overlap on pages whose style sheets float their
  icons, such as the site of yasomi.
- [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)
  draws the displays of
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  as interactive figures of ggiraph (suggested): SVG images, light
  enough for documents, which work with a finger as with a mouse. Their
  units have the tooltips of
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md),
  whose glyphs are written as SVG, and a unit hovered or tapped is
  outlined in every panel of the figure, such as all the component
  planes, drawn side by side. With `ggplot = TRUE`, it returns the
  ggplot object with the interactive layer of ggiraph, to restyle it or
  to combine it with other figures with patchwork, such as a map and its
  projection, drawn with the options of
  [`som_girafe_options()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe_options.md).
  It also draws the super-clusters of
  [`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)
  and the descriptions of
  [`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md),
  as
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  ([\#148](https://github.com/fabrice-rossi/yasomi/issues/148)).
- [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)
  links its figures with other views of the observations, as
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md),
  through `link`, a
  [`crosstalk::SharedData`](https://rdrr.io/pkg/crosstalk/man/SharedData.html)
  object, in a page without shiny: a click or a tap on a unit adds its
  observations to the selection, or removes them, the units of the
  observations selected in any view are marked, a button clears the
  selection and, with `borders` or super-clusters, a menu selects the
  observations of a group
  ([\#148](https://github.com/fabrice-rossi/yasomi/issues/148)).
- `som_girafe(edit_groups = TRUE)` adds to the displays on the grid the
  editor of the groups of
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md),
  beside the figure or below it on a narrow screen: a click or a tap
  selects a unit, a drag in the mode of the button “Rectangle” selects
  the units of a rectangle, and the borders, the markers of the groups,
  the tooltips and the menu of the linked views follow the changes
  ([\#148](https://github.com/fabrice-rossi/yasomi/issues/148)).
- [`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md)
  draws the landscape of the u-matrix with rgl (suggested), in a scene
  that can be rotated, saved as an image or embedded in a page, coloured
  with its contour lines as the landscape of
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md),
  with the observations on it coloured by `values`. With `base`, the
  landscape is a closed solid, which
  [`rgl::writeSTL()`](https://dmurdoch.github.io/rgl/dev/reference/readSTL.html)
  exports for 3D printing
  ([\#124](https://github.com/fabrice-rossi/yasomi/issues/124)).
- The landscapes of `som_plotly(type = "surface")` and
  [`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md)
  of a cylinder or a torus are rolled into a tube or a ring torus,
  coloured by the smooth u-matrix continued across the edges of the flat
  displays, without relief by default, as the globe of a sphere
  ([\#92](https://github.com/fabrice-rossi/yasomi/issues/92)).
- `som_plotly(type = "projection", animate = TRUE)` replays the training
  of a map fitted with `keep_history = TRUE`: the prototypes of each
  assignment and the edges between neighbouring units on the plane of
  the projection, chosen by a slider that writes the radius, with
  buttons to play and pause
  ([\#92](https://github.com/fabrice-rossi/yasomi/issues/92)), each
  assignment shown for `frame_duration` milliseconds, 100 by default
  ([\#179](https://github.com/fabrice-rossi/yasomi/issues/179)).
- [`prototype_images()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_images.md)
  gives the prototypes of a map of images as images (their pixels row by
  row or column by column, or rebuilt from principal components or from
  the observations of a relational map by `rebuild`), which
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  draws as a mosaic laid out as the units, in the coordinates of the
  displays of the map, a window of a large map on request
  ([\#168](https://github.com/fabrice-rossi/yasomi/issues/168)).

### Clustering with tidyclust

- [`som_clust()`](https://fabrice-rossi.github.io/yasomi/reference/som_clust.md)
  specifies a self-organising map as a tidyclust model, with the
  `"yasomi"` engine, registered when yasomi is loaded if tidyclust is
  installed ([\#41](https://github.com/fabrice-rossi/yasomi/issues/41)).
  The map can be fitted on a formula, a recipe or in a workflow,
  predicted, extracted and tuned with
  [`tune_cluster()`](https://tidyclust.tidymodels.org/reference/tune_cluster.html),
  and the metrics of tidyclust apply to it;
  [`extract_fit_engine()`](https://hardhat.tidymodels.org/reference/hardhat-extract.html)
  gives the fitted map of yasomi. The main arguments of
  [`som_clust()`](https://fabrice-rossi.github.io/yasomi/reference/som_clust.md)
  are the dimensions and the topology of the grid, the neighbourhood
  kernel and the initial radius; the other arguments of
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
  are engine arguments.
- The clusters are the units of the map, labelled `Cluster_1`,
  `Cluster_2`, … in the order of the units on the grid (not by order of
  first appearance, as in the other tidyclust models), the empty units
  being kept as levels.
- [`xdim()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md),
  [`ydim()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md),
  [`topology()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md),
  [`neighbourhood()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md)
  and
  [`max_radius()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md)
  are the dials parameters of the main arguments, for tuning.
- [`som_clust()`](https://fabrice-rossi.github.io/yasomi/reference/som_clust.md)
  glues the edges of the grid with `wrap` (cylinders and tori, see
  [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)),
  tuned with the dials parameter
  [`wrap()`](https://fabrice-rossi.github.io/yasomi/reference/xdim.md)
  ([\#105](https://github.com/fabrice-rossi/yasomi/issues/105)).

### Contingency and disjunctive tables

- [`fit()`](https://generics.r-lib.org/reference/fit.html) maps the rows
  and the columns of a contingency table (a `"table"` object) on the
  same grid with KORRESP (Cottrell et al., 2004), in the chi-squared
  geometry of correspondence analysis, by the batch or the online
  algorithm ([\#17](https://github.com/fabrice-rossi/yasomi/issues/17)).
  The `"labels"` display of
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  writes the rows and the columns in two colours, and
  [`augment()`](https://generics.r-lib.org/reference/augment.html) gives
  their units. The rows and the columns are compared with the prototypes
  on their own part of the profiles, for the quality measures too: Kaski
  and Lagus’ error measures the paths between their units on that part
  ([\#83](https://github.com/fabrice-rossi/yasomi/issues/83)).
- [`fit()`](https://generics.r-lib.org/reference/fit.html) maps the
  individuals of a survey and the levels of its factors on the same grid
  with KDISJ (Cottrell et al., 2004), given the complete disjunctive
  table built by the new
  [`disjunctive_table()`](https://fabrice-rossi.github.io/yasomi/reference/disjunctive_table.md)
  ([\#180](https://github.com/fabrice-rossi/yasomi/issues/180)). As in
  multiple correspondence analysis, every level has the same norm, and
  each individual is extended by its rarest level. The batch and the
  online algorithms are available. The `"labels"` display of
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  writes the individuals and the levels in two colours, and
  [`augment()`](https://generics.r-lib.org/reference/augment.html) gives
  their units. The new
  [`level_deviations()`](https://fabrice-rossi.github.io/yasomi/reference/level_deviations.md)
  checks that the levels lie among their individuals: it compares the
  number of individuals of each level in its unit or super-cluster with
  the number expected from its frequency.

### Online training

- [`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md)
  gives the online (stochastic) training algorithm of a map, for
  `som_model(algorithm = )`: the observations are presented one at a
  time, drawn at random with probabilities proportional to their
  weights, and the prototypes move towards each one, with a learning
  rate that decreases with the number of presentations (inverse or
  linear decay) and the radii of the annealing schedule; the single and
  Heskes’ assignment rules are available for vector data
  ([\#14](https://github.com/fabrice-rossi/yasomi/issues/14)). The
  training runs in compiled code; `keep_history` and `verbose` record
  one assignment of all the observations per radius.
- The online algorithm fits maps of dissimilarities and kernel matrices
  too, whose prototypes are linear combinations of the observations: the
  distances between the observations and the prototypes are updated
  incrementally, in O(n) operations per prototype and presentation
  (Olteanu and Villa-Vialaneix, 2015; Mariette et al., 2017)
  ([\#15](https://github.com/fabrice-rossi/yasomi/issues/15)).
- [`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)
  gains `cosine`, which normalises a kernel, or the kernel derived from
  dissimilarities, into the cosines of the angles between the
  observations in its feature space
  ([\#15](https://github.com/fabrice-rossi/yasomi/issues/15)).
- [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
  gains Letrémy’s annealing schedule (`decrease = "letremy"`), from his
  SAS programs, as in SOMbrero: the radius decreases from half the
  largest dimension of the grid to 1 in the first half of the training,
  then stays at 1/2 in the third quarter and at 0 in the last one, for
  the batch and online algorithms. With the zero-one kernel and
  Letrémy’s distance (`som_grid(distance = "letremy")`), it gives
  Letrémy’s online algorithm, which
  [`vignette("online")`](https://fabrice-rossi.github.io/yasomi/articles/online.md)
  compares with the default one
  ([\#76](https://github.com/fabrice-rossi/yasomi/issues/76)).

### Generative topographic mapping

- [`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)
  specifies a generative topographic mapping (GTM, Bishop, Svensén and
  Williams, 1998), the probabilistic counterpart of the SOM, which
  [`fit()`](https://generics.r-lib.org/reference/fit.html) fits to
  vector data by the EM algorithm: a mixture of Gaussians centred on the
  images of the units of the grid by a smooth mapping, made of Gaussian
  basis functions centred on a coarser grid (`basis`, by default eight
  times coarser along each side, `width`) and regularised
  (`regularisation`). The grid only samples the latent space, and should
  be finer than that of a SOM of the same data. The responsibilities are
  computed by blocks of observations, with weights and missing values
  (integrated out by the EM algorithm); every prior structure serves,
  cylinders, tori and rings with periodic basis functions and spheres
  with basis functions on a coarser sphere. The initialisations of the
  SOM start it. The fit reproduces ugtm, an independent implementation
  ([\#157](https://github.com/fabrice-rossi/yasomi/issues/157)).
- A fitted GTM is a map of vector data: its best matching units are the
  modes of its responsibilities, so that
  [`predict()`](https://rdrr.io/r/stats/predict.html), the quality and
  topology measures, the super-clusters and the descriptions apply,
  except the energy and the distortion, which need a neighbourhood.
  [`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)
  gives the posterior probabilities of the units,
  [`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)
  the positions of the observations on the map,
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) the log-likelihood
  (on new data too, with [`AIC()`](https://rdrr.io/r/stats/AIC.html) and
  [`BIC()`](https://rdrr.io/r/stats/AIC.html)), and
  [`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md)
  the magnification factors of the mapping;
  [`augment()`](https://generics.r-lib.org/reference/augment.html) adds
  the posterior means and the log-likelihood of each observation,
  [`glance()`](https://generics.r-lib.org/reference/glance.html) the
  log-likelihood, the information criteria, the variance and the
  distance between the prototypes of neighbouring units in standard
  deviations of the noise (`prototype_step`), above three of which
  [`fit()`](https://generics.r-lib.org/reference/fit.html) warns that
  the grid is too coarse for the mapping, and
  [`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md)
  follows the EM algorithm.
  [`vignette("gtm")`](https://fabrice-rossi.github.io/yasomi/articles/gtm.md)
  compares the GTM with the SOM on the countries
  ([\#157](https://github.com/fabrice-rossi/yasomi/issues/157)).
- [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  and
  [`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
  draw the displays of a GTM, its own rather than those of the SOM: the
  posterior means of the observations over the magnification factors of
  the mapping (the default), the responsibilities of the units for an
  observation, the posterior mass of the units (the hit map of a GTM),
  the magnification factors, which replace the u-matrix, the component
  planes, the prototypes, the map in the space of the data and the
  log-likelihood along the EM algorithm. The mapping is defined over the
  whole map: the magnification factors and the component planes are
  computed at the nodes of a fine grid, and the planes give the share of
  the variance of their variable explained by the map in their titles
  and fade where the observations are scarce (`fade`). The units only
  sample the latent space, and their cells mean nothing: the
  responsibilities and the mass are smoothed over half a unit spacing,
  and `form = "cells"` draws the values of the units in their cells
  ([\#157](https://github.com/fabrice-rossi/yasomi/issues/157)).
- [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)
  and
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  draw the displays of a GTM as interactive figures
  ([\#157](https://github.com/fabrice-rossi/yasomi/issues/157)). The
  units of the smooth displays are not drawn: the tooltips of the units
  show at the unit nearest the pointer, with the value displayed there.
  The tooltips of the posterior means describe the observations; those
  of
  [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)
  draw a small map of their responsibilities, and a click on an
  observation of
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  draws its responsibilities on the map, smoothed in the page. The
  component planes of
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  show one variable at a time, chosen in a menu.
- The super-clusters of a GTM are drawn by its own displays in
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  and
  [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md):
  by default the posterior means of the observations, coloured by
  super-cluster, over the magnification factors with the borders of the
  super-clusters. They were drawn on the hit map and the u-matrix of a
  SOM ([\#222](https://github.com/fabrice-rossi/yasomi/issues/222)).
- [`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md)
  of a GTM and the `"surface"` display of
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  draw the landscape of its magnification factors, on a logarithmic
  scale, with the observations at their posterior means: a relief on a
  flat map, a tube on a cylinder, a ring torus on a torus and a globe on
  a sphere
  ([\#222](https://github.com/fabrice-rossi/yasomi/issues/222)).
- The component planes of a GTM take `planes` and `data`, as those of a
  SOM: a formula of training variables, drawn as the mapping, and of
  properties of the observations, drawn as the property landscapes of
  Lin et al. (2018). A number gives its mean at each place of the map,
  weighted by the responsibilities, with the share of its variance
  explained by the map in the title, computed by leave-one-out. A factor
  gives its main level, whose colour fades where the levels mix, or the
  posterior counts of its levels (`props()`, `counts()` and `bars()`).
  [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)
  draws them too, and
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  in cells when they include factors
  ([\#157](https://github.com/fabrice-rossi/yasomi/issues/157)).
- [`fit()`](https://generics.r-lib.org/reference/fit.html) fits a GTM to
  dissimilarities and to a kernel matrix too: the relational GTM of
  Gisbrecht, Mokbel and Hammer (2011), whose prototypes are combinations
  of the observations, as those of the relational and kernel SOMs. On
  the Euclidean distances between vectors, it is the GTM of the vectors.
  The dimension of the space of the data, which the variance and the
  likelihood need, is the rank of the embedding of the observations, or
  `dimension` in
  [`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md).
  `scaling = "unit_variance"` divides the dissimilarities by the square
  root of the mean variance of the embedding, and the fitted mapping is
  expressed in their units. The displays of the posterior, the
  magnification factors, the measures and the tidiers apply; the
  component planes, the prototypes and the projection need vectors
  ([\#157](https://github.com/fabrice-rossi/yasomi/issues/157)).
- [`fit()`](https://generics.r-lib.org/reference/fit.html) warns that
  the mapping of a GTM is nearly constant when its prototypes all lie
  within half a standard deviation of the noise of their mean: the prior
  of the mapping is then too strong for the scale of the data, which
  should be scaled
  ([\#157](https://github.com/fabrice-rossi/yasomi/issues/157)).
- [`fit()`](https://generics.r-lib.org/reference/fit.html) fits a GTM to
  principal coordinates
  ([`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md)):
  the GTM of vector data fitted to the coordinates, so that the cost of
  an iteration grows with their number, not with the number of
  variables. As a map of principal coordinates, it shows its prototypes
  in the original variables: its component planes, in cells or smooth,
  and their tooltips draw the mapping in these variables, and the R
  squared of the planes is the share of the variance of the projections
  of the observations.
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md),
  [`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)
  and [`logLik()`](https://rdrr.io/r/stats/logLik.html) reduce new data
  on the same axes
  ([\#157](https://github.com/fabrice-rossi/yasomi/issues/157)).
- The component planes of a GTM take `new_data`: the terms of `planes`
  evaluated on observations then describe new observations, whose
  variables `data` gives, and the planes fade where they are scarce. A
  collection projected onto the map gives its property landscapes, and
  two collections stacked give their comparative landscape by
  `main(collection, balanced = TRUE)` (Lin et al., 2018).
  [`vignette("gtm")`](https://fabrice-rossi.github.io/yasomi/articles/gtm.md)
  compares the countries with missing values with the complete ones
  ([\#157](https://github.com/fabrice-rossi/yasomi/issues/157)).
- [`predict()`](https://rdrr.io/r/stats/predict.html) of a GTM gives the
  posterior mean and the log-likelihood of each new observation, besides
  its unit, as
  [`augment()`](https://generics.r-lib.org/reference/augment.html) does
  for the training observations. New observations of low log-likelihood
  are badly represented by the map
  ([\#157](https://github.com/fabrice-rossi/yasomi/issues/157)).
- [`fit()`](https://generics.r-lib.org/reference/fit.html) fits a GTM to
  a data frame with factors and to a formula, as it fits a SOM:
  [`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)
  gains `factors` and `ordered`, the coding of the factors by weighted
  indicators or integer codes.
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md),
  [`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)
  and [`logLik()`](https://rdrr.io/r/stats/logLik.html) take new data as
  the training data,
  [`augment()`](https://generics.r-lib.org/reference/augment.html) gives
  the variables as they were given and
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) the
  proportions of the levels. The Gaussian noise of the model is an
  approximation for the indicators: the proportions of the levels given
  by the mapping sum to 1 but can leave the interval from 0 to 1
  ([\#226](https://github.com/fabrice-rossi/yasomi/issues/226)).
- The component planes of a GTM fitted with factors show one plane per
  variable, as those of a SOM: a factor is drawn whole from the
  proportions of its levels given by the mapping, as its main level, in
  bars or with a plane per level (`form`), with the share of the
  variance of its indicators that the map explains in its title.
  `planes` mixes these variables with property landscapes, and
  [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)
  and
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  draw them too, the latter in cells.
  [`vignette("gtm")`](https://fabrice-rossi.github.io/yasomi/articles/gtm.md)
  fits a GTM to the indicators, the region and the income group of the
  countries
  ([\#226](https://github.com/fabrice-rossi/yasomi/issues/226)).
- The smooth component planes of a GTM on a sphere no longer fail when
  the posterior mass is nowhere below half its mean, so that nothing is
  faded.
- [`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)
  gains `factors = "multinomial"`, the generalised GTM of
  Randrianandrasana, Mumtaz and Nabney (2015): the numerical variables
  keep their Gaussian noise and each factor has a multinomial
  distribution, whose probabilities the mapping gives through a softmax,
  so that they stay between 0 and 1. The update of these probabilities
  uses the quadratic bound of Böhning (1992), which needs no learning
  rate and cannot decrease the penalised log-likelihood. The functions
  for fitted maps follow the model: the squared distance between an
  observation and a prototype is its deviance, so that the best matching
  unit is the most probable one, and the magnification factors follow
  its Fisher information.
  [`predict()`](https://rdrr.io/r/stats/predict.html), the tidiers,
  [`som_impute()`](https://fabrice-rossi.github.io/yasomi/reference/som_impute.md),
  [`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
  and the displays work as for the other GTMs.
  [`vignette("gtm")`](https://fabrice-rossi.github.io/yasomi/articles/gtm.md)
  compares it with the coded factors on the countries, and
  [`vignette("gtm-explained")`](https://fabrice-rossi.github.io/yasomi/articles/gtm-explained.md)
  fits it to two factors on a latent line: the mapping as a curve in the
  triangles of their levels, the responsibilities of the cells of their
  table, and what a map of two factors can show
  ([\#227](https://github.com/fabrice-rossi/yasomi/issues/227)).
- A GTM with multinomial factors uses only what its model defines: the
  deviance of an observation at a latent point, and a metric between
  neighbouring latent points. The model defines no distance between
  distant prototypes nor between two observations, and what needs one
  stops with an error of class `"yasomi_error_unsupported"`:
  [`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md),
  [`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)
  unless the groups are given and the
  [`summary()`](https://rdrr.io/r/base/summary.html) of super-clusters,
  [`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)
  (`NA` in
  [`glance()`](https://generics.r-lib.org/reference/glance.html)),
  [`topographic_product()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_product.md),
  [`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md)
  and
  [`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md)
  of the map, the measures `"kaski_lagus_error"` and `"spread"` of
  [`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md),
  and the `"projection"` display. A GTM of coded factors has them all.
  Definitions that follow from the likelihood are planned
  ([\#248](https://github.com/fabrice-rossi/yasomi/issues/248),
  [\#249](https://github.com/fabrice-rossi/yasomi/issues/249)).
- Data with factors only are fitted by a GTM with multinomial factors as
  a latent trait model (Kabán and Girolami 2001), without Gaussian
  noise: `beta` is 1 by convention, and a warning of class
  `"yasomi_warning_latent_trait"` says so once every eight hours. A
  latent trait model of its own, with other distributions, is planned
  ([\#250](https://github.com/fabrice-rossi/yasomi/issues/250)).
- A GTM has no u-matrix, gradient field, smoothed hits, P-matrix nor
  U\*-matrix: its latent points sample a continuous mapping and its
  model is a density, so that its magnification factors and its
  posterior mass take their place.
  [`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md),
  [`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md),
  [`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md),
  [`smoothed_hits()`](https://fabrice-rossi.github.io/yasomi/reference/smoothed_hits.md),
  [`p_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md)
  and
  [`u_star_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md)
  stop with an error of class `"yasomi_error_unsupported"` for a GTM, as
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  of the distances between its prototypes, which have the class
  `"gtm_prototype_dist"`
  ([\#249](https://github.com/fabrice-rossi/yasomi/issues/249)).
- [`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)
  gains `robust`, a noise robust to outliers: with `robust = TRUE` or a
  specification made by the new
  [`gtm_robust()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md),
  the noise follows Student distributions, the t-GTM of Vellido (2006),
  whose heavy tails let the outliers weigh less in the mapping and in
  the scale of the noise. The degrees of freedom are estimated with the
  other parameters by default, so that the noise of a map of data
  without outliers is close to the Gaussian one, or given. The fitted
  map has `robust_weights`, small for the outliers, and `nu`. The robust
  noise applies to vector data, with missing values and weights, to
  dissimilarities, to kernels and to the numerical variables of data
  with multinomial factors. Two parts are not in the paper. With few
  observations and heavy tails, the likelihood of such a model can be
  unbounded: the estimated degrees of freedom stay above this limit, and
  [`fit()`](https://generics.r-lib.org/reference/fit.html) warns about
  given ones under it. The initialisation of a robust GTM weights the
  observations by a first Student fit of all of them, as outliers
  grouped on one side of the data turn the principal axes, and a map
  started across them stays there whatever its noise.
  [`vignette("gtm")`](https://fabrice-rossi.github.io/yasomi/articles/gtm.md)
  fits it to the countries and
  [`vignette("gtm-explained")`](https://fabrice-rossi.github.io/yasomi/articles/gtm-explained.md)
  to a curve with outliers
  ([\#228](https://github.com/fabrice-rossi/yasomi/issues/228)).
- [`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)
  gains `saliency`, the saliency of the variables: with
  `saliency = TRUE` or a specification made by the new
  [`gtm_saliency()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md),
  each variable has a variance of the noise of its own and a saliency,
  the probability that its values are related to the map. This is the
  feature saliency of Law, Figueiredo and Jain (2004), which Maniyar and
  Nabney (2006) and Vellido (2006) applied to the GTM. A variable
  unrelated to the others gets a saliency close to 0 and no longer
  shapes the map. The saliencies are estimated with the other
  parameters, by the penalised update of Law, Figueiredo and Jain by
  default, or given: `gtm_saliency(1)` is a GTM with a variance per
  variable, and a saliency of 0 leaves a variable out of the map. The
  fitted map has `saliency`, `variances`, `common` and
  `saliency_history`, and `autoplot(type = "saliency")` draws the
  saliencies, their history or the share of the variance of each
  variable that the map explains. The outputs of the map follow the
  model, as those of a GTM with multinomial factors. The model departs
  from the published ones in two ways, as their likelihood is unbounded:
  the distribution of the values that the map does not explain is that
  of all the observations of the variable, not an estimated one, and the
  variances have a weak prior.
  [`?gtm_saliency`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md)
  says what a saliency does not tell: a variable with two modes or tied
  values has an intermediate saliency without any relation to the map,
  and small samples give uncertain saliencies. The saliencies are for
  numerical variables with Gaussian noise.
  [`vignette("gtm")`](https://fabrice-rossi.github.io/yasomi/articles/gtm.md)
  shows them on the countries with five added noise variables, beside
  the sparse weights of a self-organising map
  ([\#229](https://github.com/fabrice-rossi/yasomi/issues/229)).
- The functions shared with the self-organising maps use the
  responsibilities of a GTM, where they placed each observation in its
  most probable unit
  ([\#230](https://github.com/fabrice-rossi/yasomi/issues/230)):
  - [`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
    and
    [`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md)
    share each observation among the units, or the super-clusters, by
    its responsibilities: the sizes, means and test values of the groups
    are weighted by them, and so are the correlation ratio and
    Cramér’s V. With the most probable units, a variable of pure noise
    had a mean correlation ratio of 0.54 with the 192 units of a GTM of
    iris, against 0.10 now. Both need the training data
    (`keep_data = TRUE`);
  - [`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)
    of the super-clusters of a GTM gives their probabilities for each
    observation, the sums of the responsibilities of their units. The
    super-cluster of an observation is its most probable one, which is
    not always that of its most probable unit: in
    [`predict()`](https://rdrr.io/r/stats/predict.html) (with the new
    column `.probability`),
    [`summary()`](https://rdrr.io/r/base/summary.html),
    [`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
    and the colours of the posterior means;
  - [`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)
    takes a `gtm_model`: two observations are neighbours when their
    posterior means are at most `radius` apart in the latent space (a
    tenth of the diameter of the grid by default), and the mean
    log-likelihood in and out of the bag is measured beside the
    quantisation error. Its `"stability"` display draws the posterior
    means coloured by the stability of the observations;
  - `som_plotly(type = "projection", animate = TRUE)` replays the
    training of a GTM fitted with `keep_history = TRUE`, at most 100 of
    its iterations, with the log-likelihood of each;
  - [`fit()`](https://generics.r-lib.org/reference/fit.html) of a
    `gtm_model` takes a list of dissimilarities, combined with weights
    1, and a Nyström approximation
    ([`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md)),
    to whose coordinates the GTM of vector data is fitted.
- [`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md)
  has a new column `chance`, the mean association under the permutations
  of its test, for every map: an association is read against it, as many
  small groups explain much of the variance of any variable
  ([\#230](https://github.com/fabrice-rossi/yasomi/issues/230)).
- The E step of a GTM is compiled and uses the threads of the option
  `yasomi.threads`
  ([\#230](https://github.com/fabrice-rossi/yasomi/issues/230)): the
  fitted maps are the same, to the last digit, and a fit to 5000
  observations of 50 variables on 720 latent points takes 5.4 s instead
  of 8.7 s on one thread, 3.6 s on four.

### Grids and preprocessing

- [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
  gains `distance`, the distance between the units: the Euclidean
  distance (default), the Manhattan distance (the number of steps
  between direct neighbours, also on hexagonal grids), the maximum
  distance (rectangular grids, square neighbourhoods) or Letrémy’s
  distance (rectangular grids: the maximum distance, with the direct
  neighbours at distance 1/2), which gives Letrémy’s neighbourhood with
  the zero-one kernel, as in his SAS programs and SOMbrero
  ([\#19](https://github.com/fabrice-rossi/yasomi/issues/19)). The
  topographic error counts as neighbours the units at distance at most
  1.
- [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
  gains `wrap`, which glues opposite edges of the map: the left and
  right edges (`wrap = "horizontal"`) or the top and bottom ones
  (`wrap = "vertical"`) make a cylinder, both (`wrap = "both"`) a torus
  ([\#85](https://github.com/fabrice-rossi/yasomi/issues/85),
  [\#97](https://github.com/fabrice-rossi/yasomi/issues/97)). Along the
  directions in which the grid wraps, every unit has the same
  neighbourhood; a single row that wraps is a ring. The distances
  between the units wrap around the glued edges, and so do the
  neighbours of the u-matrix, of the connectivity, of the topographic
  function and of the contiguous super-clusters, and the shortest paths
  of Kaski and Lagus’ error. The displays draw the grid cut along these
  edges: the borders, connections and values of the full u-matrix
  between neighbours across the edges are drawn on the edges, and the
  smooth u-matrix continues across them. The PCA initialisation lays a
  torus on a flat torus, the product of two ellipses in the planes of
  the first four principal axes, and a cylinder on an elliptic cylinder,
  in the space of the first three.
  [`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md)
  gains a `wrap` column.
- [`with_shift()`](https://fabrice-rossi.github.io/yasomi/reference/with_shift.md)
  moves the units of a ring, a cylinder or a torus around the directions
  in which it wraps, so that its displays cut it elsewhere
  ([\#162](https://github.com/fabrice-rossi/yasomi/issues/162)). By
  default, the edges of the drawing of a fitted map go along the highest
  ridges of its u-matrix, the cuts between two columns and between two
  rows whose neighbouring prototypes are the most distant on average, so
  that the clusters are not split between the edges. The map itself is
  unchanged. A hexagonal cylinder that wraps vertically moves by an even
  number of rows: its rows alternate.
- [`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md)
  creates a spherical prior structure, a geodesic grid: the faces of an
  icosahedron divided into triangles, projected onto a sphere, whose (10
  f^2 + 2) units have six neighbours each, except twelve with five
  ([\#93](https://github.com/fabrice-rossi/yasomi/issues/93)). The
  distances between the units are those of the great circles, scaled so
  that neighbours are at distance 1 on average. All the types of data,
  algorithms, measures and displays work on a sphere: the PCA
  initialisation lays it on the ellipsoid of the first three principal
  axes, and the displays on the grid draw it on a map of the world with
  the Equal Earth projection, which keeps the areas, cut along a
  meridian.
  [`with_projection()`](https://fabrice-rossi.github.io/yasomi/reference/with_projection.md)
  changes the centre of the map, or its projection, given as a PROJ
  string computed by the sf package (in Suggests). The landscape of the
  u-matrix (`som_plotly(type = "surface")`,
  [`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md))
  is a globe, the u-matrix smoothed over the sphere, without relief
  unless
  [`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md)
  raises it.
- [`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md)
  suggests the dimensions of a grid for data, as the SOM Toolbox for
  Matlab does: by default 5 sqrt(n) units for n observations, with sides
  in the ratio of the standard deviations of the data along their first
  two principal axes (principal component analysis, classical
  multidimensional scaling or kernel principal component analysis, as
  the PCA initialisation), corrected for the spacing of the rows of
  hexagonal grids
  ([\#86](https://github.com/fabrice-rossi/yasomi/issues/86)).
- [`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md)
  suggests cylinders and tori (`wrap`), in the proportions of the
  ellipses and of the segment on which the PCA initialisation lays them:
  the perimeter of the ellipse of a cylinder against its length, the
  perimeters of the two ellipses of a torus. The dimensions are then
  adjusted so that the grid can wrap.
- [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
  gains `scaling`, which centres the variables of vector data
  (`"centre"`) and scales them to unit variance (`"unit_variance"`)
  before the training, with weighted means and standard deviations; the
  fitted map keeps them in its `scaling` component, and
  [`predict()`](https://rdrr.io/r/stats/predict.html) and the measures
  computed on new data scale the new data in the same way
  ([\#19](https://github.com/fabrice-rossi/yasomi/issues/19)).
- [`som_init_layout()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
  starts a map from a layout of the observations in the plane computed
  beforehand (UMAP, t-SNE, multidimensional scaling, another map): the
  layout is turned onto its principal axes and stretched onto the grid,
  and each unit starts from the weighted mean of its nearest
  observations there, for the three types of data and contingency
  tables. The map starts organised, and a short training from a small
  radius refines it
  ([\#170](https://github.com/fabrice-rossi/yasomi/issues/170)).
- `som_init_random("kmeans++")` draws the initial prototypes by the
  seeding of k-means++ (Arthur and Vassilvitskii, 2007): observations
  spread over the data, each drawn with a probability proportional to
  its squared distance to the closest one already drawn. `candidates`
  gives the greedy variant of scikit-learn. It is the new default
  initialisation of
  [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md),
  for vector and kernel data alike, and it can start a map of any type
  of data.

### Factors and formulas

- [`fit()`](https://generics.r-lib.org/reference/fit.html) codes the
  factors of a data frame, and its character and logical columns, by the
  indicators of all their levels, and takes a one-sided formula, as
  [`lm()`](https://rdrr.io/r/stats/lm.html):
  `fit(model, ~ log(gdp) + fertility + region, data = df)`, or
  `fit(model, formula, data)`, the order of tidyclust. The formula
  cannot contain interactions; missing values are kept. The map keeps
  the coding (its `coding` component), and
  [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`augment()`](https://generics.r-lib.org/reference/augment.html) and
  the measures on new data code them in the same way, evaluating the
  formula; a level absent from the training data becomes a missing
  value, with a warning of class `yasomi_warning_novel_level`
  ([\#152](https://github.com/fabrice-rossi/yasomi/issues/152)).
- `som_model(factors = )` weighs the indicators of the factors:
  `"balanced"` (default), so that every factor has the total variance of
  a standardised variable, `"raw"`, `"standardised"` or `"famd"`, the
  coding of the factorial analysis of mixed data. `scaling` scales the
  numerical variables only. `som_model(ordered = "integer")` codes the
  ordered factors by their integer codes instead of indicators
  ([\#152](https://github.com/fabrice-rossi/yasomi/issues/152)).
- The `"yasomi"` engine of
  [`som_clust()`](https://fabrice-rossi.github.io/yasomi/reference/som_clust.md)
  receives the factors (`predictor_indicators = "none"`) and codes them
  as [`fit()`](https://generics.r-lib.org/reference/fit.html) does: by
  balanced indicators by default, instead of the raw indicators of
  [\#154](https://github.com/fabrice-rossi/yasomi/issues/154); `factors`
  and `ordered` are engine arguments, and the indicators made by a
  recipe are used as they are
  ([\#152](https://github.com/fabrice-rossi/yasomi/issues/152)).
- [`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
  and
  [`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)
  take data frames with factors too, and
  [`suggest_grid()`](https://fabrice-rossi.github.io/yasomi/reference/suggest_grid.md),
  with arguments `factors` and `ordered`.
- The tools that work variable by variable take the variables of the
  user, a factor or a term of the formula as a whole: with
  `som_batch(adaptive = TRUE)`, the indicators of a factor share one
  weight, and groups are given per variable;
  [`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)
  permutes a factor as a whole;
  [`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
  and
  [`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md)
  describe the factors of the training data by their levels;
  [`som_impute()`](https://fabrice-rossi.github.io/yasomi/reference/som_impute.md)
  gives back the variables, a missing factor taking the level of largest
  proportion in the prototype
  ([\#152](https://github.com/fabrice-rossi/yasomi/issues/152)).
- [`augment()`](https://generics.r-lib.org/reference/augment.html) and
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) give the
  training observations and the prototypes in the units of the data, not
  as the map keeps them: the scaling of the map undone (also for
  numerical data scaled by `scaling`), the variables of a formula being
  its terms,
  [`augment()`](https://generics.r-lib.org/reference/augment.html)
  giving the factors back and
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) the
  proportions of their levels around each unit. The centroids of
  [`tidyclust::extract_centroids()`](https://tidyclust.tidymodels.org/reference/extract_centroids.html)
  and the sums of squares of tidyclust are in the same units: with
  `scaling`, the metrics of tidyclust on new data compared them with
  scaled prototypes
  ([\#152](https://github.com/fabrice-rossi/yasomi/issues/152)).
- The k-means takes factors and formulas too:
  [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)
  gains the arguments `scaling`, `factors` and `ordered` of
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
  and [`fit()`](https://generics.r-lib.org/reference/fit.html) of a
  k-means takes a formula. The prototype of a factor holds the
  frequencies of its levels in the cluster
  ([\#181](https://github.com/fabrice-rossi/yasomi/issues/181)).
- The k-means is trained by the algorithm of the maps, as a map without
  neighbourhood
  ([\#223](https://github.com/fabrice-rossi/yasomi/issues/223)):
  - [`fit()`](https://generics.r-lib.org/reference/fit.html) applies it
    to all the data of a map except tables: vectors with missing values,
    dissimilarities (one or several), Nyström approximations and
    principal coordinates, besides complete vectors and kernels;
  - `kmeans_model(algorithm = )` takes
    [`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
    with its robust updates and its adaptive weights;
  - [`fit()`](https://generics.r-lib.org/reference/fit.html) draws the
    initial prototypes `n_init` times, ten by default, and keeps the
    best clustering; its `starts` component describes them. A robust
    k-means starts by default from k-means++ with capped distances (see
    below), as k-means++ draws the outliers, and chooses its best start
    by a robust error;
  - `keep_history = TRUE` keeps the prototypes of each iteration.
- `som_init_random("kmeans++", cap = )` caps the squared distances of
  k-means++ at one of their quantiles, so that outliers are drawn no
  more often than the other observations far from the prototypes already
  drawn (a simpler form of the seeding of Bhaskara, Vadgama and Xu,
  2019). With `cap = 0.2`, the default of a robust k-means, the seeding
  is as good as k-means++ on data without outliers
  ([\#234](https://github.com/fabrice-rossi/yasomi/issues/234)).
- A k-means takes the sparse adaptive weights of the maps,
  `som_adaptive(sparse = TRUE)`, which leave out the variables that its
  clusters do not separate more than chance
  ([\#231](https://github.com/fabrice-rossi/yasomi/issues/231)). The
  best of its starts selects the variables, then a k-means of the
  variables kept, with equal weights, is fitted from new starts. The
  best of several starts keeps fewer noise variables:
  [`fit()`](https://generics.r-lib.org/reference/fit.html) warns when
  the sparse weights have fewer than five random starts.
- A k-means is described as a map
  ([\#224](https://github.com/fabrice-rossi/yasomi/issues/224)):
  [`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md),
  [`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md),
  [`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md),
  [`som_impute()`](https://fabrice-rossi.github.io/yasomi/reference/som_impute.md),
  [`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md),
  [`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)
  and
  [`project_graph()`](https://fabrice-rossi.github.io/yasomi/reference/project_graph.md)
  accept a k-means, whose clusters are then the units.
  [`summary()`](https://rdrr.io/r/base/summary.html) of a k-means gives
  the dispersion of each cluster, the proportion of variance that the
  clusters explain, the pseudo-F statistic and the analysis of variance
  of each variable.
- [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  and
  [`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
  draw a k-means by charts of its clusters
  ([\#224](https://github.com/fabrice-rossi/yasomi/issues/224)): the
  bars of their description (`"bars"`, the default), the profiles of
  their observations with their means (`"profiles"`), their sizes, which
  a factor can split (`"sizes"`), the projection on the principal axes,
  the training and the adaptive weights. The super-clusters of a map
  have the same `"bars"` and `"profiles"` displays.
- [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  and
  [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)
  draw these charts too, for a k-means, for super-clusters and for the
  `"bars"` of a description, with tooltips giving the means, the test
  values and the names of the observations
  ([\#224](https://github.com/fabrice-rossi/yasomi/issues/224)).
- [`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
  and
  [`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)
  accept a k-means, to choose its number of clusters
  ([\#225](https://github.com/fabrice-rossi/yasomi/issues/225)).
  [`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
  minimises minus the average silhouette width by default, as the
  quantisation error always prefers more clusters, and knows the
  measures `"silhouette"`, `"explained_variance"`, `"pseudo_f"` and
  `"size"`.
  [`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)
  measures by bootstrap how often the observations of a cluster stay
  together, and the stability of each cluster (Hennig, 2007).
- A new article of the site, “k-means clustering”, fits a k-means to the
  `countries`, describes its clusters, chooses their number and compares
  the results with those of stats and flexclust
  ([\#224](https://github.com/fabrice-rossi/yasomi/issues/224),
  [\#225](https://github.com/fabrice-rossi/yasomi/issues/225)).
- The k-means behaves as the maps where it can
  ([\#221](https://github.com/fabrice-rossi/yasomi/issues/221)):
  [`update()`](https://rdrr.io/r/stats/update.html) changes a
  [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md),
  [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md)
  takes new data and other weights, and a map or a k-means starts from a
  fitted k-means
  ([`som_init_given()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)).
  [`fit()`](https://generics.r-lib.org/reference/fit.html) refuses a
  contingency table, whose raw counts it clustered silently.
- New [`predict()`](https://rdrr.io/r/stats/predict.html),
  [`augment()`](https://generics.r-lib.org/reference/augment.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`glance()`](https://generics.r-lib.org/reference/glance.html) methods
  for the k-means. [`predict()`](https://rdrr.io/r/stats/predict.html)
  assigns new observations to the clusters, coding and scaling them as
  the training data.
  [`augment()`](https://generics.r-lib.org/reference/augment.html) and
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) give the
  observations and the prototypes in the units of the data, as for a map
  ([\#181](https://github.com/fabrice-rossi/yasomi/issues/181)).

### Missing values

- Maps of vector data can be fitted to data with missing values
  (Cottrell and Letrémy, 2005): the distances between an observation and
  the prototypes are computed on its observed variables, and each
  variable of a prototype is updated from its observed values, by the
  batch and the online algorithms (in compiled code). The
  initialisations replace the missing values by the means of their
  variables; [`predict()`](https://rdrr.io/r/stats/predict.html) and the
  quality measures accept new data with missing values
  ([\#18](https://github.com/fabrice-rossi/yasomi/issues/18)).
- [`som_impute()`](https://fabrice-rossi.github.io/yasomi/reference/som_impute.md)
  fills the missing values of the training data or of new data with the
  corresponding values of the prototypes of their best matching units
  ([\#18](https://github.com/fabrice-rossi/yasomi/issues/18)).
- The error on missing values, raised by the k-means and by the measures
  of a projection, counts the observations that have some. It counted
  the missing values, and a missing factor gives one per level
  ([\#181](https://github.com/fabrice-rossi/yasomi/issues/181)).

### Robust maps

- [`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md)
  gains `robust`, which takes the robust updates specified by
  `som_robust(method, tuning)` (or `TRUE` for its default,
  [\#218](https://github.com/fabrice-rossi/yasomi/issues/218)): the
  batch updates of maps of vector, dissimilarity and kernel data become
  those of M-estimators, computed by iteratively reweighted means
  (López-Rubio et al., 2015), with Huber’s weights, Tukey’s biweight or
  the weights of spatial medians (`"absolute"`); the fitted map holds
  the robust weights of the observations, which point at its outliers
  ([\#63](https://github.com/fabrice-rossi/yasomi/issues/63)). For
  dissimilarities and kernels, the robust maps are those of the vector
  data that the dissimilarities or the kernel describe: for a kernel,
  the prototypes are M-estimators in its feature space (Kim and Scott,
  2012).
- `som_robust("median")` makes the prototypes of vector data
  coordinate-wise medians: each variable of a prototype is the median of
  this variable over the observations, weighted by the influences of
  their units, which minimises the sum of their absolute differences.
  The observations are still assigned by the Euclidean distance. The
  medians are computed in compiled code, from the observed values of
  each variable sorted once, in parallel over the units
  ([\#208](https://github.com/fabrice-rossi/yasomi/issues/208)).
- [`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md)
  gains `adaptive`, which takes the adaptive weights specified by
  [`som_adaptive()`](https://fabrice-rossi.github.io/yasomi/reference/som_adaptive.md)
  (or `TRUE` for its default,
  [\#218](https://github.com/fabrice-rossi/yasomi/issues/218)) and
  adapts the weights of the variables of vector data during the batch
  training, by the closed form of de Carvalho et al. (2016) (weights of
  product 1): the variables that organise the map receive large weights.
  The fitted map holds them in `variable_weights` and lives in the space
  of the weighted variables, so that
  [`predict()`](https://rdrr.io/r/stats/predict.html) and the quality
  measures use the weighted distances; `som_adaptive(groups = )` gives
  the group of each variable, the variables of a group sharing their
  weight ([\#64](https://github.com/fabrice-rossi/yasomi/issues/64)).
  The weights start inversely proportional to the variances of the
  variables (or groups), with a product of 1, and the initialisation is
  computed on the variables weighted in the same way: the map does not
  depend on the units of the variables
  ([\#215](https://github.com/fabrice-rossi/yasomi/issues/215)). The
  documentation explains when a variable takes almost all the weight,
  and how to remove noise variables before the training. The fitted map
  holds the history of the weights (`weight_history`), and
  `autoplot(type = "weights")` draws the share of each variable, group
  or dissimilarity in the dispersion of the weighted data, along the
  training or at its end
  ([\#218](https://github.com/fabrice-rossi/yasomi/issues/218)).
- `som_adaptive(sparse = TRUE)` leaves out the variables, groups or
  dissimilarities that the map does not organise more than chance, such
  as noise variables: after each update, the between dispersion of each
  one is compared with its mean plus `margin` standard deviations under
  random permutations of its observations, computed in closed form. The
  map is then refitted with equal weights on the views kept, from its
  prototypes and a narrow neighbourhood (`refit_radius`); its `sparse`
  component describes the sparse training
  ([\#219](https://github.com/fabrice-rossi/yasomi/issues/219)).

### Dissimilarities

- [`fit()`](https://generics.r-lib.org/reference/fit.html) accepts a
  list of `"dist"` objects, several dissimilarities between the same
  observations: the *multiple* relational SOM (Olteanu and
  Villa-Vialaneix, 2015) fits the relational map of their combination,
  whose weights are adapted during the batch training with
  `som_batch(adaptive = TRUE)` (the fitted map holds them in
  `dissimilarity_weights`);
  [`predict()`](https://rdrr.io/r/stats/predict.html) then takes a list
  of matrices
  ([\#16](https://github.com/fabrice-rossi/yasomi/issues/16)). The
  adaptive weights start inversely proportional to the total dispersions
  of the dissimilarities, and so does the initialisation: the map does
  not depend on the scales of the dissimilarities
  ([\#215](https://github.com/fabrice-rossi/yasomi/issues/215)).
- [`som_median()`](https://fabrice-rossi.github.io/yasomi/reference/som_median.md)
  gives the median training algorithm of maps of dissimilarities, whose
  prototypes are observations (generalised medians, Kohonen and
  Somervuo, 2002), with the fast computation of Conan-Guez et
  al. (2006); it needs no property of the dissimilarities. A fitted
  median map is a relational map whose prototypes are single
  observations
  ([\#65](https://github.com/fabrice-rossi/yasomi/issues/65)).
- [`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)
  gains `spectrum`, which corrects the negative eigenvalues of the
  kernel matrix of non-Euclidean dissimilarities or of an indefinite
  kernel by clipping, flipping or shifting them (Schleif and Tino, 2015)
  ([\#65](https://github.com/fabrice-rossi/yasomi/issues/65)).
- [`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md)
  approximates dissimilarities or a kernel from a subset of the
  observations, the landmarks, by the Nyström method: landmark
  multidimensional scaling for dissimilarities (de Silva and Tenenbaum,
  2004; Platt, 2005), the Nyström features for a kernel (Williams and
  Seeger, 2001).
  [`fit()`](https://generics.r-lib.org/reference/fit.html) fits the map
  of vector data to the coordinates of the observations, whose cost is
  linear in the number of observations, where the relational and kernel
  maps cost its square at each iteration. The landmarks are drawn by
  k-means++ (Oglic and Gärtner, 2017) or at random, or given; for large
  data, only the dissimilarities between the landmarks and the
  observations are needed. The eigenvalues below a thousandth of the
  largest one are dropped (`tolerance`): they magnify the part of the
  dissimilarities that the landmarks do not explain.
  [`predict()`](https://rdrr.io/r/stats/predict.html) and the measures
  take the dissimilarities of new observations to the landmarks
  ([\#89](https://github.com/fabrice-rossi/yasomi/issues/89)).

### Speed

- The best matching units of vector data are searched in parallel with
  OpenMP, in the batch training, the assignments of the online training,
  [`predict()`](https://rdrr.io/r/stats/predict.html) and the quality
  measures, with the number of threads given by the option
  `yasomi.threads` (1 by default); the results do not depend on it
  ([\#67](https://github.com/fabrice-rossi/yasomi/issues/67)).
- The compiled loops index large matrices with 64-bit integers
  ([\#67](https://github.com/fabrice-rossi/yasomi/issues/67)).
- Large maps are much faster, with the same results
  ([\#162](https://github.com/fabrice-rossi/yasomi/issues/162)). On a
  torus of 4000 units:
  [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
  takes 0.7 s instead of 5 s; the batch training computes the
  neighbourhood kernel once for each distinct distance between units and
  updates the prototypes from the occupied units only, in parallel with
  the same option `yasomi.threads` (4.7 s instead of 38 s on 1000
  observations, 2.6 s on four threads); the neighbouring units are found
  in linear time, and the shortest paths along the grid by Dijkstra’s
  algorithm instead of Floyd and Warshall’s:
  [`connectivity()`](https://fabrice-rossi.github.io/yasomi/reference/connectivity.md)
  takes 1.8 s instead of 4 minutes,
  [`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)
  0.7 s instead of several minutes (it needs only the paths from the
  best matching units), the u-matrix 0.4 s instead of 7 s, the smooth
  u-matrix 1.9 s instead of 8 s, and
  [`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md),
  computed by blocks of units, 4.9 s and 0.7 GB instead of 13 s and 6.8
  GB. The search of the best matching units of vector data starts from
  the previous winner of each observation and abandons the distance of a
  unit as soon as it exceeds the best one (partial distance search), on
  copies of the data and the prototypes stored by rows: on 10000
  observations of 50 variables, the same torus is fitted in 97 s instead
  of 199 s, 29 s on four threads. The contiguous super-clusters
  (`super_cluster(contiguous = TRUE)`) keep the closest neighbour of
  each group instead of scanning all the pairs of groups at each merge:
  0.24 s instead of 9 s on 1040 units, 1.5 s on 4000 units.
- The distances between the observations and the prototypes of vector
  data are computed in compiled code, in parallel with the option
  `yasomi.threads`, with the same values
  ([\#169](https://github.com/fabrice-rossi/yasomi/issues/169)). They
  serve [`predict()`](https://rdrr.io/r/stats/predict.html), the
  quality, topology and density measures, and the displays built on
  them: on 5620 observations of 64 variables and a map of 4000 units,
  [`p_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md)
  and
  [`smoothed_hits()`](https://fabrice-rossi.github.io/yasomi/reference/smoothed_hits.md)
  take about 1 s instead of 18 s.
- The search of the best matching units of vector data abandons a unit
  on its partial sums over the variables in decreasing order of
  variance, which grow fastest, and still computes the distances that
  decide in the order of the variables, so that the results do not
  change ([\#169](https://github.com/fabrice-rossi/yasomi/issues/169)).
  The training is faster when the first variables vary least, as the
  blank border pixels of images: 25 s instead of 35 s on the 5620 digits
  of optdigits (64 pixels), on a torus of 4000 units and four threads.
- [`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
  computes the principal axes of more than 2000 observations of
  dissimilarities or of a kernel, or of more than 2000 variables, by a
  randomised algorithm (Halko, Martinsson and Tropp, 2011), within 1e-4
  radian of the exact axes: 2.8 s instead of 35 s on the Manhattan
  distances of 8000 pen digits. Its new argument `method` chooses the
  `"exact"` or the `"randomised"` axes, `"auto"` by default. The random
  start of the algorithm is fixed: the maps stay deterministic, and the
  random numbers of the session are left alone
  ([\#89](https://github.com/fabrice-rossi/yasomi/issues/89)).
- [`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md)
  reduces vector data with many variables to their leading principal
  coordinates, computed by the same randomised algorithm without forming
  the covariance matrix. It takes dense data and the matrices of the
  Matrix package: a sparse matrix, such as documents described by their
  terms, is never made dense. 100 coordinates of a sparse matrix of
  20000 rows and 50000 columns, with two million non-zero values, take 7
  s; the dense matrix would take 8 GB.
  [`fit()`](https://generics.r-lib.org/reference/fit.html) fits the map
  of vector data to the coordinates, and
  [`predict()`](https://rdrr.io/r/stats/predict.html) and the measures
  reduce new data on the same axes.
  [`fit()`](https://generics.r-lib.org/reference/fit.html) refuses a
  matrix of the Matrix package and points to
  [`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md)
  ([\#67](https://github.com/fabrice-rossi/yasomi/issues/67)).
- [`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md)
  computes the exact principal axes by
  [`eigen()`](https://rdrr.io/r/base/eigen.html) when the data have at
  most 2000 variables or 2000 observations (`method`), on the covariance
  matrix or on the scalar products of the observations, and `share`
  keeps the coordinates holding a share of the variance. A map fitted to
  reduced data shows its prototypes in the original variables: its
  component planes and glyphs, the training variables of `planes`,
  [`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md),
  [`prototype_images()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_images.md)
  and [`tidy()`](https://generics.r-lib.org/reference/tidy.html) use
  them, as for a map fitted to the data themselves. Reducing smaller
  data to the coordinates that hold most of their variance thus changes
  the fit, not the displays. The observations drawn in the glyphs of the
  tooltips (`"data"`) are their projections on the principal axes.
- The glyphs of the tooltips of
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  and
  [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)
  draw the prototypes on at most 100 variables: on a map of more
  variables, such as documents, the component planes draw the glyphs of
  the variables of their planes, and the other displays leave the glyph
  out (with a warning when `tooltip` asks for it). The tooltips of a map
  of 29338 words held all its prototypes, 60 MB per figure.

### Super-clusters

- [`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)
  groups the units of a fitted map into super-clusters by a hierarchical
  clustering of their prototypes (Ward’s criterion or the complete,
  average or single linkage), for the three types of data, cut into `k`
  super-clusters or at a height, or takes a clustering of the units
  given by the user
  ([\#20](https://github.com/fabrice-rossi/yasomi/issues/20)). With
  `contiguous = TRUE`, only super-clusters of neighbouring units are
  merged, so that each one is a connected region of the grid.
- [`summary()`](https://rdrr.io/r/base/summary.html) of the
  super-clusters gives the proportion of variance of the observations
  they explain (computed from the distances, for the three types of
  data), their pseudo-F statistic and, for vector data, the analysis of
  variance of each variable
  ([\#20](https://github.com/fabrice-rossi/yasomi/issues/20));
  [`predict()`](https://rdrr.io/r/stats/predict.html) gives the
  super-clusters of new observations.
- [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  of the super-clusters draws the hit map coloured by super-cluster, or
  any display of the map on the grid, with thick borders between the
  super-clusters, the dendrogram, coloured by super-cluster, and the
  explained variance against the number of super-clusters
  ([\#20](https://github.com/fabrice-rossi/yasomi/issues/20)).
- [`grid_borders()`](https://fabrice-rossi.github.io/yasomi/reference/grid_borders.md)
  gives the sides between cells of neighbouring units of different
  groups, and the `borders` argument of
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  draws them over the hit map, the u-matrix, the component planes and
  the glyphs of a map
  ([\#20](https://github.com/fabrice-rossi/yasomi/issues/20)).

### Reliability of a map

- [`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)
  fits a map to bootstrap samples of the data (de Bodt, Cottrell and
  Verleysen, 2002) and measures how often the pairs of observations stay
  neighbours on the map, compared with chance, the stability of the
  neighbourhood of each observation, the quantisation errors in and out
  of the bag and, with a function that groups the units, the stability
  of the super-clusters (Jaccard similarities, Hennig, 2007)
  ([\#62](https://github.com/fabrice-rossi/yasomi/issues/62)).
  [`glance()`](https://generics.r-lib.org/reference/glance.html)
  summarises it in one row, to compare maps of different sizes;
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  draws the stability of the units on the hit map, the bootstrap errors
  and the stability of the super-clusters.
- [`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)
  also measures the topology preservation of the bootstrap maps: their
  topographic errors and errors of Kaski and Lagus in and out of the bag
  (`measures`, all the errors by default).
  [`glance()`](https://generics.r-lib.org/reference/glance.html) gives
  each error on the reference map and its means in and out of the bag
  (`quantisation_error_in_bag`, `topographic_error_out_of_bag`, …), and
  `autoplot(type = "errors")` draws one panel per error
  ([\#87](https://github.com/fabrice-rossi/yasomi/issues/87)).

### Quality and diagnostics of a map

- [`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md)
  computes the topographic error of a map (the proportion of the
  observations whose best and second best matching units are not
  neighbours) and
  [`som_energy()`](https://fabrice-rossi.github.io/yasomi/reference/som_energy.md)
  its energy (Heskes’ criterion, the error minimised by the batch
  algorithm with Heskes’ rule), for the three types of data, on the
  training data or on new data;
  [`glance()`](https://generics.r-lib.org/reference/glance.html) reports
  both ([\#21](https://github.com/fabrice-rossi/yasomi/issues/21)).

- [`fit()`](https://generics.r-lib.org/reference/fit.html) keeps the
  prototypes used by each assignment of the training with
  `keep_history = TRUE`;
  [`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md)
  then gives the quantisation, topographic and Kaski-Lagus errors and
  the energy along the training, and its
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  method, or `autoplot(map, type = "training")`, displays them with the
  radius ([\#21](https://github.com/fabrice-rossi/yasomi/issues/21)). On
  request, it gives the spread of the prototypes too
  (`measures = "spread"`), which shows how the default initial radius
  contracts the map in the first updates before it unfolds; the
  documentation of
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
  and
  [`vignette("quality")`](https://fabrice-rossi.github.io/yasomi/articles/quality.md)
  explain this contraction, which keeps the arrangement of a PCA
  initialisation and organises a random one, so that the default initial
  radius is kept
  ([\#75](https://github.com/fabrice-rossi/yasomi/issues/75)).

- [`distortion_decomposition()`](https://fabrice-rossi.github.io/yasomi/reference/distortion_decomposition.md)
  computes the distortion of a map, in which each observation is
  represented by the neighbourhood of its best matching unit, and splits
  it exactly into three terms, unit by unit (Vesanto, Sulkava and
  Hollmén, 2003): the local data variance, which measures the
  quantisation of the data, the neighbourhood variance, which measures
  the cost of the organisation of the map, and the neighbourhood bias,
  for the three types of data and for maps of contingency tables, with
  missing values too.
  [`glance()`](https://generics.r-lib.org/reference/glance.html) gives
  the totals with the radius, the kernel and its normalisation,
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) the terms
  of the units, and
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  draws them on the grid.
  [`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md)
  follows the distortion and its terms on request (`"distortion"`,
  `"local_variance"`, `"neighbourhood_variance"` and
  `"neighbourhood_bias"`), and its display writes the long names of the
  measures on two lines
  ([\#108](https://github.com/fabrice-rossi/yasomi/issues/108)).

- New measures of the topology preservation of a map, for the three
  types of data
  ([\#61](https://github.com/fabrice-rossi/yasomi/issues/61)):
  [`connectivity()`](https://fabrice-rossi.github.io/yasomi/reference/connectivity.md)
  gives the connectivity matrix of the units (the strengths of the pairs
  of best and second best matching units of the observations) and the
  topology violations, which its
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  method draws on the grid (CONNvis);
  [`topographic_function()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_function.md)
  gives the profile of the violations by their lengths;
  [`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md)
  gives the trustworthiness and the continuity of the map as a
  projection, against the size of the neighbourhoods;
  [`topographic_product()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_product.md)
  compares the orders of the units in the data space and in the prior
  structure.

- [`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md)
  compares the neighbourhoods of all sizes in the data space and on the
  map by their co-ranking matrix (Lee and Verleysen, 2009, 2010): its
  curves give the overlap of the neighbourhoods, `R_NX(K)`, from 0 for a
  random projection to 1 for a perfect one, and the balance of their
  intrusions and extrusions, `B_NX(K)`, positive for a folded map. The
  ties of the map are broken at random and the curves are their exact
  expected values; the matrix is kept on request.
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) gives the
  curves, [`glance()`](https://generics.r-lib.org/reference/glance.html)
  the area under `R_NX(K)` against `log K`, the best size of the
  neighbourhoods and the mean of `B_NX(K)`, and
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  draws the curves or the matrix
  ([\#109](https://github.com/fabrice-rossi/yasomi/issues/109)).

- [`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
  takes `measures`, other measures of the maps recorded for every fit:
  by name (`"quantisation_error"`, `"topographic_error"`,
  `"kaski_lagus_error"`, `"organisation"`, the area under `R_NX(K)` of
  the co-ranking of the prototypes, and `"size"`, the number of units)
  or as functions. The Pareto front of the tuning holds the best
  compromises between the quantisation and the organisation of the map:
  the fits that no other fit beats for the criterion and every measure.
  The results give the rank of the front of each fit, and the maps of
  the first front are kept in `front_maps`.
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  draws the measures against the tuned parameters, or the front in the
  plane of two objectives (`type = "pareto"`)
  ([\#110](https://github.com/fabrice-rossi/yasomi/issues/110)).

- [`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
  cross-validates the criterion with `folds`: each fold of the
  observations is left out of a fit in turn, by zero weights, and the
  criterion is computed on the observations left out, through their
  weights; each configuration is then fitted to all the observations. It
  also tunes a GTM
  ([`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)),
  by default by the negative log-likelihood per observation, and records
  the log-likelihood (`"log_likelihood"`) as a measure.
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) of a GTM takes
  `weights`, so that it measures the observations left out. When several
  arguments are tuned,
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  draws the measures against the first one, the values of the others in
  colours ([\#157](https://github.com/fabrice-rossi/yasomi/issues/157)).

- [`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md)
  and
  [`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md)
  take `level`: `"prototypes"` compares the neighbourhoods of the
  prototypes, placed at their units, instead of those of the
  observations, which measures the organisation of the prototypes apart
  from the quantisation of the data, without the data
  ([\#109](https://github.com/fabrice-rossi/yasomi/issues/109)).

- [`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md)
  and
  [`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md)
  take `new_data`: new observations, placed at their best matching
  units, are ranked among the training observations, which measures how
  well the map places data it was not fitted to
  ([\#120](https://github.com/fabrice-rossi/yasomi/issues/120)).

- [`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md)
  and
  [`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md)
  are generics, which also measure any projection of the observations (a
  principal component analysis, multidimensional scaling, t-SNE, UMAP…),
  from their coordinates or their distances in the projection and the
  data, as a map: a map and the projections it is compared with get the
  same measures
  ([\#167](https://github.com/fabrice-rossi/yasomi/issues/167)). The
  neighbourhoods without ties in the projection are counted without the
  expectations over the ties: on 5620 observations, the co-ranking of a
  projection takes 5 s.

- The quality measures take `weights`: weights of the observations of
  `new_data` ([\#13](https://github.com/fabrice-rossi/yasomi/issues/13))
  or, without new data, weights of the training observations that
  replace those used to fit the map, so that they can be measured on a
  part of the training data, zero weights leaving observations out
  ([\#62](https://github.com/fabrice-rossi/yasomi/issues/62)).
  [`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md)
  takes the weights of the data
  ([\#13](https://github.com/fabrice-rossi/yasomi/issues/13)).

- Fitted maps and k-means clusterings keep the weights of the
  observations even with `keep_data = FALSE`: the quality measures of a
  relational map computed without the data ignored them
  ([\#13](https://github.com/fabrice-rossi/yasomi/issues/13)).

- The measures that depend on the neighbours of the units on the grid
  agree on them:
  [`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md),
  [`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md),
  [`connectivity()`](https://fabrice-rossi.github.io/yasomi/reference/connectivity.md),
  [`topographic_function()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_function.md)
  and the distances along the grid of
  `as.matrix(<som_prototype_dist>, path = TRUE)`. The neighbours of a
  unit are its four direct neighbours on a rectangular grid, whatever
  the distance of the grid, or eight with `diagonals = TRUE`, and six on
  a hexagonal grid.
  [`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md)
  and
  [`som_reliability()`](https://fabrice-rossi.github.io/yasomi/reference/som_reliability.md)
  take `diagonals` too. The topographic error counted eight neighbours
  on the grids with the maximum distance or Letrémy’s, which made it
  incomparable with that of maps trained with the Euclidean distance
  ([\#114](https://github.com/fabrice-rossi/yasomi/issues/114)).

- The documentation of
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
  and
  [`som_energy()`](https://fabrice-rossi.github.io/yasomi/reference/som_energy.md)
  states that the normalisation of the influences (`normalised = TRUE`)
  applies to Heskes’ assignment rule and to the energy only: the batch
  and online updates use the unnormalised influences, so that the energy
  can increase slightly from an epoch to the next with normalised
  influences
  ([\#68](https://github.com/fabrice-rossi/yasomi/issues/68)).

- The influences are normalised by default (`normalised = TRUE`),
  whatever the assignment rule (it was the default with Heskes’ rule
  only). With unnormalised influences, the units of the border of the
  grid, which have fewer neighbours, minimise the sums of Heskes’ rule
  more often, which biased the energy of the maps trained with the
  single rule
  ([`som_energy()`](https://fabrice-rossi.github.io/yasomi/reference/som_energy.md),
  and the energy of
  [`glance()`](https://generics.r-lib.org/reference/glance.html) and
  [`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md)),
  and their cells weigh less in the distortion
  ([`distortion_decomposition()`](https://fabrice-rossi.github.io/yasomi/reference/distortion_decomposition.md)).
  With the single rule, the normalisation changes these measures, not
  the training
  ([\#116](https://github.com/fabrice-rossi/yasomi/issues/116)).

### Interpretation of a map

- [`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
  describes each unit of a map, or each super-cluster, by the variables
  whose means (or the levels whose proportions) in its observations
  differ most from those of all the observations, with test values
  (Lebart et al., 2006) and the relative dispersion of the numerical
  variables (as LabelSOM, Rauber and Merkl, 1999): the training
  variables of a map of vector data, in their original units, or any
  variables. Its
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  method writes the characteristic variables on the map, over a light
  grid and light borders between the super-clusters
  ([\#80](https://github.com/fabrice-rossi/yasomi/issues/80)), or draws
  the test values as a heat map
  ([\#66](https://github.com/fabrice-rossi/yasomi/issues/66)). The
  labels of a super-cluster are written where its region is widest, as
  large as the region allows, so that they stay legible on large maps.
- `autoplot(describe_units(...), type = "bars")` draws one panel per
  group, with a bar per variable: the difference between the mean of the
  group and the overall mean, in standard deviations, pale when its test
  value is small. It suits a few groups, such as super-clusters or the
  clusters of a k-means.
  [`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)
  gives this difference in its new column `deviation`
  ([\#224](https://github.com/fabrice-rossi/yasomi/issues/224)).
- [`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)
  measures the importance of the variables of a map of vector data by
  permutation, as the proportion of the observations assigned to another
  unit and as the increase of the quantisation error (Scholbeck et al.,
  2023), with an
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  method ([\#66](https://github.com/fabrice-rossi/yasomi/issues/66)).
- [`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md)
  measures the association of variables with the units or the
  super-clusters of a map (correlation ratio or Cramér’s V) and tests it
  by permutation
  ([\#66](https://github.com/fabrice-rossi/yasomi/issues/66)).
- [`project_graph()`](https://fabrice-rossi.github.io/yasomi/reference/project_graph.md)
  projects a graph between the observations (an igraph object, an
  adjacency matrix or an edge list) onto the units or the super-clusters
  of a map: one vertex per non-empty unit or super-cluster, edges
  weighted by the total weight of the edges between their observations
  (Olteanu and Villa-Vialaneix, 2015). Its
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  method draws it on the map
  ([\#22](https://github.com/fabrice-rossi/yasomi/issues/22)).

### Data

- `countries`, a new dataset of 172 countries described by 19
  development indicators of the World Bank, some of them missing, with
  their region, income group, population and capital coordinates
  ([\#60](https://github.com/fabrice-rossi/yasomi/issues/60)). It is
  richer than iris and is used by the examples and the vignettes.
- `adelaide_demand`, a new dataset of the half-hourly electricity demand
  of Adelaide for two years, from the fds package: its daily curves and
  its windows of 24 hours illustrate the cylinders in
  [`vignette("structures")`](https://fabrice-rossi.github.io/yasomi/articles/structures.md)
  ([\#97](https://github.com/fabrice-rossi/yasomi/issues/97)).
- `departements`, a new dataset of the 96 départements of metropolitan
  France at the presidential election of 2022: the results of its first
  round and 107 indicators of INSEE in eleven groups (demography,
  households, activity, occupations, commuting, education, housing,
  income, economy, facilities, tourism), all at the date of the
  election. `departements_variables` describes its columns and
  `departements_adjacency` gives the pairs of neighbouring départements,
  Corsica being linked to the mainland by its ferry lines. An article of
  the website studies them with most of the methods of the package
  ([\#139](https://github.com/fabrice-rossi/yasomi/issues/139)).

### Bug fixes

- The smooth u-matrix no longer sags between the units
  ([\#206](https://github.com/fabrice-rossi/yasomi/issues/206)). It
  interpolated the mean distances of the units by Gaussian radial basis
  functions without a constant term, whose surface fell towards zero
  between the units: by about 10% of the range of the u-matrix on the
  maps of the vignettes, and from 1 to 0.69 for neighbouring prototypes
  all one apart.
  [`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md)
  now smooths the distances between neighbouring prototypes, placed at
  the middles of their segments, by a Gaussian kernel of standard
  deviation `sigma` (0.3 unit spacing by default). The surface stays
  within the range of these distances, and its ridges lie between the
  units whose prototypes are far apart. It has about four nodes per unit
  spacing by default, and `form` is gone. The landscapes of
  `som_plotly(type = "surface")` and
  [`som_rgl()`](https://fabrice-rossi.github.io/yasomi/reference/som_rgl.md),
  the globes of spheres and the tubes of cylinders and tori carry the
  same surface. The smooth u-matrix of
  [`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
  [`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html),
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  and
  [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md),
  and these landscapes, take `sigma` too: on maps with many more units
  than observations, a width of about one unit spacing shows the
  landscape, where the default surrounds each observation with a ring of
  its own
  ([`vignette("clustering")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md)).

- [`som_clust()`](https://fabrice-rossi.github.io/yasomi/reference/som_clust.md)
  codes the factors of a formula, given to
  [`fit()`](https://generics.r-lib.org/reference/fit.html) or to a
  workflow, by the indicators of all their levels: tidyclust dropped the
  first level of each factor, the reference of treatment contrasts,
  which placed it apart from the other levels
  ([\#154](https://github.com/fabrice-rossi/yasomi/issues/154)). The
  engine now codes them itself
  ([\#152](https://github.com/fabrice-rossi/yasomi/issues/152), see
  “Factors and formulas”).

- With the single assignment rule, `normalised` no longer changes the
  training, as documented: the adaptive weights of the variables and of
  several dissimilarities were computed with the normalised influences,
  and with compact kernels the normalisation changed the rounding that
  breaks the ties of collapsed units, and thus the maps
  ([\#116](https://github.com/fabrice-rossi/yasomi/issues/116)).

- [`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)
  (was `error.kaskilagus()`) on new data is correct for relational and
  kernel maps: it used the quantisation error of all the new data
  instead of the distance of each new observation to its prototype
  ([\#28](https://github.com/fabrice-rossi/yasomi/issues/28)).

- The distances between the prototypes of a kernel map are zero on the
  diagonal ([`as.matrix()`](https://rdrr.io/r/base/matrix.html) gave
  `NaN`) ([\#29](https://github.com/fabrice-rossi/yasomi/issues/29)).

- The distances between the prototypes of a fitted map are given by
  [`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md):
  the [`as.dist()`](https://rdrr.io/r/stats/dist.html) methods for
  fitted maps were never dispatched
  ([\#31](https://github.com/fabrice-rossi/yasomi/issues/31)).

- [`as.dist()`](https://rdrr.io/r/stats/dist.html) on a kernel matrix
  gives the distances induced by the kernel: the method was never
  dispatched
  ([\#31](https://github.com/fabrice-rossi/yasomi/issues/31)).

- The hit map shows the number of observations of each unit by the area
  of its cell, as documented: `hitMap()` made the side of the cell
  proportional to it
  ([\#24](https://github.com/fabrice-rossi/yasomi/issues/24)).

- [`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md)
  (was `distance.grid()`) computes the surface of the distances between
  neighbouring units on hexagonal grids with an even number of rows,
  where `distance.grid(mode = "full")` duplicated points and failed on a
  singular interpolation system, and on hexagonal grids of one row,
  where it failed
  ([\#24](https://github.com/fabrice-rossi/yasomi/issues/24)).

- The k-means records the error of its final partition when it is not
  stable after `max_iter` iterations (`batchkmeans()` dropped it from
  `errors`), and the kernel k-means with `max_iter = 1` no longer runs
  two extra iterations
  ([\#38](https://github.com/fabrice-rossi/yasomi/issues/38)).

- With the power decrease of the radii, which starts at
  `max_radius - 1`,
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
  and [`update()`](https://rdrr.io/r/stats/update.html) reject a
  `min_radius` larger than `max_radius - 1` with an explicit message;
  such a specification was accepted, and
  [`fit()`](https://generics.r-lib.org/reference/fit.html) failed with
  an unclear error on its increasing radii
  ([\#51](https://github.com/fabrice-rossi/yasomi/issues/51)).

- The relational and kernel SOMs end their training as the numerical
  SOM: the fitted map holds the prototypes to which the observations
  were last assigned. When the last radius ended with an unstable
  partition, they updated the prototypes after the last assignment, so
  that the units of the observations were not the best matching units of
  the prototypes. In the stepwise annealing mode, `max_iter = 1` no
  longer runs three epochs with the first radius, and a schedule of a
  single radius no longer fails in the continuous mode
  ([\#53](https://github.com/fabrice-rossi/yasomi/issues/53)).

- Maps with a single unit can be fitted to dissimilarities and kernel
  matrices (the training failed), and `predict(second_unit = TRUE)`
  gives `NA` as their second best matching unit (it was 0 for vector
  data) ([\#54](https://github.com/fabrice-rossi/yasomi/issues/54)).

- The training always ends with an assignment of the observations to the
  final prototypes, as in the other SOM packages: the unit of each
  observation in a fitted map is its best matching unit, as given by
  [`predict()`](https://rdrr.io/r/stats/predict.html). In the continuous
  annealing, when the last epoch did not change the partition, the
  prototypes were updated without a final assignment, so that some
  observations were not assigned to their best matching unit; the units
  and the quantisation error of such maps change
  ([\#55](https://github.com/fabrice-rossi/yasomi/issues/55)).

- The PCA initialisation handles data with a single principal axis, such
  as data of one variable, by laying the grid along this axis (it
  failed), and centres a grid with a single row or column on the second
  axis (it was shifted by two standard deviations along it). The
  prototypes of
  [`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md),
  fitted on a single row, change accordingly
  ([\#42](https://github.com/fabrice-rossi/yasomi/issues/42)).

- The k-means accepts clusters with a single observation (it failed on
  vector data), and an empty cluster keeps its prototype, which can
  attract observations again later: the kernel k-means gave it `NaN`
  coefficients and never used it again
  ([\#27](https://github.com/fabrice-rossi/yasomi/issues/27)).

- The PCA initialisation of dissimilarities gives coefficients that sum
  to one, as the relational formula needs
  ([`initial_prototypes()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
  gave coefficients over the centred observations), and given
  coefficients that do not sum to one are completed in the same way. A
  relational map trained for a single epoch therefore keeps its initial
  prototypes, as the numerical SOM does, instead of updating them once
  ([\#26](https://github.com/fabrice-rossi/yasomi/issues/26)).

- The PCA initialisations compute the same weighted principal component
  analysis for the three types of data, with the total weight as
  denominator: unit weights give the same prototypes as no weights,
  integer weights the same prototypes as replicated observations, and
  the three types give the same prototypes on equivalent data. The PCA
  of dissimilarities was not weighted correctly, the kernel PCA ignored
  the weights, and the PCA of vector data used
  [`prcomp()`](https://rdrr.io/r/stats/prcomp.html) (whose variances are
  divided by n - 1) without weights and the unbiased weighted covariance
  with weights: the initial grid of vector data is now slightly smaller,
  by a factor `sqrt((n - 1) / n)` without weights
  ([\#13](https://github.com/fabrice-rossi/yasomi/issues/13)).

- The principal axes of the PCA initialisations and of the
  `"projection"` display are oriented so that the observation farthest
  from the centre along each axis has a positive score: their signs
  depended on the linear algebra library, so that a map fitted on macOS
  or Windows could be the mirror image of the same map fitted on Linux.
  The vector, relational and kernel initialisations of equivalent data
  orient the axes in the same way, and give the same map (they could be
  mirror images).

- In relational and kernel SOMs, a unit keeps its prototype when its
  neighbourhood holds no observation (with a compactly supported
  neighbourhood, linear or zero-one), as in the numerical SOM, and can
  attract observations again later: it got `NaN` coefficients and was
  never used again, and its prototype distances were missing
  ([\#26](https://github.com/fabrice-rossi/yasomi/issues/26)).

- Maps with a single unit work: their random initialisations
  ([`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md))
  returned a vector instead of a one-row matrix, or failed, and the
  compiled training loop read this vector as a matrix of the wrong
  shape, which corrupted the memory of R; the relational and kernel
  searches of the second best matching units failed. Kaski and Lagus’
  error of a single unit is the mean distance between the observations
  and the prototype (it was missing). The compiled routines now check
  the shapes of their arguments.

- The smooth u-matrix of a grid of one row or one column (a line or a
  ring) repeats the distances interpolated along the row over the height
  of a unit:
  [`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md)
  gave several copies of the same row, which
  [`geom_contour_filled()`](https://ggplot2.tidyverse.org/reference/geom_contour.html)
  dropped with a warning. A map with a single unit has no surface:
  [`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md)
  says so.

- The component planes on separate scales (`common_scale = FALSE`) of a
  map with a single unit failed; the displays of the connectivity and of
  the descriptions of the units no longer warn when they have nothing to
  draw.

- New data are matched to the variables of a map by name only when the
  names of the training data are distinct and non-empty, each naming
  exactly one column of the new data; otherwise the columns are taken in
  order. [`predict()`](https://rdrr.io/r/stats/predict.html), the
  quality measures on new data,
  [`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)
  and
  [`som_impute()`](https://fabrice-rossi.github.io/yasomi/reference/som_impute.md)
  failed when a variable had no name, and used the wrong columns when
  names were duplicated; the same holds for the names of a list of
  dissimilarities
  ([\#112](https://github.com/fabrice-rossi/yasomi/issues/112)).

### Breaking changes

- The paths of
  [`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)
  follow the four direct neighbours of a unit on a rectangular grid by
  default, as its documentation said: yasomi 0.3 also joined the
  diagonal units, which `diagonals = TRUE` restores
  ([\#114](https://github.com/fabrice-rossi/yasomi/issues/114)).
- The class of the prior structures created by `somgrid()` is now
  `"som_grid"` (was `"somgrid"`), to avoid a clash with the `somgrid`
  class of the class package
  ([\#4](https://github.com/fabrice-rossi/yasomi/issues/4)).
- `somgrid()` is renamed
  [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
  ([\#8](https://github.com/fabrice-rossi/yasomi/issues/8)). Its `topo`
  argument and component become `topology`, its dimensions are checked,
  and `with.dist` is removed: the distances between the units are always
  computed.
- [`summary()`](https://rdrr.io/r/base/summary.html) on a fitted map
  returns an object of class `"summary_som_fit"`, printed by its own
  method, instead of printing the description and returning `NULL`;
  [`summary()`](https://rdrr.io/r/base/summary.html) on a prior
  structure returns the structure. The specific methods
  `print.somnum()`, `summary.somnum()`, `print.kernelsom()`,
  `summary.kernelsom()`, `print.relationalsom()` and
  `summary.relationalsom()` are replaced by
  [`print.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/format.som_fit.md)
  and
  [`summary.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/format.som_fit.md)
  ([\#7](https://github.com/fabrice-rossi/yasomi/issues/7)).

### Messages and printing

- Errors, warnings and messages use cli. Errors name the function the
  user called, and have classes for programmatic handling:
  `yasomi_error_dimension` (data, prototypes, weights or new data of the
  wrong size), `yasomi_error_unsupported` (an option or a representation
  of the data not available for this type of map) and
  `yasomi_error_missing_data` (the training data are needed but were not
  kept). Warnings have classes `yasomi_warning_negative`,
  `yasomi_warning_not_coordinates` and `yasomi_warning_not_stable`
  ([\#7](https://github.com/fabrice-rossi/yasomi/issues/7)).
- The arguments of
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
  [`kmeans_model()`](https://fabrice-rossi.github.io/yasomi/reference/kmeans_model.md)
  and [`fit()`](https://generics.r-lib.org/reference/fit.html) are
  checked before the training: the prior structure, the flags, the
  number of radii and of iterations, the radii, the weights (finite,
  non-negative, one per observation, with a positive sum) and the
  dimensions of the initial prototypes. The relational and kernel SOMs
  reject Heskes’ assignment rule before the training rather than during
  it ([\#7](https://github.com/fabrice-rossi/yasomi/issues/7)).
- With `verbose = TRUE`, all the SOM variants report their training
  after it in the same format, in messages of class
  `yasomi_message_training`: the error reached with each radius and, in
  the stepwise annealing mode, the number of epochs and whether the
  partition was stable (or oscillating, for the relational and kernel
  SOMs). The k-means reports the error of each iteration, and
  [`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
  shows a progress bar and reports the best configuration
  ([\#6](https://github.com/fabrice-rossi/yasomi/issues/6),
  [\#7](https://github.com/fabrice-rossi/yasomi/issues/7)).
- The k-means gives a warning when the partition is not stable after
  `max_iter` iterations. It printed a notice, even without `verbose`
  ([\#7](https://github.com/fabrice-rossi/yasomi/issues/7)).
- When the dissimilarities are not Euclidean, the relational SOM warns
  once per fit that negative squared dissimilarities were replaced by
  zero, with the smallest value met during the training (in the `value`
  field of the warning), instead of once per epoch
  ([\#9](https://github.com/fabrice-rossi/yasomi/issues/9)).
- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) on fitted maps,
  prior structures and tuning results are rewritten with cli.
  [`print()`](https://rdrr.io/r/base/print.html) on a fitted map now
  shows its neighbourhood kernel, which was missing
  ([\#7](https://github.com/fabrice-rossi/yasomi/issues/7)).
- New [`print()`](https://rdrr.io/r/base/print.html) methods for the
  k-means specifications and results
  ([\#7](https://github.com/fabrice-rossi/yasomi/issues/7)).

### Package infrastructure

- yasomi is now licensed under GPL (\>= 3) (was GPL-2)
  ([\#5](https://github.com/fabrice-rossi/yasomi/issues/5)).
- R (\>= 4.1.0) is required
  ([\#5](https://github.com/fabrice-rossi/yasomi/issues/5)).
- The compiled code is now written in C++ with Rcpp, with registered
  native routines; the training algorithms and their results are
  unchanged ([\#6](https://github.com/fabrice-rossi/yasomi/issues/6)).
- e1071 is no longer needed: yasomi computes the shortest paths between
  units used by
  [`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)
  and [`as.matrix()`](https://rdrr.io/r/base/matrix.html) on prototype
  distances ([\#6](https://github.com/fabrice-rossi/yasomi/issues/6)).
- proxy is no longer needed: yasomi uses
  [`dist()`](https://rdrr.io/r/stats/dist.html) and
  [`as.dist()`](https://rdrr.io/r/stats/dist.html) from stats
  ([\#8](https://github.com/fabrice-rossi/yasomi/issues/8)).
- The vignettes have moved to `vignettes/`, as required since R 3.1.0
  ([\#4](https://github.com/fabrice-rossi/yasomi/issues/4)).
- The tests now use testthat. They compare every algorithm with
  reference outputs recorded from the original C implementation, check
  that the numerical, relational and kernel variants agree, and snapshot
  the plots ([\#2](https://github.com/fabrice-rossi/yasomi/issues/2)).
- `R CMD check` problems fixed: undeclared imports from stats, graphics
  and grDevices, obsolete `DUP = FALSE` in
  [`.C()`](https://rdrr.io/r/base/Foreign.html) calls, internal
  functions mistaken for S3 methods, unit tests failing without RUnit
  ([\#4](https://github.com/fabrice-rossi/yasomi/issues/4)).

### Documentation

- The documentation is generated by roxygen2 and has been rewritten in
  Markdown, with a package help page
  ([`?yasomi`](https://fabrice-rossi.github.io/yasomi/reference/yasomi-package.md),
  listing the main functions, the vignettes and the options, also on the
  website: [\#78](https://github.com/fabrice-rossi/yasomi/issues/78)),
  families of related functions and the return value of every function
  ([\#1](https://github.com/fabrice-rossi/yasomi/issues/1)).
- [`?som_model`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
  documents the annealing schedule (the formulas of the radii and their
  default values), the neighbourhood kernels, Heskes’ assignment rule
  and the data weights, with references for the batch, relational and
  kernel SOMs ([\#1](https://github.com/fabrice-rossi/yasomi/issues/1)).
- Corrections: the quantisation error is the mean of the *squared*
  distances between the observations and their prototypes; the default
  `min.radius` is 0, not 1
  ([\#1](https://github.com/fabrice-rossi/yasomi/issues/1)).
- yasomi has a website, <https://fabrice-rossi.github.io/yasomi/>, built
  with pkgdown
  ([\#10](https://github.com/fabrice-rossi/yasomi/issues/10)), and a hex
  logo, also used for the favicons of the website
  ([\#37](https://github.com/fabrice-rossi/yasomi/issues/37)).
- The README presents the package, its installation and an example of
  use, with the main displays
  ([\#37](https://github.com/fabrice-rossi/yasomi/issues/37)).
- The development version is available from R-universe,
  <https://fabrice-rossi.r-universe.dev/yasomi>, with binary packages
  for Windows and macOS
  ([\#37](https://github.com/fabrice-rossi/yasomi/issues/37)).
- The vignettes are written in R Markdown
  ([\#9](https://github.com/fabrice-rossi/yasomi/issues/9)):
  - [`vignette("yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md)
    (formerly `vignette("introduction")`) gets started with the package
    on the `countries` data, with the new API and the ggplot2 displays,
    and includes the colour coding of the former demo;
  - [`vignette("grids")`](https://fabrice-rossi.github.io/yasomi/articles/grids.md)
    defines the prior structures (a section that was empty), the batch
    algorithm, the neighbourhood kernels, the annealing schedules of the
    radii and Heskes’ assignment rule;
  - [`vignette("structures")`](https://fabrice-rossi.github.io/yasomi/articles/structures.md),
    new, compares sheets, cylinders, tori, lines and rings, and shows
    which data each of them suits, among which the electricity demand of
    Adelaide, whose prototypes it draws as curves and clocks, and a
    sphere and a torus of about 1000 units, whose valleys hold the
    clusters
    ([\#162](https://github.com/fabrice-rossi/yasomi/issues/162));
  - [`vignette("quality")`](https://fabrice-rossi.github.io/yasomi/articles/quality.md),
    new, measures the quality and the topology preservation of maps,
    follows their training, and compares maps of 12 to 1200 units, whose
    projection is the best with one to three units per observation
    ([\#162](https://github.com/fabrice-rossi/yasomi/issues/162));
  - [`vignette("clustering")`](https://fabrice-rossi.github.io/yasomi/articles/clustering.md),
    new, groups the units of maps into super-clusters, assesses the
    reliability of maps by bootstrap, and shows the u-matrix of a map of
    1000 units, whose empty units interpolate between the observations;
  - [`vignette("large-maps")`](https://fabrice-rossi.github.io/yasomi/articles/large-maps.md),
    new, fits maps of about 1000 units to shapes in the style of the
    fundamental clustering problems suite (interlocked rings, a ball in
    a sphere, a disc in a ring), on which k-means and small maps fail:
    when such maps are worth it, sheets or tori, the final radius, the
    displays and measures that scale with them, super-clusters along
    their valleys and their computing time
    ([\#162](https://github.com/fabrice-rossi/yasomi/issues/162));
  - [`vignette("interpretation")`](https://fabrice-rossi.github.io/yasomi/articles/interpretation.md),
    new, describes the units and the super-clusters of maps by the
    variables, measures the importance of the variables, shows the
    geometry of the prototypes and projects graphs onto maps;
  - [`vignette("vectors")`](https://fabrice-rossi.github.io/yasomi/articles/vectors.md),
    new, fits maps to data with missing values, imputes them, and
    presents the robust updates and the adaptive weights of the
    variables;
  - [`vignette("dissimilarities")`](https://fabrice-rossi.github.io/yasomi/articles/dissimilarities.md),
    new, presents the relational and kernel SOMs, on the road distances
    between European cities and on a Gaussian kernel, the corrections of
    dissimilarities that are not Euclidean, the median SOM and the maps
    of several dissimilarities;
  - [`vignette("contingency")`](https://fabrice-rossi.github.io/yasomi/articles/contingency.md),
    new, maps the manufacturers and the classes of cars with KORRESP,
    and the cars described by five factors with KDISJ;
  - [`vignette("online")`](https://fabrice-rossi.github.io/yasomi/articles/online.md),
    new, presents the online algorithm, on larger data, and compares
    Letrémy’s online algorithm with the default one, which organises the
    maps less well but quantises the data better;
  - [`vignette("gtm")`](https://fabrice-rossi.github.io/yasomi/articles/gtm.md),
    new, fits a generative topographic mapping to the countries, with
    and without missing values, draws their posterior means, the
    posterior mass, the responsibilities, the magnification factors and
    the component planes, chooses the basis functions by the likelihood
    of countries left out of the fit, compares the GTM with the SOM
    ([\#157](https://github.com/fabrice-rossi/yasomi/issues/157)) and
    fits a GTM to the indicators and two factors
    ([\#226](https://github.com/fabrice-rossi/yasomi/issues/226));
  - [`vignette("gtm-explained")`](https://fabrice-rossi.github.io/yasomi/articles/gtm-explained.md),
    new, builds a GTM step by step on data in the plane: its model of
    the density, its mapping and basis functions, its magnification
    factors, its latent points as a sample of the latent space, the
    independent roles of its two grids and its responsibilities
    ([\#157](https://github.com/fabrice-rossi/yasomi/issues/157)).
- The website has articles on a map of two-dimensional data (the former
  demo `som-two-dim`), on the use of yasomi with tidyclust
  ([\#9](https://github.com/fabrice-rossi/yasomi/issues/9)), and on
  emergent maps of 4000 units compared with UMAP, t-SNE and PCA, on
  images of handwritten digits and of clothes: their displays (the
  u-matrix, the gradient fields, the P-matrix), the prototypes drawn as
  images, the preservation of the neighbourhoods, the super-clusters
  against HDBSCAN on UMAP, the computing times, and a map initialised by
  the layout of UMAP
  ([\#162](https://github.com/fabrice-rossi/yasomi/issues/162)).
- A new article of the website maps the 20 Newsgroups, 18773 messages
  described by 29338 words, through their principal coordinates
  ([`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md)):
  the weighting of the words, the subjects and the words on the map, the
  regions labelled by their characteristic words, the groups of newer
  messages guessed by their units, and the number of coordinates
  ([\#67](https://github.com/fabrice-rossi/yasomi/issues/67)).
- The demos are removed: their content is in the vignettes and the
  articles ([\#9](https://github.com/fabrice-rossi/yasomi/issues/9)).
- `citation("yasomi")` gives a complete citation of the package (its
  year was missing), and a contributing guide explains how to report a
  problem and propose a change
  ([\#11](https://github.com/fabrice-rossi/yasomi/issues/11),
  [\#37](https://github.com/fabrice-rossi/yasomi/issues/37)).

## yasomi 0.3

- The main novelty provided by this version is the support of kernel
  self organising map.

- In addition, yasomi now provides variants of the K-means clustering
  algorithm.

- The visual representation of a fitted SOM has been improved by the
  inclusion of a parallel coordinate like display, a barplot display and
  a data mode which enables representation of multiple superposed glyphs
  per grid cell.

- A classical continuous annealing mode has been added for all variants
  of the SOM. It is now the default annealing mode.

- The interface to batchsom has been modified once again to cope with
  the possibility of choosing between two annealing modes and to improve
  the ease of use.

- Graphical default parameters are now explicitly given in function
  interfaces rather than silently provided when needed.

- High level consistency tests are now included in the tests directory.

- Major bug fix: in the relational SOM, when an inner loop did not reach
  a stable state, the neighborhood values were not updated. This induced
  a different annealing scheme as the one requested.

- Minor bug fixes: missing parameter in some circumstances in the
  batchsom functions.

## yasomi 0.2

- The main novelty provided by this version is the support of
  dissimilarity data with the relational self organising map. Most of
  the functions have been made generic in order to support this new data
  type, both for fitting a SOM but also for visualising the results.

- The initialisation framework has been completely reworked, in
  particular to accommodate for the relational SOM. As a consequence the
  main function batchsom as a modified interface.

- Limited support for observation weighting has been added. In this
  version, the initialisation functions do not take the weights into
  account.

- Documentation has been improved, in particular with the addition of an
  introductory vignette.

- Many small minor bugs as well as two major ones have been fixed.

  The first major bug fixed was in the u-matrix like visualisation code.
  Discrete u-matrices (obtained via the umatrix and plot.sompdist
  functions) must be redrawn as the one obtained by yasomi 0.1 were
  bogus.

  The second major bug fixed prevented the algorithm to make a full use
  of the last epochs of the fitting process. It is therefore preferable
  to rerun all simulations based on yasomi 0.1.

  In addition the quantisation error was not clearly defined. In some
  functions, it was the mean squared Euclidean distance between data
  points and the associated bmu, in others it was the mean Euclidean
  distance. It is now the mean squared Euclidean distance everywhere,
  with a similar definition for the relational SOM.

## yasomi 0.1

- This initial revision provides self organising maps for standard
  numerical data (missing values are not supported) fitted via a batch
  algorithm. Efforts have been made to optimise the code both in R and
  via C implementation of slow parts.

- Fully automated parameter tuning can be performed via the som.tune
  function. In addition to the standard quantisation error, this
  function can select the best parameters by minimising Kaski and Lagus’
  distortion measure.

- Several graphical representations of the results are provided. A
  generic plotting function leverages the grid prior structure for glyph
  based rendering. Standard representations such as U-matrices,
  component places and hit maps are build on top of it. Another solution
  based on a smoothing strategy is also available (see the distance.grid
  function for details).
