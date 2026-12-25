# Plot a fitted generative topographic mapping

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
draws the displays of a generative topographic mapping (GTM, see
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)):
the positions of the observations on the map, their posterior
distributions, the magnification factors of the mapping and the mapping
itself.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
gives the data drawn by
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html),
for custom plots.

## Usage

``` r
# S3 method for class 'gtm_fit'
autoplot(
  object,
  type = c("means", "responsibilities", "magnification", "mass", "components",
    "prototypes", "projection", "training", "saliency"),
  new_data = NULL,
  colour = NULL,
  labels = FALSE,
  background = c("magnification", "none"),
  form = c("smooth", "cells"),
  observation = NULL,
  variables = NULL,
  planes = NULL,
  data = NULL,
  common_scale = FALSE,
  order = c("data", "correlation"),
  fade = TRUE,
  values = NULL,
  glyph = c("lines", "stars", "bars"),
  global_scale = FALSE,
  clock = FALSE,
  borders = NULL,
  ...
)

# S3 method for class 'gtm_fit'
fortify(
  model,
  data,
  type = c("means", "responsibilities", "magnification", "mass", "components",
    "prototypes", "projection", "training", "saliency"),
  new_data = NULL,
  colour = NULL,
  labels = FALSE,
  background = c("magnification", "none"),
  form = c("smooth", "cells"),
  observation = NULL,
  variables = NULL,
  planes = NULL,
  common_scale = FALSE,
  order = c("data", "correlation"),
  fade = TRUE,
  values = NULL,
  glyph = c("lines", "stars", "bars"),
  global_scale = FALSE,
  clock = FALSE,
  borders = NULL,
  ...
)
```

## Arguments

- object, model:

  a fitted GTM, an object of class `"gtm_fit"` (see
  [`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)).

- type:

  the display (see Details).

- new_data:

  for `"means"`, `"responsibilities"`, `"mass"` and `"components"` with
  `planes`: `NULL` (default, the training observations, kept in the map)
  or new observations, represented as the training data.

- colour:

  for `"means"`: `NULL` (default) or the values used to colour the
  points, one per observation (a numerical vector, a factor, or a
  character or logical vector turned into a factor).

- labels:

  for `"means"`: `FALSE` (default), `TRUE` to write the names of the
  observations (the row names of the data) next to their points, or the
  labels, one per observation (the missing and empty ones being
  skipped).

- background:

  for `"means"`: `"magnification"` (default) or `"none"`.

- form:

  for `"magnification"`, the magnification behind `"means"`,
  `"responsibilities"`, `"mass"` and `"components"`: `"smooth"`
  (default), the values computed or smoothed over the whole map (filled
  contours of the magnification factors), or `"cells"`, the values of
  the units in their cells (the magnification factors on a logarithmic
  scale). For `"components"`, also the form of the factors, those of the
  training data and those of `planes`: `"main"` (default), `"props"` or
  `"bars"` (see Details). For `"saliency"`: `"bars"`, `"history"` or
  `"explained"`.

- observation:

  for `"responsibilities"`: the observation, its index or its name (a
  row name of the data).

- variables, common_scale, order:

  for `"components"`: see
  [`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md).

- planes:

  for `"components"`: `NULL` (default) or a one-sided formula of the
  planes to draw, training variables or properties of the observations
  (see Details).

- data:

  for `"components"` with `planes`: `NULL` (default, the training data
  of a GTM of vector data) or a data frame with one row per training
  observation, or per new observation with `new_data`, in which the
  terms of `planes` are evaluated. For
  [`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html),
  the argument of the generic.

- fade:

  for `"components"`: whether to fade the planes where the observations
  are scarce (default `TRUE`, see Details); the map must keep its data.

- values, glyph, global_scale, clock:

  for `"prototypes"`: see
  [`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md).

- borders:

  for the displays on the grid: `NULL` (default) or a group for each
  unit, a vector with one value per unit (see Details).

- ...:

  not used.

## Value

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
returns a data frame (which does not depend on `borders`):

- `"means"`: one row per observation, with columns `observation` (its
  index), `x` and `y` (its posterior mean, in the coordinates of the
  displays), `unit` (its unit of largest responsibility), and `colour`
  and `label` when they are given;

- `"magnification"`: with `form = "smooth"`, one row per node of the
  regular grid, with columns `x`, `y` and `magnification` (missing
  outside the map of a sphere); with `form = "cells"`, as
  `"responsibilities"` in cells;

- `"responsibilities"` and `"mass"`: with `form = "smooth"`, one row per
  node of the regular grid, with columns `x`, `y` and `responsibility`
  or `mass` (missing outside the map of a sphere); with
  `form = "cells"`, the cells of
  [`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md),
  with the value of their unit in a column `responsibility` or `mass`
  (and `magnification` for `"magnification"` with `form = "cells"`);

- `"components"`: with `form = "smooth"`, one row per node and variable,
  with columns `x`, `y`, `variable`, `value` and `relative` (the value
  rescaled between 0 and 1 for each variable), missing outside the map
  of a sphere; with `form = "cells"`, see
  [`fortify.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md);
  in both forms, when the map keeps its data, a column `r_squared`, the
  share of the variance of the variable explained by the map, and with
  `fade = TRUE` a column `density`, the density of the observations
  relative to its mean over the map. With `planes`, and for a GTM fitted
  with factors, the columns of
  [`fortify.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)
  (`unit`, `x`, `y`, `group`, `variable`, `kind`, `value`, `relative`
  and `level`): the smooth planes give their nodes, `unit` and `group`
  missing, the main level of a factor its share in `value`; the cells
  and the bars give their polygons. `r_squared` is missing for the
  planes of the levels of a factor that is not a training variable;

- `"prototypes"` and `"projection"`: see
  [`fortify.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md);

- `"training"`: one row per iteration, with columns `iteration` and
  `log_likelihood`;

- `"saliency"`: one row per variable, with columns `variable`,
  `saliency` and `explained` (the share of its variance that the map
  explains, `NA` for a saliency of 0), or with `form = "history"` one
  row per iteration and variable, with columns `iteration`, `variable`
  and `saliency`.

## Details

A GTM places each observation by a probability distribution over its
units, their responsibilities for it (see
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)),
and maps its latent space smoothly onto a surface in the space of the
data. Its displays follow: the posterior means of the observations (see
[`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md))
replace their best matching units, and the magnification factors of the
mapping (see
[`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md))
replace the u-matrix and the displays derived from it (Bishop, Svensén
and Williams, 1997). The display is chosen by `type`:

- `"means"` (default): the posterior means of the observations (those of
  the training data, or `new_data`), as points coloured by `colour` and
  labelled by `labels`, over the magnification factors in shades of grey
  (dark where the map stretches, see `form`), or within the outline of
  the map with `background = "none"`.

- `"responsibilities"`: the responsibilities of the units for the
  observation `observation`, which show how sure its position is, with
  its posterior mean as a white dot. The units only sample the latent
  space of the GTM, and their cells mean nothing: by default
  (`form = "smooth"`), the responsibilities are smoothed over the map by
  a Gaussian of a standard deviation of half a unit spacing; with
  `form = "cells"`, each fills the cell of its unit.

- `"magnification"`: the magnification factors of the mapping, the ratio
  between the area of the image of a small region of the map in the
  space of the data and that of the region (see `form`). The mapping is
  defined over the whole map, not only at the units: by default, the
  factors are computed at the nodes of a fine regular grid (ten per unit
  spacing) and drawn as filled contours, in bands whose limits grow
  geometrically, as the smooth u-matrix of a self-organising map (see
  [`autoplot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_prototype_dist.md));
  maps of more than 1000 units have fewer nodes, about 100,000. On a
  sphere, each node is brought back to the sphere by the inverse of the
  projection.

- `"mass"`: the posterior mass of each unit, the sum of the
  responsibilities of the unit for the observations (weighted by the
  weights of the training observations): the expected number of
  observations of the unit, a hit map in which each observation is
  shared among the units by its posterior distribution; smoothed or in
  cells, as the responsibilities.

- `"components"`: the component planes, one panel per variable: the
  value of the variable at each place of the map, the coordinate of the
  mapping, which is the mean of the observations generated there. By
  default (`form = "smooth"`), the values are computed over the whole
  map, at the nodes of the magnification; with `form = "cells"`, those
  of the prototypes are drawn in the cells of their units, as for a
  self-organising map (see
  [`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)).
  The planes are as detailed as the basis allows, and the noise has the
  same variance for every variable: a plane does not show how well the
  map explains its variable, which the title of the plane gives when the
  map keeps its data, as the share of its variance explained by the
  reconstructions of the observations (the means of the prototypes
  weighted by their responsibilities). A plane is also defined where no
  observation lies, between groups of observations and in the corners,
  where the mapping only interpolates or extrapolates (as the prototype
  of an empty unit of a self-organising map): with `fade = TRUE`
  (default, when the map keeps its data), the planes are faded there,
  from half the mean density of the observations over the map to none.
  The density is the posterior mass of the units (see `"mass"`) smoothed
  over a unit spacing. A GTM of principal coordinates draws the planes
  of the original variables (see the section "Principal coordinates" of
  [`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)).

  A GTM fitted with factors (see the section "Factors and formulas" of
  [`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md))
  draws one plane per variable, and `variables` then names the variables
  of the data, not their columns. A factor is drawn whole, from the
  proportions of its levels that the mapping gives at each place of the
  map (the coordinates of its indicators, their coding undone): its main
  level, the level of largest proportion, whose colour fades to white as
  this proportion decreases. With `"bars"` in `form`, the proportions of
  the levels at each unit are drawn as bars, and with `"props"` each
  level has its own plane. The title of the plane of a factor gives the
  share of the variance of its indicators, taken together as the map
  codes them, that the map explains. The planes of several kinds are one
  plot each, combined by patchwork (in Suggests).

  `planes`, a one-sided formula, chooses the planes, in its order, as
  for a self-organising map (see
  [`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)):
  each term separated by `+` gives one plane or more. A training
  variable shows the mapping, as above, a factor of the training data
  included. Any other term is evaluated in `data`, one row per training
  observation (by default the training data of a GTM of vector data),
  and drawn as a property landscape (Lin et al., 2018):

  - a term giving one number per observation, such as `log(gdp)`, gives
    the mean of these numbers at each unit, weighted by the
    responsibilities of the unit for the observations (and their
    weights), missing values left out. By default, the weighted sums are
    smoothed over the map by a Gaussian of a standard deviation of half
    a unit spacing, as the posterior mass, and the plane is their ratio;
    with `form = "cells"`, each unit fills its cell. The title of the
    plane gives the share of the variance of the numbers explained by
    the map, by leave-one-out: each observation is predicted by the mean
    of the values of the units weighted by its responsibilities, these
    values being computed without it (the landscape of all the
    observations would predict each one in part by itself). It is
    negative when the predictions are worse than the mean;

  - a factor (or characters or logicals), or `main(x)`, gives its main
    level: at each place of the map, the level of largest posterior
    count (the sum of the responsibilities for the observations of the
    level), the frequent levels being favoured. Its colour fades to
    white as the share of this level in the counts decreases, where
    several levels mix. `props(x)` gives one plane per level, its share
    in the counts, `counts(x)` its posterior count, and `bars(x)` the
    counts of the levels of each unit as bars. With `balanced = TRUE`,
    e.g. `main(x, balanced = TRUE)`, the counts of each level are
    divided by its total, then multiplied by the mean total of the
    levels, as if all the levels had the same weight: the class
    landscapes of Lin et al. (2018), which scale the responsibilities of
    a minority class by the ratio of the sizes of the classes. The map
    then shows where each level is over-represented, relatively to the
    whole data, even a rare one. `form` also chooses the form of a
    factor that is not summarised by these functions: `"main"`
    (default), `"props"` or `"bars"`, e.g. `form = c("cells", "bars")`.

  The units of a GTM share each observation by their responsibilities,
  and hold none of their own: the summaries per unit of a
  self-organising map, such as `n()` or `median(x)`, are refused. The
  planes are faded where the observations are scarce, as above, and
  combined as those of a self-organising map: the facets of one plot
  when they are all numerical, otherwise one plot per plane combined by
  patchwork (in Suggests). A GTM of dissimilarities or of a kernel draws
  the planes of `data` only.

  With `new_data`, the terms evaluated on observations describe the new
  observations instead of the training ones: `data` gives their
  variables, one row per new observation, their responsibilities weigh
  them, and the planes fade where they are scarce. A collection of
  compounds projected onto a map gives its property landscapes in Lin et
  al. (2018); two collections stacked in `new_data`, with a factor
  telling them apart, give their comparative landscape,
  `main(collection, balanced = TRUE)`: the collection over-represented
  at each place, relatively to its size, fading where they mix.

- `"prototypes"` and `"projection"`: the mapping, as for a
  self-organising map (see
  [`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)):
  the prototypes drawn as glyphs, and the map in the space of the data.
  A GTM with multinomial factors has no `"projection"` display: its
  principal axes are those of distances between the observations, which
  the model does not define (see the section "Multinomial factors" of
  [fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)).

- `"training"`: the log-likelihood of the training data at each
  iteration of the EM algorithm
  ([`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md)
  recomputes other measures).

- `"saliency"`: for a GTM fitted with the saliency of its variables (see
  [`gtm_saliency()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md)),
  the saliencies as bars, the most salient variable at the top
  (`form = "bars"`, the default for estimated saliencies), the
  saliencies at each iteration of the EM algorithm (`form = "history"`),
  or the share of the variance of each variable that the map explains
  (`form = "explained"`, the default for given saliencies): one minus
  the ratio of the variance of its noise to the variance of its
  observations, which a variable of saliency 0 does not have.

`borders` draws thick lines between the cells of neighbouring units of
different groups (see
[`grid_borders()`](https://fabrice-rossi.github.io/yasomi/reference/grid_borders.md)),
e.g. different super-clusters (see
[`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)),
over the displays drawn on the grid: all but `"projection"`,
`"training"` and `"saliency"`.

The maps are drawn with equal scales on both axes and without axes.
Numerical values use the viridis scales, other values the default scales
of ggplot2: adding a scale to the plot replaces them. An argument that
does not apply to `type` is ignored with a warning.

## References

Bishop, C. M., Svensén, M. and Williams, C. K. I. (1997) Magnification
factors for the GTM algorithm, *Proceedings of the 5th IEE International
Conference on Artificial Neural Networks*, 64–69,
[doi:10.1049/cp:19970703](https://doi.org/10.1049/cp%3A19970703) .

Bishop, C. M., Svensén, M. and Williams, C. K. I. (1998) GTM: the
generative topographic mapping, *Neural Computation*, 10(1), 215–234,
[doi:10.1162/089976698300017953](https://doi.org/10.1162/089976698300017953)
.

Lin, A., Horvath, D., Afonina, V., Marcou, G., Reymond, J.-L. and
Varnek, A. (2018) Mapping of the available chemical space versus the
chemical universe of lead-like compounds, *ChemMedChem*, 13(6), 540–554,
[doi:10.1002/cmdc.201700561](https://doi.org/10.1002/cmdc.201700561) .

## See also

[`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)
for the displays of the self-organising maps.

Other graphical tools:
[`autoplot.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.kmeans_fit.md),
[`autoplot.som_co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_co_ranking.md),
[`autoplot.som_description()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_description.md),
[`autoplot.som_distortion_decomposition()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_distortion_decomposition.md),
[`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md),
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
gtm <- fit(gtm_model(som_grid(14, 10, topology = "hexagonal")), X)

autoplot(gtm, colour = iris$Species)

autoplot(gtm, colour = iris$Species, background = "none")

autoplot(gtm, type = "responsibilities", observation = 71)

autoplot(gtm, type = "magnification")

autoplot(gtm, type = "mass")

autoplot(gtm, type = "components")

autoplot(gtm, type = "projection")

autoplot(gtm, type = "training")


# the posterior means of new observations, with labels
some <- c(1, 51, 101)
species <- as.character(iris$Species[some])
autoplot(gtm, new_data = X[some, ], labels = species)


# a training variable, a property and the class landscape of the species
autoplot(gtm,
  type = "components", data = iris,
  planes = ~ Petal.Length + I(Petal.Width / Petal.Length) + Species
)
```
