# Display the description of the units of a map

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
draws the description of the units or of the super-clusters of a map
given by
[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md);
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
gives the data drawn by
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html).

## Usage

``` r
# S3 method for class 'som_description'
autoplot(
  object,
  type = c("labels", "heatmap", "bars"),
  n = 2,
  threshold = 2,
  ...
)

# S3 method for class 'som_description'
fortify(
  model,
  data,
  type = c("labels", "heatmap", "bars"),
  n = 2,
  threshold = 2,
  ...
)
```

## Arguments

- object, model:

  an object of class `"som_description"` (see
  [`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md)),
  or a subset of its rows.

- type:

  the display (see Details).

- n:

  for `"labels"`, the maximal number of labels of each group.

- threshold:

  the minimal absolute test value of the labels of `"labels"` and of the
  bars of `"bars"` that are not pale.

- ...:

  not used.

- data:

  not used (an argument of the generic).

## Value

[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
returns a ggplot object.
[`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
returns a data frame: for `"labels"`, one row per label, with columns
`group`, `label`, `sign` (`"+"` or `"-"`), `test_value`, `unit` (where
the label is written), `x` and `y` (its position) and `size` (its font
size, in millimetres); for `"heatmap"`, the description with a `label`
column (the variable or the level); for `"bars"`, the description with
the columns `label`, `panel` (the title of the panel of the group, with
its size), `sign` (`"above"` or `"below"` the overall mean) and `marked`
(whether the test value reaches `threshold`).

## Details

The display is chosen by `type`:

- `"labels"` (default): the cells of the map, with the `n` variables (or
  levels, written `variable=level`) of largest test values in absolute
  value, if above `threshold`, preceded by `+` when the mean of the
  group is above the overall mean and by `-` otherwise, in two colours,
  as the labels of LabelSOM (Rauber and Merkl, 1999). The labels of a
  unit are written in its cell. The labels of a super-cluster are
  written where its region is widest, the borders between the
  super-clusters being drawn: they are stacked in a block centred on the
  unit of the super-cluster where the block can be largest without
  covering the cells of other super-clusters, and sized to fill it (at
  most 3.5 mm), so that large regions have larger labels.

- `"heatmap"`: the test values of all the variables or levels (rows, in
  the order of the data) and groups (columns), as tiles coloured from
  blue (negative) to red (positive).

- `"bars"`: one panel per group, with one horizontal bar per variable or
  level, in the order of the data: the difference between the mean of
  the group and the overall mean, in standard deviations (the
  `deviation` of the description), red above the mean and blue below.
  The bars whose test value is below `threshold` in absolute value are
  pale. It suits a few groups, such as super-clusters or the clusters of
  a k-means: select the rows of some groups of a description of the
  units.

The description is a data frame: its `variable` column can be changed,
e.g. to abbreviate long names that would overflow the cells of the map
(see the examples).

## References

Rauber, A. and Merkl, D. (1999) Automatic labeling of self-organizing
maps: making a treasure-map reveal its secrets, in: N. Zhong and L. Zhou
(eds.), *Methodologies for Knowledge Discovery and Data Mining (PAKDD
1999)*, vol. 1574 of Lecture Notes in Computer Science, Springer, pp.
228–237.

## See also

Other graphical tools:
[`autoplot.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md),
[`autoplot.kmeans_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.kmeans_fit.md),
[`autoplot.som_co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_co_ranking.md),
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
map <- fit(som_model(som_grid(5, 4, topology = "hexagonal")), X)
autoplot(describe_units(map))

clusters <- super_cluster(map, k = 3)
autoplot(describe_units(map, clusters = clusters), n = 4)

autoplot(describe_units(map, clusters = clusters), type = "heatmap")

autoplot(describe_units(map, clusters = clusters), type = "bars")

# shorter names
description <- describe_units(map)
description$variable <- sub("Sepal.", "S.", description$variable)
description$variable <- sub("Petal.", "P.", description$variable)
autoplot(description, n = 1)
```
