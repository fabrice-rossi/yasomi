# Plot the results of the tuning of a self-organising map

Displays the results of
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
as a bar plot of the quantisation errors of the fitted maps, with a
second bar for each map giving the value of the error criterion when it
is not the quantisation error. Most arguments have reasonable default
values computed from `x`; the legend is placed so as to avoid the bars.

## Usage

``` r
# S3 method for class 'som_tune'
plot(
  x,
  relative = TRUE,
  sqrt_quant = !x$is_quantisation,
  best_colour = "red",
  xlab,
  ylab,
  yaxs,
  legend_text = NULL,
  ...
)
```

## Arguments

- x:

  an object of class `"som_tune"`.

- relative:

  whether the lowest value of the criterion is used as the baseline of
  the bars (default) or not.

- sqrt_quant:

  whether the bars give the square root of the quantisation errors
  rather than the errors themselves; by default, the errors are shown
  when they are the criterion of
  [`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md),
  their square roots otherwise.

- best_colour:

  the colour of the border of the bar of the best map; `NA` gives the
  same border as the other bars.

- xlab, ylab:

  the labels of the axes (see
  [`graphics::barplot()`](https://rdrr.io/r/graphics/barplot.html)).

- yaxs:

  the style of the interval of the y axis (see
  [`graphics::par()`](https://rdrr.io/r/graphics/par.html)).

- legend_text:

  the text of the legend (see
  [`graphics::barplot()`](https://rdrr.io/r/graphics/barplot.html)).

- ...:

  not used.

## Value

The midpoints of the bars, as returned by
[`graphics::barplot()`](https://rdrr.io/r/graphics/barplot.html),
invisibly.

## Details

The function works only when the maps differ by a single parameter: one
tuned argument, or the runs of a random initialisation.

## See also

Other graphical tools:
[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md),
[`component_plane()`](https://fabrice-rossi.github.io/yasomi/reference/component_plane.md),
[`distance.grid()`](https://fabrice-rossi.github.io/yasomi/reference/distance.grid.md),
[`grid2lines()`](https://fabrice-rossi.github.io/yasomi/reference/grid2lines.md),
[`hit_map()`](https://fabrice-rossi.github.io/yasomi/reference/hit_map.md),
[`identify.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/identify.som_grid.md),
[`plot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_fit.md),
[`plot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_grid.md),
[`plot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_prototype_dist.md),
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)

## Examples

``` r
X <- scale(iris[1:4])
model <- som_model(som_grid(8, 8, topology = "hexagonal"))
tuned <- som_tune(model, X,
  max_radius = seq(2, 6, length.out = 5),
  criterion = kaski_lagus_error
)
plot(tuned)
```
