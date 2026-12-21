# Share the scales of several plots

`share_scales()` gives several plots, such as the displays of
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)
of several maps, the same limits for the scales of some aesthetics, so
that their colours can be compared, e.g. in a figure that combines them
with patchwork.

## Usage

``` r
share_scales(plots, aesthetics = c("fill", "colour"), limits = NULL)
```

## Arguments

- plots:

  a list of ggplot objects.

- aesthetics:

  the aesthetics whose scales are shared, by default `"fill"` and
  `"colour"` (`"color"` is understood).

- limits:

  `NULL` (default) or a named list of limits, imposed instead of the
  shared limits for the aesthetics they name, e.g.
  `list(fill = c(0, 1))`: a numerical range, in the units of the data,
  or the levels of a factor.

## Value

The list of plots, with the same names, the scales of `aesthetics` and
of `limits` having the same limits.

## Details

Each plot is built, which trains its scales on its own data; the limits
of a scale shared by the plots are then the range of the trained limits
(numerical values, in the units of the data, whatever the transformation
of each scale, e.g. `transform = "log10"`), or the union of their levels
in their order of appearance (factors). Each plot gets a copy of its own
scale (its palette, name, breaks and labels) with the shared limits,
without the message of ggplot2 about a replaced scale, so that the
displays keep their colours: the viridis scale, or the shades of grey
under the observations. The legends of the shared scales are then
identical, and patchwork collects them into one (`guides = "collect"` of
[`patchwork::wrap_plots()`](https://patchwork.data-imaginist.com/reference/wrap_plots.html)
or
[`patchwork::plot_layout()`](https://patchwork.data-imaginist.com/reference/plot_layout.html)).
Their titles can then be changed by `& labs()`.

A plot without a scale for an aesthetic is left as it is. The bands of
filled contours, such as those of the smooth u-matrix
(`form = "smooth"`), are computed plot by plot from the range of each
one: unless they are the same in every plot, they cannot be shared, and
these plots are left as they are, with a warning. The component planes
rescaled plane by plane (`common_scale = FALSE`) all have the limits 0
and 1: give `common_scale = TRUE` to compare the values.

## See also

[`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)
for the displays of fitted maps.

## Examples

``` r
library(ggplot2)
X <- scale(iris[1:4])
maps <- list(
  small = fit(som_model(som_grid(5, 4, topology = "hexagonal")), X),
  large = fit(som_model(som_grid(12, 9, topology = "hexagonal")), X)
)
plots <- lapply(names(maps), function(name) {
  autoplot(maps[[name]], type = "u_matrix", form = "full") + ggtitle(name)
})
# the same colours for the same distances, a single legend
patchwork::wrap_plots(share_scales(plots), guides = "collect")
```
