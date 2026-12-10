# Plot the prototypes or the data of a self-organising map

Draws a glyph for the prototype of each unit of a fitted self-organising
map, or glyphs for the observations assigned to each unit, positioned
according to the prior structure.

## Usage

``` r
# S3 method for class 'som_fit'
plot(
  x,
  y,
  mode = c("prototype", "data"),
  type = c("parallel", "stars", "barplot"),
  with_grid = FALSE,
  barplot_align = c("bottom", "center"),
  global_scale = FALSE,
  ...
)
```

## Arguments

- x:

  a fitted map, an object of class `"som_fit"`.

- y:

  optional data associated with the units (see Details).

- mode:

  `"prototype"` for one glyph per unit or `"data"` for several glyphs
  per unit (see Details).

- type:

  the type of glyph, `"parallel"`, `"stars"` or `"barplot"` (see
  Details).

- with_grid:

  whether the prior structure is drawn below the glyphs.

- barplot_align:

  the alignment of the bar plots, `"bottom"` or `"center"` (see
  Details).

- global_scale:

  whether the coordinates are scaled globally (`TRUE`) or variable by
  variable (`FALSE`, default).

- ...:

  additional arguments passed to the low-level drawing functions (see
  Details).

## Value

`NULL`; the function is called for the plot it draws.

## Details

The glyphs depend on `mode`:

- `"prototype"` (default): one glyph per unit. When `y` is missing, the
  glyph represents the prototype of the unit, which requires a map
  fitted to vector data (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)). Otherwise,
  `y` is a matrix or a data frame of numbers with one row per unit, each
  row giving a glyph.

- `"data"`: any number of glyphs per unit. When `y` is missing, the
  glyphs represent the observations assigned to the unit, which again
  requires a map fitted to vector data. Otherwise, `y` is a list with
  one element per unit (e.g. the result of
  [`split_by_unit()`](https://fabrice-rossi.github.io/yasomi/reference/split_by_unit.md)),
  either all matrices or data frames with the same columns, each row
  giving a glyph, or all factors with the same levels.

and on `type`:

- `"parallel"` (default): parallel coordinates, i.e. each vector is
  drawn as a line joining its coordinates;

- `"stars"`: star plots (see
  [`graphics::stars()`](https://rdrr.io/r/graphics/stars.html));

- `"barplot"`: bar plots. When `barplot_align` is `"bottom"` (default),
  the coordinates are scaled to \\\[0, 1\]\\; when it is `"center"`,
  they are scaled to \\\[-1, 1\]\\; the baseline of the bars is 0 in
  both cases. With `mode = "data"`, bar plots are restricted to factors.

Additional arguments are passed to the low-level drawing functions;
arguments prefixed by `grid_` are passed to
[`plot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_grid.md)
to draw the prior structure when `with_grid` is `TRUE` (e.g.
`grid_border = "red"`).

## References

Vesanto, J. (2002) *Data Exploration Process Based on the
Self-Organizing Map*, PhD thesis, Helsinki University of Technology,
Espoo (Finland), Acta Polytechnica Scandinavica, Mathematics and
Computing Series No. 115.

## See also

Other graphical tools:
[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md),
[`component_plane()`](https://fabrice-rossi.github.io/yasomi/reference/component_plane.md),
[`distance.grid()`](https://fabrice-rossi.github.io/yasomi/reference/distance.grid.md),
[`grid2lines()`](https://fabrice-rossi.github.io/yasomi/reference/grid2lines.md),
[`hit_map()`](https://fabrice-rossi.github.io/yasomi/reference/hit_map.md),
[`identify.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/identify.som_grid.md),
[`plot.som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_grid.md),
[`plot.som_prototype_dist()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_prototype_dist.md),
[`plot.som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/plot.som_tune.md),
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md)

## Examples

``` r
X <- scale(iris[1:4])
som <- fit(som_model(som_grid(xdim = 7, ydim = 7, topology = "hex")), X)

# the prototypes as parallel coordinates
plot(som)


# the prototypes as star plots, with a red grid
plot(som, type = "stars", with_grid = TRUE, grid_border = "red")


# all the data as parallel coordinates
plot(som, mode = "data", with_grid = TRUE)


# an additional factor as bar plots
plot(som, split_by_unit(som, iris$Species), mode = "data", type = "barplot")
```
