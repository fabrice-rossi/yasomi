# Prior structures and neighbourhoods

A self-organising map (SOM) organises its prototypes according to a
prior structure, a grid of units: the training makes the prototypes of
units that are close on the grid similar. This vignette defines the
grids of yasomi, the neighbourhood kernels that turn distances on the
grid into influences between units, and the schedules of the radius of
these kernels during the training.
[`vignette("yasomi", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md)
shows how to fit and display a map.

``` r

library(yasomi)
library(ggplot2)
```

## Prior structures

[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
creates the prior structure of a map: `xdim` units per row, on `ydim`
rows. The units are placed at positions in the plane, row by row from
the top left corner, which also gives their numbers: the units of a
fitted map are given by these numbers, for instance the best matching
units of the observations. In a rectangular grid, the units are on a
square lattice with unit spacing.

``` r

rect <- som_grid(6, 4)
autoplot(rect, labels = TRUE)
```

![A rectangular grid of 4 rows of 6 square cells, numbered from 1 to 6
on the top row, from 7 to 12 on the second row, and so on to 24 at the
bottom right.](grids_files/figure-html/rectangular-1.png)

In a hexagonal grid, the rows are \\\sqrt{3}/2\\ apart and every other
row is shifted by one half, so that each unit inside the grid is at
distance 1 from its six direct neighbours (the units on the borders of
the grid have fewer neighbours).

``` r

hex <- som_grid(6, 4, topology = "hexagonal")
autoplot(hex, labels = TRUE)
```

![A hexagonal grid of 4 rows of 6 hexagonal cells, numbered from 1 to 24
row by row from the top left corner; the second and fourth rows are
shifted to the right by half a
cell.](grids_files/figure-html/hexagonal-1.png)

The positions of the units are in the `pts` component of the grid, and
the Euclidean distances between them in its `dist` component,
\\\delta(u, v)\\ being the distance between the units \\u\\ and \\v\\.
In a rectangular grid, the four direct neighbours of a unit are at
distance 1 and its diagonal neighbours at distance \\\sqrt{2}\\.

``` r

hex$pts[1:8, ]
#>        x        y
#> [1,] 1.0 3.598076
#> [2,] 2.0 3.598076
#> [3,] 3.0 3.598076
#> [4,] 4.0 3.598076
#> [5,] 5.0 3.598076
#> [6,] 6.0 3.598076
#> [7,] 1.5 2.732051
#> [8,] 2.5 2.732051
round(hex$dist[1:8, 1:8], 3)
#>       1 2     3     4     5     6     7     8
#> 1 0.000 1 2.000 3.000 4.000 5.000 1.000 1.732
#> 2 1.000 0 1.000 2.000 3.000 4.000 1.000 1.000
#> 3 2.000 1 0.000 1.000 2.000 3.000 1.732 1.000
#> 4 3.000 2 1.000 0.000 1.000 2.000 2.646 1.732
#> 5 4.000 3 2.000 1.000 0.000 1.000 3.606 2.646
#> 6 5.000 4 3.000 2.000 1.000 0.000 4.583 3.606
#> 7 1.000 1 1.732 2.646 3.606 4.583 0.000 1.000
#> 8 1.732 1 1.000 1.732 2.646 3.606 1.000 0.000
```

The size of the grid, its `diam` component, sets the default radii of
the training (see below). It is \\\sqrt{x\_{dim}^2 + y\_{dim}^2}\\ for a
rectangular grid and the distance between the first and the last units
for a hexagonal one.

``` r

rect$diam
#> [1] 7.211103
hex$diam
#> [1] 6.082763
```

The `distance` argument of
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
gives other distances between the units. The Manhattan distance
(`"manhattan"`) counts the steps between direct neighbours from one unit
to the other, on rectangular and hexagonal grids. On rectangular grids
only, the maximum distance (`"maximum"`) puts the eight neighbours of a
unit, diagonals included, at distance 1, so that the units within a
distance \\r\\ form a square, and Letrémy’s distance (`"letremy"`) is
the maximum distance with the four direct neighbours of a unit at
distance 1/2 (see “Annealing” below). Letrémy’s distance comes from the
SAS programs of Patrick Letrémy (Letrémy, 2005). The size of the grid is
then \\x\_{dim} + y\_{dim}\\ for the Manhattan distance and
\\\max(x\_{dim}, y\_{dim})\\ for the other two.

``` r

som_grid(6, 4, distance = "manhattan")$dist[1:8, 1:8]
#>   1 2 3 4 5 6 7 8
#> 1 0 1 2 3 4 5 1 2
#> 2 1 0 1 2 3 4 2 1
#> 3 2 1 0 1 2 3 3 2
#> 4 3 2 1 0 1 2 4 3
#> 5 4 3 2 1 0 1 5 4
#> 6 5 4 3 2 1 0 6 5
#> 7 1 2 3 4 5 6 0 1
#> 8 2 1 2 3 4 5 1 0
som_grid(6, 4, distance = "letremy")$dist[1:8, 1:8]
#>     1   2   3   4   5   6   7   8
#> 1 0.0 0.5 2.0 3.0 4.0 5.0 0.5 1.0
#> 2 0.5 0.0 0.5 2.0 3.0 4.0 1.0 0.5
#> 3 2.0 0.5 0.0 0.5 2.0 3.0 2.0 1.0
#> 4 3.0 2.0 0.5 0.0 0.5 2.0 3.0 2.0
#> 5 4.0 3.0 2.0 0.5 0.0 0.5 4.0 3.0
#> 6 5.0 4.0 3.0 2.0 0.5 0.0 5.0 4.0
#> 7 0.5 1.0 2.0 3.0 4.0 5.0 0.0 0.5
#> 8 1.0 0.5 1.0 2.0 3.0 4.0 0.5 0.0
```

A grid with a single column (`xdim = 1`) is transposed into a single
row: a one-dimensional map is a chain of units, as used by
[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md).

The `wrap` argument glues opposite edges of the grid. With
`wrap = "horizontal"`, the last unit of each row is a neighbour of the
first one: each row is a ring and the grid a cylinder. With
`wrap = "vertical"`, the last row is a neighbour of the first row, and
the grid is a cylinder too. With `wrap = "both"`, the grid is a torus,
on which every unit has the same neighbourhood; a single row that wraps
is a ring. The distance between two units is the shortest distance
between the first one and the copies of the second one translated by the
periods of the grid, \\x\_{dim}\\ horizontally and the height of the
\\y\_{dim}\\ rows vertically, with any of the distances above. A grid
that wraps horizontally has at least three units per row; a rectangular
grid that wraps vertically has at least three rows, a hexagonal one an
even number of rows, at least four, as its rows are shifted alternately.
The size of a rectangular grid that wraps is computed with its sides
halved in the directions in which it wraps, and that of a hexagonal one
is the largest distance between its units.
[`vignette("structures", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/structures.md)
compares sheets, cylinders, tori, lines and rings, and shows which data
each of them suits.

``` r

torus <- som_grid(6, 4, wrap = "both")
torus$dist[1, ]
#>        1        2        3        4        5        6        7        8 
#> 0.000000 1.000000 2.000000 3.000000 2.000000 1.000000 1.000000 1.414214 
#>        9       10       11       12       13       14       15       16 
#> 2.236068 3.162278 2.236068 1.414214 2.000000 2.236068 2.828427 3.605551 
#>       17       18       19       20       21       22       23       24 
#> 2.828427 2.236068 1.000000 1.414214 2.236068 3.162278 2.236068 1.414214
torus$diam
#> [1] 3.605551
cylinder <- som_grid(6, 4, wrap = "horizontal")
cylinder$dist[1, ]
#>        1        2        3        4        5        6        7        8 
#> 0.000000 1.000000 2.000000 3.000000 2.000000 1.000000 1.000000 1.414214 
#>        9       10       11       12       13       14       15       16 
#> 2.236068 3.162278 2.236068 1.414214 2.000000 2.236068 2.828427 3.605551 
#>       17       18       19       20       21       22       23       24 
#> 2.828427 2.236068 3.000000 3.162278 3.605551 4.242641 3.605551 3.162278
cylinder$diam
#> [1] 5
```

## The batch algorithm

The training of a map uses the distances on the grid through a
neighbourhood kernel. Given observations \\x_1, \ldots, x_N\\ with
weights \\w_1, \ldots, w_N\\ (1 by default), the batch algorithm
(Kohonen, 2001) alternates two steps, for a radius \\r\\ of the kernel
\\K_r\\:

1.  the assignment of each observation \\x_i\\ to its best matching
    unit, the unit of its closest prototype, \\ c(i) = \arg\min_u
    \\x_i - p_u\\^2; \\
2.  the replacement of each prototype \\p_u\\ by a weighted mean of the
    observations, in which the weight of \\x_i\\ is the influence of its
    unit on \\u\\: \\ p_u = \frac{\sum\_{i=1}^N w_i K_r(\delta(c(i),
    u))\\ x_i} {\sum\_{i=1}^N w_i K_r(\delta(c(i), u))}. \\

The prototype of a unit is therefore pulled towards the observations
assigned to the units close to it on the grid, which organises the map.
The radius decreases during the training (see “Annealing” below): with a
small radius, the kernel is concentrated on the unit itself and the
algorithm becomes close to the k-means, which gives precise prototypes.
For vector data, the influences smaller than the `cut` argument of
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md)
(\\10^{-7}\\ by default) are ignored, which speeds up the computation.

## Neighbourhood kernels

A neighbourhood kernel \\K_r\\ maps the distances on the grid to
influences in \\\[0, 1\]\\. yasomi uses the following conventions:

1.  \\K_r\\ is decreasing;
2.  \\K_r(0) = 1\\;
3.  \\K_r(r + 1) \leq 0.01\\: \\r + 1\\ is the end of the influence of
    the kernel.

There are three kernels, chosen by the `neighbourhood` argument of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md):

- `"zero_one"`: the influence is 1 up to distance \\r\\ and 0 beyond, \\
  K_r(d) = \begin{cases} 1 & \text{if } d \leq r,\\ 0 & \text{if } d \>
  r; \end{cases} \\
- `"linear"`: the influence decreases linearly to 0 at distance \\r +
  1\\, \\ K_r(d) = \begin{cases} 1 - \frac{d}{r + 1} & \text{if } d \<
  r + 1,\\ 0 & \text{if } d \geq r + 1; \end{cases} \\
- `"gaussian"` (default): a smooth version of the linear kernel, with
  the same end of influence, \\ K_r(d) = \exp\left(\ln(0.01)
  \frac{d^2}{(r + 1)^2}\right), \\ which equals 0.01 at \\d = r + 1\\.

The figure below compares the three kernels for \\r = 2\\.

``` r

r <- 2
distance <- seq(0, 5, length.out = 501)
kernels <- data.frame(
  distance = rep(distance, 3),
  kernel = rep(c("gaussian", "linear", "zero_one"), each = length(distance)),
  influence = c(
    exp(log(0.01) * distance^2 / (r + 1)^2),
    ifelse(distance < r + 1, 1 - distance / (r + 1), 0),
    as.numeric(distance <= r)
  )
)
ggplot(kernels, aes(distance, influence, colour = kernel)) +
  geom_line(linewidth = 1) +
  labs(x = "Distance on the grid", y = "Influence")
```

![Line plots of the influence against the distance on the grid, from 0
to 5, for the three kernels with radius 2. The zero-one kernel equals 1
up to distance 2, then 0. The linear kernel decreases linearly from 1 at
distance 0 to 0 at distance 3. The Gaussian kernel decreases smoothly
from 1, crosses the linear kernel and is close to 0 from distance
3.](grids_files/figure-html/kernels-1.png)

On the grid, the influence of a unit decreases with the distance to its
cell, here for the Gaussian kernel with radius 2 and the unit 45 of a
hexagonal grid of 10 by 10 units.

``` r

grid <- som_grid(10, 10, topology = "hexagonal")
influence <- exp(log(0.01) * grid$dist[45, ]^2 / (r + 1)^2)
autoplot(grid, fill = influence)
```

![A hexagonal grid of 10 by 10 cells coloured by influence, from dark
purple (0) to yellow (1). The cell of unit 45, in the middle of the
grid, is yellow; its six neighbours are green (about 0.6), the next ring
of cells is blue (between 0.13 and 0.22), and the other cells are dark
purple.](grids_files/figure-html/influence-1.png)

On a torus, the neighbourhood of a unit on an edge of the display
continues across the opposite edge: here the unit 1, in the top left
corner of a hexagonal torus of 10 by 10 units.

``` r

torus <- som_grid(10, 10, topology = "hexagonal", wrap = "both")
influence <- exp(log(0.01) * torus$dist[1, ]^2 / (r + 1)^2)
autoplot(torus, fill = influence)
```

![A hexagonal grid of 10 by 10 cells coloured by influence, from dark
purple (0) to yellow (1). The cell of unit 1, in the top left corner, is
yellow. Its six neighbours are green: the next cell of the first row and
the cell below it, the last cells of the first two rows, on the right
edge, and the first and last cells of the bottom row. Blue cells
surround them in the four corners; the rest of the grid is dark
purple.](grids_files/figure-html/influence-torus-1.png)

When the `normalised` argument of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
is `TRUE` (default), the influences of the units on a given unit are
divided by their sum, so that the units of the border of the grid, which
have fewer neighbours, count as much as the others. This does not change
the training with the standard assignment rule, but changes Heskes’ rule
(see below) and the measures that weight the prototypes by the
influences, the energy and the distortion (see
[`vignette("quality", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/quality.md)).

## Annealing

The radius of the kernel decreases during the training, from
`max_radius` to `min_radius`, through \\S\\ = `steps` values \\r_1,
\ldots, r_S\\. With \\R\_{max}\\ = `max_radius` and \\R\_{min}\\ =
`min_radius`, the `"power"` schedule (default) decreases geometrically,
\\ r_k = R\_{max}\left(\frac{R\_{min} + 1}{R\_{max}}\right)^{(k -
1)/(S - 1)} - 1, \\ from \\R\_{max} - 1\\ to \\R\_{min}\\ (so that
\\R\_{min}\\ must be at most \\R\_{max} - 1\\), while the `"linear"`
schedule gives radii evenly spaced from \\R\_{max}\\ to \\R\_{min}\\.
The default `max_radius` is two thirds of the size of the grid plus one,
so that the power schedule starts at two thirds of the size of the grid;
the default `min_radius` is 0, for which every kernel reduces to
\\K_0(0) = 1\\ and \\K_0(d) \leq 0.01\\ for \\d \geq 1\\. The radii of a
specification are in its `radii` component.

``` r

model <- som_model(grid)
model
#> 
#> ── Self-organising map specification ──
#> 
#> • Grid: hexagonal grid of 10 x 10 units, diameter 12.29.
#> • Training: batch algorithm, continuous annealing with 46 radii from 8.192 down
#> to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
#> • Initialisation: principal component analysis.
radii <- data.frame(
  step = rep(seq_along(model$radii), 2),
  decrease = rep(c("power", "linear"), each = length(model$radii)),
  radius = c(model$radii, update(model, decrease = "linear")$radii)
)
ggplot(radii, aes(step, radius, colour = decrease)) +
  geom_line() +
  geom_point() +
  labs(x = "Step", y = "Radius")
```

![Line plots of the radius against the step, from 1 to 46, for the two
schedules. The linear schedule decreases linearly from 9.2 to 0; the
power schedule decreases faster at the beginning, from 8.2, and slowly
at the end, reaching 0 at step 46.](grids_files/figure-html/radii-1.png)

The training algorithm,
[`som_batch()`](https://fabrice-rossi.github.io/yasomi/reference/som_batch.md),
uses the radii in one of two annealing modes:

- `"continuous"` (default): one epoch (an assignment and an update of
  the prototypes) for each radius. The default number of radii is
  \\\max(20, \lceil 5 R\_{max} \rceil)\\;
- `"stepwise"`: for each radius, epochs are repeated until the
  assignment of the observations no longer changes, for at most
  `max_iter` epochs. The default number of radii is \\\max(2, \lceil 2
  R\_{max} \rceil)\\.

In both modes, a final assignment of the observations follows the last
radius when the last epoch changed it.

``` r

length(update(model, algorithm = som_batch("stepwise"))$radii)
#> [1] 19
```

The `"letremy"` schedule follows the SAS programs of Letrémy (2005), as
SOMbrero does. Step \\k\\ starts at the fraction \\u = (k - 1)/S\\ of
the training, and its radius is \\ r_k = \left\lceil \frac{R\_{max}}{1 +
4 (R\_{max} - 1)\\ u} \right\rceil \\ during the first half of the
training, from \\R\_{max}\\ down to 1, then 1/2 during the third quarter
of the training and 0 during the last one: the radii repeat. Its default
`max_radius` is half the largest dimension of the grid, rounded down,
and its `min_radius` must be 0. With the zero-one kernel and Letrémy’s
distance, the radius 1 moves a unit and its eight neighbours, the radius
1/2 a unit and its four direct neighbours, and the radius 0 the unit
alone.
[`vignette("online", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/online.md)
compares Letrémy’s online algorithm with the default one.

``` r

letremy <- som_model(som_grid(8, 6, distance = "letremy"),
  neighbourhood = "zero_one", decrease = "letremy"
)
letremy$radii
#>  [1] 4.0 3.0 2.0 2.0 2.0 1.0 1.0 1.0 1.0 1.0 0.5 0.5 0.5 0.5 0.5 0.0 0.0 0.0 0.0
#> [20] 0.0
```

## Assignment rules

With the standard assignment rule (`assignment = "single"`), the best
matching unit of an observation is the unit of its closest prototype, as
above. Heskes’ rule (`assignment = "heskes"`) takes the neighbourhood
into account (Heskes, 1999): the best matching unit of \\x_i\\ minimises
the sum, over the units, of the influence of the unit on them times the
squared distance between \\x_i\\ and their prototypes, \\ c(i) =
\arg\min_u \sum_v K_r(\delta(u, v)) \\x_i - p_v\\^2. \\ The prototype of
the best matching unit and the prototypes of its neighbours must all be
close to the observation. With this rule, unnormalised influences
(`normalised = FALSE`) and a fixed radius, the batch algorithm minimises
an energy function, but the units of the border of the grid, which have
fewer neighbours, attract the observations; with normalised influences,
the default, the energy can increase slightly from an epoch to the next.
Heskes’ rule is implemented for vector data only.

## References

Heskes, T. (1999) Energy functions for self-organizing maps, in: E. Oja
and S. Kaski (eds.), *Kohonen Maps*, Elsevier, pp. 303–315.

Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition, Springer Series
in Information Sciences 30, Springer.

Letrémy, P. (2005) Programmes basés sur l’algorithme de Kohonen et
dédiés à l’analyse des données, SAS/IML programs.
