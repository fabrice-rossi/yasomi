# A map of two-dimensional data

With two-dimensional data, the prototypes of a self-organising map (SOM)
can be drawn directly in the data space, with the data: this shows how
the map unfolds in the data space and how its displays on the grid
reflect the structure of the data. This article fits a map to an
artificial data set made of three groups of points, and completes
[`vignette("yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md),
which presents the package on the `iris` data.

``` r

library(yasomi)
library(ggplot2)
```

## Data

The data are 600 points in three groups of 200: a Gaussian cloud, a
uniform rectangle and an elongated Gaussian cloud, rotated by 45
degrees. The two variables are scaled.

``` r

set.seed(42)
gaussian <- cbind(
  rnorm(200, mean = 2, sd = 0.35), rnorm(200, mean = -1, sd = 0.35)
)
uniform <- cbind(
  runif(200, min = -1.5, max = -0.75), runif(200, min = 0, max = 0.5)
)
rotation <- matrix(
  c(sin(pi / 4), cos(pi / 4), -cos(pi / 4), sin(pi / 4)),
  ncol = 2
)
rotated <- cbind(rnorm(200, sd = 0.15), rnorm(200, sd = 0.5)) %*% rotation +
  rep(c(0.25, -0.5), each = 200)
X <- scale(rbind(gaussian, uniform, rotated))
colnames(X) <- c("x1", "x2")
group <- factor(rep(c("Gaussian", "uniform", "rotated"), each = 200))
ggplot(data.frame(X, group), aes(x1, x2, colour = group)) +
  geom_point(size = 0.8) +
  coord_equal()
```

![A scatter plot of 600 points in three groups: a round Gaussian cloud
at the bottom right, a dense uniform rectangle at the top left and an
elongated cloud along the diagonal between them, from the bottom left to
the top right of the centre of the
plot.](two-dimensions_files/figure-html/data-1.png)

## Fitting the map

A rectangular grid of 15 by 15 units is fitted to the data, its initial
radius being chosen among 20 values by Kaski and Lagus’ topographic
error, as in
[`vignette("yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md).

``` r

grid <- som_grid(15, 15)
tuning <- som_tune(som_model(grid, steps = 30), X,
  max_radius = seq(2, grid$diam, length.out = 20),
  criterion = kaski_lagus_error
)
tuning
#> 
#> ── Tuning of a self-organising map ──
#> 
#> • 20 fits, tuning `max_radius`.
#> • Best fit: 17, with Kaski and Lagus' error 0.187618 and quantisation error
#> 0.00242659.
#> • Best setting: `max_radius = 18.17954`.
#> Best map:
#>   • Grid: rectangular grid of 15 x 15 units, diameter 21.21.
#>   • Training: batch algorithm, continuous annealing with 30 radii from 17.18
#>   down to 0.
#>   • Neighbourhood: gaussian kernel, normalised, single assignment rule.
autoplot(tuning)
```

![Two line plots of an error against the initial radius, from 2 to 21.2.
On the left, the quantisation error varies irregularly between 0.0024
and 0.0029; on the right, Kaski and Lagus' error varies irregularly
between 0.188 and 0.217. The best map, circled in orange on both plots,
has an initial radius of about 18: it has the lowest Kaski and Lagus'
error and the second lowest quantisation
error.](two-dimensions_files/figure-html/tuning-1.png)

``` r

som <- tuning$best
```

## The map in the data space

The projection display draws the prototypes (black dots) and the data
(grey dots), the segments joining the prototypes of neighbouring units:
as the data have two variables, they are shown as they are.

``` r

autoplot(som, type = "projection")
```

![The data as grey dots, with the 225 prototypes of the map as black
dots joined by segments between neighbouring units. The grid is unfolded
over the three groups: it is dense in the uniform rectangle, at the top
left, covers the elongated cloud and the Gaussian cloud, and has a few
long segments between the
groups.](two-dimensions_files/figure-html/projection-1.png)

The map covers the three groups, with more prototypes where the data are
dense, and a few units between the groups. The radius of the
neighbourhood sets how smooth the map is: a map remains a smooth sheet
when its training stops at a larger radius than the default, 0. Such a
sheet does not reach the extreme points of the data and quantises them
less precisely.

``` r

smooth <- fit(update(tuning$model, max_radius = 8, min_radius = 3), X)
autoplot(smooth, type = "projection")
```

![The data as grey dots, with the prototypes of a map trained down to
radius 3: the grid forms a regular, smooth sheet in the middle of the
data, from the uniform rectangle to the Gaussian cloud, without reaching
the outer points of the
groups.](two-dimensions_files/figure-html/smooth-1.png)

``` r

c(best = quantisation_error(som), smooth = quantisation_error(smooth))
#>        best      smooth 
#> 0.002426589 0.017464162
```

## Displays on the grid

The component planes show the values of the two variables over the
prototypes: `x1` increases from the left to the right of the grid and
`x2` decreases, so that the uniform rectangle is mapped to the left
columns, the elongated cloud to the middle ones and the Gaussian cloud
to the right ones.

``` r

autoplot(som, type = "components")
```

![Two square grids of 15 by 15 cells, for the variables x1 and x2, with
cells coloured from dark purple (minimum) to yellow (maximum). For x1,
the right columns are yellow and green, and the colour darkens towards
the left columns. For x2, the pattern is reversed: dark on the right,
green and yellow on the
left.](two-dimensions_files/figure-html/components-1.png)

The hit map shows the number of observations of each unit: 25 of the 225
units are empty.

``` r

autoplot(som)
```

![A square grid of 15 by 15 cells, with a dark square in each non-empty
cell whose area is proportional to the number of observations of the
unit; the empty cells are scattered, several of them in the columns
between the three groups.](two-dimensions_files/figure-html/hits-1.png)

The u-matrix shows the separation between the groups: two bands of large
distances between neighbouring prototypes separate the three regions of
the map, the region of the dense uniform rectangle, on the left, having
the smallest distances.

``` r

autoplot(som, type = "u_matrix")
```

![A square grid of 15 by 15 cells coloured from dark purple, for small
mean distances between neighbouring prototypes, to yellow, for 0.7. Two
bands of green cells separate three dark regions: a vertical band around
the ninth and tenth columns, in the upper half of the grid, and an
oblique band from the middle of the grid to its bottom left corner; the
top left region is the darkest. The cells of the top right corner and of
the bottom left corner are the
lightest.](two-dimensions_files/figure-html/u-matrix-1.png)

## Colour coding

[`colour_code()`](https://fabrice-rossi.github.io/yasomi/reference/colour_code.md)
fits a one-dimensional map to the data and gives the index of the unit
of each observation, to be used as a colour: close points receive close
colours.

``` r

code <- colour_code(X, 50)
ggplot(data.frame(X, code), aes(x1, x2, colour = code)) +
  geom_point(size = 0.8) +
  scale_colour_viridis_c() +
  coord_equal()
```

![The scatter plot of the data, with the points coloured by their code,
from dark purple (1) to yellow (50). The Gaussian cloud is yellow, the
elongated cloud goes from green to blue, from its bottom left end to its
top right end, and the uniform rectangle is dark
purple.](two-dimensions_files/figure-html/colour-code-1.png)

The chain of units follows the groups from the uniform rectangle to the
Gaussian cloud through the elongated cloud.
