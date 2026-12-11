# yasomi: Yet Another Self-Organising Map Implementation

`yasomi` implements Kohonen’s **self-organising map** (SOM) in its batch
version, for vector data, for dissimilarity data and for kernel
matrices, together with tools to assess and display the fitted maps.

A self-organising map clusters the data into units arranged on a grid,
its prior structure, so that units that are close on the grid have
similar prototypes. The map summarises the data and gives a
two-dimensional view of their structure.

`yasomi` provides:

- three variants of the batch SOM with a single interface: vector data
  (Kohonen, 2001), dissimilarities with the relational SOM (Hammer and
  Hasenfuss, 2010) and kernel matrices with the kernel SOM (Boulet et
  al., 2008);
- rectangular and hexagonal grids, Gaussian, linear and zero-one
  neighbourhood kernels, annealing schedules of the radius, Heskes’
  assignment rule (Heskes, 1999) and weighted observations;
- initialisations on the principal plane or at random;
- quality measures, the quantisation error and the topographic error of
  Kaski and Lagus (1996), and a grid search over the parameters of a
  map;
- displays of the maps with ggplot2 (Vesanto, 2002): hit maps, u-matrix
  (Ultsch and Siemon, 1990), component planes, glyphs of the prototypes
  and of the data, projection in the data space, and their data as data
  frames for custom displays; colour coding of the data;
- the batch k-means and its kernel version;
- a [tidyclust](https://tidyclust.tidymodels.org/) model,
  [`som_clust()`](https://fabrice-rossi.github.io/yasomi/reference/som_clust.md),
  to fit, predict and tune maps in tidymodels workflows.

`yasomi` dates back to 2007 and is being modernised. Its development
version has a new API, in which a map is specified and then fitted to
the data, replacing `batchsom()` and the related functions: the
[changelog](https://fabrice-rossi.github.io/yasomi/news/index.html)
lists the changes.

## Installation

`yasomi` is not on CRAN yet. You can install the development version
from [R-universe](https://r-universe.dev/), which provides binary
packages for Windows and macOS, with:

``` r

install.packages("yasomi",
  repos = c("https://fabrice-rossi.r-universe.dev", "https://cloud.r-project.org")
)
```

or from GitHub with:

``` r

# install.packages("pak")
pak::pak("fabrice-rossi/yasomi")
```

The package contains C++ code: installing it from GitHub needs a
compiler (Rtools on Windows, the command line tools of Xcode on macOS).

## Usage

``` r

library(yasomi)
```

### Fitting a map

A map is specified by
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md),
starting from its prior structure created by
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md),
and fitted to the data by
[`fit()`](https://generics.r-lib.org/reference/fit.html). Here, a
hexagonal grid of 10 by 7 units summarises the four measurements of the
`iris` data set, after scaling.

``` r

X <- scale(iris[1:4])
grid <- som_grid(10, 7, topology = "hexagonal")
som <- fit(som_model(grid), X)
som
#> 
#> ── Self-organising map ──
#> 
#> • Grid: hexagonal grid of 10 x 7 units, diameter 10.39.
#> • Training: batch algorithm, continuous annealing with 40 radii from 6.928 down
#> to 0.
#> • Neighbourhood: gaussian kernel, not normalised, single assignment rule.
```

The fitted map gives the quality measures of the map, a description of
its units, and the units of new observations.

``` r

quantisation_error(som)
#> [1] 0.07061093
kaski_lagus_error(som)
#> [1] 0.7846462
head(tidy(som))
#>   unit grid_x   grid_y size Sepal.Length Sepal.Width Petal.Length Petal.Width
#> 1    1      1 6.196152    3   -1.7786502  0.02341984   -1.4282446 -1.35406600
#> 2    2      2 6.196152    1   -1.6978608 -0.32106512   -1.3347665 -1.31219291
#> 3    3      3 6.196152    1   -1.5737311 -1.61871707   -1.3453585 -1.15642984
#> 4    4      4 6.196152    4   -1.0151646 -1.73188110   -0.2714468 -0.22661388
#> 5    5      5 6.196152    3   -0.4215874 -1.43163086    0.0414038 -0.08490510
#> 6    6      6 6.196152    2   -0.1121380 -1.83258336    0.1403244 -0.06034804
predict(som, X[c(1, 51, 101), ])
#>   .unit .distance
#> 1    42 0.1490946
#> 2    66 0.2829962
#> 3    68 0.2737928
```

### Displays

The
[`autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
methods of ggplot2 display the fitted maps. The default display is the
hit map, which shows the number of observations assigned to each unit by
the area of its cell.

``` r

library(ggplot2)
autoplot(som)
```

![A hexagonal grid of 10 by 7 cells, each with a dark grey hexagon whose
area is proportional to the number of observations assigned to the unit.
The sizes vary across the grid, the largest hexagon being in the second
row, and thirteen cells are
empty.](reference/figures/README-hit-map-1.png)

The u-matrix shows, for each unit, the mean distance between its
prototype and those of its neighbours on the grid: dark cells lie in
homogeneous regions, light cells separate groups of units. Here a band
of light cells in the third and fourth columns separates the units of
the setosa irises from the others (see the species below).

``` r

autoplot(som, type = "u_matrix")
```

![A hexagonal grid of 10 by 7 cells coloured from dark purple, for small
mean distances between neighbouring prototypes, to yellow, for large
ones, with a colour key on the right going from 0.4 to 1.6. Most cells
are dark blue or purple. A band of green cells in the third and fourth
columns crosses the grid from top to bottom, and a yellow cell stands in
the bottom right corner.](reference/figures/README-u-matrix-1.png)

The component planes show one variable of the prototypes on the grid,
from dark for low values to light for high values. The petals are small
in the three leftmost columns, where the setosa irises are.

``` r

autoplot(som, type = "components")
```

![Four hexagonal grids, one per variable, coloured from dark purple for
low values to yellow for high values. Sepal length increases from the
top left to the bottom right corner. Sepal width is low in the top
middle of the grid and high in the bottom left corner. Petal length and
petal width are low in the three leftmost columns and increase towards
the right of the grid.](reference/figures/README-component-planes-1.png)

Additional variables can be displayed on the grid, here the numbers of
irises of each species assigned to each unit, on a common scale.

``` r

autoplot(som, type = "data", values = iris$Species) +
  labs(fill = "Species")
```

![Bar plots on a hexagonal grid of 10 by 7 units, with three bars per
unit giving the numbers of setosa (red), versicolor (green) and
virginica (blue) observations assigned to the unit. Setosa observations
occupy the three leftmost columns, versicolor the middle of the grid and
virginica its right part, with a few units mixing versicolor and
virginica.](reference/figures/README-species-1.png)

### Dissimilarities and kernels

The same specification fits a dissimilarity matrix, with the relational
SOM, or a kernel matrix, with the kernel SOM. With Euclidean distances
and the linear kernel, both give the same map as the vector data (up to
a symmetry of the grid).

``` r

relational_som <- fit(som_model(grid), dist(X))
kernel_som <- fit(som_model(grid), as_kernel_matrix(tcrossprod(X)))
rbind(
  vector = glance(som),
  relational = glance(relational_som),
  kernel = glance(kernel_som)
)
#>            units observations empty_units quantisation_error kaski_lagus_error
#> vector        70          150          13         0.07061093         0.7846462
#> relational    70          150          13         0.07061093         0.7846462
#> kernel        70          150          13         0.07061093         0.7846462
```

## Where to go next

- The reference index of the [package
  website](https://fabrice-rossi.github.io/yasomi/) groups the functions
  by task, with examples.
- The vignettes of the package introduce its use
  ([`vignette("yasomi", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/yasomi.md)),
  define the grids, the neighbourhood kernels and the annealing of the
  radii
  ([`vignette("grids", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/grids.md)),
  and present the maps of dissimilarity and kernel data
  ([`vignette("dissimilarities", package = "yasomi")`](https://fabrice-rossi.github.io/yasomi/articles/dissimilarities.md)).
- The articles of the website show a map of two-dimensional data and the
  use of yasomi with tidyclust.
- Other packages implement self-organising maps:
  [kohonen](https://CRAN.R-project.org/package=kohonen) (supervised and
  multi-layer maps),
  [SOMbrero](https://CRAN.R-project.org/package=SOMbrero) (the
  stochastic SOM for numerical data, contingency tables and
  dissimilarities) and
  [aweSOM](https://CRAN.R-project.org/package=aweSOM) (interactive
  displays).

## References

Boulet, R., Jouve, B., Rossi, F. and Villa, N. (2008) Batch kernel SOM
and related Laplacian methods for social network analysis,
*Neurocomputing*, 71(7–9), 1257–1273.

Hammer, B. and Hasenfuss, A. (2010) Topographic mapping of large
dissimilarity data sets, *Neural Computation*, 22(9), 2229–2284.

Heskes, T. (1999) Energy functions for self-organizing maps, in: E. Oja
and S. Kaski (eds.), *Kohonen Maps*, Elsevier, pp. 303–315.

Kaski, S. and Lagus, K. (1996) Comparing self-organizing maps, in: C.
von der Malsburg, W. von Seelen, J. Vorbrüggen and B. Sendhoff (eds.),
*Proceedings of the International Conference on Artificial Neural
Networks (ICANN’96, Bochum, Germany)*, vol. 1112 of Lecture Notes in
Computer Science, Springer, pp. 809–814.

Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition, Springer Series
in Information Sciences 30, Springer.

Ultsch, A. and Siemon, H. P. (1990) Kohonen’s self organizing feature
maps for exploratory data analysis, in: *Proceedings of the
International Neural Network Conference (INNC’90)*.

Vesanto, J. (2002) *Data Exploration Process Based on the
Self-Organizing Map*, PhD thesis, Helsinki University of Technology,
Espoo (Finland), Acta Polytechnica Scandinavica, Mathematics and
Computing Series No. 115.
