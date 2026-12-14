# Tuning parameters of a self-organising map

dials parameters for tuning the main arguments of
[`som_clust()`](https://fabrice-rossi.github.io/yasomi/reference/som_clust.md)
with
[`tidyclust::tune_cluster()`](https://tidyclust.tidymodels.org/reference/tune_cluster.html):
the dimensions of the grid (`xdim()`, `ydim()`), its topology
(`topology()`), its glued edges (`wrap()`), the neighbourhood kernel
(`neighbourhood()`) and its initial radius (`max_radius()`).

## Usage

``` r
xdim(range = c(2L, 15L), trans = NULL)

ydim(range = c(2L, 15L), trans = NULL)

topology(values = c("rectangular", "hexagonal"))

wrap(values = c("none", "horizontal", "vertical", "both"))

neighbourhood(values = c("gaussian", "linear", "zero_one"))

max_radius(range = c(1, 10), trans = NULL)
```

## Arguments

- range:

  a two-element vector, the range of the parameter.

- trans:

  a `trans` object of the scales package, or `NULL`.

- values:

  the possible values of the parameter.

## Value

A dials parameter object.

## Details

A grid wraps horizontally only with at least three units per row, and
vertically only with at least three rows, an even number of them on a
hexagonal grid (see
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)):
when the dimensions of the grid are tuned with `wrap()`, the
configurations whose grid cannot wrap as asked fail, and tune reports
them.

The initial radius is measured in units of the grid (the distance
between neighbouring units is 1): when the dimensions of the grid are
tuned too, its range should suit the smallest and the largest grids (the
default radius of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
grows with the size of the grid).

## See also

Other tidyclust:
[`som_clust()`](https://fabrice-rossi.github.io/yasomi/reference/som_clust.md)

## Examples

``` r
xdim()
#> Grid columns (quantitative)
#> Range: [2, 15]
neighbourhood()
#> Neighbourhood kernel (qualitative)
#> 3 possible values include:
#> 'gaussian', 'linear', and 'zero_one'
max_radius(c(1, 5))
#> Initial radius (quantitative)
#> Range: [1, 5]
tidyclust::extract_parameter_set_dials(
  som_clust(xdim = tune::tune(), ydim = tune::tune())
)
#> Collection of 2 parameters for tuning
#> 
#>  identifier type    object
#>        xdim xdim nparam[+]
#>        ydim ydim nparam[+]
#> 
```
