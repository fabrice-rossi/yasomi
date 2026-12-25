# Gradient field of a self-organising map

`gradient_field()` computes the gradient field of a fitted
self-organising map (Pölzlbauer, Dittenbach and Rauber, 2006): one
vector per unit, pointing towards the units whose prototypes are the
closest to its own, that is towards the centre of its cluster, and long
where the prototypes on one side of the unit differ much more from its
own than those on the other side. Turned by a right angle, the vectors
draw the borders between the clusters (the borderlines). The width
`sigma` of the kernel sets the scale of the structure shown: small, the
local differences, as the u-matrix; large, the main clusters only.

## Usage

``` r
gradient_field(
  x,
  sigma = NULL,
  neighbourhood = c("gaussian", "linear", "zero_one"),
  variables = NULL
)
```

## Arguments

- x:

  a fitted map, an object of class `"som_fit"` (see
  [`fit()`](https://generics.r-lib.org/reference/fit.html)).

- sigma:

  `NULL` (default: one sixth of the number of units along the shorter
  side of the map, or of the diameter of a sphere) or the width of the
  kernel, a positive number in units of the prior structure (see
  Details).

- neighbourhood:

  the kernel, `"gaussian"` (default), `"linear"` or `"zero_one"` (see
  Details).

- variables:

  `NULL` (default: all the variables, or the distances of any map), the
  names or indices of the variables of the field, or a list of disjoint
  groups of such names or indices, one field per group (maps fitted to
  vector data only; the original variables of a map fitted to reduced
  data, see
  [`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md)).

## Value

A data frame with one row per unit (and per group of variables) and
columns `unit`, `x` and `y` (the position of the unit in the coordinates
of the prior structure), `dx` and `dy` (the components of its vector; on
a sphere, the vector drawn on the map, 0 at the units of the bands of
the poles), on a sphere `tx`, `ty` and `tz` (the tangent vector, in the
coordinates of the `sphere` component of the grid) and, for a list of
groups, `group` (a factor, named after the names of the list,
`"group 1"`, `"group 2"`, ... by default), with the width of the kernel
as attribute `sigma`.

## Details

The vector \\a_i\\ of unit \\i\\ is computed from the distances \\d(m_i,
m_j)\\ between its prototype and those of the other units \\j\\,
weighted by the kernel \\h(d\_{ij})\\ of their distance on the prior
structure and split along the two axes of the map. Let \\\alpha\_{ij}\\
be the direction from unit \\i\\ to unit \\j\\, and \\\omega\_{ij} =
h(d\_{ij}) \cos \alpha\_{ij}\\ along the horizontal axis (\\\sin\\ along
the vertical one). The weighted distances to the units on either side
are \$\$\rho^+\_i = \sum\_{\omega\_{ij} \> 0} \omega\_{ij} d(m_i, m_j),
\quad \rho^-\_i = \sum\_{\omega\_{ij} \< 0} \|\omega\_{ij}\| d(m_i,
m_j),\$\$ and \\\omega^+\_i\\ and \\\omega^-\_i\\ are the sums of the
weights \\\|\omega\_{ij}\|\\ on either side. They give the component
\$\$a_i = \frac{\rho^-\_i \omega^+\_i - \rho^+\_i
\omega^-\_i}{\rho^+\_i + \rho^-\_i},\$\$ negative when the prototypes on
the positive side differ more (0 when the prototypes of the
neighbourhood are all equal). When both sides hold units, \\a_i =
\omega^+\_i \omega^-\_i (\rho^-\_i / \omega^-\_i - \rho^+\_i /
\omega^+\_i) / (\rho^+\_i + \rho^-\_i)\\: the component compares the
weighted mean distances between the prototype of the unit and those of
the units on either side, \\\rho^+\_i / \omega^+\_i\\ and \\\rho^-\_i /
\omega^-\_i\\. Inside a sheet, both sides weigh the same, \\\omega^+\_i
= \omega^-\_i = \omega_i\\, and the component is the relative contrast
between the two sides, \\(\rho^-\_i - \rho^+\_i) / (\rho^+\_i +
\rho^-\_i)\\, between -1 and 1, times their weight \\\omega_i\\. Near
the edges of a sheet, the side beyond the edge weighs less, as it holds
fewer units: the means keep the vectors from pointing out of the map, as
sums would. On the edge, the component across it is 0, and the vectors
of the units of the edge lie along it. The paper prints the Gaussian
kernel without its minus sign and the numerator of \\a_i\\ with a plus
sign: both are corrected here, as in the SOMToolbox of TU Wien. The
vectors do not change when all the distances between prototypes are
multiplied by the same number: they show the contrast between the two
sides of a unit, the u-matrix
([`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md))
the size of the gaps.

A GTM has no gradient field: the magnification factors of its mapping
show its clusters (see
[`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md)),
and `gradient_field()` stops with an error of class
`"yasomi_error_unsupported"`.

The kernels are those of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
(see its section "Neighbourhood kernels"), on the distances of the prior
structure, at the radius \\r = \sigma \sqrt{2 \ln 100} - 1\\ where the
Gaussian kernel is \\\exp(-d^2 / (2 \sigma^2))\\: the linear kernel then
vanishes at about \\3 \sigma\\, and the zero-one kernel keeps the units
within about \\3 \sigma - 1\\. The paper recommends a Gaussian kernel
whose `sigma` is about one sixth of the number of units along the
shorter side of the map, the default here (one sixth of the number of
units of a line or a ring). On a cylinder or a torus, the direction from
a unit to another is that of the nearest copy of the other unit, through
the edges that wrap (shared equally between copies at the same
distance), and the map has no edge there.

On a sphere
([`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md)),
the direction from a unit to another is the initial direction of the
shortest great-circle arc between them, in the plane tangent to the
sphere at the unit (none towards its antipode), and the default `sigma`
is one sixth of the diameter of the sphere, half a great circle, about
that of a sheet of as many units in the ratio 3 : 2. A sphere has no
frame defined everywhere: east and north are not defined at the poles,
and depend on the centre of the map (see
[`with_projection()`](https://fabrice-rossi.github.io/yasomi/reference/with_projection.md)).
The vector of the paper depends on the orientation of its two axes, by
up to a fifth of the longest vector: turned, the axes split the units
into other halves. The vector of a unit of a sphere therefore averages
the components along six axes spread over half a turn, \\(1/3)
\sum\_{k=0}^{5} a_i(\theta_k) u(\theta_k)\\, where \\a_i(\theta)\\ is
the component along the axis of angle \\\theta_k = k \pi / 6\\, computed
as above, and \\u(\theta)\\ the unit vector of the axis (with two axes,
the formula gives the vector of the paper). It depends on the frame by
less than 1% of the longest vector. The vectors are tangent to the
sphere, given in the coordinates of the `sphere` component of the grid,
and drawn on the map by their chords: towards the image of the point
half the mean edge away along their great circle, with their length. The
two units whose cells are the bands of the poles of the map have no
direction on the map: every direction leaves a pole along a meridian,
which the band stretches into a line.

The distances between prototypes are those of the training (see
[`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md)),
so that the field is defined for every type of map. For maps fitted to
vector data, `variables` restricts them to some variables (the field of
the "sub-map" of these variables), or gives a list of disjoint groups of
variables, one field per group, from the distances on the variables of
the group: the vectors of a group are then multiplied by its share of
the variables, \\\|S_k\| / \sum_l \|S_l\|\\ (equation 18 of the paper),
as the vectors do not depend on the scale of the distances. Groups whose
vectors point in the same directions induce the same structure on the
map; groups whose vectors differ explain different parts of it.

## References

Pölzlbauer, G., Dittenbach, M. and Rauber, A. (2006) Advanced
visualization of self-organizing maps with vector fields, *Neural
Networks*, 19(6–7), 911–922.

## See also

[`autoplot.som_fit()`](https://fabrice-rossi.github.io/yasomi/reference/autoplot.som_fit.md)
to display it (`type = "gradient"`).

Other plotting data:
[`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md),
[`grid_borders()`](https://fabrice-rossi.github.io/yasomi/reference/grid_borders.md),
[`grid_cells()`](https://fabrice-rossi.github.io/yasomi/reference/grid_cells.md),
[`grid_edges()`](https://fabrice-rossi.github.io/yasomi/reference/grid_edges.md),
[`p_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md),
[`smoothed_hits()`](https://fabrice-rossi.github.io/yasomi/reference/smoothed_hits.md),
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md),
[`with_projection()`](https://fabrice-rossi.github.io/yasomi/reference/with_projection.md),
[`with_shift()`](https://fabrice-rossi.github.io/yasomi/reference/with_shift.md)

## Examples

``` r
X <- scale(iris[1:4])
map <- fit(som_model(som_grid(6, 5, topology = "hexagonal")), X)
field <- gradient_field(map)
attr(field, "sigma")
#> [1] 0.8333333
head(field)
#>   unit x        y          dx dy
#> 1    1 1 4.464102  0.00000000  0
#> 2    2 2 4.464102 -0.38067799  0
#> 3    3 3 4.464102  0.36637667  0
#> 4    4 4 4.464102  0.09873137  0
#> 5    5 5 4.464102 -0.08533760  0
#> 6    6 6 4.464102 -0.01352282  0
# a larger scale
head(gradient_field(map, sigma = 2))
#>   unit x        y         dx dy
#> 1    1 1 4.464102  0.0000000  0
#> 2    2 2 4.464102 -1.1283225  0
#> 3    3 3 4.464102  1.1145553  0
#> 4    4 4 4.464102  1.3103269  0
#> 5    5 5 4.464102  0.7135816  0
#> 6    6 6 4.464102  0.1200352  0
# the fields of the sepals and of the petals
groups <- list(
  sepal = c("Sepal.Length", "Sepal.Width"),
  petal = c("Petal.Length", "Petal.Width")
)
head(gradient_field(map, variables = groups))
#>   unit x        y          dx dy group
#> 1    1 1 4.464102  0.00000000  0 sepal
#> 2    2 2 4.464102 -0.09419243  0 sepal
#> 3    3 3 4.464102  0.06287924  0 sepal
#> 4    4 4 4.464102  0.06646920  0 sepal
#> 5    5 5 4.464102 -0.19783954  0 sepal
#> 6    6 6 4.464102 -0.01323548  0 sepal
# on a sphere, the tangent vectors too
sphere <- fit(som_model(som_sphere(3)), X)
head(gradient_field(sphere))
#>   unit         x        y         dx          dy         tx           ty
#> 1    1  0.000000 3.192957  0.0000000  0.00000000 0.35116270 -0.402200290
#> 2    2 -3.564361 2.924734  0.9712742  0.15947423 0.94395809 -0.001320429
#> 3    3 -1.782180 2.924734  0.6556967  0.11019520 0.24477945  0.591976117
#> 4    4  0.000000 2.924734  0.1352898 -0.01948987 0.01487869  0.135765409
#> 5    5  1.782180 2.924734 -1.1939772  0.14981702 0.61924865 -0.994266180
#> 6    6  3.564361 2.924734 -1.1250022  1.11870107 1.12279247 -0.980786195
#>             tz
#> 1  0.000000000
#> 2  0.278831525
#> 3  0.178124863
#> 4 -0.005437984
#> 5  0.275667484
#> 6  0.542694795
```
