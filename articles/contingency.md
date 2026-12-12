# Maps of contingency tables

A contingency table crosses two categorical variables: its rows and its
columns are the levels of the variables, and its cells count the
observations of each pair of levels. Correspondence analysis represents
the rows and the columns in the same low-dimensional space, so that the
associated rows and columns are close. KORRESP (Cottrell et al., 2004;
Cottrell and Letrémy, 2005) does the same on the grid of a
self-organising map: the rows and the columns are assigned to its units,
the associated ones to the same or to neighbouring units.

``` r

library(yasomi)
library(ggplot2)
```

## Manufacturers and classes of cars

The `mpg` data of ggplot2 describe 234 cars of 38 popular models, sold
in 1999 and 2008. We cross their manufacturers with their classes.

``` r

cars <- table(mpg$manufacturer, mpg$class)
cars
#>             
#>              2seater compact midsize minivan pickup subcompact suv
#>   audi             0      15       3       0      0          0   0
#>   chevrolet        5       0       5       0      0          0   9
#>   dodge            0       0       0      11     19          0   7
#>   ford             0       0       0       0      7          9   9
#>   honda            0       0       0       0      0          9   0
#>   hyundai          0       0       7       0      0          7   0
#>   jeep             0       0       0       0      0          0   8
#>   land rover       0       0       0       0      0          0   4
#>   lincoln          0       0       0       0      0          0   3
#>   mercury          0       0       0       0      0          0   4
#>   nissan           0       2       7       0      0          0   4
#>   pontiac          0       0       5       0      0          0   0
#>   subaru           0       4       0       0      0          4   6
#>   toyota           0      12       7       0      7          0   8
#>   volkswagen       0      14       7       0      0          6   0
```

## Fitting a map

[`fit()`](https://generics.r-lib.org/reference/fit.html) fits a KORRESP
map to a two-dimensional contingency table, an object of class `"table"`
(as given by [`table()`](https://rdrr.io/r/base/table.html) or
[`xtabs()`](https://rdrr.io/r/stats/xtabs.html), or by
[`as.table()`](https://rdrr.io/r/base/table.html) on a matrix of
counts). The specification of the map is the usual one.

``` r

map <- fit(som_model(som_grid(5, 4, topology = "hexagonal")), cars)
map
#> 
#> ── Self-organising map of a contingency table (KORRESP) ──
#> 
#> • Grid: hexagonal grid of 5 x 4 units, diameter 5.196.
#> • Training: batch algorithm, continuous annealing with 23 radii from 3.464 down
#> to 0.
#> • Neighbourhood: gaussian kernel, not normalised, single assignment rule.
```

As in correspondence analysis, each row is described by its profile, the
distribution of its counts over the columns, scaled so that the
Euclidean distances between the rows are the chi-squared distances
between their profiles, and the same for the columns. Each row is
extended by the mean profile of the columns given the row, and each
column by the mean profile of the rows given the column: the prototypes
have a part for the rows and a part for the columns. A row is assigned
to a unit by its own part only, and a column by the other part, but the
updates move the whole prototypes, so that the two parts are learnt
together. The rows and the columns are weighted by their margins
([`fit()`](https://generics.r-lib.org/reference/fit.html) refuses other
weights).

[`augment()`](https://generics.r-lib.org/reference/augment.html) gives
the unit of each row and of each column:

``` r

augment(map)
#>        .label  .type .unit    .distance
#> 1        audi    row    11 6.365724e-01
#> 2   chevrolet    row     3 4.209272e-06
#> 3       dodge    row    20 2.931082e-01
#> 4        ford    row    14 5.616173e-03
#> 5       honda    row    17 1.200915e+00
#> 6     hyundai    row    17 7.813670e-01
#> 7        jeep    row     5 8.150362e-01
#> 8  land rover    row     5 8.150362e-01
#> 9     lincoln    row     5 8.150362e-01
#> 10    mercury    row     5 8.150362e-01
#> 11     nissan    row     1 4.067227e-01
#> 12    pontiac    row     1 1.355493e+00
#> 13     subaru    row    13 5.903180e-02
#> 14     toyota    row     6 2.964339e-02
#> 15 volkswagen    row    11 3.714670e-01
#> 16    2seater column     3 1.877227e+00
#> 17    compact column    11 2.818753e-01
#> 18    midsize column     1 1.583085e-01
#> 19    minivan column    20 1.067283e+00
#> 20     pickup column    20 3.385421e-01
#> 21 subcompact column    17 2.504935e-01
#> 22        suv column     5 5.536459e-09
```

## The map of the rows and the columns

The `"labels"` display writes the rows and the columns in the cells of
their units, in two colours.

``` r

autoplot(map, type = "labels")
```

![A hexagonal grid of 4 rows of 5 cells, with the manufacturers in red
and the classes of cars in blue in the cells of their units. Top row,
from left to right: nissan, pontiac and midsize; an empty cell;
chevrolet and 2seater; an empty cell; jeep, land rover, lincoln, mercury
and suv. Second row: toyota alone on the left. Third row: audi,
volkswagen and compact on the left; subaru and ford in the middle.
Bottom row: honda, hyundai and subcompact, second from the left; dodge,
minivan and pickup on the
right.](contingency_files/figure-html/labels-1.png)

The map separates the sport-utility vehicles, on the top right, with the
manufacturers that make only them (Jeep, Land Rover, Lincoln, Mercury),
the minivans and pickups of Dodge, the subcompact cars of Honda and
Hyundai, the compact cars of Audi and Volkswagen and the mid-size cars
of Nissan and Pontiac. The manufacturers with a mixed range lie between
some of the classes they make: Ford between the pickups and the
subcompact cars, Toyota between the mid-size and the compact cars,
Subaru near the subcompact and the compact cars. The two-seat cars, all
made by Chevrolet, are with Chevrolet.

The other displays of maps of vector data apply to the prototypes, whose
variables are the coordinates of the profiles of the rows (the columns
of the table) and of the columns (its rows): for instance, the component
planes of the classes show the share of each class in the manufacturers
of each unit.

``` r

autoplot(map, type = "components", variables = colnames(cars))
```

![Seven small hexagonal grids of 4 rows of 5 cells, one per class of
cars, each cell coloured by the value of the class in the prototype of
the unit, from dark purple (low) to yellow (high). Each class is high in
the region of the map where it lies: suv on the top right, 2seater
around chevrolet, midsize on the top left, compact on the left,
subcompact at the bottom, minivan and pickup on the bottom
right.](contingency_files/figure-html/components-1.png)

## Quality and the online algorithm

The quality measures compare each row and each column with the
prototypes on its own part:

``` r

glance(map)
#>   units observations empty_units quantisation_error topographic_error
#> 1    20           22          11          0.2150725                 0
#>   kaski_lagus_error    energy
#> 1         0.7998258 0.2499188
```

The batch algorithm of yasomi updates the prototypes with all the rows
and columns at once, each extended by the mean profile of the other
dimension. The original KORRESP is an online algorithm: it presents
alternately a row and a column, drawn according to their margins, and
extends the row by the profile of a single column, drawn from the
conditional distribution of the columns given the row (and the same for
a column).
[`som_online()`](https://fabrice-rossi.github.io/yasomi/reference/som_online.md)
gives this algorithm, whose results depend on the random draws:

``` r

set.seed(2)
online <- fit(
  som_model(som_grid(5, 4, topology = "hexagonal"), algorithm = som_online()),
  cars
)
glance(online)
#>   units observations empty_units quantisation_error topographic_error
#> 1    20           22           6          0.1104932        0.07264957
#>   kaski_lagus_error    energy
#> 1         0.8127753 0.1539796
```

``` r

autoplot(online, type = "labels")
```

![The hexagonal grid of 4 rows of 5 cells with the manufacturers and the
classes of the map fitted by the online algorithm. Top row, from left to
right: audi and compact; toyota; an empty cell; chevrolet and 2seater;
jeep, land rover, lincoln and mercury. Second row: volkswagen; midsize;
nissan and pontiac; an empty cell; suv. Third row: hyundai on the left.
Bottom row: honda and subcompact; subaru; ford; pickup; dodge and
minivan.](contingency_files/figure-html/online-labels-1.png)

The main groups are found again, at other places of the grid. The online
map is less tidy: with a finite number of random presentations, several
rows and columns are a unit away from those they go with: Hyundai and
Volkswagen from the classes they share with Honda and Audi, Nissan and
Pontiac from the mid-size cars, and the pickups from Dodge.

## References

Cottrell, M., Ibbou, S. and Letrémy, P. (2004) SOM-based algorithms for
qualitative variables, *Neural Networks*, 17(8–9), 1149–1167.

Cottrell, M. and Letrémy, P. (2005) How to use the Kohonen algorithm to
simultaneously analyze individuals and modalities in a survey,
*Neurocomputing*, 63, 193–207.
