# Complete disjunctive table of a survey

`disjunctive_table()` describes the individuals of a survey by the
indicators of the levels of its variables: the complete disjunctive
table of multiple correspondence analysis.
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md)
maps the individuals and the levels of such a table together by KDISJ
(see the section "Disjunctive tables" of
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md)).

## Usage

``` r
disjunctive_table(data, formula = NULL)

# S3 method for class 'disjunctive_table'
format(x, ...)

# S3 method for class 'disjunctive_table'
print(x, ...)
```

## Arguments

- data:

  a data frame, one row per individual.

- formula:

  `NULL` (default) for all the columns of `data`, or a one-sided formula
  of the variables, which can transform them, e.g.
  `~ region + cut(age, 3)`.

- x:

  a disjunctive table.

- ...:

  not used.

## Value

An object of class `"disjunctive_table"`, a list with components

- `indicators`: the complete disjunctive table, a 0/1 matrix with one
  row per individual, named by the row names of `data`, and one column
  per level, named `<variable>_<level>`;

- `variable`: the variable of each level;

- `level`: the name of each level.

[`format()`](https://rdrr.io/r/base/format.html) returns a short
description of the table, which
[`print()`](https://rdrr.io/r/base/print.html) writes.

## Details

Each column of `data`, or each term of `formula`, is a variable of the
survey: a factor, a character or a logical vector. An ordered factor is
a factor as any other. The levels of a variable are those observed, in
the order of the factor, or sorted as in the C locale for characters and
logicals. Every individual must have a level of every variable: missing
values are refused. Numerical variables must be cut into classes first,
e.g. by [`cut()`](https://rdrr.io/r/base/cut.html).

## See also

[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md)
to map the table, and
[`level_deviations()`](https://fabrice-rossi.github.io/yasomi/reference/level_deviations.md)
to check the positions of the levels on the map.

## Examples

``` r
cars <- data.frame(
  cylinders = factor(mtcars$cyl),
  gears = factor(mtcars$gear),
  transmission = factor(mtcars$am, labels = c("automatic", "manual")),
  engine = factor(mtcars$vs, labels = c("V-shaped", "straight")),
  row.names = rownames(mtcars)
)
survey <- disjunctive_table(cars)
survey
#> 
#> ── Disjunctive table ──
#> 
#> • 32 individuals, 4 variables, 10 levels.
#> • Variables: cylinders, gears, transmission, and engine.
head(survey$indicators)
#>                   cylinders_4 cylinders_6 cylinders_8 gears_3 gears_4 gears_5
#> Mazda RX4                   0           1           0       0       1       0
#> Mazda RX4 Wag               0           1           0       0       1       0
#> Datsun 710                  1           0           0       0       1       0
#> Hornet 4 Drive              0           1           0       1       0       0
#> Hornet Sportabout           0           0           1       1       0       0
#> Valiant                     0           1           0       1       0       0
#>                   transmission_automatic transmission_manual engine_V-shaped
#> Mazda RX4                              0                   1               1
#> Mazda RX4 Wag                          0                   1               1
#> Datsun 710                             0                   1               0
#> Hornet 4 Drive                         1                   0               0
#> Hornet Sportabout                      1                   0               1
#> Valiant                                1                   0               0
#>                   engine_straight
#> Mazda RX4                       0
#> Mazda RX4 Wag                   0
#> Datsun 710                      1
#> Hornet 4 Drive                  1
#> Hornet Sportabout               0
#> Valiant                         1
# a formula selects and transforms the variables
disjunctive_table(mtcars, ~ factor(cyl) + cut(mpg, 3))
#> 
#> ── Disjunctive table ──
#> 
#> • 32 individuals, 2 variables, 6 levels.
#> • Variables: factor(cyl) and cut(mpg, 3).
```
