# Describe a fitted self-organising map

Print and summary methods for fitted self-organising maps.
[`print()`](https://rdrr.io/r/base/print.html) describes the map: the
type of data, the prior structure and the parameters of the training.
[`summary()`](https://rdrr.io/r/base/summary.html) adds the final
quantisation error, the number of observations and of empty units, and
all the radii of the annealing schedule.

## Usage

``` r
# S3 method for class 'som_fit'
format(x, ...)

# S3 method for class 'som_fit'
print(x, ...)

# S3 method for class 'som_fit'
summary(object, ...)

# S3 method for class 'summary_som_fit'
format(x, ...)

# S3 method for class 'summary_som_fit'
print(x, ...)
```

## Arguments

- x, object:

  a fitted map, an object of class `"som_fit"`, or for
  `format.summary_som_fit()` and `print.summary_som_fit()` its summary,
  an object of class `"summary_som_fit"`.

- ...:

  not used.

## Value

[`print()`](https://rdrr.io/r/base/print.html) returns `x` invisibly and
[`format()`](https://rdrr.io/r/base/format.html) a character vector.
[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `"summary_som_fit"`, a list with components:

- `type`: the type of data, `"numerical"`, `"relational"` or `"kernel"`;

- `model`: the specification of the map (see
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md));

- `error`: the final quantisation error;

- `n`: the number of observations;

- `empty`: the number of units with no observation.

## See also

Other fitted map tools:
[`describe_units()`](https://fabrice-rossi.github.io/yasomi/reference/describe_units.md),
[`level_deviations()`](https://fabrice-rossi.github.io/yasomi/reference/level_deviations.md),
[`predict.som_numeric()`](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md),
[`project_graph()`](https://fabrice-rossi.github.io/yasomi/reference/project_graph.md),
[`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md),
[`som_association()`](https://fabrice-rossi.github.io/yasomi/reference/som_association.md),
[`som_impute()`](https://fabrice-rossi.github.io/yasomi/reference/som_impute.md),
[`split_by_unit()`](https://fabrice-rossi.github.io/yasomi/reference/split_by_unit.md),
[`tidiers`](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md),
[`variable_importance()`](https://fabrice-rossi.github.io/yasomi/reference/variable_importance.md)

## Examples

``` r
X <- scale(iris[1:4])
sg <- som_grid(xdim = 5, ydim = 5, topology = "hex")
som <- fit(som_model(sg), X)
som
#> 
#> ── Self-organising map ──
#> 
#> • Grid: hexagonal grid of 5 x 5 units, diameter 5.292.
#> • Training: batch algorithm, continuous annealing with 23 radii from 3.528 down
#> to 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
summary(som)
#> 
#> ── Self-organising map ──
#> 
#> • Quantisation error: 0.163577.
#> • 150 observations, 1 empty unit.
#> • Grid: hexagonal grid of 5 x 5 units, diameter 5.292.
#> • Training: batch algorithm, continuous annealing with radii 3.528, 3.227,
#> 2.947, 2.685, 2.441, 2.212, 1.999, 1.8, 1.614, 1.441, 1.279, 1.128, 0.9867,
#> 0.8549, 0.7318, 0.6169, 0.5096, 0.4095, …, 0.07106, and 0.
#> • Neighbourhood: gaussian kernel, normalised, single assignment rule.
```
