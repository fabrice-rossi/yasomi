# Magnification factors of a GTM

`magnification()` gives the magnification factors of a fitted generative
topographic mapping at its units (Bishop, Svensén and Williams, 1997):
the ratio between the area of the image in the space of the data of a
small region of the map around the unit and the area of the region, the
square root of \\\det(J^T J)\\ for the Jacobian \\J\\ of the mapping. On
a line or a ring, it is the ratio of the lengths, the norm of the
derivative of the mapping along the line. The mapping stretches where
the factors are large, between groups of observations, and contracts
where they are small, within them: drawn on the map, they show the
clusters as a u-matrix does, from the mapping itself rather than from
the prototypes of neighbouring units.

## Usage

``` r
magnification(object)
```

## Arguments

- object:

  a fitted GTM, an object of class `"gtm_fit"` (see
  [`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)).

## Value

A numeric vector, the magnification factor of each unit.

## Details

The areas of the map are measured in the units of the distances between
the units of the prior structure (the distance between neighbouring
units being 1, for the mean neighbour on a sphere), along its tangent
plane on a sphere; the areas in the space of the data in the units of
the data, scaled if the specification scales them. For a GTM of
dissimilarities or of a kernel, the space of the data is that of the
observations embedded in a Euclidean space (pseudo-Euclidean for
dissimilarities that are not Euclidean, whose directions of negative
squared length are then ignored). For a GTM with multinomial factors,
the areas follow the Fisher information of the model, in the units of
the numerical variables: the probabilities \\p\\ of the levels of a
factor count through \\2 \sqrt{p / \beta}\\ (see the section
"Multinomial factors" of
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)).

## References

Bishop, C. M., Svensén, M. and Williams, C. K. I. (1997) Magnification
factors for the GTM algorithm, in: *Proceedings of the IEE Fifth
International Conference on Artificial Neural Networks*, pp. 64–69.

## See also

Other GTM:
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md),
[`format.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/format.gtm_fit.md),
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
[`gtm_robust()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md),
[`gtm_saliency()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md),
[`logLik.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/logLik.gtm_fit.md),
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md),
[`som_girafe.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.gtm_fit.md),
[`som_plotly.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.gtm_fit.md)

## Examples

``` r
X <- scale(iris[1:4])
gtm <- fit(gtm_model(som_grid(20, 20, topology = "hexagonal")), X)
summary(magnification(gtm))
#>     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#> 0.007148 0.035729 0.060967 0.065794 0.093433 0.198673 
# over the whole map, on a logarithmic scale
ggplot2::autoplot(gtm, type = "magnification")
```
