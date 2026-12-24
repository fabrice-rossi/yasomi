# Specify a generative topographic mapping

`gtm_model()` specifies a generative topographic mapping (GTM, Bishop,
Svensén and Williams, 1998), the probabilistic counterpart of the
self-organising map, which
[`fit()`](https://generics.r-lib.org/reference/fit.html) then fits to
vector data, dissimilarities or a kernel
([`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)).
The units of the prior structure are the points of a latent space,
mapped smoothly into the space of the data; each one is the centre of a
Gaussian of the data, and the fitted mapping is a map of the data,
displayed and measured as a self-organising map.

## Usage

``` r
gtm_model(
  grid,
  basis = NULL,
  width = 1,
  regularisation = 0.001,
  max_iter = 500,
  tol = 1e-04,
  init = som_init_pca(),
  scaling = c("none", "centre", "unit_variance"),
  factors = c("balanced", "raw", "standardised", "famd", "multinomial"),
  ordered = c("indicators", "integer"),
  dimension = NULL,
  robust = FALSE,
  saliency = FALSE
)

# S3 method for class 'gtm_model'
update(object, ...)
```

## Arguments

- grid:

  the prior structure, the latent points: an object created by
  [`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
  or
  [`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md),
  of two units at least.

- basis:

  the prior structure of the centres of the basis functions, of the same
  kind as `grid` (see the section "Prior structures"), or `NULL` for the
  default.

- width:

  the standard deviation of the basis functions, relative to the
  distance between neighbouring centres.

- regularisation:

  the precision of the Gaussian prior of the weights of the mapping
  (\\\alpha\\ in Bishop, Svensén and Williams, 1998), zero or positive.

- max_iter:

  the maximum number of iterations of the EM algorithm.

- tol:

  the convergence threshold: the fit stops when an iteration increases
  the penalised log-likelihood by less than `tol` per observation (per
  unit of weight).

- init:

  the initialisation of the prototypes, as for
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md):
  an object created by
  [`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
  [`som_init_random()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
  [`som_init_layout()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
  or
  [`som_init_given()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md),
  or a matrix of initial prototypes.

- scaling:

  the scaling of the variables before the fit, as for
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md):
  `"none"` (default), `"centre"` or `"unit_variance"`. Dissimilarities
  and kernels take `"none"` or `"unit_variance"`, which scales them as a
  whole (see the section "Dissimilarities and kernels" of
  [`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)).

- factors, ordered:

  the coding of the factors and of the ordered factors of the data, as
  for
  [`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
  (see its section "Factors", and the section "Factors and formulas" of
  [`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)).
  A GTM also takes `factors = "multinomial"`: the factors are not coded
  as numerical variables, but have multinomial distributions whose
  probabilities the mapping gives (see the section "Multinomial factors"
  of
  [`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)).

- dimension:

  for dissimilarities and kernels, the dimension of the space of the
  data, or `NULL` for the rank of their embedding in a Euclidean space
  (see the section "Dissimilarities and kernels" of
  [`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)).
  Vector data refuse it: their dimension is their number of variables.

- robust:

  the noise of the model: `FALSE` (default) for Gaussians, `TRUE` or a
  specification made by
  [`gtm_robust()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md)
  for Student distributions, whose heavy tails make the mapping robust
  to outliers (`TRUE` is
  [`gtm_robust()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md)).

- saliency:

  the role of the variables: `FALSE` (default) when they all count the
  same, `TRUE` or a specification made by
  [`gtm_saliency()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md)
  for a variance of the noise per variable and its saliency, the
  probability that it is related to the map (`TRUE` is
  [`gtm_saliency()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md)).
  For numerical variables with Gaussian noise.

- object:

  a GTM specification, created by `gtm_model()`.

- ...:

  for [`update()`](https://rdrr.io/r/stats/update.html), the arguments
  of `gtm_model()` to change, by name; `NULL` restores the default value
  of an argument.

## Value

An object of class `"gtm_model"`, a list with components `grid`, `basis`
(the prior structure of the basis functions, the default one when
`basis` is `NULL`), `width`, `regularisation`, `max_iter`, `tol`,
`init`, `scaling`, `factors`, `ordered`, `dimension`, `robust` (the
specification of the robust noise, or `NULL` for Gaussians) and
`saliency` (the specification of the saliencies, or `NULL` without
them).

## The model

Each unit \\k\\ of the prior structure `grid` is a point \\x_k\\ of the
latent space, mapped to the prototype \\y_k = W^T \phi(x_k)\\: \\\phi\\
holds Gaussian radial basis functions, centred on the units of the
coarser prior structure `basis` laid over `grid` (see the section "Prior
structures"), of common standard deviation \\\sigma\\, and a constant.
The data are modelled by the mixture, with equal priors, of the
isotropic Gaussians of variance \\\beta^{-1}\\ centred on the
prototypes, and the weights \\W\\ have a Gaussian prior of precision
`regularisation`. Few basis functions, or wide ones, give a smooth
mapping: the prototypes of neighbouring units are close by construction,
without the neighbourhood and its annealing of the self-organising map.

The fit maximises the penalised log-likelihood by the EM algorithm (see
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)).
The best matching unit of an observation is the mode of the posterior
distribution of the units given the observation, the unit of largest
*responsibility* for it: the measures and the displays of
self-organising maps apply to a fitted GTM, which also gives the
responsibilities
([`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)),
the posterior means of the observations in the latent space
([`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)),
its log-likelihood
([logLik()](https://fabrice-rossi.github.io/yasomi/reference/logLik.gtm_fit.md))
and its magnification factors
([`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md)).

The prior of the weights shrinks the mapping towards the mean of the
data (they are centred during the fit): its strength depends on the
scale of the data, which should be scaled (`scaling = "unit_variance"`)
unless their variables are comparable. Dissimilarities and kernels are
scaled as a whole (see the section "Dissimilarities and kernels" of
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)):
unless they are scaled already, they should be scaled too.

## Prior structures

The latent points are the positions of the units of `grid` in the layout
of
[`som_grid()`](https://fabrice-rossi.github.io/yasomi/reference/som_grid.md)
(a sheet, a cylinder, a torus, a line or a ring) or on the sphere of
[`som_sphere()`](https://fabrice-rossi.github.io/yasomi/reference/som_sphere.md),
and the basis functions those of the units of `basis`, a prior structure
of the same kind, coarser in general:

- on a sheet or a line, `basis` is stretched over the extent of `grid`
  (its first and last units at the corners of `grid`); the topologies of
  the two grids may differ;

- along a direction that wraps (a cylinder, a torus, a ring), `basis`
  must wrap too: it is stretched over the period of `grid`, and the
  distance between a latent point and a centre along this direction is
  the chord of the circle of the period between them, \\(P / \pi)
  \|\sin(\pi d / P)\|\\ for a difference \\d\\ of coordinates and a
  period \\P\\, whose Gaussian is the periodic kernel of MacKay (1998):
  the mapping is periodic and smooth, whereas the Gaussian of the
  distance to the nearest copy of the centre has a kink half a period
  away, where the latent points of a regular grid lie (to our knowledge,
  the GTM has not been published on cylinders and tori);

- on a sphere, `basis` is a coarser geodesic sphere, and the distance
  between a latent point and a centre is the chord between them, whose
  Gaussian is the von Mises-Fisher kernel, smooth at the antipode of the
  centre, unlike that of the great-circle distance (a spherical GTM was
  proposed by Asgarkhanova et al., 2025).

The chords are close to the distances along the grid between close
points. The distances do not depend on the `distance` of the grids,
which only applies to the measures and the displays. The standard
deviation \\\sigma\\ of the basis functions is `width` times the mean
distance between neighbouring centres, in the units of the distances
between the units of `grid`.

The latent points sample the latent space: the mixture of the Gaussians
centred on their images approximates the density of the GTM, an integral
over its uniform latent space. A grid too coarse for the mapping leaves
gaps between these Gaussians: the responsibilities concentrate on single
units and the variance is overestimated. The prototypes of neighbouring
units should be at most about two standard deviations of the noise apart
(`prototype_step` in
[glance()](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md);
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)
warns above three), which needs a grid finer than that of a
self-organising map of the same data, the more so as the data lie close
to the fitted surface. The basis functions, not the size of the grid,
set the flexibility of the mapping: by default, `basis` has eight times
fewer units than `grid` along each side, rounded up (at least two, three
along a side that wraps), and on a sphere eight times fewer subdivisions
(at least one), about eight latent points or more per spacing between
the centres.

## Initialisation

The initialisations of the self-organising map give the initial
prototypes
([`som_init_pca()`](https://fabrice-rossi.github.io/yasomi/reference/som_init_pca.md)
by default, which lays them in the plane of the first two principal axes
of the data), and the weights are fitted to them by least squares,
regularised as in the fit. The initial variance \\\beta^{-1}\\ is the
larger of the variance along the third principal axis of the data and
half the mean squared distance between the initial prototypes of
neighbouring units, as in Bishop, Svensén and Williams (1998).

## References

Bishop, C. M., Svensén, M. and Williams, C. K. I. (1998) GTM: the
generative topographic mapping, *Neural Computation*, 10(1), 215–234.

Asgarkhanova, F. et al. (2025) Spherical GTM: a new proposition for
visualization of chemical data, *Molecular Informatics*,
[doi:10.1002/minf.202500045](https://doi.org/10.1002/minf.202500045) .

MacKay, D. J. C. (1998) Introduction to Gaussian processes, in: Bishop,
C. M. (ed.) *Neural Networks and Machine Learning*, NATO ASI Series F
168, Springer, pp. 133–165.

Randrianandrasana, M. F., Mumtaz, S. and Nabney, I. T. (2015)
Visualisation of heterogeneous data with the generalised generative
topographic mapping, in: *Proceedings of the 6th International
Conference on Information Visualization Theory and Applications*, pp.
233–238,
[doi:10.5220/0005305002330238](https://doi.org/10.5220/0005305002330238)
.

## See also

[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md)
to fit it,
[`gtm_robust()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md)
for its robust noise,
[`gtm_saliency()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md)
for the saliency of its variables,
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)
for the self-organising map.

Other GTM:
[`fit.gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/fit.gtm_model.md),
[`format.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/format.gtm_fit.md),
[`gtm_robust()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md),
[`gtm_saliency()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md),
[`logLik.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/logLik.gtm_fit.md),
[`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md),
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md),
[`som_girafe.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.gtm_fit.md),
[`som_plotly.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.gtm_fit.md)

## Examples

``` r
model <- gtm_model(som_grid(20, 20), scaling = "unit_variance")
model
#> 
#> ── Generative topographic mapping specification ──
#> 
#> • Grid: rectangular grid of 20 x 20 units, diameter 28.28.
#> • Basis: 9 Gaussian functions and a constant, on a rectangular grid of 3 x 3
#> units, diameter 4.243, standard deviation 9.5 (width 1).
#> • Regularisation: 0.001.
#> • Scaling: centred variables of unit variance.
#> • Training: EM algorithm, at most 500 iterations, tolerance 1e-04.
#> • Initialisation: principal component analysis.
# a coarser and wider basis gives a smoother mapping
update(model, basis = som_grid(3, 3), width = 2)
#> 
#> ── Generative topographic mapping specification ──
#> 
#> • Grid: rectangular grid of 20 x 20 units, diameter 28.28.
#> • Basis: 9 Gaussian functions and a constant, on a rectangular grid of 3 x 3
#> units, diameter 4.243, standard deviation 19 (width 2).
#> • Regularisation: 0.001.
#> • Scaling: centred variables of unit variance.
#> • Training: EM algorithm, at most 500 iterations, tolerance 1e-04.
#> • Initialisation: principal component analysis.
# on a torus, a basis that wraps in both directions
gtm_model(som_grid(12, 8, topology = "hexagonal", wrap = "both"))
#> 
#> ── Generative topographic mapping specification ──
#> 
#> • Grid: hexagonal grid of 12 x 8 units, wrapped into a torus, diameter 6.928.
#> • Basis: 12 Gaussian functions and a constant, on a hexagonal grid of 3 x 4
#> units, wrapped into a torus, diameter 2, standard deviation 3.097 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, at most 500 iterations, tolerance 1e-04.
#> • Initialisation: principal component analysis.
# for dissimilarities, scaled as a whole
gtm_model(som_grid(14, 10), scaling = "unit_variance")
#> 
#> ── Generative topographic mapping specification ──
#> 
#> • Grid: rectangular grid of 14 x 10 units, diameter 17.2.
#> • Basis: 4 Gaussian functions and a constant, on a rectangular grid of 2 x 2
#> units, diameter 2.828, standard deviation 11 (width 1).
#> • Regularisation: 0.001.
#> • Scaling: centred variables of unit variance.
#> • Training: EM algorithm, at most 500 iterations, tolerance 1e-04.
#> • Initialisation: principal component analysis.
```
