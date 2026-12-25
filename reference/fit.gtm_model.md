# Fit a generative topographic mapping to data

The [`fit()`](https://generics.r-lib.org/reference/fit.html) method for
the specifications created by
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md):
fits the generative topographic mapping to vector data by the EM
algorithm (Bishop, Svensén and Williams, 1998), or to dissimilarities or
a kernel (Gisbrecht, Mokbel and Hammer, 2011; see the section
"Dissimilarities and kernels").

## Usage

``` r
# S3 method for class 'gtm_model'
fit(
  object,
  data,
  formula = NULL,
  ...,
  weights = NULL,
  keep_data = TRUE,
  keep_history = FALSE,
  verbose = FALSE
)
```

## Arguments

- object:

  a GTM specification, created by
  [`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md).

- data:

  the data: a numeric matrix, a data frame (whose factors are coded, see
  the section "Factors and formulas"), the principal coordinates of
  vector data (see the section "Principal coordinates"), a `"dist"`
  object or a kernel matrix (see the section "Dissimilarities and
  kernels"), a list of `"dist"` objects or a Nyström approximation (see
  the section "Several dissimilarities and Nyström approximations").

- formula:

  an optional one-sided formula, the variables of `data` (a data frame)
  to which the mapping is fitted (see the section "Factors and
  formulas").

- ...:

  not used.

- weights:

  optional weights of the observations (see Details).

- keep_data:

  whether the data are stored in the fitted mapping, which some
  functions need (e.g.
  [`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)
  and [`augment()`](https://generics.r-lib.org/reference/augment.html)
  without new data).

- keep_history:

  whether the prototypes of each iteration are stored in the fitted
  mapping.

- verbose:

  whether to report the fit at its end, in a message of class
  `"yasomi_message_training"`.

## Value

A fitted mapping, an object of class `"gtm_fit"` (and `"gtm_numeric"`,
`"som_numeric"` and `"som_fit"` for vector data, after `"som_reduced"`
for principal coordinates, `"gtm_relational"`, `"som_relational"` and
`"som_fit"` for dissimilarities, `"gtm_kernel"`, `"som_kernel"` and
`"som_fit"` for a kernel): a list with the components of a
self-organising map fitted to the same type of data (see
[`fit()`](https://generics.r-lib.org/reference/fit.html)), whose `trace`
has one row per E step, with columns `iteration` (0 for the initial
mapping), `log_likelihood`, `penalised_log_likelihood`, `beta`, `error`
(the quantisation error of the best matching units), `stable` (whether
they did not change) and, with robust noise, `nu` (the degrees of
freedom), and the components

- `mapping`: the weights \\W\\ of the mapping, one row per basis
  function (the last one for the constant) and one column per variable,
  named as the variables, or one column per observation for
  dissimilarities and kernels (the coefficients of the prototypes being
  \\\Phi W\\). A factor coded by indicators has one column per level,
  named as in the prototypes; with multinomial factors, these columns
  give the logits of the levels, and the prototypes hold their softmax
  over the levels of each factor;

- `beta`: the inverse of the variance of the Gaussians, or of the
  squared scale of the Student distributions of a robust noise; with
  saliencies, the inverse of the mean of the variances of the variables,
  weighted by their saliencies;

- `nu` and `robust_weights`: with the robust noise of
  [`gtm_robust()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md),
  the degrees of freedom of the Student distributions and the robust
  weight of each observation, small for the outliers (`NULL` otherwise);

- `saliency`, `variances`, `common` and `saliency_history`: with the
  saliencies of
  [`gtm_saliency()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md),
  the saliency of each variable, named as the variables; the variance of
  the noise of each column of the data, in the units of the scaled data;
  a data frame with the `mean` and the `variance` of all the
  observations of each column, those of its common distribution; and a
  matrix of the saliencies at each E step, one row per row of `trace`
  (`NULL` otherwise);

- `dimension`: the dimension of the space of the data, the number of
  variables of vector data (see the section "Dissimilarities and
  kernels");

- `scale`: for dissimilarities and kernels, the factor dividing the
  dissimilarities during the fit (1 without scaling);

- `reduction`: for principal coordinates, the `rotation`, `centre`,
  `sdev` and `variance` of the reduction (see
  [`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md));

- `converged`: whether the fit converged before `max_iter` iterations.

## Details

Each iteration computes the responsibilities of the units for the
observations given the current mapping (E step), then the weights of the
mapping that maximise the expected penalised log-likelihood, by a
regularised least squares fit, and the variance of the Gaussians (M
step). The responsibilities are computed by blocks of observations, so
that the units x observations matrix is never stored. The fit stops when
an iteration increases the penalised log-likelihood by less than `tol`
per observation, or after `max_iter` iterations, with a warning of class
`"yasomi_warning_not_converged"`. The EM algorithm increases the
penalised log-likelihood at each iteration, and may stop in a local
maximum.

The latent points sample the latent space (see the section "Prior
structures" of
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)):
the fit warns that the grid is too coarse for the mapping, with a
warning of class `"yasomi_warning_coarse_grid"`, when the prototypes of
neighbouring units are more than three standard deviations of the noise
apart (the median over the pairs of neighbours, `prototype_step` in
[glance()](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)).
It warns that the mapping is nearly constant, with a warning of class
`"yasomi_warning_collapsed_mapping"`, when all the prototypes lie within
half a standard deviation of the noise of their mean: the prior of the
mapping is then too strong for the scale of the data, which should be
scaled.

The optional `weights` of the observations act as replication counts, as
for the self-organising map. Missing values (`NA`) are integrated out by
the EM algorithm (Bishop, Svensén and Williams, 1998b): the
responsibilities use the observed variables only, and the M step the
expected values of the missing ones given each unit. Each observation
and each variable must have an observed value.

The best matching unit of an observation, the unit of its closest
prototype, is the mode of its responsibilities: `unit` holds them, so
that
[predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md)
and the quality measures of a self-organising map apply.

A GTM has no u-matrix, gradient field, smoothed hits, P-matrix nor
U\*-matrix. Its latent points sample a continuous mapping and its model
is a density: the magnification factors
([`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md))
and the posterior mass (the `"mass"` display of
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md))
take their place.
[`u_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/u_matrix.md),
[`distance_surface()`](https://fabrice-rossi.github.io/yasomi/reference/distance_surface.md),
[`gradient_field()`](https://fabrice-rossi.github.io/yasomi/reference/gradient_field.md),
[`smoothed_hits()`](https://fabrice-rossi.github.io/yasomi/reference/smoothed_hits.md),
[`p_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md)
and
[`u_star_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/p_matrix.md)
stop with an error of class `"yasomi_error_unsupported"`.

## Factors and formulas

As for a self-organising map (see
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md)),
`formula`, a one-sided formula, chooses the variables of a data frame
and transforms them (`~ log(gdp) + region`), without interactions, and
the factors of the data, their character and logical columns included,
are coded by the indicators of their levels. `factors` and `ordered` in
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md)
choose their coding, which sets the weight of a factor against the
numerical variables (see the section "Factors" of
[`som_model()`](https://fabrice-rossi.github.io/yasomi/reference/som_model.md)).
The fitted mapping keeps the coding:
[predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md),
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md),
[`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)
and
[logLik()](https://fabrice-rossi.github.io/yasomi/reference/logLik.gtm_fit.md)
take new data as the training data were given, a level unknown to the
map being a missing value (with a warning of class
`"yasomi_warning_novel_level"`). A missing factor is integrated out, as
the other missing values.
[augment()](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)
and
[tidy()](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)
give the data and the prototypes in the units of the data, the factors
decoded for the first.

The Gaussian noise of the model is an approximation for the indicators,
which only take two values: the log-likelihood is that of the coded
data, to compare only between mappings of the same variables with the
same coding. The mapping gives at each point of the latent space the
proportions of the levels of a factor, the coordinates of its indicators
with their coding undone
([tidy()](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)
gives those of the units). The mapping is a linear combination of the
basis functions: the proportions of the levels of a factor sum to 1
(without missing values), but they can leave the interval from 0 to 1
where the mapping extrapolates, away from the observations.
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md)
draws one plane per variable, a factor by its main level.
`factors = "multinomial"` gives the factors a distribution of their own
instead (next section).

## Multinomial factors

With `factors = "multinomial"` in
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
the model is the generalised GTM of Randrianandrasana, Mumtaz and Nabney
(2015), which extends the latent trait model of Kabán and Girolami
(2001). The numerical variables keep their Gaussian noise, and each
factor has a multinomial distribution: at each point of the latent
space, the mapping gives the means of the numerical variables and,
through a softmax, the probabilities of the levels of each factor, which
lie between 0 and 1 and sum to 1. The variables are independent given
the latent point. `scaling` applies to the numerical variables, among
them the ordered factors coded by integers (`ordered = "integer"`).

Data with factors only have no Gaussian noise: the model is then the
latent trait model of Kabán and Girolami (2001) with one draw per
factor, and `beta` stays at 1 by convention and measures nothing. A
warning of class `"yasomi_warning_latent_trait"` says so, once every
eight hours. A few factors say little about the position of an
observation on the map: the EM algorithm is then slow, and the default
`tol` can stop it while the map still moves. A smaller `tol`, with a
larger `max_iter`, lets it go on.

The EM algorithm is that of the GTM. For the responsibilities of an
observation, the Gaussian density of its numerical variables is
multiplied by the probabilities of its levels; its missing values,
numerical or not, are left out. The update of the means is unchanged.
That of the probabilities of a factor has no closed form: each iteration
takes ten steps of the quadratic bound of Böhning (1992). Each step
solves a linear system and cannot decrease the penalised log-likelihood,
where the gradient steps of the papers need a learning rate.
`regularisation` is the precision of the prior of all the weights. Where
a level never occurs on a part of the map, only this prior keeps the
weights of its probabilities finite:
[`som_tune()`](https://fabrice-rossi.github.io/yasomi/reference/som_tune.md)
chooses it by the log-likelihood of observations left out.

The prototypes hold the means of the numerical variables and the
probabilities of the levels, in the columns of their indicators, and
[tidy()](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)
gives them in the units of the data. The functions for fitted maps use
what the model defines, and no more:

- the squared distance between an observation and a prototype is its
  deviance: the squared Euclidean distance on the numerical variables,
  plus `2 / beta` times minus the logarithm of the probability of each
  of its levels. The closest prototype is then the most probable latent
  point, and
  [predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md),
  [`quantisation_error()`](https://fabrice-rossi.github.io/yasomi/reference/quantisation_error.md)
  and
  [`topographic_error()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_error.md)
  are on this scale;

- between neighbouring latent points, the model defines a metric, its
  Fisher information: the squared distance is the mean increase of the
  deviance of the observations drawn from one latent point when they are
  compared with the other. The magnification factors
  ([`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md))
  and the `prototype_step` of
  [glance()](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)
  follow it, in the units of the numerical variables: the probabilities
  \\p\\ of a factor count through \\2 \sqrt{p / \beta}\\;

- the model defines no distance between distant prototypes, nor between
  two observations, which a factor only tells to have the same level or
  not. What needs one stops with an error of class
  `"yasomi_error_unsupported"`:
  [`prototype_distances()`](https://fabrice-rossi.github.io/yasomi/reference/prototype_distances.md),
  [`super_cluster()`](https://fabrice-rossi.github.io/yasomi/reference/super_cluster.md)
  unless the groups are given (`clusters`) and the
  [summary()](https://fabrice-rossi.github.io/yasomi/reference/summary.som_super_cluster.md)
  of super-clusters,
  [`kaski_lagus_error()`](https://fabrice-rossi.github.io/yasomi/reference/kaski_lagus_error.md)
  (`NA` in
  [glance()](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)),
  [`topographic_product()`](https://fabrice-rossi.github.io/yasomi/reference/topographic_product.md),
  [`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md)
  and
  [`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md)
  of the map, the measures `"kaski_lagus_error"` and `"spread"` of
  [`training_quality()`](https://fabrice-rossi.github.io/yasomi/reference/training_quality.md),
  and the `"projection"` display
  ([autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md),
  [`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
  and
  [`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)),
  whose principal axes are those of the coded observations. A GTM of
  coded factors (the other values of `factors`) has them all, in the
  Euclidean geometry of its indicators. A projection can still be
  measured against a dissimilarity of the user's choice, by the methods
  of
  [`trustworthiness()`](https://fabrice-rossi.github.io/yasomi/reference/trustworthiness.md)
  and
  [`co_ranking()`](https://fabrice-rossi.github.io/yasomi/reference/co_ranking.md)
  for projections.

No weight sets the balance between the numerical variables and the
factors: each variable counts by the logarithm of its density. The
factors therefore count for less among many numerical variables, or when
the map fits these closely (a large `beta`). The log-likelihood is that
of the data themselves, a density of the numerical variables times
probabilities of the levels: it cannot be compared with that of a GTM of
coded factors, a density of their indicators.

## Robust noise

With `robust` in
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
the noise follows Student distributions in place of Gaussians, the t-GTM
of Vellido (2006): their heavy tails make the mapping robust to
outliers.
[`gtm_robust()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md)
describes the model, the estimation of its degrees of freedom, the limit
under which they cannot go and the robust start of the map. The fitted
map holds the degrees of freedom `nu` and the `robust_weights` of the
observations, and its `beta` is the inverse of the squared scale of the
distributions. The responsibilities, the log-likelihood and the
predictions are those of the Student distributions.

The density of a Student distribution decreases with the Euclidean
distance to its centre, as that of a Gaussian: the distances between
observations and prototypes and the best matching units are unchanged.
With multinomial factors, the Student distributions are those of the
numerical variables, and the scales change:

- the deviance of the numerical variables replaces their squared
  Euclidean distance \\d^2\\ by \\\beta^{-1} (\nu + D) \log(1 + \beta
  d^2 / \nu)\\, which is close to it for a small distance and grows
  slowly beyond the scale of the noise;

- the Fisher information of the centre of a Student distribution is that
  of a Gaussian of precision \\\beta (\nu + D) / (\nu + D + 2)\\, which
  replaces \\\beta\\ in the scale of the probabilities.

## Saliency of the variables

With `saliency` in
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
each variable has a variance of the noise of its own and a saliency, the
probability that its values are related to the map: the feature saliency
of Law, Figueiredo and Jain (2004), which Maniyar and Nabney (2006)
applied to the GTM. A variable unrelated to the others gets a saliency
close to 0 and no longer shapes the map.
[`gtm_saliency()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md)
describes the model, its estimation, what a saliency says and what it
does not, and the outputs of the fitted map, which follow the model. The
saliencies are for numerical variables with Gaussian noise: factors, a
robust noise, principal coordinates, dissimilarities and kernels refuse
them.

## Dissimilarities and kernels

The relational GTM of Gisbrecht, Mokbel and Hammer (2011) fits the
mapping to dissimilarities (a `"dist"` object), and the kernel GTM to a
kernel matrix (see
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)).
Its prototypes are combinations of the observations, as those of the
relational and kernel self-organising maps (see
[`fit()`](https://generics.r-lib.org/reference/fit.html)): `prototypes`
holds their coefficients, one row per unit and one column per
observation, which sum to one. The relational formula gives the squared
distances between the observations and the prototypes from the squared
dissimilarities, or from the distances in the feature space of the
kernel. On the Euclidean distances between vectors, or on the kernel of
their inner products, the fit is that of the GTM of the vectors.

The Gaussians of the model live in a Euclidean space in which the
observations are embedded. Its dimension enters the update of the
variance and the log-likelihood: `dimension` in
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
or by default the rank of the embedding, the number of positive
eigenvalues of the doubly centred matrix of the squared dissimilarities
(or of the centred kernel) larger than \\10^{-10}\\ times the largest
one. A kernel of full rank, such as a Gaussian kernel, embeds the
observations in almost as many dimensions as there are observations,
most of which hold little of their variance: the fitted variance is then
small and the responsibilities concentrated. A smaller `dimension`, such
as the number of axes holding most of the variance, gives the residuals
to fewer dimensions, hence a larger variance.

Dissimilarities that are not Euclidean have negative eigenvalues: the
relational formula can give negative squared distances, replaced by zero
with a single warning of class `"yasomi_warning_negative"`, and the
magnification factors ignore the directions of negative squared length.
[`as_kernel_matrix()`](https://fabrice-rossi.github.io/yasomi/reference/as_kernel_matrix.md)
corrects their spectrum (`spectrum`).

With `scaling = "unit_variance"` in
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
the fit runs on the dissimilarities divided by the square root of the
mean variance along the axes of the embedding (with the correction of
unbiased variances), as the variables of vector data scaled to unit
variance; a kernel is divided by the square of this factor. The fitted
mapping is then expressed in the units of the data: `beta`, the trace
and the distances between the observations and the prototypes are those
of the dissimilarities given, and new observations are given unscaled.

The prototypes are not vectors: the displays `"components"`,
`"prototypes"` (without `values`) and `"projection"` of
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md)
need a GTM of vector data, and
[augment()](https://fabrice-rossi.github.io/yasomi/reference/tidiers.md)
the data of the observations.

## Principal coordinates

The GTM of the principal coordinates of vector data (see
[`reduced_data()`](https://fabrice-rossi.github.io/yasomi/reference/reduced_data.md))
is the GTM of vector data fitted to the coordinates: the cost of an
iteration grows with their number, not with the number of variables. Its
mapping and its Gaussians live in the subspace of the principal axes, so
that its log-likelihood is that of the coordinates. Its prototypes are
shown in the original variables, as those of a self-organising map of
principal coordinates: the component planes and the glyphs of
[autoplot()](https://fabrice-rossi.github.io/yasomi/reference/autoplot.gtm_fit.md),
[`som_plotly()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.md)
and
[`som_girafe()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.md)
draw the original variables. The original observations are not kept: the
R squared in the titles of the planes is the share of the variance of
the projections of the observations on the principal axes.
[predict()](https://fabrice-rossi.github.io/yasomi/reference/predict.som_numeric.md),
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md),
[`posterior_means()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md)
and
[logLik()](https://fabrice-rossi.github.io/yasomi/reference/logLik.gtm_fit.md)
take new data in the original variables. The magnification factors are
those of the mapping in the space of the original variables, as the
principal axes are orthonormal. The data cannot be scaled by `scaling`
in
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md):
scale them before their reduction.

## Several dissimilarities and Nyström approximations

A list of `"dist"` objects on the same observations is combined into the
dissimilarity \\\sqrt{\sum_m d_m^2}\\, to which the GTM of
dissimilarities is fitted (see the section "Several dissimilarities" of
[fit()](https://fabrice-rossi.github.io/yasomi/reference/fit.som_model.md)).
The dissimilarities all have the weight 1, kept in the component
`dissimilarity_weights`, so that they should be on comparable scales: a
GTM does not adapt their weights, as a self-organising map can. New
observations are given as a list of matrices, one per dissimilarity.

The GTM of a Nyström approximation of dissimilarities or of a kernel
(see
[`nystrom_data()`](https://fabrice-rossi.github.io/yasomi/reference/nystrom_data.md))
is the GTM of vector data fitted to the coordinates of the observations
on the axes of the landmarks: an iteration costs as much as that of
vector data with as many variables as there are axes, where the GTM of
the whole dissimilarities grows with the square of the number of
observations. Its log-likelihood is that of the coordinates, the
dimension of the Gaussians their number, and the displays draw the
coordinates. New observations are given by their dissimilarities (or
kernel values) to the landmarks, as for a self-organising map. The
coordinates cannot be scaled by `scaling` in
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md):
scale the dissimilarities before the approximation, as the mapping
collapses on data with large units (see Details).

## References

Bishop, C. M., Svensén, M. and Williams, C. K. I. (1998) GTM: the
generative topographic mapping, *Neural Computation*, 10(1), 215–234.

Bishop, C. M., Svensén, M. and Williams, C. K. I. (1998b) Developments
of the generative topographic mapping, *Neurocomputing*, 21(1–3),
203–224.

Böhning, D. (1992) Multinomial logistic regression algorithm, *Annals of
the Institute of Statistical Mathematics*, 44(1), 197–200,
[doi:10.1007/BF00048682](https://doi.org/10.1007/BF00048682) .

Gisbrecht, A., Mokbel, B. and Hammer, B. (2011) Relational generative
topographic mapping, *Neurocomputing*, 74(9), 1359–1371,
[doi:10.1016/j.neucom.2010.12.011](https://doi.org/10.1016/j.neucom.2010.12.011)
.

Kabán, A. and Girolami, M. (2001) A combined latent class and trait
model for the analysis and visualization of discrete data, *IEEE
Transactions on Pattern Analysis and Machine Intelligence*, 23(8),
859–872, [doi:10.1109/34.946989](https://doi.org/10.1109/34.946989) .

Law, M. H. C., Figueiredo, M. A. T. and Jain, A. K. (2004) Simultaneous
feature selection and clustering using mixture models, *IEEE
Transactions on Pattern Analysis and Machine Intelligence*, 26(9),
1154–1166,
[doi:10.1109/TPAMI.2004.71](https://doi.org/10.1109/TPAMI.2004.71) .

Maniyar, D. M. and Nabney, I. T. (2006) Data visualization with
simultaneous feature selection, *IEEE Symposium on Computational
Intelligence in Bioinformatics and Computational Biology*,
[doi:10.1109/CIBCB.2006.330985](https://doi.org/10.1109/CIBCB.2006.330985)
.

Randrianandrasana, M. F., Mumtaz, S. and Nabney, I. T. (2015)
Visualisation of heterogeneous data with the generalised generative
topographic mapping, in: *Proceedings of the 6th International
Conference on Information Visualization Theory and Applications*, pp.
233–238,
[doi:10.5220/0005305002330238](https://doi.org/10.5220/0005305002330238)
.

Vellido, A. (2006) Missing data imputation through GTM as a mixture of
t-distributions, *Neural Networks*, 19(10), 1624–1635,
[doi:10.1016/j.neunet.2005.11.003](https://doi.org/10.1016/j.neunet.2005.11.003)
.

## See also

Other GTM:
[`format.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/format.gtm_fit.md),
[`gtm_model()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_model.md),
[`gtm_robust()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_robust.md),
[`gtm_saliency()`](https://fabrice-rossi.github.io/yasomi/reference/gtm_saliency.md),
[`logLik.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/logLik.gtm_fit.md),
[`magnification()`](https://fabrice-rossi.github.io/yasomi/reference/magnification.md),
[`responsibilities()`](https://fabrice-rossi.github.io/yasomi/reference/responsibilities.md),
[`som_girafe.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_girafe.gtm_fit.md),
[`som_plotly.gtm_fit()`](https://fabrice-rossi.github.io/yasomi/reference/som_plotly.gtm_fit.md)

## Examples

``` r
X <- scale(iris[1:4])
gtm <- fit(gtm_model(som_grid(20, 20, topology = "hexagonal")), X)
gtm
#> 
#> ── Generative topographic mapping ──
#> 
#> • Grid: hexagonal grid of 20 x 20 units, diameter 25.51.
#> • Basis: 9 Gaussian functions and a constant, on a hexagonal grid of 3 x 3
#> units, diameter 2.646, standard deviation 8.616 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, 118 iterations, converged.
#> • Variance of the Gaussians: 0.03602.
summary(gtm)
#> 
#> ── Generative topographic mapping ──
#> 
#> • Log-likelihood: -399.148, AIC 880.296, BIC 1003.73.
#> • Quantisation error: 0.0835596.
#> • 150 observations, 291 empty units.
#> • Grid: hexagonal grid of 20 x 20 units, diameter 25.51.
#> • Basis: 9 Gaussian functions and a constant, on a hexagonal grid of 3 x 3
#> units, diameter 2.646, standard deviation 8.616 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, 118 iterations, converged.
#> • Variance of the Gaussians: 0.03602.
logLik(gtm)
#> 'log Lik.' -399.148 (df=41)
table(predict(gtm, X)$.unit == gtm$unit)
#> 
#> TRUE 
#>  150 
# the same mapping from the Euclidean distances
relational <- fit(
  gtm_model(som_grid(20, 20, topology = "hexagonal")), dist(X)
)
relational
#> 
#> ── Generative topographic mapping ──
#> 
#> • Grid: hexagonal grid of 20 x 20 units, diameter 25.51.
#> • Data: dissimilarities, embedded in 4 dimensions.
#> • Basis: 9 Gaussian functions and a constant, on a hexagonal grid of 3 x 3
#> units, diameter 2.646, standard deviation 8.616 (width 1).
#> • Regularisation: 0.001.
#> • Training: EM algorithm, 118 iterations, converged.
#> • Variance of the Gaussians: 0.03602.
all.equal(relational$prototypes %*% X, gtm$prototypes,
  check.attributes = FALSE
)
#> [1] TRUE
ggplot2::autoplot(gtm, colour = iris$Species)
```
