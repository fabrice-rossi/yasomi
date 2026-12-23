#' @importFrom generics fit
#' @export
generics::fit

#' Fit a self-organising map to data
#'
#' `fit()` fits a self-organising map, specified by [som_model()], to data.
#' The type of the data selects the variant of the map:
#'
#' - a numeric matrix or a data frame (vector data): the standard
#'   self-organising map (Kohonen, 2001), whose prototypes are vectors; the
#'   factors of a data frame, and its character and logical columns, are
#'   coded by the indicators of their levels (see the section "Factors" of
#'   [som_model()]);
#' - a `"dist"` object (dissimilarities between the observations): the
#'   *relational* self-organising map (Hammer and Hasenfuss, 2010), whose
#'   prototypes are virtual linear combinations of the observations, the
#'   dissimilarities between the observations and the prototypes being
#'   computed from the dissimilarities between the observations by the
#'   relational formula;
#' - a list of `"dist"` objects, several dissimilarities between the same
#'   observations (e.g. computed from different sources of data): the
#'   relational self-organising map of their weighted combination, whose
#'   weights can be adapted during the training (see the section "Several
#'   dissimilarities");
#' - a kernel matrix (a `"kernel_matrix"` object, see [as_kernel_matrix()]),
#'   holding all the evaluations of a positive semi-definite kernel on pairs
#'   of observations: the *kernel* self-organising map (Boulet et al., 2008),
#'   which (implicitly) fits a map in the feature space of the kernel, whose
#'   prototypes are also linear combinations of the observations;
#' - a Nyström approximation of dissimilarities or of a kernel (a
#'   `"nystrom_data"` object, see [nystrom_data()]), computed from a subset
#'   of the observations, the landmarks: the map of vector data fitted to
#'   the coordinates of the approximation, for data too large for the
#'   relational and kernel maps, whose cost grows as the square of the
#'   number of observations;
#' - the principal coordinates of vector data (a `"reduced_data"` object,
#'   see [reduced_data()]): the map of vector data fitted to the
#'   coordinates, for data with many variables, such as the sparse matrices
#'   of documents described by their terms;
#' - a two-dimensional contingency table (a `"table"` object): KORRESP,
#'   which maps the rows and the columns of the table on the same grid (see
#'   the section "Contingency tables").
#'
#' For dissimilarities and kernels, the prototypes are given by their
#' coefficients over the observations, one row per unit and one column per
#' observation. The coefficients of each prototype sum to one, as the
#' relational formula needs: given initial coefficients that do not sum to
#' one are taken as coefficients over the observations centred on their
#' centre of mass, and completed accordingly. Heskes' assignment rule is
#' implemented for vector data only.
#'
#' A one-sided `formula` selects and transforms the variables of a data
#' frame, as in [lm()]: `fit(model, ~ log(gdp) + fertility + region, data =
#' df)` fits the map to the logarithm of `gdp`, `fertility` and the
#' indicators of the factor `region`, and `~ .` takes all the columns. The
#' formula cannot contain interactions. Missing values are kept (see below).
#' The fitted map keeps its terms, so that [predict()] and the measures
#' evaluate it on new data, which must then be a data frame holding the
#' variables of the formula. `fit(model, formula, data)`, the order of
#' tidyclust and parsnip, is accepted too.
#'
#' The optional `weights` of the observations act as replication counts: an
#' observation of weight 2 has the same influence on the fit as two copies of
#' this observation.
#'
#' Vector data may contain missing values (`NA`), as long as each
#' observation and each variable has an observed value (Cottrell and
#' Letrémy, 2005): the distances between an observation and the prototypes
#' are computed on its observed variables only, and each variable of a
#' prototype is updated from the observed values of this variable (by the
#' batch and the online algorithms). The initialisations replace the missing
#' values by the (weighted) means of their variables. [predict()] and the
#' quality measures compute the distances in the same way, and
#' [som_impute()] fills the missing values from the prototypes; the
#' measures and displays that need the observations themselves use the data
#' completed in this way: the sums of squares of [super_cluster()],
#' [trustworthiness()], the `"data"` and `"projection"` displays.
#'
#' The online algorithm ([som_online()]) presents the observations in a
#' random order: set the seed of the random number generator of R with
#' [set.seed()] to reproduce a fit. The batch algorithm is deterministic,
#' except for the random initialisations ([som_init_random()]).
#'
#' @section Several dissimilarities:
#' A list of `"dist"` objects describing the same observations is combined
#' into a single dissimilarity, to which a relational map is fitted:
#' \deqn{d(x_i, x_j) = \sqrt{\sum_m \lambda_m d_m^2(x_i, x_j)}.}{d(x[i],
#' x[j]) = sqrt(sum_m lambda[m] d[m](x[i], x[j])^2).}
#' Olteanu and Villa-Vialaneix (2015) combine the dissimilarities in the
#' same way in their multiple relational self-organising map, but adapt the
#' weights differently (see below).
#'
#' Without adaptive weights, the weights \eqn{\lambda_m}{lambda[m]} are 1,
#' with every algorithm ([som_batch()], [som_online()] and [som_median()]).
#' The dissimilarities on the largest scales then dominate the
#' combination: bring them to a common scale first, e.g. by dividing each by
#' its root mean square. To give a dissimilarity the weight \eqn{w},
#' multiply it by \eqn{\sqrt{w}}{sqrt(w)}.
#'
#' With `som_batch(adaptive = TRUE)`, the weights are adapted during the
#' training, as the weights of the variables of vector data (de Carvalho et
#' al., 2016; see [som_adaptive()]). After each update of the prototypes,
#' they minimise the energy of the map under the constraint that their
#' product is 1:
#' \deqn{\lambda_m = \frac{(\prod_l S_l)^{1/M}}{S_m},}{lambda[m] =
#' prod(S)^(1/M) / S[m],}
#' where \eqn{M} is the number of dissimilarities and \eqn{S_m}{S[m]} the
#' dispersion of the dissimilarity \eqn{m} within the neighbourhoods of the
#' map:
#' \deqn{S_m = \sum_i \sum_u w_i h_{u c(i)} d_m^2(x_i, p_u).}{S[m] = sum_i
#' sum_u w[i] h[u, c(i)] d[m](x[i], p[u])^2.}
#' Here \eqn{w_i}{w[i]} is the weight of the observation \eqn{i},
#' \eqn{h_{u c(i)}}{h[u, c(i)]} the influence of its unit \eqn{c(i)} on the
#' unit \eqn{u}, and \eqn{d_m^2(x_i, p_u)}{d[m](x[i], p[u])^2} the squared
#' dissimilarity between the observation and the prototype of \eqn{u},
#' computed by the relational formula from the dissimilarity \eqn{m}
#' alone. Every dissimilarity then contributes the same amount,
#' \eqn{\lambda_m S_m}{lambda[m] S[m]}, to the energy. A dissimilarity that
#' varies little within the neighbourhoods, which the map therefore
#' organises well, receives a large weight. With `som_adaptive(groups = )`
#' giving the group of each dissimilarity, in the order of the list, the
#' dissimilarities of a group share their weight.
#'
#' With adaptive weights, the map does not depend on the scales of the
#' dissimilarities. The weights start from those that the formula above
#' gives to the total dispersions of the dissimilarities, half their
#' weighted mean squares:
#' \deqn{T_m = \frac{\sum_i \sum_j w_i w_j d_m^2(x_i, x_j)}{2 (\sum_i
#' w_i)^2}.}{T[m] = sum_i sum_j w[i] w[j] d[m](x[i], x[j])^2 / (2
#' (sum_i w[i])^2).}
#' These are the dispersions of a map of a single unit: the initial weights
#' are inversely proportional to them, with a product of 1, and the
#' dissimilarities start standardised. The initialisation uses their
#' combination with these weights. Multiplying a dissimilarity by a
#' constant then changes its weight, not the map. The weights themselves
#' depend on the scales: bring the dissimilarities to a common scale to
#' compare them. A dissimilarity that the map makes nearly constant within
#' its neighbourhoods can take almost all the weight (see
#' [som_adaptive()]).
#'
#' When each dissimilarity is the Euclidean distance computed on a group of
#' variables, the combination is the Euclidean distance of all the
#' variables, each weighted by its group. With adaptive weights, the map is
#' then the map of the vector data with the adaptive weights of these
#' groups (`som_batch(adaptive = som_adaptive(groups), cut = 0)`).
#'
#' Olteanu and Villa-Vialaneix (2015) give the weights a sum of 1 and
#' update them by projected stochastic gradient steps during the online
#' training. yasomi adapts them in the batch algorithm only:
#' [som_online()] keeps the weights 1.
#'
#' The fitted map is relational. It holds the weights in its
#' `dissimilarity_weights` component, named as the elements of the list
#' (`dissimilarity_1`, ... when the list has no names). [predict()] needs
#' a list of matrices, one per dissimilarity, between the training and the
#' new observations, in the same order or with the same names.
#'
#' @section Contingency tables:
#' A two-dimensional contingency table is analysed by KORRESP (Cottrell et
#' al., 2004; Cottrell and Letrémy, 2005), which maps its rows and its
#' columns on the same grid. The table is a `"table"` object, given e.g. by
#' [table()] or [xtabs()], or a matrix of counts turned into a table by
#' [as.table()].
#' With \eqn{p_{ij}}{p[i, j]} the relative frequencies of the table and
#' \eqn{r_i}{r[i]} and \eqn{c_j}{c[j]} their margins, the row \eqn{i} is
#' described, as in correspondence analysis, by the vector
#' \eqn{p_{ij} / (r_i \sqrt{c_j})}{p[i, j] / (r[i] sqrt(c[j]))}, whose
#' Euclidean distances are the chi-squared distances between the profiles
#' of the rows, and the columns symmetrically. Each row is extended by the
#' mean of the vectors of the columns given the row, weighted by the
#' conditional frequencies \eqn{p_{ij} / r_i}{p[i, j] / r[i]}, and each
#' column by the mean of the vectors of the rows given the column: the
#' prototypes have both parts, but a row is compared with the prototypes on
#' its own part only, and a column on the other part. The batch algorithm
#' updates the prototypes with the extended vectors of the rows and of the
#' columns, weighted by their margins; the online algorithm ([som_online()])
#' presents alternately a row and a column drawn according to their
#' margins, the row being extended by the vector of a column drawn from its
#' conditional distribution given the row (and the column by a row drawn in
#' the same way), as in the original KORRESP.
#'
#' The fitted map has class `"som_korresp"` (and `"som_numeric"`). It holds
#' the extended vectors of the rows, then of the columns, in `data` (always
#' kept), their margins in `weights`, and their units in `unit`, named by
#' the labels of the table. [augment()][augment.som_fit()] gives the unit of
#' each row and column, and the `"labels"` display of
#' [autoplot()][autoplot.som_fit()] writes them in the cells of the map.
#' The quality measures compare each row and column with the prototypes on
#' its own part; [predict()] and the measures on new data are not
#' implemented. The margins weight the table: `weights` cannot be given.
#'
#' @section Disjunctive tables:
#' A survey, whose individuals are described by factors, is analysed by
#' KDISJ (Cottrell, Ibbou and Letrémy, 2004; Cottrell and Letrémy, 2005),
#' which maps the individuals and the levels of the factors on the same
#' grid. The survey is given as a complete disjunctive table, built by
#' [disjunctive_table()]: a data frame of factors is otherwise coded as
#' vector data (see the section "Factors" of [som_model()]).
#' With \eqn{d_{ij}}{d[i, j]} the indicator of the level \eqn{j} for the
#' individual \eqn{i}, \eqn{K} the number of factors and \eqn{b_j}{b[j]}
#' the number of individuals of the level \eqn{j}, the table is corrected
#' as in multiple correspondence analysis, into
#' \eqn{d_{ij} / \sqrt{K b_j}}{d[i, j] / sqrt(K b[j])}. An individual is
#' described by its row of the corrected table, and a level by its column:
#' all the levels have the same norm, and two levels are close when their
#' individuals overlap, whatever their frequencies. Each individual is
#' extended by the column of its rarest level, the most characteristic of
#' it (the mean of the columns of its rarest levels when several are
#' equally rare); the levels are not extended. A prototype has both parts,
#' but an individual is compared with the prototypes on its own part only,
#' and a level on the other part.
#'
#' The batch algorithm updates the first part of the prototypes with the
#' individuals, and the second part with the extensions of the individuals
#' and with the levels. The \eqn{n} individuals weigh \eqn{1 / n} each and
#' the \eqn{m} levels \eqn{1 / m}: the individuals and the levels count as
#' many presentations. The online algorithm ([som_online()]) presents
#' alternately an individual and a level, drawn uniformly, as in the
#' original KDISJ: an individual is extended by its rarest level (drawn at
#' random among those equally rare) and updates the whole prototypes, a
#' level updates their second part only.
#'
#' The fitted map has class `"som_kdisj"`, and the classes of a map of a
#' contingency table, the individuals being its rows and the levels its
#' columns. Its `data` hold the extended vectors of the individuals, then
#' the vectors of the levels (whose first part is missing), and its `unit`
#' the units of the individuals, then of the levels, named by the row
#' names of the survey and by `<variable>_<level>`.
#' [augment()][augment.som_fit()] gives them, the `"labels"` display of
#' [autoplot()][autoplot.som_fit()] writes them in the cells of the map,
#' and [level_deviations()] checks the positions of the levels against
#' their individuals. As for contingency tables, [predict()] and the
#' measures on new data are not implemented, and `weights` cannot be
#' given.
#'
#' @param object a SOM specification, created by [som_model()].
#' @param data the data: a numeric matrix, a data frame (whose factors are
#'   coded), a `"dist"` object, a list of `"dist"` objects, a kernel matrix,
#'   a Nyström approximation, principal coordinates, a contingency table or
#'   a disjunctive table (see Details).
#' @param formula an optional one-sided formula, the variables of `data` (a
#'   data frame) to which the map is fitted (see Details).
#' @param ... not used.
#' @param weights optional weights of the observations (see Details).
#' @param keep_data whether the data are stored in the fitted map, which
#'   some functions need (e.g. [kaski_lagus_error()] without
#'   new data, the `"data"` and `"projection"` displays of
#'   [autoplot()][autoplot.som_fit()]).
#' @param keep_history whether the prototypes used by each assignment of
#'   the observations during the training are stored in the fitted map, for
#'   [training_quality()].
#' @param verbose whether to report the training at its end, in messages of
#'   class `"yasomi_message_training"`: the quantisation error reached with
#'   each radius and, with the stepwise annealing, the number of epochs and
#'   whether the partition was stable.
#' @returns A fitted map, an object of class `"som_fit"` and of a class
#'   specific to the data, `"som_numeric"`, `"som_relational"` or
#'   `"som_kernel"`: a list with components
#'
#'   - `model`: the specification of the map, with its radii (`radii`);
#'   - `prototypes`: the prototypes, one row per unit (see Details for their
#'     representation), the columns of vector prototypes named as the
#'     variables;
#'   - `unit`: the index of the best matching unit of each observation;
#'   - `trace`: the training trace, a data frame with one row per assignment
#'     of the observations to the units, with columns `step` (the index of
#'     the radius), `radius`, `iteration` (the epoch for this radius, `NA`
#'     for the final assignment; with [som_online()], the number of
#'     presentations of observations so far, the last row being the final
#'     assignment), `error` (the quantisation error of the assignment),
#'     `stable` (whether the assignment did not change) and, for
#'     dissimilarities, kernels and the online algorithm, `oscillating`
#'     (whether it came back to the previous one);
#'   - `data`: the data, when `keep_data` is `TRUE` (a numeric matrix for
#'     vector data, scaled when the specification scales them; for a data
#'     frame with factors or a formula, the coded matrix, with one column per
#'     numerical variable or term and one per level of a factor, see the
#'     section "Factors" of [som_model()]; for several dissimilarities, the
#'     `"dist"` object of their combination with the final weights);
#'   - `weights`: the weights of the observations (`NULL` without weights);
#'   - `history`: when `keep_history` is `TRUE`, the prototypes used by each
#'     assignment, an array with one slice per row of `trace` (units x
#'     variables x assignments for vector data, units x observations x
#'     assignments for dissimilarities and kernels);
#'   - `cache`: intermediate results reused by the computations of
#'     distances to the prototypes of relational and kernel maps;
#'   - `scaling`: for vector data scaled by the specification (the
#'     `scaling` argument of [som_model()]) or with factors, a list with
#'     components `centre` and `scale`, the values subtracted from and
#'     dividing the variables (and the indicators of the factors);
#'   - `coding`: for a data frame with factors or a formula, the coding of
#'     the variables, which [predict()] applies to new data (`NULL`
#'     otherwise): an internal description of the levels of the factors and
#'     of the terms of the formula, whose content may change; the names of
#'     the columns of the prototypes give the variable of each column;
#'   - `robust_weights`: with the robust updates of [som_batch()], the
#'     robust weights of the observations computed from the final
#'     assignment;
#'   - `variable_weights`: with the adaptive weights of the variables
#'     ([som_adaptive()]), the final weights of the variables, one per
#'     column of the prototypes, named as them (the columns of a group, or
#'     the indicators of a factor, sharing their weight);
#'   - `medians`: for the median algorithm ([som_median()]), the indices
#'     of the observations that are the prototypes;
#'   - `dissimilarity_weights`: for a map fitted to several dissimilarities,
#'     the weights of the dissimilarities (1 without adaptive weights), named
#'     as the elements of the list;
#'   - `weight_history`: with adaptive weights, a matrix of their values
#'     during the training, one row per update and one column per weight of
#'     `variable_weights` or `dissimilarity_weights`. The first row holds
#'     the initial weights, and the row `k + 1` the weights computed after
#'     the assignment `k` of `trace` (of `sparse$trace` for sparse weights
#'     refitted). `autoplot(map, type = "weights")` draws it;
#'   - `sparse`: with sparse adaptive weights ([som_adaptive()]), a list
#'     describing the sparse training: `weights`, the weights at its end,
#'     as `variable_weights` or `dissimilarity_weights`; `views`, a data
#'     frame with one row per view (variable, group or dissimilarity) and
#'     columns `view` (its name), `kept` (whether it is kept) and `ratio`
#'     (the ratio of its between dispersion to its threshold at the last
#'     update); `margin`; and `trace`, the training trace of the sparse
#'     training (`trace` being that of the refit).
#' @references Kohonen, T. (2001) *Self-Organizing Maps*, 3rd edition,
#'   Springer Series in Information Sciences 30, Springer.
#'
#'   Hammer, B. and Hasenfuss, A. (2010) Topographic mapping of large
#'   dissimilarity data sets, *Neural Computation*, 22(9), 2229--2284.
#'
#'   Olteanu, M. and Villa-Vialaneix, N. (2015) On-line relational and
#'   multiple relational SOM, *Neurocomputing*, 147, 15--30.
#'
#'   de Carvalho, F. A. T., Bertrand, P. and Simões, E. C. (2016) Batch SOM
#'   algorithms for interval-valued data with automatic weighting of the
#'   variables, *Neurocomputing*, 182, 66--81.
#'
#'   Cottrell, M. and Letrémy, P. (2005) Missing values: processing with
#'   the Kohonen algorithm, in: *Proceedings of Applied Stochastic Models
#'   and Data Analysis (ASMDA 2005)*, pp. 489--496.
#'
#'   Cottrell, M., Ibbou, S. and Letrémy, P. (2004) SOM-based algorithms
#'   for qualitative variables, *Neural Networks*, 17(8--9), 1149--1167.
#'
#'   Cottrell, M. and Letrémy, P. (2005) How to use the Kohonen algorithm to
#'   simultaneously analyze individuals and modalities in a survey,
#'   *Neurocomputing*, 63, 193--207.
#'
#'   Boulet, R., Jouve, B., Rossi, F. and Villa, N. (2008) Batch kernel SOM
#'   and related Laplacian methods for social network analysis,
#'   *Neurocomputing*, 71(7--9), 1257--1273.
#' @seealso [som_model()] for the specification of the map,
#'   [autoplot()][autoplot.som_fit()] to display a fitted map,
#'   [quantisation_error()] for its quality.
#' @family SOM fitting
#' @examples
#' X <- scale(iris[1:4])
#' model <- som_model(som_grid(7, 7, topology = "hexagonal"))
#' map <- fit(model, X)
#' map
#' summary(map)
#'
#' # the relational SOM on the Euclidean distances
#' rmap <- fit(update(model, init = som_init_random("partition")), dist(X))
#' head(u_matrix(rmap))
#'
#' # a formula, with a factor coded by the indicators of its levels
#' fmap <- fit(
#'   update(model, scaling = "unit_variance"),
#'   ~ log(Sepal.Length) + Petal.Width + Species,
#'   data = iris
#' )
#' colnames(fmap$prototypes)
#' predict(fmap, iris[c(1, 51, 101), ])
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' ggplot2::autoplot(map)
#' ggplot2::autoplot(rmap, type = "u_matrix")
#' @export
fit.som_model <- function(object, data, formula = NULL, ..., weights = NULL,
                          keep_data = TRUE, keep_history = FALSE,
                          verbose = FALSE) {
  rlang::check_dots_empty()
  validate_som_model(object)
  check_flag(keep_data)
  check_flag(keep_history)
  check_flag(verbose)
  arguments <- formula_first(data, formula)
  data <- prepare_training_data(arguments$data, arguments$formula, object)
  check_scaling(object, data)
  check_median_update(object$algorithm, data)
  if (!is.null(weights)) {
    check_weights(weights, data_size(data))
  }
  fit_som(
    data, object, weights, keep_data, keep_history, verbose,
    call = rlang::current_env()
  )
}

#' Accept the formula before the data
#'
#' `fit(spec, ~ x + y, data = df)` and `fit(spec, df, ~ x + y)` match the
#' arguments of `fit.som_model()` directly; `fit(spec, ~ x + y, df)`, the
#' order of tidyclust, gives the formula as `data` and the data as
#' `formula`, which are swapped.
#'
#' @param data,formula the arguments of `fit()`.
#' @param call the environment of the call, for the error messages.
#' @returns A list with components `data` and `formula`.
#' @noRd
formula_first <- function(data, formula, call = rlang::caller_env()) {
  if (inherits(data, "formula")) {
    if (is.null(formula)) {
      cli::cli_abort(
        c("The data of the formula are missing",
          "i" = "Use {.code fit(model, ~ x + y, data = df)}."
        ),
        call = call
      )
    }
    return(list(data = formula, formula = data))
  }
  list(data = data, formula = formula)
}

#' Fit a self-organising map to a type of data
#'
#' The internal generic of `fit.som_model()`, with one method per type of
#' data. The arguments are already checked.
#'
#' @param data the data, prepared by `prepare_data()`.
#' @param model the SOM specification.
#' @param weights the weights of the observations, or `NULL`.
#' @param keep_data whether to store the data.
#' @param keep_history whether to store the prototypes used by each
#'   assignment.
#' @param verbose whether to report the training.
#' @param call the environment of the call, for the error messages.
#' @returns A fitted map (see `fit.som_model()`).
#' @noRd
fit_som <- function(data, model, weights, keep_data, keep_history, verbose,
                    call) {
  UseMethod("fit_som")
}

#' Create a fitted map from its components
#'
#' @param model the SOM specification.
#' @param prototypes the matrix of the prototypes.
#' @param unit the best matching units of the observations.
#' @param trace the training trace.
#' @param data,weights the data and their weights, or `NULL`.
#' @param cache intermediate results of the variant.
#' @param history the prototypes used by each assignment, or `NULL`.
#' @param class the class specific to the type of data.
#' @returns An object of class `class` and `"som_fit"`.
#' @noRd
new_som_fit <- function(model, prototypes, unit, trace, data = NULL,
                        weights = NULL, cache = list(), history = NULL,
                        class) {
  structure(
    list(
      model = model, prototypes = prototypes, unit = as.integer(unit),
      trace = trace, data = data, weights = weights, cache = cache,
      history = history
    ),
    class = c(class, "som_fit")
  )
}

#' Prepare the data of a fit
#'
#' Checks the data and turns vector data into a numeric matrix, keeping the
#' names of the variables.
#'
#' @param data the data.
#' @param missing whether vector data may contain missing values; each
#'   observation must then have an observed value (and, with `training`,
#'   each variable too).
#' @param training whether the data are training data.
#' @param multiple whether a list of `"dist"` objects (several
#'   dissimilarities of the same observations) and a contingency table (a
#'   `"table"` object) are accepted.
#' @param arg the name of the argument, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns A numeric matrix, `data` itself for a `"dist"` object, a
#'   kernel matrix or a contingency table, or a `"dist_list"` object for a
#'   list of `"dist"` objects.
#' @noRd
prepare_data <- function(data, missing = FALSE, training = TRUE,
                         multiple = FALSE, arg = rlang::caller_arg(data),
                         call = rlang::caller_env()) {
  if (inherits(data, "dist") || inherits(data, "kernel_matrix")) {
    return(data)
  }
  if (multiple && inherits(data, "table")) {
    check_contingency_table(data, call)
    return(data)
  }
  reduced <- c("disjunctive_table", "nystrom_data", "reduced_data")
  if (multiple && inherits(data, reduced)) {
    return(data)
  }
  dist_list <- multiple && is.list(data) && !is.data.frame(data) &&
    length(data) > 0L && all(vapply(data, inherits, logical(1), "dist"))
  if (dist_list) {
    return(prepare_dist_list(data, arg, call))
  }
  if (is.data.frame(data)) {
    numeric <- vapply(data, is.numeric, logical(1))
    if (!all(numeric)) {
      # nolint next: object_usage_linter. Used in a cli message.
      others <- names(data)[!numeric]
      cli::cli_abort(
        c("The variables of {.arg {arg}} must be numeric",
          "x" = "{cli::qty(length(others))}Variable{?s} {.field {others}}
            {?is/are} not numeric."
        ),
        class = "yasomi_error_unsupported",
        call = call
      )
    }
    data <- as.matrix(data)
  } else if (is.numeric(data) && is.null(dim(data))) {
    data <- as.matrix(data)
  }
  if (training && inherits(data, "Matrix")) {
    cli::cli_abort(
      c("{.arg {arg}} must be a numeric matrix or data frame, a {.cls dist}
        object or a kernel matrix",
        "x" = "{.arg {arg}} is a matrix of the Matrix package.",
        "i" = "Reduce it to its principal coordinates with
          {.fn reduced_data}, which keeps a sparse matrix sparse."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  if (!(is.matrix(data) && is.numeric(data))) {
    cli::cli_abort(
      c("{.arg {arg}} must be a numeric matrix or data frame, a {.cls dist}
        object or a kernel matrix",
        "x" = "{.arg {arg}} is {.obj_type_friendly {data}}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  if (anyNA(data)) {
    if (!missing) {
      cli::cli_abort(
        c("{.arg {arg}} must not contain missing values",
          "x" = "{.arg {arg}} has missing values in
            {.val {sum(!stats::complete.cases(data))}} observation{?s}."
        ),
        class = "yasomi_error_unsupported",
        call = call
      )
    }
    check_missing_values(data, training, arg, call)
  }
  data
}

#' Check that the missing values of vector data leave enough values
#'
#' @param data a numeric matrix with missing values.
#' @param training whether the data are training data, whose variables must
#'   all have an observed value.
#' @param arg the name of the argument, for the error messages.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` invisibly, or stops.
#' @noRd
check_missing_values <- function(data, training, arg, call) {
  observed <- !is.na(data)
  # nolint next: object_usage_linter. Used in a cli message.
  empty_rows <- which(rowSums(observed) == 0)
  if (length(empty_rows) > 0) {
    cli::cli_abort(
      c("Each observation of {.arg {arg}} must have an observed value",
        "x" = "{cli::qty(length(empty_rows))}Observation{?s} {empty_rows}
          {cli::qty(length(empty_rows))}{?has/have} only missing values."
      ),
      class = "yasomi_error_missing_data",
      call = call
    )
  }
  empty_columns <- which(colSums(observed) == 0)
  if (training && length(empty_columns) > 0) {
    # nolint next: object_usage_linter. Used in a cli message.
    variables <- if (is.null(colnames(data))) {
      empty_columns
    } else {
      colnames(data)[empty_columns]
    }
    cli::cli_abort(
      c("Each variable of {.arg {arg}} must have an observed value",
        "x" = "{cli::qty(length(empty_columns))}Variable{?s} {.field
          {variables}} {cli::qty(length(empty_columns))}{?has/have} only
          missing values."
      ),
      class = "yasomi_error_missing_data",
      call = call
    )
  }
  invisible(NULL)
}

#' Number of observations and type of prepared data
#'
#' @param data the data, prepared by `prepare_data()`.
#' @returns `data_size()` returns the number of observations, `data_type()`
#'   `"numerical"`, `"relational"`, `"multiple"` (several dissimilarities),
#'   `"contingency"`, `"disjunctive"`, `"kernel"`, `"reduced"` (principal
#'   coordinates) or `"nystrom"` (a
#'   Nyström approximation).
#' @noRd
data_size <- function(data) {
  if (inherits(data, "table")) {
    sum(dim(data))
  } else if (inherits(data, "disjunctive_table")) {
    sum(dim(data$indicators))
  } else if (inherits(data, c("nystrom_data", "reduced_data"))) {
    nrow(data$coordinates)
  } else if (inherits(data, "dist_list")) {
    attr(data[[1]], "Size")
  } else if (inherits(data, "dist")) {
    attr(data, "Size")
  } else {
    nrow(data)
  }
}

#' @rdname data_size
#' @noRd
data_type <- function(data) {
  if (inherits(data, "dist")) {
    "relational"
  } else if (inherits(data, "dist_list")) {
    "multiple"
  } else if (inherits(data, "table")) {
    "contingency"
  } else if (inherits(data, "disjunctive_table")) {
    "disjunctive"
  } else if (inherits(data, "nystrom_data")) {
    "nystrom"
  } else if (inherits(data, "reduced_data")) {
    "reduced"
  } else if (inherits(data, "kernel_matrix")) {
    "kernel"
  } else {
    "numerical"
  }
}
