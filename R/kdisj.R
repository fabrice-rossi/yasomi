#' Complete disjunctive table of a survey
#'
#' `disjunctive_table()` describes the individuals of a survey by the
#' indicators of the levels of its variables: the complete disjunctive table
#' of multiple correspondence analysis. [fit()][fit.som_model()] maps the
#' individuals and the levels of such a table together by KDISJ (see the
#' section "Disjunctive tables" of [fit()][fit.som_model()]).
#'
#' Each column of `data`, or each term of `formula`, is a variable of the
#' survey: a factor, a character or a logical vector. An ordered factor is a
#' factor as any other. The levels of a variable are those observed, in the
#' order of the factor, or sorted as in the C locale for characters and
#' logicals. Every individual must have a level of every variable: missing
#' values are refused. Numerical variables must be cut into classes first,
#' e.g. by [cut()].
#'
#' @param data a data frame, one row per individual.
#' @param formula `NULL` (default) for all the columns of `data`, or a
#'   one-sided formula of the variables, which can transform them, e.g.
#'   `~ region + cut(age, 3)`.
#' @returns An object of class `"disjunctive_table"`, a list with
#'   components
#'
#'   - `indicators`: the complete disjunctive table, a 0/1 matrix with one
#'     row per individual, named by the row names of `data`, and one column
#'     per level, named `<variable>_<level>`;
#'   - `variable`: the variable of each level;
#'   - `level`: the name of each level.
#'
#'   `format()` returns a short description of the table, which `print()`
#'   writes.
#' @seealso [fit()][fit.som_model()] to map the table, and
#'   [level_deviations()] to check the positions of the levels on the map.
#' @examples
#' cars <- data.frame(
#'   cylinders = factor(mtcars$cyl),
#'   gears = factor(mtcars$gear),
#'   transmission = factor(mtcars$am, labels = c("automatic", "manual")),
#'   engine = factor(mtcars$vs, labels = c("V-shaped", "straight")),
#'   row.names = rownames(mtcars)
#' )
#' survey <- disjunctive_table(cars)
#' survey
#' head(survey$indicators)
#' # a formula selects and transforms the variables
#' disjunctive_table(mtcars, ~ factor(cyl) + cut(mpg, 3))
#' @export
disjunctive_table <- function(data, formula = NULL) {
  call <- rlang::current_env()
  if (!is.data.frame(data)) {
    cli::cli_abort(
      c("{.arg data} must be a data frame",
        "x" = "{.arg data} is {.obj_type_friendly {data}}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  if (!is.null(formula)) {
    data <- formula_frame(formula, data, "data", call)$frame
  }
  if (ncol(data) == 0L || nrow(data) == 0L) {
    cli::cli_abort(
      c("{.arg data} must have individuals and variables",
        "x" = "{.arg data} has {nrow(data)} row{?s} and {ncol(data)}
          column{?s}."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  categorical <- vapply(data, function(x) {
    is.factor(x) || is.character(x) || is.logical(x)
  }, logical(1))
  if (!all(categorical)) {
    # nolint next: object_usage_linter. Used in a cli message.
    others <- names(data)[!categorical]
    cli::cli_abort(
      c("The variables of a disjunctive table must be factors",
        "x" = "{cli::qty(length(others))}Variable{?s} {.field {others}}
          {?is/are} not a factor, a character or a logical vector.",
        "i" = "Cut numerical variables into classes first, e.g. with
          {.fn cut}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  missing <- vapply(data, anyNA, logical(1))
  if (any(missing)) {
    # nolint next: object_usage_linter. Used in a cli message.
    incomplete <- names(data)[missing]
    cli::cli_abort(
      c("A disjunctive table must not contain missing values",
        "x" = "{cli::qty(length(incomplete))}Variable{?s}
          {.field {incomplete}} {?has/have} missing values.",
        "i" = "Every individual must have a level of every variable."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  blocks <- lapply(names(data), function(name) {
    values <- as.character(data[[name]])
    levels <- observed_levels(data[[name]])
    indicators <- 1 * outer(values, levels, "==")
    list(
      indicators = indicators, variable = rep(name, length(levels)),
      level = levels
    )
  })
  indicators <- do.call(cbind, lapply(blocks, `[[`, "indicators"))
  variable <- unlist(lapply(blocks, `[[`, "variable"))
  level <- unlist(lapply(blocks, `[[`, "level"))
  dimnames(indicators) <- list(rownames(data), paste0(variable, "_", level))
  structure(
    list(indicators = indicators, variable = variable, level = level),
    class = "disjunctive_table"
  )
}

#' @rdname disjunctive_table
#' @param x a disjunctive table.
#' @param ... not used.
#' @export
format.disjunctive_table <- function(x, ...) {
  # nolint start: object_usage_linter. Used in cli messages.
  individuals <- nrow(x$indicators)
  variables <- unique(x$variable)
  levels <- ncol(x$indicators)
  # nolint end
  cli::cli_format_method({
    cli::cli_h2("Disjunctive table")
    cli::cli_ul()
    cli::cli_li("{individuals} individual{?s}, {length(variables)}
      variable{?s}, {levels} level{?s}.")
    cli::cli_li("Variables: {.field {variables}}.")
    cli::cli_end()
  })
}

#' @rdname disjunctive_table
#' @export
print.disjunctive_table <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

#' Extended vectors of the individuals and the levels of a survey
#'
#' Corrects the complete disjunctive table as in multiple correspondence
#' analysis, \eqn{d_{ij} / \sqrt{K b_j}}, with \eqn{K} the number of
#' variables and \eqn{b_j} the number of individuals of the level \eqn{j}
#' (Cottrell, Ibbou and Letrémy, 2004). An individual is described by its
#' row of the corrected table, extended by the column of its rarest level
#' (the mean of the columns of its rarest levels when several are equally
#' rare); a level by its column, without extension: the first part of its
#' vector is missing.
#'
#' @param table a disjunctive table (see `disjunctive_table()`).
#' @returns A list with components `data`, the extended vectors (the
#'   individuals, then the levels, one per row), `weights`, those of the
#'   presentations (`1 / n` for each of the `n` individuals, `1 / m` for
#'   each of the `m` levels), `rows` and `columns`, the numbers of
#'   individuals and of levels, `rarest`, the rarest levels of each
#'   individual, and `kind`, `"disjunctive"`.
#' @noRd
kdisj_data <- function(table) {
  indicators <- table$indicators
  n <- nrow(indicators)
  m <- ncol(indicators)
  counts <- colSums(indicators)
  k <- length(unique(table$variable))
  corrected <- indicators / rep(sqrt(k * counts), each = n)
  columns <- t(corrected)
  rarest <- lapply(seq_len(n), function(i) {
    held <- unname(which(indicators[i, ] > 0))
    held[counts[held] == min(counts[held])]
  })
  extension <- matrix(
    vapply(rarest, function(levels) {
      colMeans(columns[levels, , drop = FALSE])
    }, double(n)),
    n, n,
    byrow = TRUE
  )
  data <- rbind(
    cbind(corrected, extension),
    cbind(matrix(NA_real_, m, m), columns)
  )
  individuals <- rownames(indicators)
  levels <- colnames(indicators)
  dimnames(data) <- list(
    c(individuals, levels),
    make.unique(c(levels, individuals))
  )
  list(
    data = data, weights = c(rep(1 / n, n), rep(1 / m, m)), rows = n,
    columns = m, rarest = rarest, kind = "disjunctive"
  )
}

#' Fit a self-organising map to a disjunctive table
#'
#' The method of the internal generic `fit_som()` for disjunctive tables
#' (KDISJ, see `fit.som_model()`).
#'
#' @inheritParams fit_som
#' @returns A fitted map of class `"som_kdisj"`, `"som_korresp"`,
#'   `"som_numeric"` and `"som_fit"`.
#' @noRd
#' @export
fit_som.disjunctive_table <- function(data, model, weights, keep_data,
                                      keep_history, verbose, call) {
  if (!is.null(weights)) {
    cli::cli_abort(
      c("The individuals and the levels of a disjunctive table have equal
         weights",
        "i" = "Give no {.arg weights}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  check_korresp_model(model, data, "disjunctive tables", call)
  map <- korresp_fit(kdisj_data(data), model, keep_history, verbose,
    type = "disjunctive", class = "som_kdisj", call = call
  )
  map$kdisj <- list(variable = data$variable, level = data$level)
  map
}

#' Update the prototypes of a batch KDISJ
#'
#' The first part of the prototypes, in the space of the individuals, is
#' the mean of the vectors of the individuals weighted by the
#' neighbourhood; the second part, in the space of the levels, the mean of
#' the extensions of the individuals and of the vectors of the levels. A
#' part of a prototype whose total influence does not exceed `cut` keeps
#' its value.
#'
#' @param prototypes the prototypes.
#' @param unit the unit of each individual, then of each level.
#' @param nv the matrix of the influences between the units.
#' @param prepared the list given by `kdisj_data()`.
#' @param cut the smallest total influence that updates a prototype.
#' @returns The updated prototypes.
#' @noRd
kdisj_update <- function(prototypes, unit, nv, prepared, cut) {
  parts <- korresp_parts(prepared$rows, prepared$columns)
  units <- nrow(prototypes)
  sums <- function(obs, part) {
    nv %*% weighted_unit_sums(
      prepared$data[obs, part, drop = FALSE], unit[obs],
      prepared$weights[obs], units
    )
  }
  norms <- function(obs) {
    drop(nv %*% weighted_counts(unit[obs], prepared$weights[obs], units))
  }
  all <- seq_len(ncol(prototypes))
  individuals <- sums(parts$row_obs, all)
  levels <- sums(parts$column_obs, parts$column_part)
  individual_norms <- norms(parts$row_obs)
  level_norms <- norms(parts$column_obs) + individual_norms
  first <- individual_norms > cut
  prototypes[first, parts$row_part] <- (
    individuals[, parts$row_part, drop = FALSE] / individual_norms
  )[first, , drop = FALSE]
  second <- level_norms > cut
  prototypes[second, parts$column_part] <- (
    (individuals[, parts$column_part, drop = FALSE] + levels) / level_norms
  )[second, , drop = FALSE]
  prototypes
}

#' Deviations of the levels of a survey on its map
#'
#' `level_deviations()` checks the positions of the levels of a map of a
#' disjunctive table (KDISJ, see the section "Disjunctive tables" of
#' [fit()][fit.som_model()]): it compares the number of individuals of the
#' unit (or the super-cluster) of each level that have this level with the
#' number expected if the level were distributed among the units as among
#' all the individuals (Cottrell, Ibbou and Letrémy, 2004). A positive
#' deviation shows an attraction between the level and the individuals of
#' its unit: the deviations of a well organised map are all positive.
#'
#' @param object a map fitted to a disjunctive table (see
#'   [disjunctive_table()]).
#' @param clusters `NULL` (default) to compare the levels with the
#'   individuals of their units, or the super-clusters: a
#'   `"som_super_cluster"` object (see [super_cluster()]), or a vector with
#'   the cluster of each unit.
#' @returns A data frame with one row per level and columns `variable`,
#'   `level`, `group` (the unit or the super-cluster of the level), `size`
#'   (its number of individuals), `observed` (the number of these
#'   individuals that have the level), `expected` (the number expected, the
#'   size of the group times the proportion of the level among all the
#'   individuals) and `deviation` (`observed - expected`).
#' @references Cottrell, M., Ibbou, S. and Letrémy, P. (2004) SOM-based
#'   algorithms for qualitative variables, *Neural Networks*, 17(8--9),
#'   1149--1167.
#' @family fitted map tools
#' @examples
#' cars <- data.frame(
#'   cylinders = factor(mtcars$cyl),
#'   gears = factor(mtcars$gear),
#'   transmission = factor(mtcars$am, labels = c("automatic", "manual")),
#'   engine = factor(mtcars$vs, labels = c("V-shaped", "straight")),
#'   row.names = rownames(mtcars)
#' )
#' map <- fit(som_model(som_grid(4, 3)), disjunctive_table(cars))
#' level_deviations(map)
#' level_deviations(map, super_cluster(map, k = 3))
#' @export
level_deviations <- function(object, clusters = NULL) {
  call <- rlang::current_env()
  if (!inherits(object, "som_kdisj")) {
    cli::cli_abort(
      c("{.arg object} must be a map of a disjunctive table",
        "x" = "{.arg object} is {.obj_type_friendly {object}}.",
        "i" = "Fit the map to a {.fn disjunctive_table}."
      ),
      class = "yasomi_error_unsupported",
      call = call
    )
  }
  groups <- observation_groups(object, clusters, call)
  n <- object$korresp$rows
  m <- object$korresp$columns
  individuals <- groups$group[seq_len(n)]
  level_groups <- groups$group[n + seq_len(m)]
  indicators <- object$data[seq_len(n), seq_len(m), drop = FALSE] > 0
  size <- vapply(level_groups, function(g) sum(individuals == g), double(1))
  observed <- vapply(seq_len(m), function(j) {
    sum(indicators[individuals == level_groups[j], j])
  }, double(1))
  expected <- size * colSums(indicators) / n
  data.frame(
    variable = object$kdisj$variable, level = object$kdisj$level,
    group = unname(level_groups), size = unname(size), observed = observed,
    expected = unname(expected), deviation = unname(observed - expected)
  )
}
