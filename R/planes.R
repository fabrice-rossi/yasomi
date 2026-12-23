## Component planes chosen by a formula (#153): `planes = ~ ...` of the
## "components" display of autoplot(), each term a plane of the
## prototypes (a training variable) or a summary per unit of the
## observations (`data`, by default the training data). Also the default
## component planes of a map fitted with factors, one per variable.

#' Component planes of terms
#'
#' @param object a fitted map.
#' @param terms the terms of the planes (see `plane_terms()`), or the
#'   names of training variables as symbols.
#' @param env the environment in which the terms are evaluated (that of
#'   the formula).
#' @param data `NULL` or a data frame with one row per training
#'   observation.
#' @param common_scale whether the numerical planes share their scale.
#' @param order the order of the numerical planes, `"data"` or
#'   `"correlation"`.
#' @param call the environment of the call, for the error messages.
#' @param grey whether the cells of the numerical planes are in shades of
#'   grey, under the observations (see `with_observations()`).
#' @param forms the forms of the planes (see `plane_forms()`): whether the
#'   numerical planes are smooth, and the planes of a factor that is not
#'   summarised by a function (see `factor_form()`).
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`),
#'   `planes`, `smooth` and `outline`. `data` holds the polygons of every
#'   plane, with columns `x`, `y`, `group`, `unit`, `variable` (the plane),
#'   `kind` (`"value"`, `"main"` or `"bars"`), `value`, `relative` and
#'   `level`; the smooth numerical planes hold the nodes of their surfaces
#'   instead (see `smooth_nodes()`), and `smooth` is then `TRUE`. The
#'   borders are clipped to the `outline` of the smooth planes when they
#'   are all numerical, or on a sphere (see `smooth_unit_planes()`). `draw()`
#'   returns one ggplot, a facet per plane, when the planes are all
#'   numerical or when there is only one; otherwise one ggplot per plane,
#'   in the order of the formula, combined by patchwork, the numerical ones
#'   sharing their scale (see `share_scales()`). `planes` describes each
#'   plane for the interactive displays, named by its label: its `kind`,
#'   the title of the `legend` and the `levels` of a factor (`NULL` for a
#'   numerical plane), whether its bars are `proportions` (those of the
#'   prototypes) rather than counts, and the `values` of the units of a
#'   numerical plane.
#' @noRd
planes_display <- function(object, terms, env, data, common_scale, order,
                           call, grey = FALSE,
                           forms = list(smooth = FALSE, factor = NULL)) {
  check_flag(common_scale, call = call)
  order <- rlang::arg_match(order, c("data", "correlation"),
    error_call = call
  )
  grid <- object$model$grid
  context <- plane_context(object, terms, data, env, call)
  context$form <- forms$factor
  specs <- unlist(lapply(terms, function(term) {
    plane_spec(term, context, call)
  }), recursive = FALSE)
  numerical <- vapply(specs, function(spec) spec$kind == "value", logical(1))
  if (order == "correlation" && sum(numerical) > 1L) {
    ## the numerical planes reordered in their places
    values <- vapply(specs[numerical], `[[`, numeric(grid$size), "value")
    specs[numerical] <- specs[numerical][correlation_order(values)]
  }
  smooth <- forms$smooth && any(numerical)
  if (smooth) {
    surfaces <- smooth_unit_planes(
      grid,
      lapply(specs[numerical], `[[`, "value"),
      vapply(specs[numerical], `[[`, "", "label"), common_scale, grey, call
    )
  }
  data <- do.call(rbind, lapply(specs, function(spec) {
    switch(spec$kind,
      value = if (smooth) {
        smooth_nodes(surfaces, spec$label)
      } else {
        value_planes(list(spec), grid)
      },
      main = main_plane(spec, grid),
      bars = bars_plane(spec, grid)
    )
  }))
  labels <- unique(vapply(specs, `[[`, "", "label"))
  data$variable <- factor(data$variable, levels = labels)
  rownames(data) <- NULL
  draw <- function() {
    if (all(numerical)) {
      if (smooth) {
        return(surfaces$draw())
      }
      return(value_plot(data, common_scale, grey))
    }
    plots <- lapply(specs, function(spec) {
      piece <- data[data$variable == spec$label, ]
      if (spec$kind == "value" && smooth) {
        full <- surfaces$full
        return(smooth_planes_plot(
          full[full$variable == spec$label, ], grid, common_scale, grey
        ))
      }
      if (spec$kind == "value") {
        return(value_plot(piece, common_scale, grey))
      }
      piece$level <- factor(piece$level, levels = spec$levels)
      if (spec$kind == "main") {
        main_plot(piece, grid, spec$legend)
      } else {
        bars_plot(piece, grid, spec$legend)
      }
    })
    if (length(plots) == 1L) {
      ## not a patchwork of one plot, whose legend a figure would not
      ## collect
      return(plots[[1L]])
    }
    if (common_scale && sum(numerical) > 1L) {
      plots[numerical] <- share_scales(plots[numerical], "fill")
    }
    rlang::check_installed("patchwork",
      reason = "to draw planes of several kinds."
    )
    patchwork::wrap_plots(plots, guides = "collect")
  }
  planes <- lapply(specs, function(spec) {
    list(
      kind = spec$kind, legend = spec$legend, levels = spec$levels,
      proportions = isTRUE(spec$proportions),
      values = if (spec$kind == "value") spec$value
    )
  })
  names(planes) <- vapply(specs, `[[`, "", "label")
  list(
    data = data, draw = draw, planes = planes, smooth = smooth,
    outline = if (smooth && (all(numerical) || is_sphere(grid))) {
      surfaces$outline
    }
  )
}

#' Nodes of a smooth numerical plane among planes of several kinds
#'
#' @param surfaces the smooth planes (see `smooth_unit_planes()`).
#' @param label the label of the plane.
#' @returns The nodes of the plane (see `smooth_planes_data()`), with the
#'   columns of the polygons of the other planes (see `value_planes()`):
#'   `unit`, `group` and `level` missing, `kind` `"value"`.
#' @noRd
smooth_nodes <- function(surfaces, label) {
  nodes <- surfaces$data[surfaces$data$variable == label, ]
  nodes$variable <- as.character(nodes$variable)
  data.frame(
    unit = NA_integer_, x = nodes$x, y = nodes$y, group = NA_integer_,
    variable = nodes$variable, kind = "value", value = nodes$value,
    relative = nodes$relative, level = NA_character_
  )
}

#' Terms of the formula of the planes
#'
#' @param planes the argument `planes` of `autoplot.som_fit()`.
#' @param call the environment of the call, for the error messages.
#' @returns The terms of the right-hand side, separated by `+`, in order.
#' @noRd
plane_terms <- function(planes, call) {
  one_sided <- rlang::is_formula(planes) && length(planes) == 2L
  if (!one_sided) {
    cli::cli_abort(
      c("{.arg planes} must be a one-sided formula",
        "x" = "{.arg planes} is {.obj_type_friendly {planes}}.",
        "i" = "Give the planes as {.code ~ gdp + mean(log(population))}."
      ),
      call = call
    )
  }
  split_sum <- function(expr) {
    if (rlang::is_call(expr, "+", n = 2L)) {
      c(split_sum(expr[[2L]]), split_sum(expr[[3L]]))
    } else if (rlang::is_call(expr, "(", n = 1L)) {
      split_sum(expr[[2L]])
    } else {
      list(expr)
    }
  }
  split_sum(rlang::f_rhs(planes))
}

#' What the terms of the planes are evaluated with
#'
#' @param object a fitted map.
#' @param terms the terms of the formula (see `plane_terms()`).
#' @param data the argument `data` of `autoplot.som_fit()`.
#' @param env the environment of the formula.
#' @param call the environment of the call, for the error messages.
#' @returns A list with the map (`object`), its `prototypes` and the
#'   columns of its variables (`columns`, see `variable_columns()`) for a
#'   map of vector data, the factors of its coding (`factors`, the
#'   variables of the coding by name), the `data` (a data frame, or `NULL`
#'   when every term is a training variable), the `weights` of the
#'   observations, the observations of each unit (`members`, a list over
#'   the units) and `env`.
#' @noRd
plane_context <- function(object, terms, data, env, call) {
  numeric <- inherits(object, "som_numeric")
  names <- if (numeric) original_variable_names(object)
  columns <- if (numeric) variable_columns(object)
  factors <- Filter(
    function(variable) variable$kind == "factor",
    object$coding$variables %||% list()
  )
  factors <- stats::setNames(factors, vapply(factors, `[[`, "", "name"))
  training <- vapply(terms, function(term) {
    rlang::is_symbol(term) &&
      rlang::as_string(term) %in% c(names, names(columns))
  }, logical(1))
  n <- length(object$unit)
  if (!all(training)) {
    data <- description_data(object, data, call)
  }
  size <- object$model$grid$size
  list(
    object = object, prototypes = object$prototypes, names = names,
    columns = columns, factors = factors, data = data,
    weights = object$weights %||% rep(1, n),
    members = split(seq_len(n), factor(object$unit, levels = seq_len(size))),
    env = env
  )
}

#' The planes of a term of the formula
#'
#' @param term a term of the formula.
#' @param context its context (see `plane_context()`).
#' @param call the environment of the call, for the error messages.
#' @returns A list of planes, each a list with `kind` (`"value"`, `"main"`
#'   or `"bars"`), `label` (the title of its facet) and, for a numerical
#'   plane, `value` (one per unit, `NA` for an empty unit); for the main
#'   level, `level` and `proportion` (one per unit); for bars, `counts` (a
#'   matrix of the units by the levels), `limits` (the values of the
#'   bottom and of the top of the bars) and `proportions` (`TRUE` for the
#'   proportions of the levels in the prototypes, absent for counts); for
#'   both, `legend` and `levels`.
#' @noRd
plane_spec <- function(term, context, call) {
  label <- if (rlang::is_symbol(term)) {
    rlang::as_string(term)
  } else {
    paste(rlang::expr_deparse(term, width = Inf), collapse = " ")
  }
  if (rlang::is_symbol(term)) {
    name <- label
    if (name %in% context$names) {
      return(list(prototype_plane(match(name, context$names), context)))
    }
    if (name %in% names(context$factors)) {
      return(prototype_level_planes(
        context$factors[[name]], context$columns[[name]], context
      ))
    }
    if (name %in% names(context$columns)) {
      return(lapply(context$columns[[name]], prototype_plane,
        context = context
      ))
    }
  }
  summary <- level_summary(term, label, context$env, call)
  if (!is.null(summary)) {
    values <- plane_levels(
      evaluate_plane(summary$x, seq_along(context$weights), context, call),
      label, context, call
    )
    return(level_planes(
      summary$fun, values, label, summary$legend, context, summary$balanced
    ))
  }
  values <- evaluate_plane(term, seq_along(context$weights), context, call)
  n <- length(context$weights)
  if (length(values) == n && n > 1L) {
    if (is.numeric(values)) {
      return(list(list(
        kind = "value", label = label,
        value = unit_means(values, context)
      )))
    }
    values <- plane_levels(values, label, context, call)
    form <- factor_form(context$form, nlevels(values))
    return(level_planes(form, values, label, label, context))
  }
  if (length(values) != 1L) {
    cli::cli_abort(
      c("The term {.code {label}} of {.arg planes} must give one value per
         observation or a summary",
        "x" = "It gives {length(values)} value{?s} for the {n} training
               observation{?s}."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  list(list(
    kind = "value", label = label,
    value = unit_summaries(term, label, context, call)
  ))
}

#' The plane of a column of the prototypes
#'
#' @param context the context of the terms (see `plane_context()`).
#' @param column the index of the column.
#' @returns A numerical plane (see `plane_spec()`).
#' @noRd
prototype_plane <- function(column, context) {
  list(
    kind = "value", label = context$names[column],
    value = unname(original_prototypes(context$object, column)[, 1])
  )
}

#' The form of the planes of a factor
#'
#' @param form `NULL`, or the form chosen: `"bars"`, `"main"` or
#'   `"props"`.
#' @param n_levels the number of levels of the factor.
#' @returns `form`, or by default `"bars"` up to six levels and `"main"`
#'   beyond: the bars of seven levels, a tenth of the width of a cell each,
#'   are hard to read on a figure of several planes.
#' @noRd
factor_form <- function(form, n_levels) {
  form %||% if (n_levels <= 6L) "bars" else "main"
}

#' The planes of a factor of the training data
#'
#' The prototype of a factor, its scaling undone, gives the proportions of
#' its levels around the unit (the indicators averaged over the
#' neighbourhood): they are drawn as bars on a common scale from 0 to 1,
#' as the main level, its cell sized by its proportion, or as one plane per
#' level. Prototypes that left the simplex (an initialisation that the
#' training did not erase) are clipped to \[0, 1\] in the bars and the
#' main level.
#'
#' @param variable the variable of the coding (see `new_coding()`).
#' @param columns the indices of its columns in the prototypes.
#' @param context the context of the terms (see `plane_context()`), with
#'   its `form` (see `factor_form()`).
#' @returns A list of planes (see `plane_spec()`).
#' @noRd
prototype_level_planes <- function(variable, columns, context) {
  object <- context$object
  name <- variable$name
  levels <- variable$levels
  proportions <- undo_scaling(object$prototypes, object$scaling)[,
    columns,
    drop = FALSE
  ]
  proportions <- unname(proportions)
  colnames(proportions) <- levels
  clipped <- pmin(pmax(proportions, 0), 1)
  form <- factor_form(context$form, length(levels))
  if (form == "bars") {
    return(list(list(
      kind = "bars", label = name, legend = name, counts = clipped,
      limits = c(0, 1), levels = levels, proportions = TRUE
    )))
  }
  if (form == "main") {
    main <- max.col(proportions, ties.method = "first")
    return(list(list(
      kind = "main", label = name, legend = name,
      level = factor(levels[main], levels = levels),
      proportion = clipped[cbind(seq_along(main), main)], levels = levels
    )))
  }
  lapply(seq_along(levels), function(k) {
    list(
      kind = "value", label = paste0(name, ": ", levels[k]),
      value = proportions[, k]
    )
  })
}

#' Evaluate a term of the planes on observations
#'
#' The columns of the data and the weights of the observations
#' (`.weights`) mask the environment of the formula, in which `n()` gives
#' the sum of the weights; `main()`, `props()`, `counts()` and `bars()`
#' are terms on their own, an error elsewhere. The other errors are those
#' of the term, wrapped.
#'
#' @param expr the expression.
#' @param rows the indices of the observations.
#' @param context the context of the terms (see `plane_context()`).
#' @param call the environment of the call, for the error messages.
#' @returns The value of `expr`.
#' @noRd
evaluate_plane <- function(expr, rows, context, call) {
  weights <- context$weights[rows]
  env <- new.env(parent = context$env)
  env$n <- function() sum(weights)
  misplaced <- function(...) {
    cli::cli_abort(
      c("{.fn main}, {.fn props}, {.fn counts} and {.fn bars} must be terms
         of {.arg planes} on their own",
        "i" = "Write e.g. {.code ~ main(region) + gdp}."
      ),
      class = "yasomi_error_planes", call = call
    )
  }
  for (name in c("main", "props", "counts", "bars")) {
    assign(name, misplaced, envir = env)
  }
  mask <- c(
    as.list(context$data[rows, , drop = FALSE]),
    list(.weights = weights)
  )
  rlang::try_fetch(
    rlang::eval_tidy(expr, data = mask, env = env),
    error = function(error) {
      if (inherits(error, "yasomi_error_planes")) {
        rlang::cnd_signal(error)
      }
      # nolint next: object_usage_linter. Used in a cli message.
      term <- rlang::expr_deparse(expr, width = Inf)
      cli::cli_abort(
        "The term {.code {term}} of {.arg planes} cannot be evaluated",
        parent = error, call = call
      )
    }
  )
}

#' Values of a term as a factor
#'
#' @param values the values of the observations.
#' @param label the term, for the error message.
#' @param context the context of the terms (see `plane_context()`).
#' @param call the environment of the call, for the error messages.
#' @returns `values` as a factor (characters, logicals and numbers turned
#'   into factors), one per training observation.
#' @noRd
plane_levels <- function(values, label, context, call) {
  n <- length(context$weights)
  if (!is.atomic(values) || length(values) != n) {
    cli::cli_abort(
      c("The term {.code {label}} of {.arg planes} must give one value per
         training observation",
        "x" = "It gives {length(values)} value{?s}, expected {n}."
      ),
      class = "yasomi_error_dimension",
      call = call
    )
  }
  if (is.factor(values)) values else factor(values)
}

#' A summary of the levels of a factor in the formula of the planes
#'
#' @param term a term of the formula.
#' @param label the term deparsed, for the error messages.
#' @param env the environment of the formula, in which `balanced` is
#'   evaluated.
#' @param call the environment of the call, for the error messages.
#' @returns `NULL` when `term` is not a call to `main()`, `props()`,
#'   `counts()` or `bars()`; otherwise a list with `fun`, the name of the
#'   function, `x`, the expression of the factor, `legend`, this expression
#'   deparsed, and `balanced`, a flag.
#' @noRd
level_summary <- function(term, label, env, call) {
  if (!rlang::is_call(term, c("main", "props", "counts", "bars"))) {
    return(NULL)
  }
  fun <- rlang::call_name(term)
  signature <- function(x, balanced = FALSE) NULL
  matched <- rlang::try_fetch(
    rlang::call_args(rlang::call_match(term, signature)),
    error = function(error) list(error = TRUE)
  )
  if (!identical(sort(setdiff(names(matched), "balanced")), "x")) {
    cli::cli_abort(
      c("The term {.code {label}} of {.arg planes} has wrong arguments",
        "i" = "{.fn {fun}} takes a factor and {.arg balanced}, e.g.
               {.code {fun}(region, balanced = TRUE)}."
      ),
      class = "yasomi_error_planes", call = call
    )
  }
  balanced <- if (is.null(matched$balanced)) {
    FALSE
  } else {
    rlang::eval_tidy(matched$balanced, env = env)
  }
  check_flag(balanced, arg = "balanced", call = call)
  list(
    fun = fun, x = matched$x,
    legend = paste(rlang::expr_deparse(matched$x, width = Inf), collapse = " "),
    balanced = balanced
  )
}

#' Counts of the levels rebalanced to equal totals
#'
#' The counts of each level are divided by its total over the units, then
#' multiplied by the mean total of the levels observed: the counts that
#' the levels would have if they weighed the same, the total weight being
#' kept. Lin et al. (2018) scale the responsibilities of the minority
#' class of two by the ratio of the sizes of the classes, which gives the
#' same proportions.
#'
#' @param counts the counts of the levels, one row per unit and one
#'   column per level.
#' @returns `counts` rebalanced; a level without observations keeps its
#'   zero counts.
#' @noRd
balance_counts <- function(counts) {
  totals <- colSums(counts)
  present <- totals > 0
  scale <- double(length(totals))
  scale[present] <- mean(totals[present]) / totals[present]
  sweep(counts, 2L, scale, "*")
}

#' Planes of the levels of a factor
#'
#' @param fun `"main"`, `"props"`, `"counts"` or `"bars"`.
#' @param values a factor, one value per training observation.
#' @param label the term.
#' @param legend the title of the legend of the levels.
#' @param context the context of the terms (see `plane_context()`).
#' @param balanced whether to rebalance the counts of the levels (see
#'   `balance_counts()`).
#' @returns A list of planes (see `plane_spec()`): one plane of the main
#'   level of each unit (`"main"`) or of bars (`"bars"`), or one numerical
#'   plane per level, its proportion in each unit (`"props"`) or its
#'   weighted count (`"counts"`).
#' @noRd
level_planes <- function(fun, values, label, legend, context,
                         balanced = FALSE) {
  counts <- unit_counts(values, context)
  if (balanced) {
    counts <- balance_counts(counts)
  }
  totals <- rowSums(counts)
  empty <- totals == 0
  if (fun == "main") {
    main <- max.col(counts, ties.method = "first")
    level <- factor(levels(values)[main], levels = levels(values))
    level[empty] <- NA
    proportion <- counts[cbind(seq_along(main), main)] / totals
    proportion[empty] <- NA
    return(list(list(
      kind = "main", label = label, legend = legend, level = level,
      proportion = proportion, levels = levels(values)
    )))
  }
  if (fun == "bars") {
    return(list(list(
      kind = "bars", label = label, legend = legend, counts = counts,
      limits = c(0, max(counts)), levels = levels(values)
    )))
  }
  if (fun == "props") {
    counts <- counts / totals
  }
  counts[empty, ] <- NA
  lapply(seq_len(ncol(counts)), function(k) {
    list(
      kind = "value",
      label = level_label(legend, colnames(counts)[k], balanced),
      value = unname(counts[, k])
    )
  })
}

#' The label of the plane of a level
#'
#' @param legend the factor, deparsed.
#' @param level the level.
#' @param balanced whether the counts of the levels are rebalanced.
#' @returns `"<legend>: <level>"`, followed by `" (balanced)"`.
#' @noRd
level_label <- function(legend, level, balanced) {
  paste0(legend, ": ", level, if (balanced) " (balanced)")
}

#' Weighted counts of the levels in each unit
#'
#' @param values a factor, one value per training observation; missing
#'   values are not counted.
#' @param context the context of the terms (see `plane_context()`).
#' @returns A matrix with one row per unit and one column per level.
#' @noRd
unit_counts <- function(values, context) {
  counts <- vapply(context$members, function(rows) {
    present <- rows[!is.na(values[rows])]
    vapply(split(context$weights[present], values[present]), sum, numeric(1),
      USE.NAMES = FALSE
    )
  }, numeric(nlevels(values)), USE.NAMES = FALSE)
  ## a single level gives a vector
  counts <- t(matrix(counts, nrow = nlevels(values)))
  colnames(counts) <- levels(values)
  counts
}

#' Weighted means of a variable in each unit
#'
#' @param values the values of the training observations; missing values
#'   are left out.
#' @param context the context of the terms (see `plane_context()`).
#' @returns The mean of each unit, `NA` for a unit without values.
#' @noRd
unit_means <- function(values, context) {
  vapply(context$members, function(rows) {
    rows <- rows[!is.na(values[rows])]
    if (length(rows) == 0L) {
      return(NA_real_)
    }
    weights <- context$weights[rows]
    sum(weights * values[rows]) / sum(weights)
  }, numeric(1), USE.NAMES = FALSE)
}

#' A summary evaluated in each unit
#'
#' @param term the term, a call that gives a single value.
#' @param label the term, for the error message.
#' @param context the context of the terms (see `plane_context()`).
#' @param call the environment of the call, for the error messages.
#' @returns The value of `term` on the observations of each unit, `NA` for
#'   an empty unit.
#' @noRd
unit_summaries <- function(term, label, context, call) {
  vapply(context$members, function(rows) {
    if (length(rows) == 0L) {
      return(NA_real_)
    }
    value <- evaluate_plane(term, rows, context, call)
    if (!is.numeric(value) || length(value) != 1L) {
      cli::cli_abort(
        c("The term {.code {label}} of {.arg planes} must give a number in
           each unit",
          "x" = "It gives {.obj_type_friendly {value}}.",
          "i" = "Summarise a factor with {.fn main}, {.fn props},
                 {.fn counts} or {.fn bars}."
        ),
        class = "yasomi_error_dimension",
        call = call
      )
    }
    unname(as.numeric(value))
  }, numeric(1), USE.NAMES = FALSE)
}

#' Polygons of the numerical planes
#'
#' @param specs the numerical planes (see `plane_spec()`).
#' @param grid the prior structure of the map.
#' @returns The cells of [grid_cells()] for each plane, with columns
#'   `group`, `variable`, `kind`, `value`, `relative` and `level`.
#' @noRd
value_planes <- function(specs, grid) {
  cells <- grid_cells(grid)
  do.call(rbind, lapply(specs, function(spec) {
    data.frame(cells,
      group = cells$unit, variable = spec$label, kind = "value",
      value = spec$value[cells$unit],
      relative = rescale_unit(spec$value)[cells$unit], level = NA_character_
    )
  }))
}

#' Polygons of a plane of the main levels
#'
#' @param spec the plane (see `plane_spec()`).
#' @param grid the prior structure of the map.
#' @returns The cells of the units that hold observations, shrunk so that
#'   their areas are proportional to the proportion of the main level, as
#'   the hit map does with the numbers of observations.
#' @noRd
main_plane <- function(spec, grid) {
  cells <- grid_cells(grid, scale = sqrt(spec$proportion))
  data.frame(cells,
    group = cells$unit, variable = spec$label, kind = "main",
    value = spec$proportion[cells$unit], relative = NA_real_,
    level = as.character(spec$level[cells$unit])
  )
}

#' Polygons of a plane of bars
#'
#' @param spec the plane (see `plane_spec()`).
#' @param grid the prior structure of the map.
#' @returns The bars of the levels in the units that hold observations (or
#'   whose prototype has a level), on a scale common to all the units, from
#'   `spec$limits[1]` to `spec$limits[2]`, four corners per bar.
#' @noRd
bars_plane <- function(spec, grid) {
  units <- which(rowSums(spec$counts, na.rm = TRUE) > 0)
  bars <- glyph_data(
    spec$counts[units, , drop = FALSE], grid$pts[units, , drop = FALSE],
    units, grid$topology, "bars", TRUE, FALSE,
    limits = spec$limits
  )
  bars <- bars[which(bars$ymax > bars$ymin), , drop = FALSE]
  k <- seq_len(nrow(bars))
  data.frame(
    x = c(rbind(bars$xmin, bars$xmax, bars$xmax, bars$xmin)),
    y = c(rbind(bars$ymin, bars$ymin, bars$ymax, bars$ymax)),
    unit = rep(bars$unit, each = 4L),
    group = rep(k, each = 4L), variable = spec$label, kind = "bars",
    value = rep(spec$counts[cbind(bars$unit, match(
      bars$variable, colnames(spec$counts)
    ))], each = 4L),
    relative = NA_real_, level = rep(as.character(bars$variable), each = 4L)
  )
}

#' Plot of the numerical planes
#'
#' @param data their polygons (see `value_planes()`).
#' @param common_scale whether the planes share their scale.
#' @param grey whether the cells are in shades of grey.
#' @returns A ggplot, one facet per plane.
#' @noRd
value_plot <- function(data, common_scale, grey) {
  if (common_scale) {
    aesthetic <- ggplot2::aes(fill = .data$value)
    scale <- continuous_fill(grey)
  } else {
    aesthetic <- ggplot2::aes(fill = .data$relative)
    scale <- continuous_fill(grey,
      limits = c(0, 1), breaks = c(0, 1), labels = c("min", "max")
    )
  }
  ggplot2::ggplot(data, ggplot2::aes(.data$x, .data$y, group = .data$group)) +
    ggplot2::geom_polygon(aesthetic) +
    ggplot2::facet_wrap(ggplot2::vars(.data$variable)) +
    scale +
    ggplot2::labs(fill = "value") +
    map_layers()
}

#' Plot of a plane of the main levels
#'
#' @param data its polygons (see `main_plane()`), `level` a factor.
#' @param grid the prior structure of the map.
#' @param legend the title of the legend.
#' @returns A ggplot, the outlines of all the cells under those of the
#'   units, filled by their main level. Every level of the factor keeps its
#'   colour and its key, so that the planes of a factor on several maps
#'   match (ggplot2 >= 3.5 leaves empty the keys of the levels a layer
#'   lacks unless `show.legend = TRUE`).
#' @noRd
main_plot <- function(data, grid, legend) {
  ggplot2::ggplot(data, ggplot2::aes(.data$x, .data$y, group = .data$group)) +
    ggplot2::geom_polygon(
      ggplot2::aes(group = .data$unit),
      data = grid_cells(grid), fill = NA, colour = "grey70"
    ) +
    ggplot2::geom_polygon(ggplot2::aes(fill = .data$level),
      show.legend = TRUE
    ) +
    ggplot2::scale_fill_discrete(drop = FALSE) +
    ggplot2::facet_wrap(ggplot2::vars(.data$variable)) +
    ggplot2::labs(fill = legend) +
    map_layers()
}

#' Plot of a plane of bars
#'
#' @param data its polygons (see `bars_plane()`), `level` a factor.
#' @param grid the prior structure of the map.
#' @param legend the title of the legend.
#' @returns A ggplot, the bars over the outlines of the cells, every level
#'   keeping its colour (see `main_plot()`).
#' @noRd
bars_plot <- function(data, grid, legend) {
  ggplot2::ggplot(data, ggplot2::aes(.data$x, .data$y, group = .data$group)) +
    ggplot2::geom_polygon(
      ggplot2::aes(group = .data$unit),
      data = grid_cells(grid), fill = NA, colour = "grey85"
    ) +
    ggplot2::geom_polygon(ggplot2::aes(fill = .data$level),
      show.legend = TRUE
    ) +
    ggplot2::scale_fill_discrete(drop = FALSE) +
    ggplot2::facet_wrap(ggplot2::vars(.data$variable)) +
    ggplot2::labs(fill = legend) +
    map_layers()
}
