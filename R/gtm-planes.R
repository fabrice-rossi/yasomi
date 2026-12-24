## Component planes of a GTM chosen by a formula (#157): `planes = ~ ...`
## of the "components" display of autoplot.gtm_fit(). A training variable
## shows the mapping, as the component planes, a factor through the
## proportions of its levels (#226); any other term is evaluated
## on the training observations and drawn as a property landscape (Gaspar
## et al. 2013, Lin et al. 2018): the means of the observations weighted by
## the responsibilities of the units, or the proportions of the levels of a
## factor (a class landscape). The units of a GTM have no observations of
## their own, so that the summaries per unit of the self-organising maps
## (`n()`, `median(x)`) are refused.

#' Component planes of a GTM chosen by a formula
#'
#' @param object a fitted GTM.
#' @param options the options of the display (`planes`, `data`,
#'   `new_data`, `form`, `common_scale`, `order` and `fade`).
#' @param call the environment of the call, for the error messages.
#' @param terms `NULL` for the terms of `options$planes`, or the terms
#'   themselves: the variables of a map fitted with factors, whose planes
#'   are drawn without a formula.
#' @returns A list with `data` and `draw` (see the top of `R/autoplot.R`),
#'   `planes`, the description of each plane named by its label, as
#'   `planes_display()`, `specs`, the planes (see `gtm_plane_spec()`),
#'   `smooth`, whether the planes are smooth, and `outline` (see
#'   `latent_outline()`) for the smooth planes. `data` holds the nodes of
#'   the smooth planes (columns `x`, `y`, `variable`, `kind`, `value`,
#'   `relative` and `level`, `unit` and `group` missing) or the polygons of
#'   the cells and of the bars (see `planes_display()`), with a column
#'   `r_squared` (missing for the planes of the levels of a factor that is
#'   not a training variable) and, with `fade = TRUE`, a column `density`
#'   (see `mass_density()`).
#' @noRd
gtm_planes_display <- function(object, options, call, terms = NULL) {
  forms <- gtm_plane_forms(options$form, call)
  common_scale <- options$common_scale
  check_flag(common_scale, arg = "common_scale", call = call)
  order <- options$order
  order <- rlang::arg_match(order, c("data", "correlation"),
    error_call = call
  )
  fade <- options$fade
  check_flag(fade, arg = "fade", call = call)
  grid <- object$model$grid
  env <- rlang::empty_env()
  if (is.null(terms)) {
    terms <- plane_terms(options$planes, call)
    env <- rlang::f_env(options$planes)
  }
  context <- gtm_plane_context(
    object, terms, options$data, env, call,
    new_data = options$new_data
  )
  context$form <- forms$factor %||% "main"
  specs <- unlist(lapply(terms, function(term) {
    gtm_plane_spec(term, context, call)
  }), recursive = FALSE)
  numerical <- vapply(specs, function(spec) spec$kind == "value", logical(1))
  if (order == "correlation" && sum(numerical) > 1L) {
    values <- vapply(specs[numerical], `[[`, numeric(grid$size), "value")
    specs[numerical] <- specs[numerical][correlation_order(values)]
  }
  labels <- vapply(specs, `[[`, "", "label")
  names(specs) <- labels
  mass <- context$mass
  fade <- fade && !is.null(mass %||% object$data)
  if (forms$smooth) {
    surface <- gtm_plane_surface(object, specs, fade, mass)
    data <- gtm_smooth_plane_data(surface, specs, grid)
  } else {
    data <- do.call(rbind, lapply(specs, function(spec) {
      switch(spec$kind,
        value = value_planes(list(spec), grid),
        main = main_plane(spec, grid),
        bars = bars_plane(spec, grid)
      )
    }))
    surface <- NULL
  }
  data$variable <- factor(data$variable, levels = labels)
  r_squared <- vapply(specs, function(spec) {
    spec$r_squared %||% NA_real_
  }, numeric(1))
  data$r_squared <- unname(r_squared[as.integer(data$variable)])
  if (fade) {
    data$density <- gtm_plane_density(object, data, surface, mass)
  }
  rownames(data) <- NULL
  titles <- ifelse(is.na(r_squared), labels,
    sprintf("%s (R\u00b2 %.2f)", labels, r_squared)
  )
  draw <- function() {
    plot <- gtm_planes_plot(data, specs, surface, grid, common_scale)
    if (fade) {
      plot <- add_layers(
        plot, gtm_fade_layer(object, surface, forms$smooth, mass)
      )
    }
    add_layers(plot, list(
      ggplot2::facet_wrap(ggplot2::vars(.data$variable),
        labeller = ggplot2::as_labeller(stats::setNames(titles, labels))
      ),
      ggplot2::scale_alpha_identity()
    ))
  }
  planes <- lapply(specs, function(spec) {
    list(
      kind = spec$kind, legend = spec$legend, levels = spec$levels,
      proportions = isTRUE(spec$proportions),
      values = if (spec$kind == "value") spec$value
    )
  })
  list(
    data = data, draw = draw, planes = planes, specs = specs,
    smooth = forms$smooth, outline = if (forms$smooth) latent_outline(grid)
  )
}

#' Values of the planes of a GTM in the tooltips of the units
#'
#' @param specs the planes (see `gtm_plane_spec()`).
#' @returns A list with one element per plane, as `plane_tips()`: its
#'   `label`, `kind`, `legend` and `levels`, and `value`, the HTML text of
#'   its value in each unit: the number, the main level and its share, or
#'   the posterior counts of the levels, those below 0.5% of the total of
#'   the unit left out (for a training factor, the proportions of its
#'   levels as percentages, those that round to 0% left out); empty for a
#'   unit without them.
#' @noRd
gtm_plane_tips <- function(specs) {
  lapply(unname(specs), function(spec) {
    name <- html_escape(spec$label)
    value <- switch(spec$kind,
      value = paste0("<b>", name, ": ", format_values(spec$value), "</b>"),
      main = ifelse(is.na(spec$level), "", paste0(
        "<b>", name, ": ", html_escape(as.character(spec$level)), "</b> (",
        round(100 * spec$proportion), "%)"
      )),
      bars = apply(spec$counts, 1, function(counts) {
        if (isTRUE(spec$proportions)) {
          percent <- round(100 * counts)
          shown <- percent > 0
          text <- paste0(percent, "%")
        } else {
          shown <- counts >= 0.005 * sum(counts) & counts > 0
          text <- format_values(counts)
        }
        if (!any(shown)) {
          return("")
        }
        paste0("<b>", name, ":</b> ", paste(
          html_escape(spec$levels[shown]), text[shown],
          collapse = ", "
        ))
      })
    )
    list(
      label = spec$label, value = value, kind = spec$kind,
      legend = spec$legend, levels = spec$levels
    )
  })
}

#' The forms of the component planes of a GTM
#'
#' @param form the argument `form` of `autoplot.gtm_fit()`.
#' @param call the environment of the call, for the error messages.
#' @returns A list with `smooth`, whether the numerical planes are smooth
#'   (by default), and `factor`, the form of the factors or `NULL` (see
#'   `plane_forms()`).
#' @noRd
gtm_plane_forms <- function(form, call) {
  if (identical(form, c("smooth", "cells"))) {
    return(list(smooth = TRUE, factor = NULL))
  }
  forms <- plane_forms(form, call)
  forms$smooth <- !("cells" %in% form)
  forms
}

#' What the terms of the planes of a GTM are evaluated with
#'
#' @param object a fitted GTM.
#' @param terms the terms of the formula (see `plane_terms()`).
#' @param data the argument `data` of `autoplot.gtm_fit()`.
#' @param env the environment of the formula.
#' @param call the environment of the call, for the error messages.
#' @param new_data `NULL`, or new observations, which the terms evaluated
#'   on observations describe instead of the training observations.
#' @returns A list with the map (`object`), the names of its variables
#'   (`names`, `NULL` for a GTM of dissimilarities or of a kernel), for a
#'   map fitted with a coding the columns of its variables (`columns`, see
#'   `variable_columns()`) and its factors (`factors`, the variables of the
#'   coding by name), the
#'   `data` (a data frame, or `NULL` when every term is a training
#'   variable), the `weights` of the observations described (those of the
#'   training observations, or 1 for new ones), their `responsibilities`
#'   (`NULL` when every term is a training variable and there are no new
#'   observations) and `env`, as `plane_context()` for `evaluate_plane()`,
#'   and `mass`, the posterior mass of the units for the new observations
#'   (`NULL` without them).
#' @noRd
gtm_plane_context <- function(object, terms, data, env, call,
                              new_data = NULL) {
  names <- if (inherits(object, "som_numeric")) {
    original_variable_names(object)
  }
  ## the variables of a coding, each factor as a whole
  columns <- if (!is.null(object$coding)) variable_columns(object)
  factors <- Filter(
    function(variable) variable$kind == "factor",
    object$coding$variables %||% list()
  )
  factors <- stats::setNames(factors, vapply(factors, `[[`, "", "name"))
  training <- vapply(terms, function(term) {
    rlang::is_symbol(term) &&
      rlang::as_string(term) %in% c(names, names(columns))
  }, logical(1))
  if (!is.null(new_data)) {
    responsibilities <- gtm_responsibilities(object, new_data, call = call)$
      responsibilities
    n <- nrow(responsibilities)
    return(list(
      object = object, names = names, columns = columns, factors = factors,
      data = if (!all(training)) new_plane_data(data, n, call),
      weights = rep(1, n), responsibilities = responsibilities, env = env,
      mass = colSums(responsibilities)
    ))
  }
  responsibilities <- NULL
  if (!all(training)) {
    if (is.null(object$data)) {
      abort_missing_data("A plane evaluated on the observations",
        hint = "Fit the map with {.code keep_data = TRUE}.", call = call
      )
    }
    data <- description_data(object, data, call)
    responsibilities <- gtm_responsibilities(object, NULL, call = call)$
      responsibilities
  }
  list(
    object = object, names = names, columns = columns, factors = factors,
    data = data,
    weights = object$weights %||% rep(1, length(object$unit)),
    responsibilities = responsibilities, env = env
  )
}

#' Variables of new observations described by the planes of a GTM
#'
#' @param data the argument `data` of `autoplot.gtm_fit()`.
#' @param n the number of new observations.
#' @param call the environment of the call, for the error messages.
#' @returns `data` as a data frame.
#' @noRd
new_plane_data <- function(data, n, call) {
  if (is.null(data)) {
    cli::cli_abort(
      c("{.arg data} must describe the new observations",
        "i" = "Give their variables in {.arg data}, one row per new
               observation of {.arg new_data}."
      ),
      class = "yasomi_error_missing_data", call = call
    )
  }
  data <- as.data.frame(data)
  if (nrow(data) != n) {
    cli::cli_abort(
      c("{.arg data} must have one row per new observation",
        "x" = "It has {nrow(data)} row{?s}, expected {n}."
      ),
      class = "yasomi_error_dimension", call = call
    )
  }
  data
}

#' The planes of a term of the formula of a GTM
#'
#' @param term a term of the formula.
#' @param context its context (see `gtm_plane_context()`), with the `form`
#'   of the factors.
#' @param call the environment of the call, for the error messages.
#' @returns A list of planes, each a list as those of `plane_spec()`: with
#'   `kind`, `label` and, for a numerical plane, `value` (one per unit) and
#'   `r_squared` (or `NULL`); for the main level, `level`, `proportion`,
#'   `legend` and `levels`; for bars, `counts`, `limits`, `legend` and
#'   `levels`. The values of the units are the means of the observations
#'   weighted by their responsibilities (posterior sums, see
#'   `gtm_property_plane()` and `gtm_level_planes()`), or the prototypes of
#'   a training variable. They also have what their smooth surfaces are
#'   computed from: the `column` of a training variable, or the
#'   `numerator` and the `denominator` (`NULL` for the counts) of the
#'   values of the units, which are smoothed separately (see
#'   `gtm_plane_surface()`); the main level and the bars keep their
#'   `counts`. A training factor gives the planes of
#'   `gtm_factor_planes()`.
#' @noRd
gtm_plane_spec <- function(term, context, call) {
  label <- if (rlang::is_symbol(term)) {
    rlang::as_string(term)
  } else {
    paste(rlang::expr_deparse(term, width = Inf), collapse = " ")
  }
  if (rlang::is_symbol(term) && label %in% context$names) {
    return(list(gtm_mapping_plane(match(label, context$names), context, call)))
  }
  if (rlang::is_symbol(term) && label %in% names(context$factors)) {
    return(gtm_factor_planes(
      context$factors[[label]], context$columns[[label]], context, call
    ))
  }
  if (rlang::is_symbol(term) && label %in% names(context$columns)) {
    ## a variable of several columns, such as `poly(x, 2)` in a formula
    return(lapply(context$columns[[label]], gtm_mapping_plane,
      context = context, call = call
    ))
  }
  rows <- seq_along(context$weights)
  summary <- level_summary(term, label, context$env, call)
  if (!is.null(summary)) {
    values <- plane_levels(
      evaluate_plane(summary$x, rows, context, call), label, context, call
    )
    return(gtm_level_planes(
      summary$fun, values, label, summary$legend, context, summary$balanced
    ))
  }
  values <- evaluate_plane(term, rows, context, call)
  n <- length(rows)
  if (!is.atomic(values) || length(values) != n) {
    cli::cli_abort(
      c("The term {.code {label}} of {.arg planes} must give one value per
         training observation",
        "x" = "It gives {length(values)} value{?s} for the {n} training
               observation{?s}.",
        "i" = "A GTM shares each observation among its units: its planes
               are means weighted by the responsibilities, not summaries
               per unit such as {.code n()} or {.code median(x)}."
      ),
      class = "yasomi_error_planes", call = call
    )
  }
  if (is.numeric(values)) {
    return(list(gtm_property_plane(values, label, context)))
  }
  values <- plane_levels(values, label, context, call)
  gtm_level_planes(context$form, values, label, label, context)
}

#' Plane of a column of the mapping of a GTM
#'
#' @param column the index of the variable.
#' @param context the context of the terms (see `gtm_plane_context()`).
#' @param call the environment of the call, for the error messages.
#' @returns A numerical plane (see `gtm_plane_spec()`): the prototypes of
#'   the units, with the `column` that its smooth surface evaluates and the
#'   share of the variance of the variable that the map explains (see
#'   `gtm_r_squared()`).
#' @noRd
gtm_mapping_plane <- function(column, context, call) {
  r_squared <- gtm_r_squared(context$object, column, call)
  list(
    kind = "value", label = context$names[column], column = column,
    value = unname(original_prototypes(context$object, column)[, 1]),
    r_squared = unname(r_squared)
  )
}

#' Proportions of the levels of a factor in rows of a GTM
#'
#' @param object a GTM fitted with factors.
#' @param values a matrix in the variables of the map, such as its
#'   prototypes or its mapping at other points (see `mapping_at()`).
#' @param columns the indices of the indicators of the factor.
#' @returns The columns of the indicators with their scaling undone (a map
#'   with indicators always has one, see `data_scaling()`): the
#'   proportions of the levels, as the prototypes of a self-organising map
#'   give them (see `prototype_level_planes()`). The mapping of a GTM is a
#'   linear combination of its basis functions fitted to the indicators: the
#'   proportions of a factor without missing values sum to 1, but they can
#'   leave \[0, 1\].
#' @noRd
level_proportions <- function(object, values, columns) {
  values <- unname(values[, columns, drop = FALSE])
  scaling <- object$scaling
  sweep(
    sweep(values, 2, unname(scaling$scale[columns]), "*"),
    2, unname(scaling$centre[columns]), "+"
  )
}

#' The planes of a factor of the training data of a GTM
#'
#' The mapping of the indicators of a factor, its scaling undone, gives the
#' proportions of its levels at each point of the latent space, as the
#' prototypes of a self-organising map (see `prototype_level_planes()`):
#' the main level, bars in the cells of the units on a scale from 0 to 1,
#' or one plane per level. They are clipped to \[0, 1\] in the bars and in
#' the share of the main level.
#'
#' @param variable the variable of the coding (see `new_coding()`).
#' @param columns the indices of its columns in the prototypes.
#' @param context the context of the terms (see `gtm_plane_context()`),
#'   with the `form` of the factors.
#' @param call the environment of the call, for the error messages.
#' @returns A list of planes (see `gtm_plane_spec()`). The main level has
#'   the `columns` that its smooth surface evaluates, the bars
#'   `proportions = TRUE`, and the plane of each level its `column` and
#'   `unscaled = TRUE`. `r_squared` is the share of the variance of the
#'   indicators of the factor, as the map codes them, that the map explains
#'   (see `gtm_r_squared()`), or that of the indicator of a level.
#' @noRd
gtm_factor_planes <- function(variable, columns, context, call) {
  object <- context$object
  name <- variable$name
  levels <- variable$levels
  proportions <- level_proportions(object, object$prototypes, columns)
  colnames(proportions) <- levels
  clipped <- pmin(pmax(proportions, 0), 1)
  if (context$form == "props") {
    r_squared <- gtm_r_squared(object, columns, call)
    return(lapply(seq_along(levels), function(k) {
      list(
        kind = "value", label = level_label(name, levels[k], FALSE),
        column = columns[k], unscaled = TRUE, value = proportions[, k],
        r_squared = unname(r_squared[k])
      )
    }))
  }
  r_squared <- gtm_r_squared(object, columns, call, pooled = TRUE)
  if (context$form == "bars") {
    return(list(list(
      kind = "bars", label = name, legend = name, counts = clipped,
      limits = c(0, 1), levels = levels, proportions = TRUE,
      r_squared = r_squared
    )))
  }
  main <- max.col(proportions, ties.method = "first")
  list(list(
    kind = "main", label = name, legend = name,
    level = factor(levels[main], levels = levels),
    proportion = clipped[cbind(seq_along(main), main)], levels = levels,
    columns = columns, r_squared = r_squared
  ))
}

#' Plane of a numerical property of the observations of a GTM
#'
#' @param values the values of the training observations; missing values
#'   are left out.
#' @param label the term.
#' @param context the context of the terms (see `gtm_plane_context()`).
#' @returns A numerical plane (see `gtm_plane_spec()`): the value of each
#'   unit is the mean of the values weighted by the weights of the
#'   observations and the responsibilities of the unit for them, `NA` when
#'   these are all 0; `r_squared` is the share of the variance of the
#'   values explained by the map, by leave-one-out (see
#'   `property_r_squared()`).
#' @noRd
gtm_property_plane <- function(values, label, context) {
  observed <- !is.na(values)
  weights <- context$weights * observed
  responsibilities <- context$responsibilities
  numerator <- as.vector(crossprod(
    responsibilities, weights * replace(values, !observed, 0)
  ))
  denominator <- as.vector(crossprod(responsibilities, weights))
  value <- numerator / denominator
  value[denominator == 0] <- NA
  list(
    kind = "value", label = label, value = value,
    r_squared = property_r_squared(
      responsibilities, weights, values, numerator, denominator
    ),
    numerator = matrix(numerator), denominator = denominator
  )
}

#' Share of the variance of a property explained by a GTM, by leave-one-out
#'
#' Each observation is predicted by the landscape of the others: the mean
#' of the values of the units, computed without the observation, weighted
#' by its responsibilities (the GTM regression of Lin et al. 2018). The
#' property is not used by the fit, but the landscape of all the
#' observations would predict each one in part by itself: with sharp
#' responsibilities, random values had an R squared of 0.45 on the
#' countries (-0.19 by leave-one-out). A unit whose value comes from the
#' observation alone, the others weighing less than \eqn{10^{-8}}{1e-8}
#' of its total, is left out of its prediction (the subtraction would
#' lose its precision); an observation that has no other unit is left out
#' of the measure.
#'
#' @param responsibilities the responsibilities of the units for the
#'   training observations, one row per observation.
#' @param weights the weights of the observations, 0 for a missing value.
#' @param values the values of the observations.
#' @param numerator,denominator the weighted sums of the values at the
#'   units, and of the weights.
#' @returns \eqn{1 - \sum_n w_n (x_n - \hat{x}_n)^2 / \sum_n w_n (x_n -
#'   \bar{x})^2}{1 - sum w (x - hat x)^2 / sum w (x - mean x)^2} over the
#'   observations predicted, negative when the predictions are worse than
#'   the mean, or `NA` when the values are constant or when fewer than two
#'   observations are predicted.
#' @noRd
property_r_squared <- function(responsibilities, weights, values, numerator,
                               denominator) {
  kept <- weights > 0
  values <- values[kept]
  weights <- weights[kept]
  responsibilities <- responsibilities[kept, , drop = FALSE]
  predicted <- rep(NA_real_, length(values))
  for (block in observation_blocks(length(values), length(denominator))) {
    own <- responsibilities[block, , drop = FALSE] * weights[block]
    rest <- sweep(-own, 2L, denominator, "+")
    usable <- rest > 1e-8 * rep(denominator, each = length(block))
    means <- sweep(-own * values[block], 2L, numerator, "+") / rest
    means[!usable] <- 0
    shares <- responsibilities[block, , drop = FALSE] * usable
    predicted[block] <- rowSums(shares * means) / rowSums(shares)
  }
  predicted[!is.finite(predicted)] <- NA
  centre <- sum(weights * values) / sum(weights)
  scored <- !is.na(predicted)
  total <- sum((weights * (values - centre)^2)[scored])
  if (sum(scored) < 2L || total == 0) {
    return(NA_real_)
  }
  1 - sum((weights * (values - predicted)^2)[scored]) / total
}

#' Planes of the levels of a factor of the observations of a GTM
#'
#' @param fun `"main"`, `"props"`, `"counts"` or `"bars"`.
#' @param values a factor, one value per training observation; missing
#'   values are left out.
#' @param label the term.
#' @param legend the title of the legend of the levels.
#' @param context the context of the terms (see `gtm_plane_context()`).
#' @param balanced whether to rebalance the counts of the levels (see
#'   `balance_counts()`).
#' @returns A list of planes (see `gtm_plane_spec()`), from the posterior
#'   counts of the levels in each unit (the sums of the responsibilities of
#'   the unit for the observations of each level, weighted by their
#'   weights), as `level_planes()` does from the counts of the
#'   observations of the units of a self-organising map.
#' @noRd
gtm_level_planes <- function(fun, values, label, legend, context,
                             balanced = FALSE) {
  levels <- levels(values)
  indicators <- outer(as.integer(values), seq_along(levels), "==")
  indicators[is.na(indicators)] <- FALSE
  counts <- crossprod(context$responsibilities, context$weights * indicators)
  dimnames(counts) <- list(NULL, levels)
  if (balanced) {
    counts <- balance_counts(counts)
  }
  totals <- rowSums(counts)
  empty <- totals == 0
  if (fun == "main") {
    main <- max.col(counts, ties.method = "first")
    level <- factor(levels[main], levels = levels)
    level[empty] <- NA
    proportion <- counts[cbind(seq_along(main), main)] / totals
    proportion[empty] <- NA
    return(list(list(
      kind = "main", label = label, legend = legend, level = level,
      proportion = proportion, levels = levels, counts = counts
    )))
  }
  if (fun == "bars") {
    return(list(list(
      kind = "bars", label = label, legend = legend, counts = counts,
      limits = c(0, max(counts)), levels = levels
    )))
  }
  lapply(seq_along(levels), function(k) {
    value <- counts[, k]
    denominator <- NULL
    if (fun == "props") {
      value <- value / totals
      denominator <- totals
    }
    value[empty] <- NA
    list(
      kind = "value", label = level_label(legend, levels[k], balanced),
      value = value, numerator = counts[, k, drop = FALSE],
      denominator = denominator
    )
  })
}

#' Smooth surfaces of the planes of a GTM
#'
#' A training variable is the mapping, computed at each node (see
#' `mapping_at()`): its value, or for a factor the proportions of its
#' levels (see `level_proportions()`), whose largest gives the main level.
#' The posterior sums of the other planes are smoothed
#' over half a unit spacing (see `latent_smooth()`), as the posterior mass:
#' a numerical property is the ratio of its smoothed weighted sum and of
#' its smoothed posterior mass, a mean of the observations weighted by the
#' responsibilities of the units around the node, and the main level of a
#' factor is the level of largest smoothed count, its share the ratio of
#' this count and of their total.
#'
#' @param object a fitted GTM.
#' @param specs the planes (see `gtm_plane_spec()`).
#' @param fade whether to compute the density of the posterior mass (see
#'   `mass_density()`).
#' @param mass `NULL` for the posterior mass of the training observations,
#'   or that of new observations.
#' @returns The nodes (see `latent_surface()`): columns `x`, `y` and
#'   `inside`, `values`, a matrix of the values of the numerical planes
#'   (one column per plane, in their order, `NA` where a denominator is 0),
#'   `main`, a list of the main levels of the planes of the main level,
#'   named by their labels (each a list of the `level`, a factor, its
#'   `share` and the `proportions` of all the levels, a matrix), and
#'   `density` (or `NULL`). The values outside the map of a
#'   sphere continue it.
#' @noRd
gtm_plane_surface <- function(object, specs, fade, mass = NULL) {
  numerical <- Filter(function(spec) spec$kind == "value", specs)
  main <- Filter(function(spec) spec$kind == "main", specs)
  mapping <- vapply(numerical, function(spec) !is.null(spec$column), logical(1))
  ## the main levels of the training factors come from the mapping too
  mapped <- vapply(main, function(spec) !is.null(spec$columns), logical(1))
  sums <- c(
    lapply(numerical[!mapping], function(spec) {
      cbind(spec$numerator, spec$denominator)
    }),
    lapply(main[!mapped], `[[`, "counts")
  )
  widths <- vapply(sums, ncol, integer(1))
  grid <- object$model$grid
  nodes <- surface_grid(grid, magnification_nodes(grid))
  points <- nodes$latent
  values <- matrix(NA_real_, nrow(points), length(numerical))
  at_nodes <- if (any(mapping) || any(mapped)) mapping_at(object, points)
  if (any(mapping)) {
    columns <- vapply(numerical[mapping], `[[`, integer(1), "column")
    values[, mapping] <- original_values(object, at_nodes, columns)
    for (j in which(mapping)) {
      if (isTRUE(numerical[[j]]$unscaled)) {
        values[, j] <- level_proportions(
          object, at_nodes, numerical[[j]]$column
        )
      }
    }
  }
  smoothed <- if (length(sums) > 0L) {
    latent_smooth(object, do.call(cbind, sums), points, 0.5)
  }
  ends <- cumsum(widths)
  piece <- function(k) {
    smoothed[, seq(ends[k] - widths[k] + 1L, ends[k]), drop = FALSE]
  }
  for (k in seq_len(sum(!mapping))) {
    pair <- piece(k)
    value <- pair[, 1]
    if (ncol(pair) == 2L) {
      value <- value / pair[, 2]
      value[pair[, 2] == 0] <- NA
    }
    values[, which(!mapping)[k]] <- value
  }
  main <- lapply(seq_along(main), function(k) {
    if (mapped[k]) {
      proportions <- level_proportions(object, at_nodes, main[[k]]$columns)
      best <- max.col(proportions, ties.method = "first")
      share <- proportions[cbind(seq_along(best), best)]
      return(list(
        level = factor(main[[k]]$levels[best], levels = main[[k]]$levels),
        share = pmin(pmax(share, 0), 1), proportions = proportions
      ))
    }
    counts <- piece(sum(!mapping) + sum(!mapped[seq_len(k)]))
    totals <- rowSums(counts)
    best <- max.col(counts, ties.method = "first")
    proportions <- counts / totals
    proportions[totals == 0, ] <- NA
    list(
      level = factor(main[[k]]$levels[best], levels = main[[k]]$levels),
      share = proportions[cbind(seq_along(best), best)],
      proportions = proportions
    )
  })
  names(main) <- vapply(
    Filter(function(spec) spec$kind == "main", specs), `[[`, "", "label"
  )
  list(
    x = nodes$positions[, 1], y = nodes$positions[, 2],
    inside = nodes$inside %||% rep(TRUE, nrow(points)),
    values = values, main = main,
    density = if (fade) mass_density(object, points, mass)
  )
}

#' Data of the smooth planes of a GTM
#'
#' @param surface the surfaces (see `gtm_plane_surface()`).
#' @param specs the planes (see `gtm_plane_spec()`).
#' @param grid the prior structure.
#' @returns A data frame with the columns of the polygons of the planes of
#'   a self-organising map (see `planes_display()`): the nodes of each
#'   smooth plane, numerical (see `smooth_planes_frame()`) or of the main
#'   level (`value` its share), with `unit` and `group` missing and the
#'   values outside the map of a sphere missing, and the bars of the units
#'   (see `bars_plane()`).
#' @noRd
gtm_smooth_plane_data <- function(surface, specs, grid) {
  full <- gtm_smooth_frame(surface, specs)
  pieces <- lapply(specs, function(spec) {
    if (spec$kind == "bars") {
      return(bars_plane(spec, grid))
    }
    if (spec$kind == "value") {
      nodes <- full[full$variable == spec$label, ]
      value <- nodes$value
      relative <- nodes$relative
      level <- NA_character_
    } else {
      main <- surface$main[[spec$label]]
      value <- main$share
      relative <- NA_real_
      level <- as.character(main$level)
    }
    piece <- data.frame(
      unit = NA_integer_, x = surface$x, y = surface$y, group = NA_integer_,
      variable = spec$label, kind = spec$kind, value = value,
      relative = relative, level = level
    )
    piece[!surface$inside, c("value", "relative", "level")] <- NA
    piece
  })
  do.call(rbind, pieces)
}

#' Smooth numerical planes of a GTM as a frame
#'
#' @param surface the surfaces (see `gtm_plane_surface()`).
#' @param specs the planes (see `gtm_plane_spec()`).
#' @returns The numerical planes (see `smooth_planes_frame()`), the values
#'   outside the map of a sphere continuing it, for its bands.
#' @noRd
gtm_smooth_frame <- function(surface, specs) {
  numerical <- Filter(function(spec) spec$kind == "value", specs)
  if (length(numerical) == 0L) {
    return(NULL)
  }
  frame <- data.frame(x = surface$x, y = surface$y)
  for (j in seq_along(numerical)) {
    frame[[paste0("value", j)]] <- surface$values[, j]
  }
  frame$inside <- surface$inside
  smooth_planes_frame(frame, unname(vapply(numerical, `[[`, "", "label")))
}

#' Density of the observations at the rows of the data of the planes
#'
#' @param object a fitted GTM, with its data.
#' @param data the data of the planes (see `gtm_planes_display()`).
#' @param surface the surfaces of the smooth planes, with the density at
#'   their nodes (see `gtm_plane_surface()`), or `NULL` for cells.
#' @param mass `NULL` for the posterior mass of the training observations,
#'   or that of new observations.
#' @returns The density at each row (see `mass_density()`): at its node,
#'   missing outside the map of a sphere, or at its unit (the cells, and
#'   the bars among smooth planes).
#' @noRd
gtm_plane_density <- function(object, data, surface, mass = NULL) {
  density <- rep(NA_real_, nrow(data))
  cells <- !is.na(data$unit)
  if (any(cells)) {
    units <- mass_density(object, latent_points(object$model$grid), mass)
    density[cells] <- units[data$unit[cells]]
  }
  if (any(!cells)) {
    nodes <- replace(surface$density, !surface$inside, NA)
    ## the nodes of each smooth plane in turn
    density[!cells] <- rep(nodes, length.out = sum(!cells))
  }
  density
}

#' Plot of the planes of a GTM
#'
#' @param data the data of the planes (see `gtm_planes_display()`).
#' @param specs the planes (see `gtm_plane_spec()`).
#' @param surface the surfaces of the smooth planes (see
#'   `gtm_plane_surface()`), or `NULL` for cells.
#' @param grid the prior structure.
#' @param common_scale whether the numerical planes share their scale.
#' @returns A ggplot, a facet per plane, when the planes are all numerical
#'   or when there is only one; otherwise one ggplot per plane combined by
#'   patchwork, as `planes_display()`.
#' @noRd
gtm_planes_plot <- function(data, specs, surface, grid, common_scale) {
  smooth <- !is.null(surface)
  full <- if (smooth) gtm_smooth_frame(surface, specs)
  numerical <- vapply(specs, function(spec) spec$kind == "value", logical(1))
  value_layer <- function(labels) {
    if (smooth) {
      piece <- full[full$variable %in% labels, ]
      piece$variable <- droplevels(piece$variable)
      smooth_planes_plot(piece, grid, common_scale)
    } else {
      value_plot(data[data$variable %in% labels, ], common_scale, FALSE)
    }
  }
  if (all(numerical)) {
    return(value_layer(names(specs)))
  }
  plots <- lapply(specs, function(spec) {
    piece <- data[data$variable == spec$label, ]
    if (spec$kind == "value") {
      return(value_layer(spec$label))
    }
    piece$level <- factor(piece$level, levels = spec$levels)
    if (spec$kind == "bars") {
      return(bars_plot(piece, grid, spec$legend))
    }
    if (smooth) {
      main_landscape_plot(surface, spec, grid)
    } else {
      main_plot(piece, grid, spec$legend)
    }
  })
  if (length(plots) == 1L) {
    return(plots[[1L]])
  }
  if (common_scale && sum(numerical) > 1L) {
    plots[numerical] <- share_scales(plots[numerical], "fill")
  }
  rlang::check_installed("patchwork",
    reason = "to draw planes of several kinds."
  )
  patchwork::wrap_plots(unname(plots), guides = "collect")
}

#' Plot of a smooth plane of the main levels of a GTM
#'
#' @param surface the surfaces of the smooth planes (see
#'   `gtm_plane_surface()`).
#' @param spec the plane (see `gtm_plane_spec()`).
#' @param grid the prior structure.
#' @returns A ggplot: the regions where each level is the main one (see
#'   `level_regions()`), filled by their level, under a white cover of
#'   opacity 1 minus the share of the main level, in bands of 0.05 (see
#'   `filled_contours()`; the alpha scale is the identity, added by
#'   `gtm_planes_display()`). Every level keeps its colour and its key (see
#'   `main_plot()`).
#' @noRd
main_landscape_plot <- function(surface, spec, grid) {
  main <- surface$main[[spec$label]]
  nodes <- data.frame(
    x = surface$x, y = surface$y, share = main$share, inside = surface$inside
  )
  regions <- level_regions(nodes, main$proportions, spec$levels, grid)
  regions$variable <- spec$label
  breaks <- seq(0, 1, by = 0.05)
  cover <- filled_contours(nodes, grid, "share", breaks)
  middles <- breaks[-1] - 0.025
  cover$alpha <- 1 - middles[as.integer(cover$level)]
  ggplot2::ggplot(mapping = ggplot2::aes(.data$x, .data$y,
    group = .data$group, subgroup = .data$subgroup
  )) +
    ggplot2::geom_polygon(ggplot2::aes(fill = .data$level),
      data = regions, show.legend = TRUE
    ) +
    ggplot2::geom_polygon(ggplot2::aes(alpha = .data$alpha),
      data = cover, fill = "white"
    ) +
    ggplot2::scale_fill_discrete(drop = FALSE) +
    ggplot2::labs(fill = spec$legend) +
    map_layers()
}

#' Regions where each level of a factor is the main one
#'
#' @param nodes the nodes of the smooth planes, with columns `x`, `y` and
#'   `inside` (see `gtm_plane_surface()`).
#' @param proportions the proportions of the levels at the nodes, one
#'   column per level (`NA` where they are undefined).
#' @param levels the levels.
#' @param grid the prior structure.
#' @returns A data frame with one row per vertex and columns `x`, `y`,
#'   `group`, `subgroup` and `level` (a factor): for each level, the
#'   filled contours (see `filled_contours()`) where its proportion is at
#'   least the largest proportion of the other levels.
#' @noRd
level_regions <- function(nodes, proportions, levels, grid) {
  pieces <- lapply(seq_along(levels), function(k) {
    others <- if (length(levels) > 1L) {
      do.call(pmax, unname(as.data.frame(proportions[, -k, drop = FALSE])))
    } else {
      0
    }
    nodes$margin <- proportions[, k] - others
    regions <- filled_contours(nodes, grid, "margin", c(0, 2))
    if (is.null(regions)) {
      return(NULL)
    }
    regions$group <- paste(k, regions$group)
    regions$level <- levels[k]
    regions
  })
  regions <- do.call(rbind, pieces)
  regions$level <- factor(regions$level, levels = levels)
  regions
}

#' Filled contours of a smooth plane of a GTM
#'
#' @param nodes the nodes, with columns `x`, `y` and `inside` and the
#'   values.
#' @param grid the prior structure.
#' @param value the name of the column of the values.
#' @param breaks the breaks of the bands.
#' @returns `NULL` when no node of the map falls in a band (or when the
#'   bands of a sphere are clipped away), otherwise a data frame
#'   with one row per vertex and columns `x`, `y`, `group`, `subgroup` and
#'   `level` (the band, a factor of all the bands, as computed by
#'   [ggplot2::stat_contour_filled()]); on a sphere, the bands clipped to
#'   the outline of the map (see `sphere_contours()`). A constant field
#'   has no contour: its band is the outline of the map (see
#'   `latent_outline()`).
#' @noRd
filled_contours <- function(nodes, grid, value, breaks) {
  values <- nodes[[value]][nodes$inside %||% TRUE]
  values <- values[is.finite(values)]
  if (!any(values >= min(breaks) & values <= max(breaks))) {
    return(NULL)
  }
  if (min(values) == max(values)) {
    outline <- latent_outline(grid)
    band <- findInterval(values[1], breaks, rightmost.closed = TRUE)
    return(data.frame(
      x = outline[, "x"], y = outline[, "y"], group = "1", subgroup = 1L,
      level = factor(band, levels = seq_len(length(breaks) - 1L))
    ))
  }
  if (is_sphere(grid)) {
    bands <- sphere_contours(nodes, grid, value, breaks)
  } else {
    plot <- ggplot2::ggplot(nodes, ggplot2::aes(.data$x, .data$y,
      z = .data[[value]]
    )) +
      ggplot2::geom_contour_filled(breaks = breaks)
    bands <- ggplot2::layer_data(plot)
  }
  ## NULL on a sphere whose bands were all clipped away
  bands[c("x", "y", "group", "subgroup", "level")]
}

#' Layer fading the planes of a GTM where the observations are scarce
#'
#' @param object a fitted GTM, with its data.
#' @param surface the surfaces of the smooth planes, with their `density`
#'   (see `gtm_plane_surface()`), or `NULL` for cells.
#' @param smooth whether the planes are smooth.
#' @returns A layer of ggplot2 covering the planes with white, more opaque
#'   where the density is lower (see `fade_alpha()`), as `with_fade()`.
#' @noRd
gtm_fade_layer <- function(object, surface, smooth, mass = NULL) {
  grid <- object$model$grid
  if (!smooth) {
    cover <- grid_cells(object)
    cover$alpha <- fade_alpha(
      mass_density(object, latent_points(grid), mass)[cover$unit]
    )
    return(ggplot2::geom_polygon(
      ggplot2::aes(.data$x, .data$y, group = .data$unit, alpha = .data$alpha),
      data = cover, fill = "white", inherit.aes = FALSE
    ))
  }
  if (is_sphere(grid)) {
    nodes <- data.frame(
      x = surface$x, y = surface$y, value1 = surface$density,
      inside = surface$inside
    )
    return(ggplot2::geom_polygon(
      ggplot2::aes(.data$x, .data$y,
        group = .data$group, subgroup = .data$subgroup, alpha = .data$alpha
      ),
      data = fade_bands(nodes, grid), fill = "white", inherit.aes = FALSE
    ))
  }
  ggplot2::geom_raster(
    ggplot2::aes(.data$x, .data$y, alpha = .data$alpha),
    data = data.frame(
      x = surface$x, y = surface$y, alpha = fade_alpha(surface$density)
    ),
    fill = "white", inherit.aes = FALSE
  )
}
