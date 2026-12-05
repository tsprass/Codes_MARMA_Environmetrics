# ==============================================================================
# Section 6.2 - Bidirectional Stepwise Model Selection for BTSR Models
#
# Implements the dual-optimizer bidirectional stepwise selection procedure
# (L-BFGS-B <-> Nelder-Mead fallback) used in Section 6.2 of:
#   Pumi, G., Matsuoka, D. H., Prass, T. S., & Palm, B. G. (2026).
#   A Matsuoka-Based GARMA Model for Environmental and Energy Systems:
#   Theory, Estimation, and Applications. Environmetrics, 37, e70095.
#   https://doi.org/10.1002/env.70095
# ==============================================================================

#----------------------------------------
# Compute p-values from the model
#----------------------------------------
.get.pvalues <- function(model, fail.report = FALSE) {
  p.values <- NULL

  # extract p-values
  # returns NULL if an error occurred during model fitting
  # or if p-values have NaN
  if (!"try-error" %in% class(model)) {
    p.values <- try(summary(model)$coefficients[, 4])
    # check for errors
    if ("try-error" %in% class(p.values) || any(is.nan(p.values))) {
      if (fail.report) {
        warning(
          "\n-------------------------------------",
          "\n Fail: Unable to extract p-values",
          "\n-------------------------------------"
        )
      }
      p.values <- NULL
    }
  }
  p.values
}

#----------------------------------------
# extract parameter name and lag
#----------------------------------------
.get.parameter <- function(param) {
  # Extract variable name (e.g., "phi" or "alpha")
  param.name <- gsub("[0-9()]", "", param)

  # Extract lag value (NA when parameter has no lag, e.g., "alpha")
  digits <- gsub("[^0-9]", "", param)
  param.value <- if (nzchar(digits)) as.numeric(digits) else NA_real_

  return(list(name = param.name, value = param.value))
}

#-----------------------------------------------
# Update the list of fixed.lags (if necessary)
#-----------------------------------------------
.update.fixed <- function(fixed.lags, fixed.values, p.values,
                          alpha.exit, report = TRUE) {
  # if p-values is null, there is nothing to be done
  if (is.null(p.values)) {
    return(NULL)
  }

  # ignore nu
  if ("nu" %in% names(p.values)) p.values["nu"] <- 0

  # find the highest p-value
  w <- which.max(p.values)

  # if the highest p-value is higher than alpha.exit fix the parameter to zero
  if (p.values[w] > alpha.exit) {
    # extract the parameter name and value
    param <- names(p.values)[w]
    aa <- .get.parameter(param)

    # updating fixed.lags
    if (aa$name == "alpha") {
      fixed.values$alpha <- 0
    }
    if (aa$name == "phi") fixed.lags$phi <- sort(unique(c(fixed.lags$phi, aa$value)))
    if (aa$name == "theta") fixed.lags$theta <- sort(unique(c(fixed.lags$theta, aa$value)))
    if (aa$name == "beta") fixed.lags$beta <- sort(unique(c(fixed.lags$beta, aa$value)))

    if (report) {
      cat("Removing parameter:", param, "with p-value", p.values[w], "\n")
    }
    return(list(fixed.lags = fixed.lags, fixed.values = fixed.values, removed = param))
  }

  return(NULL)
}

#-----------------------------------------------
# Update the order of the model (if necessary)
#-----------------------------------------------
.update.order <- function(p, q, fixed.lags) {
  # make a copy
  fixed.lags.true <- fixed.lags
  order <- list(phi = p, theta = q)
  order.true <- list(phi = p, theta = q)

  for (name in c("phi", "theta")) {
    # if there are no fixed values for "name"
    # no calculations are needed, otherwise proceed:
    if (!is.null(fixed.lags[[name]])) {
      # find the true order
      temp <- c(1:order[[name]])[-fixed.lags[[name]]]
      otrue <- ifelse(length(temp) == 0, 0, max(temp))

      # if the true order is not "order"
      if (otrue < order[[name]]) {
        order.true[[name]] <- otrue

        # update fixed lags and values
        if (any(fixed.lags[[name]] <= otrue)) {
          # if there are fixed lags smaller than ptrue
          fixed.lags.true[[name]] <- fixed.lags[[name]][fixed.lags[[name]] <= otrue]
        } else {
          # all fixed lags are higher than ptrue, so eliminate them
          fixed.lags.true[[name]] <- NULL
        }
      }
    }
  }
  if (is.null(unlist(fixed.lags.true))) fixed.lags.true <- NULL

  return(list(
    p = order.true$phi, q = order.true$theta,
    fixed.lags = fixed.lags.true
  ))
}

#-----------------------------------------------
# Check if the model was successfuly fitted
#-----------------------------------------------
.check.fail <- function(fit, control, p.values, fail.report = FALSE) {
  # settings
  methods <- c("Nelder-Mead", "L-BFGS-B")
  old.method <- control$method
  new.method <- methods[!(methods == old.method)]
  restart <- FALSE
  skip <- FALSE

  # algorithm fail at some point
  if ("try-error" %in% class(fit) || is.null(p.values)) {
    if (fail.report) {
      warning(
        "\n--------------------------------------------",
        "\n Error using method ", old.method,
        "\n--------------------------------------------",
        immediate. = TRUE
      )
    }

    # try changing the method
    control$method <- new.method
    skip <- TRUE
    restart <- TRUE
  }

  # algorithm finished but did not achieved convergence
  if (!skip) {
    if (fit$convergence != 0) {
      # try changing the method
      control$method <- new.method
      restart <- TRUE
      if (fail.report) {
        warning(
          "\n--------------------------------------------",
          "\n Fail to converge using method ", old.method,
          "\n--------------------------------------------",
          immediate. = TRUE
        )
      }
    }
  }

  return(list(restart = restart, control = control))
}


.do.loop.fit <- function(p, q, fixed.lags, fixed.values, control, fail.report = FALSE, ...) {
  loop <- 0
  restart <- TRUE
  model.keep <- NULL
  p.values.keep <- NULL

  # find the true AR order (the initialization of some variables depends on this)
  up <- .update.order(p = p, q = q, fixed.lags = fixed.lags)

  while (restart && loop < 2) {
    loop <- loop + 1

    # (1) fitting the model
    model.fit <- suppressWarnings(try(BTSR::btsr.fit(
      fixed.lags = up$fixed.lags, fixed.values = fixed.values,
      p = up$p, q = up$q, control = control, ...
    ), silent = TRUE))

    # (2) getting p-values
    p.values <- .get.pvalues(model.fit)

    # (3) check for errors and try again if necessary
    check <- .check.fail(model.fit, control, p.values, fail.report)
    control <- check$control

    # (4) save to use as final model or back-up in case the next step does not work
    if (!is.null(p.values)) {
      # If the model did not converge, but has p-values,
      # keep this model in case the second loop does not work.
      model.keep <- model.fit
      restart <- check$restart
      p.values.keep <- p.values
    }
  }
  # only returns model = NULL if all methods return try-error.

  return(list(model = model.keep, p.values = p.values.keep))
}


.backward <- function(p, q, fixed.lags, fixed.values, control, alpha.exit, step.report, ...) {
  if (step.report) {
    cat(
      "\n--------------------------------------------",
      "\n Entering backward step",
      "\n--------------------------------------------\n"
    )
  }
  ## ---- .backward Elimination ---- ##
  fit <- .do.loop.fit(
    p = p, q = q, fixed.lags = fixed.lags, fixed.values = fixed.values,
    control = control, ...
  )
  model.fit <- fit$model
  update <- NULL

  # (5) update the list with fixed lags if necessary
  #     and add the parameter to the removed list
  if (!is.null(model.fit)) {
    update <- .update.fixed(fixed.lags, fixed.values, fit$p.values, alpha.exit, step.report)
  }

  return(update)
}


.forward <- function(p, q, fixed.lags, fixed.values, improved, direction,
                     control, alpha.enter, max.cycle.iter,
                     parameter.history, last.removed, step.report, ...) {
  ## ---- .forward Selection ---- ##
  # (1)  check if there are any fixed parameters
  #      and if a .forward step is necessary
  possible.params <- unlist(lapply(setdiff(names(fixed.lags), "alpha"), function(name) {
    paste0(name, "(", fixed.lags[[name]], ")")
  }))
  if (!is.null(fixed.values$alpha) || !is.null(fixed.lags$alpha)) {
    possible.params <- c("alpha", possible.params)
  }

  # Skip if no removed terms to include back
  if (length(possible.params) == 0) {
    return(NULL)
  }

  # do not try including back the first removed.
  if (length(possible.params) == 1 && possible.params == last.removed) {
    return(NULL)
  }

  if (step.report) {
    cat(
      "\n--------------------------------------------",
      "\n Entering forward step",
      "\n   number of parameters to test:", length(possible.params),
      "\n--------------------------------------------\n"
    )
  }

  # (2) loop in the removed parameters and try to reintroduce each one at a time
  for (param in possible.params) {
    # get name and lag
    a <- .get.parameter(param)

    # Try adding back the removed parameter
    # the only possible entry in fixed.values is alpha
    fixed.lags.test <- fixed.lags
    fixed.values.test <- fixed.values
    if (a$name == "alpha") {
      fixed.lags.test$alpha <- NULL
      fixed.values.test <- NULL
    } else {
      fixed.lags.test[[a$name]] <- setdiff(fixed.lags.test[[a$name]], a$value)
      if (length(fixed.lags.test[[a$name]]) == 0) fixed.lags.test[[a$name]] <- NULL
    }
    if (is.null(unlist(fixed.lags.test))) fixed.lags.test <- NULL

    # loop to try a new model (update of p and q inside the function)
    fit <- .do.loop.fit(
      p = p, q = q, fixed.lags = fixed.lags.test,
      control = control, fixed.values = fixed.values.test, ...
    )

    if (is.null(fit$model)) next

    test.p.values <- fit$p.values
    if (length(test.p.values) == 1) names(test.p.values) <- param

    # remove the parameter from fixed values
    if (!is.na(test.p.values[param]) && test.p.values[param] < alpha.enter) {
      if (a$name == "alpha") {
        fixed.lags$alpha <- NULL
        fixed.values <- NULL
      } else {
        fixed.lags[[a$name]] <- setdiff(fixed.lags[[a$name]], a$value)
        # check for empty list
        if (length(fixed.lags[[a$name]]) == 0) fixed.lags[[a$name]] <- NULL
      }
      # fix empty list
      if (is.null(unlist(fixed.lags))) {
        fixed.lags <- NULL
        fixed.values <- NULL
      }
      if (step.report) {
        cat("Adding the parameter:", param, "with p-value", test.p.values[param], "\n")
      }
      improved <- TRUE

      # Track added parameters in history
      last.added <- param
      parameter.history <- c(parameter.history, last.added)

      # Check for cyclic behavior in the history
      lh <- length(parameter.history)
      if (lh >= max.cycle.iter * 4) {
        recent.history <- tail(parameter.history, lh / 4)
        if (sum(recent.history == last.removed) >= max.cycle.iter ||
          sum(recent.history == last.added) >= max.cycle.iter) {
          cat(
            "\n--------------------------------------------------\n",
            "Stopping: Detected cyclic behavior for parameters",
            last.removed, "and", last.added, "\n",
            "Changing direction to backward",
            "\n--------------------------------------------------\n"
          )
          direction <- "backward"
          break
        }
      }
    }
  }
  return(list(
    improved = improved, direction = direction,
    fixed.values = fixed.values, fixed.lags = fixed.lags,
    parameter.history = parameter.history
  ))
}

stepwise.btsr <- function(yt, model = "MARMA", p = 20, q = 20,
                          nreg = 0, xreg = NULL,
                          linkg = "logit", control = NULL,
                          alpha.enter = 0.05, alpha.exit = 0.15,
                          max.iter = 500, max.cycle.iter = 5,
                          direction = "both",
                          step.report = TRUE, ...) {
  #-------------------------------------
  # initializing variables
  #-------------------------------------
  iter <- 0
  improved <- TRUE
  cycle.count <- 0
  last.removed <- "None"
  last.added <- "None"
  parameter.history <- NULL # Track history of added/removed parameters

  if (direction == "forward") {
    # Initialize fixed lags for .forward selection
    fixed.lags <- list(alpha = 1)
    if (nreg > 0) fixed.lags$beta <- 1:nreg
    if (p > 0) fixed.lags$phi <- 1:p
    if (q > 0) fixed.lags$theta <- 1:q
    # only alpha and phi are a problem.
    fixed.values <- list(alpha = 0)
  }

  if (direction == "backward" || direction == "both") {
    # Initialize fixed lags for .backward selection or bidirectional selection
    fixed.lags <- NULL
    fixed.values <- NULL
  }

  #-------------------------------------
  # loop to find the best model
  #-------------------------------------
  while (improved && iter < max.iter) {
    iter <- iter + 1
    improved <- FALSE # Reset improvement flag

    if (direction == "backward" || direction == "both") {
      model.update <- .backward(
        model = model, yt = yt, xreg = xreg, control = control, linkg = linkg,
        p = p, q = q, fixed.lags = fixed.lags, fixed.values = fixed.values,
        alpha.exit = alpha.exit, step.report = step.report, ...
      )

      # check if there is any change
      if (!is.null(model.update)) {
        # A parameter was removed
        improved <- TRUE
        # the removed parameter
        last.removed <- model.update$removed
        # update fixed lags and fixed values
        fixed.lags <- model.update$fixed.lags
        fixed.values <- model.update$fixed.values
        # Track removed parameters in history
        parameter.history <- c(parameter.history, last.removed)
      }
    }

    if (direction == "forward" || direction == "both") {
      model.update <- .forward(
        model = model, yt = yt, improved = improved, direction = direction,
        p = p, q = q, fixed.lags = fixed.lags, fixed.values = fixed.values,
        xreg = xreg, control = control, linkg = linkg,
        alpha.enter = alpha.enter, max.cycle.iter = max.cycle.iter,
        parameter.history = parameter.history, last.removed = last.removed,
        step.report = step.report, ...
      )

      # check if there is any change
      if (!is.null(model.update)) {
        # update if a parameter was introduced
        improved <- model.update$improved
        # in case the algorithm get stuck, change the direction
        direction <- model.update$direction
        # update fixed values and lags if necessary
        fixed.values <- model.update$fixed.values
        fixed.lags <- model.update$fixed.lags
        # Track added parameters in history
        parameter.history <- model.update$parameter.history
      }
    }
  }

  # Final model after bidirectional selection
  if (step.report) {
    cat(
      "\n---------------------------------------\n",
      "Running Final Model",
      "\n---------------------------------------\n"
    )
  }
  final.model <- .do.loop.fit(
    model = model, yt = yt, p = p, q = q,
    fixed.lags = fixed.lags,
    fixed.values = fixed.values,
    xreg = xreg, control = control, linkg = linkg, ...
  )

  return(final.model$model)
}
