# Paths of a structural equation model -----------------------------------------

#' Paths of a structural equation model
#'
#' `sem_model()` writes the paths of a structural equation model (SEM) of the
#' variables of [sem_data()]: regressions (directed paths, `from` causes `to`)
#' and residual covariances. It offers the saturated model of Amador et al.
#' (2024), a model whose paths among the groups follow the food web (at the
#' same time or with a delay), and models written path by path.
#'
#' @param data The result of [sem_data()].
#' @param structure No default:
#'   * `"saturated"`: every exogenous variable (stressors, their products and
#'     covariates) affects every response, and all the responses covary (0
#'     degrees of freedom). This is the starting point of Amador et al.
#'     (2024), who then removed the paths that were not significant (see
#'     [prune_sem()]).
#'   * `"foodweb"`: the exogenous variables affect the responses (all of them,
#'     or those of `direct`), and the groups affect each other along the links
#'     given in `links`, in the `direction` given and with the `lag` given. No
#'     residual covariance unless given in `paths`: the model can be tested.
#'   * `"none"`: only the paths of `paths`.
#' @param links With `structure = "foodweb"`: a data frame with the trophic
#'   links between groups, with the columns `resource_group` and
#'   `consumer_group` (as [group_links()] gives them; choose the rows first) or
#'   `resource` and `consumer`. Links within a group are not paths and are
#'   dropped.
#' @param direction With `structure = "foodweb"`, no default: `"top_down"`
#'   (the abundance of a consumer affects that of its resource, as when
#'   grazers are released from their predators) or `"bottom_up"` (the resource
#'   affects its consumer).
#' @param lag With `structure = "foodweb"`: 0 (default) for paths between
#'   values of the same sample, or a positive whole number for paths from the
#'   value of the cause that many samples earlier (a lag of [sem_data()], such
#'   as `phytoplankton_lag1`) to the current value of its effect.
#' @param autoregressive With `lag` above 0, no default: `TRUE` to add the
#'   path from the lag of each response to its current value (the persistence
#'   of a group from one sample to the next, without which the delayed paths
#'   between groups also carry it), or `FALSE`. The lags in the model are
#'   responses (the stressors can affect them) and their residuals covary,
#'   since they were measured together in the earlier sample.
#' @param direct With `structure = "foodweb"`: `NULL` (default: every
#'   exogenous variable affects every response) or a data frame with the
#'   columns `from` (exogenous variables; the name of a categorical stressor
#'   stands for its indicators) and `to` (responses): the direct effects of the
#'   stressors and covariates of the hypothesis.
#' @param paths `NULL` (default) or a data frame of paths to add, with the
#'   columns `from`, `to` and `type` (`"regression"` or `"covariance"`; without
#'   `type`, regressions). [amador2024_paths()] gives those of the final model
#'   of the article.
#' @param exogenous,responses `NULL` (default: the stressors, their products
#'   and the covariates, and the responses, of `data`; lags enter when a path
#'   uses them) or the names of the variables to use.
#'
#' @return An object of class `meso_sem_model`, a list with `paths` (a data
#'   frame with `from`, `to`, `type` and `origin`: `"exogenous"`,
#'   `"foodweb"`, `"autoregressive"`, `"residual"` or `"user"`), `data` (the
#'   [sem_data()] object) and `settings` (structure, direction, lag, exogenous
#'   and response variables, and the degrees of freedom of the model in a
#'   covariance-based fit).
#'
#' @details
#' The regressions must form a directed acyclic graph (no variable can affect
#' itself through other variables): `sem_model()` reports the variables of a
#' cycle so that a link can be removed. Covariances join responses only; the
#' exogenous variables keep the covariances of the data. A response without
#' any path to it and without residual covariances is taken as given, as an
#' exogenous variable (`settings$predetermined`), as lavaan does. The degrees
#' of freedom are those of a covariance-based fit with fixed exogenous
#' variables (lavaan): the number of variances and covariances of the
#' responses and of their covariances with the exogenous variables, minus the
#' number of free parameters (regressions, residual variances and
#' covariances).
#'
#' @references
#' Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
#' Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
#' fungicide azoxystrobin in two habitats representative of Mediterranean
#' coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267, 106828.
#' \doi{10.1016/j.aquatox.2023.106828}
#'
#' @seealso [fit_sem()], [group_links()], [amador2024_paths()].
#' @export
#' @examples
#' communities <- lapply(c(phytoplankton = "phytoplankton", zooplankton = "zooplankton",
#'                         macroinvertebrates = "macroinvertebrates"), function(cm) {
#'   meso_data(subset(azoxy, community == cm), mesocosm_col = "tank", time_col = "day",
#'             treatment_col = "concentration", concentration_col = "concentration",
#'             value_col = "abundance", control = "0", zero_fill = FALSE)
#' })
#' totals <- group_totals(communities, amador2024_groups, measure = "abundance")
#' lake <- unique(data.frame(mesocosm = azoxy$tank,
#'                           lake = as.numeric(azoxy$habitat == "eutrophic_lake")))
#' sd <- sem_data(totals, covariates = lake, times = c(7, 21), A = 1)
#' sem_model(sd, structure = "saturated")
#' # Top-down paths along a few trophic links
#' links <- data.frame(resource_group = c("phytoplankton", "microzooplankton", "herbivores"),
#'                     consumer_group = c("macrozooplankton", "macrozooplankton", "predators"))
#' sem_model(sd, structure = "foodweb", links = links, direction = "top_down")
#' # The same links with a delay of one sample, and the stressors only on some groups
#' sd1 <- sem_data(totals, covariates = lake, lags = list(macrozooplankton = 1,
#'                                                        predators = 1), A = 1)
#' sem_model(sd1, structure = "foodweb", links = links, direction = "top_down", lag = 1,
#'           autoregressive = TRUE,
#'           direct = data.frame(from = "concentration",
#'                               to = c("macrozooplankton", "herbivores")))
sem_model <- function(data, structure, links = NULL, direction = NULL, lag = 0,
                      autoregressive = NULL, direct = NULL, paths = NULL, exogenous = NULL,
                      responses = NULL) {
  check_meso_sem_data(data)
  if (missing(structure)) {
    abort_input(paste(
      "`structure` is missing and has no default: \"saturated\" (as Amador et al. 2024),",
      "\"foodweb\" (paths along trophic links) or \"none\" (only `paths`)."))
  }
  check_choice(structure, c("saturated", "foodweb", "none"))
  check_number(lag, lower = 0)
  if (lag != round(lag)) abort_input("`lag` must be a whole number.")
  lag <- as.integer(lag)
  if (lag > 0L && structure != "foodweb") {
    abort_input(paste("`lag` is for the food-web paths (`structure = \"foodweb\"`); write other",
                      "delayed paths in `paths`."))
  }
  if (!is.null(direct) && structure != "foodweb") {
    abort_input("`direct` is for `structure = \"foodweb\"`; with \"none\" write the paths in `paths`.")
  }
  v <- data$variables
  is_lag <- v$source == "lag"
  exogenous <- sem_select(exogenous, v$variable[v$role %in% c("exposure", "interaction",
                                                               "covariate")],
                          v$variable, "exogenous")
  responses <- sem_select(responses, v$variable[v$role == "response" & !is_lag], v$variable,
                          "responses")
  both <- intersect(exogenous, responses)
  if (length(both) > 0L) {
    abort_input(sprintf("%s cannot be both exogenous and a response.",
                        format_items(quote_items(both))))
  }
  lag_of <- function(x, l) {
    k <- match(paste(x, l), paste(v$of[is_lag], v$lag[is_lag]))
    v$variable[is_lag][k]
  }
  out <- list()
  if (structure == "foodweb") {
    if (is.null(links)) {
      abort_input("`structure = \"foodweb\"` needs `links`, the trophic links between groups.")
    }
    if (is.null(direction)) {
      abort_input(paste(
        "`direction` is missing and has no default: \"top_down\" (consumer -> resource)",
        "or \"bottom_up\" (resource -> consumer)."))
    }
    check_choice(direction, c("top_down", "bottom_up"))
    lk <- sem_links(links)
    lk <- lk[lk$resource != lk$consumer, , drop = FALSE]
    unknown <- setdiff(c(lk$resource, lk$consumer), responses)
    if (length(unknown) > 0L) {
      abort_input(sprintf(
        paste("The links join groups that are not responses of the model: %s. Keep only",
              "the rows of `links` between responses."),
        format_items(quote_items(unknown))))
    }
    cause <- if (direction == "top_down") lk$consumer else lk$resource
    effect <- if (direction == "top_down") lk$resource else lk$consumer
    if (lag > 0L) {
      if (is.null(autoregressive)) {
        abort_input(paste(
          "`autoregressive` is missing and has no default with `lag`: TRUE (each response",
          "also depends on its own earlier value) or FALSE."))
      }
      check_flag(autoregressive)
      lagged <- if (length(cause)) lag_of(cause, lag) else character()
      if (anyNA(lagged)) {
        miss <- unique(cause[is.na(lagged)])
        abort_input(sprintf(
          "The delayed paths need the lag %d of %s: add them with `lags` in sem_data().", lag,
          format_items(quote_items(miss))))
      }
      cause <- lagged
    }
    if (nrow(lk) > 0L) {
      out$foodweb <- data.frame(from = cause, to = effect, type = "regression",
                                origin = "foodweb", stringsAsFactors = FALSE)
    }
    if (lag > 0L && isTRUE(autoregressive)) {
      own <- lag_of(responses, lag)
      has <- !is.na(own)
      if (any(has)) {
        out$autoregressive <- data.frame(from = own[has], to = responses[has],
                                         type = "regression", origin = "autoregressive",
                                         stringsAsFactors = FALSE)
      }
    }
  }
  if (!is.null(paths)) {
    out$user <- sem_user_paths(paths)
  }
  # lags of responses used by the paths enter as responses
  ends <- unlist(lapply(out, function(p) c(p$from, p$to)), use.names = FALSE)
  lag_resp <- setdiff(v$variable[is_lag & v$role == "response"], exogenous)
  responses <- union(responses, intersect(lag_resp, ends))
  if (structure %in% c("saturated", "foodweb")) {
    if (length(exogenous) == 0L || length(responses) == 0L) {
      abort_input("The structure needs at least one exogenous variable and one response.")
    }
    if (is.null(direct)) {
      g <- expand.grid(from = exogenous, to = responses, stringsAsFactors = FALSE)
    } else {
      g <- sem_direct(direct, exogenous, responses, data$settings$factors)
    }
    out <- c(list(exogenous = data.frame(from = g$from, to = g$to, type = "regression",
                                         origin = "exogenous", stringsAsFactors = FALSE)),
             out)
  }
  if (structure == "saturated" && length(responses) > 1L) {
    cp <- utils::combn(responses, 2)
    out$residual <- data.frame(from = cp[1, ], to = cp[2, ], type = "covariance",
                               origin = "residual", stringsAsFactors = FALSE)
  }
  # the lags of the same earlier sample covary
  lags_in <- intersect(responses, v$variable[is_lag & v$lag %in% lag])
  if (structure == "foodweb" && lag > 0L && length(lags_in) > 1L) {
    cp <- utils::combn(lags_in, 2)
    out$lag <- data.frame(from = cp[1, ], to = cp[2, ], type = "covariance",
                          origin = "residual", stringsAsFactors = FALSE)
  }
  pth <- do.call(rbind, unname(out))
  if (is.null(pth) || nrow(pth) == 0L) {
    abort_input("The model has no path: give `paths` or choose another `structure`.")
  }
  pth <- sem_dedupe_paths(pth)
  sem_check_paths(pth, exogenous, responses)
  rownames(pth) <- NULL
  new_meso_sem_model(pth, data, list(structure = structure, direction = direction, lag = lag,
                                     autoregressive = autoregressive, exogenous = exogenous,
                                     responses = responses))
}

# Direct paths of the stressors: `direct` with the names of categorical
# stressors replaced by their indicators.
sem_direct <- function(direct, exogenous, responses, factors, call = sys.call(-1)) {
  check_data_frame(direct, arg = "direct", call = call)
  check_columns(direct, c("from", "to"), arg = "direct", call = call)
  from <- as.character(direct$from)
  to <- as.character(direct$to)
  rows <- lapply(seq_along(from), function(i) {
    f <- if (from[i] %in% names(factors)) unname(factors[[from[i]]]$variables) else from[i]
    data.frame(from = f, to = to[i], stringsAsFactors = FALSE)
  })
  g <- unique(do.call(rbind, rows))
  bad_from <- setdiff(g$from, exogenous)
  if (length(bad_from) > 0L) {
    abort_input(sprintf("Column 'from' of `direct` names %s, which %s not exogenous.",
                        format_items(quote_items(bad_from)),
                        if (length(bad_from) == 1L) "is" else "are"), call = call)
  }
  bad_to <- setdiff(g$to, responses)
  if (length(bad_to) > 0L) {
    abort_input(sprintf("Column 'to' of `direct` names %s, which %s not a response.",
                        format_items(quote_items(bad_to)),
                        if (length(bad_to) == 1L) "is" else "are"), call = call)
  }
  g
}

new_meso_sem_model <- function(paths, data, settings) {
  used <- unique(c(paths$from, paths$to))
  settings$exogenous <- intersect(settings$exogenous, used)
  settings$responses <- intersect(settings$responses, used)
  # responses with nothing pointing to them or covarying are taken as given
  explained <- unique(c(paths$to[paths$type == "regression"],
                        paths$from[paths$type == "covariance"],
                        paths$to[paths$type == "covariance"]))
  pre <- setdiff(settings$responses, explained)
  settings$predetermined <- union(settings$predetermined, pre)
  settings$responses <- setdiff(settings$responses, pre)
  settings$exogenous <- c(settings$exogenous, pre)
  settings$df <- sem_df(paths, settings$exogenous, settings$responses)
  structure(list(paths = paths, data = data, settings = settings), class = "meso_sem_model")
}

sem_select <- function(x, default, all, arg, call = sys.call(-1)) {
  if (is.null(x)) {
    return(default)
  }
  if (!is.character(x) || anyNA(x)) {
    abort_input(sprintf("`%s` must be the names of variables of `data`.", arg), call = call)
  }
  unknown <- setdiff(x, all)
  if (length(unknown) > 0L) {
    abort_input(sprintf("%s %s not a variable of `data`. Variables: %s.",
                        format_items(quote_items(unknown)),
                        if (length(unknown) == 1L) "is" else "are",
                        format_items(all, max = 30L)), call = call)
  }
  unique(x)
}

# Links as resource -> consumer pairs of groups.
sem_links <- function(links, call = sys.call(-1)) {
  check_data_frame(links, arg = "links", call = call)
  if (all(c("resource_group", "consumer_group") %in% names(links))) {
    out <- data.frame(resource = as.character(links$resource_group),
                      consumer = as.character(links$consumer_group), stringsAsFactors = FALSE)
  } else if (all(c("resource", "consumer") %in% names(links))) {
    out <- data.frame(resource = as.character(links$resource),
                      consumer = as.character(links$consumer), stringsAsFactors = FALSE)
  } else {
    abort_input(paste("`links` needs the columns 'resource_group' and 'consumer_group'",
                      "(or 'resource' and 'consumer')."), call = call)
  }
  if (anyNA(out)) {
    abort_input("`links` has missing groups.", call = call)
  }
  unique(out)
}

sem_user_paths <- function(paths, call = sys.call(-1)) {
  check_data_frame(paths, arg = "paths", call = call)
  check_columns(paths, c("from", "to"), arg = "paths", call = call)
  type <- if ("type" %in% names(paths)) as.character(paths$type) else
    rep("regression", nrow(paths))
  bad <- !type %in% c("regression", "covariance")
  if (any(bad)) {
    abort_input(sprintf(
      "Column 'type' of `paths` must be \"regression\" or \"covariance\" (%s).",
      format_rows(which(bad))), call = call)
  }
  out <- data.frame(from = as.character(paths$from), to = as.character(paths$to), type = type,
                    origin = "user", stringsAsFactors = FALSE)
  if (anyNA(out$from) || anyNA(out$to)) {
    abort_input("`paths` has missing variable names.", call = call)
  }
  out
}

# Drop repeated paths (covariances are unordered pairs); the first is kept.
sem_dedupe_paths <- function(p) {
  a <- ifelse(p$type == "covariance", pmin(p$from, p$to), p$from)
  b <- ifelse(p$type == "covariance", pmax(p$from, p$to), p$to)
  p[!duplicated(paste(p$type, a, b, sep = "\u001f")), , drop = FALSE]
}

sem_check_paths <- function(p, exogenous, responses, call = sys.call(-1)) {
  vars <- c(exogenous, responses)
  unknown <- setdiff(c(p$from, p$to), vars)
  if (length(unknown) > 0L) {
    abort_input(sprintf("The paths name %s, which %s not among the variables of the model (%s).",
                        format_items(quote_items(unknown)),
                        if (length(unknown) == 1L) "is" else "are",
                        format_items(vars, max = 30L)), call = call)
  }
  self <- p$from == p$to
  if (any(self)) {
    abort_input(sprintf("A path cannot join a variable with itself (%s).",
                        format_items(unique(p$from[self]))), call = call)
  }
  reg <- p[p$type == "regression", ]
  to_ex <- intersect(reg$to, exogenous)
  if (length(to_ex) > 0L) {
    abort_input(sprintf("The exogenous variable %s cannot be the response of a regression.",
                        format_items(quote_items(to_ex))), call = call)
  }
  cv <- p[p$type == "covariance", ]
  cv_ex <- intersect(c(cv$from, cv$to), exogenous)
  if (length(cv_ex) > 0L) {
    abort_input(sprintf(
      "Residual covariances join responses only; %s %s exogenous.",
      format_items(quote_items(cv_ex)), if (length(cv_ex) == 1L) "is" else "are"), call = call)
  }
  cyc <- sem_cycle(reg$from, reg$to)
  if (length(cyc) > 0L) {
    abort_input(sprintf(
      paste("The regressions form a cycle (%s): a structural model must be acyclic.",
            "Remove one of these paths (for example a trophic link)."),
      paste(c(cyc, cyc[1]), collapse = " -> ")), call = call)
  }
  invisible(p)
}

# Variables of a directed cycle, or character(0) if the graph is acyclic.
sem_cycle <- function(from, to) {
  nodes <- unique(c(from, to))
  state <- stats::setNames(rep(0L, length(nodes)), nodes)
  stack <- character()
  found <- character()
  visit <- function(n) {
    state[n] <<- 1L
    stack <<- c(stack, n)
    for (m in to[from == n]) {
      if (length(found)) return(invisible())
      if (state[m] == 1L) {
        found <<- stack[match(m, stack):length(stack)]
        return(invisible())
      }
      if (state[m] == 0L) visit(m)
    }
    stack <<- stack[-length(stack)]
    state[n] <<- 2L
  }
  for (n in nodes) {
    if (length(found)) break
    if (state[n] == 0L) visit(n)
  }
  found
}

# Variables in topological order (causes before effects).
sem_topo_order <- function(vars, from, to) {
  out <- character()
  rest <- vars
  while (length(rest)) {
    free <- rest[!rest %in% to[from %in% rest]]
    if (!length(free)) abort_internal("cycle in a model that passed sem_check_paths()")
    out <- c(out, free)
    rest <- setdiff(rest, free)
  }
  out
}

# Degrees of freedom of a covariance-based fit with fixed exogenous variables.
sem_df <- function(p, exogenous, responses) {
  py <- length(responses)
  px <- length(exogenous)
  moments <- py * (py + 1) / 2 + py * px
  params <- sum(p$type == "regression") + py + sum(p$type == "covariance")
  as.integer(moments - params)
}

check_meso_sem_model <- function(x, arg = arg_name(substitute(x)), call = sys.call(-1)) {
  force(arg)
  if (!inherits(x, "meso_sem_model")) {
    abort_input(sprintf("`%s` must be the result of sem_model(), not %s.", arg,
                        describe_value(x)), call = call)
  }
  invisible(x)
}

#' @export
print.meso_sem_model <- function(x, ...) {
  s <- x$settings
  p <- x$paths
  cat("<meso_sem_model>\n")
  cat(sprintf("Structure: %s%s\n", s$structure,
              if (identical(s$structure, "foodweb")) {
                paste0(" (", s$direction, if (isTRUE(s$lag > 0L)) {
                  paste0(", lag ", s$lag, if (isTRUE(s$autoregressive)) ", autoregressive")
                }, ")")
              } else ""))
  cat(sprintf("Exogenous: %s\n", paste(s$exogenous, collapse = ", ")))
  cat(sprintf("Responses (%d): %s\n", length(s$responses), paste(s$responses, collapse = ", ")))
  cat(sprintf("Paths: %d regressions (%s), %d residual covariances\n",
              sum(p$type == "regression"),
              paste(sprintf("%d %s", as.vector(table(p$origin[p$type == "regression"])),
                            names(table(p$origin[p$type == "regression"]))), collapse = ", "),
              sum(p$type == "covariance")))
  if (length(s$predetermined)) {
    cat(sprintf("Taken as given (no path to them): %s\n", paste(s$predetermined, collapse = ", ")))
  }
  cat(sprintf("Degrees of freedom (covariance-based fit): %d\n", s$df))
  invisible(x)
}

#' Paths of the final structural equation model of Amador et al. (2024)
#'
#' `amador2024_paths()` gives the paths of the final model of the article: the
#' regressions kept after removing those that were not significant from the
#' saturated model, and the residual covariances of the model that was fitted.
#' Use them with [sem_model()] (`structure = "none"`) and [fit_sem()]
#' (`engine = "lavaan"`) to reproduce it.
#'
#' @param exposure Name of the exposure variable (default `"concentration"`,
#'   the nominal concentration in µg/L, in linear scale as in the article).
#' @param habitat Name of the habitat variable (default `"lake"`: 1 for the
#'   eutrophic lake, 0 for the water spring).
#'
#' @return A data frame with the columns `from`, `to` and `type`: 9
#'   regressions (macrozooplankton, detritivores, decomposition and periphyton
#'   on the exposure and the habitat, and herbivores on the exposure) and 26
#'   residual covariances. The variables are the groups of
#'   [amador2024_groups] and the endpoints of [azoxy_functions].
#'
#' @details
#' The model was reconstructed from the script and the table of the analysis
#' of the article: with the counts of [azoxy] and the endpoints of
#' [azoxy_functions] on days 7 and 21, transformed with \eqn{\ln(x + 1)}, it
#' gives \eqn{\chi^2} = 27.44 with 19 degrees of freedom (27.43 with the
#' unrounded counts of the article), p = 0.095, and the standardized
#' coefficients of its Figure 7. The script wrote 20 covariances; lavaan added
#' by default those among the variables with a regression (6 more), which are
#' written here. The final model kept the regression of periphyton on the
#' exposure (p = 0.051 in the saturated model) and left out that of
#' microzooplankton (p = 0.030), so [prune_sem()] does not give it.
#'
#' @references
#' Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
#' Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
#' fungicide azoxystrobin in two habitats representative of Mediterranean
#' coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267, 106828.
#' \doi{10.1016/j.aquatox.2023.106828}
#'
#' @seealso [sem_model()], [fit_sem()].
#' @export
#' @examples
#' p <- amador2024_paths()
#' table(p$type)
#' p[p$type == "regression", ]
amador2024_paths <- function(exposure = "concentration", habitat = "lake") {
  check_string(exposure)
  check_string(habitat)
  reg <- data.frame(
    from = c(exposure, habitat, exposure, exposure, habitat, exposure, habitat, exposure,
             habitat),
    to = c("macrozooplankton", "macrozooplankton", "herbivores", "detritivores",
           "detritivores", "decomposition", "decomposition", "periphyton", "periphyton"),
    type = "regression", stringsAsFactors = FALSE)
  cov <- matrix(c(
    "macrozooplankton", "herbivores", "macrozooplankton", "detritivores",
    "macrozooplankton", "decomposition", "macrozooplankton", "periphyton",
    "herbivores", "detritivores", "herbivores", "decomposition", "herbivores", "periphyton",
    "detritivores", "decomposition", "detritivores", "periphyton", "decomposition", "periphyton",
    "detritivores", "microzooplankton", "detritivores", "predators",
    "detritivores", "phytoplankton", "herbivores", "predators",
    "herbivores", "microzooplankton", "herbivores", "phytoplankton",
    "predators", "macrozooplankton", "predators", "microzooplankton",
    "predators", "phytoplankton", "macrozooplankton", "phytoplankton",
    "macrozooplankton", "microzooplankton", "microzooplankton", "phytoplankton",
    "macrophytes", "periphyton", "macrophytes", "phytoplankton",
    "macrophytes", "herbivores", "periphyton", "phytoplankton"), ncol = 2, byrow = TRUE)
  rbind(reg, data.frame(from = cov[, 1], to = cov[, 2], type = "covariance",
                        stringsAsFactors = FALSE))
}
