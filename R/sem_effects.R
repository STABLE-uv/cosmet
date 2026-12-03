# Direct, indirect and total effects ----------------------------------------------

#' Direct, indirect and total effects of a structural equation model
#'
#' `sem_effects()` decomposes the effect of a variable (by default, the
#' exposure and the covariates) on each response into the direct effect, the
#' effect along each indirect path and the total indirect and total effects,
#' with Monte Carlo confidence intervals.
#'
#' @param fit A [fit_sem()] result (of one model, or multigroup: then the
#'   effects of each group, with a column `group`).
#' @param from `NULL` (default: the exogenous variables of the model) or the
#'   names of the variables whose effects are wanted.
#' @param to `NULL` (default: every variable that `from` reaches) or the names
#'   of the responses.
#' @param n_draws Number of Monte Carlo draws (default 10000).
#' @param level Level of the confidence intervals (default 0.95).
#' @param seed Seed of the draws (default 1; `NULL` uses the current random
#'   stream). The random stream of the session is restored afterwards.
#'
#' @return A data frame with one row per effect, ordered by `from`, `to` and
#'   type of effect, and the columns `from`, `to`, `effect` (`"direct"`,
#'   `"path"` for each indirect path, `"indirect"` for their sum and
#'   `"total"`), `path` (the variables of the path, joined by `" -> "`),
#'   `estimate` (unstandardized: change of `to`, on the scale of the data, for
#'   one unit of `from`), `lower`, `upper`, `scale` (`"data"`, or `"link"`
#'   when `to` has a family other than Gaussian in [fit_sem()]: the change of
#'   its linear predictor, the logarithm or the logit of its expected value),
#'   `std_estimate`, `std_lower`, `std_upper` (standardized), `level`,
#'   `interval` (`"confidence"`), `method` (`"monte_carlo"`) and
#'   `uncertainty` (`"parameter"`).
#'
#' @details
#' With \eqn{B} the matrix of the regression coefficients (\eqn{B_{ij}}, the
#' effect of variable \eqn{j} on \eqn{i}), the effect along a path is the
#' product of its coefficients, the total effects are
#' \eqn{(I - B)^{-1} - I} and the indirect effects are the total minus the
#' direct ones (Bollen 1987). The intervals are percentiles of the effects
#' computed from `n_draws` vectors of coefficients drawn from a multivariate
#' normal distribution with the estimates and their covariance matrix
#' (Preacher and Selig 2012): lavaan gives the covariances of all the
#' coefficients; with piecewiseSEM the coefficients of different regressions
#' are independent. The standardized effects multiply the effects by
#' \eqn{s_x / s_y}, with the standard deviations of the standardized
#' coefficients of the engine, taken as fixed. The intervals include only the
#' uncertainty of the coefficients, not that of the choice of the model, of the
#' groups or of the masses of a biomass.
#'
#' With responses of other families ([fit_sem()], `family`), a product of
#' coefficients is an effect only when every response between `from` and `to`
#' is Gaussian: the expected linear predictor of `to` is then linear in the
#' expected values of those responses, and the effect is on the scale of its
#' link (`scale = "link"`). Paths through a response of another family are
#' refused: its expected value is not linear in its causes, so the effects
#' depend on the levels of the variables; [sem_scenarios()] simulates them.
#'
#' @references
#' Bollen KA (1987). Total, direct, and indirect effects in structural
#' equation models. *Sociological Methodology* 17, 37–69. \doi{10.2307/271028}
#'
#' Preacher KJ, Selig JP (2012). Advantages of Monte Carlo confidence
#' intervals for indirect effects. *Communication Methods and Measures* 6,
#' 77–98. \doi{10.1080/19312458.2012.679848}
#'
#' @seealso [fit_sem()].
#' @export
#' @examplesIf requireNamespace("lavaan", quietly = TRUE)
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
#' links <- data.frame(resource_group = c("phytoplankton", "microzooplankton"),
#'                     consumer_group = c("macrozooplankton", "macrozooplankton"))
#' m <- sem_model(sd, structure = "foodweb", links = links, direction = "top_down")
#' fit <- fit_sem(m, engine = "lavaan", repeated = "ignore")
#' e <- sem_effects(fit, from = "concentration", n_draws = 2000)
#' e[e$to == "phytoplankton", c("effect", "path", "std_estimate", "std_lower", "std_upper")]
sem_effects <- function(fit, from = NULL, to = NULL, n_draws = 10000, level = 0.95, seed = 1) {
  if (inherits(fit, "meso_sem_multigroup")) {
    out <- do.call(rbind, lapply(names(fit$fits), function(g) {
      data.frame(group = g, sem_effects(fit$fits[[g]], from = from, to = to, n_draws = n_draws,
                                        level = level, seed = seed), stringsAsFactors = FALSE)
    }))
    attr(out, "n_draws") <- n_draws
    attr(out, "seed") <- seed
    return(out)
  }
  check_meso_sem(fit)
  check_number(n_draws, lower = 100)
  check_number(level, lower = 0, upper = 1, include_lower = FALSE, include_upper = FALSE)
  check_number(seed, allow_null = TRUE)
  st <- fit$model$settings
  vars <- c(st$exogenous, st$responses)
  co <- fit$coefficients[fit$coefficients$type == "regression", ]
  if (nrow(co) == 0L) {
    abort_input("The model has no regression: there are no effects.")
  }
  from <- if (is.null(from)) st$exogenous else sem_select(from, NULL, vars, "from")
  order <- sem_topo_order(vars, co$from, co$to)
  # paths from each `from` (depth-first search on the regressions)
  all_paths <- list()
  for (f in from) {
    stack <- list(f)
    while (length(stack)) {
      pth <- stack[[length(stack)]]
      stack[[length(stack)]] <- NULL
      last <- pth[length(pth)]
      nxt <- co$to[co$from == last]
      for (n in nxt) {
        np <- c(pth, n)
        all_paths[[length(all_paths) + 1L]] <- np
        stack[[length(stack) + 1L]] <- np
      }
    }
  }
  if (!length(all_paths)) {
    abort_input(sprintf("No regression starts at %s.", format_items(quote_items(from))))
  }
  ends <- vapply(all_paths, function(p) p[length(p)], character(1))
  starts <- vapply(all_paths, `[`, character(1), 1L)
  if (!is.null(to)) {
    to <- sem_select(to, NULL, vars, "to")
    keep <- ends %in% to
    if (!any(keep)) {
      abort_input(sprintf("No path goes from %s to %s.", format_items(quote_items(from)),
                          format_items(quote_items(to))))
    }
    all_paths <- all_paths[keep]
    ends <- ends[keep]
    starts <- starts[keep]
  }
  # products of coefficients are effects only through Gaussian responses
  fam <- fit$settings$family
  if (is.null(fam)) fam <- stats::setNames(rep("gaussian", length(st$responses)), st$responses)
  mediators <- unique(unlist(lapply(all_paths, function(p) p[-c(1L, length(p))])))
  nonlin <- intersect(mediators, names(fam)[fam != "gaussian"])
  if (length(nonlin) > 0L) {
    abort_input(sprintf(
      paste("Effects along paths are products of coefficients only through Gaussian responses",
            "(identity link); the paths go through %s, of family %s. Use sem_scenarios(),",
            "which simulates the effects of changes of the stressors."),
      format_items(quote_items(nonlin)), format_items(quote_items(unique(fam[nonlin])))))
  }
  coef_names <- paste0(co$to, "~", co$from)
  b_hat <- stats::setNames(co$estimate, coef_names)
  V <- fit$vcov[coef_names, coef_names, drop = FALSE]
  draws <- sem_mvn_draws(b_hat, V, n_draws, seed)
  path_value <- function(p, b) {
    prod(b[paste0(p[-1L], "~", p[-length(p)])])
  }
  pairs <- unique(data.frame(from = starts, to = ends, stringsAsFactors = FALSE))
  pairs <- pairs[order(match(pairs$from, order), match(pairs$to, order)), ]
  probs <- c((1 - level) / 2, 1 - (1 - level) / 2)
  rows <- list()
  sds <- fit$sds
  sd_y <- if (is.null(fit$sd_y)) sds else fit$sd_y
  for (i in seq_len(nrow(pairs))) {
    f <- pairs$from[i]
    t <- pairs$to[i]
    ps <- all_paths[starts == f & ends == t]
    len <- vapply(ps, length, integer(1))
    ps <- ps[order(len, vapply(ps, paste, character(1), collapse = " "))]
    k <- sds[[f]] / sd_y[[t]]
    scale <- if (identical(unname(fam[t]), "gaussian") || is.na(fam[t])) "data" else "link"
    one <- function(effect, path, est, sim) {
      q <- stats::quantile(sim, probs, names = FALSE)
      data.frame(from = f, to = t, effect = effect, path = path, estimate = est,
                 lower = q[1], upper = q[2], scale = scale, std_estimate = est * k,
                 std_lower = q[1] * k, std_upper = q[2] * k, stringsAsFactors = FALSE)
    }
    sims <- lapply(ps, function(p) {
      Reduce(`*`, lapply(paste0(p[-1L], "~", p[-length(p)]), function(n) draws[, n]))
    })
    ests <- vapply(ps, path_value, numeric(1), b = b_hat)
    labels <- vapply(ps, paste, character(1), collapse = " -> ")
    direct <- vapply(ps, length, integer(1)) == 2L
    out_i <- list()
    if (any(direct)) {
      out_i[[1]] <- one("direct", labels[direct], ests[direct], sims[[which(direct)]])
    }
    if (any(!direct)) {
      for (j in which(!direct)) out_i[[length(out_i) + 1L]] <- one("path", labels[j], ests[j],
                                                                   sims[[j]])
      ind <- Reduce(`+`, sims[!direct])
      out_i[[length(out_i) + 1L]] <- one("indirect", NA_character_, sum(ests[!direct]), ind)
    }
    out_i[[length(out_i) + 1L]] <- one("total", NA_character_, sum(ests), Reduce(`+`, sims))
    rows <- c(rows, out_i)
  }
  out <- do.call(rbind, rows)
  out$level <- level
  out$interval <- "confidence"
  out$method <- "monte_carlo"
  out$uncertainty <- "parameter"
  rownames(out) <- NULL
  attr(out, "n_draws") <- n_draws
  attr(out, "seed") <- seed
  out
}

# Draws of a multivariate normal (rows), with a seed that does not disturb the
# random stream of the session (or from standard normal numbers `z`). A
# covariance matrix that is not positive definite (rounding) is handled
# through its eigenvalues.
sem_mvn_draws <- function(mu, V, n, seed, z = NULL) {
  e <- eigen((V + t(V)) / 2, symmetric = TRUE)
  L <- e$vectors %*% diag(sqrt(pmax(e$values, 0)), nrow = length(mu))
  if (is.null(z)) {
    z <- if (is.null(seed)) {
      matrix(stats::rnorm(n * length(mu)), n)
    } else {
      withr::with_seed(seed, matrix(stats::rnorm(n * length(mu)), n))
    }
  }
  out <- z %*% t(L) + matrix(mu, n, length(mu), byrow = TRUE)
  colnames(out) <- names(mu)
  out
}
