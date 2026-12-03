# Effects of combinations of stressors and comparison of models -------------------

#' Effects of combinations of stressors
#'
#' `sem_scenarios()` gives the effect on each response of changing the
#' stressors (and covariates) from a reference, such as the control, to the
#' values of a scenario, such as "insecticide and heatwave": the sum of the
#' effects of all the variables that change, products included, split into
#' direct and indirect effects and, with interactions, into the part of the
#' stressors themselves and that of their products. With a model without
#' products, it is the sum of the effects of the stressors; with products, it
#' gives the effect of a stressor at each level of another (conditional
#' effects) and the departure from the sum of separate effects. With responses
#' of other families ([fit_sem()], `family`), the effects are simulated (see
#' *Generalized models*).
#'
#' @param fit A [fit_sem()] result (of one model, or multigroup: then the
#'   effects in each group, with a column `group`).
#' @param scenarios A data frame with one row per scenario, an optional column
#'   `scenario` with its name, and the values of some stressors or covariates
#'   as they were given to [sem_data()] (`settings$terms`): numbers, or levels
#'   of a categorical one (such as `"heatwave"`). The others keep their values
#'   of `reference`.
#' @param reference `NULL` (default: 0 for numeric stressors and covariates,
#'   the first level for categorical ones, as in [sem_data()]) or a data frame
#'   with one row and the values of some of them.
#' @param to `NULL` (default: every response that the changes reach) or the
#'   names of the responses.
#' @param n_draws Number of Monte Carlo draws of the coefficients (default
#'   `NULL`: 10000, or 1000 with responses of other families, whose effects
#'   are simulated).
#' @param level Level of the confidence intervals (default 0.95).
#' @param seed Seed of the draws (default 1; `NULL` uses the current random
#'   stream). The random stream of the session is restored afterwards.
#' @param random With responses of other families and random intercepts
#'   (`repeated = "random"` in [fit_sem()]), no default: `"marginal"` (the
#'   expected values average over mesocosms: the random intercepts of the
#'   simulated samples are drawn from their normal distribution) or
#'   `"conditional"` (a mesocosm whose random intercepts are 0). Otherwise
#'   not used.
#' @param n_sim With responses of other families: the number of simulated
#'   samples (default 1000; the rows of the data are repeated until there are
#'   at least that many). Otherwise not used.
#'
#' @return A data frame with one row per scenario, response and type of
#'   effect, and the columns `scenario`, `to`, `effect` (`"direct"`,
#'   `"indirect"`, `"total"` and, when a product of stressors changes,
#'   `"main"` (the part of the total effect from the stressors themselves) and
#'   `"interaction"` (the part from their products), which add up to the
#'   total), `estimate` (change of the response on the scale of the data),
#'   `lower`, `upper`, `std_estimate`, `std_lower`, `std_upper` (in standard
#'   deviations of the response), `level`, `interval`, `method` and
#'   `uncertainty`. With responses of other families, `estimate` is the change
#'   of the expected value of the response, and the columns `ratio`,
#'   `ratio_lower` and `ratio_upper` give it as a ratio (`NA` for Gaussian
#'   responses); `method` is `"g_computation"`. The attribute `changes` has
#'   the change of each exogenous variable in each scenario; with responses of
#'   other families, the attribute `expected` has the expected value of each
#'   response in the reference and in each scenario.
#'
#' @details
#' With \eqn{\Delta x_j} the change of the exogenous variable \eqn{j}
#' (stressors, indicators of categorical stressors, products and covariates)
#' between the reference and the scenario, and \eqn{T_{yj}} its total effect
#' on the response \eqn{y} (the sum over all the paths from \eqn{j} to
#' \eqn{y} of the products of their coefficients; Bollen 1987), the effect of
#' the scenario is \eqn{\sum_j T_{yj} \Delta x_j}; the direct and indirect
#' effects use the direct coefficients and the rest. A product of stressors
#' changes by the product of their values: in a factorial design with
#' indicators, it changes only in the scenario with both, so the effect of a
#' stressor in the presence of another (a conditional effect, Preacher et al.
#' 2007) is a scenario with both minus a scenario with the other alone (give
#' the latter as `reference`). The intervals are Monte Carlo intervals, as in
#' [sem_effects()].
#'
#' On the scale of the data, the part `"interaction"` is the departure from
#' the sum of the separate effects; with responses transformed with
#' \eqn{\ln(A x + 1)}, a sum on that scale is a product on the scale of the
#' counts, so it is the departure from multiplicative effects (Schäfer and
#' Piggott 2018).
#'
#' @section Generalized models:
#' With responses of other families, the expected value of a response is not
#' linear in its causes, so the effects depend on the levels of the variables
#' and are not products of coefficients. They are simulated with the
#' structural equations of the fit (the parametric g-formula; Robins 1986), as
#' Imai et al. (2010) do for mediation with non-linear models. Each simulated
#' sample is a row of the data with the stressors and covariates of the
#' scenario (covariates that neither `scenarios` nor `reference` give keep
#' their observed values, so the effects average over them, for example over
#' sampling days); its responses are computed in the order of the paths: the
#' expected value of each from its causes, and, for a response that causes
#' others, a value drawn from its distribution (with its dispersion), which
#' its effects use. The total effect compares the mean expected value of a
#' response in the scenario with that in the reference; the direct effect
#' changes the stressors of the response but gives its causes their values in
#' the reference (the natural direct effect of Pearl 2001), and the indirect
#' effect is the rest. As differences they add up to the total and as ratios
#' they multiply to it; the logarithm of a ratio is a change on the log
#' scale, close in meaning to an effect in a linear model of
#' \eqn{\ln(A x + 1)}. The part `"interaction"` compares the scenario with
#' the same scenario whose products of stressors keep their values in the
#' reference.
#'
#' With random intercepts, `random` chooses between the expected values over
#' mesocosms (population-averaged) and those of a mesocosm with an average
#' intercept (subject-specific; Zeger et al. 1988): with a log link the ratios
#' are the same and the differences are not. The same uniform numbers serve
#' every scenario and every draw of the coefficients, so the Monte Carlo
#' error of the simulation shifts all of them alike and the intervals show
#' the uncertainty of the coefficients (fixed effects; the dispersions and
#' the variances of the random intercepts are taken as known). Residual
#' covariances are not simulated: the responses of a sample are drawn
#' independently given their causes.
#'
#' @references
#' Bollen KA (1987). Total, direct, and indirect effects in structural
#' equation models. *Sociological Methodology* 17, 37–69. \doi{10.2307/271028}
#'
#' Imai K, Keele L, Tingley D (2010). A general approach to causal mediation
#' analysis. *Psychological Methods* 15(4), 309–334. \doi{10.1037/a0020761}
#'
#' Pearl J (2001). Direct and indirect effects. In *Proceedings of the
#' Seventeenth Conference on Uncertainty in Artificial Intelligence*,
#' 411–420. Morgan Kaufmann, San Francisco. \doi{10.48550/arXiv.1301.2300}
#'
#' Preacher KJ, Rucker DD, Hayes AF (2007). Addressing moderated mediation
#' hypotheses: theory, methods, and prescriptions. *Multivariate Behavioral
#' Research* 42, 185–227. \doi{10.1080/00273170701341316}
#'
#' Robins J (1986). A new approach to causal inference in mortality studies
#' with a sustained exposure period: application to control of the healthy
#' worker survivor effect. *Mathematical Modelling* 7, 1393–1512.
#' \doi{10.1016/0270-0255(86)90088-6}
#'
#' Schäfer RB, Piggott JJ (2018). Advancing understanding and prediction in
#' multiple stressor research through a mechanistic basis for null models.
#' *Global Change Biology* 24, 1817–1826. \doi{10.1111/gcb.14073}
#'
#' Zeger SL, Liang KY, Albert PS (1988). Models for longitudinal data: a
#' generalized estimating equation approach. *Biometrics* 44(4), 1049–1060.
#' \doi{10.2307/2531734}
#'
#' @seealso [sem_data()] (`interactions`), [sem_effects()].
#' @export
#' @examplesIf requireNamespace("lavaan", quietly = TRUE)
#' comm <- c(phytoplankton = "phytoplankton", zooplankton = "zooplankton")
#' data_list <- lapply(comm, function(cm) {
#'   meso_data(subset(multistress, community == cm), treatment_col = "treatment",
#'             control = "C", zero_fill = FALSE)
#' })
#' rules <- list(phytoplankton = rule_community("phytoplankton"),
#'               zooplankton = rule_size(0.005, c("microzooplankton", "macrozooplankton")))
#' groups <- assign_groups(multistress_traits, rules)
#' totals <- group_totals(data_list, groups, measure = "abundance")
#' stressors <- unique(multistress[c("treatment", "insecticide", "temperature")])
#' sd <- sem_data(totals, exposure = stressors, interactions = TRUE, times = 21, A = 1)
#' links <- data.frame(resource = c("phytoplankton", "microzooplankton"),
#'                     consumer = "macrozooplankton")
#' fit <- fit_sem(sem_model(sd, structure = "foodweb", links = links,
#'                          direction = "top_down"), engine = "lavaan")
#' sc <- data.frame(scenario = c("insecticide", "heatwave", "both"),
#'                  insecticide = c(1, 0, 1),
#'                  temperature = c("ambient", "heatwave", "heatwave"))
#' e <- sem_scenarios(fit, sc, to = "macrozooplankton", n_draws = 2000)
#' e[, c("scenario", "effect", "estimate", "lower", "upper")]
#' # The insecticide under heatwaves: both minus heatwave alone
#' sem_scenarios(fit, sc[3, ], reference = sc[2, -1], to = "macrozooplankton",
#'               n_draws = 2000)[, c("effect", "estimate", "lower", "upper")]
sem_scenarios <- function(fit, scenarios, reference = NULL, to = NULL, n_draws = NULL,
                          level = 0.95, seed = 1, random = NULL, n_sim = 1000) {
  if (inherits(fit, "meso_sem_multigroup")) {
    res <- lapply(names(fit$fits), function(g) {
      sem_scenarios(fit$fits[[g]], scenarios = scenarios, reference = reference, to = to,
                    n_draws = n_draws, level = level, seed = seed, random = random,
                    n_sim = n_sim)
    })
    out <- do.call(rbind, lapply(seq_along(res), function(i) {
      data.frame(group = names(fit$fits)[i], res[[i]], stringsAsFactors = FALSE)
    }))
    attr(out, "n_draws") <- attr(res[[1]], "n_draws")
    return(out)
  }
  check_meso_sem(fit)
  linear <- sem_is_linear(fit)
  if (is.null(n_draws)) n_draws <- if (linear) 10000 else 1000
  check_number(n_draws, lower = 100)
  check_number(level, lower = 0, upper = 1, include_lower = FALSE, include_upper = FALSE)
  check_number(seed, allow_null = TRUE)
  st <- fit$model$settings
  ds <- fit$model$data
  exo <- st$exogenous
  resp <- st$responses
  vars <- c(exo, resp)
  terms <- ds$settings$terms
  factors <- ds$settings$factors
  check_data_frame(scenarios, allow_empty = FALSE)
  sc_names <- if ("scenario" %in% names(scenarios)) as.character(scenarios$scenario) else
    as.character(seq_len(nrow(scenarios)))
  if (anyNA(sc_names) || anyDuplicated(sc_names)) {
    abort_input("Column 'scenario' of `scenarios` must have a different name for each row.")
  }
  sc <- scenarios[setdiff(names(scenarios), "scenario")]
  sem_check_terms(sc, terms, "scenarios")
  if (!is.null(reference)) {
    check_data_frame(reference)
    if (nrow(reference) != 1L) abort_input("`reference` must have one row.")
    sem_check_terms(reference, terms, "reference")
  }
  vinfo <- ds$variables
  values <- function(row) sem_term_values(row, terms, factors, vinfo, exo)
  ref <- values(reference)
  changes <- t(vapply(seq_len(nrow(sc)), function(i) values(sc[i, , drop = FALSE]) - ref,
                      numeric(length(exo))))
  changes <- matrix(changes, nrow = nrow(sc), dimnames = list(sc_names, exo))
  is_prod <- exo %in% vinfo$variable[vinfo$source == "product"]

  co <- fit$coefficients[fit$coefficients$type == "regression", ]
  if (nrow(co) == 0L) abort_input("The model has no regression: there are no effects.")
  idx_to <- match(co$to, vars)
  idx_from <- match(co$from, vars)
  p <- length(vars)
  # paths that exist (any length, direct, through other variables), to keep
  # only the effects that the model allows
  A <- matrix(0, p, p)
  A[cbind(idx_to, idx_from)] <- 1
  R_all <- solve(diag(p) - A) - diag(p)
  ri <- match(resp, vars)
  reach <- list(all = R_all[ri, seq_along(exo), drop = FALSE] > 0.5,
                direct = A[ri, seq_along(exo), drop = FALSE] > 0.5,
                indirect = (R_all - A)[ri, seq_along(exo), drop = FALSE] > 0.5)
  if (!is.null(to)) {
    to <- sem_select(to, NULL, resp, "to")
  } else {
    to <- resp
  }
  possible_of <- function(dx, y) {
    r <- match(y, resp)
    ch <- dx != 0
    possible <- c(direct = any(ch & reach$direct[r, ]),
                  indirect = any(ch & reach$indirect[r, ]),
                  total = any(ch & reach$all[r, ]),
                  main = any(ch & !is_prod & reach$all[r, ]),
                  interaction = any(ch & is_prod & reach$all[r, ]))
    if (!possible[["interaction"]]) possible[["main"]] <- FALSE
    possible
  }
  if (!linear) {
    check_number(n_sim, lower = 100)
    out <- sem_gcomp(fit, sc, sc_names, reference, changes, is_prod, to, possible_of,
                     n_draws = n_draws, level = level, seed = seed, random = random,
                     n_sim = as.integer(ceiling(n_sim)))
    attr(out, "changes") <- data.frame(scenario = sc_names, changes, check.names = FALSE,
                                       row.names = NULL)
    return(out)
  }
  coef_names <- paste0(co$to, "~", co$from)
  b_hat <- stats::setNames(co$estimate, coef_names)
  V <- fit$vcov[coef_names, coef_names, drop = FALSE]
  draws <- sem_mvn_draws(b_hat, V, n_draws, seed)
  ty <- match(to, vars)
  te <- seq_along(exo)
  effects_of <- function(b) {
    B <- matrix(0, p, p)
    B[cbind(idx_to, idx_from)] <- b
    Tm <- solve(diag(p) - B) - diag(p)
    list(T = Tm[ty, te, drop = FALSE], D = B[ty, te, drop = FALSE])
  }
  hat <- effects_of(b_hat)
  # total (T) and direct (D) effects of every draw: arrays draw x response x exogenous
  n_to <- length(ty)
  n_ex <- length(te)
  Tarr <- array(0, c(n_draws, n_to, n_ex))
  Darr <- array(0, c(n_draws, n_to, n_ex))
  for (i in seq_len(n_draws)) {
    e <- effects_of(draws[i, ])
    Tarr[i, , ] <- e$T
    Darr[i, , ] <- e$D
  }
  combine <- function(arr, w) matrix(matrix(arr, n_draws * n_to, n_ex) %*% w, n_draws, n_to)
  probs <- c((1 - level) / 2, 1 - (1 - level) / 2)
  sds <- fit$sds
  rows <- list()
  for (s in seq_len(nrow(changes))) {
    dx <- changes[s, ]
    dmain <- ifelse(is_prod, 0, dx)
    dint <- ifelse(is_prod, dx, 0)
    sim_t <- combine(Tarr, dx)
    sim_d <- combine(Darr, dx)
    kinds <- list(direct = list(est = hat$D %*% dx, sim = sim_d),
                  indirect = list(est = (hat$T - hat$D) %*% dx, sim = sim_t - sim_d),
                  total = list(est = hat$T %*% dx, sim = sim_t))
    if (any(dint != 0)) {
      kinds$main <- list(est = hat$T %*% dmain, sim = combine(Tarr, dmain))
      kinds$interaction <- list(est = hat$T %*% dint, sim = combine(Tarr, dint))
    }
    for (j in seq_along(to)) {
      y <- to[j]
      possible <- possible_of(dx, y)
      if (!possible[["total"]]) next
      for (k in intersect(names(kinds), names(possible)[possible])) {
        est <- kinds[[k]]$est[j]
        q <- stats::quantile(kinds[[k]]$sim[, j], probs, names = FALSE)
        rows[[length(rows) + 1L]] <- data.frame(
          scenario = sc_names[s], to = y, effect = k, estimate = est, lower = q[1],
          upper = q[2], std_estimate = est / sds[[y]], std_lower = q[1] / sds[[y]],
          std_upper = q[2] / sds[[y]], stringsAsFactors = FALSE)
      }
    }
  }
  if (!length(rows)) {
    abort_input("No scenario changes a variable with a path to the responses.")
  }
  out <- do.call(rbind, rows)
  out$level <- level
  out$interval <- "confidence"
  out$method <- "monte_carlo"
  out$uncertainty <- "parameter"
  rownames(out) <- NULL
  attr(out, "changes") <- data.frame(scenario = sc_names, changes, check.names = FALSE,
                                     row.names = NULL)
  attr(out, "n_draws") <- n_draws
  attr(out, "seed") <- seed
  out
}

# Is every response of the fit Gaussian (a linear model)?
sem_is_linear <- function(fit) {
  f <- fit$settings$family
  is.null(f) || all(f == "gaussian")
}

# The columns of a table of scenarios must be stressors or covariates.
sem_check_terms <- function(x, terms, arg, call = sys.call(-1)) {
  unknown <- setdiff(names(x), terms$name)
  if (length(unknown) > 0L) {
    abort_input(sprintf(
      "%s of `%s` %s not a stressor or covariate of the data. They are: %s.",
      format_items(quote_items(unknown)), arg, if (length(unknown) == 1L) "is" else "are",
      format_items(quote_items(terms$name), max = Inf)), call = call)
  }
  invisible(x)
}

# Values of the exogenous variables for one row of stressors (missing ones at
# 0 or their first level). Products multiply their parts; other variables
# (lags, responses taken as given) do not change.
sem_term_values <- function(row, terms, factors, vinfo, exo, call = sys.call(-1)) {
  val <- stats::setNames(rep(0, nrow(vinfo)), vinfo$variable)
  for (i in seq_len(nrow(terms))) {
    nm <- terms$name[i]
    given <- !is.null(row) && nm %in% names(row)
    if (terms$type[i] == "numeric") {
      x <- if (given) row[[nm]][1] else 0
      if (!is.numeric(x) || length(x) != 1L || !is.finite(x)) {
        abort_input(sprintf("The value of '%s' must be a number.", nm), call = call)
      }
      val[nm] <- x
    } else {
      f <- factors[[nm]]
      lev <- if (given) as.character(row[[nm]][1]) else f$reference
      if (!lev %in% f$levels) {
        abort_input(sprintf("'%s' is not a level of '%s' (levels: %s).", lev, nm,
                            format_items(quote_items(f$levels), max = Inf)), call = call)
      }
      val[unname(f$variables)] <- 0
      if (lev != f$reference) val[f$variables[[lev]]] <- 1
    }
  }
  pr <- vinfo[vinfo$source == "product", ]
  for (i in seq_len(nrow(pr))) {
    val[pr$variable[i]] <- prod(val[strsplit(pr$of[i], ":", fixed = TRUE)[[1]]])
  }
  out <- val[exo]
  out[is.na(out)] <- 0
  out
}

#' Compare structural equation models
#'
#' `compare_sem()` puts the measures of fit of several models of the same
#' variables and samples side by side, with their differences in AIC and
#' Akaike weights: for example a model with top-down paths against one with
#' bottom-up paths, or a hypothesis against its reversed causality.
#'
#' @param ... [fit_sem()] results of one group each, named (the names are
#'   those of the models) or not, or a single list of them. They must have the
#'   same engine, the same treatment of repeated samples, the same variables
#'   with the same families and the same rows.
#'
#' @return A data frame with one row per model: `model`, `engine`, `n`, the
#'   measures of fit of the engine (see [fit_sem()]), `delta_aic` (AIC minus
#'   the smallest AIC) and `weight` (the Akaike weight,
#'   \eqn{\exp(-\Delta/2)} divided by its sum).
#'
#' @details
#' AIC compares models fitted to the same data: with lavaan, the likelihood
#' of the variables of the model; with piecewiseSEM, the AIC of Shipley and
#' Douma (2020). Models with different variables are not comparable. A
#' difference in AIC below about 2 does not favour either model (Burnham and
#' Anderson 2002), and the weights are relative to the models compared.
#'
#' @references
#' Burnham KP, Anderson DR (2002). *Model Selection and Multimodel Inference:
#' A Practical Information-Theoretic Approach*, 2nd edition. Springer, New
#' York. \doi{10.1007/b97636}
#'
#' Shipley B, Douma JC (2020). Generalized AIC and chi-squared statistics for
#' path models consistent with directed acyclic graphs. *Ecology* 101(3),
#' e02960. \doi{10.1002/ecy.2960}
#'
#' @seealso [fit_sem()], [sem_model()].
#' @export
#' @examplesIf requireNamespace("lavaan", quietly = TRUE)
#' communities <- lapply(c(phytoplankton = "phytoplankton", zooplankton = "zooplankton",
#'                         macroinvertebrates = "macroinvertebrates"), function(cm) {
#'   meso_data(subset(azoxy, community == cm), mesocosm_col = "tank", time_col = "day",
#'             treatment_col = "concentration", concentration_col = "concentration",
#'             value_col = "abundance", control = "0", zero_fill = FALSE)
#' })
#' totals <- group_totals(communities, amador2024_groups, measure = "abundance")
#' sd <- sem_data(totals, times = 7, A = 1)
#' links <- data.frame(resource_group = c("phytoplankton", "herbivores"),
#'                     consumer_group = c("macrozooplankton", "predators"))
#' top <- fit_sem(sem_model(sd, structure = "foodweb", links = links, direction = "top_down"),
#'                engine = "lavaan")
#' bottom <- fit_sem(sem_model(sd, structure = "foodweb", links = links,
#'                             direction = "bottom_up"), engine = "lavaan")
#' compare_sem(top_down = top, bottom_up = bottom)
compare_sem <- function(...) {
  fits <- list(...)
  nm <- names(fits)
  if (length(fits) == 1L && is.list(fits[[1]]) && !inherits(fits[[1]], "meso_sem") &&
      !inherits(fits[[1]], "meso_sem_multigroup")) {
    fits <- fits[[1]]
    nm <- names(fits)
  }
  if (length(fits) < 2L) abort_input("`compare_sem()` needs two or more models.")
  if (is.null(nm)) nm <- rep("", length(fits))
  nm[!nzchar(nm)] <- paste0("model", which(!nzchar(nm)))
  if (anyDuplicated(nm)) abort_input("The models must have different names.")
  for (i in seq_along(fits)) check_meso_sem(fits[[i]], arg = nm[i])
  eng <- unique(vapply(fits, `[[`, character(1), "engine"))
  if (length(eng) > 1L) abort_input("The models must have the same engine.")
  rep <- unique(vapply(fits, function(f) f$settings$repeated, character(1)))
  if (length(rep) > 1L) {
    abort_input("The models must treat the repeated samples in the same way (`repeated`).")
  }
  vset <- vapply(fits, function(f) {
    paste(sort(c(f$model$settings$exogenous, f$model$settings$responses)), collapse = "\u001f")
  }, character(1))
  if (length(unique(vset)) > 1L) {
    abort_input(paste("The models must have the same variables: AIC does not compare models",
                      "of different variables."))
  }
  fset <- vapply(fits, function(f) {
    fam <- f$settings$family
    if (is.null(fam)) return("")
    fam <- fam[order(names(fam))]
    paste(names(fam), fam, sep = "=", collapse = "\u001f")
  }, character(1))
  if (length(unique(fset)) > 1L) {
    abort_input(paste("The models must give each response the same family: AIC does not",
                      "compare likelihoods of different distributions."))
  }
  rset <- vapply(fits, function(f) {
    paste(sort(paste(f$data$mesocosm, format_time_key(f$data$time))), collapse = "\u001f")
  }, character(1))
  if (length(unique(rset)) > 1L) {
    abort_input("The models must be fitted to the same rows (samples).")
  }
  keep <- if (eng == "lavaan") {
    c("chisq", "df", "p_value", "cfi", "tli", "rmsea", "srmr", "aic", "bic")
  } else {
    c("fisher_c", "fisher_df", "fisher_p", "chisq", "df", "p_value", "aic")
  }
  tab <- do.call(rbind, lapply(fits, function(f) as.data.frame(as.list(f$fit[keep]))))
  out <- data.frame(model = nm, engine = eng,
                    n = vapply(fits, function(f) f$settings$n, integer(1)), tab,
                    stringsAsFactors = FALSE)
  out$delta_aic <- out$aic - min(out$aic)
  w <- exp(-out$delta_aic / 2)
  out$weight <- w / sum(w)
  rownames(out) <- NULL
  out
}
