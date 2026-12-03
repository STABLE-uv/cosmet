# Fitting structural equation models ---------------------------------------------

#' Fit a structural equation model
#'
#' `fit_sem()` fits the paths of [sem_model()] to the data of [sem_data()],
#' with 'lavaan' (covariance-based, global estimation, the method of Amador et
#' al. 2024) or 'piecewiseSEM' (one regression per response, local estimation,
#' which allows a random effect of the mesocosm for repeated samples and
#' responses that are not normal, such as counts or proportions).
#'
#' @param model The result of [sem_model()].
#' @param engine No default: `"lavaan"` or `"piecewiseSEM"`.
#' @param repeated How to treat several samples of the same mesocosm (for
#'   example days 7 and 21). Needed when the data have them, no default:
#'   * `"ignore"`: every row is independent, as in Amador et al. (2024). The
#'     samples of a mesocosm are not independent, so the standard errors and
#'     the tests are too optimistic;
#'   * `"cluster"` (lavaan): standard errors and test statistic robust to the
#'     dependence within mesocosms (estimator MLR with `cluster = "mesocosm"`).
#'     With fewer mesocosms than parameters, the robust covariance matrix of
#'     the estimates is singular (lavaan warns that it is not positive
#'     definite) and the robust standard errors are only approximate;
#'   * `"random"` (piecewiseSEM): a random intercept for each mesocosm in
#'     every regression (`nlme::lme()`).
#' @param alpha Significance level for the column `significant` and the plots
#'   (default 0.05).
#' @param group `NULL` (default: one model for all the samples) or the column
#'   that splits the samples for a multigroup fit: the column of `by` of
#'   [sem_data()] (for example the habitat or the period of the experiment),
#'   `"time"` or `"treatment"`. The model is fitted to each group, and each
#'   regression is compared between groups (see *Multigroup models*).
#' @param family `NULL` (default: every response is Gaussian, as in a linear
#'   model) or, with `engine = "piecewiseSEM"`, the family of some responses:
#'   a named character vector or list (names: responses; values:
#'   `"gaussian"`, `"poisson"` or `"negative_binomial"` for counts, `"gamma"`
#'   for positive values such as densities, `"beta"` for proportions between 0
#'   and 1, or `"binomial"` for presence and absence). The responses not named
#'   are Gaussian, and the lags of a response take its family. A response of
#'   another family must be on its original scale (`NA` in `A` of
#'   [sem_data()]). See *Generalized models*.
#'
#' @return An object of class `meso_sem`, a list with
#'   * `coefficients`: one row per path, with `from`, `to`, `type`,
#'     `estimate` (unstandardized, in the units of the data; for responses of
#'     other families, on the scale of their link), `std_error`,
#'     `statistic`, `p_value`, `std_estimate` (standardized; for covariances,
#'     the residual correlation) and `significant`;
#'   * `r2`: R² of each response (`r2`; with random effects, `r2` is the
#'     marginal R² and `r2_conditional` the conditional one);
#'   * `fit`: the measures of fit (see Details);
#'   * `dsep`: with piecewiseSEM, the tests of the independence claims;
#'   * `vcov`: covariance matrix of the regression coefficients;
#'   * `sds`: the standard deviations of the variables used for the
#'     standardized coefficients, and `sd_y`: those of the responses (on the
#'     scale of the link for responses of other families);
#'   * `equations`: with piecewiseSEM, the structural equation of each
#'     response (coefficients with the intercept and their covariance matrix,
#'     family, dispersion and standard deviation of the random intercept),
#'     used by [sem_scenarios()];
#'   * `model`, `data` (the rows used), `engine`, `object` (the fit of the
#'     engine, to go on with lavaan or piecewiseSEM), `settings` (with
#'     `family`, the family of each response) and `diagnostics`.
#'
#' @details
#' **lavaan.** The model is fitted by maximum likelihood with exactly the
#' paths of `model` (fixed exogenous variables, `fixed.x = TRUE`, and
#' `auto.cov.y = FALSE`: lavaan otherwise adds covariances among the
#' responses). Each variable is divided by its standard deviation before the
#' fit, and the estimates, standard errors and covariances are returned to the
#' original scale: variables of very different scales keep some versions of
#' lavaan from converging, and the scaling changes neither the fit nor the
#' standardized coefficients. `fit` has \eqn{\chi^2}, its degrees of freedom
#' and p-value, CFI, TLI, RMSEA (with its 90 % interval), SRMR, the GFI and
#' AGFI of LISREL (the indices reported by Amador et al. 2024; lavaan 0.7
#' calls the former `gfi_lisrel`), AIC and BIC; with `repeated = "cluster"`,
#' the scaled \eqn{\chi^2} and the robust CFI, TLI and RMSEA (and no GFI or
#' AGFI). The
#' standardized coefficients are those of lavaan (`std.all`).
#'
#' **piecewiseSEM.** Each response is regressed on the variables with a path
#' to it, with `stats::lm()` or, with `repeated = "random"`, `nlme::lme()`
#' with a random intercept for each mesocosm, fitted by maximum likelihood.
#' Residual covariances are correlated errors (`%~~%` of piecewiseSEM);
#' every response needs at least one regression. `fit` has Fisher's C of the
#' tests of directed separation (Shipley 2009), the \eqn{\chi^2} of the
#' log-likelihoods of the model and of the saturated model (Shipley and Douma
#' 2020), with their degrees of freedom and p-values, and AIC. The
#' standardized coefficients are scaled by the standard deviations of the
#' data (`standardize = "scale"`).
#'
#' Rows with an unknown value in a variable of the model are left out
#' (`diagnostics$dropped`).
#'
#' @section Generalized models:
#' With `family`, each response of another family is a generalized linear
#' model, or a generalized linear mixed model with `repeated = "random"`,
#' fitted by maximum likelihood with `glmmTMB::glmmTMB()` (Brooks et al.
#' 2017): with a log link for `"poisson"`, `"negative_binomial"` (variance
#' \eqn{\mu + \mu^2/\theta}) and `"gamma"`, and a logit link for `"beta"` and
#' `"binomial"`. Its coefficients are on the scale of the link: with a log
#' link, one unit more of the cause multiplies the expected value of the
#' response by \eqn{e^{\beta}}. A response of another family that causes others
#' enters their regressions with its values (the counts themselves, for
#' example), as any other variable.
#'
#' The standardized coefficients of these responses use a standard deviation
#' on the scale of the link, as piecewiseSEM does for the families it
#' standardizes (Grace et al. 2018): the observed-empirical one (the standard
#' deviation of the linear predictor divided by the correlation between the
#' observed and the fitted values; Menard 2011) and, for `"binomial"`, the
#' latent-theoretical one (with the variance \eqn{\pi^2/3} of the logistic
#' distribution). They describe the paths (for example in [plot_sem()]); the effects
#' of the stressors through responses of other families are simulated by
#' [sem_scenarios()], since products of coefficients are not effects when the
#' links are not linear.
#'
#' With links that are not linear, the test of an independence claim between
#' two responses depends on which of them is the response of the test: both
#' tests are done and the smaller p-value is kept (`conserve = TRUE` of
#' piecewiseSEM), so that the model is not judged better than either test
#' allows. The \eqn{\chi^2} of Shipley and Douma (2020), whose saturated model
#' depends on the same choice, is then not given (`NA`); Fisher's C and AIC
#' are. The R² of these responses are those of piecewiseSEM (from
#' `performance::r2()`: with random intercepts, the marginal and conditional
#' R² of Nakagawa et al. 2017), and `NA` when they cannot be computed.
#'
#' @section Multigroup models:
#' With `group`, the same paths are fitted to the samples of each group, and
#' the result (class `meso_sem_multigroup`) has `fits`, the [fit_sem()] result
#' of each group (for [sem_effects()], [sem_scenarios()] or [plot_sem()]);
#' `coefficients`, those of all the groups with a column `group`;
#' `differences`, a Wald test of the equality of each regression coefficient
#' between the groups (the groups are independent samples, so the covariance
#' of the differences comes from the standard errors of each group), with
#' `statistic`, `df` (number of groups minus 1) and `p_value`; and, with
#' lavaan, `test`: the likelihood-ratio test of the model with all the
#' regression coefficients equal between groups against the model with them
#' free (`group.equal = "regressions"` of lavaan; scaled with
#' `repeated = "cluster"`). With many paths and few samples per group, the
#' tests have little power: a path that does not differ significantly is not
#' shown to be equal.
#'
#' @references
#' Rosseel Y (2012). lavaan: An R package for structural equation modeling.
#' *Journal of Statistical Software* 48(2), 1–36. \doi{10.18637/jss.v048.i02}
#'
#' Lefcheck JS (2016). piecewiseSEM: Piecewise structural equation modelling
#' in R for ecology, evolution, and systematics. *Methods in Ecology and
#' Evolution* 7, 573–579. \doi{10.1111/2041-210X.12512}
#'
#' Shipley B (2009). Confirmatory path analysis in a generalized multilevel
#' context. *Ecology* 90, 363–368. \doi{10.1890/08-1034.1}
#'
#' Shipley B, Douma JC (2020). Generalized AIC and chi-squared statistics for
#' path models consistent with directed acyclic graphs. *Ecology* 101(3),
#' e02960. \doi{10.1002/ecy.2960}
#'
#' Brooks ME, Kristensen K, van Benthem KJ, Magnusson A, Berg CW, Nielsen A,
#' Skaug HJ, Mächler M, Bolker BM (2017). glmmTMB balances speed and
#' flexibility among packages for zero-inflated generalized linear mixed
#' modeling. *The R Journal* 9(2), 378–400. \doi{10.32614/RJ-2017-066}
#'
#' Menard S (2011). Standards for standardized logistic regression
#' coefficients. *Social Forces* 89(4), 1409–1428. \doi{10.1093/sf/89.4.1409}
#'
#' Grace JB, Johnson DJ, Lefcheck JS, Byrnes JEK (2018). Quantifying relative
#' importance: computing standardized effects in models with binary outcomes.
#' *Ecosphere* 9(6), e02283. \doi{10.1002/ecs2.2283}
#'
#' Nakagawa S, Johnson PCD, Schielzeth H (2017). The coefficient of
#' determination R² and intra-class correlation coefficient from generalized
#' linear mixed-effects models revisited and expanded. *Journal of the Royal
#' Society Interface* 14, 20170213. \doi{10.1098/rsif.2017.0213}
#'
#' Kline RB (2023). *Principles and Practice of Structural Equation
#' Modeling*, 5th edition. Guilford Press, New York. ISBN 9781462551910.
#'
#' Amador P, Vega C, Navarro Pacheco NI, Moratalla-López J, Palacios J,
#' Crettaz Minaglia MC, López I, Díaz M, Rico A (2024). Effects of the
#' fungicide azoxystrobin in two habitats representative of Mediterranean
#' coastal wetlands: a mesocosm experiment. *Aquatic Toxicology* 267, 106828.
#' \doi{10.1016/j.aquatox.2023.106828}
#'
#' @seealso [sem_model()], [prune_sem()], [sem_effects()], [sem_scenarios()],
#'   [compare_sem()], [plot_sem()].
#' @export
#' @examplesIf requireNamespace("lavaan", quietly = TRUE)
#' communities <- lapply(c(phytoplankton = "phytoplankton", zooplankton = "zooplankton",
#'                         macroinvertebrates = "macroinvertebrates"), function(cm) {
#'   meso_data(subset(azoxy, community == cm), mesocosm_col = "tank", time_col = "day",
#'             treatment_col = "concentration", concentration_col = "concentration",
#'             value_col = "abundance", control = "0", zero_fill = FALSE)
#' })
#' totals <- group_totals(communities, amador2024_groups, measure = "abundance")
#' functions <- meso_data(azoxy_functions, mesocosm_col = "tank", time_col = "day",
#'                        treatment_col = "concentration",
#'                        concentration_col = "concentration", taxon_col = "endpoint",
#'                        control = "0", zero_fill = FALSE)
#' lake <- unique(data.frame(mesocosm = azoxy$tank,
#'                           lake = as.numeric(azoxy$habitat == "eutrophic_lake")))
#' sd <- sem_data(list(totals, functions), covariates = lake, times = c(7, 21), A = 1)
#' # The final model of Amador et al. (2024)
#' fit <- fit_sem(sem_model(sd, structure = "none", paths = amador2024_paths()),
#'                engine = "lavaan", repeated = "ignore")
#' fit
#' summary(fit)
#'
#' # The same model in each habitat, compared
#' habitat <- unique(data.frame(mesocosm = azoxy$tank, habitat = azoxy$habitat))
#' sdh <- sem_data(list(totals, functions), by = habitat, times = c(7, 21), A = 1)
#' links <- data.frame(resource_group = "phytoplankton", consumer_group = "macrozooplankton")
#' mh <- sem_model(sdh, structure = "foodweb", links = links, direction = "top_down",
#'                 responses = c("phytoplankton", "macrozooplankton", "decomposition"))
#' fh <- fit_sem(mh, engine = "lavaan", repeated = "ignore", group = "habitat")
#' fh
#' fh$differences
fit_sem <- function(model, engine, repeated = NULL, alpha = 0.05, group = NULL,
                    family = NULL) {
  check_meso_sem_model(model)
  if (missing(engine)) {
    abort_input(paste(
      "`engine` is missing and has no default: \"lavaan\" (covariance-based, as Amador et",
      "al. 2024) or \"piecewiseSEM\" (local estimation, with random effects)."))
  }
  check_choice(engine, c("lavaan", "piecewiseSEM"))
  check_number(alpha, lower = 0, upper = 1, include_lower = FALSE, include_upper = FALSE)
  family <- sem_family_spec(family, model, engine)
  if (!is.null(group)) {
    return(sem_fit_multigroup(model, engine, repeated, alpha, group, family))
  }
  sem_fit_one(model, engine, repeated, alpha, family)
}

# One model on the rows of model$data$data.
sem_fit_one <- function(model, engine, repeated, alpha, family, call = sys.call(-1)) {
  vars <- c(model$settings$exogenous, model$settings$responses)
  d <- model$data$data
  ok <- stats::complete.cases(d[vars])
  dropped <- d[!ok, c("mesocosm", "time"), drop = FALSE]
  d <- d[ok, c("mesocosm", "time", vars), drop = FALSE]
  rownames(d) <- NULL
  if (nrow(d) < 3L) {
    abort_input("Fewer than 3 complete rows: the model cannot be fitted.")
  }
  sem_check_family_values(d, family)
  sds <- vapply(d[vars], stats::sd, numeric(1))
  const <- names(sds)[!is.finite(sds) | sds == 0]
  if (length(const) > 0L) {
    abort_input(sprintf("%s %s constant in the rows used: it cannot be in the model.",
                        format_items(quote_items(const)),
                        if (length(const) == 1L) "is" else "are"))
  }
  has_repeats <- anyDuplicated(d$mesocosm) > 0L
  if (has_repeats && is.null(repeated)) {
    abort_input(paste(
      "Some mesocosms have more than one row (several sampling times): say how to treat",
      "them with `repeated`: \"ignore\" (independent rows, as Amador et al. 2024),",
      "\"cluster\" (robust standard errors by mesocosm, lavaan) or \"random\" (random",
      "intercept by mesocosm, piecewiseSEM)."))
  }
  if (is.null(repeated)) repeated <- "ignore"
  check_choice(repeated, c("ignore", "cluster", "random"))
  if (repeated == "cluster" && engine != "lavaan") {
    abort_input(paste("`repeated = \"cluster\"` needs `engine = \"lavaan\"`;",
                      "with piecewiseSEM use \"random\"."))
  }
  if (repeated == "random" && engine != "piecewiseSEM") {
    abort_input(paste("`repeated = \"random\"` needs `engine = \"piecewiseSEM\"`;",
                      "with lavaan use \"cluster\"."))
  }
  if (repeated != "ignore" && !has_repeats) {
    abort_input(sprintf("`repeated = \"%s\"` needs mesocosms with more than one row.", repeated))
  }
  res <- if (engine == "lavaan") {
    sem_fit_lavaan(model, d, repeated)
  } else {
    sem_fit_piecewise(model, d, repeated, family)
  }
  res$coefficients$significant <- !is.na(res$coefficients$p_value) &
    res$coefficients$p_value < alpha
  structure(list(
    coefficients = res$coefficients, r2 = res$r2, fit = res$fit, dsep = res$dsep,
    vcov = res$vcov, sds = res$sds, sd_y = res$sd_y, equations = res$equations, model = model,
    data = d, engine = engine, object = res$object,
    settings = list(repeated = repeated, alpha = alpha, n = nrow(d),
                    n_mesocosms = length(unique(d$mesocosm)), family = family),
    diagnostics = c(list(dropped = dropped), res$diagnostics)
  ), class = "meso_sem")
}

# Multigroup ---------------------------------------------------------------------

sem_fit_multigroup <- function(model, engine, repeated, alpha, group, family,
                               call = sys.call(-1)) {
  check_string(group)
  d <- model$data$data
  allowed <- c(model$data$settings$by, "time", "treatment")
  if (!group %in% allowed) {
    abort_input(sprintf(
      paste("`group` must be the column of `by` in sem_data()%s, \"time\" or \"treatment\",",
            "not %s."),
      if (is.null(model$data$settings$by)) " (none was given)" else
        sprintf(" ('%s')", model$data$settings$by), describe_value(group)), call = call)
  }
  g <- d[[group]]
  lev <- if (group == "time") {
    sort(unique(g))
  } else if (identical(group, model$data$settings$by)) {
    intersect(model$data$settings$by_levels, unique(as.character(g)))
  } else {
    unique(as.character(g))
  }
  if (length(lev) < 2L) {
    abort_input(sprintf("`group` ('%s') has a single value in the data.", group), call = call)
  }
  fits <- lapply(lev, function(l) {
    m <- model
    m$data$data <- d[!is.na(g) & as.character(g) == as.character(l), , drop = FALSE]
    withCallingHandlers(
      sem_fit_one(m, engine, repeated, alpha, family),
      cosmet_error_input = function(e) {
        abort_input(sprintf("In the group %s = %s: %s", group, format(l), conditionMessage(e)),
                    call = call)
      })
  })
  names(fits) <- as.character(lev)
  coefs <- do.call(rbind, lapply(names(fits), function(l) {
    data.frame(group = l, fits[[l]]$coefficients, stringsAsFactors = FALSE)
  }))
  rownames(coefs) <- NULL
  reg <- model$paths[model$paths$type == "regression", c("from", "to")]
  diffs <- do.call(rbind, lapply(seq_len(nrow(reg)), function(i) {
    b <- vapply(fits, function(f) {
      co <- f$coefficients
      co$estimate[co$type == "regression" & co$from == reg$from[i] & co$to == reg$to[i]]
    }, numeric(1))
    se <- vapply(fits, function(f) {
      co <- f$coefficients
      co$std_error[co$type == "regression" & co$from == reg$from[i] & co$to == reg$to[i]]
    }, numeric(1))
    w <- sem_wald_equal(b, se)
    data.frame(from = reg$from[i], to = reg$to[i], statistic = w[["statistic"]],
               df = w[["df"]], p_value = w[["p_value"]], stringsAsFactors = FALSE)
  }))
  diffs$significant <- !is.na(diffs$p_value) & diffs$p_value < alpha
  test <- if (engine == "lavaan") {
    sem_lavaan_equal_test(model, fits, group, call = call)
  } else {
    NULL
  }
  rep <- fits[[1]]$settings$repeated
  structure(list(
    fits = fits, coefficients = coefs, differences = diffs, test = test, model = model,
    engine = engine,
    settings = list(group = group, levels = as.character(lev), repeated = rep, alpha = alpha,
                    n = vapply(fits, function(f) f$settings$n, integer(1)), family = family)
  ), class = "meso_sem_multigroup")
}

# Wald test of the equality of independent estimates.
sem_wald_equal <- function(b, se) {
  if (anyNA(b) || anyNA(se) || any(se <= 0)) {
    return(c(statistic = NA_real_, df = length(b) - 1, p_value = NA_real_))
  }
  k <- length(b)
  C <- cbind(-1, diag(k - 1L))
  dv <- C %*% b
  W <- as.numeric(t(dv) %*% solve(C %*% diag(se^2, k) %*% t(C), dv))
  c(statistic = W, df = k - 1, p_value = stats::pchisq(W, k - 1, lower.tail = FALSE))
}

# Likelihood-ratio test of equal regression coefficients between groups (lavaan).
sem_lavaan_equal_test <- function(model, fits, group, call = sys.call(-1)) {
  d <- do.call(rbind, lapply(names(fits), function(l) {
    x <- fits[[l]]$data
    x[[".group"]] <- l
    x
  }))
  vars <- c(model$settings$exogenous, model$settings$responses)
  s <- vapply(d[vars], stats::sd, numeric(1))
  for (v in vars) d[[v]] <- d[[v]] / s[[v]]
  repeated <- fits[[1]]$settings$repeated
  args <- list(model = sem_syntax(model$paths), data = d, group = ".group",
               group.label = names(fits), fixed.x = TRUE, auto.cov.y = FALSE,
               estimator = if (repeated == "cluster") "MLR" else "ML")
  if (repeated == "cluster") args$cluster <- "mesocosm"
  warns <- character()
  quiet <- function(expr) {
    withCallingHandlers(expr,
                        message = function(m) invokeRestart("muffleMessage"),
                        warning = function(w) {
                          warns <<- c(warns, conditionMessage(w))
                          invokeRestart("muffleWarning")
                        })
  }
  free <- quiet(do.call(lavaan::sem, args))
  equal <- quiet(do.call(lavaan::sem, c(args, list(group.equal = "regressions"))))
  if (!lavaan::lavInspect(free, "converged") || !lavaan::lavInspect(equal, "converged")) {
    warning(warningCondition("lavaan did not converge in the test of equal regressions.",
                             class = "cosmet_warning_engine"))
    return(NULL)
  }
  lt <- quiet(lavaan::lavTestLRT(free, equal))
  for (w in unique(warns)) {
    warning(warningCondition(paste("lavaan:", w), class = "cosmet_warning_engine"))
  }
  c(chisq = unname(lt[["Chisq diff"]][2]), df = unname(lt[["Df diff"]][2]),
    p_value = unname(lt[["Pr(>Chisq)"]][2]))
}

#' @export
print.meso_sem_multigroup <- function(x, digits = 3, ...) {
  s <- x$settings
  cat(sprintf("<meso_sem_multigroup> %s, groups by %s: %s; repeated samples: %s\n", x$engine,
              s$group, paste(sprintf("%s (%d rows)", s$levels, s$n), collapse = ", "),
              s$repeated))
  for (l in s$levels) cat(sprintf("  %s: %s\n", l, sem_fit_line(x$fits[[l]], digits)))
  if (!is.null(x$test)) {
    cat(sprintf("Equal regressions in all groups: chi-squared = %s, df = %d, p = %s\n",
                formatC(x$test[["chisq"]], digits = digits, format = "f"),
                as.integer(x$test[["df"]]),
                formatC(x$test[["p_value"]], digits = digits, format = "f")))
  }
  dd <- x$differences
  sig <- dd[dd$significant, ]
  cat(sprintf("Regressions that differ between groups (p < %s): %s\n", format(s$alpha),
              if (nrow(sig)) paste(sprintf("%s -> %s (p = %s)", sig$from, sig$to,
                                           formatC(sig$p_value, digits = 3, format = "f")),
                                   collapse = "; ") else "none"))
  invisible(x)
}

# lavaan -------------------------------------------------------------------------

sem_syntax <- function(paths) {
  reg <- paths[paths$type == "regression", ]
  cv <- paths[paths$type == "covariance", ]
  lines <- character()
  for (y in unique(reg$to)) {
    lines <- c(lines, paste(y, "~", paste(reg$from[reg$to == y], collapse = " + ")))
  }
  if (nrow(cv) > 0L) lines <- c(lines, paste(cv$from, "~~", cv$to))
  paste(lines, collapse = "\n")
}

sem_fit_lavaan <- function(model, d, repeated) {
  check_installed("lavaan", "fit structural equation models with engine = \"lavaan\"")
  p <- model$paths
  vars <- c(model$settings$exogenous, model$settings$responses)
  s <- vapply(d[vars], stats::sd, numeric(1))
  ds <- d
  for (v in vars) ds[[v]] <- d[[v]] / s[[v]]
  args <- list(model = sem_syntax(p), data = ds, fixed.x = TRUE, auto.cov.y = FALSE,
               estimator = if (repeated == "cluster") "MLR" else "ML")
  if (repeated == "cluster") args$cluster <- "mesocosm"
  notes <- character()
  warns <- character()
  f <- withCallingHandlers(
    do.call(lavaan::sem, args),
    message = function(m) {
      notes <<- c(notes, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  if (!lavaan::lavInspect(f, "converged")) {
    abort_input(paste("lavaan did not converge:", paste(warns, collapse = " ")))
  }
  for (w in warns) warning(warningCondition(paste("lavaan:", w), class = "cosmet_warning_engine"))
  pe <- lavaan::parameterEstimates(f, standardized = TRUE, remove.nonfree = TRUE)
  pe <- pe[pe$op %in% c("~", "~~") & pe$lhs != pe$rhs, ]
  reg <- pe$op == "~"
  from <- ifelse(reg, pe$rhs, pe$lhs)
  to <- ifelse(reg, pe$lhs, pe$rhs)
  factor_orig <- ifelse(reg, s[to] / s[from], s[from] * s[to])
  coefs <- data.frame(from = from, to = to, type = ifelse(reg, "regression", "covariance"),
                      estimate = pe$est * factor_orig, std_error = pe$se * factor_orig,
                      statistic = pe$z, p_value = pe$pvalue, std_estimate = pe$std.all,
                      stringsAsFactors = FALSE)
  coefs <- sem_order_coefs(coefs, p)
  # Covariance matrix of the regression coefficients, original scale
  V <- lavaan::lavInspect(f, "vcov")
  rc <- coefs[coefs$type == "regression", ]
  nm <- paste0(rc$to, "~", rc$from)
  V <- V[nm, nm, drop = FALSE]
  D <- s[rc$to] / s[rc$from]
  V <- V * outer(D, D)
  dimnames(V) <- list(nm, nm)
  # Standard deviations of lavaan's standardization (model-implied), original scale
  imp <- lavaan::lavInspect(f, "implied")$cov
  sds <- sqrt(diag(imp))[vars] * s[vars]
  r2 <- lavaan::lavInspect(f, "r2")
  r2 <- data.frame(variable = names(r2), r2 = unname(r2), r2_conditional = NA_real_,
                   stringsAsFactors = FALSE)
  list(coefficients = coefs, r2 = r2, fit = sem_lavaan_fit(f, repeated), dsep = NULL,
       vcov = V, sds = sds, sd_y = sds[model$settings$responses], equations = NULL, object = f,
       diagnostics = list(engine_messages = unique(notes), engine_warnings = unique(warns)))
}

sem_lavaan_fit <- function(f, repeated) {
  fm <- lavaan::fitMeasures(f)
  get <- function(x) if (x %in% names(fm)) unname(fm[[x]]) else NA_real_
  gfi <- if ("gfi_lisrel" %in% names(fm)) get("gfi_lisrel") else get("gfi")
  agfi <- if ("agfi_lisrel" %in% names(fm)) get("agfi_lisrel") else get("agfi")
  if (repeated == "cluster") {
    # GFI and AGFI have no robust version: not given
    out <- c(chisq = get("chisq.scaled"), df = get("df"), p_value = get("pvalue.scaled"),
             scaling_factor = get("chisq.scaling.factor"), cfi = get("cfi.robust"),
             tli = get("tli.robust"), rmsea = get("rmsea.robust"),
             rmsea_lower = get("rmsea.ci.lower.robust"),
             rmsea_upper = get("rmsea.ci.upper.robust"), srmr = get("srmr"),
             gfi = NA_real_, agfi = NA_real_, aic = get("aic"), bic = get("bic"))
  } else {
    out <- c(chisq = get("chisq"), df = get("df"), p_value = get("pvalue"), cfi = get("cfi"),
             tli = get("tli"), rmsea = get("rmsea"), rmsea_lower = get("rmsea.ci.lower"),
             rmsea_upper = get("rmsea.ci.upper"), srmr = get("srmr"), gfi = gfi, agfi = agfi,
             aic = get("aic"), bic = get("bic"))
  }
  out
}

# Coefficients in the order of the paths of the model.
sem_order_coefs <- function(coefs, paths) {
  a <- ifelse(coefs$type == "covariance", pmin(coefs$from, coefs$to), coefs$from)
  b <- ifelse(coefs$type == "covariance", pmax(coefs$from, coefs$to), coefs$to)
  pa <- ifelse(paths$type == "covariance", pmin(paths$from, paths$to), paths$from)
  pb <- ifelse(paths$type == "covariance", pmax(paths$from, paths$to), paths$to)
  k <- match(paste(paths$type, pa, pb), paste(coefs$type, a, b))
  if (anyNA(k)) abort_internal("a path of the model has no coefficient")
  out <- coefs[k, ]
  out$from <- paths$from
  out$to <- paths$to
  rownames(out) <- NULL
  out
}

# piecewiseSEM ------------------------------------------------------------------

sem_fit_piecewise <- function(model, d, repeated, family) {
  nong <- names(family)[family != "gaussian"]
  pkgs <- c("piecewiseSEM", if (repeated == "random") "nlme", if (length(nong)) "glmmTMB")
  check_installed(pkgs, "fit structural equation models with engine = \"piecewiseSEM\"")
  if (length(nong) && utils::packageVersion("piecewiseSEM") < "2.3.0") {
    abort_input(paste(
      "Responses of families other than \"gaussian\" need piecewiseSEM 2.3.0 or later,",
      "which handles models of glmmTMB. Update it with install.packages(\"piecewiseSEM\")."))
  }
  p <- model$paths
  reg <- p[p$type == "regression", ]
  cv <- p[p$type == "covariance", ]
  resp <- model$settings$responses
  no_reg <- setdiff(resp, reg$to)
  if (length(no_reg) > 0L) {
    abort_input(sprintf(
      paste("With piecewiseSEM every response needs at least one regression; %s %s none.",
            "Add a path or use engine = \"lavaan\"."),
      format_items(quote_items(no_reg)), if (length(no_reg) == 1L) "has" else "have"))
  }
  vars <- c(model$settings$exogenous, resp)
  order <- sem_topo_order(vars, reg$from, reg$to)
  ys <- order[order %in% resp]
  warns <- character()
  quiet <- function(expr) {
    withCallingHandlers(
      {
        out <- NULL
        utils::capture.output(out <- expr)
        out
      },
      message = function(m) invokeRestart("muffleMessage"),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
  }
  # the warnings of the optimizers of glmmTMB go to diagnostics; a model that
  # did not converge is reported below
  models <- lapply(ys, function(y) {
    fit_one <- function() sem_response_model(y, reg$from[reg$to == y], d, family[[y]], repeated)
    if (family[[y]] == "gaussian") fit_one() else quiet(fit_one())
  })
  names(models) <- ys
  cerr <- lapply(seq_len(nrow(cv)), function(i) {
    structure(paste(cv$from[i], "~~", cv$to[i]), class = "formula.cerror")
  })
  # convergence of the generalized models
  for (y in intersect(ys, nong)) {
    m <- models[[y]]
    if (!isTRUE(m$sdr$pdHess) || m$fit$convergence != 0) {
      warning(warningCondition(sprintf(
        paste("The model of '%s' (family \"%s\") did not converge well (glmmTMB): its",
              "estimates and standard errors are not reliable."), y, family[[y]]),
        class = "cosmet_warning_engine"))
    }
  }
  ps <- quiet(do.call(piecewiseSEM::psem, c(unname(models), cerr, list(data = d))))
  co <- quiet(piecewiseSEM::coefs(ps, standardize = "scale"))
  # piecewiseSEM does not standardize some families: done below
  warns <- warns[!grepl("standardized coefficients not returned", warns, fixed = TRUE)]
  isc <- grepl("^~~", co$Response)
  coefs <- data.frame(
    from = ifelse(isc, sub("^~~", "", co$Response), co$Predictor),
    to = ifelse(isc, sub("^~~", "", co$Predictor), co$Response),
    type = ifelse(isc, "covariance", "regression"),
    estimate = suppressWarnings(as.numeric(co$Estimate)),
    std_error = suppressWarnings(as.numeric(co$Std.Error)),
    statistic = suppressWarnings(as.numeric(co$Crit.Value)),
    p_value = suppressWarnings(as.numeric(co$P.Value)),
    std_estimate = suppressWarnings(as.numeric(co$Std.Estimate)),
    stringsAsFactors = FALSE)
  sds <- vapply(d[vars], stats::sd, numeric(1))
  sd_y <- sds[ys]
  for (y in intersect(ys, nong)) {
    sd_y[[y]] <- sem_std_sd(models[[y]], family[[y]], d[[y]])
  }
  fixed <- function(m) {
    if (inherits(m, "glmmTMB")) glmmTMB::fixef(m)$cond else if (inherits(m, "lme")) {
      nlme::fixef(m)
    } else {
      stats::coef(m)
    }
  }
  vc <- function(m) {
    as.matrix(if (inherits(m, "glmmTMB")) stats::vcov(m)$cond else stats::vcov(m))
  }
  # Unrounded estimates and standard errors of the regressions from the models
  for (i in which(!isc)) {
    m <- models[[coefs$to[i]]]
    b <- fixed(m)
    se <- sqrt(diag(vc(m)))
    coefs$estimate[i] <- b[[coefs$from[i]]]
    coefs$std_error[i] <- se[[coefs$from[i]]]
    if (family[[coefs$to[i]]] != "gaussian") {
      coefs$std_estimate[i] <- coefs$estimate[i] * sds[[coefs$from[i]]] / sd_y[[coefs$to[i]]]
    }
  }
  coefs <- sem_order_coefs(coefs, p)
  rc <- coefs[coefs$type == "regression", ]
  nm <- paste0(rc$to, "~", rc$from)
  V <- matrix(0, length(nm), length(nm), dimnames = list(nm, nm))
  for (y in ys) {
    vy <- vc(models[[y]])
    xs <- rc$from[rc$to == y]
    V[paste0(y, "~", xs), paste0(y, "~", xs)] <- vy[xs, xs, drop = FALSE]
  }
  rs <- lapply(models, function(m) {
    tryCatch(quiet(piecewiseSEM::rsquared(m)), error = function(e) NULL)
  })
  rs <- do.call(rbind, lapply(ys, function(y) {
    r <- rs[[y]]
    get <- function(col) {
      if (is.data.frame(r) && col %in% names(r) && length(r[[col]]) == 1L) r[[col]] else NA
    }
    data.frame(Response = y, R.squared = get("R.squared"), Marginal = get("Marginal"),
               Conditional = get("Conditional"), stringsAsFactors = FALSE)
  }))
  num_col <- function(x, col) {
    if (is.null(x) || !col %in% names(x)) return(rep(NA_real_, length(ys)))
    v <- suppressWarnings(as.numeric(x[[col]]))
    v[!is.finite(v) | v < 0 | v > 1] <- NA_real_
    v
  }
  marg <- num_col(rs, "Marginal")
  r2 <- data.frame(variable = rs$Response,
                   r2 = ifelse(is.na(marg), num_col(rs, "R.squared"), marg),
                   r2_conditional = num_col(rs, "Conditional"),
                   stringsAsFactors = FALSE)
  basis <- quiet(piecewiseSEM::basisSet(ps))
  two_way <- length(basis) > 0L && anyDuplicated(names(basis)) > 0L
  ds <- if (length(nong)) {
    sem_dsep(basis, d, family, repeated, quiet)
  } else {
    quiet(piecewiseSEM::dSep(ps, conserve = TRUE, .progressBar = FALSE))
  }
  dsep <- if (is.data.frame(ds) && nrow(ds) > 0L) {
    data.frame(claim = as.character(ds$Independ.Claim), test = as.character(ds$Test.Type),
               df = suppressWarnings(as.numeric(ds$DF)),
               statistic = suppressWarnings(as.numeric(ds$Crit.Value)),
               p_value = suppressWarnings(as.numeric(ds$P.Value)), stringsAsFactors = FALSE)
  } else {
    data.frame(claim = character(), test = character(), df = numeric(), statistic = numeric(),
               p_value = numeric())
  }
  rownames(dsep) <- NULL
  # Fisher's C from the tests above, as piecewiseSEM::fisherC() computes it
  fc <- if (nrow(dsep) > 0L) {
    pv <- dsep$p_value
    if (any(pv == 0, na.rm = TRUE)) pv <- pv + 1e-20
    cstat <- -2 * sum(log(pv))
    list(Fisher.C = round(cstat, 3), df = 2 * length(pv),
         P.Value = round(1 - stats::pchisq(cstat, 2 * length(pv)), 3))
  } else {
    list(Fisher.C = NA_real_, df = 0, P.Value = NA_real_)
  }
  ll <- if (two_way) NULL else tryCatch(quiet(piecewiseSEM::LLchisq(ps)), error = function(e) NULL)
  aic <- tryCatch(quiet(stats::AIC(ps)), error = function(e) NULL)
  num <- function(x) {
    if (is.null(x) || length(x) == 0L) NA_real_ else suppressWarnings(as.numeric(x[[1]]))
  }
  fit <- c(fisher_c = num(fc$Fisher.C), fisher_df = num(fc$df), fisher_p = num(fc$P.Value),
           chisq = num(ll$Chisq), df = num(ll$df), p_value = num(ll$P.Value),
           aic = num(aic$AIC))
  equations <- lapply(ys, function(y) sem_equation(models[[y]], family[[y]], repeated))
  names(equations) <- ys
  notes <- if (two_way) {
    paste("Some independence claims were tested in both directions (links that are not",
          "linear); the chi-squared of Shipley and Douma (2020) is not given.")
  } else {
    character()
  }
  list(coefficients = coefs, r2 = r2, fit = fit, dsep = dsep, vcov = V, sds = sds, sd_y = sd_y,
       equations = equations, object = ps,
       diagnostics = list(engine_messages = notes, engine_warnings = unique(warns)))
}

# Model of one response on its causes: lm() or nlme::lme() (random intercept
# by mesocosm) for "gaussian", glmmTMB::glmmTMB() for the other families. The
# call keeps the formula and the data, so that piecewiseSEM can update the
# model anywhere.
sem_response_model <- function(y, causes, d, f, repeated) {
  rhs <- paste(causes, collapse = " + ")
  if (f != "gaussian") {
    if (repeated == "random") rhs <- paste(rhs, "+ (1 | mesocosm)")
    fo <- stats::as.formula(paste(y, "~", rhs), env = baseenv())
    cl <- call("glmmTMB", formula = fo, data = d, family = sem_family_call(f))
    cl[[1]] <- quote(glmmTMB::glmmTMB)
    return(eval(cl))
  }
  fo <- stats::as.formula(paste(y, "~", rhs), env = baseenv())
  if (repeated == "random") {
    cl <- call("lme", fixed = fo, random = ~ 1 | mesocosm, data = d, method = "ML")
    cl[[1]] <- quote(nlme::lme)
    m <- eval(cl)
    # nlme stores the call as lme.formula(), which is not found unless nlme is attached
    m$call[[1]] <- quote(nlme::lme)
    m
  } else {
    cl <- call("lm", formula = fo, data = d)
    cl[[1]] <- quote(stats::lm)
    eval(cl)
  }
}

# Tests of directed separation of a model with responses of other families,
# done as piecewiseSEM::dSep(conserve = TRUE) does them: for each claim of the
# basis set, the response of the claim is regressed on the variables it is
# conditioned on and on the other variable, with the model of that response,
# and the coefficient of the other variable is tested (z test for glmmTMB, t
# test otherwise); of the two directions of a claim, the smaller p-value is
# kept. (piecewiseSEM 2.3.0 cannot update glmmTMB models without random
# effects.)
sem_dsep <- function(basis, d, family, repeated, quiet) {
  if (!length(basis)) return(data.frame())
  key <- names(basis)
  rows <- lapply(seq_along(basis), function(i) {
    b <- basis[[i]]
    x <- b[1]
    y <- b[2]
    m <- quiet(sem_response_model(y, c(rev(b[-c(1, 2)]), x), d, family[[y]], repeated))
    tab <- if (inherits(m, "glmmTMB")) {
      ct <- summary(m)$coefficients$cond
      c(df = stats::nobs(m), stat = ct[x, "z value"], p = ct[x, "Pr(>|z|)"])
    } else if (inherits(m, "lme")) {
      ct <- summary(m)$tTable
      c(df = ct[x, "DF"], stat = ct[x, "t-value"], p = ct[x, "p-value"])
    } else {
      ct <- summary(m)$coefficients
      c(df = m$df.residual, stat = ct[x, "t value"], p = ct[x, "Pr(>|t|)"])
    }
    data.frame(Independ.Claim = paste(y, "~", x, "+ ..."), Test.Type = "coef",
               DF = unname(tab[["df"]]), Crit.Value = unname(tab[["stat"]]),
               P.Value = unname(tab[["p"]]), stringsAsFactors = FALSE)
  })
  tab <- do.call(rbind, rows)
  keep <- vapply(unique(key), function(k) {
    i <- which(key == k)
    i[which.min(tab$P.Value[i])]
  }, integer(1))
  tab <- tab[keep, , drop = FALSE]
  rownames(tab) <- NULL
  tab
}

# Methods -------------------------------------------------------------------------

check_meso_sem <- function(x, arg = arg_name(substitute(x)), call = sys.call(-1)) {
  force(arg)
  if (inherits(x, "meso_sem_multigroup")) {
    abort_input(sprintf(
      "`%s` is a multigroup fit: use the fit of one group, such as `%s$fits[[\"%s\"]]`.", arg,
      arg, x$settings$levels[1]), call = call)
  }
  if (!inherits(x, "meso_sem")) {
    abort_input(sprintf("`%s` must be the result of fit_sem(), not %s.", arg,
                        describe_value(x)), call = call)
  }
  invisible(x)
}

#' @export
print.meso_sem <- function(x, digits = 3, ...) {
  s <- x$settings
  cat(sprintf("<meso_sem> %s, %d rows (%d mesocosms), repeated samples: %s\n", x$engine, s$n,
              s$n_mesocosms, s$repeated))
  fam <- sem_family_text(s$family)
  if (length(fam)) {
    cat(sprintf("Families (others Gaussian): %s\n", fam))
  }
  cat(sem_fit_line(x, digits), "\n", sep = "")
  co <- x$coefficients
  reg <- co[co$type == "regression", ]
  cat(sprintf("Regressions (%d), standardized; * p < %s:\n", nrow(reg), format(s$alpha)))
  lab <- sprintf("  %s -> %s: %s%s", reg$from, reg$to,
                 formatC(reg$std_estimate, digits = 2, format = "f"),
                 ifelse(reg$significant, " *", ""))
  cat(lab, sep = "\n")
  cv <- co[co$type == "covariance", ]
  if (nrow(cv) > 0L) {
    sig <- cv[cv$significant, ]
    cat(sprintf("Residual covariances: %d (%d significant%s)\n", nrow(cv), nrow(sig),
                if (nrow(sig) > 0L) paste0(": ", paste(sprintf(
                  "%s ~~ %s %s", sig$from, sig$to,
                  formatC(sig$std_estimate, digits = 2, format = "f")), collapse = "; ")) else ""))
  }
  if (!is.null(x$pruning)) {
    cat(sprintf("Pruned: %d regression(s) removed with alpha = %s\n", nrow(x$pruning),
                format(x$settings$pruning_alpha)))
  }
  invisible(x)
}

sem_fit_line <- function(x, digits = 3) {
  f <- x$fit
  fmt <- function(v) formatC(v, digits = digits, format = "f")
  if (x$engine == "lavaan") {
    idx <- c(CFI = "cfi", RMSEA = "rmsea", SRMR = "srmr", GFI = "gfi", AGFI = "agfi")
    idx <- idx[!is.na(f[idx])]
    sprintf("Chi-squared%s = %s, df = %d, p = %s; %s",
            if (x$settings$repeated == "cluster") " (scaled)" else "",
            fmt(f[["chisq"]]), as.integer(f[["df"]]), fmt(f[["p_value"]]),
            paste(sprintf("%s = %s", names(idx), fmt(f[idx])), collapse = ", "))
  } else {
    chi <- if (is.na(f[["chisq"]])) {
      ""
    } else {
      sprintf("; chi-squared = %s, df = %d, p = %s", fmt(f[["chisq"]]), as.integer(f[["df"]]),
              fmt(f[["p_value"]]))
    }
    fisher <- if (is.na(f[["fisher_c"]])) {
      "Fisher's C: no independence claims (saturated model)"
    } else {
      sprintf("Fisher's C = %s, df = %d, p = %s", fmt(f[["fisher_c"]]),
              as.integer(f[["fisher_df"]]), fmt(f[["fisher_p"]]))
    }
    sprintf("%s%s; AIC = %s", fisher, chi, fmt(f[["aic"]]))
  }
}

# Families other than "gaussian", as text ("insects: negative_binomial (log)").
sem_family_text <- function(family) {
  if (is.null(family)) return(character())
  nong <- family[family != "gaussian"]
  if (!length(nong)) return(character())
  paste(sprintf("%s: %s (%s link)", names(nong), nong, sem_family_links[nong]), collapse = "; ")
}

#' Summary of a structural equation model
#'
#' @param object A [fit_sem()] result.
#' @param ... Not used.
#' @return A list (class `summary.meso_sem`) with `fit`, `coefficients` and
#'   `r2`, printed as tables.
#' @export
summary.meso_sem <- function(object, ...) {
  structure(list(engine = object$engine, settings = object$settings, fit = object$fit,
                 coefficients = object$coefficients, r2 = object$r2, dsep = object$dsep,
                 fit_line = sem_fit_line(object)),
            class = "summary.meso_sem")
}

#' @export
print.summary.meso_sem <- function(x, ...) {
  cat(sprintf("Structural equation model (%s), %d rows, repeated samples: %s\n", x$engine,
              x$settings$n, x$settings$repeated))
  fam <- sem_family_text(x$settings$family)
  if (length(fam)) {
    cat(sprintf("Families (others Gaussian): %s. Their coefficients are on the link scale.\n",
                fam))
  }
  cat("\n", x$fit_line, "\n\n", sep = "")
  co <- x$coefficients
  co$estimate <- signif(co$estimate, 4)
  co$std_error <- signif(co$std_error, 3)
  co$statistic <- round(co$statistic, 3)
  co$p_value <- signif(co$p_value, 3)
  co$std_estimate <- round(co$std_estimate, 3)
  print(co, row.names = FALSE)
  cat("\nR-squared:\n")
  r <- x$r2
  r$r2 <- round(r$r2, 3)
  r$r2_conditional <- round(r$r2_conditional, 3)
  if (all(is.na(r$r2_conditional))) r$r2_conditional <- NULL
  print(r, row.names = FALSE)
  if (!is.null(x$dsep) && nrow(x$dsep) > 0L) {
    cat("\nTests of directed separation:\n")
    dd <- x$dsep
    dd$statistic <- round(dd$statistic, 3)
    dd$p_value <- signif(dd$p_value, 3)
    print(dd, row.names = FALSE)
  }
  invisible(x)
}

# Pruning ------------------------------------------------------------------------

#' Remove paths that are not significant
#'
#' `prune_sem()` removes, one at a time, the regression with the largest
#' p-value at or above `alpha` and fits the model again, until every remaining
#' candidate is significant. This is the step from the saturated model to the
#' final model that Amador et al. (2024) describe.
#'
#' @param fit A [fit_sem()] result, usually of a saturated model
#'   (`structure = "saturated"` in [sem_model()]).
#' @param alpha Significance level (default 0.05).
#' @param candidates `"exogenous"` (default: only the regressions from the
#'   exposure and the covariates, as in the article) or `"all"` (every
#'   regression).
#'
#' @return The final [fit_sem()] result, with `pruning`: a data frame with one
#'   row per removed path (`step`, `from`, `to`, `p_value` when it was
#'   removed). Residual covariances are kept. With piecewiseSEM, the last
#'   regression of a response is not removed (every response needs one).
#'
#' @details
#' Paths chosen by their p-values in the same data that are then used to
#' judge the fit make the fit look better than it is: the final model is a
#' description of these data, not a test of a hypothesis. The final model of
#' Amador et al. (2024) does not follow this rule exactly (see
#' [amador2024_paths()]).
#'
#' @seealso [fit_sem()], [amador2024_paths()].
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
#' fit <- fit_sem(sem_model(sd, structure = "saturated"), engine = "lavaan",
#'                repeated = "ignore")
#' pruned <- prune_sem(fit)
#' pruned$pruning
#' pruned
prune_sem <- function(fit, alpha = 0.05, candidates = "exogenous") {
  check_meso_sem(fit)
  check_number(alpha, lower = 0, upper = 1, include_lower = FALSE, include_upper = FALSE)
  check_choice(candidates, c("exogenous", "all"))
  model <- fit$model
  removed <- list()
  current <- fit
  step <- 0L
  repeat {
    co <- current$coefficients
    cand <- co$type == "regression" & !is.na(co$p_value)
    if (candidates == "exogenous") cand <- cand & co$from %in% model$settings$exogenous
    if (fit$engine == "piecewiseSEM") {
      # every response keeps at least one regression
      n_reg <- table(co$to[co$type == "regression"])
      cand <- cand & n_reg[co$to] > 1L
    }
    if (!any(cand) || max(co$p_value[cand]) < alpha) break
    i <- which(cand)[which.max(co$p_value[cand])]
    step <- step + 1L
    removed[[step]] <- data.frame(step = step, from = co$from[i], to = co$to[i],
                                  p_value = co$p_value[i], stringsAsFactors = FALSE)
    p <- model$paths
    p <- p[!(p$type == "regression" & p$from == co$from[i] & p$to == co$to[i]), ]
    model <- new_meso_sem_model(p, model$data, model$settings)
    current <- fit_sem(model, engine = fit$engine, repeated = fit$settings$repeated,
                       alpha = fit$settings$alpha, family = sem_given_family(fit))
  }
  current$pruning <- if (length(removed)) do.call(rbind, removed) else
    data.frame(step = integer(), from = character(), to = character(), p_value = numeric())
  current$settings$pruning_alpha <- alpha
  current
}
