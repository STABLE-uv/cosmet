#' Degradation and transfer in a water-sediment system
#'
#' `fit_water_sediment()` fits the two-compartment model of FOCUS (2014,
#' Level P-II) to the amounts of a substance in the water and in the
#' sediment of a [meso_exposure()] object: first-order degradation in each
#' compartment and first-order transfer between them. It separates the
#' degradation in the water and in the sediment (DegT50) from the
#' disappearance from the water (which mixes degradation and transfer to the
#' sediment), gives the degradation in the whole system and the largest
#' amount in the sediment.
#'
#' @param x A `meso_exposure` object with the substance in the water and in
#'   the sediment, in the same unit of amount (for example the percentage of
#'   the applied radioactivity).
#' @param substance The substance; defaults to the applied one.
#' @param water,sediment Names of the compartments of `x` with the water (the
#'   water column) and the sediment (defaults `"water"` and `"sediment"`).
#' @param back_transfer `TRUE` (default) to fit the transfer from the
#'   sediment back to the water; `FALSE` to fix it at zero.
#' @param by,periods,level,chi2_threshold As in [fit_kinetics()].
#'
#' @details
#' After an application to the water, the amounts in the water,
#' \eqn{M_w}{Mw}, and in the sediment, \eqn{M_s}{Ms}, follow (FOCUS 2014,
#' section 10.3, Box 10-2)
#' \deqn{dM_w/dt = -k_w M_w - r_{ws} M_w + r_{sw} M_s,}{dMw/dt = -kw Mw - rws
#'   Mw + rsw Ms,}
#' \deqn{dM_s/dt = r_{ws} M_w - k_s M_s - r_{sw} M_s,}{dMs/dt = rws Mw - ks Ms -
#'   rsw Ms,}
#' with \eqn{M_w(0) = M_0}{Mw(0) = M0} and \eqn{M_s(0) = 0}{Ms(0) = 0}, where
#' \eqn{k_w}{kw} and \eqn{k_s}{ks} are the degradation rate constants and
#' \eqn{r_{ws}}{rws} and \eqn{r_{sw}}{rsw} the transfer rate constants. The
#' solution is a sum of two exponentials, with the eigenvalues of the
#' system. The parameters are estimated by least squares, with the water and
#' sediment values together and one error variance (the rate constants on the
#' log scale).
#'
#' The endpoints are the degradation half-lives in the water and in the
#' sediment, \eqn{\ln 2 / k_w}{ln 2 / kw} and \eqn{\ln 2 / k_s}{ln 2 / ks}
#' (DegT50); the DT50 and DT90 of the whole system, from
#' \eqn{M_w + M_s}{Mw + Ms}; the DT50 and DT90 of the disappearance from the
#' water, from \eqn{M_w}{Mw}; and the time and amount of the largest amount
#' in the sediment. The one-compartment fits of FOCUS Level P-I (the whole
#' system, or the water alone) are those of [fit_kinetics()] with
#' `compartment = c("water", "sediment")` or `compartment = "water"`.
#'
#' FOCUS (2014, section 10.3) accepts a Level P-II fit when the degradation
#' rates in both compartments differ from zero by the t-test (p < 0.10 in
#' water-sediment studies) and, to use the sediment DegT50, when the back
#' transfer is above zero; `t_test_p` and `p_back_transfer` report these
#' tests. The chi-square errors of the water and of the sediment count three
#' and two parameters with back transfer (\eqn{M_0}{M0}, \eqn{k_w}{kw},
#' \eqn{r_{sw}}{rsw}; \eqn{k_s}{ks}, \eqn{r_{ws}}{rws}), and two and two
#' without it (a transfer counts for the compartment it goes to, as in mkin).
#' They leave out the sediment values at the application, where the model
#' fixes the sediment at zero; zeros there are also left out of the fit, as
#' they carry no information.
#'
#' A rate constant driven to zero by the fit (a million times smaller than
#' the largest) cannot be told apart from zero with these data: its DegT50
#' is `Inf`, and `reason` says so. `max_cor`, the largest correlation between
#' the estimates of the rate constants, tells how far the data separate
#' degradation from transfer: values near 1 mean that the DegT50 in water
#' and in sediment are poorly identified even when the fit is good.
#'
#' @section Uncertainty:
#' As in [fit_kinetics()]: Wald intervals on the log scale of the rate
#' constants, and delta-method intervals for the times; parameter
#' uncertainty only. Models with back transfer are often poorly identified,
#' with very wide intervals of \eqn{r_{sw}}{rsw}.
#'
#' @return An object of class `meso_water_sediment`: a list with
#'   * `endpoints`: one row per treatment (or mesocosm) and period with the
#'     group columns, `period`, `application`, `substance`, `n_water`,
#'     `n_sediment`, `df`, `m0`, `rss`, `sigma`, `aic`, `degt50_water` (and
#'     `_lower`, `_upper`), `degt50_sediment` (and its interval),
#'     `dt50_system` (and its interval), `dt90_system`, `dist50_water` (and
#'     its interval), `dist90_water`, `t_max_sediment`, `max_sediment` (in the
#'     unit of `x`), `max_sediment_pct` (percentage of `m0`),
#'     `chi2_err_water`, `chi2_err_sediment`, `chi2_ok`, `max_cor`,
#'     `t_test_p` (largest p of \eqn{k_w}{kw} and \eqn{k_s}{ks}),
#'     `p_back_transfer`, `status` and `reason`;
#'   * `parameters`: `m0`, `k_water`, `k_sediment`, `r_water_sediment` and
#'     `r_sediment_water` with standard errors, intervals and t-tests;
#'   * `fitted`: the values used, with their fitted values;
#'   * `settings` and `diagnostics`.
#'
#' @references
#' FOCUS (2014). *Generic guidance for estimating persistence and degradation
#' kinetics from environmental fate studies on pesticides in EU registration*,
#' version 1.1 (18 December 2014), chapter 10.
#'
#' OECD (2002). *Test No. 308: Aerobic and Anaerobic Transformation in
#' Aquatic Sediment Systems*. OECD Guidelines for the Testing of Chemicals,
#' Section 3. OECD Publishing, Paris. \doi{10.1787/9789264070523-en}
#' @seealso [fit_kinetics()], [plot_kinetics()], [plot_mass_balance()].
#' @export
#' @examples
#' ws <- meso_exposure(subset(water_sediment, system == "pond"), control = NULL,
#'                     applications = 0, mesocosm_col = NULL, time_col = "day",
#'                     treatment_col = NULL, substance_col = "substance",
#'                     compartment_col = "compartment", parent = "parent",
#'                     unit = "% applied", limit_col = "limit", lod_col = "lod",
#'                     loq_col = "loq", below_limit = "focus")
#' p2 <- fit_water_sediment(ws)
#' p2
#' p2$endpoints[c("degt50_water", "degt50_sediment", "dt50_system",
#'                "dist50_water", "max_sediment")]
fit_water_sediment <- function(x, substance = NULL, water = "water", sediment = "sediment",
                               back_transfer = TRUE, by = "treatment", periods = NULL,
                               level = 0.95, chi2_threshold = 15) {
  check_meso_exposure(x)
  check_string(water)
  check_string(sediment)
  check_flag(back_transfer)
  check_choice(by, c("treatment", "mesocosm"))
  check_number(level, lower = 0, upper = 1, include_lower = FALSE, include_upper = FALSE)
  check_number(chi2_threshold, lower = 0, include_lower = FALSE)
  s <- x$settings
  if (is.null(substance)) substance <- s$parent
  check_string(substance)
  if (!substance %in% s$substances) {
    abort_input(sprintf("`substance` = %s is not in `x`, whose substances are %s.",
                        quote_items(substance), format_items(quote_items(s$substances))))
  }
  if (identical(water, sediment)) abort_input("`water` and `sediment` must differ.")
  kinetic_compartments(x, c(water, sediment))
  periods <- exposure_periods(x, periods)
  unit <- if (is.null(s$unit)) NULL else unname(s$unit[[water]])

  d <- kinetic_data(x, substance, water, periods)
  d2 <- kinetic_data(x, substance, sediment, periods)
  excluded <- rbind(attr(d, "excluded"), attr(d2, "excluded"))
  d <- rbind(d, d2)
  d$.row <- seq_len(nrow(d))
  groups <- exposure_groups(x, by)
  gkey <- if (by == "treatment") "treatment" else "mesocosm"
  sch <- x$applications
  end_rows <- list()
  par_rows <- list()
  fit_rows <- list()
  for (i in seq_len(nrow(groups))) {
    apps <- sch[sch$treatment == groups$treatment[i], , drop = FALSE]
    for (p in periods[periods <= nrow(apps)]) {
      dp <- d[d[[gkey]] == groups[[gkey]][i] & d$period == p, , drop = FALSE]
      head <- data.frame(groups[i, , drop = FALSE], period = p, application = apps$time[p],
                         substance = substance, row.names = NULL, stringsAsFactors = FALSE)
      r <- ws_group_fit(dp, water, sediment, back_transfer, level, chi2_threshold)
      end_rows[[length(end_rows) + 1L]] <- cbind(head, r$endpoint, stringsAsFactors = FALSE)
      if (!is.null(r$parameters)) {
        par_rows[[length(par_rows) + 1L]] <- cbind(head, model = "water-sediment",
                                                   r$parameters, stringsAsFactors = FALSE)
      }
      fit_rows[[length(fit_rows) + 1L]] <- cbind(
        dp[c("treatment", "concentration", "mesocosm", "period", "time", "timing", "elapsed",
             "substance", "compartment", "value", "value_status", "lower", "upper")],
        model = rep("water-sediment", nrow(dp)), fitted = r$fitted,
        stringsAsFactors = FALSE
      )
    }
  }
  bind <- function(z) {
    if (length(z) == 0L) return(NULL)
    out <- do.call(rbind, z)
    rownames(out) <- NULL
    out
  }
  settings <- list(
    substance = substance, water = water, sediment = sediment,
    compartment = c(water, sediment), back_transfer = back_transfer, by = by,
    periods = periods, level = level, chi2_threshold = chi2_threshold,
    interval = "confidence (Wald on the log scale; delta method for times)",
    uncertainty = "parameter", control = s$control, has_control = s$has_control,
    treatments = s$treatments, design = x$design, applications = sch,
    has_concentration = s$has_concentration, unit = unit, time_unit = s$time_unit,
    models = "water-sediment"
  )
  structure(list(endpoints = bind(end_rows), parameters = bind(par_rows),
                 fitted = bind(fit_rows), settings = settings,
                 diagnostics = list(excluded = excluded, n_excluded = nrow(excluded))),
            class = "meso_water_sediment")
}

# Amounts in water and sediment of the two-compartment model.
ws_curves <- function(t, m0, kw, ks, rws, rsw) {
  a <- kw + rws
  b <- ks + rsw
  disc <- sqrt(max((a - b)^2 + 4 * rws * rsw, 0))
  l1 <- (-(a + b) + disc) / 2
  l2 <- (-(a + b) - disc) / 2
  if (disc < 1e-10 * max(a + b, 1e-300)) {
    # a == b and no exchange in one direction: repeated eigenvalue
    w <- m0 * exp(-a * t)
    s <- m0 * rws * t * exp(-a * t)
    return(list(water = w, sediment = s))
  }
  w <- m0 * ((l1 + b) * exp(l1 * t) - (l2 + b) * exp(l2 * t)) / (l1 - l2)
  s <- m0 * rws * (exp(l1 * t) - exp(l2 * t)) / (l1 - l2)
  list(water = w, sediment = s, l1 = l1, l2 = l2)
}

# First time at which g(t) falls to `target`, searched on a grid and refined.
first_crossing <- function(g, target, upper) {
  grid <- c(0, exp(seq(log(upper * 1e-6), log(upper), length.out = 400L)))
  v <- vapply(grid, g, numeric(1)) - target
  j <- which(v <= 0)
  if (length(j) == 0L) return(NA_real_)
  j <- j[1L]
  if (j == 1L) return(0)
  stats::uniroot(function(t) g(t) - target, grid[c(j - 1L, j)], tol = 1e-10)$root
}

ws_group_fit <- function(dp, water, sediment, back_transfer, level, chi2_threshold) {
  is_sed <- dp$compartment == sediment
  t <- dp$elapsed
  y <- dp$value
  n <- nrow(dp)
  par_names <- c("m0", "k_water", "k_sediment", "r_water_sediment",
                 if (back_transfer) "r_sediment_water")
  trans <- stats::setNames(c("identity", rep("log", length(par_names) - 1L)), par_names)
  na_end <- function(reason) {
    nums <- c("df", "m0", "rss", "sigma", "aic", "degt50_water", "degt50_water_lower",
              "degt50_water_upper", "degt50_sediment", "degt50_sediment_lower",
              "degt50_sediment_upper", "dt50_system", "dt50_system_lower", "dt50_system_upper",
              "dt90_system", "dist50_water", "dist50_water_lower", "dist50_water_upper",
              "dist90_water", "t_max_sediment", "max_sediment", "max_sediment_pct",
              "chi2_err_water", "chi2_err_sediment", "max_cor")
    out <- data.frame(n_water = sum(!is_sed), n_sediment = sum(is_sed),
                      stringsAsFactors = FALSE)
    for (v in nums) out[[v]] <- NA_real_
    out$df <- NA_integer_
    out$chi2_ok <- NA
    out$t_test_p <- NA_real_
    out$p_back_transfer <- NA_real_
    out$status <- "not_estimable"
    out$reason <- reason
    list(endpoint = out, parameters = NULL, fitted = rep(NA_real_, n))
  }
  if (sum(!is_sed & !is.na(y)) < 3L || sum(is_sed & !is.na(y)) < 3L ||
      n <= length(par_names)) {
    return(na_end("too few values in the water or in the sediment"))
  }
  pred <- function(th) {
    p <- from_theta(th, trans)
    rsw <- if (back_transfer) p[["r_sediment_water"]] else 0
    cv <- ws_curves(t, p[["m0"]], p[["k_water"]], p[["k_sediment"]],
                    p[["r_water_sediment"]], rsw)
    ifelse(is_sed, cv$sediment, cv$water)
  }
  # Starting values: SFO of the water for the total decline from the water,
  # split between degradation and transfer; SFO of the late sediment values.
  st_w <- kinetic_starts(t[!is_sed], y[!is_sed], "SFO")[[1L]]
  kw_tot <- st_w[["k"]]
  starts <- list()
  for (fr in c(0.2, 0.5, 0.8)) for (ks in kw_tot * c(0.1, 0.5, 2)) {
    p0 <- c(m0 = st_w[["m0"]], k_water = kw_tot * (1 - fr), k_sediment = ks,
            r_water_sediment = kw_tot * fr)
    if (back_transfer) p0 <- c(p0, r_sediment_water = ks * 0.2)
    starts[[length(starts) + 1L]] <- to_theta(p0, trans)
  }
  lower <- if (any(dp$value_status == "censored")) dp$lower else NULL
  upper <- if (any(dp$value_status == "censored")) dp$upper else NULL
  # The model fixes the sediment at 0 at the application: a zero there carries
  # no information and would only add a degree of freedom.
  y_fit <- y
  y_fit[fixed_zero(is_sed, t, y, dp$value_status)] <- NA_real_
  f <- kin_optimise(pred, starts, y_fit, lower, upper)
  if (!isTRUE(f$ok)) return(na_end(f$reason))
  pars <- kin_parameters(f, trans, level)
  est <- stats::setNames(pars$estimate, pars$parameter)
  fitted <- pred(f$theta)
  rates <- c("k_water", "k_sediment", "r_water_sediment", if (back_transfer) "r_sediment_water")
  bound <- at_bound(est[rates])
  q <- if (f$censored) stats::qnorm(1 - (1 - level) / 2) else
    if (f$df > 0L) stats::qt(1 - (1 - level) / 2, f$df) else NA_real_
  curve_at <- function(th) {
    p <- from_theta(th, trans)
    rsw <- if (back_transfer) p[["r_sediment_water"]] else 0
    function(tt) {
      ws_curves(tt, p[["m0"]], p[["k_water"]], p[["k_sediment"]], p[["r_water_sediment"]], rsw)
    }
  }
  horizon <- 1000 * max(t, 1) + 100 / min(est[c("k_water", "k_sediment")])
  time_to <- function(th, what, frac) {
    cv <- curve_at(th)
    p <- from_theta(th, trans)
    g <- switch(what,
                system = function(tt) {
                  z <- cv(tt)
                  z$water + z$sediment
                },
                water = function(tt) cv(tt)$water)
    first_crossing(g, frac * p[["m0"]], horizon)
  }
  with_ci <- function(fun) {
    est_t <- fun(f$theta)
    if (!is.finite(est_t) || est_t <= 0 || is.null(f$cov)) {
      return(c(est_t, NA_real_, NA_real_))
    }
    grad <- tryCatch(as.numeric(num_jacobian(function(z) log(fun(z)), f$theta)),
                     error = function(e) rep(NA_real_, length(f$theta)))
    se <- sqrt(sum(grad * (f$cov %*% grad)))
    c(est_t, est_t * exp(-q * se), est_t * exp(q * se))
  }
  rate_ci <- function(par) {
    j <- match(par, names(f$theta))
    if (par %in% bound) return(c(Inf, NA_real_, NA_real_))
    est_t <- log(2) / exp(f$theta[[j]])
    if (is.null(f$cov)) return(c(est_t, NA_real_, NA_real_))
    se <- sqrt(f$cov[j, j])
    c(est_t, est_t * exp(-q * se), est_t * exp(q * se))
  }
  dw <- rate_ci("k_water")
  ds <- rate_ci("k_sediment")
  sys50 <- with_ci(function(th) time_to(th, "system", 0.5))
  sys90 <- time_to(f$theta, "system", 0.1)
  dis50 <- with_ci(function(th) time_to(th, "water", 0.5))
  dis90 <- time_to(f$theta, "water", 0.1)
  cv <- ws_curves(0, est[["m0"]], est[["k_water"]], est[["k_sediment"]],
                  est[["r_water_sediment"]],
                  if (back_transfer) est[["r_sediment_water"]] else 0)
  if (!is.null(cv$l1) && cv$l1 < 0 && cv$l2 < 0) {
    t_max <- log(cv$l2 / cv$l1) / (cv$l1 - cv$l2)
  } else {
    t_max <- 1 / (est[["k_water"]] + est[["r_water_sediment"]])
  }
  s_max <- curve_at(f$theta)(t_max)$sediment
  n_water_par <- if (back_transfer) 3L else 2L
  chi_w <- chi2_error(t[!is_sed], y[!is_sed], fitted[!is_sed], n_water_par)
  # As FOCUS (2014, section 8.4.3) and mkin: without the values at the
  # application, where the model fixes the sediment at 0.
  sed_keep <- t[is_sed] > 0
  chi_s <- chi2_error(t[is_sed][sed_keep], y[is_sed][sed_keep], fitted[is_sed][sed_keep], 2L)
  p_of <- function(par) {
    v <- pars$p_value[pars$parameter == par]
    if (length(v) == 0L) NA_real_ else v
  }
  # Largest correlation between the estimates of the rate constants: strongly
  # correlated rates are not separately identifiable.
  max_cor <- NA_real_
  if (!is.null(f$cov)) {
    cr <- stats::cov2cor(f$cov)[rates, rates, drop = FALSE]
    diag(cr) <- NA_real_
    max_cor <- max(abs(cr), na.rm = TRUE)
  }
  status <- if (is.null(f$cov)) "no_uncertainty" else "ok"
  reason <- fit_reason(f, bound)
  endpoint <- data.frame(
    n_water = sum(!is_sed), n_sediment = sum(is_sed), df = as.integer(f$df),
    m0 = est[["m0"]], rss = f$rss, sigma = f$sigma, aic = f$aic,
    degt50_water = dw[1L], degt50_water_lower = dw[2L], degt50_water_upper = dw[3L],
    degt50_sediment = ds[1L], degt50_sediment_lower = ds[2L], degt50_sediment_upper = ds[3L],
    dt50_system = sys50[1L], dt50_system_lower = sys50[2L], dt50_system_upper = sys50[3L],
    dt90_system = sys90,
    dist50_water = dis50[1L], dist50_water_lower = dis50[2L], dist50_water_upper = dis50[3L],
    dist90_water = dis90, t_max_sediment = t_max, max_sediment = s_max,
    max_sediment_pct = 100 * s_max / est[["m0"]],
    chi2_err_water = chi_w, chi2_err_sediment = chi_s,
    chi2_ok = isTRUE(chi_w <= chi2_threshold) && isTRUE(chi_s <= chi2_threshold),
    max_cor = max_cor,
    t_test_p = max(p_of("k_water"), p_of("k_sediment")),
    p_back_transfer = p_of("r_sediment_water"), status = status, reason = reason,
    stringsAsFactors = FALSE
  )
  list(endpoint = endpoint, parameters = pars, fitted = fitted)
}

#' @export
print.meso_water_sediment <- function(x, digits = 3, ...) {
  s <- x$settings
  e <- x$endpoints
  cat("<meso_water_sediment>\n")
  cat(sprintf("%s in %s and %s; two-compartment model (FOCUS Level P-II), %s\n",
              s$substance, s$water, s$sediment,
              if (s$back_transfer) "with back transfer" else "without back transfer"))
  gkey <- if (s$by == "treatment") "treatment" else "mesocosm"
  tu <- s$time_unit
  fmt <- function(v) fmt_signif(v, digits)
  ci <- function(a, b, c) fmt_interval(a, b, c, fmt)
  for (i in seq_len(nrow(e))) {
    z <- e[i, , drop = FALSE]
    cat(sprintf("\n%s period %d (application at %s)\n", z[[gkey]], z$period,
                format(z$application)))
    tab <- data.frame(
      endpoint = c("DegT50 water", "DegT50 sediment", "DT50 whole system",
                   "DT90 whole system", "DT50 disappearance from water",
                   "Largest amount in sediment"),
      value = c(ci(z$degt50_water, z$degt50_water_lower, z$degt50_water_upper),
                ci(z$degt50_sediment, z$degt50_sediment_lower, z$degt50_sediment_upper),
                ci(z$dt50_system, z$dt50_system_lower, z$dt50_system_upper),
                fmt(z$dt90_system),
                ci(z$dist50_water, z$dist50_water_lower, z$dist50_water_upper),
                sprintf("%s (%s %% of M0) at %s %s", fmt(z$max_sediment),
                        fmt(z$max_sediment_pct), fmt(z$t_max_sediment), tu)),
      stringsAsFactors = FALSE
    )
    tab$value[1:5] <- paste(tab$value[1:5], tu)
    print(tab, row.names = FALSE, right = FALSE)
    cat(sprintf(paste0("chi2 error: water %s %%, sediment %s %%; ",
                       "t-test of the degradation rates: p = %s%s\n"),
                fmt(z$chi2_err_water), fmt(z$chi2_err_sediment),
                format.pval(z$t_test_p, digits = 2),
                if (s$back_transfer) sprintf("; back transfer: p = %s",
                                             format.pval(z$p_back_transfer, digits = 2))
                else ""))
    if (!is.na(z$max_cor)) {
      cat(sprintf("Largest correlation between the estimates of the rates: %s\n",
                  fmt(z$max_cor)))
    }
    if (!is.na(z$reason)) cat(sprintf("Note (%s): %s\n", z$status, z$reason))
  }
  invisible(x)
}

#' @rdname predict.meso_kinetics
#' @export
predict.meso_water_sediment <- function(object, times = NULL, n = 101, ...) {
  s <- object$settings
  p <- object$parameters
  if (is.null(p) || nrow(p) == 0L) {
    return(data.frame(period = integer(), model = character(), substance = character(),
                      compartment = character(), time = numeric(), elapsed = numeric(),
                      fit = numeric()))
  }
  gkey <- if (s$by == "treatment") "treatment" else "mesocosm"
  sch <- s$applications
  last <- max(object$fitted$time, na.rm = TRUE)
  key <- paste(p[[gkey]], p$period, sep = "\u001f")
  rows <- list()
  for (k in unique(key)) {
    z <- p[key == k, , drop = FALSE]
    apps <- sch$time[sch$treatment == z$treatment[1L]]
    a <- z$application[1L]
    nxt <- apps[apps > a]
    end <- if (length(nxt) > 0L) min(nxt) else max(last, a)
    tt <- if (is.null(times)) seq(a, end, length.out = n) else times[times >= a & times <= end]
    if (length(tt) == 0L) next
    el <- tt - a
    est <- stats::setNames(z$estimate, z$parameter)
    rsw <- if (s$back_transfer) est[["r_sediment_water"]] else 0
    cv <- ws_curves(el, est[["m0"]], est[["k_water"]], est[["k_sediment"]],
                    est[["r_water_sediment"]], rsw)
    head <- z[1L, c(gkey, if (gkey == "mesocosm") "treatment", "period"), drop = FALSE]
    for (cmp in c("water", "sediment", "system")) {
      val <- switch(cmp, water = cv$water, sediment = cv$sediment,
                    system = cv$water + cv$sediment)
      rows[[length(rows) + 1L]] <- data.frame(
        head, model = "water-sediment", substance = s$substance,
        compartment = switch(cmp, water = s$water, sediment = s$sediment,
                             system = paste(s$water, s$sediment, sep = "+")),
        time = tt, elapsed = el, fit = val, row.names = NULL, stringsAsFactors = FALSE
      )
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
