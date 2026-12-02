# Kinetic models of FOCUS (2014) with analytic solutions: parent models SFO,
# FOMC, DFOP and HS, and the parent-metabolite model SFO-SFO.

kinetic_models <- c("SFO", "FOMC", "DFOP", "HS")

# Definition of a parent model: parameters, their transformation to an
# unconstrained scale, the curve (fraction of m0 left at time t) and the time
# at which a fraction f is left.
kinetic_model <- function(model) {
  switch(model,
    SFO = list(
      par = c("m0", "k"), rates = "k",
      trans = c(m0 = "identity", k = "log"),
      f = function(t, p) p[["m0"]] * exp(-p[["k"]] * t),
      dtx = function(p, f) -log(f) / p[["k"]]
    ),
    FOMC = list(
      par = c("m0", "alpha", "beta"), rates = character(),
      trans = c(m0 = "identity", alpha = "log", beta = "log"),
      f = function(t, p) p[["m0"]] / (t / p[["beta"]] + 1)^p[["alpha"]],
      dtx = function(p, f) p[["beta"]] * (f^(-1 / p[["alpha"]]) - 1)
    ),
    DFOP = list(
      par = c("m0", "k1", "k2", "g"), rates = c("k1", "k2"),
      trans = c(m0 = "identity", k1 = "log", k2 = "log", g = "logit"),
      f = function(t, p) {
        p[["m0"]] * (p[["g"]] * exp(-p[["k1"]] * t) + (1 - p[["g"]]) * exp(-p[["k2"]] * t))
      },
      dtx = function(p, f) dfop_dtx(p[["k1"]], p[["k2"]], p[["g"]], f)
    ),
    HS = list(
      par = c("m0", "k1", "k2", "tb"), rates = c("k1", "k2"),
      trans = c(m0 = "identity", k1 = "log", k2 = "log", tb = "log"),
      f = function(t, p) {
        tb <- p[["tb"]]
        p[["m0"]] * ifelse(t <= tb, exp(-p[["k1"]] * t),
                           exp(-p[["k1"]] * tb - p[["k2"]] * (t - tb)))
      },
      dtx = function(p, f) {
        t1 <- -log(f) / p[["k1"]]
        if (t1 <= p[["tb"]]) t1 else p[["tb"]] + (-log(f) - p[["k1"]] * p[["tb"]]) / p[["k2"]]
      }
    )
  )
}

# Time at which DFOP leaves a fraction f: between the times of the faster and
# of the slower phase alone.
dfop_dtx <- function(k1, k2, g, f) {
  lo <- -log(f) / max(k1, k2)
  hi <- -log(f) / min(k1, k2)
  if (hi - lo <= 1e-12 * hi) return(lo)
  fun <- function(t) g * exp(-k1 * t) + (1 - g) * exp(-k2 * t) - f
  stats::uniroot(fun, c(lo, hi), tol = 1e-12 * hi)$root
}

# Transformations between the parameters and the unconstrained scale.
to_theta <- function(p, trans) {
  out <- p
  for (j in seq_along(p)) {
    out[[j]] <- switch(trans[[j]], identity = p[[j]], log = log(p[[j]]),
                       logit = stats::qlogis(p[[j]]))
  }
  out
}
from_theta <- function(theta, trans) {
  out <- theta
  for (j in seq_along(theta)) {
    out[[j]] <- switch(trans[[j]], identity = theta[[j]], log = exp(theta[[j]]),
                       logit = stats::plogis(theta[[j]]))
  }
  out
}
# Derivative of each parameter with respect to its unconstrained value.
dtheta <- function(p, trans) {
  vapply(seq_along(p), function(j) {
    switch(trans[[j]], identity = 1, log = p[[j]], logit = p[[j]] * (1 - p[[j]]))
  }, numeric(1))
}

# Numerical Jacobian of a vector-valued function (central differences).
num_jacobian <- function(fun, x, ...) {
  f0 <- fun(x, ...)
  out <- matrix(0, length(f0), length(x))
  for (j in seq_along(x)) {
    h <- 1e-5 * max(abs(x[[j]]), 1)
    xp <- x
    xm <- x
    xp[[j]] <- x[[j]] + h
    xm[[j]] <- x[[j]] - h
    out[, j] <- (fun(xp, ...) - fun(xm, ...)) / (2 * h)
  }
  out
}

# Starting values of a parent model, from a log-linear SFO fit of the
# positive values.
kinetic_starts <- function(t, y, model) {
  pos <- is.finite(y) & y > 0
  m0 <- max(y, na.rm = TRUE)
  k <- NA_real_
  if (sum(pos) >= 2L && length(unique(t[pos])) >= 2L) {
    b <- stats::coef(stats::lm(log(y[pos]) ~ t[pos]))
    if (is.finite(b[[2]]) && b[[2]] < 0) {
      k <- -b[[2]]
      m0 <- exp(b[[1]])
    }
  }
  if (!is.finite(k)) k <- log(2) / max(stats::median(t[t > 0]), 1e-3, na.rm = TRUE)
  if (!is.finite(m0) || m0 <= 0) m0 <- 1
  switch(model,
    SFO = list(c(m0 = m0, k = k), c(m0 = max(y, na.rm = TRUE), k = k)),
    FOMC = lapply(c(0.5, 1, 3, 10), function(a) c(m0 = m0, alpha = a, beta = a / k)),
    DFOP = {
      grid <- expand.grid(r = c(2, 5, 20), g = c(0.3, 0.5, 0.7))
      lapply(seq_len(nrow(grid)), function(i) {
        c(m0 = m0, k1 = k * grid$r[i], k2 = k / grid$r[i], g = grid$g[i])
      })
    },
    HS = {
      tt <- sort(unique(t[t > 0]))
      tb <- unique(stats::quantile(tt, c(0.2, 0.4, 0.6), names = FALSE, type = 1))
      out <- list()
      for (b in tb) for (r in c(3, 1 / 3)) {
        out[[length(out) + 1L]] <- c(m0 = m0, k1 = k * sqrt(r), k2 = k / sqrt(r), tb = b)
      }
      out
    }
  )
}

# Least-squares (or, with censored values, maximum-likelihood) fit of a
# function `pred(theta)` of unconstrained parameters to values `y`. Censored
# values have `y = NA` and bounds `lower`, `upper` (left-censored: lower =
# -Inf). Returns the optimum, the covariance of theta and the fit statistics.
kin_optimise <- function(pred, theta_starts, y, lower = NULL, upper = NULL) {
  cens <- !is.null(lower) && any(!is.na(lower) | !is.na(upper))
  obs <- !is.na(y)
  if (cens) {
    is_cens <- is.na(y) & (!is.na(lower) | !is.na(upper))
    lo <- ifelse(is.na(lower), -Inf, lower)
    hi <- upper
    obj <- function(th) {
      q <- length(th)
      mu <- pred(th[-q])
      sg <- exp(th[[q]])
      if (any(!is.finite(mu))) return(1e300)
      ll <- sum(stats::dnorm(y[obs], mu[obs], sg, log = TRUE))
      pc <- stats::pnorm(hi[is_cens], mu[is_cens], sg) - stats::pnorm(lo[is_cens], mu[is_cens], sg)
      ll <- ll + sum(log(pmax(pc, 1e-300)))
      -ll
    }
  } else {
    obj <- function(th) {
      mu <- pred(th)
      r <- sum((y[obs] - mu[obs])^2)
      if (!is.finite(r)) 1e300 else r
    }
  }
  runs <- list()
  for (st in theta_starts) {
    st0 <- st
    if (cens) {
      mu0 <- pred(st)
      s0 <- stats::sd(y[obs] - mu0[obs])
      st0 <- c(st, log_sigma = log(if (is.finite(s0) && s0 > 0) s0 else 1))
    }
    if (!is.finite(obj(st0))) next
    res <- tryCatch(
      stats::nlminb(st0, obj, control = list(iter.max = 2000L, eval.max = 4000L,
                                             rel.tol = 1e-12)),
      error = function(e) NULL
    )
    if (!is.null(res) && is.finite(res$objective)) runs[[length(runs) + 1L]] <- res
  }
  if (length(runs) == 0L) return(list(ok = FALSE, reason = "the optimisation failed"))
  # The smallest objective; among runs that reach it (up to rounding), one
  # that converged.
  objs <- vapply(runs, `[[`, 0, "objective")
  tol <- 1e-9 * max(abs(min(objs)), 1e-8)
  near <- which(objs <= min(objs) + tol)
  conv <- near[vapply(runs[near], `[[`, 0L, "convergence") == 0L]
  best <- runs[[if (length(conv) > 0L) conv[1L] else near[which.min(objs[near])]]]
  if (best$convergence != 0L) {
    # A very small tolerance can stop the PORT routines with a warning at the
    # optimum; a second run from there with the default tolerance tells.
    pol <- tryCatch(stats::nlminb(best$par, obj, control = list(iter.max = 2000L,
                                                                eval.max = 4000L)),
                    error = function(e) NULL)
    if (!is.null(pol) && is.finite(pol$objective) &&
        (pol$objective < best$objective ||
         (pol$convergence == 0L &&
          pol$objective <= best$objective + 1e-8 * max(abs(best$objective), 1e-8)))) {
      best <- pol
    }
  }
  theta <- best$par
  n <- sum(obs) + if (cens) sum(is.na(y) & (!is.na(lower) | !is.na(upper))) else 0L
  q <- length(theta) - if (cens) 1L else 0L
  th <- theta[seq_len(q)]
  out <- list(ok = TRUE, theta = th, n = n, p = q, df = n - q, censored = cens,
              converged = best$convergence == 0L, message = best$message)
  if (cens) {
    out$sigma <- exp(theta[[length(theta)]])
    out$loglik <- -best$objective
    out$rss <- sum((y[obs] - pred(th)[obs])^2)
    h <- tryCatch(stats::optimHess(theta, obj), error = function(e) NULL)
    cov <- if (is.null(h)) NULL else tryCatch(solve(h), error = function(e) NULL)
    out$cov <- if (is.null(cov)) NULL else cov[seq_len(q), seq_len(q), drop = FALSE]
  } else {
    rss <- best$objective
    nobs <- sum(obs)
    out$rss <- rss
    out$sigma <- if (out$df > 0L) sqrt(rss / out$df) else NA_real_
    out$loglik <- -nobs / 2 * (log(2 * pi) + log(rss / nobs) + 1)
    jac <- num_jacobian(function(z) pred(z)[obs], th)
    jtj <- crossprod(jac)
    cov <- tryCatch(solve(jtj), error = function(e) NULL)
    out$cov <- if (is.null(cov) || !is.finite(out$sigma)) NULL else out$sigma^2 * cov
  }
  if (!is.null(out$cov)) {
    dimnames(out$cov) <- list(names(th), names(th))
    if (any(!is.finite(diag(out$cov))) || any(diag(out$cov) < 0)) out$cov <- NULL
  }
  out$aic <- -2 * out$loglik + 2 * (q + 1L)
  out
}

# Parameter table of a fit on the original scale: estimates, standard errors
# (delta method), intervals (on the unconstrained scale, transformed back)
# and the one-sided t-test of FOCUS (2014, section 6.3.1.3).
kin_parameters <- function(fit, trans, level) {
  p <- from_theta(fit$theta, trans)
  se_th <- if (is.null(fit$cov)) rep(NA_real_, length(p)) else sqrt(diag(fit$cov))
  se <- se_th * abs(dtheta(p, trans))
  q <- if (fit$censored) stats::qnorm(1 - (1 - level) / 2) else
    if (fit$df > 0L) stats::qt(1 - (1 - level) / 2, fit$df) else NA_real_
  lo <- from_theta(fit$theta - q * se_th, trans)
  hi <- from_theta(fit$theta + q * se_th, trans)
  tval <- p / se
  pval <- if (fit$censored) stats::pnorm(tval, lower.tail = FALSE) else
    if (fit$df > 0L) stats::pt(tval, fit$df, lower.tail = FALSE) else NA_real_
  data.frame(parameter = names(p), estimate = unname(p), se = unname(se),
             lower = unname(lo), upper = unname(hi), t_value = unname(tval),
             p_value = unname(pval), stringsAsFactors = FALSE)
}

# Rate constants driven to their bound of 0 by the optimisation (on the log
# scale): those a million times smaller than the largest.
at_bound <- function(rates) {
  rates <- rates[is.finite(rates)]
  if (length(rates) == 0L) return(character())
  names(rates)[rates < 1e-6 * max(rates) | rates < 1e-12]
}

# Values fixed at 0 by the model at the application (a metabolite, or the
# sediment), observed as zero: left out of the fit.
fixed_zero <- function(starts_at_zero, t, y, status) {
  starts_at_zero & t == 0 & !is.na(y) & y == 0 & status != "censored"
}

# Reason of a fit with no intervals, a parameter at its bound or an
# optimisation that stopped.
fit_reason <- function(f, bound = character()) {
  out <- character()
  if (length(bound) > 0L) {
    out <- c(out, sprintf(
      "%s at the bound of 0 (not identifiable from these data)",
      paste(bound, collapse = ", ")
    ))
  }
  if (is.null(f$cov)) {
    out <- c(out, "no residual degrees of freedom or a singular fit: no intervals")
  } else if (!isTRUE(f$converged)) {
    out <- c(out, paste("the optimisation stopped:", f$message))
  }
  if (length(out) == 0L) NA_character_ else paste(out, collapse = "; ")
}

# Numbers with `digits` significant digits, "NA" for the missing ones.
fmt_signif <- function(v, digits) {
  ifelse(is.na(v), "NA", format(signif(v, digits), trim = TRUE, drop0trailing = TRUE))
}

# "estimate [lower, upper]", or the estimate alone when the interval is
# missing.
fmt_interval <- function(est, lower, upper, fmt) {
  ifelse(is.na(lower) | is.na(upper), fmt(est),
         paste0(fmt(est), " [", fmt(lower), ", ", fmt(upper), "]"))
}

# Time to fraction f of a parent model, with a delta-method interval on the
# log scale.
kin_dtx <- function(fit, spec, f, level) {
  p <- from_theta(fit$theta, spec$trans)
  est <- tryCatch(spec$dtx(p, f), error = function(e) NA_real_)
  if (!is.finite(est) || est <= 0) return(c(est = NA_real_, lower = NA_real_, upper = NA_real_))
  if (is.null(fit$cov)) return(c(est = est, lower = NA_real_, upper = NA_real_))
  g <- function(th) log(spec$dtx(from_theta(th, spec$trans), f))
  grad <- tryCatch(as.numeric(num_jacobian(function(z) g(z), fit$theta)),
                   error = function(e) rep(NA_real_, length(fit$theta)))
  se <- sqrt(sum(grad * (fit$cov %*% grad)))
  q <- if (fit$censored) stats::qnorm(1 - (1 - level) / 2) else
    if (fit$df > 0L) stats::qt(1 - (1 - level) / 2, fit$df) else NA_real_
  c(est = est, lower = exp(log(est) - q * se), upper = exp(log(est) + q * se))
}

# FOCUS chi-square error (%): the smallest error that passes the test at the
# 5 % level, from the means of the replicates at each time (FOCUS 2014,
# section 6.3.1.2, eq. 6-1).
chi2_error <- function(t, y, pred, n_par) {
  ok <- !is.na(y)
  if (!any(ok)) return(NA_real_)
  obs <- tapply(y[ok], t[ok], mean)
  calc <- tapply(pred[ok], t[ok], mean)
  df <- length(obs) - n_par
  if (df < 1L) return(NA_real_)
  ref <- mean(obs)
  if (!is.finite(ref) || ref <= 0) return(NA_real_)
  100 * sqrt(sum((calc - obs)^2) / (stats::qchisq(0.95, df) * ref^2))
}

# Fit of one parent model to values `y` at times `t` since the application.
fit_parent_model <- function(t, y, model, lower = NULL, upper = NULL, level = 0.95,
                             chi2_threshold = 15) {
  spec <- kinetic_model(model)
  yy <- y
  if (!any(is.finite(yy))) {
    return(list(ok = FALSE, reason = "no values"))
  }
  starts <- lapply(kinetic_starts(t, yy, model), function(p) to_theta(p, spec$trans))
  pred <- function(th) spec$f(t, from_theta(th, spec$trans))
  fit <- kin_optimise(pred, starts, yy, lower, upper)
  if (!isTRUE(fit$ok)) return(fit)
  if (model == "DFOP") {
    p <- from_theta(fit$theta, spec$trans)
    if (p[["k1"]] < p[["k2"]]) {
      p <- c(m0 = p[["m0"]], k1 = p[["k2"]], k2 = p[["k1"]], g = 1 - p[["g"]])
      th_new <- to_theta(p, spec$trans)
      if (!is.null(fit$cov)) {
        perm <- c(1L, 3L, 2L, 4L)
        sgn <- c(1, 1, 1, -1)
        fit$cov <- (fit$cov[perm, perm] * outer(sgn, sgn))
        dimnames(fit$cov) <- list(names(th_new), names(th_new))
      }
      fit$theta <- th_new
    }
  }
  fit$model <- model
  fit$spec <- spec
  fit$pred <- spec$f(t, from_theta(fit$theta, spec$trans))
  fit$parameters <- kin_parameters(fit, spec$trans, level)
  fit$dt50 <- kin_dtx(fit, spec, 0.5, level)
  fit$dt90 <- kin_dtx(fit, spec, 0.1, level)
  fit$chi2_err <- chi2_error(t, yy, fit$pred, fit$p)
  fit
}

#' Degradation kinetics of FOCUS
#'
#' `fit_kinetics()` fits the kinetic models of FOCUS (2014) to the values of
#' a substance in one compartment (or in the sum of several, such as the
#' whole water-sediment system) of a [meso_exposure()] object: SFO (single
#' first-order), FOMC (first-order multi-compartment, or Gustafson-Holden),
#' DFOP (double first-order in parallel) and HS (hockey-stick) for the
#' applied substance, and SFO-SFO for the applied substance and one
#' metabolite. For each model it gives the parameters, the DT50 and DT90 with
#' intervals, the chi-square error of FOCUS and the t-tests of the rate
#' constants, so that the models can be compared.
#'
#' @param x A `meso_exposure` object.
#' @param models The parent models to fit: any of `"SFO"`, `"FOMC"`, `"DFOP"`
#'   and `"HS"` (default the first three). With `metabolite`, only `"SFO"`.
#' @param substance The substance to fit; defaults to the applied one (the
#'   parent of `x`).
#' @param compartment The compartment to fit, or several compartments whose
#'   values are added (for example `c("water", "sediment")` for the whole
#'   water-sediment system), which then need the same unit. Required when `x`
#'   has more than one compartment.
#' @param metabolite A metabolite of the substance to fit together with it in
#'   the SFO-SFO model (formation from the parent with fraction `ff`, and
#'   first-order decline), or `NULL` (default). For other models, and for more
#'   metabolites or compartments, see [to_mkin()].
#' @param by `"treatment"` (default): one fit per treatment, with the values of
#'   all its mesocosms (FOCUS fits the replicates individually);
#'   `"mesocosm"`: one fit per mesocosm.
#' @param periods The application periods to fit (whole numbers), or `NULL`
#'   (default) for all of them. Each period is fitted separately, with time
#'   counted from its application.
#' @param level Confidence level of the intervals (default 0.95).
#' @param chi2_threshold Chi-square error (%) below which a fit is acceptable
#'   by that criterion (default 15, as in FOCUS 2014, section 7.1.2.1; it is
#'   guidance, not an absolute cut-off).
#'
#' @details
#' The models give the amount or concentration at time \eqn{t} after the
#' application (FOCUS 2014, chapter 5):
#' * SFO: \eqn{M = M_0 e^{-k t}}{M = M0 exp(-k t)}, with
#'   \eqn{DT_x = -\ln(1 - x/100) / k}{DTx = -ln(1 - x/100) / k};
#' * FOMC: \eqn{M = M_0 / (t / \beta + 1)^\alpha}{M = M0 / (t / beta + 1)^alpha},
#'   with \eqn{DT_x = \beta ((1 - x/100)^{-1/\alpha} - 1)}{DTx = beta ((1 -
#'   x/100)^(-1/alpha) - 1)};
#' * DFOP: \eqn{M = M_0 (g e^{-k_1 t} + (1 - g) e^{-k_2 t})}{M = M0 (g exp(-k1
#'   t) + (1 - g) exp(-k2 t))}, with \eqn{k_1 > k_2}{k1 > k2} (the fast and the
#'   slow phase) and \eqn{DT_x} found numerically;
#' * HS: \eqn{M = M_0 e^{-k_1 t}}{M = M0 exp(-k1 t)} up to the breakpoint
#'   \eqn{t_b}{tb}, and \eqn{M = M_0 e^{-k_1 t_b} e^{-k_2 (t - t_b)}}{M = M0
#'   exp(-k1 tb) exp(-k2 (t - tb))} after it;
#' * SFO-SFO: the parent follows SFO with rate \eqn{k_P}{kP}, and the
#'   metabolite, which starts at zero, \eqn{dM/dt = f\!f\,k_P P - k_M M}{dM/dt
#'   = ff kP P - kM M}, so that
#'   \eqn{M = f\!f\,k_P P_0 (e^{-k_P t} - e^{-k_M t}) / (k_M - k_P)}{M = ff kP
#'   P0 (exp(-kP t) - exp(-kM t)) / (kM - kP)}.
#'
#' The parameters are estimated by least squares on the untransformed values,
#' with all the replicates and one error variance (FOCUS 2014, section
#' 6.1.3), optimising the rate constants on the log scale and \eqn{g} and
#' \eqn{f\!f}{ff} on the logit scale ([stats::nlminb()], from several
#' starting values). Values censored by [meso_exposure()]
#' (`below_limit = "censored"`) enter instead a normal likelihood as the
#' probability of lying below the LOD or between the LOD and the LOQ (a Tobit
#' model), which is maximised; the chi-square error then uses only the values
#' with a number.
#'
#' The chi-square error is the smallest error, as a percentage of the mean of
#' the observed means, at which the fit passes the chi-square test at the 5 %
#' level, computed from the means of the replicates at each time with
#' degrees of freedom equal to the number of times minus the number of
#' parameters (FOCUS 2014, section 6.3.1.2). The t-test checks that each rate
#' constant is above zero (one-sided; FOCUS 2014, section 6.3.1.3, requires p
#' < 0.05, or < 0.10 in water-sediment studies). For the metabolite, the
#' parameters are \eqn{f\!f}{ff} and \eqn{k_M}{kM}, and its values at the
#' application, where the model fixes it at zero, are left out of its
#' chi-square error (FOCUS 2014, section 8.4.3, for the time-0 value of zero;
#' mkin does the same); zeros there are also left out of the fit, as they
#' carry no information.
#'
#' For the bi-phasic models, `dt50_back` is the DT90 divided by
#' \eqn{\ln 10 / \ln 2 \approx 3.32}{ln 10 / ln 2 = 3.32}, the first-order
#' half-life that FOCUS (2014, section 7.1.2.1) recommends for modelling when
#' the DT90 is reached in the study; `dt50_k1` and `dt50_k2` are the
#' half-lives of the two phases of DFOP and HS (the slow phase is the other
#' option of FOCUS).
#'
#' @section Uncertainty:
#' The intervals of the parameters are Wald intervals on the scale of
#' optimisation, transformed back, with the \eqn{t} distribution (normal for
#' maximum-likelihood fits). Those of the DT50 and DT90 come from the delta
#' method on the log scale. They include only the uncertainty of the
#' parameters, given the model and its error structure.
#'
#' @section Estimates not available:
#' A fit that cannot be done (fewer values than parameters, or an
#' optimisation that fails) is `NA` with `status` `"not_estimable"` and the
#' cause in `reason`; a fit without residual degrees of freedom has no
#' intervals (`"no_uncertainty"`). A rate constant driven to zero by the fit
#' (a million times smaller than the largest) is named in `reason`; for the
#' metabolite, its DT50 and DT90 are then `Inf`, and `c_max` the amount it
#' would build up to, \eqn{f\!f\,M_0}{ff M0}.
#'
#' @return An object of class `meso_kinetics`: a list with
#'   * `endpoints`: one row per treatment (or mesocosm), period and model,
#'     with `treatment`, `concentration`, `mesocosm` (with
#'     `by = "mesocosm"`), `period`, `application`, `substance`,
#'     `compartment`, `model`, `n` (values used), `n_censored`, `n_times`,
#'     `df`, `m0`, `rss`, `sigma`, `aic`, `chi2_err` (%), `chi2_ok`,
#'     `t_test_p` (largest p of the rate constants), `dt50`, `dt50_lower`,
#'     `dt50_upper`, `dt90`, `dt90_lower`, `dt90_upper`, `dt50_back`,
#'     `dt50_k1`, `dt50_k2` (in `time_unit`), `status` and `reason`;
#'   * `parameters`: one row per fit and parameter, with `estimate`, `se`,
#'     `lower`, `upper`, `t_value` and `p_value`;
#'   * `metabolites`: with `metabolite`, one row per fit with `ff` (and its
#'     interval), `k`, `dt50` (and its interval), `dt90`, `t_max` and `c_max`
#'     (time and value of the largest amount of the metabolite),
#'     `chi2_err` and `chi2_ok`; otherwise `NULL`;
#'   * `fitted`: the values used, with the fitted value of each model;
#'   * `settings` and `diagnostics` (values left out).
#'
#' @references
#' FOCUS (2014). *Generic guidance for estimating persistence and degradation
#' kinetics from environmental fate studies on pesticides in EU registration*,
#' version 1.1 (18 December 2014). Update of the report of the FOCUS Work
#' Group on Degradation Kinetics, EC document reference Sanco/10058/2005
#' version 2.0 (2006).
#' @seealso [meso_exposure()], [fit_water_sediment()], [plot_kinetics()],
#'   [to_mkin()], [fit_dissipation()] (SFO by application period with a
#'   log-linear option).
#' @export
#' @examples
#' # Parent in the whole system of a water-sediment study (% of the applied)
#' ws <- meso_exposure(subset(water_sediment, system == "pond"), control = NULL,
#'                     applications = 0, mesocosm_col = NULL, time_col = "day",
#'                     treatment_col = NULL, substance_col = "substance",
#'                     compartment_col = "compartment", parent = "parent",
#'                     unit = "% applied", limit_col = "limit", lod_col = "lod",
#'                     loq_col = "loq", below_limit = "focus")
#' k <- fit_kinetics(ws, models = c("SFO", "FOMC", "DFOP"),
#'                   compartment = c("water", "sediment"))
#' k
#' k$endpoints[c("model", "chi2_err", "dt50", "dt50_lower", "dt50_upper", "dt90")]
#'
#' # Parent and metabolite M1 in the whole system, SFO-SFO
#' fit_kinetics(ws, models = "SFO", metabolite = "M1",
#'              compartment = c("water", "sediment"))$metabolites
fit_kinetics <- function(x, models = c("SFO", "FOMC", "DFOP"), substance = NULL,
                         compartment = NULL, metabolite = NULL, by = "treatment",
                         periods = NULL, level = 0.95, chi2_threshold = 15) {
  check_meso_exposure(x)
  if (!is.character(models) || length(models) == 0L || anyNA(models) ||
      !all(models %in% kinetic_models)) {
    abort_input(sprintf("`models` must be among %s.",
                        format_items(quote_items(kinetic_models), max = Inf)))
  }
  models <- unique(models)
  check_string(metabolite, allow_null = TRUE)
  if (!is.null(metabolite) && !identical(models, "SFO")) {
    abort_input(paste(
      "With `metabolite`, cosmet fits the SFO-SFO model: set models = \"SFO\".",
      "For other parent models, or more metabolites, convert the data with",
      "to_mkin() and fit them with mkin."
    ))
  }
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
  if (!is.null(metabolite)) {
    if (!metabolite %in% s$substances || metabolite == substance) {
      abort_input(sprintf("`metabolite` = %s is not another substance of `x` (%s).",
                          quote_items(metabolite), format_items(quote_items(s$substances))))
    }
  }
  compartment <- kinetic_compartments(x, compartment)
  periods <- exposure_periods(x, periods)
  unit <- if (is.null(s$unit)) NULL else unname(s$unit[[compartment[1L]]])

  vars <- c(substance, metabolite)
  d <- kinetic_data(x, vars, compartment, periods)
  groups <- exposure_groups(x, by)
  gkey <- if (by == "treatment") "treatment" else "mesocosm"
  sch <- x$applications
  end_rows <- list()
  par_rows <- list()
  met_rows <- list()
  fit_rows <- list()
  for (i in seq_len(nrow(groups))) {
    apps <- sch[sch$treatment == groups$treatment[i], , drop = FALSE]
    for (p in periods[periods <= nrow(apps)]) {
      dp <- d[d[[gkey]] == groups[[gkey]][i] & d$period == p, , drop = FALSE]
      head <- data.frame(groups[i, , drop = FALSE], period = p, application = apps$time[p],
                         row.names = NULL, stringsAsFactors = FALSE)
      if (is.null(metabolite)) {
        dv <- dp[dp$substance == substance, , drop = FALSE]
        for (m in models) {
          r <- kinetic_group_fit(dv, m, level, chi2_threshold)
          end_rows[[length(end_rows) + 1L]] <- cbind(head, substance = substance,
                                                     compartment = paste(compartment,
                                                                         collapse = "+"),
                                                     model = m, r$endpoint,
                                                     stringsAsFactors = FALSE)
          if (!is.null(r$parameters)) {
            par_rows[[length(par_rows) + 1L]] <- cbind(head, substance = substance,
                                                       model = m, r$parameters,
                                                       stringsAsFactors = FALSE)
          }
          fit_rows[[length(fit_rows) + 1L]] <- cbind(dv[c("treatment", "concentration",
                                                          "mesocosm", "period", "time",
                                                          "timing", "elapsed", "substance",
                                                          "value", "value_status",
                                                          "lower", "upper")],
                                                     model = rep(m, nrow(dv)),
                                                     fitted = r$fitted,
                                                     stringsAsFactors = FALSE)
        }
      } else {
        r <- sfo_sfo_group_fit(dp, substance, metabolite, level, chi2_threshold)
        end_rows[[length(end_rows) + 1L]] <- cbind(head, substance = substance,
                                                   compartment = paste(compartment,
                                                                       collapse = "+"),
                                                   model = "SFO-SFO", r$endpoint,
                                                   stringsAsFactors = FALSE)
        if (!is.null(r$parameters)) {
          par_rows[[length(par_rows) + 1L]] <- cbind(head, substance = r$parameters$substance,
                                                     model = "SFO-SFO",
                                                     r$parameters[setdiff(names(r$parameters),
                                                                          "substance")],
                                                     stringsAsFactors = FALSE)
        }
        met_rows[[length(met_rows) + 1L]] <- cbind(head, substance = substance,
                                                   metabolite = metabolite,
                                                   compartment = paste(compartment,
                                                                       collapse = "+"),
                                                   model = "SFO-SFO", r$metabolite,
                                                   stringsAsFactors = FALSE)
        dv <- dp[dp$substance %in% vars, , drop = FALSE]
        fit_rows[[length(fit_rows) + 1L]] <- cbind(dv[c("treatment", "concentration",
                                                        "mesocosm", "period", "time",
                                                        "timing", "elapsed", "substance",
                                                        "value", "value_status", "lower",
                                                        "upper")],
                                                   model = rep("SFO-SFO", nrow(dv)),
                                                   fitted = r$fitted[match(dv$.row, dp$.row)],
                                                   stringsAsFactors = FALSE)
      }
    }
  }
  bind <- function(z) {
    if (length(z) == 0L) return(NULL)
    out <- do.call(rbind, z)
    rownames(out) <- NULL
    out
  }
  endpoints <- bind(end_rows)
  if (by == "treatment") endpoints$mesocosm <- NULL
  parameters <- bind(par_rows)
  if (!is.null(parameters) && by == "treatment") parameters$mesocosm <- NULL
  mets <- bind(met_rows)
  if (!is.null(mets) && by == "treatment") mets$mesocosm <- NULL
  fitted <- bind(fit_rows)
  settings <- list(
    models = if (is.null(metabolite)) models else "SFO-SFO", substance = substance,
    metabolite = metabolite, compartment = compartment, by = by, periods = periods,
    level = level, chi2_threshold = chi2_threshold,
    interval = "confidence (Wald on the scale of optimisation; delta method for DTx)",
    uncertainty = "parameter", control = s$control, has_control = s$has_control,
    treatments = s$treatments, design = x$design, applications = sch,
    has_concentration = s$has_concentration, unit = unit, time_unit = s$time_unit
  )
  excluded <- attr(d, "excluded")
  structure(list(endpoints = endpoints, parameters = parameters, metabolites = mets,
                 fitted = fitted, settings = settings,
                 diagnostics = list(excluded = excluded, n_excluded = nrow(excluded))),
            class = "meso_kinetics")
}

# Compartments to fit: one, or several to add up (same unit).
kinetic_compartments <- function(x, compartment, call = sys.call(-1)) {
  s <- x$settings
  if (is.null(compartment)) {
    if (length(s$compartments) > 1L) {
      abort_input(sprintf(
        paste(
          "`x` has %d compartments (%s): choose one with `compartment`, or",
          "several to add up, for example compartment = c(\"water\", \"sediment\")."
        ),
        length(s$compartments), format_items(quote_items(s$compartments))
      ), call = call)
    }
    return(s$compartments)
  }
  if (!is.character(compartment) || length(compartment) == 0L || anyNA(compartment) ||
      anyDuplicated(compartment)) {
    abort_input("`compartment` must be one or more different compartments of `x`.",
                call = call)
  }
  unknown <- setdiff(compartment, s$compartments)
  if (length(unknown) > 0L) {
    abort_input(sprintf("`compartment` has %s, which %s not in `x` (%s).",
                        format_items(quote_items(unknown)),
                        if (length(unknown) == 1L) "is" else "are",
                        format_items(quote_items(s$compartments))), call = call)
  }
  if (length(compartment) > 1L && !is.null(s$unit) &&
      length(unique(s$unit[compartment])) > 1L) {
    abort_input(sprintf(
      paste(
        "The compartments %s have different units (%s): their values can be",
        "added only in the same unit, such as %% of the applied radioactivity."
      ),
      format_items(quote_items(compartment)), format_items(unique(s$unit[compartment]))
    ), call = call)
  }
  compartment
}

# Application periods to fit.
exposure_periods <- function(x, periods, call = sys.call(-1)) {
  s <- x$settings
  sch <- x$applications
  m <- max(table(sch$treatment[!is_control(sch$treatment, s$control)]))
  if (is.null(periods)) return(seq_len(m))
  if (!is.numeric(periods) || length(periods) == 0L || anyNA(periods) ||
      any(!is.finite(periods)) || any(periods != round(periods)) ||
      any(periods < 1 | periods > m)) {
    abort_input(sprintf(
      paste(
        "`periods` must be NULL or whole numbers from 1 to %d (the most",
        "applications of a treatment), not %s."
      ),
      m, describe_value(periods)
    ), call = call)
  }
  sort(unique(as.integer(periods)))
}

# Sum of the values of each sample over the compartments. A sum with a
# censored part is censored, between the sum of the other parts plus the lower
# bounds and plus the upper bounds; one with a missing or an omitted part is
# missing or omitted; one with a substituted part is substituted.
sum_compartments <- function(d, compartment) {
  key <- paste(d$mesocosm, format_time_key(d$time), d$timing, d$substance, sep = "\u001f")
  first <- !duplicated(key)
  agg <- d[first, , drop = FALSE]
  agg$compartment <- paste(compartment, collapse = "+")
  rows <- split(seq_len(nrow(d)), factor(key, levels = unique(key)))
  one <- function(j) {
    st <- d$value_status[j]
    known <- st %in% c("measured", "zero", "substituted")
    cens <- st == "censored"
    if (!all(compartment %in% d$compartment[j]) || any(st == "missing")) {
      return(list("missing", NA_real_, NA_real_, NA_real_))
    }
    if (any(st == "omitted")) return(list("omitted", NA_real_, NA_real_, NA_real_))
    total <- sum(d$value[j][known])
    if (any(cens)) {
      return(list("censored", NA_real_, total + sum(d$lower[j][cens]),
                  total + sum(d$upper[j][cens])))
    }
    status <- if (any(st == "substituted")) "substituted" else if (total == 0) "zero" else
      "measured"
    list(status, total, NA_real_, NA_real_)
  }
  res <- lapply(rows, one)
  agg$value_status <- vapply(res, `[[`, "", 1L)
  agg$value <- vapply(res, `[[`, 0, 2L)
  agg$lower <- vapply(res, `[[`, 0, 3L)
  agg$upper <- vapply(res, `[[`, 0, 4L)
  agg
}

# Values of the substances to fit, in the compartments (added up per sample
# when there are several), with the bounds of the censored ones.
kinetic_data <- function(x, vars, compartment, periods) {
  s <- x$settings
  d <- x$data[x$data$substance %in% vars & x$data$compartment %in% compartment &
                !is_control(x$data$treatment, s$control) & x$data$period %in% periods, ,
              drop = FALSE]
  d$lower <- ifelse(d$value_status == "censored",
                    ifelse(d$limit %in% "<LOQ" & !is.na(d$lod), d$lod, NA_real_), NA_real_)
  d$upper <- ifelse(d$value_status == "censored",
                    ifelse(d$limit %in% "<LOD", d$lod, d$loq), NA_real_)
  if (length(compartment) > 1L) d <- sum_compartments(d, compartment)
  usable <- d$value_status %in% c("measured", "zero", "substituted", "censored")
  excluded <- d[!usable, c("treatment", "mesocosm", "time", "timing", "period", "substance",
                           "value_status"), drop = FALSE]
  rownames(excluded) <- NULL
  d <- d[usable, , drop = FALSE]
  d$.row <- seq_len(nrow(d))
  rownames(d) <- NULL
  attr(d, "excluded") <- excluded
  d
}

# Endpoints of one parent model for one group and period.
kinetic_group_fit <- function(dv, model, level, chi2_threshold) {
  spec <- kinetic_model(model)
  n <- nrow(dv)
  n_cens <- sum(dv$value_status == "censored")
  empty <- data.frame(n = n, n_censored = n_cens,
                      n_times = length(unique(dv$elapsed[!is.na(dv$value)])),
                      df = NA_integer_, m0 = NA_real_, rss = NA_real_, sigma = NA_real_,
                      aic = NA_real_, chi2_err = NA_real_, chi2_ok = NA, t_test_p = NA_real_,
                      dt50 = NA_real_, dt50_lower = NA_real_, dt50_upper = NA_real_,
                      dt90 = NA_real_, dt90_lower = NA_real_, dt90_upper = NA_real_,
                      dt50_back = NA_real_, dt50_k1 = NA_real_, dt50_k2 = NA_real_,
                      status = "not_estimable", reason = NA_character_,
                      stringsAsFactors = FALSE)
  if (n <= length(spec$par) || sum(!is.na(dv$value)) < 2L) {
    empty$reason <- sprintf("%d values for %d parameters", n, length(spec$par))
    return(list(endpoint = empty, parameters = NULL, fitted = rep(NA_real_, n)))
  }
  lower <- if (n_cens > 0L) dv$lower else NULL
  upper <- if (n_cens > 0L) dv$upper else NULL
  f <- fit_parent_model(dv$elapsed, dv$value, model, lower, upper, level, chi2_threshold)
  if (!isTRUE(f$ok)) {
    empty$reason <- f$reason
    return(list(endpoint = empty, parameters = NULL, fitted = rep(NA_real_, n)))
  }
  pars <- f$parameters
  est <- stats::setNames(pars$estimate, pars$parameter)
  rate_p <- pars$p_value[pars$parameter %in% spec$rates]
  out <- empty
  out$df <- as.integer(f$df)
  out$m0 <- est[["m0"]]
  out$rss <- f$rss
  out$sigma <- f$sigma
  out$aic <- f$aic
  out$chi2_err <- f$chi2_err
  out$chi2_ok <- f$chi2_err <= chi2_threshold
  out$t_test_p <- if (length(rate_p) > 0L) max(rate_p) else NA_real_
  out$dt50 <- f$dt50[["est"]]
  out$dt50_lower <- f$dt50[["lower"]]
  out$dt50_upper <- f$dt50[["upper"]]
  out$dt90 <- f$dt90[["est"]]
  out$dt90_lower <- f$dt90[["lower"]]
  out$dt90_upper <- f$dt90[["upper"]]
  out$dt50_back <- if (model == "SFO") f$dt50[["est"]] else f$dt90[["est"]] / log2(10)
  if (model %in% c("DFOP", "HS")) {
    out$dt50_k1 <- log(2) / est[["k1"]]
    out$dt50_k2 <- log(2) / est[["k2"]]
  }
  out$status <- if (is.null(f$cov)) "no_uncertainty" else "ok"
  out$reason <- fit_reason(f, at_bound(est[spec$rates]))
  list(endpoint = out, parameters = pars, fitted = f$pred)
}

# Analytic SFO-SFO curves of parent and metabolite (the metabolite starts at 0).
sfo_sfo_curves <- function(t, m0, kp, ff, km) {
  parent <- m0 * exp(-kp * t)
  met <- if (abs(km - kp) < 1e-12 * max(km, kp)) {
    ff * kp * m0 * t * exp(-kp * t)
  } else {
    ff * kp * m0 * (exp(-kp * t) - exp(-km * t)) / (km - kp)
  }
  list(parent = parent, metabolite = met)
}

# Joint SFO-SFO fit of a parent and one metabolite for one group and period.
sfo_sfo_group_fit <- function(dp, parent, metabolite, level, chi2_threshold) {
  dpar <- dp[dp$substance == parent, , drop = FALSE]
  dmet <- dp[dp$substance == metabolite, , drop = FALSE]
  trans <- c(m0 = "identity", k = "log", ff = "logit", k_met = "log")
  is_met <- dp$substance == metabolite
  y <- dp$value
  t <- dp$elapsed
  n <- nrow(dp)
  n_cens <- sum(dp$value_status == "censored")
  na_end <- function(reason) {
    list(endpoint = data.frame(n = n, n_censored = n_cens,
                               n_times = length(unique(dpar$elapsed)), df = NA_integer_,
                               m0 = NA_real_, rss = NA_real_, sigma = NA_real_, aic = NA_real_,
                               chi2_err = NA_real_, chi2_ok = NA, t_test_p = NA_real_,
                               dt50 = NA_real_, dt50_lower = NA_real_, dt50_upper = NA_real_,
                               dt90 = NA_real_, dt90_lower = NA_real_, dt90_upper = NA_real_,
                               dt50_back = NA_real_, dt50_k1 = NA_real_, dt50_k2 = NA_real_,
                               status = "not_estimable", reason = reason,
                               stringsAsFactors = FALSE),
         parameters = NULL,
         metabolite = data.frame(n = nrow(dmet), ff = NA_real_, ff_lower = NA_real_,
                                 ff_upper = NA_real_, k = NA_real_, dt50 = NA_real_,
                                 dt50_lower = NA_real_, dt50_upper = NA_real_, dt90 = NA_real_,
                                 t_max = NA_real_, c_max = NA_real_, chi2_err = NA_real_,
                                 chi2_ok = NA, t_test_p = NA_real_, status = "not_estimable",
                                 reason = reason, stringsAsFactors = FALSE),
         fitted = rep(NA_real_, n))
  }
  if (nrow(dpar) < 3L || sum(!is.na(dmet$value)) < 3L) {
    return(na_end("too few values of the parent or of the metabolite"))
  }
  st <- kinetic_starts(dpar$elapsed, dpar$value, "SFO")[[1L]]
  mmax <- max(dmet$value, na.rm = TRUE)
  ff0 <- min(max(mmax / st[["m0"]], 0.05), 0.95)
  starts <- list()
  for (r in c(0.3, 1, 3)) for (f0 in unique(c(ff0, 0.5))) {
    starts[[length(starts) + 1L]] <- to_theta(c(m0 = st[["m0"]], k = st[["k"]], ff = f0,
                                                k_met = st[["k"]] * r), trans)
  }
  pred <- function(th) {
    p <- from_theta(th, trans)
    cv <- sfo_sfo_curves(t, p[["m0"]], p[["k"]], p[["ff"]], p[["k_met"]])
    ifelse(is_met, cv$metabolite, cv$parent)
  }
  lower <- if (n_cens > 0L) dp$lower else NULL
  upper <- if (n_cens > 0L) dp$upper else NULL
  # The model fixes the metabolite at 0 at the application: a zero there
  # carries no information and would only add a degree of freedom.
  y_fit <- y
  y_fit[fixed_zero(is_met, t, y, dp$value_status)] <- NA_real_
  f <- kin_optimise(pred, starts, y_fit, lower, upper)
  if (!isTRUE(f$ok)) return(na_end(f$reason))
  pars <- kin_parameters(f, trans, level)
  pars$substance <- ifelse(pars$parameter %in% c("m0", "k"), parent, metabolite)
  est <- stats::setNames(pars$estimate, pars$parameter)
  fitted <- pred(f$theta)
  bound <- at_bound(est[c("k", "k_met")])
  # DTx of the parent (SFO) and of the metabolite, with delta-method intervals.
  q <- if (f$censored) stats::qnorm(1 - (1 - level) / 2) else
    if (f$df > 0L) stats::qt(1 - (1 - level) / 2, f$df) else NA_real_
  dtx_k <- function(j, frac) {
    if (names(f$theta)[j] %in% bound) return(c(Inf, NA_real_, NA_real_))
    est_t <- -log(frac) / exp(f$theta[[j]])
    if (is.null(f$cov)) return(c(est_t, NA_real_, NA_real_))
    se <- sqrt(f$cov[j, j])
    c(est_t, est_t * exp(-q * se), est_t * exp(q * se))
  }
  p50 <- dtx_k(2L, 0.5)
  p90 <- dtx_k(2L, 0.1)
  m50 <- dtx_k(4L, 0.5)
  m90 <- dtx_k(4L, 0.1)
  kp <- est[["k"]]
  km <- est[["k_met"]]
  if ("k_met" %in% bound) {
    # No degradation of the metabolite: it builds up to ff m0
    t_max <- Inf
    c_max <- est[["ff"]] * est[["m0"]]
  } else {
    t_max <- if (abs(km - kp) < 1e-12 * max(km, kp)) 1 / kp else log(km / kp) / (km - kp)
    c_max <- sfo_sfo_curves(t_max, est[["m0"]], kp, est[["ff"]], km)$metabolite
  }
  chi_p <- chi2_error(dpar$elapsed, dpar$value, fitted[!is_met], 2L)
  # As FOCUS (2014, section 8.4.3) and mkin: without the values at the
  # application, where the model fixes the metabolite at 0.
  met_keep <- dmet$elapsed > 0
  chi_m <- chi2_error(dmet$elapsed[met_keep], dmet$value[met_keep],
                      fitted[is_met][met_keep], 2L)
  status <- if (is.null(f$cov)) "no_uncertainty" else "ok"
  reason <- fit_reason(f, bound)
  endpoint <- data.frame(
    n = nrow(dpar), n_censored = sum(dpar$value_status == "censored"),
    n_times = length(unique(dpar$elapsed[!is.na(dpar$value)])), df = as.integer(f$df),
    m0 = est[["m0"]], rss = f$rss, sigma = f$sigma, aic = f$aic, chi2_err = chi_p,
    chi2_ok = chi_p <= chi2_threshold,
    t_test_p = pars$p_value[pars$parameter == "k"],
    dt50 = p50[1L], dt50_lower = p50[2L], dt50_upper = p50[3L],
    dt90 = p90[1L], dt90_lower = p90[2L], dt90_upper = p90[3L],
    dt50_back = p50[1L], dt50_k1 = NA_real_, dt50_k2 = NA_real_,
    status = status, reason = reason, stringsAsFactors = FALSE
  )
  met <- data.frame(
    n = nrow(dmet), ff = est[["ff"]], ff_lower = pars$lower[pars$parameter == "ff"],
    ff_upper = pars$upper[pars$parameter == "ff"], k = km,
    dt50 = m50[1L], dt50_lower = m50[2L], dt50_upper = m50[3L], dt90 = m90[1L],
    t_max = t_max, c_max = c_max, chi2_err = chi_m, chi2_ok = chi_m <= chi2_threshold,
    t_test_p = pars$p_value[pars$parameter == "k_met"], status = status, reason = reason,
    stringsAsFactors = FALSE
  )
  list(endpoint = endpoint, parameters = pars, metabolite = met, fitted = fitted)
}

check_meso_kinetics <- function(x, arg = arg_name(substitute(x)), call = sys.call(-1)) {
  if (!inherits(x, "meso_kinetics")) {
    abort_input(sprintf("`%s` must be the result of fit_kinetics(), not %s.",
                        arg, class(x)[1L]), call = call)
  }
  invisible(x)
}

#' @export
print.meso_kinetics <- function(x, digits = 3, ...) {
  s <- x$settings
  e <- x$endpoints
  cat("<meso_kinetics>\n")
  cat(sprintf("%s in %s; %s; one fit per %s and application period\n",
              s$substance, paste(s$compartment, collapse = " + "),
              if (is.null(s$metabolite)) paste("models", paste(s$models, collapse = ", "))
              else sprintf("model SFO-SFO with metabolite %s", s$metabolite),
              s$by))
  tu <- s$time_unit
  gkey <- if (s$by == "treatment") "treatment" else "mesocosm"
  e$group <- paste(e[[gkey]], "period", e$period)
  fmt <- function(v) fmt_signif(v, digits)
  for (g in unique(e$group)) {
    z <- e[e$group == g, , drop = FALSE]
    cat(sprintf("\n%s (application at %s)\n", g, format(z$application[1L])))
    tab <- data.frame(
      model = z$model,
      `chi2 err %` = fmt(z$chi2_err),
      `t-test p` = ifelse(is.na(z$t_test_p), "-", format.pval(z$t_test_p, digits = 2)),
      DT50 = fmt_interval(z$dt50, z$dt50_lower, z$dt50_upper, fmt),
      DT90 = fmt(z$dt90),
      `DT50 for modelling` = fmt(z$dt50_back),
      check.names = FALSE, stringsAsFactors = FALSE
    )
    names(tab)[4:6] <- paste0(names(tab)[4:6], " (", tu, ")")
    print(tab, row.names = FALSE, right = FALSE)
    bad <- z$status != "ok" | !is.na(z$reason)
    if (any(bad)) {
      cat(paste0("  ", z$model[bad], ": ", z$status[bad],
                 ifelse(is.na(z$reason[bad]), "", paste0(" (", z$reason[bad], ")")),
                 collapse = "\n"), "\n", sep = "")
    }
  }
  if (!is.null(x$metabolites)) {
    mtab <- x$metabolites
    cat(sprintf("\nMetabolite %s:\n", s$metabolite))
    out <- data.frame(group = paste(mtab[[gkey]], "period", mtab$period),
                      ff = fmt_interval(mtab$ff, mtab$ff_lower, mtab$ff_upper, fmt),
                      DT50 = fmt_interval(mtab$dt50, mtab$dt50_lower, mtab$dt50_upper, fmt),
                      `t max` = fmt(mtab$t_max), `max` = fmt(mtab$c_max),
                      `chi2 err %` = fmt(mtab$chi2_err), check.names = FALSE,
                      stringsAsFactors = FALSE)
    print(out, row.names = FALSE, right = FALSE)
  }
  cat(sprintf("\nIntervals: %g %%; chi2 error acceptable below %g %% (FOCUS guidance)\n",
              100 * s$level, s$chi2_threshold))
  invisible(x)
}

#' Curves of a kinetic fit
#'
#' `predict()` gives the curves of a [fit_kinetics()] or
#' [fit_water_sediment()] fit at given times, for plots and integrals.
#'
#' @param object A `meso_kinetics` or `meso_water_sediment` object.
#' @param times Times at which to compute the curves, on the time scale of the
#'   data, or `NULL` (default) for `n` times from each application to the
#'   next one (or to the last sample).
#' @param n Number of times per period with `times = NULL` (default 101).
#' @param model The models whose curves are wanted, or `NULL` (default) for
#'   all.
#' @param ... Not used.
#'
#' @return A data frame with one row per group, period, model, substance (or
#'   compartment) and time: the group columns, `period`, `model`,
#'   `substance`, `compartment`, `time`, `elapsed` and `fit`.
#' @seealso [fit_kinetics()], [fit_water_sediment()], [plot_kinetics()].
#' @export
predict.meso_kinetics <- function(object, times = NULL, n = 101, model = NULL, ...) {
  s <- object$settings
  p <- object$parameters
  if (is.null(p) || nrow(p) == 0L) {
    return(data.frame(period = integer(), model = character(), substance = character(),
                      time = numeric(), elapsed = numeric(), fit = numeric()))
  }
  if (!is.null(model)) p <- p[p$model %in% model, , drop = FALSE]
  gkey <- if (s$by == "treatment") "treatment" else "mesocosm"
  sch <- s$applications
  last <- max(object$fitted$time, na.rm = TRUE)
  key <- paste(p[[gkey]], p$period, p$model, sep = "\u001f")
  rows <- list()
  for (k in unique(key)) {
    z <- p[key == k, , drop = FALSE]
    trt <- z$treatment[1L]
    apps <- sch$time[sch$treatment == trt]
    a <- z$application[1L]
    nxt <- apps[apps > a]
    end <- if (length(nxt) > 0L) min(nxt) else max(last, a)
    tt <- if (is.null(times)) seq(a, end, length.out = n) else times[times >= a & times <= end]
    if (length(tt) == 0L) next
    el <- tt - a
    est <- stats::setNames(z$estimate, z$parameter)
    head <- z[1L, c(gkey, if (gkey == "mesocosm") "treatment", "period", "model"), drop = FALSE]
    if (z$model[1L] == "SFO-SFO") {
      cv <- sfo_sfo_curves(el, est[["m0"]], est[["k"]], est[["ff"]], est[["k_met"]])
      subs <- unique(z$substance)
      rows[[length(rows) + 1L]] <- data.frame(head, substance = s$substance, time = tt,
                                              elapsed = el, fit = cv$parent,
                                              row.names = NULL, stringsAsFactors = FALSE)
      rows[[length(rows) + 1L]] <- data.frame(head, substance = setdiff(subs, s$substance),
                                              time = tt, elapsed = el, fit = cv$metabolite,
                                              row.names = NULL, stringsAsFactors = FALSE)
    } else {
      spec <- kinetic_model(z$model[1L])
      rows[[length(rows) + 1L]] <- data.frame(head, substance = s$substance, time = tt,
                                              elapsed = el, fit = spec$f(el, as.list(est)),
                                              row.names = NULL, stringsAsFactors = FALSE)
    }
  }
  out <- do.call(rbind, rows)
  out$compartment <- paste(s$compartment, collapse = "+")
  rownames(out) <- NULL
  out
}
