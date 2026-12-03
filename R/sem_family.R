# Families of the responses of a structural equation model -------------------------

# Families that fit_sem() fits, with their links (the link is part of the
# family: it is not a separate choice).
sem_family_links <- c(gaussian = "identity", poisson = "log", negative_binomial = "log",
                      gamma = "log", beta = "logit", binomial = "logit")

# Family of every response of the model: a named character vector. `family`
# is NULL (all Gaussian) or a named character vector or list (names: responses;
# values: families). The lags of a response take its family unless named.
sem_family_spec <- function(family, model, engine, call = sys.call(-1)) {
  resp <- model$settings$responses
  out <- stats::setNames(rep("gaussian", length(resp)), resp)
  if (is.null(family)) {
    return(out)
  }
  if (is.list(family)) {
    ok <- all(vapply(family, function(f) is.character(f) && length(f) == 1L, logical(1)))
    if (!ok) {
      abort_input("Each element of `family` must be one family name, such as \"poisson\".",
                  call = call)
    }
    family <- unlist(family)
  }
  if (!is.character(family) || is.null(names(family)) || any(!nzchar(names(family))) ||
      anyNA(family) || anyDuplicated(names(family))) {
    abort_input(paste(
      "`family` must be NULL (every response Gaussian) or a named vector or list, one",
      "family per response, such as c(insects = \"negative_binomial\")."), call = call)
  }
  bad <- setdiff(unique(family), names(sem_family_links))
  if (length(bad) > 0L) {
    abort_input(sprintf("%s %s not a family of fit_sem(). Families: %s.",
                        format_items(quote_items(bad)), if (length(bad) == 1L) "is" else "are",
                        format_items(quote_items(names(sem_family_links)), max = Inf)),
                call = call)
  }
  unknown <- setdiff(names(family), resp)
  if (length(unknown) > 0L) {
    abort_input(sprintf("%s of `family` %s not a response of the model. Responses: %s.",
                        format_items(quote_items(unknown)),
                        if (length(unknown) == 1L) "is" else "are",
                        format_items(quote_items(resp), max = 30L)), call = call)
  }
  out[names(family)] <- family
  # lags of a response with a family, not named themselves, take its family
  v <- model$data$variables
  lagged <- v[v$source == "lag" & v$variable %in% resp & !v$variable %in% names(family), ]
  for (i in seq_len(nrow(lagged))) {
    if (lagged$of[i] %in% names(family)) out[[lagged$variable[i]]] <- family[[lagged$of[i]]]
  }
  if (engine == "lavaan" && any(out != "gaussian")) {
    nong <- names(out)[out != "gaussian"]
    abort_input(sprintf(
      paste("lavaan fits Gaussian (normal) responses only; %s %s another family. Use",
            "engine = \"piecewiseSEM\", which fits each response with its own family."),
      format_items(quote_items(nong)), if (length(nong) == 1L) "has" else "have"), call = call)
  }
  # responses of other families must be on their original scale
  tr <- v$transform[match(names(out), v$variable)]
  bad_tr <- names(out)[out != "gaussian" & !is.na(tr) & tr != "none"]
  if (length(bad_tr) > 0L) {
    abort_input(sprintf(
      paste("%s %s transformed with ln(A x + 1) in sem_data(): a response with family %s",
            "must be on its original scale. Give it NA in `A` of sem_data()."),
      format_items(quote_items(bad_tr)), if (length(bad_tr) == 1L) "was" else "were",
      quote_items(out[[bad_tr[1]]])), call = call)
  }
  out
}

# The values of each response must suit its family (rows used in the fit).
sem_check_family_values <- function(d, family, call = sys.call(-1)) {
  for (y in names(family)[family != "gaussian"]) {
    x <- d[[y]]
    f <- family[[y]]
    msg <- switch(
      f,
      poisson = ,
      negative_binomial = if (any(x < 0) || any(abs(x - round(x)) > 1e-8)) {
        sprintf(paste("'%s' has negative values or values that are not whole numbers: family",
                      "\"%s\" is for counts. For densities or other positive values use",
                      "\"gamma\"."), y, f)
      },
      gamma = if (any(x <= 0)) {
        sprintf(paste("'%s' has zeros or negative values: family \"gamma\" needs positive",
                      "values."), y)
      },
      beta = if (any(x <= 0 | x >= 1)) {
        sprintf(paste("'%s' has values outside (0, 1): family \"beta\" is for proportions",
                      "strictly between 0 and 1 (a percentage must be divided by 100)."), y)
      },
      binomial = if (any(!x %in% c(0, 1))) {
        sprintf(paste("'%s' has values other than 0 and 1: family \"binomial\" is for presence",
                      "(1) and absence (0)."), y)
      }
    )
    if (!is.null(msg)) abort_input(msg, call = call)
  }
  invisible(d)
}

# Family argument of glmmTMB::glmmTMB() as a call, so that piecewiseSEM can
# update the model anywhere (tests of directed separation).
sem_family_call <- function(f) {
  switch(f,
         poisson = quote(stats::poisson(link = "log")),
         negative_binomial = quote(glmmTMB::nbinom2(link = "log")),
         gamma = quote(stats::Gamma(link = "log")),
         beta = quote(glmmTMB::beta_family(link = "logit")),
         binomial = quote(stats::binomial(link = "logit")))
}

# Standard deviation of a non-Gaussian response for its standardized
# coefficients (as piecewiseSEM does for the families it supports): the
# latent-theoretical one for "binomial" (variance of the linear predictor plus
# pi^2 / 3) and the observed-empirical one for the others (standard
# deviation of the linear predictor divided by the correlation between the
# observed and the fitted values; Menard 2011, Grace et al. 2018).
sem_std_sd <- function(m, f, y) {
  eta <- stats::predict(m, type = "link")
  if (f == "binomial") {
    return(sqrt(stats::var(eta) + pi^2 / 3))
  }
  mu <- stats::predict(m, type = "response")
  r <- suppressWarnings(stats::cor(y, mu))
  if (!is.finite(r) || r <= 0) {
    return(NA_real_)
  }
  stats::sd(eta) / r
}

# Structural equation of a response for the simulation of scenarios: fixed
# effects (with the intercept), their covariance matrix, the family, the
# dispersion (residual standard deviation for "gaussian", theta of the
# negative binomial, coefficient of variation for "gamma", precision for
# "beta", 1 otherwise) and the standard deviation of the random intercept.
sem_equation <- function(m, f, repeated) {
  if (f == "gaussian") {
    if (inherits(m, "lme")) {
      b <- nlme::fixef(m)
      V <- as.matrix(stats::vcov(m))
      disp <- m$sigma
      sdr <- as.numeric(nlme::VarCorr(m)[1L, "StdDev"])
    } else {
      b <- stats::coef(m)
      V <- stats::vcov(m)
      disp <- summary(m)$sigma
      sdr <- 0
    }
  } else {
    b <- glmmTMB::fixef(m)$cond
    V <- as.matrix(stats::vcov(m)$cond)
    disp <- if (f %in% c("poisson", "binomial")) 1 else unname(stats::sigma(m))
    sdr <- if (repeated == "random") {
      unname(attr(glmmTMB::VarCorr(m)$cond[["mesocosm"]], "stddev"))[1]
    } else {
      0
    }
  }
  V <- as.matrix(V)
  dimnames(V) <- list(names(b), names(b))
  list(coef = b, vcov = V, family = f, link = sem_family_links[[f]], dispersion = disp,
       sd_random = sdr)
}

# Inverse link of a family.
sem_linkinv <- function(f, eta) {
  switch(sem_family_links[[f]], identity = eta, log = exp(eta), logit = stats::plogis(eta))
}

# Values of a response with means `mu` (a matrix) from uniform numbers `u` (a
# vector, one per row, recycled over the columns): the quantiles of its
# distribution, so that the same `u` give values that change smoothly with
# `mu`. The normal and the gamma distributions are location and scale
# families: their quantiles are computed once per row.
sem_quantiles <- function(f, u, mu, disp) {
  if (f == "gaussian") {
    return(mu + disp * stats::qnorm(u))
  }
  if (f == "gamma") {
    shape <- 1 / disp^2
    return(mu * stats::qgamma(u, shape = shape, rate = shape))
  }
  u <- rep_len(u, length(mu))
  out <- switch(
    f,
    poisson = stats::qpois(u, mu),
    negative_binomial = stats::qnbinom(u, size = disp, mu = mu),
    beta = stats::qbeta(u, mu * disp, (1 - mu) * disp),
    binomial = as.numeric(u > 1 - mu)
  )
  dim(out) <- dim(mu)
  out
}

# Families of a fit to fit it again (only the non-Gaussian responses that are
# still in the model).
sem_given_family <- function(fit) {
  f <- fit$settings$family
  if (is.null(f)) return(NULL)
  f <- f[f != "gaussian" & names(f) %in% fit$model$settings$responses]
  if (length(f)) f else NULL
}
