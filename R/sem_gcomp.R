# Simulated effects of scenarios (g-computation) ----------------------------------

# Effects of scenarios in a model with responses of other families: the
# parametric g-formula (Robins 1986). Each world (the reference, a scenario,
# the scenario with the products of stressors at their reference values) sets
# the stressors and covariates of the simulated units, the rows of the data
# repeated, and computes each response in the order of the paths: its expected
# value from its causes, and, for a response that causes others, values drawn
# from its distribution. The direct effect uses, for the response, the
# stressors of the scenario and the values of its causes in the reference
# (natural direct effect, Pearl 2001). The same uniform numbers serve every
# world and every draw of the coefficients (common random numbers), so the
# effects change smoothly with the coefficients.
sem_gcomp <- function(fit, sc, sc_names, reference, changes, is_prod, to, possible_of,
                      n_draws, level, seed, random, n_sim, call = sys.call(-1)) {
  st <- fit$model$settings
  ds <- fit$model$data
  exo <- st$exogenous
  resp <- st$responses
  eq <- fit$equations
  if (is.null(eq)) abort_internal("a fit with families has no structural equations")
  co <- fit$coefficients[fit$coefficients$type == "regression", ]
  ys <- sem_topo_order(c(exo, resp), co$from, co$to)
  ys <- ys[ys %in% resp]
  mediators <- intersect(ys, co$from)
  if (identical(fit$settings$repeated, "random")) {
    if (is.null(random)) {
      abort_input(paste(
        "`random` is missing and has no default for a model with random intercepts and",
        "responses of other families: \"marginal\" (the expected values average over",
        "mesocosms, whose random intercepts are drawn) or \"conditional\" (a mesocosm whose",
        "random intercepts are 0)."), call = call)
    }
    check_choice(random, c("marginal", "conditional"))
  } else {
    random <- "none"
  }

  # Units: the rows used in the fit, repeated, with all the variables of the data
  d <- fit$data
  key <- function(x) paste(x$mesocosm, format_time_key(x$time), sep = "\u001f")
  full <- ds$data[match(key(d), key(ds$data)), , drop = FALSE]
  k <- ceiling(n_sim / nrow(d))
  units <- full[rep(seq_len(nrow(d)), k), , drop = FALSE]
  n_u <- nrow(units)
  terms <- ds$settings$terms
  factors <- ds$settings$factors
  vinfo <- ds$variables
  products <- vinfo[vinfo$source == "product", , drop = FALSE]
  world_x <- function(row_s) {
    u <- units
    for (i in seq_len(nrow(terms))) {
      nm <- terms$name[i]
      in_s <- !is.null(row_s) && nm %in% names(row_s)
      in_r <- !is.null(reference) && nm %in% names(reference)
      # covariates that no scenario sets keep their observed values
      if (!in_s && !in_r && terms$role[i] == "covariate") next
      row <- if (in_s) row_s else if (in_r) reference else NULL
      v <- sem_term_set(nm, row, terms$type[i], factors)
      for (j in names(v)) u[[j]] <- rep(v[[j]], n_u)
    }
    for (i in seq_len(nrow(products))) {
      comps <- strsplit(products$of[i], ":", fixed = TRUE)[[1]]
      u[[products$variable[i]]] <- Reduce(`*`, lapply(comps, function(v) u[[v]]))
    }
    x <- as.matrix(u[exo])
    storage.mode(x) <- "double"
    x
  }

  # Coefficients (with the intercepts) and the random numbers
  pn <- unlist(lapply(ys, function(y) paste0(y, "|", names(eq[[y]]$coef))), use.names = FALSE)
  theta_hat <- stats::setNames(unlist(lapply(ys, function(y) unname(eq[[y]]$coef))), pn)
  V <- matrix(0, length(pn), length(pn), dimnames = list(pn, pn))
  for (y in ys) {
    nm <- paste0(y, "|", names(eq[[y]]$coef))
    V[nm, nm] <- eq[[y]]$vcov
  }
  rng <- function() {
    list(z = matrix(stats::rnorm(n_draws * length(pn)), n_draws),
         u = matrix(stats::runif(n_u * length(ys)), n_u),
         re = matrix(stats::rnorm(n_u * length(ys)), n_u))
  }
  rn <- if (is.null(seed)) rng() else withr::with_seed(seed, rng())
  draws <- sem_mvn_draws(theta_hat, V, n_draws, seed, z = rn$z)
  col <- stats::setNames(seq_along(ys), ys)

  # Only the responses in `to` and those with a path to them are needed
  needed <- to
  repeat {
    more <- setdiff(intersect(co$from[co$to %in% needed], resp), needed)
    if (!length(more)) break
    needed <- c(needed, more)
  }
  ys <- ys[ys %in% needed]
  mediators <- intersect(mediators, ys)

  # Expected values of the responses in one world, for each row of `theta`;
  # with `causes`, the responses that cause `only` take those values.
  sim_world <- function(x, theta, causes = NULL, only = NULL) {
    vals <- list()
    means <- list()
    for (y in if (is.null(only)) ys else only) {
      e <- eq[[y]]
      cf <- setdiff(names(e$coef), "(Intercept)")
      ex <- cf[cf %in% exo]
      # intercept and exogenous variables in one product of matrices
      eta <- tcrossprod(cbind(1, x[, ex, drop = FALSE]),
                        theta[, paste0(y, "|", c("(Intercept)", ex)), drop = FALSE])
      for (v in setdiff(cf, ex)) {
        b <- theta[, paste0(y, "|", v)]
        eta <- eta + (if (is.null(causes)) vals[[v]] else causes[[v]]) * rep(b, each = n_u)
      }
      if (random == "marginal" && e$sd_random > 0) eta <- eta + e$sd_random * rn$re[, col[[y]]]
      mu <- sem_linkinv(e$family, eta)
      means[[y]] <- colMeans(mu)
      if (is.null(only) && y %in% mediators) {
        vals[[y]] <- sem_quantiles(e$family, rn$u[, col[[y]]], mu, e$dispersion)
      }
    }
    list(means = means, vals = vals)
  }
  x_ref <- world_x(NULL)
  x_sc <- lapply(seq_along(sc_names), function(s) world_x(sc[s, , drop = FALSE]))
  run <- function(theta) {
    r <- sim_world(x_ref, theta)
    worlds <- lapply(seq_along(sc_names), function(s) {
      w <- list(S = sim_world(x_sc[[s]], theta)$means,
                SR = sim_world(x_sc[[s]], theta, causes = r$vals, only = to)$means)
      if (any(changes[s, is_prod] != 0)) {
        xp <- x_sc[[s]]
        xp[, exo[is_prod]] <- x_ref[, exo[is_prod]]
        w$SP <- sim_world(xp, theta)$means
      }
      w
    })
    list(R = r$means, worlds = worlds)
  }
  est <- run(matrix(theta_hat, 1L, dimnames = list(NULL, pn)))
  sim <- run(draws)

  fam <- fit$settings$family
  sds <- fit$sds
  probs <- c((1 - level) / 2, 1 - (1 - level) / 2)
  pairs <- list(direct = c("SR", "R"), indirect = c("S", "SR"), total = c("S", "R"),
                main = c("SP", "R"), interaction = c("S", "SP"))
  get_mean <- function(res, s, w, y) if (w == "R") res$R[[y]] else res$worlds[[s]][[w]][[y]]
  rows <- list()
  expected <- list()
  for (s in seq_along(sc_names)) {
    dx <- changes[s, ]
    for (y in to) {
      possible <- possible_of(dx, y)
      if (!possible[["total"]]) next
      expected[[length(expected) + 1L]] <- data.frame(
        scenario = sc_names[s], to = y, reference = get_mean(est, s, "R", y),
        value = get_mean(est, s, "S", y), stringsAsFactors = FALSE)
      for (kind in names(pairs)[names(pairs) %in% names(possible)[possible]]) {
        a <- pairs[[kind]][1]
        b <- pairs[[kind]][2]
        e_a <- get_mean(est, s, a, y)
        e_b <- get_mean(est, s, b, y)
        s_a <- get_mean(sim, s, a, y)
        s_b <- get_mean(sim, s, b, y)
        q <- stats::quantile(s_a - s_b, probs, names = FALSE)
        ratio <- if (fam[[y]] == "gaussian") rep(NA_real_, 3) else
          c(e_a / e_b, stats::quantile(s_a / s_b, probs, names = FALSE))
        rows[[length(rows) + 1L]] <- data.frame(
          scenario = sc_names[s], to = y, effect = kind, estimate = e_a - e_b, lower = q[1],
          upper = q[2], ratio = ratio[1], ratio_lower = ratio[2], ratio_upper = ratio[3],
          std_estimate = (e_a - e_b) / sds[[y]], std_lower = q[1] / sds[[y]],
          std_upper = q[2] / sds[[y]], stringsAsFactors = FALSE)
      }
    }
  }
  if (!length(rows)) {
    abort_input("No scenario changes a variable with a path to the responses.", call = call)
  }
  out <- do.call(rbind, rows)
  out$level <- level
  out$interval <- "confidence"
  out$method <- "g_computation"
  out$uncertainty <- "parameter"
  rownames(out) <- NULL
  expected <- do.call(rbind, expected)
  rownames(expected) <- NULL
  attr(out, "expected") <- expected
  attr(out, "n_draws") <- n_draws
  attr(out, "n_sim") <- n_u
  attr(out, "random") <- random
  attr(out, "seed") <- seed
  out
}

# Values of the variables of one stressor or covariate (the column itself, or
# the indicators of its levels) for a row of values, or their reference (0, or
# the first level) when the row does not give it.
sem_term_set <- function(name, row, type, factors, call = sys.call(-1)) {
  given <- !is.null(row) && name %in% names(row)
  if (type == "numeric") {
    x <- if (given) row[[name]][1] else 0
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x)) {
      abort_input(sprintf("The value of '%s' must be a number.", name), call = call)
    }
    return(stats::setNames(x, name))
  }
  f <- factors[[name]]
  lev <- if (given) as.character(row[[name]][1]) else f$reference
  if (!lev %in% f$levels) {
    abort_input(sprintf("'%s' is not a level of '%s' (levels: %s).", lev, name,
                        format_items(quote_items(f$levels), max = Inf)), call = call)
  }
  out <- stats::setNames(rep(0, length(f$variables)), unname(f$variables))
  if (lev != f$reference) out[[f$variables[[lev]]]] <- 1
  out
}
