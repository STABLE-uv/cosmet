# Structural equation models with responses of other families

# sem_data() of simulated responses (columns of `df` other than mesocosm, time
# and treatment), with the stressors of `exposure` by treatment.
glmm_sem_data <- function(df, exposure, control, ...) {
  resp <- setdiff(names(df), c("mesocosm", "time", "treatment"))
  long <- do.call(rbind, lapply(resp, function(r) {
    data.frame(taxon = r, mesocosm = df$mesocosm, treatment = df$treatment, time = df$time,
               value = df[[r]], stringsAsFactors = FALSE)
  }))
  md <- meso_data(long, treatment_col = "treatment", control = control, zero_fill = FALSE)
  sem_data(md, exposure = exposure, ...)
}

# A mediator M (Poisson) and an outcome Y (Poisson) of a 0/1 stressor x.
glmm_chain <- function(n = 60, seed = 11) {
  withr::with_seed(seed, {
    x <- rep(0:1, each = n / 2)
    m <- stats::rpois(n, exp(2 + 0.7 * x))
    y <- stats::rpois(n, exp(0.5 + 0.05 * m - 0.3 * x))
  })
  df <- data.frame(mesocosm = sprintf("m%03d", seq_len(n)), time = 1,
                   treatment = ifelse(x == 1, "T", "C"), M = m, Y = y)
  sd <- glmm_sem_data(df, data.frame(treatment = c("C", "T"), x = c(0, 1)), control = "C")
  sem_model(sd, structure = "none",
            paths = data.frame(from = c("x", "x", "M"), to = c("M", "Y", "Y")))
}

# Gaussian A -> B and a Poisson Y, with random intercepts and two stressors.
glmm_mixed <- function(seed = 12) {
  nm <- 30
  nt <- 3
  withr::with_seed(seed, {
    x <- rep(0:1, length.out = nm)
    h <- rep(c(0, 0, 1, 1), length.out = nm)
    g <- expand.grid(i = seq_len(nm), time = seq_len(nt))
    u <- stats::rnorm(nm, 0, 0.3)
    a <- 1 + 0.8 * x[g$i] + u[g$i] + stats::rnorm(nrow(g), 0, 0.5)
    b <- 2 - 0.5 * a + 0.3 * h[g$i] + stats::rnorm(nrow(g), 0, 0.5)
    y <- stats::rpois(nrow(g), exp(1 + 0.3 * b - 0.2 * x[g$i]))
  })
  df <- data.frame(mesocosm = sprintf("m%02d", g$i), time = g$time,
                   treatment = paste0("T", x[g$i], h[g$i]), A = a, B = b, Y = y)
  ex <- data.frame(treatment = c("T00", "T10", "T01", "T11"), x = c(0, 1, 0, 1),
                   h = c(0, 0, 1, 1))
  sd <- glmm_sem_data(df, ex, control = "T00", interactions = TRUE)
  sem_model(sd, structure = "none",
            paths = data.frame(from = c("x", "A", "h", "x_x_h", "B", "x"),
                               to = c("A", "B", "B", "B", "Y", "Y")))
}

test_that("fit_sem() validates the families", {
  skip_if_not_installed("piecewiseSEM", "2.3.0")
  skip_if_not_installed("glmmTMB")
  m <- glmm_chain()
  expect_error(fit_sem(m, engine = "piecewiseSEM", family = c(M = "counts")),
               "not a family of fit_sem", class = "cosmet_error_input")
  expect_error(fit_sem(m, engine = "piecewiseSEM", family = c(Z = "poisson")),
               "not a response of the model", class = "cosmet_error_input")
  expect_error(fit_sem(m, engine = "piecewiseSEM", family = "poisson"),
               "named vector or list", class = "cosmet_error_input")
  skip_if_not_installed("lavaan")
  expect_error(fit_sem(m, engine = "lavaan", family = c(M = "poisson")),
               "lavaan fits Gaussian", class = "cosmet_error_input")
})

test_that("fit_sem() checks that the values suit the family", {
  skip_if_not_installed("piecewiseSEM", "2.3.0")
  skip_if_not_installed("glmmTMB")
  m <- glmm_chain()
  bad <- m
  bad$data$data$M <- bad$data$data$M + 0.5
  expect_error(fit_sem(bad, engine = "piecewiseSEM", family = c(M = "poisson")),
               "not whole numbers", class = "cosmet_error_input")
  expect_error(fit_sem(m, engine = "piecewiseSEM", family = c(Y = "gamma")),
               "zeros or negative", class = "cosmet_error_input")
  expect_error(fit_sem(m, engine = "piecewiseSEM", family = c(Y = "beta")),
               "outside \\(0, 1\\)", class = "cosmet_error_input")
  expect_error(fit_sem(m, engine = "piecewiseSEM", family = c(M = "binomial")),
               "other than 0 and 1", class = "cosmet_error_input")
  # a transformed response cannot have another family
  df <- m$data$data
  long <- data.frame(taxon = "M", mesocosm = df$mesocosm, treatment = df$treatment,
                     time = df$time, value = df$M)
  md <- meso_data(long, treatment_col = "treatment", control = "C", zero_fill = FALSE)
  sd <- sem_data(md, exposure = data.frame(treatment = c("C", "T"), x = c(0, 1)), A = 1)
  m2 <- sem_model(sd, structure = "none", paths = data.frame(from = "x", to = "M"))
  expect_error(fit_sem(m2, engine = "piecewiseSEM", family = c(M = "poisson")),
               "original scale", class = "cosmet_error_input")
})

test_that("each family is fitted by glmmTMB with its link", {
  skip_if_not_installed("piecewiseSEM", "2.3.0")
  skip_if_not_installed("glmmTMB")
  n <- 400
  withr::with_seed(3, {
    x <- rep(0:1, each = n / 2)
    mu <- exp(1 + 0.5 * x)
    p <- stats::plogis(-0.5 + 0.8 * x)
    df <- data.frame(mesocosm = sprintf("m%03d", seq_len(n)), time = 1,
                     treatment = ifelse(x == 1, "T", "C"),
                     cnt = stats::rnbinom(n, size = 3, mu = mu),
                     dens = stats::rgamma(n, shape = 4, rate = 4 / mu),
                     prop = stats::rbeta(n, p * 20, (1 - p) * 20),
                     pres = stats::rbinom(n, 1, p))
  })
  sd <- glmm_sem_data(df, data.frame(treatment = c("C", "T"), x = c(0, 1)), control = "C")
  m <- sem_model(sd, structure = "none",
                 paths = data.frame(from = "x", to = c("cnt", "dens", "prop", "pres")))
  fam <- c(cnt = "negative_binomial", dens = "gamma", prop = "beta", pres = "binomial")
  fit <- suppressWarnings(fit_sem(m, engine = "piecewiseSEM", family = fam))
  expect_s3_class(fit, "meso_sem")
  expect_identical(fit$settings$family[names(fam)], fam)
  co <- fit$coefficients
  b <- stats::setNames(co$estimate, co$to)
  expect_equal(unname(b[c("cnt", "dens", "prop", "pres")]), c(0.5, 0.5, 0.8, 0.8),
               tolerance = 0.5)
  # the same estimates as glmmTMB alone
  direct <- glmmTMB::glmmTMB(prop ~ x, data = fit$data, family = glmmTMB::beta_family())
  expect_equal(b[["prop"]], unname(glmmTMB::fixef(direct)$cond[["x"]]), tolerance = 1e-8)
  # dispersions of the structural equations
  eq <- fit$equations
  expect_equal(eq$cnt$dispersion, 3, tolerance = 0.5)
  expect_equal(eq$dens$dispersion, 0.5, tolerance = 0.2)
  expect_equal(eq$prop$dispersion, 20, tolerance = 0.3)
  expect_identical(eq$pres$dispersion, 1)
  expect_identical(vapply(eq, `[[`, character(1), "link"),
                   c(cnt = "log", dens = "log", prop = "logit", pres = "logit")[names(eq)])
  # standardized: observed-empirical (log and logit links) and latent-theoretical (binomial)
  eta <- stats::predict(direct, type = "link")
  r <- stats::cor(fit$data$prop, stats::predict(direct, type = "response"))
  expect_equal(co$std_estimate[co$to == "prop"],
               b[["prop"]] * stats::sd(fit$data$x) * r / stats::sd(eta), tolerance = 1e-8)
  pres <- glmmTMB::glmmTMB(pres ~ x, data = fit$data, family = stats::binomial())
  sd_lt <- sqrt(stats::var(stats::predict(pres, type = "link")) + pi^2 / 3)
  expect_equal(co$std_estimate[co$to == "pres"], b[["pres"]] * stats::sd(fit$data$x) / sd_lt,
               tolerance = 1e-8)
  expect_output(print(fit), "Families \\(others Gaussian\\)")
  expect_output(print(summary(fit)), "link scale")
})

test_that("the standardized coefficients of Poisson responses are those of piecewiseSEM", {
  skip_if_not_installed("piecewiseSEM", "2.3.0")
  skip_if_not_installed("glmmTMB")
  fit <- fit_sem(glmm_chain(), engine = "piecewiseSEM", family = c(M = "poisson", Y = "poisson"))
  ps <- suppressWarnings(piecewiseSEM::coefs(fit$object, standardize = "scale"))
  std <- as.numeric(ps$Std.Estimate)
  k <- match(paste(fit$coefficients$from, fit$coefficients$to), paste(ps$Predictor, ps$Response))
  expect_equal(round(fit$coefficients$std_estimate, 4), round(std[k], 4))
})

test_that("the tests of directed separation are those of piecewiseSEM", {
  skip_if_not_installed("piecewiseSEM", "2.3.0")
  skip_if_not_installed("glmmTMB")
  skip_if_not_installed("nlme")
  m <- glmm_mixed()
  p <- m$paths
  m <- new_meso_sem_model(p[!(p$from == "x" & p$to == "Y"), ], m$data, m$settings)
  fit <- fit_sem(m, engine = "piecewiseSEM", repeated = "random", family = c(Y = "poisson"))
  ps <- suppressWarnings(piecewiseSEM::dSep(fit$object, conserve = TRUE, .progressBar = FALSE))
  expect_identical(fit$dsep$claim, as.character(ps$Independ.Claim))
  expect_equal(fit$dsep$p_value, as.numeric(ps$P.Value), tolerance = 1e-6)
  expect_equal(fit$dsep$statistic, as.numeric(ps$Crit.Value), tolerance = 1e-4)
})

test_that("claims are tested in both directions and the chi-squared is then not given", {
  skip_if_not_installed("piecewiseSEM", "2.3.0")
  skip_if_not_installed("glmmTMB")
  n <- 80
  withr::with_seed(5, {
    x <- rep(0:1, each = n / 2)
    df <- data.frame(mesocosm = sprintf("m%03d", seq_len(n)), time = 1,
                     treatment = ifelse(x == 1, "T", "C"),
                     a = stats::rpois(n, exp(2 + 0.5 * x)), b = stats::rpois(n, exp(2 - 0.3 * x)))
  })
  sd <- glmm_sem_data(df, data.frame(treatment = c("C", "T"), x = c(0, 1)), control = "C")
  m <- sem_model(sd, structure = "none", paths = data.frame(from = "x", to = c("a", "b")))
  fit <- fit_sem(m, engine = "piecewiseSEM", family = c(a = "poisson", b = "poisson"))
  # one claim (a independent of b given x), the smaller p-value of its two tests
  expect_identical(nrow(fit$dsep), 1L)
  expect_identical(fit$fit[["fisher_df"]], 2)
  expect_true(is.na(fit$fit[["chisq"]]))
  expect_match(fit$diagnostics$engine_messages, "both directions")
  expect_false(is.na(fit$fit[["aic"]]))
  expect_output(print(fit), "Fisher's C = ")
  # with a Gaussian response the claim has one direction and the chi-squared is given
  fit2 <- fit_sem(m, engine = "piecewiseSEM", family = c(a = "poisson"))
  expect_false(is.na(fit2$fit[["chisq"]]))
})

test_that("sem_effects() gives effects on the link scale only through Gaussian responses", {
  skip_if_not_installed("piecewiseSEM", "2.3.0")
  skip_if_not_installed("glmmTMB")
  skip_if_not_installed("nlme")
  fit <- fit_sem(glmm_mixed(), engine = "piecewiseSEM", repeated = "random",
                 family = c(Y = "poisson"))
  e <- sem_effects(fit, from = "x", to = "Y", n_draws = 500)
  co <- fit$coefficients
  b <- function(f, t) co$estimate[co$from == f & co$to == t]
  expect_equal(e$estimate[e$effect == "path"], b("x", "A") * b("A", "B") * b("B", "Y"))
  expect_equal(e$estimate[e$effect == "direct"], b("x", "Y"))
  expect_identical(unique(e$scale), "link")
  expect_identical(unique(sem_effects(fit, from = "x", to = "B", n_draws = 500)$scale), "data")
  # through a Poisson mediator, refused
  fit2 <- fit_sem(glmm_chain(), engine = "piecewiseSEM", family = c(M = "poisson", Y = "poisson"))
  expect_error(sem_effects(fit2), "only through Gaussian responses",
               class = "cosmet_error_input")
  expect_identical(sem_effects(fit2, to = "M", n_draws = 200)$scale, c("link", "link"))
})

test_that("simulated effects match the exact Poisson formula", {
  skip_if_not_installed("piecewiseSEM", "2.3.0")
  skip_if_not_installed("glmmTMB")
  fit <- fit_sem(glmm_chain(), engine = "piecewiseSEM", family = c(M = "poisson", Y = "poisson"))
  a <- fit$equations$M$coef
  b <- fit$equations$Y$coef
  lambda <- function(x) exp(a[["(Intercept)"]] + a[["x"]] * x)
  # E[exp(b M)] for M ~ Poisson(lambda) is exp(lambda (exp(b) - 1))
  ey <- function(x_y, x_m) {
    exp(b[["(Intercept)"]] + b[["x"]] * x_y) * exp(lambda(x_m) * (exp(b[["M"]]) - 1))
  }
  e <- sem_scenarios(fit, data.frame(scenario = "T", x = 1), n_draws = 100, n_sim = 20000)
  expect_identical(unique(e$method), "g_computation")
  ex <- attr(e, "expected")
  expect_equal(ex$reference[ex$to == "M"], lambda(0), tolerance = 1e-10)
  expect_equal(ex$value[ex$to == "M"], lambda(1), tolerance = 1e-10)
  expect_equal(ex$reference[ex$to == "Y"], ey(0, 0), tolerance = 0.01)
  expect_equal(ex$value[ex$to == "Y"], ey(1, 1), tolerance = 0.01)
  y <- e[e$to == "Y", ]
  expect_equal(y$ratio[y$effect == "direct"], ey(1, 0) / ey(0, 0), tolerance = 0.01)
  expect_equal(y$ratio[y$effect == "indirect"], ey(1, 1) / ey(1, 0), tolerance = 0.01)
  # differences add up and ratios multiply
  expect_equal(y$estimate[y$effect == "total"],
               sum(y$estimate[y$effect %in% c("direct", "indirect")]))
  expect_equal(y$ratio[y$effect == "total"],
               prod(y$ratio[y$effect %in% c("direct", "indirect")]))
  expect_true(all(y$lower <= y$estimate & y$estimate <= y$upper))
  expect_identical(attr(e, "n_sim"), 20040L)
})

test_that("simulated effects of Gaussian responses are those of the linear model", {
  skip_if_not_installed("piecewiseSEM", "2.3.0")
  skip_if_not_installed("glmmTMB")
  skip_if_not_installed("nlme")
  m <- glmm_mixed()
  lin <- fit_sem(m, engine = "piecewiseSEM", repeated = "random")
  gen <- fit_sem(m, engine = "piecewiseSEM", repeated = "random", family = c(Y = "poisson"))
  sc <- data.frame(scenario = c("x", "h", "both"), x = c(1, 0, 1), h = c(0, 1, 1))
  a <- sem_scenarios(lin, sc, n_draws = 200)
  g <- sem_scenarios(gen, sc, n_draws = 200, random = "marginal")
  key <- function(d) paste(d$scenario, d$to, d$effect)
  ga <- g[g$to != "Y", ]
  aa <- a[a$to != "Y", ]
  expect_setequal(key(ga), key(aa))
  expect_equal(ga$estimate[match(key(aa), key(ga))], aa$estimate, tolerance = 1e-10)
  expect_true(all(is.na(ga$ratio)))
  # main and interaction multiply to the total
  yb <- g[g$to == "Y" & g$scenario == "both", ]
  expect_equal(yb$ratio[yb$effect == "total"],
               prod(yb$ratio[yb$effect %in% c("main", "interaction")]))
  # random intercepts: a choice is needed; with a log link the ratios do not change
  expect_error(sem_scenarios(gen, sc, n_draws = 200), "`random` is missing",
               class = "cosmet_error_input")
  gc <- sem_scenarios(gen, sc, n_draws = 200, random = "conditional")
  tot <- function(d) d[d$to == "Y" & d$effect == "total", ]
  expect_equal(tot(gc)$ratio, tot(g)$ratio, tolerance = 0.01)
  expect_false(isTRUE(all.equal(tot(gc)$estimate, tot(g)$estimate)))
  expect_identical(attr(gc, "random"), "conditional")
  # a response gets the same effects whatever other responses are asked for
  gy <- sem_scenarios(gen, sc, to = "Y", n_draws = 200, random = "marginal")
  expect_equal(gy$estimate, g$estimate[g$to == "Y"])
  expect_equal(gy$lower, g$lower[g$to == "Y"])
})

test_that("compare_sem(), prune_sem() and multigroup fits keep the families", {
  skip_if_not_installed("piecewiseSEM", "2.3.0")
  skip_if_not_installed("glmmTMB")
  m <- glmm_chain(n = 80)
  fp <- fit_sem(m, engine = "piecewiseSEM", family = c(M = "poisson", Y = "poisson"))
  fg <- fit_sem(m, engine = "piecewiseSEM")
  expect_error(compare_sem(poisson = fp, gaussian = fg), "same family",
               class = "cosmet_error_input")
  pr <- prune_sem(fp, candidates = "all")
  expect_identical(pr$settings$family, fp$settings$family)
  m$data$data$half <- rep(c("a", "b"), length.out = nrow(m$data$data))
  m$data$settings$by <- "half"
  m$data$settings$by_levels <- c("a", "b")
  mg <- fit_sem(m, engine = "piecewiseSEM", family = c(M = "poisson", Y = "poisson"),
                group = "half")
  expect_s3_class(mg, "meso_sem_multigroup")
  expect_identical(mg$fits$a$settings$family, c(M = "poisson", Y = "poisson"))
  e <- sem_scenarios(mg, data.frame(x = 1), to = "Y", n_draws = 100, n_sim = 200)
  expect_setequal(unique(e$group), c("a", "b"))
  expect_identical(unique(e$method), "g_computation")
})

test_that("the Hermann et al. (2024) data sets are consistent", {
  expect_identical(dim(hermann2024), c(23688L, 10L))
  expect_false(anyNA(hermann2024$value))
  expect_true(all(hermann2024$value >= 0))
  # one treatment per mesocosm, the same in the communities and the functions
  trt <- unique(rbind(hermann2024[c("mesocosm", "treatment")],
                      hermann2024_functions[c("mesocosm", "treatment")]))
  expect_identical(nrow(trt), 24L)
  expect_true(all(table(trt$treatment) == 4L))
  # the replicate number of a code is the rank of its mesocosm number in its treatment
  codes <- unique(hermann2024[c("code", "mesocosm", "treatment")])
  rank_in <- stats::ave(as.integer(sub("M", "", codes$mesocosm)), codes$treatment, FUN = rank)
  expect_identical(as.integer(sub("^.*[A-Z]", "", codes$code)), as.integer(rank_in))
  expect_identical(levels(hermann2024$temperature), c("ambient", "elevated", "heatwaves"))
  expect_setequal(unique(hermann2024$imidacloprid), c(0, 1))
  expect_identical(sum(is.na(hermann2024_functions$value)), 2L)
  expect_true(all(hermann2024_functions$value > 0 & hermann2024_functions$value < 1,
                  na.rm = TRUE))
  expect_setequal(paste(hermann2024_traits$community, hermann2024_traits$taxon),
                  unique(paste(hermann2024$community, hermann2024$taxon)))
  expect_identical(sum(hermann2024_traits$taxon_group == "insects"), 17L)
})
