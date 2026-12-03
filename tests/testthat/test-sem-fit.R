# fit_sem() and prune_sem()

test_that("the final model of Amador et al. (2024) is reproduced", {
  skip_if_not_installed("lavaan")
  m <- sem_model(sem_data_2024(), structure = "none", paths = amador2024_paths())
  fit <- fit_sem(m, engine = "lavaan", repeated = "ignore")
  expect_s3_class(fit, "meso_sem")
  f <- fit$fit
  # chi-squared 27.43 with the unrounded counts of the article; the counts of
  # azoxy are rounded to one decimal
  expect_equal(unname(f[c("chisq", "df", "p_value")]), c(27.438, 19, 0.0951), tolerance = 1e-3)
  expect_equal(unname(f[c("cfi", "rmsea", "srmr", "gfi", "agfi")]),
               c(0.953, 0.096, 0.103, 0.954, 0.839), tolerance = 2e-3)
  co <- fit$coefficients
  std <- function(from, to, type = "regression") {
    i <- co$type == type & ((co$from == from & co$to == to) |
                              (type == "covariance" & co$from == to & co$to == from))
    co$std_estimate[i]
  }
  # Figure 7 of the article
  expect_equal(std("concentration", "macrozooplankton"), -0.52, tolerance = 0.005 / 0.52)
  expect_equal(std("lake", "macrozooplankton"), 0.28, tolerance = 0.006 / 0.28)
  expect_equal(std("concentration", "herbivores"), -0.39, tolerance = 0.005 / 0.39)
  expect_equal(std("concentration", "detritivores"), -0.46, tolerance = 0.005 / 0.46)
  expect_equal(std("lake", "detritivores"), -0.71, tolerance = 0.005 / 0.71)
  expect_equal(std("concentration", "decomposition"), -0.65, tolerance = 0.005 / 0.65)
  expect_equal(abs(std("lake", "decomposition")), 0.35, tolerance = 0.006 / 0.35)
  expect_equal(std("lake", "periphyton"), 0.43, tolerance = 0.005 / 0.43)
  expect_equal(std("herbivores", "predators", "covariance"), 0.64, tolerance = 0.005 / 0.64)
  expect_equal(std("macrozooplankton", "phytoplankton", "covariance"), 0.40,
               tolerance = 0.006 / 0.4)
  expect_equal(std("macrozooplankton", "microzooplankton", "covariance"), 0.48,
               tolerance = 0.005 / 0.48)
  expect_equal(fit$r2$r2[fit$r2$variable == "detritivores"], 0.717, tolerance = 2e-3)
  expect_identical(fit$settings$n, 48L)
  expect_output(print(fit), "df = 19")
  expect_output(print(summary(fit)), "R-squared")
})

test_that("the covariances of amador2024_paths() are those that lavaan added", {
  skip_if_not_installed("lavaan")
  sd <- sem_data_2024()
  d <- sd$data
  regs <- c("macrozooplankton ~ concentration + lake", "herbivores ~ concentration",
            "detritivores ~ concentration + lake", "decomposition ~ concentration + lake",
            "periphyton ~ concentration + lake")
  # the 20 covariances of the script of the article, with lavaan's defaults
  script <- c("detritivores ~~ herbivores", "detritivores ~~ microzooplankton",
              "detritivores ~~ predators", "detritivores ~~ macrozooplankton",
              "detritivores ~~ phytoplankton", "herbivores ~~ predators",
              "herbivores ~~ macrozooplankton", "herbivores ~~ microzooplankton",
              "herbivores ~~ phytoplankton", "predators ~~ macrozooplankton",
              "predators ~~ microzooplankton", "predators ~~ phytoplankton",
              "macrozooplankton ~~ phytoplankton", "macrozooplankton ~~ microzooplankton",
              "microzooplankton ~~ phytoplankton", "macrophytes ~~ periphyton",
              "macrophytes ~~ phytoplankton", "macrophytes ~~ herbivores",
              "periphyton ~~ herbivores", "periphyton ~~ phytoplankton")
  ref <- suppressWarnings(suppressMessages(
    lavaan::sem(paste(c(regs, script), collapse = "\n"), data = d)))
  fit <- fit_sem(sem_model(sd, structure = "none", paths = amador2024_paths()),
                 engine = "lavaan", repeated = "ignore")
  expect_equal(unname(fit$fit["chisq"]), unname(lavaan::fitMeasures(ref, "chisq")),
               tolerance = 1e-6)
  pt <- lavaan::parTable(ref)
  pt <- pt[pt$free > 0 & pt$op == "~~" & pt$lhs != pt$rhs, ]
  key <- function(a, b) paste(pmin(a, b), pmax(a, b))
  p <- amador2024_paths()
  p <- p[p$type == "covariance", ]
  expect_setequal(key(p$from, p$to), key(pt$lhs, pt$rhs))
})

test_that("the internal scaling does not change the estimates", {
  skip_if_not_installed("lavaan")
  sd <- sem_data_sim()
  m <- sem_model(sd, structure = "none", paths = data.frame(
    from = c("concentration", "concentration", "m", "y"), to = c("m", "y", "y", "z")))
  fit <- fit_sem(m, engine = "lavaan")
  ref <- lavaan::sem("m ~ concentration\ny ~ concentration + m\nz ~ y", data = sd$data)
  pe <- lavaan::parameterEstimates(ref, standardized = TRUE)
  pe <- pe[pe$op == "~", ]
  co <- fit$coefficients
  k <- match(paste(pe$lhs, pe$rhs), paste(co$to, co$from))
  expect_equal(co$estimate[k], pe$est, tolerance = 1e-5)
  expect_equal(co$std_error[k], pe$se, tolerance = 1e-4)
  expect_equal(co$std_estimate[k], pe$std.all, tolerance = 1e-5)
  expect_equal(unname(fit$fit["chisq"]), unname(lavaan::fitMeasures(ref, "chisq")),
               tolerance = 1e-6)
  # standardized coefficients = estimate x sd(from) / sd(to) of the engine
  expect_equal(co$estimate * fit$sds[co$from] / fit$sds[co$to], co$std_estimate,
               tolerance = 1e-6, ignore_attr = TRUE)
  V <- lavaan::lavInspect(ref, "vcov")
  nm <- rownames(fit$vcov)
  expect_equal(unname(fit$vcov), unname(V[nm, nm]), tolerance = 1e-4)
})

test_that("repeated samples need a decision", {
  sd <- sem_data_sim(times = c(7, 14))
  m <- sem_model(sd, structure = "none", paths = data.frame(
    from = c("concentration", "m"), to = c("m", "y")))
  expect_error(fit_sem(m, engine = "lavaan"), "repeated", class = "cosmet_error_input")
  expect_error(fit_sem(m), "engine", class = "cosmet_error_input")
  expect_error(fit_sem(m, engine = "lavaan", repeated = "random"), "piecewiseSEM",
               class = "cosmet_error_input")
  expect_error(fit_sem(m, engine = "piecewiseSEM", repeated = "cluster"), "lavaan",
               class = "cosmet_error_input")
  one <- sem_model(sem_data_sim(), structure = "none",
                   paths = data.frame(from = "concentration", to = "m"))
  expect_error(fit_sem(one, engine = "lavaan", repeated = "cluster"),
               "more than one row", class = "cosmet_error_input")
})

test_that("cluster-robust standard errors with lavaan", {
  skip_if_not_installed("lavaan")
  sd <- sem_data_sim(times = c(7, 14))
  m <- sem_model(sd, structure = "none", paths = data.frame(
    from = c("concentration", "concentration", "m", "y"), to = c("m", "y", "y", "z")))
  f0 <- fit_sem(m, engine = "lavaan", repeated = "ignore")
  f1 <- fit_sem(m, engine = "lavaan", repeated = "cluster")
  expect_equal(f1$coefficients$estimate, f0$coefficients$estimate, tolerance = 1e-5)
  expect_false(isTRUE(all.equal(f1$coefficients$std_error, f0$coefficients$std_error)))
  expect_true(all(c("scaling_factor", "chisq", "cfi") %in% names(f1$fit)))
  expect_output(print(f1), "scaled")
})

test_that("piecewiseSEM fits each regression as lm() or lme() would", {
  skip_if_not_installed("piecewiseSEM")
  skip_if_not_installed("nlme")
  sd <- sem_data_sim()
  paths <- data.frame(from = c("concentration", "concentration", "m", "y", "m"),
                      to = c("m", "y", "y", "z", "z"),
                      type = c(rep("regression", 4), "covariance"))
  m <- sem_model(sd, structure = "none", paths = paths)
  fit <- fit_sem(m, engine = "piecewiseSEM")
  co <- fit$coefficients
  ly <- stats::lm(y ~ concentration + m, data = sd$data)
  expect_equal(co$estimate[co$from == "m" & co$to == "y"], unname(stats::coef(ly)["m"]))
  expect_equal(co$std_error[co$from == "m" & co$to == "y"],
               unname(sqrt(diag(stats::vcov(ly)))["m"]))
  expect_equal(fit$r2$r2[fit$r2$variable == "y"], summary(ly)$r.squared, tolerance = 1e-6)
  expect_identical(co$type[5], "covariance")
  expect_true(all(c("fisher_c", "fisher_df", "fisher_p", "chisq", "aic") %in% names(fit$fit)))
  expect_true(nrow(fit$dsep) >= 1L)
  # random intercepts
  sd2 <- sem_data_sim(times = c(7, 14))
  m2 <- sem_model(sd2, structure = "none", paths = paths[1:4, ])
  fit2 <- fit_sem(m2, engine = "piecewiseSEM", repeated = "random")
  ref <- nlme::lme(y ~ concentration + m, random = ~ 1 | mesocosm, data = sd2$data,
                   method = "ML")
  co2 <- fit2$coefficients
  expect_equal(co2$estimate[co2$from == "m" & co2$to == "y"], unname(nlme::fixef(ref)["m"]),
               tolerance = 1e-6)
  expect_false(anyNA(fit2$r2$r2_conditional))
  ref_c <- piecewiseSEM::fisherC(fit2$object)
  expect_equal(unname(fit2$fit["fisher_c"]), as.numeric(ref_c$Fisher.C), tolerance = 1e-3)
  expect_output(print(fit2), "Fisher's C")
})

test_that("piecewiseSEM needs a regression for every response", {
  skip_if_not_installed("piecewiseSEM")
  m <- sem_model(sem_data_2024(), structure = "none", paths = amador2024_paths())
  expect_error(fit_sem(m, engine = "piecewiseSEM", repeated = "ignore"), "at least one regression",
               class = "cosmet_error_input")
})

test_that("prune_sem() removes the paths that are not significant, one at a time", {
  skip_if_not_installed("lavaan")
  sd <- sem_data_2024()
  fit <- fit_sem(sem_model(sd, structure = "saturated"), engine = "lavaan",
                 repeated = "ignore")
  pr <- prune_sem(fit)
  expect_identical(pr$pruning$step, seq_len(nrow(pr$pruning)))
  expect_true(all(pr$pruning$p_value >= 0.05))
  reg <- pr$coefficients[pr$coefficients$type == "regression", ]
  expect_true(all(reg$p_value < 0.05))
  expect_identical(sum(pr$coefficients$type == "covariance"), 36L)
  # the first removed is the least significant path of the saturated model
  co <- fit$coefficients[fit$coefficients$type == "regression", ]
  expect_identical(pr$pruning$to[1], co$to[which.max(co$p_value)])
  expect_output(print(pr), "Pruned")
})

test_that("prune_sem() keeps the last regression of a response with piecewiseSEM", {
  skip_if_not_installed("piecewiseSEM")
  sd <- sem_data_sim()
  m <- sem_model(sd, structure = "none", paths = data.frame(
    from = c("concentration", "concentration", "m", "concentration", "y"),
    to = c("m", "y", "y", "z", "z")))
  fit <- fit_sem(m, engine = "piecewiseSEM")
  pr <- prune_sem(fit, alpha = 0.05)
  reg <- pr$coefficients[pr$coefficients$type == "regression", ]
  expect_true(all(c("m", "y", "z") %in% reg$to))
})
