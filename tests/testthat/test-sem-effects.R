# sem_effects()

sim_fit <- function(engine = "lavaan") {
  sd <- sem_data_sim()
  m <- sem_model(sd, structure = "none", paths = data.frame(
    from = c("concentration", "concentration", "m", "y"), to = c("m", "y", "y", "z")))
  fit_sem(m, engine = engine)
}

test_that("the effects are the products along the paths", {
  skip_if_not_installed("lavaan")
  fit <- sim_fit()
  e <- sem_effects(fit, n_draws = 500)
  b <- stats::setNames(fit$coefficients$estimate,
                       paste0(fit$coefficients$to, "~", fit$coefficients$from))
  ez <- e[e$to == "z", ]
  expect_identical(ez$effect, c("path", "path", "indirect", "total"))
  expect_identical(ez$path[1:2], c("concentration -> y -> z", "concentration -> m -> y -> z"))
  expect_equal(ez$estimate[1], b[["y~concentration"]] * b[["z~y"]])
  expect_equal(ez$estimate[2], b[["m~concentration"]] * b[["y~m"]] * b[["z~y"]])
  expect_equal(ez$estimate[4], ez$estimate[1] + ez$estimate[2])
  ey <- e[e$to == "y", ]
  expect_identical(ey$effect, c("direct", "path", "indirect", "total"))
  expect_equal(ey$estimate[4], b[["y~concentration"]] + b[["m~concentration"]] * b[["y~m"]])
  # total effects = (I - B)^-1 - I
  vars <- c("concentration", "m", "y", "z")
  B <- matrix(0, 4, 4, dimnames = list(vars, vars))
  for (nm in names(b)) {
    p <- strsplit(nm, "~")[[1]]
    B[p[1], p[2]] <- b[[nm]]
  }
  T <- solve(diag(4) - B) - diag(4)
  tot <- e[e$effect == "total", ]
  expect_equal(tot$estimate, unname(T[tot$to, "concentration"]))
  # standardized: x sd(from) / sd(to)
  expect_equal(e$std_estimate, e$estimate * fit$sds[e$from] / fit$sds[e$to],
               ignore_attr = TRUE)
  expect_true(all(e$lower <= e$estimate & e$estimate <= e$upper))
  expect_identical(unique(e$method), "monte_carlo")
})

test_that("Monte Carlo intervals collapse without uncertainty and are reproducible", {
  skip_if_not_installed("lavaan")
  fit <- sim_fit()
  fit0 <- fit
  fit0$vcov[] <- 0
  e0 <- sem_effects(fit0, n_draws = 200)
  expect_equal(e0$lower, e0$estimate)
  expect_equal(e0$upper, e0$estimate)
  e1 <- sem_effects(fit, n_draws = 300, seed = 4)
  e2 <- sem_effects(fit, n_draws = 300, seed = 4)
  expect_identical(e1, e2)
  # the random stream of the session is not touched
  set.seed(42)
  r1 <- stats::runif(1)
  set.seed(42)
  sem_effects(fit, n_draws = 300, seed = 4)
  r2 <- stats::runif(1)
  expect_identical(r1, r2)
})

test_that("the interval of an indirect effect is the percentile of the products", {
  skip_if_not_installed("lavaan")
  fit <- sim_fit()
  e <- sem_effects(fit, from = "concentration", to = "z", n_draws = 20000, seed = 3)
  nm <- c("m~concentration", "y~m", "z~y")
  V <- fit$vcov[nm, nm]
  b <- stats::setNames(fit$coefficients$estimate,
                       paste0(fit$coefficients$to, "~", fit$coefficients$from))[nm]
  sims <- withr::with_seed(11, {
    z <- matrix(stats::rnorm(20000 * 3), ncol = 3) %*% chol(V)
    (z[, 1] + b[1]) * (z[, 2] + b[2]) * (z[, 3] + b[3])
  })
  q <- stats::quantile(sims, c(0.025, 0.975), names = FALSE)
  row <- e[e$path %in% "concentration -> m -> y -> z", ]
  expect_equal(c(row$lower, row$upper), q, tolerance = 0.05)
})

test_that("piecewiseSEM effects use independent blocks of coefficients", {
  skip_if_not_installed("piecewiseSEM")
  fit <- sim_fit("piecewiseSEM")
  V <- fit$vcov
  expect_identical(V["z~y", "y~m"], 0)
  e <- sem_effects(fit, n_draws = 500)
  expect_true(all(c("direct", "path", "indirect", "total") %in% e$effect))
})

test_that("sem_effects() checks its inputs", {
  skip_if_not_installed("lavaan")
  fit <- sim_fit()
  expect_error(sem_effects(fit, from = "w"), "not a variable", class = "cosmet_error_input")
  expect_error(sem_effects(fit, from = "z"), "No regression starts", class = "cosmet_error_input")
  expect_error(sem_effects(fit, from = "y", to = "m"), "No path goes",
               class = "cosmet_error_input")
  expect_error(sem_effects(fit, n_draws = 10), "n_draws", class = "cosmet_error_input")
  expect_error(sem_effects(list()), "fit_sem", class = "cosmet_error_input")
})
