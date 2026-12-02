test_that("the analytic solution solves the two-compartment model", {
  # Central differences of the closed form against the right-hand side of
  # FOCUS (2014) Box 10-2.
  m0 <- 100
  kw <- 0.05
  ks <- 0.02
  rws <- 0.1
  rsw <- 0.01
  t <- c(0.5, 3, 10, 40, 90)
  h <- 1e-5
  f <- function(z) ws_curves(z, m0, kw, ks, rws, rsw)
  dw <- (f(t + h)$water - f(t - h)$water) / (2 * h)
  ds <- (f(t + h)$sediment - f(t - h)$sediment) / (2 * h)
  now <- f(t)
  expect_equal(dw, -(kw + rws) * now$water + rsw * now$sediment, tolerance = 1e-6)
  expect_equal(ds, rws * now$water - (ks + rsw) * now$sediment, tolerance = 1e-6)
  expect_equal(f(0)$water, m0)
  expect_equal(f(0)$sediment, 0)
  # Without back transfer the water declines as SFO with kw + rws
  expect_equal(ws_curves(t, m0, kw, ks, rws, 0)$water, m0 * exp(-(kw + rws) * t))
})

test_that("fit_water_sediment() agrees with mkin on FOCUS dataset F", {
  skip_if_not_installed("mkin")
  f <- mkin::FOCUS_2006_F
  e <- meso_exposure(f, control = NULL, applications = 0, mesocosm_col = NULL,
                     treatment_col = NULL, time_col = "time", value_col = "value",
                     compartment_col = "name", unit = "% applied")
  w <- fit_water_sediment(e, substance = "value")
  mod <- mkin::mkinmod(water = mkin::mkinsub("SFO", "sediment"),
                       sediment = mkin::mkinsub("SFO", "water"), quiet = TRUE)
  m <- suppressWarnings(mkin::mkinfit(mod, f[f$name != "system", ], quiet = TRUE))
  # summary() warns about the standard error of the back transfer, at its bound
  bp <- suppressWarnings(summary(m))$bpar[, "Estimate"]
  ref <- c(k_water = bp[["k_water"]] * (1 - bp[["f_water_to_sediment"]]),
           r_water_sediment = bp[["k_water"]] * bp[["f_water_to_sediment"]],
           k_sediment = bp[["k_sediment"]] * (1 - bp[["f_sediment_to_water"]]))
  est <- stats::setNames(w$parameters$estimate, w$parameters$parameter)
  # Same least-squares problem: the estimates agree to the precision of the
  # optimisers (1e-4 relative); cosmet must not find a worse optimum.
  expect_lte(w$endpoints$rss, sum(m$data$residual^2) * (1 + 1e-6))
  expect_equal(est[names(ref)], ref, tolerance = 1e-4)
  # The back transfer is not distinguishable from 0 in these data
  expect_lt(est[["r_sediment_water"]], 1e-3)
  err <- mkin::mkinerrmin(m)
  expect_equal(w$endpoints$chi2_err_water, 100 * err["water", "err.min"], tolerance = 1e-3)
  expect_equal(w$endpoints$chi2_err_sediment, 100 * err["sediment", "err.min"],
               tolerance = 1e-3)
})

test_that("fit_water_sediment() gives the FOCUS values for dataset F", {
  skip_if_not_installed("mkin")
  f <- mkin::FOCUS_2006_F
  e <- meso_exposure(f, control = NULL, applications = 0, mesocosm_col = NULL,
                     treatment_col = NULL, time_col = "time", value_col = "value",
                     compartment_col = "name", unit = "% applied")
  w <- fit_water_sediment(e, substance = "value", back_transfer = FALSE)$endpoints
  # Level P-II without back transfer, as reported by FOCUS for this dataset:
  # DegT50 of 27.9 d in the water and 9.54 d in the sediment (0.5 % tolerance,
  # the rounding of the report).
  expect_equal(w$degt50_water, 27.9, tolerance = 0.005)
  expect_equal(w$degt50_sediment, 9.54, tolerance = 0.005)
  expect_true(is.na(w$p_back_transfer))
})

test_that("fit_water_sediment() recovers the simulated rates", {
  w <- fit_water_sediment(ws_exposure("river"))
  e <- w$endpoints
  expect_s3_class(w, "meso_water_sediment")
  expect_identical(e$status, "ok")
  # True values of data-raw/water_sediment.R: k_w 0.06, k_s 0.02
  expect_equal(e$degt50_water, log(2) / 0.06, tolerance = 0.15)
  expect_equal(e$degt50_sediment, log(2) / 0.02, tolerance = 0.15)
  # Coherent endpoints: dissipation from the water is faster than degradation
  # in it, and the system DT50 lies between the two DegT50.
  expect_lt(e$dist50_water, e$degt50_water)
  expect_gt(e$dt50_system, e$degt50_water)
  expect_lt(e$dt50_system, e$degt50_sediment)
  expect_lte(e$dt50_system_lower, e$dt50_system)
  expect_gte(e$dt50_system_upper, e$dt50_system)
  # The largest amount in the sediment is the maximum of the fitted curve
  p <- stats::setNames(w$parameters$estimate, w$parameters$parameter)
  s_at <- function(t) {
    ws_curves(t, p[["m0"]], p[["k_water"]], p[["k_sediment"]], p[["r_water_sediment"]],
              p[["r_sediment_water"]])$sediment
  }
  expect_equal(s_at(e$t_max_sediment), e$max_sediment, tolerance = 1e-8)
  expect_gt(e$max_sediment, s_at(e$t_max_sediment - 0.5))
  expect_gt(e$max_sediment, s_at(e$t_max_sediment + 0.5))
  expect_equal(e$max_sediment_pct, 100 * e$max_sediment / p[["m0"]])
  pr <- stats::predict(w, times = c(0, 20))
  expect_identical(sort(unique(pr$compartment)), c("sediment", "water", "water+sediment"))
  sys <- pr$fit[pr$compartment == "water+sediment"]
  expect_equal(sys, pr$fit[pr$compartment == "water"] + pr$fit[pr$compartment == "sediment"])
  expect_snapshot(print(w))
})

test_that("fit_water_sediment() checks its arguments", {
  e <- ws_exposure()
  expect_error(fit_water_sediment(e, substance = "M9"), "not in `x`",
               class = "cosmet_error_input")
  expect_error(fit_water_sediment(e, water = "sediment"), "must differ",
               class = "cosmet_error_input")
  expect_error(fit_water_sediment(e, sediment = "soil"), "not in `x`",
               class = "cosmet_error_input")
  only_water <- meso_exposure_small()
  expect_error(fit_water_sediment(only_water), class = "cosmet_error_input")
})
