test_that("to_mkin() gives the values in the format of mkin", {
  e <- ws_exposure("river")
  md <- to_mkin(e)
  expect_named(md, c("name", "time", "value"))
  expect_identical(unique(md$name), c("parent_w", "parent_s", "M1_w", "M1_s"))
  info <- attr(md, "cosmet")
  expect_identical(info$names$substance, c("parent", "parent", "M1", "M1"))
  expect_identical(info$names$compartment, c("water", "sediment", "water", "sediment"))
  expect_identical(info$unit, "% applied")
  # Values with a number only: censored, omitted and missing ones are left out
  usable <- e$data$value_status %in% c("measured", "zero", "substituted")
  expect_identical(nrow(md), sum(usable))
  pw <- e$data[usable & e$data$substance == "parent" & e$data$compartment == "water", ]
  expect_equal(sort(md$value[md$name == "parent_w"]), sort(pw$value))
  # One compartment: the variables are named after the substances
  m1 <- to_mkin(e, compartments = "water")
  expect_identical(unique(m1$name), c("parent", "M1"))
  # Own codes
  m2 <- to_mkin(e, substances = "parent", compartment_codes = c(water = "wc", sediment = "sed"))
  expect_identical(unique(m2$name), c("parent_wc", "parent_sed"))
})

test_that("from_mkin() reads an mkin dataset back", {
  e <- ws_exposure("river")
  md <- to_mkin(e)
  back <- from_mkin(md)
  expect_named(back, c("substance", "compartment", "time", "replicate", "value"))
  expect_identical(nrow(back), nrow(md))
  expect_setequal(paste(back$substance, back$compartment),
                  c("parent water", "parent sediment", "M1 water", "M1 sediment"))
  expect_equal(back$value, md$value)
  expect_true(all(back$replicate %in% 1:2))
  # Without codes, a single compartment, water
  plain <- data.frame(name = rep(c("parent", "m1"), each = 2), time = c(0, 1, 0, 1),
                      value = c(100, 50, 0, 20))
  p <- from_mkin(plain)
  expect_identical(unique(p$compartment), "water")
  expect_identical(unique(p$substance), c("parent", "m1"))
})

test_that("from_mkin() brings back the endpoints of an mkin fit", {
  skip_if_not_installed("mkin")
  e <- ws_exposure("river")
  md <- to_mkin(e)
  mod <- mkin::mkinmod(parent_w = mkin::mkinsub("SFO", c("parent_s", "M1_w")),
                       parent_s = mkin::mkinsub("SFO", c("parent_w", "M1_s")),
                       M1_w = mkin::mkinsub("SFO", "M1_s"),
                       M1_s = mkin::mkinsub("SFO", "M1_w"), quiet = TRUE)
  f <- mkin::mkinfit(mod, md[md$value > 0, ], quiet = TRUE)
  r <- from_mkin(f, data = md)
  expect_s3_class(r, "meso_mkin")
  ep <- mkin::endpoints(f)
  expect_equal(r$endpoints$dt50, ep$distimes$DT50)
  expect_equal(r$endpoints$chi2_err, 100 * mkin::mkinerrmin(f)[r$endpoints$variable, "err.min"])
  expect_identical(r$endpoints$substance, c("parent", "parent", "M1", "M1"))
  expect_identical(nrow(r$formation), 6L)
  expect_true(all(r$formation$ff > 0 & r$formation$ff < 1))
  # The curves pass through the fitted values of mkin
  cv <- r$curves[r$curves$variable == "parent_w", ]
  ft <- r$fitted[r$fitted$variable == "parent_w", ]
  expect_equal(stats::approx(cv$time, cv$fit, xout = 30)$y,
               ft$fitted[ft$time == 30][1], tolerance = 1e-3)
  # The parent rates agree with the two-compartment model of cosmet
  w <- fit_water_sediment(e)
  p <- stats::setNames(w$parameters$estimate, w$parameters$parameter)
  expect_equal(p[["k_water"]] + p[["r_water_sediment"]],
               r$parameters$estimate[r$parameters$parameter == "k_parent_w"],
               tolerance = 0.01)
  # Not a snapshot: the last digits depend on the version of mkin
  expect_output(print(r), "Formation fractions")
  expect_output(print(r), "parent_w -> parent_s")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("viridisLite")
  expect_s3_class(plot_kinetics(r), "ggplot")
})

test_that("from_mkin() and to_mkin() check their input", {
  e <- ws_exposure("river")
  expect_error(from_mkin(list(a = 1)), "mkin fit", class = "cosmet_error_input")
  expect_error(to_mkin(e, substances = "M9"), class = "cosmet_error_input")
  expect_error(to_mkin(e, period = 2), "from 1 to 1", class = "cosmet_error_input")
  expect_error(to_mkin(meso_exposure_small()), "choose one with `treatment`",
               class = "cosmet_error_input")
})
