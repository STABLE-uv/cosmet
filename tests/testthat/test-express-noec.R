test_that("a NOEC is expressed in each exposure metric", {
  e <- azoxy_exposure_lake()
  r <- express_noec(e, noec = 2)
  expect_identical(r$metric, c("nominal", "initial", "maximum", "twa", "twa", "twa"))
  expect_identical(r$window, c(NA, NA, NA, 7, 21, 28))
  expect_true(all(r$relation == "="))
  x <- e$data[e$data$treatment == "2" & e$data$period >= 1L & !is.na(e$data$value), ]
  key <- paste(x$time, x$timing)
  means <- tapply(x$value, key, mean)
  first <- x[order(x$elapsed, x$time), ][1, ]
  expect_equal(r$value[r$metric == "initial"],
               unname(means[paste(first$time, first$timing)]))
  expect_equal(r$value[r$metric == "maximum"], max(means))
  tw <- calc_twa(e, windows = c(7, 21, 28))
  expect_equal(r$value[r$metric == "twa"], tw$twa[tw$treatment == "2"])
  expect_equal(r$pct_nominal, 100 * r$value / 2)
  expect_identical(r$label[1], "2")
})

test_that("NOECs below or above the tested range keep their relation", {
  e <- azoxy_exposure_lake()
  macro <- azoxy_macro()
  noec <- derive_noec(test_control(macro, method = "dunnett"), pre_times = -7)
  r <- express_noec(e, noec)
  below <- r[grepl("^<", r$noec_label), ]
  if (nrow(below) > 0L) {
    expect_true(all(below$relation == "<"))
    expect_true(all(startsWith(below$label, "<")))
    expect_true(all(below$nominal == min(e$design$concentration[e$design$concentration > 0])))
  }
  exact <- r[r$relation == "=", ]
  expect_true(all(exact$nominal == as.numeric(exact$noec_label)))
})

test_that("model metrics use the fitted curves", {
  e <- azoxy_exposure_lake()
  k <- fit_kinetics(e, models = "SFO")
  r <- express_noec(e, noec = 20, method = "model", fit = k)
  tw <- calc_twa(e, windows = c(7, 21, 28), method = "model", fit = k)
  expect_equal(r$value[r$metric == "twa"], tw$twa[tw$treatment == "20"])
})

test_that("express_noec() checks its input", {
  e <- azoxy_exposure_lake()
  expect_error(express_noec(e), "`noec` is missing", class = "cosmet_error_input")
  expect_error(express_noec(e, noec = 3), "not nominal concentrations",
               class = "cosmet_error_input")
  expect_error(express_noec(e, noec = "2"), class = "cosmet_error_input")
  no_conc <- meso_exposure(make_exposure(), control = "0", applications = c(0, 14),
                           treatment_col = "concentration", timing_col = "timing")
  expect_error(express_noec(no_conc, noec = 1), "no nominal concentrations",
               class = "cosmet_error_input")
})
