test_that("kinetic fits are drawn with their data", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("viridisLite")
  e <- ws_exposure("river")
  k <- fit_kinetics(e, models = c("SFO", "FOMC"), compartment = c("water", "sediment"))
  p <- plot_kinetics(k)
  expect_s3_class(p, "ggplot")
  expect_no_warning(ggplot2::ggplot_build(p))
  expect_no_warning(ggplot2::ggplot_build(plot_kinetics(k, show = "residuals")))
  expect_no_warning(ggplot2::ggplot_build(plot_kinetics(k, scale = "log", models = "SFO")))
  m <- fit_kinetics(e, models = "SFO", metabolite = "M1", compartment = "water")
  b <- ggplot2::ggplot_build(plot_kinetics(m))
  expect_identical(nrow(b$layout$layout), 2L)
  w <- fit_water_sediment(e)
  expect_no_warning(ggplot2::ggplot_build(plot_kinetics(w)))
  # Censored values are drawn at their upper limit
  ce <- fit_kinetics(ws_exposure("river", below_limit = "censored"), models = "SFO",
                     compartment = "water")
  expect_no_warning(ggplot2::ggplot_build(plot_kinetics(ce)))
  expect_error(plot_kinetics(k, models = "DFOP"), "did not fit",
               class = "cosmet_error_input")
  expect_error(plot_kinetics(e), "fit_kinetics()", class = "cosmet_error_input")
  expect_error(plot_kinetics(k, show = "both"), class = "cosmet_error_input")
})

test_that("the mass balance adds up the compartments", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("viridisLite")
  e <- ws_exposure("pond")
  p <- plot_mass_balance(e)
  b <- ggplot2::ggplot_build(p)
  bars <- b$plot$layers[[1]]$data
  total <- b$plot$layers[[3]]$data
  # The recovery at each time is the sum of the means of the parts
  sums <- tapply(bars$value, bars$pos, sum)
  expect_equal(as.numeric(sums[as.character(total$pos)]), total$value)
  d <- e$data[e$data$time == 7 & !is.na(e$data$value), ]
  expect_equal(total$value[total$pos == which(sort(unique(e$data$time)) == 7)],
               sum(tapply(d$value, paste(d$substance, d$compartment), mean)))
  expect_error(plot_mass_balance(azoxy_exposure_lake()), "percentage unit",
               class = "cosmet_error_input")
})

test_that("kinetic plots explain how to install a missing package", {
  local_mocked_bindings(is_installed = function(pkg) FALSE)
  k <- fit_kinetics(ws_exposure("river"), models = "SFO", compartment = "water")
  expect_error(plot_kinetics(k), class = "cosmet_error_missing_package")
  expect_error(plot_mass_balance(ws_exposure("river")),
               class = "cosmet_error_missing_package")
})
