# plot_sem()

test_that("plot_sem() draws a fitted model and a hypothesis", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("lavaan")
  sd <- sem_data_2024()
  m <- sem_model(sd, structure = "none", paths = amador2024_paths())
  fit <- fit_sem(m, engine = "lavaan", repeated = "ignore")
  p <- plot_sem(fit, labels = c(concentration = "Azoxystrobin"))
  expect_s3_class(p, "ggplot")
  b <- ggplot2::ggplot_build(p)
  # nodes: every variable, the groups on top, the endpoints at the bottom
  nodes <- p$layers[[length(p$layers)]]$data
  expect_setequal(nodes$variable, c(m$settings$exogenous, m$settings$responses))
  expect_true(all(nodes$y[nodes$variable %in% c("phytoplankton", "predators")] == 2))
  expect_true(all(nodes$y[nodes$variable == "decomposition"] == 0))
  expect_match(nodes$label[nodes$variable == "concentration"], "^Azoxystrobin$")
  expect_match(nodes$label[nodes$variable == "detritivores"], "R² = 0.72")
  # only the significant paths, labelled with their standardized coefficients
  labs <- p$layers[[length(p$layers) - 1L]]$data
  expect_true("−0.52**" %in% labs$label)
  expect_identical(nrow(labs), sum(fit$coefficients$significant))
  sat <- fit_sem(sem_model(sd, structure = "saturated"), engine = "lavaan",
                 repeated = "ignore")
  pall <- plot_sem(sat, show = "all", covariances = FALSE)
  labs2 <- pall$layers[[length(pall$layers) - 1L]]$data
  expect_identical(nrow(labs2), 18L)
  expect_true("dotted" %in% labs2$linetype)
  # a model without fit
  pm <- plot_sem(m)
  expect_s3_class(pm, "ggplot")
  expect_null(ggplot2::ggplot_build(pm)$plot$labels$title)
})

test_that("plot_sem() takes a layout", {
  skip_if_not_installed("ggplot2")
  sd <- sem_data_sim()
  m <- sem_model(sd, structure = "none", paths = data.frame(
    from = c("concentration", "m", "y"), to = c("m", "y", "z")))
  lay <- data.frame(variable = c("concentration", "m", "y", "z"), x = c(0, 1, 2, 3), y = 0)
  p <- plot_sem(m, layout = lay)
  nodes <- p$layers[[length(p$layers)]]$data
  expect_identical(nodes$x, c(0, 1, 2, 3))
  expect_error(plot_sem(m, layout = lay[-1, ]), "no position", class = "cosmet_error_input")
  expect_error(plot_sem(1), "fit_sem", class = "cosmet_error_input")
  expect_error(plot_sem(m, colours = "red"), "two colours", class = "cosmet_error_input")
})

test_that("plot_sem() needs ggplot2", {
  local_mocked_bindings(is_installed = function(pkg) FALSE)
  sd <- sem_data_sim()
  m <- sem_model(sd, structure = "none", paths = data.frame(from = "concentration", to = "m"))
  expect_error(plot_sem(m), "ggplot2", class = "cosmet_error_missing_package")
})

test_that("the engines need their packages", {
  local_mocked_bindings(is_installed = function(pkg) FALSE)
  sd <- sem_data_sim()
  m <- sem_model(sd, structure = "none", paths = data.frame(from = "concentration", to = "m"))
  expect_error(fit_sem(m, engine = "lavaan"), "lavaan", class = "cosmet_error_missing_package")
  expect_error(fit_sem(m, engine = "piecewiseSEM"), "piecewiseSEM",
               class = "cosmet_error_missing_package")
})
