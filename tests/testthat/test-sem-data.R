# sem_data() and sem_model()

test_that("sem_data() builds one row per sample with the variables", {
  sd <- sem_data_2024()
  expect_s3_class(sd, "meso_sem_data")
  expect_identical(nrow(sd$data), 48L)
  expect_identical(sort(unique(sd$data$time)), c(7, 21))
  expect_identical(sd$variables$role[1:2], c("exposure", "covariate"))
  expect_identical(sd$variables$variable[sd$variables$role == "response"],
                   c("herbivores", "detritivores", "predators", "phytoplankton",
                     "microzooplankton", "macrozooplankton", "decomposition", "macrophytes",
                     "periphyton"))
  # ln(x + 1) of the totals
  tot <- group_totals(azoxy_communities()["zooplankton"], amador2024_groups,
                      measure = "abundance")
  v <- tot$value[tot$group == "macrozooplankton" & tot$mesocosm == "S-20-2" & tot$time == 21]
  expect_equal(sd$data$macrozooplankton[sd$data$mesocosm == "S-20-2" & sd$data$time == 21],
               log1p(v))
  f <- azoxy_functions
  v2 <- f$value[f$tank == "W-2-3" & f$day == 7 & f$endpoint == "decomposition"]
  expect_equal(sd$data$decomposition[sd$data$mesocosm == "W-2-3" & sd$data$time == 7],
               log1p(v2))
  expect_identical(sd$data$lake[sd$data$mesocosm == "W-2-3"], c(1, 1))
  expect_identical(sd$diagnostics$n_incomplete, 0L)
  expect_output(print(sd), "48 samples")
})

test_that("A can differ between variables and NA leaves a variable as it is", {
  d <- meso_data(make_sem_sim(), control = "0", zero_fill = FALSE,
                 treatment_col = "concentration", concentration_col = "concentration")
  sd <- sem_data(d, A = c(m = 2, y = NA, z = 1))
  raw <- sem_data(d)
  expect_equal(sd$data$m, log1p(2 * raw$data$m))
  expect_identical(sd$data$y, raw$data$y)
  expect_identical(sd$variables$transform[sd$variables$variable == "y"], "none")
  expect_error(sem_data(d, A = c(m = 2)), "Missing: y, z", class = "cosmet_error_input")
  expect_error(sem_data(d, A = -1), "positive", class = "cosmet_error_input")
})

test_that("the exposure and covariates can be tables", {
  d <- meso_data(make_sem_sim(), control = "0", zero_fill = FALSE,
                 treatment_col = "concentration", concentration_col = "concentration")
  des <- d$design
  ex <- data.frame(mesocosm = des$mesocosm, log_conc = log10(des$concentration + 1))
  cv <- data.frame(mesocosm = des$mesocosm, shaded = des$concentration > 2)
  sd <- sem_data(d, exposure = ex, covariates = cv)
  expect_identical(sd$settings$exposure, "log_conc")
  expect_identical(sd$variables$role[sd$variables$variable == "log_conc"], "exposure")
  expect_identical(sd$data$shaded, as.numeric(sd$data$concentration > 2))
  expect_error(sem_data(d, exposure = ex[-1, ]), "no row for mesocosm M",
               class = "cosmet_error_input")
  # two stressors: the interactions must be said
  expect_error(sem_data(d, exposure = cbind(ex, other = des$concentration > 2)),
               "interactions", class = "cosmet_error_input")
  expect_error(sem_data(d, exposure = cbind(ex, other = 1), interactions = FALSE),
               "same value in every sample", class = "cosmet_error_input")
  expect_error(sem_data(d, covariates = data.frame(mesocosm = des$mesocosm, m = 1)),
               "name of another variable", class = "cosmet_error_input")
})

test_that("only the samples in all the sources are kept", {
  sim <- make_sem_sim()
  a <- meso_data(sim[sim$taxon != "z", ], control = "0", zero_fill = FALSE,
                 treatment_col = "concentration", concentration_col = "concentration")
  b <- meso_data(sim[sim$taxon == "z" & sim$mesocosm != "M1", ], control = "0",
                 zero_fill = FALSE, treatment_col = "concentration",
                 concentration_col = "concentration")
  sd <- sem_data(list(a, b))
  expect_identical(nrow(sd$data), 29L)
  expect_identical(sd$diagnostics$dropped$mesocosm, "M1")
})

test_that("sem_data() rejects names that a model cannot use", {
  d <- data.frame(mesocosm = c("C1", "T1"), time = 1, treatment = c("c", "t"),
                  taxon = "Daphnia magna", value = c(1, 2), concentration = c(0, 1))
  md <- meso_data(d, control = "c", zero_fill = FALSE, concentration_col = "concentration")
  expect_error(sem_data(md), "Daphnia.magna", class = "cosmet_error_input")
  sim <- make_sem_sim()
  a <- meso_data(sim, control = "0", zero_fill = FALSE, treatment_col = "concentration",
                 concentration_col = "concentration")
  expect_error(sem_data(list(a, a)), "more than one source", class = "cosmet_error_input")
  expect_error(sem_data(a, times = 99), "No sample at time 99", class = "cosmet_error_input")
  expect_error(sem_data(list(1)), "group_totals", class = "cosmet_error_input")
  tot <- group_totals(list(zooplankton = azoxy_communities()$zooplankton),
                      amador2024_groups, measure = "abundance")
  expect_error(sem_data(tot[0, ]), "has no rows", class = "cosmet_error_input")
  expect_error(sem_data(list(zoo = tot[0, ], sim = a)), "in element 'zoo'",
               class = "cosmet_error_input")
})

test_that("the saturated model has every path and no degree of freedom", {
  sd <- sem_data_2024()
  m <- sem_model(sd, structure = "saturated")
  expect_s3_class(m, "meso_sem_model")
  expect_identical(sum(m$paths$type == "regression"), 18L)
  expect_identical(sum(m$paths$type == "covariance"), 36L)
  expect_identical(m$settings$df, 0L)
  expect_output(print(m), "Degrees of freedom \\(covariance-based fit\\): 0")
})

test_that("the final model of the article has 19 degrees of freedom", {
  p <- amador2024_paths()
  expect_identical(as.vector(table(p$type)), c(26L, 9L))
  m <- sem_model(sem_data_2024(), structure = "none", paths = p)
  expect_identical(m$settings$df, 19L)
  expect_identical(nrow(m$paths), 35L)
  p2 <- amador2024_paths(exposure = "twa", habitat = "habitat")
  expect_true(all(c("twa", "habitat") %in% p2$from))
})

test_that("the food-web structure follows the links in the direction given", {
  sd <- sem_data_2024()
  links <- data.frame(resource_group = c("phytoplankton", "microzooplankton", "herbivores",
                                         "herbivores"),
                      consumer_group = c("macrozooplankton", "macrozooplankton", "predators",
                                         "herbivores"))
  td <- sem_model(sd, structure = "foodweb", links = links, direction = "top_down")
  fw <- td$paths[td$paths$origin == "foodweb", ]
  expect_identical(fw$from, c("macrozooplankton", "macrozooplankton", "predators"))
  expect_identical(fw$to, c("phytoplankton", "microzooplankton", "herbivores"))
  bu <- sem_model(sd, structure = "foodweb", links = links, direction = "bottom_up")
  fw2 <- bu$paths[bu$paths$origin == "foodweb", ]
  expect_identical(fw2$from, fw$to)
  expect_identical(sum(td$paths$type == "covariance"), 0L)
  expect_error(sem_model(sd, structure = "foodweb", links = links), "direction",
               class = "cosmet_error_input")
  expect_error(sem_model(sd, structure = "foodweb", direction = "top_down"), "links",
               class = "cosmet_error_input")
})

test_that("sem_model() refuses cycles and paths it cannot fit", {
  sd <- sem_data_2024()
  cyc <- data.frame(resource_group = c("phytoplankton", "macrozooplankton"),
                    consumer_group = c("macrozooplankton", "phytoplankton"))
  expect_error(sem_model(sd, structure = "foodweb", links = cyc, direction = "top_down"),
               "cycle", class = "cosmet_error_input")
  expect_error(sem_model(sd, structure = "foodweb", direction = "top_down",
                         links = data.frame(resource = "phytoplankton", consumer = "fish")),
               "fish", class = "cosmet_error_input")
  expect_error(sem_model(sd, structure = "none",
                         paths = data.frame(from = "phytoplankton", to = "lake")),
               "exogenous variable 'lake'", class = "cosmet_error_input")
  expect_error(sem_model(sd, structure = "none",
                         paths = data.frame(from = "lake", to = "phytoplankton",
                                            type = "covariance")),
               "Residual covariances join responses only", class = "cosmet_error_input")
  expect_error(sem_model(sd), "structure", class = "cosmet_error_input")
  expect_error(sem_model(sd, structure = "none"), "no path", class = "cosmet_error_input")
  expect_error(sem_model(sd, structure = "saturated", exogenous = "time"), "not a variable",
               class = "cosmet_error_input")
})

test_that("repeated paths count once", {
  sd <- sem_data_sim()
  m <- sem_model(sd, structure = "none", paths = data.frame(
    from = c("concentration", "concentration", "y", "z"),
    to = c("m", "m", "z", "y"), type = c("regression", "regression", "covariance",
                                         "covariance")))
  expect_identical(nrow(m$paths), 2L)
})
