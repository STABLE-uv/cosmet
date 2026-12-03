# Structural equation models of other designs: several stressors,
# interactions, lags, multigroup fits, scenarios and comparisons.

ms_totals <- function(communities = c("phytoplankton", "zooplankton", "macroinvertebrates")) {
  counts <- lapply(stats::setNames(communities, communities), function(cm) {
    d <- multistress[multistress$community == cm, ]
    meso_data(d, control = "C", zero_fill = FALSE, unit = unique(d$unit))
  })
  rules <- list(phytoplankton = rule_community("phytoplankton"),
                zooplankton = rule_size(0.005, c("microzooplankton", "macrozooplankton")),
                macroinvertebrates = rule_trait("ffg"))
  group_totals(counts, assign_groups(multistress_traits, rules[communities]),
               measure = "abundance")
}
ms_stressors <- function() unique(multistress[c("treatment", "insecticide", "temperature")])

# small data with known values: two mesocosms per treatment, three times
toy_meso <- function() {
  d <- expand.grid(mesocosm = sprintf("m%d", 1:8), time = c(1, 2, 3), stringsAsFactors = FALSE)
  d$treatment <- rep(c("C", "A", "B", "AB"), each = 2)[match(d$mesocosm, sprintf("m%d", 1:8))]
  d$taxon <- "y"
  d$value <- seq_len(nrow(d))
  meso_data(d, control = "C", zero_fill = FALSE)
}

test_that("stressors by treatment: numbers stay, categories become indicators", {
  tot <- ms_totals("zooplankton")
  st <- ms_stressors()
  expect_error(sem_data(tot, exposure = st), "interactions", class = "cosmet_error_input")
  sd <- sem_data(tot, exposure = st, interactions = FALSE)
  v <- sd$variables
  expect_identical(v$variable[v$role == "exposure"],
                   c("insecticide", "temperature_elevated", "temperature_heatwave"))
  expect_identical(v$source[v$role == "exposure"], c("table", "indicator", "indicator"))
  expect_identical(v$level[v$variable == "temperature_heatwave"], "heatwave")
  expect_identical(sd$settings$factors$temperature$reference, "ambient")
  expect_identical(sd$settings$terms$name, c("insecticide", "temperature"))
  k <- match(sd$data$treatment, st$treatment)
  expect_equal(sd$data$insecticide, st$insecticide[k])
  expect_equal(sd$data$temperature_heatwave, as.numeric(st$temperature[k] == "heatwave"))
  # text instead of a factor: the first value is the reference
  st2 <- st
  st2$temperature <- as.character(st2$temperature)
  st2 <- st2[order(st2$temperature != "heatwave"), ]
  sd2 <- sem_data(tot, exposure = st2, interactions = FALSE)
  expect_identical(sd2$settings$factors$temperature$reference, "heatwave")
  # one stressor: no question about interactions
  expect_silent(sem_data(tot, exposure = st[c("treatment", "insecticide")]))
})

test_that("interactions add products of the stressors and of their subsets", {
  tot <- ms_totals("zooplankton")
  st <- ms_stressors()
  sd <- sem_data(tot, exposure = st, interactions = TRUE)
  p <- sd$variables[sd$variables$role == "interaction", ]
  expect_identical(p$variable, c("insecticide_x_temperature_elevated",
                                 "insecticide_x_temperature_heatwave"))
  expect_identical(p$of, c("insecticide:temperature_elevated", "insecticide:temperature_heatwave"))
  expect_equal(sd$data$insecticide_x_temperature_heatwave,
               sd$data$insecticide * sd$data$temperature_heatwave)
  # three stressors with a list: all the products of the subsets (a * b * c)
  st3 <- st
  st3$shade <- st3$treatment %in% c("C", "EI", "HI")
  sd3 <- sem_data(tot, exposure = st3,
                  interactions = list(c("insecticide", "temperature", "shade")))
  pv <- sd3$variables$variable[sd3$variables$role == "interaction"]
  expect_true(all(c("insecticide_x_shade", "temperature_heatwave_x_shade",
                    "insecticide_x_temperature_heatwave_x_shade") %in% pv))
  expect_identical(length(pv), 2L + 1L + 2L + 2L)
  expect_error(sem_data(tot, exposure = st, interactions = list(c("insecticide", "x"))),
               "'x' is not a column", class = "cosmet_error_input")
  expect_error(sem_data(tot, exposure = st, interactions = "yes"), "FALSE, TRUE or a list",
               class = "cosmet_error_input")
  # a product without samples (no treatment with both) is constant
  st_bad <- st
  st_bad$insecticide[st_bad$temperature == "heatwave"] <- 0
  expect_error(sem_data(tot, exposure = st_bad, interactions = TRUE),
               "insecticide_x_temperature_heatwave' has the same value",
               class = "cosmet_error_input")
})

test_that("tables by time and by sample, and their errors", {
  md <- toy_meso()
  temp <- data.frame(time = c(1, 2, 3), temp = c(10, 20, 15))
  sd <- sem_data(md, exposure = data.frame(treatment = c("C", "A", "B", "AB"),
                                           a = c(0, 1, 0, 1)),
                 covariates = temp)
  expect_equal(sd$data$temp, c(10, 20, 15)[match(sd$data$time, c(1, 2, 3))])
  smp <- data.frame(mesocosm = sd$data$mesocosm, time = sd$data$time, z = sd$data$y / 2)
  sd2 <- sem_data(md, exposure = data.frame(treatment = c("C", "A", "B", "AB"),
                                            a = c(0, 1, 0, 1)), covariates = smp)
  expect_equal(sd2$data$z, sd2$data$y / 2)
  expect_error(sem_data(md, exposure = data.frame(treatment = "C", mesocosm = "m1", a = 1)),
               "not both", class = "cosmet_error_input")
  expect_error(sem_data(md, exposure = data.frame(x = 1, a = 1)), "needs a column",
               class = "cosmet_error_input")
  expect_error(sem_data(md, exposure = data.frame(treatment = c("C", "A"), a = 0:1)),
               "no row for treatment B", class = "cosmet_error_input")
  expect_error(sem_data(md, exposure = data.frame(treatment = c("C", "A", "B", "AB"),
                                                  a = "x")),
               "single level", class = "cosmet_error_input")
})

test_that("lags take the earlier sample of each mesocosm", {
  md <- toy_meso()
  ex <- data.frame(treatment = c("C", "A", "B", "AB"), a = c(0, 1, 0, 1))
  sd <- sem_data(md, exposure = ex, lags = list(y = 1:2))
  d <- sd$data
  for (m in unique(d$mesocosm)) {
    x <- d[d$mesocosm == m, ]
    expect_equal(x$y_lag1, c(NA, x$y[1:2]))
    expect_equal(x$y_lag2, c(NA, NA, x$y[1]))
  }
  v <- sd$variables
  expect_identical(v$of[v$source == "lag"], c("y", "y"))
  expect_identical(v$lag[v$source == "lag"], c(1L, 2L))
  expect_identical(v$role[v$variable == "y_lag1"], "response")
  # before `times`: the lag of time 3 is the value of time 2
  sd3 <- sem_data(md, exposure = ex, lags = 1, times = 3)
  expect_equal(sd3$data$y_lag1, d$y[d$time == 2])
  # an earlier sample missing in a source leaves the lag unknown
  md2 <- toy_meso()
  md2$data <- md2$data[!(md2$data$mesocosm == "m1" & md2$data$time == 2), ]
  other <- toy_meso()
  other$data$taxon <- "w"
  sd4 <- sem_data(list(md2, other), exposure = ex, lags = list(w = 1))
  expect_true(is.na(sd4$data$w_lag1[sd4$data$mesocosm == "m1" & sd4$data$time == 3]))
  expect_identical(nrow(sd4$diagnostics$dropped), 1L)
  expect_error(sem_data(md, exposure = ex, lags = list(a = 1)), "changes between samples",
               class = "cosmet_error_input")
  expect_error(sem_data(md, exposure = ex, lags = 0.5), "positive whole",
               class = "cosmet_error_input")
})

test_that("`by` adds a grouping column that is not a variable", {
  tot <- ms_totals("zooplankton")
  per <- data.frame(time = c(-7, 7, 14, 21, 28, 42, 56),
                    period = c("before", rep("exposure", 4), "recovery", "recovery"))
  sd <- sem_data(tot, exposure = ms_stressors(), interactions = FALSE, by = per)
  expect_identical(sd$settings$by, "period")
  expect_identical(sd$settings$by_levels, c("before", "exposure", "recovery"))
  expect_false("period" %in% sd$variables$variable)
  expect_identical(sd$data$period, per$period[match(sd$data$time, per$time)])
  expect_error(sem_data(tot, exposure = ms_stressors(), interactions = FALSE,
                        by = cbind(per, other = 1)), "one column", class = "cosmet_error_input")
  expect_output(print(sd), "Groups \\(period\\)")
})

test_that("sem_model() takes direct effects, delayed paths and their lags", {
  tot <- ms_totals("zooplankton")
  st <- ms_stressors()
  sd <- sem_data(tot, exposure = st, interactions = FALSE, lags = list(macrozooplankton = 1),
                 times = c(7, 14, 21))
  links <- data.frame(resource = c("microzooplankton"), consumer = "macrozooplankton")
  expect_error(sem_model(sd, structure = "foodweb", links = links, direction = "top_down",
                         lag = 1), "autoregressive", class = "cosmet_error_input")
  m <- sem_model(sd, structure = "foodweb", links = links, direction = "top_down", lag = 1,
                 autoregressive = TRUE,
                 direct = data.frame(from = c("insecticide", "temperature"),
                                     to = c("macrozooplankton", "microzooplankton")))
  p <- m$paths
  expect_true(any(p$from == "macrozooplankton_lag1" & p$to == "microzooplankton" &
                    p$origin == "foodweb"))
  expect_true(any(p$from == "macrozooplankton_lag1" & p$to == "macrozooplankton" &
                    p$origin == "autoregressive"))
  ex <- p[p$origin == "exogenous", ]
  expect_setequal(paste(ex$from, ex$to), c("insecticide macrozooplankton",
                                           "temperature_elevated microzooplankton",
                                           "temperature_heatwave microzooplankton"))
  # the lag has no path to it: taken as given
  expect_identical(m$settings$predetermined, "macrozooplankton_lag1")
  expect_true("macrozooplankton_lag1" %in% m$settings$exogenous)
  expect_error(sem_model(sd, structure = "foodweb", links = links, direction = "bottom_up",
                         lag = 1, autoregressive = FALSE), "lag 1 of 'microzooplankton'",
               class = "cosmet_error_input")
  expect_error(sem_model(sd, structure = "saturated", lag = 1), "food-web paths",
               class = "cosmet_error_input")
  expect_error(sem_model(sd, structure = "foodweb", links = links, direction = "top_down",
                         direct = data.frame(from = "macrozooplankton", to = "x")),
               "not exogenous", class = "cosmet_error_input")
  # two lags of the same sample covary
  sd2 <- sem_data(tot, exposure = st, interactions = FALSE,
                  lags = list(macrozooplankton = 1, microzooplankton = 1), times = c(7, 14))
  m2 <- sem_model(sd2, structure = "foodweb",
                  links = data.frame(resource = "microzooplankton", consumer = "macrozooplankton"),
                  direction = "top_down", lag = 1, autoregressive = TRUE)
  cv <- m2$paths[m2$paths$type == "covariance", ]
  expect_identical(nrow(cv), 1L)
  expect_setequal(c(cv$from, cv$to), c("microzooplankton_lag1", "macrozooplankton_lag1"))
  expect_output(print(m2), "lag 1, autoregressive")
})

test_that("the delayed grazing of the simulation is recovered", {
  skip_if_not_installed("piecewiseSEM")
  skip_if_not_installed("nlme")
  tot <- ms_totals(c("phytoplankton", "zooplankton"))
  sd <- sem_data(tot, exposure = ms_stressors(), interactions = TRUE,
                 lags = list(macrozooplankton = 1, phytoplankton = 1),
                 times = c(7, 14, 21, 28), A = 1)
  m <- sem_model(sd, structure = "foodweb",
                 links = data.frame(resource = "phytoplankton", consumer = "macrozooplankton"),
                 direction = "top_down", lag = 1, autoregressive = TRUE,
                 responses = c("phytoplankton", "macrozooplankton"))
  f <- fit_sem(m, engine = "piecewiseSEM", repeated = "random")
  co <- f$coefficients
  b <- co$estimate[co$from == "macrozooplankton_lag1" & co$to == "phytoplankton"]
  expect_lt(abs(b - (-0.5)), 0.2)
  ar <- co$estimate[co$from == "macrozooplankton_lag1" & co$to == "macrozooplankton"]
  expect_lt(abs(ar - 0.5), 0.2)
  expect_gt(f$fit[["fisher_p"]], 0.05)
})

test_that("multigroup fits compare each regression between groups", {
  skip_if_not_installed("lavaan")
  tot <- ms_totals("macroinvertebrates")
  per <- data.frame(time = c(-7, 7, 14, 21, 28, 42, 56),
                    period = c("before", rep("exposure", 4), "recovery", "recovery"))
  sd <- sem_data(tot, exposure = ms_stressors()[c("treatment", "insecticide")], by = per,
                 times = c(7, 14, 21, 28, 42, 56), A = 1)
  m <- sem_model(sd, structure = "foodweb",
                 links = data.frame(resource = "grazers", consumer = "predators"),
                 direction = "bottom_up",
                 responses = c("grazers", "shredders", "predators"))
  mg <- fit_sem(m, engine = "lavaan", repeated = "ignore", group = "period")
  expect_s3_class(mg, "meso_sem_multigroup")
  expect_identical(names(mg$fits), c("exposure", "recovery"))
  expect_identical(unname(mg$settings$n), c(96L, 48L))
  # each group is the model fitted to its rows alone
  one <- m
  one$data$data <- sd$data[sd$data$period == "recovery", ]
  single <- fit_sem(one, engine = "lavaan", repeated = "ignore")
  expect_equal(mg$fits$recovery$coefficients$estimate, single$coefficients$estimate)
  # Wald test of equality: (b1 - b2)^2 / (se1^2 + se2^2)
  d <- mg$differences
  k <- d$from == "insecticide" & d$to == "shredders"
  c1 <- mg$fits$exposure$coefficients
  c2 <- mg$fits$recovery$coefficients
  r1 <- c1$from == "insecticide" & c1$to == "shredders"
  r2 <- c2$from == "insecticide" & c2$to == "shredders"
  w <- (c1$estimate[r1] - c2$estimate[r2])^2 / (c1$std_error[r1]^2 + c2$std_error[r2]^2)
  expect_equal(d$statistic[k], w)
  expect_lt(d$p_value[k], 0.001)
  expect_identical(names(mg$test), c("chisq", "df", "p_value"))
  expect_identical(unname(mg$test[["df"]]), as.numeric(sum(m$paths$type == "regression")))
  expect_output(print(mg), "Regressions that differ between groups")
  e <- sem_effects(mg, from = "insecticide", to = "predators", n_draws = 500)
  expect_identical(unique(e$group), c("exposure", "recovery"))
  expect_error(prune_sem(mg), "multigroup", class = "cosmet_error_input")
  expect_error(fit_sem(m, engine = "lavaan", group = "habitat"), "column of `by`",
               class = "cosmet_error_input")
  skip_if_not_installed("ggplot2")
  expect_error(plot_sem(mg), "x\\$fits", class = "cosmet_error_input")
})

test_that("multigroup fits work with piecewiseSEM and by time", {
  skip_if_not_installed("piecewiseSEM")
  skip_if_not_installed("nlme")
  tot <- ms_totals("macroinvertebrates")
  sd <- sem_data(tot, exposure = ms_stressors()[c("treatment", "insecticide")],
                 times = c(21, 56), A = 1)
  m <- sem_model(sd, structure = "foodweb",
                 links = data.frame(resource = "grazers", consumer = "predators"),
                 direction = "bottom_up", responses = c("grazers", "predators"))
  mg <- fit_sem(m, engine = "piecewiseSEM", group = "time")
  expect_identical(names(mg$fits), c("21", "56"))
  expect_null(mg$test)
  expect_identical(nrow(mg$differences), sum(m$paths$type == "regression"))
})

# a model with known coefficients: x, an indicator, their product, y1 and y2
toy_fit <- function() {
  set.seed(3)
  n <- 400
  d <- data.frame(mesocosm = sprintf("m%03d", seq_len(n)), time = 1,
                  treatment = sample(c("C", "A", "B", "AB"), n, replace = TRUE))
  d$x <- as.numeric(d$treatment %in% c("A", "AB"))
  d$w <- as.numeric(d$treatment %in% c("B", "AB"))
  d$y1 <- 1 + 2 * d$x - 1 * d$w + 1.5 * d$x * d$w + rnorm(n)
  d$y2 <- 0.5 * d$y1 + 1 * d$w + rnorm(n)
  long <- rbind(data.frame(d[c("mesocosm", "time", "treatment")], taxon = "y1", value = d$y1),
                data.frame(d[c("mesocosm", "time", "treatment")], taxon = "y2", value = d$y2))
  md <- meso_data(long, control = "C", zero_fill = FALSE)
  st <- data.frame(treatment = c("C", "A", "B", "AB"), x = c(0, 1, 0, 1),
                   cat = factor(c("no", "no", "yes", "yes"), levels = c("no", "yes")))
  sd <- sem_data(md, exposure = st, interactions = TRUE)
  m <- sem_model(sd, structure = "none", paths = data.frame(
    from = c("x", "cat_yes", "x_x_cat_yes", "y1", "cat_yes"),
    to = c("y1", "y1", "y1", "y2", "y2")))
  fit_sem(m, engine = "lavaan")
}

test_that("sem_scenarios() adds up the effects of the variables that change", {
  skip_if_not_installed("lavaan")
  f <- toy_fit()
  co <- f$coefficients
  b <- function(from, to) co$estimate[co$from == from & co$to == to]
  sc <- data.frame(scenario = c("x", "cat", "both"), x = c(1, 0, 1),
                   cat = c("no", "yes", "yes"))
  e <- sem_scenarios(f, sc, n_draws = 500)
  get <- function(s, y, k) e$estimate[e$scenario == s & e$to == y & e$effect == k]
  # x alone: direct on y1, indirect on y2
  expect_equal(get("x", "y1", "total"), b("x", "y1"))
  expect_equal(get("x", "y2", "indirect"), b("x", "y1") * b("y1", "y2"))
  expect_false(any(e$scenario == "x" & e$to == "y2" & e$effect == "direct"))
  # both: the product changes too, and the parts add up
  tot <- b("x", "y1") + b("cat_yes", "y1") + b("x_x_cat_yes", "y1")
  expect_equal(get("both", "y1", "total"), tot)
  expect_equal(get("both", "y1", "interaction"), b("x_x_cat_yes", "y1"))
  expect_equal(get("both", "y1", "main") + get("both", "y1", "interaction"),
               get("both", "y1", "total"))
  expect_equal(get("both", "y2", "total"),
               tot * b("y1", "y2") + b("cat_yes", "y2"))
  # close to the truth: 2, -1 and 1.5
  expect_lt(abs(b("x_x_cat_yes", "y1") - 1.5), 0.4)
  # conditional effect of x when cat = "yes": both against cat alone
  cond <- sem_scenarios(f, sc[3, ], reference = sc[2, -1], to = "y1", n_draws = 500)
  expect_equal(cond$estimate[cond$effect == "total"], b("x", "y1") + b("x_x_cat_yes", "y1"))
  ch <- attr(e, "changes")
  expect_identical(ch$x_x_cat_yes, c(0, 0, 1))
  # intervals around the estimates, standardized by the response
  expect_true(all(e$lower <= e$estimate & e$estimate <= e$upper))
  expect_equal(e$std_estimate, unname(e$estimate / f$sds[e$to]))
  expect_error(sem_scenarios(f, data.frame(z = 1)), "'z' of `scenarios`",
               class = "cosmet_error_input")
  expect_error(sem_scenarios(f, data.frame(cat = "maybe")), "not a level",
               class = "cosmet_error_input")
  expect_error(sem_scenarios(f, data.frame(x = 0)), "No scenario changes",
               class = "cosmet_error_input")
})

test_that("compare_sem() puts models side by side", {
  skip_if_not_installed("lavaan")
  tot <- ms_totals("zooplankton")
  sd <- sem_data(tot, exposure = ms_stressors()[c("treatment", "insecticide")], times = 21,
                 A = 1)
  links <- data.frame(resource = "microzooplankton", consumer = "macrozooplankton")
  td <- fit_sem(sem_model(sd, structure = "foodweb", links = links, direction = "top_down"),
                engine = "lavaan")
  bu <- fit_sem(sem_model(sd, structure = "foodweb", links = links, direction = "bottom_up"),
                engine = "lavaan")
  cmp <- compare_sem(top_down = td, bottom_up = bu)
  expect_identical(cmp$model, c("top_down", "bottom_up"))
  expect_equal(sum(cmp$weight), 1)
  expect_equal(min(cmp$delta_aic), 0)
  expect_equal(cmp$aic, c(td$fit[["aic"]], bu$fit[["aic"]]))
  expect_identical(compare_sem(list(a = td, b = bu))$model, c("a", "b"))
  expect_identical(compare_sem(td, bu)$model, c("model1", "model2"))
  sd2 <- sem_data(tot, exposure = ms_stressors()[c("treatment", "insecticide")], times = 14,
                  A = 1)
  other <- fit_sem(sem_model(sd2, structure = "foodweb", links = links,
                             direction = "top_down"), engine = "lavaan")
  expect_error(compare_sem(td, other), "same rows", class = "cosmet_error_input")
  expect_error(compare_sem(td), "two or more", class = "cosmet_error_input")
})

test_that("plot_sem() labels indicators, products and lags", {
  tot <- ms_totals("zooplankton")
  sd <- sem_data(tot, exposure = ms_stressors(), interactions = TRUE,
                 lags = list(macrozooplankton = 1), times = c(7, 14))
  lab <- sem_default_labels(c("temperature_heatwave", "insecticide_x_temperature_heatwave",
                              "macrozooplankton_lag1", "insecticide"), sd$variables)
  expect_identical(unname(lab), c("temperature: heatwave",
                                  "insecticide ×\ntemperature: heatwave",
                                  "macrozooplankton (lag 1)", "insecticide"))
  skip_if_not_installed("ggplot2")
  m <- sem_model(sd, structure = "foodweb",
                 links = data.frame(resource = "microzooplankton", consumer = "macrozooplankton"),
                 direction = "top_down", lag = 1, autoregressive = TRUE)
  p <- plot_sem(m)
  expect_s3_class(p, "ggplot")
  pos <- sem_layout(m, NULL, sem_default_labels(c(m$settings$exogenous, m$settings$responses),
                                                sd$variables))
  # the lag in its own row, between the groups and the stressors
  y <- stats::setNames(pos$y, pos$variable)
  expect_gt(y[["macrozooplankton"]], y[["macrozooplankton_lag1"]])
  expect_gt(y[["macrozooplankton_lag1"]], y[["insecticide"]])
  # boxes of a row do not overlap
  ex <- pos[pos$y == y[["insecticide"]], ]
  expect_true(all(diff(sort(ex$x)) > 0.1))
})
