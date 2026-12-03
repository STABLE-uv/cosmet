# The flow of dev/usage_examples_sem.R, with checks on each step.

test_that("the structural equation workflow runs on the example data", {
  skip_if_not_installed("lavaan")
  skip_if_not_installed("piecewiseSEM")
  skip_if_not_installed("nlme")
  communities <- azoxy_communities()
  functions <- azoxy_function_data()
  lake <- azoxy_lake()

  # groups from sizes and diets
  groups <- assign_groups(azoxy_traits, amador2024_rules(size_threshold = 0.005, min_share = 0),
                          manual = data.frame(community = "zooplankton", taxon = "Vorticella",
                                              group = "microzooplankton"))
  expect_identical(sum(is.na(groups$group)), 0L)
  expect_identical(as.vector(table(groups$basis)[c("community", "diet", "manual", "size")]),
                   c(45L, 29L, 1L, 33L))

  # the model of the article
  totals <- group_totals(communities, amador2024_groups, measure = "abundance")
  sd24 <- sem_data(list(totals, functions), covariates = lake, times = c(7, 21), A = 1)
  f24 <- fit_sem(sem_model(sd24, structure = "none", paths = amador2024_paths()),
                 engine = "lavaan", repeated = "ignore")
  expect_equal(unname(f24$fit["chisq"]), 27.438, tolerance = 1e-3)
  fp <- prune_sem(fit_sem(sem_model(sd24, structure = "saturated"), engine = "lavaan",
                          repeated = "ignore"))
  expect_true(nrow(fp$pruning) > 0L)

  # a food web of biomasses with random effects
  gl <- group_links(azoxy_links, groups)
  links <- gl[gl$prop_consumers >= 0.5 & gl$prop_resources >= 0.5 & !gl$within, ]
  expect_identical(nrow(links), 9L)
  no_mass <- azoxy_traits[is.na(azoxy_traits$mass), c("community", "taxon")]
  groups_b <- groups
  groups_b$group[paste(groups_b$community, groups_b$taxon) %in%
                   paste(no_mass$community, no_mass$taxon)] <- NA
  expect_warning(
    totals_b <- group_totals(communities, groups_b, measure = "biomass",
                             masses = azoxy_traits[c("community", "taxon", "mass")],
                             mass_unit = "mg"),
    class = "cosmet_warning_unassigned")
  expect_identical(unique(totals_b$unit[totals_b$community == "zooplankton"]), "mg/L")
  sdb <- sem_data(list(totals_b, functions), covariates = lake, times = c(7, 21), A = 1)
  mfw <- sem_model(sdb, structure = "foodweb", direction = "top_down", links = links,
                   paths = data.frame(from = c("detritivores", "herbivores"),
                                      to = c("decomposition", "periphyton"),
                                      type = "regression"))
  expect_identical(sum(mfw$paths$origin == "foodweb"), 9L)
  ffw <- fit_sem(mfw, engine = "piecewiseSEM", repeated = "random")
  expect_true(is.finite(ffw$fit[["fisher_p"]]))
  eff <- sem_effects(ffw, from = "concentration", n_draws = 1000, seed = 1)
  tot <- eff[eff$effect == "total", ]
  expect_setequal(tot$to, mfw$settings$responses)

  skip_if_not_installed("ggplot2")
  expect_s3_class(plot_sem(f24), "ggplot")
  expect_s3_class(plot_sem(ffw), "ggplot")
})
