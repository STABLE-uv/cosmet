# Structural equation models with the example data of cosmet.
# Run with Rscript --vanilla in an empty folder; it is the basis of the
# vignette "sem" and of tests/testthat/test-workflow-sem.R, from section 9 of
# the vignette "sem-designs" and of tests/testthat/test-sem-designs.R, and
# from section 10 of the vignette "sem-glmm" and of
# tests/testthat/test-sem-glmm.R.

library(cosmet)

# 1. The three communities and the functional endpoints as meso_data objects
community <- function(name, unit) {
  meso_data(subset(azoxy, community == name),
            mesocosm_col = "tank", time_col = "day", treatment_col = "concentration",
            concentration_col = "concentration", taxon_col = "taxon",
            value_col = "abundance", control = "0", zero_fill = FALSE, unit = unit,
            applications = c(0, 14))
}
communities <- list(phytoplankton = community("phytoplankton", "cells/mL"),
                    zooplankton = community("zooplankton", "individuals/L"),
                    macroinvertebrates = community("macroinvertebrates", "individuals/sample"))
functions <- meso_data(azoxy_functions, mesocosm_col = "tank", time_col = "day",
                       treatment_col = "concentration", concentration_col = "concentration",
                       taxon_col = "endpoint", value_col = "value", control = "0",
                       zero_fill = FALSE, applications = c(0, 14))

# 2. The groups of Amador et al. (2024): as in the article ...
head(amador2024_groups)
# ... or from the traits: sizes (bmassa) and diets (bwebs)
groups <- assign_groups(azoxy_traits, amador2024_rules(size_threshold = 0.005, min_share = 0),
                        manual = data.frame(community = "zooplankton", taxon = "Vorticella",
                                            group = "microzooplankton"))
table(groups$group, groups$basis)
merge(groups, amador2024_groups, by = c("community", "taxon"))[
  , c("community", "taxon", "group.x", "group.y")]

# 3. Totals of each group by mesocosm and day
totals <- group_totals(communities, amador2024_groups, measure = "abundance")
head(totals)

# 4. The table of the SEM: days 7 and 21, ln(x + 1), nominal concentration and habitat
habitat <- unique(azoxy[c("tank", "habitat")])
lake <- data.frame(mesocosm = habitat$tank, lake = as.numeric(habitat$habitat == "eutrophic_lake"))
sd24 <- sem_data(list(totals, functions), covariates = lake, times = c(7, 21), A = 1)
sd24

# 5. The final model of the article, with lavaan
m24 <- sem_model(sd24, structure = "none", paths = amador2024_paths())
f24 <- fit_sem(m24, engine = "lavaan", repeated = "ignore")
f24
summary(f24)

# 6. The procedure of the Methods: saturated model and backward elimination
fs <- fit_sem(sem_model(sd24, structure = "saturated"), engine = "lavaan", repeated = "ignore")
fp <- prune_sem(fs, alpha = 0.05)
fp$pruning

# 7. A food web of the groups: biomass, trophic links from bwebs, random effects
gl <- group_links(azoxy_links, groups)
gl
links <- gl[gl$prop_consumers >= 0.5 & gl$prop_resources >= 0.5 & !gl$within, ]
# Vorticella, "Coccal colony" and Pleurogyra have no mass in bmassa (less than
# 0.1 % of the phytoplankton and 1.7 % of the zooplankton counts): left out
no_mass <- azoxy_traits[is.na(azoxy_traits$mass), c("community", "taxon")]
groups_b <- groups
groups_b$group[paste(groups_b$community, groups_b$taxon) %in%
                 paste(no_mass$community, no_mass$taxon)] <- NA
totals_b <- group_totals(communities, groups_b, measure = "biomass",
                         masses = azoxy_traits[c("community", "taxon", "mass")], mass_unit = "mg")
sdb <- sem_data(list(totals_b, functions), covariates = lake, times = c(7, 21), A = 1)
mfw <- sem_model(sdb, structure = "foodweb", direction = "top_down", links = links,
                 paths = data.frame(from = c("detritivores", "herbivores"),
                                    to = c("decomposition", "periphyton"),
                                    type = "regression"))
mfw
ffw <- fit_sem(mfw, engine = "piecewiseSEM", repeated = "random")
ffw
eff <- sem_effects(ffw, from = "concentration", n_draws = 2000, seed = 1)
eff[eff$effect %in% c("direct", "indirect", "total"), ]

# 8. Path diagrams
plot_sem(f24)
plot_sem(ffw)

# 9. Other designs: a factorial experiment of an insecticide and three
# temperature regimes (simulated), groups by size and functional feeding group
counts <- lapply(c(phytoplankton = "phytoplankton", zooplankton = "zooplankton",
                   macroinvertebrates = "macroinvertebrates"), function(cm) {
  d <- subset(multistress, community == cm)
  meso_data(d, control = "C", zero_fill = FALSE, unit = unique(d$unit))
})
rules <- list(phytoplankton = rule_community("phytoplankton"),
              zooplankton = rule_size(0.005, c("microzooplankton", "macrozooplankton")),
              macroinvertebrates = rule_trait("ffg"))
ms_totals <- group_totals(counts, assign_groups(multistress_traits, rules),
                          measure = "abundance")
stressors <- unique(multistress[c("treatment", "insecticide", "temperature")])
# day 21: the stressors, their products and an a priori model from the top down
sd21 <- sem_data(ms_totals, exposure = stressors, interactions = TRUE, times = 21, A = 1)
links21 <- data.frame(resource = "phytoplankton", consumer = "macrozooplankton")
direct <- rbind(data.frame(from = "insecticide", to = c("macrozooplankton", "shredders")),
                data.frame(from = "temperature", to = c("phytoplankton", "macrozooplankton")),
                data.frame(from = "insecticide_x_temperature_heatwave",
                           to = c("macrozooplankton", "shredders")))
resp21 <- c("phytoplankton", "macrozooplankton", "shredders")
fit_td <- fit_sem(sem_model(sd21, structure = "foodweb", links = links21,
                            direction = "top_down", direct = direct, responses = resp21),
                  engine = "lavaan")
fit_bu <- fit_sem(sem_model(sd21, structure = "foodweb", links = links21,
                            direction = "bottom_up", direct = direct, responses = resp21),
                  engine = "lavaan")
compare_sem(top_down = fit_td, bottom_up = fit_bu)
scenarios <- data.frame(scenario = c("insecticide", "heatwave", "both"),
                        insecticide = c(1, 0, 1),
                        temperature = c("ambient", "heatwave", "heatwave"))
sem_scenarios(fit_td, scenarios, to = "macrozooplankton", n_draws = 2000)
# grazing with a delay of one sample, random intercepts by mesocosm
sd_lag <- sem_data(ms_totals, exposure = stressors, interactions = FALSE,
                   lags = list(macrozooplankton = 1, phytoplankton = 1),
                   times = c(7, 14, 21, 28), A = 1)
fit_lag <- fit_sem(sem_model(sd_lag, structure = "foodweb", links = links21,
                             direction = "top_down", lag = 1, autoregressive = TRUE,
                             responses = c("phytoplankton", "macrozooplankton")),
                   engine = "piecewiseSEM", repeated = "random")
fit_lag
# the same model in each period of the experiment
period <- data.frame(time = c(-7, 7, 14, 21, 28, 42, 56),
                     period = c("before", rep("exposure", 4), "recovery", "recovery"))
sd_per <- sem_data(ms_totals, exposure = stressors[c("treatment", "insecticide")], by = period,
                   times = c(7, 14, 21, 28, 42, 56), A = 1)
fit_per <- fit_sem(sem_model(sd_per, structure = "foodweb",
                             links = data.frame(resource = "grazers", consumer = "predators"),
                             direction = "bottom_up",
                             responses = c("grazers", "shredders", "predators")),
                   engine = "lavaan", repeated = "ignore", group = "period")
fit_per
fit_per$differences

# 10. Counts, densities and proportions with their own distributions
# (Hermann et al. 2024): samples of the treatment phase, the
# macroinvertebrates and the litter bags paired with the plankton sampling of
# the same week
days <- c(10, 24, 38)
com <- hermann2024
macro <- com$community == "macroinvertebrates"
com$time[macro] <- com$time[macro] + 3
com <- com[com$time %in% days, ]
litter <- hermann2024_functions
litter$time <- litter$time - 1
litter <- litter[litter$time %in% days, ]
h_counts <- lapply(c(phytoplankton = "phytoplankton", zooplankton = "zooplankton",
                     macroinvertebrates = "macroinvertebrates"), function(cm) {
  meso_data(com[com$community == cm, ], control = "C0A", zero_fill = FALSE)
})
h_litter <- meso_data(litter, taxon_col = "endpoint", control = "C0A", zero_fill = FALSE)
traits <- hermann2024_traits
traits$group <- traits$taxon_group
traits$group[traits$community == "macroinvertebrates" & traits$group != "insects"] <-
  "other_macroinvertebrates"
h_groups <- assign_groups(traits, list(phytoplankton = rule_trait("group"),
                                       zooplankton = rule_trait("group"),
                                       macroinvertebrates = rule_trait("group")))
h_totals <- group_totals(h_counts, h_groups, measure = "abundance")
h_stressors <- unique(hermann2024[c("treatment", "imidacloprid", "temperature")])
h_sd <- sem_data(list(h_totals, h_litter), exposure = h_stressors,
                 covariates = data.frame(time = days, day = factor(paste0("d", days))),
                 interactions = TRUE)
h_model <- sem_model(h_sd, structure = "foodweb",
                     links = data.frame(resource = c("copepods", "cladocerans",
                                                     "phytoplankton", "phytoplankton"),
                                        consumer = c("insects", "insects", "copepods",
                                                     "cladocerans")),
                     direction = "top_down",
                     paths = data.frame(from = c("insects", "other_macroinvertebrates",
                                                 "microbial_decomposition"),
                                        to = "macroinvertebrate_feeding"),
                     responses = c("insects", "other_macroinvertebrates", "copepods",
                                   "cladocerans", "phytoplankton", "microbial_decomposition",
                                   "macroinvertebrate_feeding"))
h_fit <- fit_sem(h_model, engine = "piecewiseSEM", repeated = "random",
                 family = c(insects = "negative_binomial",
                            other_macroinvertebrates = "negative_binomial",
                            copepods = "gamma", cladocerans = "gamma", phytoplankton = "gamma",
                            microbial_decomposition = "beta",
                            macroinvertebrate_feeding = "beta"))
h_fit
h_sc <- data.frame(scenario = c("imidacloprid", "heatwaves", "both"),
                   imidacloprid = c(1, 0, 1),
                   temperature = c("ambient", "heatwaves", "heatwaves"))
h_eff <- sem_scenarios(h_fit, h_sc, random = "marginal", n_draws = 400)
h_eff[h_eff$effect == "total", c("scenario", "to", "ratio", "ratio_lower", "ratio_upper")]
