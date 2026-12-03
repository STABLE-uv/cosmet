# Data for the tests of the structural equation models.

# The three communities and the functional endpoints of the azoxystrobin
# experiment as meso_data objects.
azoxy_communities <- function() {
  one <- function(cm, unit) {
    meso_data(azoxy[azoxy$community == cm, ], mesocosm_col = "tank", time_col = "day",
              treatment_col = "concentration", concentration_col = "concentration",
              value_col = "abundance", control = "0", zero_fill = FALSE, unit = unit)
  }
  list(phytoplankton = one("phytoplankton", "cells/mL"),
       zooplankton = one("zooplankton", "individuals/L"),
       macroinvertebrates = one("macroinvertebrates", "individuals/sample"))
}

azoxy_function_data <- function() {
  meso_data(azoxy_functions, mesocosm_col = "tank", time_col = "day",
            treatment_col = "concentration", concentration_col = "concentration",
            taxon_col = "endpoint", control = "0", zero_fill = FALSE)
}

azoxy_lake <- function() {
  h <- unique(azoxy[c("tank", "habitat")])
  data.frame(mesocosm = h$tank, lake = as.numeric(h$habitat == "eutrophic_lake"))
}

# The table of the model of Amador et al. (2024): days 7 and 21, ln(x + 1).
sem_data_2024 <- function() {
  totals <- group_totals(azoxy_communities(), amador2024_groups, measure = "abundance")
  sem_data(list(totals, azoxy_function_data()), covariates = azoxy_lake(), times = c(7, 21),
           A = 1)
}

# A simulated experiment with known paths: concentration -> m -> y -> z and
# concentration -> y; one sampling time per mesocosm (or two with `times`).
make_sem_sim <- function(n_per = 6, times = 7, seed = 2) {
  conc <- rep(c(0, 1, 2, 4, 8), each = n_per)
  mes <- paste0("M", seq_along(conc))
  out <- withr::with_seed(seed, {
    do.call(rbind, lapply(times, function(t) {
      m <- 10 - 0.5 * conc + stats::rnorm(length(conc), sd = 0.8)
      y <- 5 + 0.8 * m - 0.2 * conc + stats::rnorm(length(conc), sd = 0.6)
      z <- 3 + 0.5 * y + stats::rnorm(length(conc), sd = 0.5)
      data.frame(mesocosm = rep(mes, 3), time = t, concentration = rep(conc, 3),
                 taxon = rep(c("m", "y", "z"), each = length(conc)), value = c(m, y, z),
                 stringsAsFactors = FALSE)
    }))
  })
  out
}

sem_data_sim <- function(...) {
  d <- meso_data(make_sem_sim(...), control = "0", zero_fill = FALSE,
                 treatment_col = "concentration", concentration_col = "concentration")
  sem_data(d)
}
