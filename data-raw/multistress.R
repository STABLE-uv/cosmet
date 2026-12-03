# Simulated multiple-stressor mesocosm experiment, the data sets
# `multistress`, `multistress_traits` and `multistress_functions`.
#
# A factorial design of an insecticide (0 or 1 ug/L, applied on day 0) and
# three temperature regimes (ambient, elevated and heatwaves, applied from day
# 0 to day 28): six treatments with four replicates, 24 mesocosms, sampled on
# days -7, 7, 14, 21, 28, 42 and 56. Phytoplankton (cells/mL), zooplankton
# (individuals/L) and macroinvertebrates (individuals/sample) are counted by
# taxon, and leaf-litter decomposition (g/day) is measured in each sample.
#
# The totals of seven groups follow known structural equations on the log
# scale, sample after sample: the stressors act with weights that fall after
# day 28 (the recovery period); the macrozooplankton lowers the
# phytoplankton of the next sample (grazing with a delay) and competes with
# the microzooplankton; the phytoplankton feeds the grazers; grazers and
# collectors feed the predators; shredders speed up the decomposition. The
# insecticide and the heatwaves interact on the macrozooplankton and on the
# shredders (more than their separate effects on the log scale). Each
# mesocosm has its own level of each group (random intercept). The counts of
# each taxon are Poisson draws around its share of the total of its group.
#
# The data are simulated with the parameters below, so the estimates of the
# structural equation models of the package can be compared with the truth.
# Released with the package under the MIT licence.
#
# Packages used only here: usethis. Run from the package root:
# Rscript data-raw/multistress.R

set.seed(20261203)

# Design ----------------------------------------------------------------------
treatments <- data.frame(
  treatment = c("C", "I", "E", "EI", "H", "HI"),
  insecticide = c(0, 1, 0, 1, 0, 1),
  temperature = factor(c("ambient", "ambient", "elevated", "elevated", "heatwave",
                         "heatwave"), levels = c("ambient", "elevated", "heatwave")),
  stringsAsFactors = FALSE)
mesocosms <- data.frame(mesocosm = sprintf("M%02d", 1:24),
                        treatment = sample(rep(treatments$treatment, each = 4)),
                        stringsAsFactors = FALSE)
mesocosms <- merge(mesocosms, treatments, by = "treatment")
mesocosms <- mesocosms[order(mesocosms$mesocosm), ]
times <- c(-7, 7, 14, 21, 28, 42, 56)
w_insecticide <- c(0, 1, 1, 1, 1, 0.5, 0.25)  # effect of the insecticide over time
w_temperature <- c(0, 1, 1, 1, 1, 0.2, 0)     # heating on days 0 to 28, then recovery

# Truth (log scale) -----------------------------------------------------------
groups <- c("phytoplankton", "microzooplankton", "macrozooplankton", "grazers", "shredders",
            "collectors", "predators")
mean_log <- c(phytoplankton = log(2e4), microzooplankton = log(300),
              macrozooplankton = log(80), grazers = log(30), shredders = log(25),
              collectors = log(60), predators = log(8))
# effects of the stressors (I, E, H, I x E, I x H) on each group
stress <- rbind(
  phytoplankton =    c(I = 0,    E = 0.2,  H = 0.3,  IE = 0,    IH = 0),
  microzooplankton = c(I = 0,    E = 0.4,  H = 0.5,  IE = 0,    IH = 0),
  macrozooplankton = c(I = -1.2, E = -0.2, H = -0.6, IE = -0.2, IH = -0.6),
  grazers =          c(I = -0.4, E = 0,    H = 0,    IE = 0,    IH = 0),
  shredders =        c(I = -0.8, E = 0,    H = 0,    IE = 0,    IH = -0.3),
  collectors =       c(I = -0.3, E = 0.1,  H = 0,    IE = 0,    IH = 0),
  predators =        c(I = -0.2, E = 0,    H = 0,    IE = 0,    IH = 0))
truth <- list(
  stress = stress,
  macrozooplankton_ar = 0.5,               # persistence of the macrozooplankton
  phytoplankton_ar = 0.4,                  # persistence of the phytoplankton
  grazing_lag = -0.5,                      # macrozooplankton (previous sample) -> phytoplankton
  competition = -0.3,                      # macrozooplankton -> microzooplankton
  phytoplankton_grazers = 0.3,             # phytoplankton -> grazers
  grazers_predators = 0.4, collectors_predators = 0.3,
  decomposition = c(intercept = 0.06, shredders = 0.012, E = 0.006, H = 0.008),
  sd_residual = 0.25, sd_mesocosm = 0.15, sd_decomposition = 0.004)

n_m <- nrow(mesocosms)
re <- matrix(rnorm(n_m * length(groups), sd = truth$sd_mesocosm), n_m,
             dimnames = list(NULL, groups))
re_dec <- rnorm(n_m, sd = truth$sd_decomposition / 2)
dev <- array(NA_real_, c(n_m, length(times), length(groups)),
             dimnames = list(mesocosms$mesocosm, times, groups))
decomposition <- matrix(NA_real_, n_m, length(times))
for (k in seq_along(times)) {
  I <- mesocosms$insecticide * w_insecticide[k]
  E <- (mesocosms$temperature == "elevated") * w_temperature[k]
  H <- (mesocosms$temperature == "heatwave") * w_temperature[k]
  s <- cbind(I = I, E = E, H = H, IE = I * E, IH = I * H)
  e <- matrix(rnorm(n_m * length(groups), sd = truth$sd_residual), n_m,
              dimnames = list(NULL, groups))
  eff <- s %*% t(stress)
  prev <- if (k > 1) dev[, k - 1, ] else matrix(0, n_m, length(groups),
                                                dimnames = list(NULL, groups))
  d <- matrix(0, n_m, length(groups), dimnames = list(NULL, groups))
  d[, "macrozooplankton"] <- truth$macrozooplankton_ar * prev[, "macrozooplankton"] +
    eff[, "macrozooplankton"] + re[, "macrozooplankton"] + e[, "macrozooplankton"]
  d[, "microzooplankton"] <- truth$competition * d[, "macrozooplankton"] +
    eff[, "microzooplankton"] + re[, "microzooplankton"] + e[, "microzooplankton"]
  d[, "phytoplankton"] <- truth$phytoplankton_ar * prev[, "phytoplankton"] +
    truth$grazing_lag * prev[, "macrozooplankton"] + eff[, "phytoplankton"] +
    re[, "phytoplankton"] + e[, "phytoplankton"]
  d[, "grazers"] <- truth$phytoplankton_grazers * d[, "phytoplankton"] + eff[, "grazers"] +
    re[, "grazers"] + e[, "grazers"]
  d[, "shredders"] <- eff[, "shredders"] + re[, "shredders"] + e[, "shredders"]
  d[, "collectors"] <- eff[, "collectors"] + re[, "collectors"] + e[, "collectors"]
  d[, "predators"] <- truth$grazers_predators * d[, "grazers"] +
    truth$collectors_predators * d[, "collectors"] + eff[, "predators"] +
    re[, "predators"] + e[, "predators"]
  dev[, k, ] <- d
  decomposition[, k] <- truth$decomposition[["intercept"]] +
    truth$decomposition[["shredders"]] * d[, "shredders"] +
    truth$decomposition[["E"]] * E + truth$decomposition[["H"]] * H + re_dec +
    rnorm(n_m, sd = truth$sd_decomposition)
}

# Taxa ------------------------------------------------------------------------
multistress_traits <- data.frame(
  community = rep(c("phytoplankton", "zooplankton", "macroinvertebrates"), c(5, 9, 10)),
  taxon = c("Chlorella", "Scenedesmus", "Cryptomonas", "Navicula", "Microcystis",
            "Keratella", "Brachionus", "Polyarthra", "Nauplii",
            "Daphnia", "Ceriodaphnia", "Chydorus", "Cyclopoida", "Calanoida",
            "Physella", "Radix", "Cloeon", "Asellus", "Gammarus", "Limnephilidae",
            "Chironomidae", "Notonecta", "Ischnura", "Dytiscidae"),
  mass = c(rep(NA, 5), 0.0006, 0.0012, 0.0008, 0.0010, 0.080, 0.030, 0.012, 0.020, 0.025,
           rep(NA, 10)),
  ffg = c(rep(NA, 14), "grazers", "grazers", "grazers", "shredders", "shredders",
          "shredders", "collectors", "predators", "predators", "predators"),
  stringsAsFactors = FALSE)
group_of <- c(rep("phytoplankton", 5), rep("microzooplankton", 4),
              rep("macrozooplankton", 5), multistress_traits$ffg[15:24])
share <- c(0.4, 0.25, 0.15, 0.15, 0.05, 0.4, 0.3, 0.2, 0.1, 0.35, 0.25, 0.1, 0.2, 0.1,
           0.5, 0.3, 0.2, 0.5, 0.3, 0.2, 1, 0.4, 0.4, 0.2)
unit <- c(phytoplankton = "cells/mL", zooplankton = "individuals/L",
          macroinvertebrates = "individuals/sample")

rows <- list()
for (k in seq_along(times)) {
  for (j in seq_len(nrow(multistress_traits))) {
    g <- group_of[j]
    total <- exp(mean_log[[g]] + dev[, k, g])
    lambda <- total * share[j] * exp(rnorm(n_m, sd = 0.3))
    rows[[length(rows) + 1L]] <- data.frame(
      community = multistress_traits$community[j], taxon = multistress_traits$taxon[j],
      mesocosm = mesocosms$mesocosm, treatment = mesocosms$treatment,
      insecticide = mesocosms$insecticide, temperature = mesocosms$temperature,
      time = times[k], value = rpois(n_m, lambda), stringsAsFactors = FALSE)
  }
}
multistress <- do.call(rbind, rows)
multistress$unit <- unname(unit[multistress$community])
multistress <- multistress[order(match(multistress$community, names(unit)), multistress$taxon,
                                 multistress$mesocosm, multistress$time, method = "radix"), ]
rownames(multistress) <- NULL

multistress_functions <- data.frame(
  mesocosm = rep(mesocosms$mesocosm, length(times)),
  treatment = rep(mesocosms$treatment, length(times)),
  insecticide = rep(mesocosms$insecticide, length(times)),
  temperature = rep(mesocosms$temperature, length(times)),
  time = rep(times, each = n_m), endpoint = "decomposition",
  value = round(as.vector(decomposition), 5), unit = "g/day", stringsAsFactors = FALSE)
multistress_functions <- multistress_functions[order(multistress_functions$mesocosm,
                                                     multistress_functions$time), ]
rownames(multistress_functions) <- NULL
stopifnot(all(multistress_functions$value > 0))

usethis::use_data(multistress, multistress_traits, multistress_functions, overwrite = TRUE)
