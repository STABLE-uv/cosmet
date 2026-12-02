# Simulated water-sediment study, the data set `water_sediment`.
#
# A laboratory study in the style of OECD Test No. 308: two water-sediment
# systems (a river and a pond) treated once in the water on day 0 and
# sampled destructively, two vessels per system and time, on days 0, 0.25, 1,
# 2, 7, 14, 30, 59 and 100. The amounts of the applied substance (parent)
# and of its metabolite M1 are expressed as percentages of the applied
# radioactivity, in the water and in the sediment.
#
# The true amounts follow a linear system: the parent degrades in the water
# and in the sediment and moves between them (the two-compartment model of
# FOCUS 2014, Level P-II); a fraction of what degrades forms M1 in the same
# compartment, and M1 degrades and moves between the compartments in the same
# way. The system is solved exactly with the eigen-decomposition of its
# matrix. Measurement error: multiplicative (log-normal, sd 0.06 on the log
# scale) plus additive (normal, sd 0.3), values truncated at zero. Values
# below the limit of detection (0.3 %) are marked "<LOD" and those between it
# and the limit of quantification (1 %) "<LOQ", both without a value. At time
# 0 the sediment and M1 are recorded as zero.
#
# The data are simulated with the parameters below, so the estimates of
# fit_kinetics() and fit_water_sediment() can be compared with the truth.
# Released with the package under the MIT licence.
#
# Packages used only here: usethis. Run from the package root:
# Rscript data-raw/water_sediment.R

truth <- list(
  river = c(k_w = 0.06, k_s = 0.02, r_ws = 0.08, r_sw = 0.01, ff_w = 0.7, ff_s = 0.5,
            km_w = 0.03, km_s = 0.015, rm_ws = 0.04, rm_sw = 0.01),
  pond = c(k_w = 0.03, k_s = 0.012, r_ws = 0.05, r_sw = 0.008, ff_w = 0.6, ff_s = 0.5,
           km_w = 0.02, km_s = 0.01, rm_ws = 0.03, rm_sw = 0.008)
)
days <- c(0, 0.25, 1, 2, 7, 14, 30, 59, 100)
lod <- 0.3
loq <- 1

# Amounts (parent in water and sediment, M1 in water and sediment) at times t.
simulate_system <- function(p, t, m0 = 100) {
  a <- matrix(0, 4, 4)
  a[1, 1] <- -(p[["k_w"]] + p[["r_ws"]])
  a[1, 2] <- p[["r_sw"]]
  a[2, 1] <- p[["r_ws"]]
  a[2, 2] <- -(p[["k_s"]] + p[["r_sw"]])
  a[3, 1] <- p[["ff_w"]] * p[["k_w"]]
  a[3, 3] <- -(p[["km_w"]] + p[["rm_ws"]])
  a[3, 4] <- p[["rm_sw"]]
  a[4, 2] <- p[["ff_s"]] * p[["k_s"]]
  a[4, 3] <- p[["rm_ws"]]
  a[4, 4] <- -(p[["km_s"]] + p[["rm_sw"]])
  e <- eigen(a)
  v <- e$vectors
  w <- solve(v, c(m0, 0, 0, 0))
  out <- t(vapply(t, function(tt) Re(v %*% (exp(e$values * tt) * w)), numeric(4)))
  colnames(out) <- c("parent_water", "parent_sediment", "M1_water", "M1_sediment")
  out
}

set.seed(20261202)
rows <- list()
for (sys in names(truth)) {
  amounts <- simulate_system(truth[[sys]], days)
  for (j in seq_along(days)) {
    for (rep in c("A", "B")) {
      for (v in colnames(amounts)) {
        true <- amounts[j, v]
        obs <- true * exp(stats::rnorm(1, 0, 0.06)) + stats::rnorm(1, 0, 0.3)
        obs <- max(obs, 0)
        limit <- if (obs < lod) "<LOD" else if (obs < loq) "<LOQ" else NA_character_
        # Time 0: nothing has reached the sediment or formed M1 yet; recorded
        # as zero (FOCUS 2014, section 6.1.6).
        if (days[j] == 0 && grepl("sediment|M1", v)) {
          obs <- 0
          limit <- NA_character_
        }
        parts <- strsplit(v, "_", fixed = TRUE)[[1]]
        rows[[length(rows) + 1L]] <- data.frame(
          system = sys, day = days[j], vessel = sprintf("%s-%s-%s", sys, days[j], rep),
          replicate = rep, substance = parts[1], compartment = parts[2],
          value = if (is.na(limit)) round(obs, 1) else NA_real_,
          limit = limit, lod = lod, loq = loq, stringsAsFactors = FALSE
        )
      }
    }
  }
}
water_sediment <- do.call(rbind, rows)
rownames(water_sediment) <- NULL
stopifnot(nrow(water_sediment) == 144L, !anyNA(water_sediment$value[is.na(water_sediment$limit)]))
usethis::use_data(water_sediment, overwrite = TRUE, compress = "xz")
