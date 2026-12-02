# Water and sediment of one vessel, parent and metabolite, with marked values.
make_ws <- function() {
  t <- c(0, 1, 3, 7, 14, 28)
  d <- expand.grid(time = t, vessel = c("V1", "V2"), substance = c("parent", "M1"),
                   compartment = c("water", "sediment"), stringsAsFactors = FALSE)
  base <- with(d, ifelse(substance == "parent",
                         ifelse(compartment == "water", 100 * exp(-0.2 * time),
                                30 * (1 - exp(-0.3 * time))),
                         ifelse(compartment == "water", 20 * (1 - exp(-0.2 * time)),
                                5 * (1 - exp(-0.1 * time)))))
  d$value <- round(base * ifelse(d$vessel == "V1", 1.02, 0.98), 2)
  d$limit <- NA_character_
  d$lod <- 0.5
  d$loq <- 1.5
  late <- d$substance == "parent" & d$compartment == "water" & d$time == 28
  d$limit[late] <- "<LOD"
  d$value[late] <- NA
  low <- d$substance == "M1" & d$time == 1
  d$limit[low] <- "<LOQ"
  d$value[low & d$compartment == "water"] <- 1.1
  d$value[low & d$compartment == "sediment"] <- NA
  d
}

ws_small <- function(below_limit = "focus", ...) {
  meso_exposure(make_ws(), control = NULL, applications = 0, mesocosm_col = "vessel",
                treatment_col = NULL, substance_col = "substance",
                compartment_col = "compartment", parent = "parent",
                unit = c(water = "% applied", sediment = "% applied"), limit_col = "limit",
                lod_col = "lod", loq_col = "loq", below_limit = below_limit, ...)
}

test_that("compartments, substances and units are kept", {
  e <- ws_small()
  s <- e$settings
  expect_identical(s$substances, c("parent", "M1"))
  expect_identical(s$compartments, c("water", "sediment"))
  expect_identical(s$parent, "parent")
  expect_false(s$has_control)
  expect_identical(unname(s$unit), c("% applied", "% applied"))
  expect_identical(nrow(e$data), nrow(make_ws()))
  expect_setequal(unique(e$data$treatment), "treated")
  expect_snapshot(print(e))
})

test_that("each rule for values below a limit does what it says", {
  d <- make_ws()
  lod <- d$limit %in% "<LOD"
  loq <- d$limit %in% "<LOQ"
  val <- function(e) {
    key <- paste(e$data$mesocosm, e$data$time, e$data$substance, e$data$compartment)
    e$data$value[match(paste(d$vessel, d$time, d$substance, d$compartment), key)]
  }
  status <- function(e) {
    key <- paste(e$data$mesocosm, e$data$time, e$data$substance, e$data$compartment)
    e$data$value_status[match(paste(d$vessel, d$time, d$substance, d$compartment), key)]
  }
  half <- ws_small("half")
  expect_identical(val(half)[lod], rep(0.25, sum(lod)))
  expect_identical(val(half)[loq], rep(0.75, sum(loq)))
  expect_true(all(status(half)[lod | loq] == "substituted"))
  expect_identical(val(ws_small("limit"))[loq], rep(1.5, sum(loq)))
  expect_identical(val(ws_small("zero"))[lod], rep(0, sum(lod)))
  om <- ws_small("omit")
  expect_true(all(is.na(val(om)[lod | loq])))
  expect_true(all(status(om)[lod | loq] == "omitted"))
  ce <- ws_small("censored")
  expect_true(all(status(ce)[lod | loq] == "censored"))
  expect_identical(ce$diagnostics$n_censored, sum(lod | loq))
  # FOCUS (2014, section 6.1.4): a value measured between LOD and LOQ is kept,
  # an unmeasured one takes (LOQ + LOD) / 2, a non-detect half the LOD.
  fo <- ws_small("focus")
  measured_loq <- loq & !is.na(d$value)
  expect_identical(val(fo)[measured_loq], d$value[measured_loq])
  expect_identical(val(fo)[loq & !measured_loq], rep(1, sum(loq & !measured_loq)))
  expect_identical(val(fo)[lod], rep(0.25, sum(lod)))
})

test_that("the FOCUS rule leaves out the samples after the first non-detect", {
  d <- make_ws()
  # A series that falls below the LOD at day 14 and is not quantified again
  pw <- d$substance == "parent" & d$compartment == "water"
  d$limit[pw & d$time == 14] <- "<LOD"
  d$value[pw & d$time == 14] <- NA
  e <- meso_exposure(d, control = NULL, applications = 0, mesocosm_col = "vessel",
                     treatment_col = NULL, substance_col = "substance",
                     compartment_col = "compartment", parent = "parent",
                     unit = "% applied", limit_col = "limit", lod_col = "lod",
                     loq_col = "loq", below_limit = "focus")
  x <- e$data[e$data$substance == "parent" & e$data$compartment == "water", ]
  expect_true(all(x$value_status[x$time == 14] == "substituted"))
  expect_true(all(x$value_status[x$time == 28] == "omitted"))
  expect_identical(e$diagnostics$n_omitted, 2L)
  # ... unless a later value is quantified
  d$value[pw & d$time == 28] <- 3
  d$limit[pw & d$time == 28] <- NA
  e2 <- meso_exposure(d, control = NULL, applications = 0, mesocosm_col = "vessel",
                      treatment_col = NULL, substance_col = "substance",
                      compartment_col = "compartment", parent = "parent",
                      unit = "% applied", limit_col = "limit", lod_col = "lod",
                      loq_col = "loq", below_limit = "focus")
  expect_identical(e2$diagnostics$n_omitted, 0L)
})

test_that("marked values need a rule and their limits", {
  d <- make_ws()
  mk <- function(data, ...) {
    meso_exposure(data, control = NULL, applications = 0, mesocosm_col = "vessel",
                  treatment_col = NULL, substance_col = "substance",
                  compartment_col = "compartment", parent = "parent", limit_col = "limit",
                  lod_col = "lod", loq_col = "loq", ...)
  }
  expect_error(mk(d), "below_limit", class = "cosmet_error_input")
  d2 <- d
  d2$limit[1] <- "ND"
  expect_error(mk(d2, below_limit = "half"), "\"<LOD\", \"<LOQ\" or NA",
               class = "cosmet_error_input")
  d3 <- d
  d3$lod[d3$limit %in% "<LOD"] <- NA
  expect_error(mk(d3, below_limit = "half"), "limit of detection",
               class = "cosmet_error_input")
  expect_error(mk(d, below_limit = "lod/2"), class = "cosmet_error_input")
  # Two values for the same mesocosm, time, substance and compartment
  expect_error(mk(rbind(d, d[1, ]), below_limit = "half"), "one value per time",
               class = "cosmet_error_input")
  # A control needs a treatment column
  expect_error(meso_exposure(d, control = "0", applications = 0, mesocosm_col = "vessel",
                             treatment_col = NULL, substance_col = "substance",
                             compartment_col = "compartment", limit_col = "limit",
                             lod_col = "lod", loq_col = "loq", below_limit = "half"),
               class = "cosmet_error_input")
  # Units: one for all, or one per compartment
  expect_error(mk(d, below_limit = "half", unit = c("a", "b")), "name them by compartment",
               class = "cosmet_error_input")
  expect_error(mk(d, below_limit = "half", unit = c(water = "a", soil = "b")),
               class = "cosmet_error_input")
})

test_that("replicates without identity are numbered within each time", {
  d <- make_ws()
  d$vessel <- NULL
  e <- meso_exposure(d, control = NULL, applications = 0, mesocosm_col = NULL,
                     treatment_col = NULL, substance_col = "substance",
                     compartment_col = "compartment", parent = "parent",
                     limit_col = "limit", lod_col = "lod", loq_col = "loq",
                     below_limit = "half")
  ids <- unique(e$data$mesocosm)
  expect_length(ids, 12L)
  expect_true(all(grepl("^treated t[0-9]+ #[12]$", ids)))
  expect_identical(e$settings$mesocosm_identity, FALSE)
})

test_that("the functions of one series ask which substance and compartment", {
  e <- ws_small()
  expect_error(calc_twa(e, windows = 7), "2 compartments", class = "cosmet_error_input")
  expect_error(fit_dissipation(e, compartment = "soil"), "not in `x`",
               class = "cosmet_error_input")
  tw <- calc_twa(e, windows = c(7, 14), substance = "M1", compartment = "water")
  expect_identical(nrow(tw), 2L)
  # Trapezoids of the mean of the vessels, by hand
  x <- e$data[e$data$substance == "M1" & e$data$compartment == "water", ]
  m <- tapply(x$value, x$time, mean)
  tt <- as.numeric(names(m))
  keep <- tt <= 7
  by_hand <- sum(diff(tt[keep]) * (head(m[keep], -1) + tail(m[keep], -1)) / 2) / 7
  expect_equal(tw$twa[tw$window == 7], by_hand)
  f <- fit_dissipation(e, substance = "parent", compartment = "water")
  expect_identical(f$settings$substance, "parent")
  expect_true(all(f$estimates$dt50 > 2 & f$estimates$dt50 < 5))
})

test_that("a whole-system sum keeps censored and substituted parts", {
  e <- ws_small("censored")
  d <- kinetic_data(e, "M1", c("water", "sediment"), 1L)
  day1 <- d[d$time == 1, ]
  # Both parts censored: the sum lies between the sums of the bounds
  expect_true(all(day1$value_status == "censored"))
  expect_equal(day1$lower, rep(1, 2))
  expect_equal(day1$upper, rep(3, 2))
  half <- kinetic_data(ws_small("half"), "M1", c("water", "sediment"), 1L)
  expect_true(all(half$value_status[half$time == 1] == "substituted"))
  expect_equal(half$value[half$time == 1], rep(1.5, 2))
  k <- fit_kinetics(e, models = "SFO", compartment = c("water", "sediment"))
  expect_identical(k$endpoints$n_censored, 2L)
})
