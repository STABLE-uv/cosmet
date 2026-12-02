test_that("the models leave half of m0 at the DT50 and a tenth at the DT90", {
  pars <- list(SFO = c(m0 = 100, k = 0.1), FOMC = c(m0 = 100, alpha = 1.5, beta = 8),
               DFOP = c(m0 = 100, k1 = 0.5, k2 = 0.02, g = 0.4),
               HS = c(m0 = 100, k1 = 0.2, k2 = 0.03, tb = 6))
  for (m in names(pars)) {
    spec <- kinetic_model(m)
    p <- pars[[m]]
    expect_equal(spec$f(spec$dtx(p, 0.5), p), 50, tolerance = 1e-8)
    expect_equal(spec$f(spec$dtx(p, 0.1), p), 10, tolerance = 1e-8)
  }
  # FOMC and HS in closed form
  expect_equal(kinetic_model("FOMC")$dtx(pars$FOMC, 0.5), 8 * (2^(1 / 1.5) - 1))
  expect_equal(kinetic_model("HS")$dtx(pars$HS, 0.5), log(2) / 0.2)
  expect_equal(kinetic_model("HS")$dtx(pars$HS, 0.1), 6 + (log(10) - 0.2 * 6) / 0.03)
})

test_that("the chi-square error follows FOCUS, from the means of the replicates", {
  t <- c(0, 0, 7, 7, 14, 14, 28, 28)
  y <- c(101, 99, 61, 59, 36, 34, 13, 11)
  pred <- 100 * exp(-0.07 * t)
  obs <- c(100, 60, 35, 12)
  calc <- 100 * exp(-0.07 * c(0, 7, 14, 28))
  expected <- 100 * sqrt(sum((calc - obs)^2) / (stats::qchisq(0.95, 2) * mean(obs)^2))
  expect_equal(chi2_error(t, y, pred, 2L), expected)
  expect_true(is.na(chi2_error(t[1:4], y[1:4], pred[1:4], 2L)))
})

test_that("fit_kinetics() gives the FOCUS reference values", {
  skip_if_not_installed("mkin")
  # Reference values of FOCUS (2006) for its datasets A to D (those with
  # references for each model), computed with several programs (in mkin).
  # The estimates must fall within the range of the programs, widened by
  # 0.5 %, and be within 0.5 % of their median (except HS on B, where the
  # programs disagree).
  refs <- list(SFO = mkin::FOCUS_2006_SFO_ref_A_to_F, FOMC = mkin::FOCUS_2006_FOMC_ref_A_to_F,
               HS = mkin::FOCUS_2006_HS_ref_A_to_F, DFOP = mkin::FOCUS_2006_DFOP_ref_A_to_B)
  for (m in names(refs)) {
    r <- refs[[m]]
    for (ds in intersect(as.character(unique(stats::na.omit(r$dataset))), LETTERS[1:5])) {
      d <- getExportedValue("mkin", paste0("FOCUS_2006_", ds))
      e <- focus_exposure(d[d$name == "parent", ])
      est <- fit_kinetics(e, models = m)$endpoints
      rr <- r[r$dataset %in% ds, ]
      for (v in c("DT50", "DT90")) {
        got <- est[[tolower(v)]]
        ref <- rr[[v]]
        expect_gte(got, min(ref, na.rm = TRUE) * 0.995)
        expect_lte(got, max(ref, na.rm = TRUE) * 1.005)
        if (!(m == "HS" && ds == "B")) {
          expect_equal(got, stats::median(ref, na.rm = TRUE), tolerance = 0.005,
                       label = paste(m, ds, v))
        }
      }
    }
  }
  # Water column and whole system of dataset F (Level P-I, SFO)
  f <- mkin::FOCUS_2006_F
  e <- meso_exposure(f, control = NULL, applications = 0, mesocosm_col = NULL,
                     treatment_col = NULL, time_col = "time", value_col = "value",
                     compartment_col = "name", unit = "% applied")
  for (cmp in c("water", "system")) {
    got <- fit_kinetics(e, models = "SFO", compartment = cmp)$endpoints
    rr <- mkin::FOCUS_2006_SFO_ref_A_to_F
    rr <- rr[rr$dataset %in% paste("F", cmp), ]
    if (nrow(rr) > 0L) {
      expect_equal(got$dt50, stats::median(rr$DT50, na.rm = TRUE), tolerance = 0.005)
    }
  }
})

test_that("fit_kinetics() agrees with mkin on the same data", {
  skip_if_not_installed("mkin")
  # Same least-squares problem as mkin (unweighted, all replicates): equal
  # estimates up to the tolerance of the optimisers, except where mkin stops
  # at a local optimum, where cosmet must not be worse.
  for (ds in c("A", "B", "C", "D")) {
    d <- getExportedValue("mkin", paste0("FOCUS_2006_", ds))
    d <- d[d$name == "parent", ]
    k <- fit_kinetics(focus_exposure(d), models = c("SFO", "FOMC", "DFOP", "HS"))$endpoints
    for (m in c("SFO", "FOMC", "DFOP", "HS")) {
      f <- suppressWarnings(mkin::mkinfit(m, d, quiet = TRUE))
      got <- k[k$model == m, ]
      rss_mkin <- sum(f$data$residual^2)
      expect_lte(got$rss, rss_mkin * (1 + 1e-6))
      if (got$rss > rss_mkin * (1 - 1e-6)) {
        ep <- mkin::endpoints(f)$distimes
        expect_equal(got$dt50, ep$DT50, tolerance = 1e-3, label = paste(ds, m, "DT50"))
        expect_equal(got$dt90, ep$DT90, tolerance = 1e-3, label = paste(ds, m, "DT90"))
        expect_equal(got$chi2_err, 100 * mkin::mkinerrmin(f)["parent", "err.min"],
                     tolerance = 1e-3, label = paste(ds, m, "chi2"))
      }
    }
  }
})

test_that("SFO-SFO agrees with mkin", {
  skip_if_not_installed("mkin")
  d <- mkin::FOCUS_2006_D
  k <- fit_kinetics(focus_exposure(d), models = "SFO", metabolite = "m1")
  m <- mkin::mkinmod(parent = mkin::mkinsub("SFO", "m1"), m1 = mkin::mkinsub("SFO"),
                     quiet = TRUE)
  f <- suppressWarnings(mkin::mkinfit(m, d, quiet = TRUE))
  ep <- mkin::endpoints(f)
  err <- mkin::mkinerrmin(f)
  met <- k$metabolites
  expect_equal(met$ff, unname(ep$ff[["parent_m1"]]), tolerance = 1e-4)
  expect_equal(k$endpoints$dt50, ep$distimes["parent", "DT50"], tolerance = 1e-4)
  expect_equal(met$dt50, ep$distimes["m1", "DT50"], tolerance = 1e-4)
  expect_equal(k$endpoints$chi2_err, 100 * err["parent", "err.min"], tolerance = 1e-3)
  expect_equal(met$chi2_err, 100 * err["m1", "err.min"], tolerance = 1e-3)
  # Standard errors: least squares (as nls) against the likelihood of mkin
  bpar <- summary(f)$bpar
  se <- stats::setNames(k$parameters$se, k$parameters$parameter)
  expect_equal(se[["k"]], bpar["k_parent", "se_notrans"], tolerance = 0.1)
  # Time and size of the largest amount of the metabolite
  kp <- k$parameters$estimate[k$parameters$parameter == "k"]
  km <- met$k
  expect_equal(met$t_max, log(km / kp) / (km - kp))
  expect_equal(met$c_max, max(sfo_sfo_curves(seq(0, 200, by = 0.01), k$endpoints$m0, kp,
                                             met$ff, km)$metabolite), tolerance = 1e-6)
})

test_that("an SFO fit by period matches fit_dissipation(method = 'nonlinear')", {
  e <- meso_exposure_small()
  k <- fit_kinetics(e, models = "SFO")
  d <- fit_dissipation(e, method = "nonlinear")
  est <- merge(k$endpoints, d$estimates, by = c("treatment", "period"))
  expect_equal(est$dt50.x, est$dt50.y, tolerance = 1e-5)
  expect_equal(est$m0, est$c0, tolerance = 1e-5)
  # The TWA of the fitted curves is the same with both fits
  t1 <- calc_twa(e, windows = c(7, 21), method = "model", fit = k)
  t2 <- calc_twa(e, windows = c(7, 21), method = "model", fit = d)
  expect_equal(t1$twa, t2$twa, tolerance = 1e-5)
})

test_that("censored values enter the likelihood, and without them the fit is least squares", {
  set.seed(1)
  t <- rep(c(0, 1, 3, 7, 14, 28, 42, 56), each = 2)
  y <- 100 * exp(-0.08 * t) + stats::rnorm(length(t), 0, 2)
  d <- data.frame(time = t, value = round(pmax(y, 0), 2), name = "parent")
  d$limit <- ifelse(d$value < 3, "<LOQ", NA_character_)
  d$loq <- 3
  d$lod <- 1
  ols <- fit_kinetics(focus_exposure(d[is.na(d$limit), ]), models = "SFO")$endpoints
  cens <- fit_kinetics(focus_exposure(d, limit_col = "limit", lod_col = "lod",
                                      loq_col = "loq", below_limit = "censored"),
                       models = "SFO")
  ce <- cens$endpoints
  expect_identical(ce$n_censored, sum(!is.na(d$limit)))
  expect_equal(ce$dt50, log(2) / 0.08, tolerance = 0.05)
  # The likelihood at the estimate is that of the Tobit model
  p <- stats::setNames(cens$parameters$estimate, cens$parameters$parameter)
  q <- !is.na(d$limit)
  mu <- p[["m0"]] * exp(-p[["k"]] * t)
  sg <- cens$endpoints$sigma
  ll <- sum(stats::dnorm(d$value[!q], mu[!q], sg, log = TRUE)) +
    sum(log(stats::pnorm(3, mu[q], sg) - stats::pnorm(1, mu[q], sg)))
  expect_equal(-2 * ll + 2 * 3, ce$aic, tolerance = 1e-6)
  # Without censored values, the maximum-likelihood route is not used
  expect_identical(ols$n_censored, 0L)
  expect_equal(ols$sigma^2 * ols$df, ols$rss)
})

test_that("fit_kinetics() checks its arguments", {
  e <- ws_exposure()
  expect_error(fit_kinetics(e, models = "FOO"), "must be among", class = "cosmet_error_input")
  expect_error(fit_kinetics(e), "2 compartments", class = "cosmet_error_input")
  expect_error(fit_kinetics(e, compartment = "soil"), "not in `x`",
               class = "cosmet_error_input")
  expect_error(fit_kinetics(e, models = "DFOP", metabolite = "M1", compartment = "water"),
               "SFO-SFO", class = "cosmet_error_input")
  expect_error(fit_kinetics(e, substance = "M9", compartment = "water"), "not in `x`",
               class = "cosmet_error_input")
  mixed <- water_sediment[water_sediment$system == "river", ]
  e2 <- meso_exposure(mixed, control = NULL, applications = 0, mesocosm_col = "vessel",
                      time_col = "day", treatment_col = NULL, substance_col = "substance",
                      compartment_col = "compartment", parent = "parent",
                      unit = c(water = "µg/L", sediment = "µg/kg"), limit_col = "limit",
                      lod_col = "lod", loq_col = "loq", below_limit = "half")
  expect_error(fit_kinetics(e2, compartment = c("water", "sediment")), "different units",
               class = "cosmet_error_input")
})

test_that("fit_kinetics() fits the simulated whole-system decline", {
  k <- fit_kinetics(ws_exposure("pond"), models = c("SFO", "FOMC", "DFOP"),
                    compartment = c("water", "sediment"))
  expect_s3_class(k, "meso_kinetics")
  expect_identical(k$endpoints$model, c("SFO", "FOMC", "DFOP"))
  expect_true(all(k$endpoints$chi2_err < 15))
  # The biphasic models describe the data better than SFO
  expect_true(all(k$endpoints$rss[2:3] < k$endpoints$rss[1]))
  # DFOP puts a very fast first phase on the scatter of the first samples: its
  # parameters are not identifiable, and the fit says so instead of giving
  # intervals.
  dfop <- k$endpoints[k$endpoints$model == "DFOP", ]
  expect_identical(dfop$status, "no_uncertainty")
  expect_true(is.na(dfop$dt50_lower))
  expect_snapshot(print(k))
  pr <- stats::predict(k, times = c(0, 10, 50))
  expect_identical(nrow(pr), 9L)
  expect_identical(stats::predict(k, times = 0, model = "SFO")$fit,
                   k$endpoints$m0[k$endpoints$model == "SFO"])
})
