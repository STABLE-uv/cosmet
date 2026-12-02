#' Exchange data and fits with mkin
#'
#' cosmet fits the kinetic models with an analytic solution (the parent
#' models of [fit_kinetics()], SFO-SFO with one metabolite, and the
#' water-sediment model of [fit_water_sediment()]). For models with more
#' metabolites or compartments, solved as systems of differential equations,
#' the 'mkin' package is the engine: `to_mkin()` converts the data of a
#' [meso_exposure()] object into the format of [mkin::mkinfit()], and
#' `from_mkin()` brings back an mkin fit (endpoints, chi-square errors,
#' parameters and curves, for printing and for [plot_kinetics()]), or an
#' mkin dataset as a data frame for [meso_exposure()].
#'
#' @param x A `meso_exposure` object.
#' @param substances,compartments The substances and compartments to convert
#'   (default all).
#' @param treatment The treatment to convert; required when `x` has more than
#'   one treated treatment (mkin fits one dataset at a time). The values of
#'   its mesocosms are the replicates.
#' @param period The application period (default 1); times are counted from
#'   its application.
#' @param compartment_codes Short names of the compartments for the names of
#'   the mkin variables (`substance_code`), named by compartment. Defaults to
#'   `w`, `s` and `t` for `"water"`, `"sediment"` and `"total"` and to the
#'   compartment itself otherwise. With a single compartment the variables are
#'   named after the substances.
#'
#' @details
#' `to_mkin()` returns the values with a number (measured, zero or
#' substituted by [meso_exposure()]); missing, omitted and censored values
#' are left out, as mkin cannot use censored values. The names of the mkin
#' variables are made syntactic, and the attribute `"cosmet"` keeps the
#' substance, compartment, unit and application of each, so that
#' `from_mkin(fit, data = )` can name them back.
#'
#' `from_mkin()` takes the endpoints of [mkin::endpoints()], the chi-square
#' errors of [mkin::mkinerrmin()] (as percentages), the parameters of the
#' summary of the fit (back-transformed, with the t-tests of mkin) and the
#' fitted curves of [mkin::mkinpredict()]. Given an mkin dataset (an
#' `mkinds` object or a data frame with columns `name`, `time` and `value`),
#' it returns a data frame with columns `substance`, `compartment`, `time`,
#' `replicate` and `value`, splitting the variable names at the last
#' underscore when what follows is a code of `compartment_codes`.
#'
#' @return `to_mkin()`: a data frame with columns `name`, `time` and `value`.
#'   `from_mkin()`: for a fit, an object of class `meso_mkin`, a list with
#'   `endpoints` (one row per variable: `variable`, `substance`,
#'   `compartment`, `dt50`, `dt90`, `dt50_back`, `dt50_k1`, `dt50_k2`,
#'   `chi2_err`, `chi2_ok`, `n_par` and `df`), `formation` (`from`, `to`,
#'   `ff`), `parameters`, `fitted`, `curves` and `settings`; for a dataset, a
#'   data frame.
#'
#' @references
#' Ranke J (2025). mkin: Kinetic Evaluation of Chemical Degradation Data. R
#' package. \url{https://CRAN.R-project.org/package=mkin}
#' @seealso [fit_kinetics()], [fit_water_sediment()], [plot_kinetics()].
#' @export
#' @examples
#' ws <- meso_exposure(subset(water_sediment, system == "river"), control = NULL,
#'                     applications = 0, mesocosm_col = NULL, time_col = "day",
#'                     treatment_col = NULL, substance_col = "substance",
#'                     compartment_col = "compartment", parent = "parent",
#'                     unit = "% applied", limit_col = "limit", lod_col = "lod",
#'                     loq_col = "loq", below_limit = "focus")
#' md <- to_mkin(ws)
#' head(md)
#' @examplesIf requireNamespace("mkin", quietly = TRUE)
#' # Parent and M1, each in water and sediment, with transfer between them
#' m <- mkin::mkinmod(
#'   parent_w = mkin::mkinsub("SFO", c("parent_s", "M1_w")),
#'   parent_s = mkin::mkinsub("SFO", c("parent_w", "M1_s")),
#'   M1_w = mkin::mkinsub("SFO", "M1_s"),
#'   M1_s = mkin::mkinsub("SFO", "M1_w"), quiet = TRUE
#' )
#' # mkin leaves out values of zero (here, the start of the sediment and M1)
#' f <- mkin::mkinfit(m, md[md$value > 0, ], quiet = TRUE)
#' res <- from_mkin(f, data = md)
#' res
#'
#' # An mkin dataset as a data frame for meso_exposure()
#' head(from_mkin(mkin::test_data_from_UBA_2014[[1]]))
to_mkin <- function(x, substances = NULL, compartments = NULL, treatment = NULL,
                    period = 1, compartment_codes = NULL) {
  check_meso_exposure(x)
  s <- x$settings
  if (is.null(substances)) substances <- s$substances
  if (is.null(compartments)) compartments <- s$compartments
  check_subset(substances, s$substances, "substances")
  check_subset(compartments, s$compartments, "compartments")
  treated <- s$treatments[!is_control(s$treatments, s$control)]
  if (is.null(treatment)) {
    if (length(treated) > 1L) {
      abort_input(sprintf(
        "`x` has %d treatments (%s): choose one with `treatment`; mkin fits one dataset at a time.",
        length(treated), format_items(quote_items(treated))
      ))
    }
    treatment <- treated
  }
  check_string(treatment)
  if (!treatment %in% treated) {
    abort_input(sprintf("`treatment` = %s is not a treated treatment of `x` (%s).",
                        quote_items(treatment), format_items(quote_items(treated))))
  }
  check_number(period, lower = 1)
  apps <- x$applications[x$applications$treatment == treatment, , drop = FALSE]
  if (period != round(period) || period > nrow(apps)) {
    abort_input(sprintf("`period` must be a whole number from 1 to %d.", nrow(apps)))
  }
  codes <- mkin_codes(compartments, compartment_codes)
  d <- x$data
  d <- d[d$treatment == treatment & d$period == period & d$substance %in% substances &
           d$compartment %in% compartments &
           d$value_status %in% c("measured", "zero", "substituted"), , drop = FALSE]
  base <- if (length(compartments) == 1L) d$substance else
    paste(d$substance, codes[d$compartment], sep = "_")
  name <- mkin_name(base)
  map <- unique(data.frame(name = name, substance = d$substance, compartment = d$compartment,
                           stringsAsFactors = FALSE))
  out <- data.frame(name = name, time = d$elapsed, value = d$value, stringsAsFactors = FALSE)
  ord <- order(match(out$name, unique(mkin_name(
    if (length(compartments) == 1L) substances else
      paste(rep(substances, each = length(compartments)),
            codes[rep(compartments, length(substances))], sep = "_")
  ))), out$time, method = "radix")
  out <- out[ord, , drop = FALSE]
  rownames(out) <- NULL
  attr(out, "cosmet") <- list(
    names = map, treatment = treatment, period = as.integer(period),
    application = apps$time[period],
    unit = if (is.null(s$unit)) NULL else unname(s$unit[compartments[1L]]),
    time_unit = s$time_unit
  )
  out
}

# Codes of the compartments for the names of mkin variables.
mkin_codes <- function(compartments, codes = NULL, call = sys.call(-1)) {
  default <- c(water = "w", sediment = "s", total = "t")
  out <- ifelse(compartments %in% names(default), default[compartments], compartments)
  names(out) <- compartments
  if (!is.null(codes)) {
    if (!is.character(codes) || is.null(names(codes)) || anyNA(codes)) {
      abort_input("`compartment_codes` must be a character vector named by compartment.",
                  call = call)
    }
    out[intersect(names(codes), compartments)] <- codes[intersect(names(codes), compartments)]
  }
  out
}

# Syntactic names for mkin variables.
mkin_name <- function(x) {
  x <- gsub("[^A-Za-z0-9_]", "_", x)
  ifelse(grepl("^[A-Za-z]", x), x, paste0("v", x))
}

check_subset <- function(x, choices, arg, call = sys.call(-1)) {
  if (!is.character(x) || length(x) == 0L || anyNA(x)) {
    abort_input(sprintf("`%s` must be a character vector.", arg), call = call)
  }
  bad <- setdiff(x, choices)
  if (length(bad) > 0L) {
    abort_input(sprintf("`%s` has %s, which %s not in `x` (%s).", arg,
                        format_items(quote_items(bad)), if (length(bad) == 1L) "is" else "are",
                        format_items(quote_items(choices))), call = call)
  }
  invisible(x)
}

#' @rdname to_mkin
#' @param object An mkin fit ([mkin::mkinfit()]), or an mkin dataset (an
#'   `mkinds` object or a data frame with columns `name`, `time` and
#'   `value`).
#' @param data For a fit, the result of `to_mkin()` that was fitted, to name
#'   the variables back by substance and compartment; or `NULL`.
#' @param chi2_threshold Chi-square error (%) below which a fit is acceptable
#'   by that criterion (default 15).
#' @export
from_mkin <- function(object, data = NULL, compartment_codes = NULL, chi2_threshold = 15) {
  if (inherits(object, "mkinds") || (is.data.frame(object) &&
                                     all(c("name", "time", "value") %in% names(object)))) {
    return(mkin_dataset(object, compartment_codes))
  }
  if (!inherits(object, "mkinfit")) {
    abort_input(sprintf(
      "`object` must be an mkin fit (mkinfit) or an mkin dataset, not %s.",
      class(object)[1L]
    ))
  }
  check_installed("mkin", "convert an mkin fit")
  check_number(chi2_threshold, lower = 0, include_lower = FALSE)
  info <- if (is.null(data)) NULL else attr(data, "cosmet")
  map <- if (is.null(info)) NULL else info$names
  name_of <- function(v, what) {
    if (is.null(map)) return(if (what == "substance") v else rep(NA_character_, length(v)))
    out <- map[[what]][match(v, map$name)]
    if (what == "substance") ifelse(is.na(out), v, out) else out
  }
  ep <- mkin::endpoints(object)
  dist <- ep$distimes
  vars <- rownames(dist)
  err <- mkin::mkinerrmin(object)
  col_or_na <- function(df, col) if (col %in% names(df)) df[[col]] else rep(NA_real_, nrow(df))
  endpoints <- data.frame(
    variable = vars, substance = name_of(vars, "substance"),
    compartment = name_of(vars, "compartment"),
    dt50 = dist$DT50, dt90 = dist$DT90,
    dt50_back = col_or_na(dist, "DT50back"),
    dt50_k1 = col_or_na(dist, "DT50_k1"), dt50_k2 = col_or_na(dist, "DT50_k2"),
    chi2_err = 100 * err[vars, "err.min"], n_par = err[vars, "n.optim"],
    df = err[vars, "df"], stringsAsFactors = FALSE
  )
  endpoints$chi2_ok <- endpoints$chi2_err <= chi2_threshold
  bpar <- summary(object)$bpar
  pv <- function(col) {
    if (col %in% colnames(bpar)) unname(bpar[, col]) else rep(NA_real_, nrow(bpar))
  }
  parameters <- data.frame(parameter = rownames(bpar), estimate = pv("Estimate"),
                           se = pv("se_notrans"), lower = pv("Lower"), upper = pv("Upper"),
                           t_value = pv("t value"), p_value = pv("Pr(>t)"),
                           stringsAsFactors = FALSE)
  fpar <- parameters[grepl("^f_.+_to_.+$", parameters$parameter), , drop = FALSE]
  formation <- if (nrow(fpar) == 0L) {
    data.frame(from = character(), to = character(), ff = numeric(),
               stringsAsFactors = FALSE)
  } else {
    pieces <- regmatches(fpar$parameter, regexec("^f_(.+)_to_(.+)$", fpar$parameter))
    data.frame(from = vapply(pieces, `[`, "", 2L), to = vapply(pieces, `[`, "", 3L),
               ff = fpar$estimate, stringsAsFactors = FALSE)
  }
  obs <- object$data
  fitted <- data.frame(time = obs$time, variable = as.character(obs$variable),
                       value = obs$observed, fitted = obs$predicted,
                       residual = obs$observed - obs$predicted, stringsAsFactors = FALSE)
  fitted$substance <- name_of(fitted$variable, "substance")
  fitted$compartment <- name_of(fitted$variable, "compartment")
  tt <- seq(0, max(obs$time, na.rm = TRUE), length.out = 201L)
  # The model method, with named arguments: the fit method of mkin 1.2.10
  # passes its arguments by position to it.
  pred <- mkin::mkinpredict(
    object$mkinmod, odeparms = object$bparms.ode, odeini = object$bparms.state,
    outtimes = tt,
    solution_type = if (is.null(object$solution_type)) "deSolve" else object$solution_type,
    atol = if (is.null(object$atol)) 1e-8 else object$atol,
    rtol = if (is.null(object$rtol)) 1e-10 else object$rtol
  )
  pred <- as.data.frame(pred)
  curves <- do.call(rbind, lapply(intersect(names(pred), vars), function(v) {
    data.frame(time = pred$time, variable = v, fit = pred[[v]], stringsAsFactors = FALSE)
  }))
  curves$substance <- name_of(curves$variable, "substance")
  curves$compartment <- name_of(curves$variable, "compartment")
  application <- if (is.null(info)) 0 else info$application
  fitted$elapsed <- fitted$time
  fitted$time <- fitted$time + application
  curves$elapsed <- curves$time
  curves$time <- curves$time + application
  settings <- list(
    model = names(object$mkinmod$spec), chi2_threshold = chi2_threshold,
    treatment = if (is.null(info)) NA_character_ else info$treatment,
    period = if (is.null(info)) NA_integer_ else info$period, application = application,
    unit = if (is.null(info)) NULL else info$unit,
    time_unit = if (is.null(info)) "d" else info$time_unit
  )
  structure(list(endpoints = endpoints, formation = formation, parameters = parameters,
                 fitted = fitted, curves = curves, settings = settings),
            class = "meso_mkin")
}

# An mkin dataset as a data frame for meso_exposure().
mkin_dataset <- function(object, compartment_codes = NULL) {
  d <- if (inherits(object, "mkinds")) object$data else object
  d <- as.data.frame(d)
  name <- as.character(d$name)
  codes <- c(w = "water", s = "sediment", t = "total")
  if (!is.null(compartment_codes)) {
    codes <- stats::setNames(names(compartment_codes), unname(compartment_codes))
  }
  pieces <- regmatches(name, regexec("^(.+)_([^_]+)$", name))
  has_code <- vapply(pieces, function(p) length(p) == 3L && p[3L] %in% names(codes),
                     logical(1))
  substance <- ifelse(has_code, vapply(pieces, function(p) if (length(p) == 3L) p[2L] else "",
                                       ""), name)
  compartment <- ifelse(has_code, codes[vapply(pieces, function(p) {
    if (length(p) == 3L) p[3L] else ""
  }, "")], NA_character_)
  if (all(is.na(compartment))) compartment <- rep("water", length(name))
  compartment[is.na(compartment)] <- "unknown"
  key <- paste(name, format_time_key(d$time), sep = "\u001f")
  out <- data.frame(substance = substance, compartment = unname(compartment),
                    time = as.numeric(d$time),
                    replicate = as.integer(stats::ave(seq_along(key), key, FUN = seq_along)),
                    value = as.numeric(d$value), stringsAsFactors = FALSE)
  rownames(out) <- NULL
  out
}

#' @export
print.meso_mkin <- function(x, digits = 3, ...) {
  s <- x$settings
  cat("<meso_mkin>\n")
  cat(sprintf("mkin fit of %d variables (%s)%s\n", nrow(x$endpoints),
              paste(x$endpoints$variable, collapse = ", "),
              if (is.na(s$treatment)) "" else sprintf("; treatment %s, period %d",
                                                      s$treatment, s$period)))
  fmt <- function(v) fmt_signif(v, digits)
  e <- x$endpoints
  tab <- data.frame(variable = e$variable, substance = e$substance,
                    compartment = ifelse(is.na(e$compartment), "", e$compartment),
                    DT50 = fmt(e$dt50), DT90 = fmt(e$dt90), `chi2 err %` = fmt(e$chi2_err),
                    check.names = FALSE, stringsAsFactors = FALSE)
  names(tab)[4:5] <- paste0(names(tab)[4:5], " (", s$time_unit, ")")
  print(tab, row.names = FALSE, right = FALSE)
  if (nrow(x$formation) > 0L) {
    cat("\nFormation fractions:\n")
    ff <- x$formation
    cat(paste0("  ", ff$from, " -> ", ff$to, ": ", fmt(ff$ff), collapse = "\n"), "\n",
        sep = "")
  }
  invisible(x)
}
