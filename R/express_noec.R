#' A NOEC expressed in different exposure metrics
#'
#' `express_noec()` expresses no-observed-effect concentrations given as
#' nominal concentrations (for example those of [derive_noec()]) in the
#' metrics of the measured exposure of a [meso_exposure()] object: the
#' nominal concentration, the initial and the maximum measured concentration,
#' and time-weighted averages over several windows, so that the effect of the
#' choice of metric on the value can be seen.
#'
#' @param x A `meso_exposure` object.
#' @param noec The NOECs: a `meso_noec` object of [derive_noec()] (its rows,
#'   or those with `selected` when `selected = TRUE`), or a vector of nominal
#'   concentrations of tested treatments.
#' @param windows Lengths of the windows of the time-weighted averages, from
#'   the first application (default `c(7, 21, 28)`).
#' @param method,fit,model How the time-weighted averages are computed, as in
#'   [calc_twa()]: `"trapezoid"` (default) from the measured values, or
#'   `"model"` from the curves of `fit`.
#' @param selected With a `meso_noec` object, `TRUE` to keep only the NOECs
#'   of the selected effects (column `selected`; default `FALSE`, all).
#' @param substance,compartment The substance and compartment of the exposure
#'   (defaults: the applied substance, and the only compartment).
#'
#' @details
#' For a NOEC equal to the nominal concentration of a treatment, the metrics
#' are those of that treatment:
#' * `nominal`: the nominal concentration;
#' * `initial`: the mean measured concentration of the first sampling after
#'   the first application;
#' * `maximum`: the largest mean measured concentration after the first
#'   application;
#' * `twa`: the time-weighted average concentration over each window, from
#'   the first application ([calc_twa()]).
#'
#' A NOEC below the lowest concentration (`"<c"`, an effect at the lowest
#' one) is expressed as less than the metrics of the lowest treatment, and a
#' NOEC above the highest (`">c"`) as more than those of the highest
#' treatment (`relation` `"<"` or `">"`). A metric that cannot be computed is
#' `NA` with its `status` and `reason`.
#'
#' The measured metrics take the mean of the mesocosms of the treatment at
#' each sampling. Which metric is relevant depends on the effect and on the
#' exposure profile (the ecotoxicologically relevant concentration of EFSA
#' 2013): the initial or maximum concentration for effects driven by peaks, a
#' time-weighted average when the effect depends on the cumulative exposure.
#'
#' @return A data frame with one row per NOEC and metric (and window): with
#'   a `meso_noec` object, `taxon`, `time` and `noec_label` of the NOEC; then
#'   `treatment`, `nominal` (the nominal concentration of the treatment),
#'   `metric` (`"nominal"`, `"initial"`, `"maximum"` or `"twa"`), `window`
#'   (for `"twa"`), `value`, `relation` (`"="`, `"<"` or `">"`), `label`
#'   (for example `"<1.4"`), `pct_nominal` (100 `value` / `nominal`), `unit`,
#'   `status` and `reason`.
#'
#' @references
#' EFSA Panel on Plant Protection Products and their Residues (2013).
#' Guidance on tiered risk assessment for plant protection products for
#' aquatic organisms in edge-of-field surface waters. *EFSA Journal* 11(7),
#' 3290. \doi{10.2903/j.efsa.2013.3290}
#' @seealso [calc_twa()], [derive_noec()], [compare_nominal()].
#' @export
#' @examples
#' expo <- subset(azoxy_exposure, habitat == "eutrophic_lake")
#' e <- meso_exposure(expo, control = "0", applications = c(0, 14),
#'                    mesocosm_col = "mesocosm", time_col = "day",
#'                    treatment_col = "concentration",
#'                    concentration_col = "concentration",
#'                    value_col = "azoxystrobin", timing_col = "timing",
#'                    unit = "µg/L")
#' # A NOEC of 2 µg/L
#' express_noec(e, noec = 2)
#'
#' # The NOECs of the macroinvertebrates
#' macro <- subset(azoxy, community == "macroinvertebrates" &
#'                   habitat == "eutrophic_lake")
#' d <- meso_data(macro, control = "0", zero_fill = FALSE, mesocosm_col = "tank",
#'                time_col = "day", treatment_col = "concentration",
#'                concentration_col = "concentration", value_col = "abundance",
#'                unit = "individuals/sample")
#' noec <- derive_noec(test_control(transform_response(d, A = 2), method = "dunnett"),
#'                     pre_times = -7)
#' head(express_noec(e, noec, selected = TRUE))
express_noec <- function(x, noec, windows = c(7, 21, 28), method = "trapezoid", fit = NULL,
                         model = NULL, selected = FALSE, substance = NULL,
                         compartment = NULL) {
  check_meso_exposure(x)
  if (missing(noec)) {
    abort_input(paste(
      "`noec` is missing: give the result of derive_noec(), or nominal",
      "concentrations of tested treatments."
    ))
  }
  check_flag(selected)
  x <- select_exposure(x, substance, compartment)
  s <- x$settings
  des <- unique(x$design[!is_control(x$design$treatment, s$control),
                         c("treatment", "concentration"), drop = FALSE])
  if (!s$has_concentration || all(is.na(des$concentration))) {
    abort_input(paste(
      "`x` has no nominal concentrations: give `concentration_col` in",
      "meso_exposure()."
    ))
  }
  conc <- sort(unique(des$concentration))
  if (inherits(noec, "meso_noec")) {
    tab <- noec$noec
    if (selected) tab <- tab[tab$selected %in% TRUE, , drop = FALSE]
    rows <- data.frame(taxon = tab$taxon, time = tab$time, noec_label = tab$noec_label,
                       stringsAsFactors = FALSE)
    rel <- ifelse(grepl("^<", tab$noec_label), "<",
                  ifelse(grepl("^>", tab$noec_label), ">", "="))
    ref <- ifelse(rel == "<", min(conc), ifelse(rel == ">", max(conc), tab$noec))
    keep <- !is.na(ref) & !(tab$status %in% c("not_tested", "not_estimable") & rel == "=" &
                              is.na(tab$noec))
    rows <- rows[keep, , drop = FALSE]
    rel <- rel[keep]
    ref <- ref[keep]
  } else {
    if (!is.numeric(noec) || length(noec) == 0L || anyNA(noec) || any(noec < 0)) {
      abort_input(paste(
        "`noec` must be the result of derive_noec() or a vector of nominal",
        "concentrations of tested treatments."
      ))
    }
    rows <- data.frame(noec_label = format_conc(noec), stringsAsFactors = FALSE)
    rel <- rep("=", length(noec))
    ref <- as.numeric(noec)
  }
  untested <- setdiff(ref, conc)
  if (length(untested) > 0L) {
    abort_input(sprintf(
      paste(
        "The NOECs %s are not nominal concentrations of the treatments of `x` (%s):",
        "the measured metrics exist only for tested concentrations."
      ),
      format_items(format_conc(untested)), format_items(format_conc(conc))
    ))
  }
  metrics <- exposure_metrics(x, windows, method, fit, model)
  out <- list()
  for (i in seq_len(nrow(rows))) {
    trts <- des$treatment[des$concentration == ref[i]]
    m <- metrics[metrics$treatment %in% trts, , drop = FALSE]
    head <- rows[rep(i, nrow(m)), , drop = FALSE]
    lab <- ifelse(is.na(m$value), NA_character_,
                  paste0(if (rel[i] == "=") "" else rel[i], format_conc(signif(m$value, 3))))
    out[[i]] <- data.frame(head, m["treatment"], nominal = m$nominal, metric = m$metric,
                           window = m$window, value = m$value, relation = rel[i],
                           label = lab, pct_nominal = pct_of(m$value, m$nominal),
                           unit = m$unit, status = m$status, reason = m$reason,
                           row.names = NULL, stringsAsFactors = FALSE)
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res
}

# Exposure metrics of each treated treatment: nominal, initial and maximum
# measured mean concentration, and TWAs.
exposure_metrics <- function(x, windows, method, fit, model) {
  s <- x$settings
  twa <- calc_twa(x, windows = windows, method = method, fit = fit, model = model,
                  substance = s$substance, compartment = s$compartment)
  groups <- exposure_groups(x, "treatment")
  unit <- if (is.null(s$unit)) NA_character_ else s$unit
  d <- x$data[!is_control(x$data$treatment, s$control) & x$data$period >= 1L &
                !is.na(x$data$value), , drop = FALSE]
  rows <- list()
  for (i in seq_len(nrow(groups))) {
    trt <- groups$treatment[i]
    nominal <- groups$concentration[i]
    dg <- d[d$treatment == trt, , drop = FALSE]
    key <- paste(format_time_key(dg$time), dg$timing, sep = "\u001f")
    means <- tapply(dg$value, key, mean)
    occ <- unique(dg[c("time", "timing", "period", "elapsed")])
    occ$key <- paste(format_time_key(occ$time), occ$timing, sep = "\u001f")
    occ$mean <- as.numeric(means[occ$key])
    first <- occ[occ$period == 1L, , drop = FALSE]
    first <- first[order(first$elapsed, method = "radix"), , drop = FALSE]
    init <- if (nrow(first) > 0L) first$mean[1L] else NA_real_
    init_reason <- if (nrow(first) > 0L) {
      sprintf("mean of the samples taken %s %s after the first application",
              format(first$elapsed[1L], trim = TRUE), s$time_unit)
    } else {
      "no sample with a value after the first application"
    }
    mx <- if (nrow(occ) > 0L) max(occ$mean) else NA_real_
    tw <- twa[twa$treatment == trt, , drop = FALSE]
    rows[[i]] <- rbind(
      data.frame(treatment = trt, nominal = nominal, metric = c("nominal", "initial", "maximum"),
                 window = NA_real_, value = c(nominal, init, mx), unit = unit,
                 status = c("ok", if (is.na(init)) "not_estimable" else "ok",
                            if (is.na(mx)) "not_estimable" else "ok"),
                 reason = c(NA_character_, init_reason, NA_character_),
                 stringsAsFactors = FALSE),
      data.frame(treatment = trt, nominal = nominal, metric = rep("twa", nrow(tw)),
                 window = tw$window, value = tw$twa, unit = unit, status = tw$status,
                 reason = tw$reason, stringsAsFactors = FALSE)
    )
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}
