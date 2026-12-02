#' Plot kinetic fits
#'
#' `plot_kinetics()` draws the values of a kinetic fit with its fitted curves
#' (the visual assessment that FOCUS asks for besides the chi-square error),
#' or its residuals: the parent models of [fit_kinetics()] in one panel per
#' treatment (or mesocosm) and period, the SFO-SFO fit with a panel per
#' substance, the water-sediment model of [fit_water_sediment()] with the
#' water, the sediment and the whole system, and an mkin fit brought back by
#' [from_mkin()] with a panel per variable. Needs the optional packages
#' 'ggplot2' and 'viridisLite'.
#'
#' @param x A `meso_kinetics`, `meso_water_sediment` or `meso_mkin` object.
#' @param show `"fit"` (default): values and fitted curves; `"residuals"`:
#'   residuals (value minus fitted) against time.
#' @param models With a [fit_kinetics()] fit, the models to draw, or `NULL`
#'   (default) for all.
#' @param scale `"linear"` (default) or `"log"` (logarithmic axis of the
#'   values; the zeros are not drawn).
#' @param xlab,ylab Labels of the axes (defaults: `"Time"`, and the unit of
#'   the values).
#' @param palette Colour map, as in [plot_prc()].
#'
#' @details
#' Each value is a point; values substituted for a limit by
#' [meso_exposure()] are open circles, and censored values are drawn at their
#' upper limit as open triangles pointing down. The colours tell apart the
#' models, or the compartments.
#'
#' @return A ggplot object.
#' @references
#' FOCUS (2014). *Generic guidance for estimating persistence and degradation
#' kinetics from environmental fate studies on pesticides in EU registration*,
#' version 1.1 (18 December 2014), section 6.3.1.1.
#' @seealso [fit_kinetics()], [fit_water_sediment()], [from_mkin()],
#'   [plot_mass_balance()].
#' @export
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("viridisLite", quietly = TRUE)
#' ws <- meso_exposure(subset(water_sediment, system == "pond"), control = NULL,
#'                     applications = 0, mesocosm_col = NULL, time_col = "day",
#'                     treatment_col = NULL, substance_col = "substance",
#'                     compartment_col = "compartment", parent = "parent",
#'                     unit = "% applied", limit_col = "limit", lod_col = "lod",
#'                     loq_col = "loq", below_limit = "focus")
#' k <- fit_kinetics(ws, models = c("SFO", "FOMC", "DFOP"),
#'                   compartment = c("water", "sediment"))
#' plot_kinetics(k, xlab = "Day")
#' plot_kinetics(k, show = "residuals", xlab = "Day")
#' plot_kinetics(fit_water_sediment(ws), xlab = "Day")
plot_kinetics <- function(x, show = "fit", models = NULL, scale = "linear", xlab = "Time",
                          ylab = NULL, palette = getOption("cosmet.palette", "viridis")) {
  if (!inherits(x, c("meso_kinetics", "meso_water_sediment", "meso_mkin"))) {
    abort_input(sprintf(
      paste(
        "`x` must be the result of fit_kinetics(), fit_water_sediment() or",
        "from_mkin(), not %s."
      ),
      class(x)[1L]
    ))
  }
  check_installed(c("ggplot2", "viridisLite"), "plot kinetic fits")
  check_choice(show, c("fit", "residuals"))
  check_choice(scale, c("linear", "log"))
  check_string(xlab)
  check_string(ylab, allow_null = TRUE)
  check_choice(palette, plot_palettes)
  s <- x$settings
  unit <- s$unit
  if (is.null(ylab)) ylab <- if (is.null(unit)) "Value" else unit

  pts <- kinetic_points(x)
  cur <- kinetic_curves(x)
  if (inherits(x, "meso_kinetics") && !is.null(models)) {
    bad <- setdiff(models, s$models)
    if (length(bad) > 0L) {
      abort_input(sprintf("`models` has %s, which `x` did not fit (%s).",
                          format_items(quote_items(bad)), format_items(quote_items(s$models))))
    }
    pts <- pts[pts$colour %in% models | pts$colour == "", , drop = FALSE]
    cur <- cur[cur$colour %in% models, , drop = FALSE]
  }
  lev <- unique(c(cur$colour, pts$colour[nzchar(pts$colour)]))
  steps <- palette_steps(max(length(lev), 1L), palette, 0.1, 0.8)
  cols <- stats::setNames(steps[seq_along(lev)], lev)
  pts$panel <- factor(pts$panel, levels = unique(c(cur$panel, pts$panel)))
  cur$panel <- factor(cur$panel, levels = levels(pts$panel))

  if (show == "residuals") {
    res <- pts[!is.na(pts$fitted) & !is.na(pts$value), , drop = FALSE]
    res$residual <- res$value - res$fitted
    p <- ggplot2::ggplot(res, ggplot2::aes(x = .data$time, y = .data$residual,
                                           colour = .data$colour)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "#898781") +
      ggplot2::geom_point(size = 1.8) +
      ggplot2::facet_wrap(ggplot2::vars(.data$panel), scales = "free_y") +
      ggplot2::scale_colour_manual(values = cols, breaks = lev, name = NULL,
                                   guide = if (length(lev) > 1L) "legend" else "none") +
      ggplot2::labs(x = xlab, y = paste("Residual,", ylab))
    return(kinetic_theme(p))
  }
  obs <- unique(pts[c("panel", "time", "value", "kind", "point_colour")])
  if (scale == "log") {
    obs <- obs[!is.na(obs$value) & obs$value > 0, , drop = FALSE]
    cur <- cur[cur$fit > 0, , drop = FALSE]
  }
  p <- ggplot2::ggplot() +
    ggplot2::geom_line(data = cur, ggplot2::aes(x = .data$time, y = .data$fit,
                                                colour = .data$colour,
                                                group = interaction(.data$colour, .data$line)),
                       linewidth = 0.7) +
    ggplot2::geom_point(data = obs, ggplot2::aes(x = .data$time, y = .data$value,
                                                 shape = .data$kind),
                        colour = ifelse(nzchar(obs$point_colour),
                                        cols[obs$point_colour], "#3d3d3a"),
                        size = 1.9, stroke = 0.6) +
    ggplot2::scale_shape_manual(values = c(measured = 16, substituted = 1, censored = 6),
                                name = NULL, drop = TRUE,
                                guide = if (length(unique(obs$kind)) > 1L) "legend" else "none") +
    ggplot2::scale_colour_manual(values = cols, breaks = lev, name = NULL,
                                 guide = if (length(lev) > 1L) "legend" else "none") +
    ggplot2::facet_wrap(ggplot2::vars(.data$panel), scales = "free_y") +
    ggplot2::labs(x = xlab, y = ylab)
  if (scale == "log") p <- p + ggplot2::scale_y_log10()
  kinetic_theme(p)
}

kinetic_theme <- function(p) {
  p + ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(legend.position = "top", strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold"))
}

# Observed values of a fit, with their panel, the colour of their series and
# the fitted value.
kinetic_points <- function(x) {
  s <- x$settings
  f <- x$fitted
  if (inherits(x, "meso_mkin")) {
    return(data.frame(panel = mkin_panel(f$variable, f$substance, f$compartment),
                      time = f$time, value = f$value, fitted = f$fitted,
                      kind = "measured", colour = "fit", point_colour = "",
                      stringsAsFactors = FALSE))
  }
  gkey <- if (s$by == "treatment") "treatment" else "mesocosm"
  grp <- group_label(f[[gkey]], f$period, s)
  kind <- ifelse(f$value_status == "censored", "censored",
                 ifelse(f$value_status == "substituted", "substituted", "measured"))
  value <- ifelse(kind == "censored", f$upper, f$value)
  if (inherits(x, "meso_water_sediment")) {
    panel <- grp
    colour <- f$compartment
    point_colour <- f$compartment
  } else {
    panel <- if (!is.null(s$metabolite)) paste_panel(grp, f$substance) else grp
    colour <- f$model
    point_colour <- ""
  }
  data.frame(panel = panel, time = f$time, value = value, fitted = f$fitted, kind = kind,
             colour = colour, point_colour = point_colour, stringsAsFactors = FALSE)
}

# Fitted curves of a fit, with their panel and colour.
kinetic_curves <- function(x) {
  s <- x$settings
  if (inherits(x, "meso_mkin")) {
    cv <- x$curves
    return(data.frame(panel = mkin_panel(cv$variable, cv$substance, cv$compartment),
                      time = cv$time, fit = cv$fit, colour = "fit", line = cv$variable,
                      stringsAsFactors = FALSE))
  }
  pr <- stats::predict(x)
  if (nrow(pr) == 0L) {
    return(data.frame(panel = character(), time = numeric(), fit = numeric(),
                      colour = character(), line = character()))
  }
  gkey <- if (s$by == "treatment") "treatment" else "mesocosm"
  grp <- group_label(pr[[gkey]], pr$period, s)
  if (inherits(x, "meso_water_sediment")) {
    colour <- ifelse(pr$compartment %in% c(s$water, s$sediment), pr$compartment,
                     "whole system")
    data.frame(panel = grp, time = pr$time, fit = pr$fit, colour = colour,
               line = paste(pr$period), stringsAsFactors = FALSE)
  } else {
    panel <- if (!is.null(s$metabolite)) paste_panel(grp, pr$substance) else grp
    data.frame(panel = panel, time = pr$time, fit = pr$fit, colour = pr$model,
               line = paste(pr$period), stringsAsFactors = FALSE)
  }
}

group_label <- function(group, period, s) {
  several_groups <- length(unique(group)) > 1L
  several_periods <- length(s$periods) > 1L
  out <- if (several_groups) as.character(group) else rep("", length(group))
  if (several_periods) out <- trimws(paste(out, "period", period))
  out
}

paste_panel <- function(a, b) ifelse(nzchar(a), paste(a, b, sep = ": "), b)

mkin_panel <- function(variable, substance, compartment) {
  ifelse(is.na(compartment), variable, paste(substance, "in", compartment))
}

#' Plot the mass balance of a water-sediment study
#'
#' `plot_mass_balance()` draws, at each sampling time, the mean amounts of
#' every substance in every compartment of a [meso_exposure()] object as
#' stacked bars, with their sum (the recovery) as a line: the distribution of
#' the applied substance and its metabolites between the water and the
#' sediment, and how much of the applied amount is accounted for. It needs
#' values in a percentage unit (such as the percentage of the applied
#' radioactivity), the same in all the compartments. Needs the optional
#' packages 'ggplot2' and 'viridisLite'.
#'
#' @param x A `meso_exposure` object with values in percent.
#' @param treatment The treatment to draw; required when `x` has more than
#'   one treated treatment.
#' @param xlab Label of the time axis (default `"Time"`).
#' @param palette Colour map, as in [plot_prc()].
#'
#' @details
#' Each bar adds up the mean of the replicates of each substance and
#' compartment at a sampling time (missing, omitted and censored values are
#' left out of the means). The recovery is the sum of the means; a dashed line
#' marks 100 %. The bars are drawn at evenly spaced positions, labelled with
#' the sampling times.
#'
#' @return A ggplot object.
#' @seealso [meso_exposure()], [fit_water_sediment()], [plot_kinetics()].
#' @export
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("viridisLite", quietly = TRUE)
#' ws <- meso_exposure(subset(water_sediment, system == "river"), control = NULL,
#'                     applications = 0, mesocosm_col = NULL, time_col = "day",
#'                     treatment_col = NULL, substance_col = "substance",
#'                     compartment_col = "compartment", parent = "parent",
#'                     unit = "% applied", limit_col = "limit", lod_col = "lod",
#'                     loq_col = "loq", below_limit = "focus")
#' plot_mass_balance(ws, xlab = "Day")
plot_mass_balance <- function(x, treatment = NULL, xlab = "Time",
                              palette = getOption("cosmet.palette", "viridis")) {
  check_meso_exposure(x)
  check_installed(c("ggplot2", "viridisLite"), "plot the mass balance")
  check_string(xlab)
  check_choice(palette, plot_palettes)
  s <- x$settings
  units <- unique(s$unit)
  if (is.null(s$unit) || length(units) != 1L || !grepl("%", units, fixed = TRUE)) {
    abort_input(paste(
      "The mass balance needs the values of all the compartments in the same",
      "percentage unit (such as % of the applied radioactivity): give it in",
      "`unit` of meso_exposure()."
    ))
  }
  treated <- s$treatments[!is_control(s$treatments, s$control)]
  if (is.null(treatment)) {
    if (length(treated) > 1L) {
      abort_input(sprintf("`x` has %d treatments (%s): choose one with `treatment`.",
                          length(treated), format_items(quote_items(treated))))
    }
    treatment <- treated
  }
  check_choice(treatment, treated)
  d <- x$data[x$data$treatment == treatment & !is.na(x$data$value) & x$data$period >= 1L, ,
              drop = FALSE]
  d$part <- paste(d$substance, "in", d$compartment)
  parts <- unique(paste(rep(s$substances, each = length(s$compartments)), "in",
                        rep(s$compartments, length(s$substances))))
  parts <- parts[parts %in% d$part]
  d$occasion <- paste(format_time_key(d$time), d$timing, sep = "\u001f")
  key <- paste(d$occasion, d$part, sep = "\u001e")
  first <- !duplicated(key)
  means <- d[first, c("time", "timing", "occasion", "part"), drop = FALSE]
  means$value <- as.numeric(tapply(d$value, key, mean)[key[first]])
  occ <- unique(means[c("time", "timing", "occasion")])
  occ <- occ[order(occ$time, match(occ$timing, c("before", "after"), nomatch = 0L),
                   method = "radix"), , drop = FALSE]
  occ$pos <- seq_len(nrow(occ))
  occ$label <- format(occ$time, trim = TRUE, drop0trailing = TRUE)
  means$pos <- occ$pos[match(means$occasion, occ$occasion)]
  means$part <- factor(means$part, levels = rev(parts))
  total <- stats::aggregate(value ~ pos, data = means, FUN = sum)
  cols <- stats::setNames(palette_steps(length(parts), palette, 0.15, 0.85), parts)
  p <- ggplot2::ggplot() +
    ggplot2::geom_col(data = means, ggplot2::aes(x = .data$pos, y = .data$value,
                                                 fill = .data$part),
                      width = 0.75, colour = "#ffffff", linewidth = 0.3) +
    ggplot2::geom_hline(yintercept = 100, linetype = "dashed", colour = "#898781") +
    ggplot2::geom_line(data = total, ggplot2::aes(x = .data$pos, y = .data$value),
                       colour = "#3d3d3a", linewidth = 0.5) +
    ggplot2::geom_point(data = total, ggplot2::aes(x = .data$pos, y = .data$value),
                        colour = "#3d3d3a", size = 1.6) +
    ggplot2::scale_fill_manual(values = cols, breaks = parts, name = NULL) +
    ggplot2::scale_x_continuous(breaks = occ$pos, labels = occ$label) +
    ggplot2::labs(x = xlab, y = s$unit[[1L]])
  kinetic_theme(p)
}
