# ggplot2 graphics.

jp_pal <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300",
            "#4a3aa7", "#e34948")
jp_ink <- c(primary = "#0b0b0b", secondary = "#52514e", muted = "#898781",
            grid = "#e1e0d9", axis = "#c3c2b7")
jp_trend_cols <- c(Increasing = "#d03b3b", Decreasing = "#2a78d6",
                   `No significant change` = "#898781",
                   `Not tested` = "#c3c2b7")

#' Theme and color scales for joinpoint graphics
#'
#' `theme_joinpoint()` is a clean publication theme with hairline horizontal
#' gridlines and recessive axes. `scale_color_joinpoint()` and
#' `scale_fill_joinpoint()` use an eight color qualitative palette whose
#' order keeps adjacent colors distinguishable under color vision
#' deficiency.
#'
#' @param base_size Base font size in points.
#' @param base_family Base font family.
#' @param ... Passed to [ggplot2::discrete_scale()].
#' @param aesthetics Aesthetics the color scale applies to.
#' @return A ggplot2 theme or scale.
#' @examples
#' library(ggplot2)
#' ggplot(us_mortality, aes(year, rate, color = cause)) +
#'   geom_line() +
#'   scale_color_joinpoint() +
#'   theme_joinpoint()
#' @export
theme_joinpoint <- function(base_size = 11, base_family = "") {
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(color = jp_ink[["grid"]],
                                                 linewidth = 0.3),
      axis.line.x = ggplot2::element_line(color = jp_ink[["axis"]],
                                          linewidth = 0.4),
      axis.ticks.x = ggplot2::element_line(color = jp_ink[["axis"]],
                                           linewidth = 0.4),
      axis.ticks.length = ggplot2::unit(3, "pt"),
      axis.text = ggplot2::element_text(color = jp_ink[["secondary"]]),
      axis.title = ggplot2::element_text(color = jp_ink[["primary"]]),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0,
                                         color = jp_ink[["primary"]]),
      plot.title = ggplot2::element_text(face = "bold", hjust = 0),
      plot.title.position = "plot",
      plot.caption = ggplot2::element_text(color = jp_ink[["muted"]],
                                           hjust = 0, size = base_size * 0.8),
      plot.caption.position = "plot",
      legend.position = "bottom",
      legend.title = ggplot2::element_text(color = jp_ink[["secondary"]]),
      panel.spacing = ggplot2::unit(1.2, "lines")
    )
}

#' @rdname theme_joinpoint
#' @export
scale_color_joinpoint <- function(..., aesthetics = "colour") {
  ggplot2::discrete_scale(aesthetics, palette = jp_pal_fun, ...)
}

#' @rdname theme_joinpoint
#' @export
scale_fill_joinpoint <- function(...) {
  ggplot2::discrete_scale("fill", palette = jp_pal_fun, ...)
}

jp_pal_fun <- function(n) {
  if (n > length(jp_pal)) {
    stop("At most ", length(jp_pal), " colors; facet instead.", call. = FALSE)
  }
  jp_pal[seq_len(n)]
}

# Fitted curve on a fine grid, split into pieces at joinpoints and at a
# jump; `segment` is the joinpoint segment of each piece.
jp_curve <- function(f, m, band = TRUE, n = 120L) {
  inc <- f$data$x[f$data$included]
  brk <- sort(unique(c(min(inc), m$tau, f$jump_at, max(inc))))
  cv <- do.call(rbind, lapply(seq_len(length(brk) - 1L), function(i) {
    xs <- seq(brk[i], brk[i + 1L], length.out = n)
    # The curve before a jump ends just short of it.
    if (identical(brk[i + 1L], f$jump_at)) xs[n] <- xs[n] - 1e-9 * diff(range(inc))
    data.frame(x = xs, piece = i,
               segment = findInterval((brk[i] + brk[i + 1L]) / 2, m$tau) + 1L)
  }))
  cv$fit <- jp_fitted_at(f, m, cv$x)
  cv$lower <- cv$upper <- NA_real_
  if (band && !is.null(m$eq)) {
    q <- jp_eq_band(f, m, cv$x)
    cv$lower <- q[, 1L]
    cv$upper <- q[, 2L]
  }
  cv
}

# Pointwise percentile band of the fitted curve from the empirical quantile
# resamples.
jp_eq_band <- function(f, m, xs, alpha = 0.05) {
  eq <- m$eq
  ex <- if (!is.null(m$jump)) cbind(as.numeric(xs >= m$jump))
  vals <- vapply(seq_len(nrow(eq$coef)), function(b) {
    jp_eval(eq$coef_c[b, ], if (m$k) eq$tau[b, ] else numeric(0), xs, ex,
            eq$ctr)
  }, numeric(length(xs)))
  q <- t(apply(vals, 1L, stats::quantile, c(alpha / 2, 1 - alpha / 2),
               na.rm = TRUE, names = FALSE))
  q <- jp_linkinv(m, q)
  cr <- f$comparability_ratio
  if (!is.null(cr)) q[xs < f$jump_at, ] <- q[xs < f$jump_at, ] / cr
  q
}

# Fixed decimals; adding zero turns a rounded -0 into 0.
jp_fmt <- function(v, digits = 1) {
  formatC(round(v, digits) + 0, digits = digits, format = "f")
}

# Direction of each segment: significant increase or decrease, no
# significant change (which does not show that the trend is flat), or not
# tested when no p value is available.
jp_trend <- function(estimate, p, alpha) {
  factor(ifelse(is.na(p), "Not tested",
                ifelse(p >= alpha, "No significant change",
                       ifelse(estimate > 0, "Increasing", "Decreasing"))),
         names(jp_trend_cols))
}

# 95% confidence intervals of the observed values: exact Poisson (Garwood)
# or binomial (Clopper-Pearson) limits when the rates were calculated from
# counts with Poisson or binomial variation, which stay valid at zero counts;
# otherwise the value plus or minus 1.96 standard errors.
jp_obs_ci <- function(object, f) {
  s <- object$settings
  d <- f$data
  lo <- d$r - 1.96 * d$se
  hi <- d$r + 1.96 * d$se
  cnt <- d$count
  pop <- d$population
  # Standard errors calculated from counts are those of Poisson or binomial
  # variation too.
  counted <- s$family != "gaussian" || identical(s$variance, "poisson") ||
    (is.null(s$se) && is.null(s$y) && s$type != "count")
  # Counts given as the response; a zero was replaced by one half.
  if (s$type == "count" && !is.null(s$y)) cnt <- ifelse(d$corrected, 0, d$r)
  ok <- counted & is.null(s$comparability_ratio) & is.finite(cnt) & cnt >= 0
  if (any(ok)) {
    if (s$type == "crude_rate" && any(is.finite(pop))) {
      ok <- ok & is.finite(pop) & pop > 0
      # A supplied rate can have another multiplier than `rate_per`.
      per <- s$rate_per / pop[ok]
      if (!is.null(s$y)) per <- ifelse(cnt[ok] > 0, d$r[ok] / cnt[ok], per)
      lo[ok] <- per * ifelse(cnt[ok] > 0, stats::qgamma(0.025, cnt[ok]), 0)
      hi[ok] <- per * stats::qgamma(0.975, cnt[ok] + 1)
    } else if (s$type %in% c("proportion", "percent")) {
      ok <- ok & is.finite(pop) & pop >= cnt & pop > 0
      mult <- if (s$type == "percent") 100 else 1
      lo[ok] <- mult * ifelse(cnt[ok] > 0,
                              stats::qbeta(0.025, cnt[ok], pop[ok] - cnt[ok] + 1),
                              0)
      hi[ok] <- mult * ifelse(cnt[ok] < pop[ok],
                              stats::qbeta(0.975, cnt[ok] + 1, pop[ok] - cnt[ok]),
                              1)
    } else if (s$type == "count") {
      lo[ok] <- ifelse(cnt[ok] > 0, stats::qgamma(0.025, cnt[ok]), 0)
      hi[ok] <- stats::qgamma(0.975, cnt[ok] + 1)
    }
  }
  list(lo = lo, hi = hi)
}

# Base 10 log transformation of the y axis that keeps -Inf (an error bar
# running to the bottom of the panel) as -Inf.
jp_log10 <- function() {
  scales::new_transform(
    "log-10",
    transform = function(x) {
      out <- suppressWarnings(log10(x))
      out[!is.na(x) & x == -Inf] <- -Inf
      out
    },
    inverse = function(x) 10^x,
    breaks = scales::breaks_log(base = 10),
    domain = c(1e-100, Inf)
  )
}

# Assembles plotting data for the selected cohorts and model.
jp_plot_data <- function(object, model, cohorts = NULL, digits = 1,
                         band = FALSE) {
  idx <- seq_along(object$fits)
  if (!is.null(cohorts)) idx <- idx[cohorts]
  idx <- idx[!vapply(object$fits[idx], is.null, logical(1))]
  labs <- vapply(idx, function(g) jp_cohort_label(object, g), character(1))
  alpha <- object$settings$control$alpha_apc
  out <- lapply(seq_along(idx), function(i) {
    f <- object$fits[[idx[i]]]
    m <- jp_pick(f, model)
    a <- m$apc
    mid <- (a$start + a$end) / 2
    ci <- jp_obs_ci(object, f)
    list(
      points = data.frame(cohort = labs[i], x = f$data$x, y = f$data$r,
                          se = f$data$se, lo = ci$lo, hi = ci$hi,
                          included = f$data$included,
                          fit = jp_fitted_at(f, m, f$data$x)),
      curve = data.frame(cohort = labs[i], jp_curve(f, m, band)),
      joinpoints = if (m$k) {
        data.frame(cohort = labs[i], x = m$tau, y = jp_fitted_at(f, m, m$tau),
                   lower = m$joinpoints$lower, upper = m$joinpoints$upper)
      },
      segments = data.frame(
        cohort = labs[i], segment = a$segment, start = a$start, end = a$end,
        x = mid, y = jp_fitted_at(f, m, mid), estimate = a$estimate,
        lower = a$lower, upper = a$upper, p_value = a$p_value,
        trend = jp_trend(a$estimate, a$p_value, alpha),
        label = paste0(jp_fmt(a$estimate, digits),
                       ifelse(a$significant, "*", ""))
      ),
      jump = if (!is.null(f$jump_at)) {
        cr <- f$comparability_ratio %||% exp(m$coef[["jump"]])
        # A logistic jump is an odds ratio, not a ratio of rates.
        lab <- if (identical(m$link, "logit")) "OR " else "CR "
        data.frame(cohort = labs[i], x = f$jump_at,
                   label = paste0(lab, formatC(cr, digits = 3, format = "f")))
      },
      aapc = if (!is.null(m$aapc)) {
        data.frame(cohort = labs[i], m$aapc[1L, , drop = FALSE])
      }
    )
  })
  part <- function(nm) {
    d <- do.call(rbind, lapply(out, `[[`, nm))
    if (!is.null(d)) d$cohort <- factor(d$cohort, unique(labs))
    d
  }
  stats::setNames(lapply(names(out[[1L]]), part), names(out[[1L]]))
}

#' Plot a joinpoint fit
#'
#' Publication quality graph of observed values and the fitted joinpoint
#' model: observed points (excluded points hollow), the fitted curve,
#' joinpoints, and the APC of each segment as a direct label (`*` marks
#' APCs significantly different from zero). A coding change is marked by a
#' dotted line with its comparability ratio.
#'
#' @param object A `joinpoint` object.
#' @param model `"final"` or a number of joinpoints.
#' @param color_by `"cohort"` colors each cohort; `"trend"` colors each
#'   segment by its direction: significantly increasing, significantly
#'   decreasing, no significant change, or not tested.
#' @param layout `"facet"` draws one panel per cohort; `"overlay"` draws all
#'   cohorts in one panel.
#' @param cohorts Optional integer indices of cohorts to draw.
#' @param labels Segment labels: `"apc"` (APC, or slope for linear models),
#'   `"ci"` (APC with its confidence interval) or `"none"`. The default is
#'   `"apc"`, or `"none"` when several cohorts are overlaid.
#' @param aapc Add the AAPC of the first range (the full range by default,
#'   see `aapc_full` in [jp_control()]) to the title (one cohort), to each
#'   panel title (facets) or to each legend entry (overlaid cohorts).
#' @param band Draw the pointwise 95% band of the fitted curve from the
#'   empirical quantile resamples, when available.
#' @param joinpoint_ci Shade the confidence interval of each joinpoint
#'   location.
#' @param error_bars Draw 95% confidence intervals of the observed values:
#'   exact Poisson or binomial limits for counts with Poisson variation and
#'   for rates, proportions and percents calculated from counts, unless their
#'   standard errors were given (`se`); otherwise the observed value plus or minus 1.96 standard errors (when standard errors
#'   are available). On a log axis a lower limit at or below zero runs to
#'   the bottom of the panel.
#' @param log_y Use a logarithmic y axis.
#' @param digits Decimals of the segment labels (default 1 for APCs and 3
#'   for slopes of linear models).
#' @param ncol Number of facet columns.
#' @param interactive Draw the layers with the interactive versions of the
#'   `ggiraph` package (tooltips and linked highlighting); show the result
#'   with [jp_interactive()].
#' @param ... Ignored.
#' @return A ggplot object.
#' @importFrom ggplot2 autoplot
#' @export
#' @examples
#' tb <- subset(us_mortality, cause == "Tuberculosis")
#' fit <- joinpoint(tb, year, rate, kmax = 3, ci_method = "parametric")
#' ggplot2::autoplot(fit)
#' ggplot2::autoplot(fit, color_by = "trend", log_y = TRUE)
autoplot.joinpoint <- function(object, model = "final",
                               color_by = c("cohort", "trend"),
                               layout = c("facet", "overlay"),
                               cohorts = NULL, labels = NULL, aapc = FALSE,
                               band = TRUE, joinpoint_ci = FALSE,
                               error_bars = FALSE, log_y = FALSE,
                               digits = NULL, ncol = NULL,
                               interactive = FALSE, ...) {
  color_by <- match.arg(color_by)
  layout <- match.arg(layout)
  ia <- isTRUE(interactive)
  if (ia) jp_need("ggiraph", "interactive graphics")
  geom <- function(name) jp_geom(name, ia)
  s <- object$settings
  nm <- jp_stat_names(s$interval, s$log, s$family)
  if (is.null(digits)) digits <- if (s$log) 1L else 3L
  pd <- jp_plot_data(object, model, cohorts, digits, band)
  if (ia) pd <- jp_trend_tips(pd, nm, digits, s)
  overlay <- layout == "overlay"
  single <- nlevels(pd$points$cohort) == 1L
  colored <- overlay && !single
  if (overlay && color_by == "trend" && !single) {
    stop("`color_by = \"trend\"` needs `layout = \"facet\"`.", call. = FALSE)
  }
  labels <- match.arg(labels %||% if (colored) "none" else "apc",
                      c("apc", "ci", "none"))
  if (labels == "ci") {
    sg <- pd$segments
    pd$segments$label <- paste0(sg$label, "\n(", jp_fmt(sg$lower, digits),
                                ", ", jp_fmt(sg$upper, digits), ")")
  }
  title <- NULL
  aapc_cap <- NULL
  if (aapc && !is.null(pd$aapc)) {
    a <- pd$aapc
    # A range shared by every cohort is named once, in the caption.
    shared <- length(unique(paste(a$start, a$end))) == 1L && !single
    txt <- paste0(nm$aapc_abbr, if (!shared) paste0(" ", a$start, "-", a$end),
                  ": ", jp_fmt(a$estimate, digits),
                  ifelse(a$significant, "*", ""), " (",
                  jp_fmt(a$lower, digits), ", ", jp_fmt(a$upper, digits), ")")
    if (shared) {
      aapc_cap <- paste0(nm$aapc_abbr, ": ", a$start[1L], "-", a$end[1L],
                         "; * significant at alpha = ", s$control$alpha_aapc,
                         ".")
    }
    if (single) {
      title <- txt
    } else {
      lv <- levels(pd$points$cohort)
      new <- stats::setNames(lv, lv)
      new[as.character(a$cohort)] <- paste0(a$cohort, "\n", txt)
      for (nmd in c("points", "curve", "joinpoints", "segments", "jump")) {
        if (!is.null(pd[[nmd]])) {
          pd[[nmd]]$cohort <- factor(new[as.character(pd[[nmd]]$cohort)],
                                     unname(new))
        }
      }
    }
  }
  # Every layer maps color to `key`: the cohort when cohorts are overlaid,
  # otherwise a role (observed, fitted, joinpoint) or the trend direction.
  key <- function(d, role) {
    d$key <- if (colored) d$cohort else role
    d
  }
  curve <- if (color_by == "trend") {
    cv <- pd$curve
    cv$key <- pd$segments$trend[match(paste(cv$cohort, cv$segment),
                                      paste(pd$segments$cohort,
                                            pd$segments$segment))]
    cv
  } else {
    key(pd$curve, "Fitted")
  }
  pts <- key(pd$points, "Observed")

  g <- ggplot2::ggplot(mapping = jp_ia_aes(
    ggplot2::aes(x = .data$x, y = .data$y, color = .data$key), ia
  ))
  if (joinpoint_ci && !is.null(pd$joinpoints)) {
    g <- g + ggplot2::geom_rect(
      data = pd$joinpoints[!is.na(pd$joinpoints$lower), ], inherit.aes = FALSE,
      ggplot2::aes(xmin = .data$lower, xmax = .data$upper),
      ymin = -Inf, ymax = Inf, fill = jp_ink[["grid"]], alpha = 0.6
    )
  }
  if (!is.null(pd$jump)) {
    g <- g + ggplot2::geom_vline(data = pd$jump,
                                 ggplot2::aes(xintercept = .data$x),
                                 linetype = "dotted", color = jp_ink[["muted"]]) +
      ggplot2::geom_text(data = pd$jump,
                         ggplot2::aes(x = .data$x, label = .data$label),
                         y = Inf, vjust = 1.4, hjust = -0.08, size = 3,
                         color = jp_ink[["secondary"]], inherit.aes = FALSE)
  }
  if (band && any(!is.na(curve$lower))) {
    g <- g + geom("geom_ribbon")(
      data = curve, ggplot2::aes(ymin = .data$lower, ymax = .data$upper,
                                 y = NULL, fill = .data$key,
                                 group = interaction(.data$cohort, .data$piece)),
      color = NA, alpha = 0.15, show.legend = FALSE
    )
  }
  if (error_bars && any(!is.na(pts$lo))) {
    eb <- pts[!is.na(pts$lo), ]
    # On a log axis a lower limit at or below zero runs to the bottom of the
    # panel.
    if (log_y) eb$lo[eb$lo <= 0] <- -Inf
    g <- g + geom("geom_errorbar")(
      data = eb,
      ggplot2::aes(ymin = .data$lo, ymax = .data$hi),
      width = 0, linewidth = 0.4, alpha = 0.7, show.legend = FALSE
    )
  }
  g <- g +
    geom("geom_point")(data = pts[pts$included, ], shape = 16, size = 1.6,
                       alpha = 0.55, show.legend = FALSE) +
    geom("geom_point")(data = pts[!pts$included, ], shape = 1, size = 1.9,
                       stroke = 0.6, show.legend = FALSE) +
    geom("geom_line")(data = curve, ggplot2::aes(y = .data$fit,
                                                  group = interaction(.data$cohort, .data$piece)),
                       linewidth = 0.9, lineend = "round")
  pad <- if (labels == "none") 0.05 else if (labels == "ci") 0.2 else 0.12
  if (labels != "none") {
    # Labels are placed panel by panel, jointly for overlaid cohorts, with
    # text sizes judged for a figure about 7.5 by 5 inches; the panels span
    # the data ranges plus the axis expansions.
    tf <- if (log_y) log10 else identity
    np <- if (overlay || single) 1L else nlevels(pd$points$cohort)
    nc <- if (np == 1L) 1L else ncol %||% ceiling(sqrt(np))
    panel <- function(d) if (overlay) rep(1L, nrow(d)) else d$cohort
    sg <- do.call(rbind, lapply(split(pd$segments, panel(pd$segments),
                                      drop = TRUE), function(d) {
      on <- panel(pts) == panel(d)[1L]
      cv <- curve[panel(curve) == panel(d)[1L], ]
      cy <- suppressWarnings(tf(cv$fit))
      cv <- cv[is.finite(cy), ]
      cy <- cy[is.finite(cy)]
      # Obstacles are vertical intervals: the curve points (of no height),
      # and the observed points with their error bars, which also widen the
      # panel's y range. On a log axis an error bar reaching zero or below
      # runs to the bottom of the panel.
      ob <- pts[on, ]
      oy <- suppressWarnings(tf(ob$y))
      ok <- is.finite(oy)
      lo <- suppressWarnings(tf(if (error_bars) ifelse(is.na(ob$lo), ob$y, ob$lo) else ob$y))
      hi <- suppressWarnings(tf(if (error_bars) ifelse(is.na(ob$hi), ob$y, ob$hi) else ob$y))
      lo[!is.finite(lo)] <- -Inf
      hi[!is.finite(hi)] <- oy[!is.finite(hi)]
      # Labels need a finite anchor: on a log axis a segment fitted at or
      # below zero has none and is left unlabeled.
      d <- d[is.finite(suppressWarnings(tf(d$y))), , drop = FALSE]
      yr <- range(c(lo[ok & is.finite(lo)], hi[ok], cy))
      if (!nrow(d) || !all(is.finite(yr))) {
        return(NULL)
      }
      jp_place_labels(d, range(ob$x), yr, tf,
                      c(cv$x, ob$x[ok]), c(cy, lo[ok]), c(cy, hi[ok]),
                      cw = 1.1 * 0.065 * nc / 6.9,
                      lh = (1 + 2 * pad) * 0.14 * ceiling(np / nc) / 3.8)
    }))
    if (!is.null(sg)) g <- g + geom("geom_label")(
      data = sg, ggplot2::aes(y = .data$label_y, label = .data$label,
                              hjust = .data$hjust, vjust = .data$vjust),
      color = jp_ink[["secondary"]], size = 3,
      fill = grDevices::adjustcolor("white", 0.8), border.colour = NA,
      label.padding = ggplot2::unit(1.5, "pt")
    )
  }
  # Joinpoint markers are drawn last so that no label hides them.
  if (!is.null(pd$joinpoints)) {
    g <- g + geom("geom_point")(data = key(pd$joinpoints, "Joinpoint"),
                                shape = 21, size = 2.2, stroke = 0.8,
                                fill = "white", show.legend = FALSE)
  }
  roles <- c(Observed = jp_ink[["secondary"]], Fitted = jp_pal[1L],
             Joinpoint = jp_ink[["primary"]])
  g <- g + if (colored) {
    list(scale_color_joinpoint(name = NULL, aesthetics = c("colour", "fill")),
         if (aapc) ggplot2::guides(colour = ggplot2::guide_legend(ncol = 2)))
  } else if (color_by == "trend") {
    ggplot2::scale_color_manual(
      values = c(jp_trend_cols, roles), name = NULL,
      breaks = intersect(names(jp_trend_cols), as.character(curve$key)),
      aesthetics = c("colour", "fill")
    )
  } else {
    ggplot2::scale_color_manual(values = roles, guide = "none",
                                aesthetics = c("colour", "fill"))
  }
  if (!overlay && !single) {
    g <- g + ggplot2::facet_wrap(~cohort, scales = "free_y", ncol = ncol)
  }
  g <- g + if (log_y) {
    ggplot2::scale_y_continuous(transform = jp_log10(),
                                expand = ggplot2::expansion(mult = pad))
  } else {
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = pad))
  }
  cap <- c(
    if (labels != "none") paste0("Labels: ", nm$apc, " of each segment; * ",
                                 "significant at alpha = ",
                                 s$control$alpha_apc, "."),
    if (band && any(!is.na(curve$lower))) "Band: 95% empirical quantile interval.",
    if (error_bars) "Error bars: 95% confidence intervals of observed values.",
    aapc_cap
  )
  g + ggplot2::labs(x = jp_title(s$x), y = jp_ylab(s), title = title,
                    caption = if (length(cap)) paste(cap, collapse = "\n")) +
    ggplot2::coord_cartesian(clip = "off") +
    theme_joinpoint()
}

# Positions of the segment labels of one panel, in panel fractions: each
# label goes next to the middle of its segment on the side facing the middle
# of the panel, just clear of the obstacles under its span (vertical
# intervals at `cx` from `clo` to `chi`: the fitted curves, the points and
# their error bars), else on the other side, else stacked further out, at
# the first position that overlaps neither a label already placed nor an
# obstacle; a two-line label that fits nowhere is cut to its first line,
# and a label that still fits nowhere takes the position of least overlap.
# `cw`
# and `lh` are the width of a character and the height of a line as
# fractions of the panel. Each label is anchored at its edge nearest the
# curve, so a label drawn taller than estimated (a shorter figure) grows away
# from the curve rather than onto it.
jp_place_labels <- function(d, xr, yr, tf, cx, clo, chi, cw, lh) {
  d <- d[order(d$x), ]
  # A flat series has no y range; give it the unit range ggplot2 draws.
  if (!isTRUE(diff(yr) > 0)) yr <- yr + c(-0.5, 0.5)
  X <- (d$x - xr[1L]) / diff(xr)
  Y <- (tf(d$y) - yr[1L]) / diff(yr)
  if (!isTRUE(diff(xr) > 0)) xr <- xr + c(-0.5, 0.5)
  CX <- (cx - xr[1L]) / diff(xr)
  CL <- (clo - yr[1L]) / diff(yr)
  CH <- (chi - yr[1L]) / diff(yr)
  d$hjust <- ifelse(X < 0.08, 0, ifelse(X > 0.92, 1, 0.5))
  d$vjust <- 0
  placed <- matrix(numeric(0), 0L, 4L)
  mid <- numeric(nrow(d))
  for (i in seq_len(nrow(d))) {
    lines <- strsplit(d$label[i], "\n")[[1L]]
    spot <- function(nl) {
      w <- (max(nchar(lines[seq_len(nl)])) + 1) * cw
      h <- nl * lh
      sides <- if (Y[i] < 0.5) c(1, -1) else c(-1, 1)
      # Candidates: nearest first, on either side, aligned as given or
      # shifted half a label to the left or right; at each level a fixed
      # offset from the segment, then just clear of every obstacle under
      # (or over) the label's span.
      cand <- expand.grid(shift = c(0, -0.5, 0.5), side = sides,
                          clear = c(FALSE, TRUE), level = 0:5)
      cand$hj <- pmin(1, pmax(0, d$hjust[i] - cand$shift))
      cand$left <- X[i] - cand$hj * w
      edge <- mapply(function(l, side, clear) {
        if (!clear) return(Y[i] + side * 0.03)
        on <- CX > l - cw / 2 & CX < l + w + cw / 2
        if (side > 0) max(Y[i] + 0.03, CH[on] + 0.02)
        else min(Y[i] - 0.03, CL[on] - 0.02)
      }, cand$left, cand$side, cand$clear)
      cand$lo <- ifelse(cand$side > 0, edge + cand$level * h,
                        edge - (cand$level + 1) * h)
      inside <- cand$lo > -0.18 & cand$lo + h < 1.18 &
        cand$left > -0.02 & cand$left + w < 1.02
      if (any(inside)) cand <- cand[inside, ]
      # Overlap with placed labels (area) and with the obstacles (intervals
      # crossing the box, with a small margin so that no label grazes a
      # mark).
      clash <- mapply(function(l, lo) {
        sum(pmax(0, pmin(l + w, placed[, 2L]) - pmax(l, placed[, 1L])) *
              pmax(0, pmin(lo + h, placed[, 4L]) - pmax(lo, placed[, 3L]))) +
          1e-3 * sum(CX >= l & CX <= l + w & CH > lo - 0.01 &
                       CL < lo + h + 0.01)
      }, cand$left, cand$lo)
      b <- which.min(clash)
      list(nl = nl, clash = clash[b], hj = cand$hj[b], up = cand$side[b] > 0,
           box = c(cand$left[b], cand$left[b] + w, cand$lo[b], h))
    }
    sp <- spot(length(lines))
    if (sp$clash > 0 && length(lines) > 1L) {
      one <- spot(1L)
      if (one$clash < sp$clash) sp <- one
    }
    box <- sp$box
    d$hjust[i] <- sp$hj
    d$label[i] <- paste(lines[seq_len(sp$nl)], collapse = "\n")
    placed <- rbind(placed, c(box[1:3], box[3L] + box[4L]))
    d$vjust[i] <- if (sp$up) 0 else 1
    mid[i] <- if (sp$up) box[3L] else box[3L] + box[4L]
  }
  y <- yr[1L] + mid * diff(yr)
  d$label_y <- if (identical(tf, log10)) 10^y else y
  d
}

#' @rdname autoplot.joinpoint
#' @param x A `joinpoint` object.
#' @export
plot.joinpoint <- function(x, ...) {
  print(autoplot.joinpoint(x, ...))
  invisible(x)
}

#' Plot all fitted models
#'
#' The best fitting model for every number of joinpoints of one cohort,
#' either as small multiples (the selection criterion in each panel title)
#' or overlaid in one panel, with the final selected model highlighted.
#' When the number of joinpoints was selected by tests or by data dependent
#' selection, the title of the selected model names the method, and the titles
#' show the BIC for information only.
#'
#' @param object A `joinpoint` object.
#' @param cohort Index of the cohort to draw.
#' @param overlay Draw all models in one panel.
#' @param ncol Number of columns of the small multiples.
#' @return A ggplot object.
#' @examples
#' tb <- subset(us_mortality, cause == "Tuberculosis")
#' fit <- joinpoint(tb, year, rate, kmax = 2, ci_method = "parametric")
#' plot_models(fit)
#' @export
plot_models <- function(object, cohort = 1L, overlay = FALSE, ncol = NULL) {
  f <- object$fits[[cohort]]
  if (is.null(f)) stop("Cohort was not fitted.", call. = FALSE)
  crit <- f$criteria
  stat <- switch(f$method, wbic = "wbic", wbic_alt = "wbic_alt",
                 mbic = "mbic", bic3 = "bic3", "bic")
  # These methods select by tests or rules, for which a model has no value.
  by <- switch(f$method, permutation = " by the permutation test",
               lrt = " by the likelihood ratio test",
               dds = " by data dependent selection", "")
  ks <- as.numeric(names(f$models))
  titles <- vapply(ks, function(k) {
    sprintf("%d joinpoint%s%s\n%s = %s", k, if (k == 1) "" else "s",
            if (k == f$k_selected) paste0(" (selected", by, ")") else "",
            jp_crit_label(stat),
            formatC(crit[[stat]][crit$joinpoints == k], digits = 3,
                    format = "f"))
  }, character(1))
  if (overlay) titles <- sub("\n.*", "", titles)
  crv <- do.call(rbind, lapply(seq_along(ks), function(i) {
    cv <- jp_curve(f, f$models[[i]], band = FALSE)
    data.frame(cv[c("x", "piece", "fit")], model = titles[i],
               final = ks[i] == f$k_selected)
  }))
  crv$model <- factor(crv$model, titles)
  pts <- f$data
  g <- ggplot2::ggplot(crv, ggplot2::aes(x = .data$x)) +
    ggplot2::geom_point(data = pts, ggplot2::aes(y = .data$r,
                                                 shape = .data$included),
                        color = jp_ink[["secondary"]], size = 1.3,
                        alpha = 0.6, show.legend = FALSE) +
    ggplot2::scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1))
  g <- if (overlay) {
    g + ggplot2::geom_line(ggplot2::aes(
      y = .data$fit, color = .data$model, linetype = .data$final,
      group = interaction(.data$model, .data$piece)
    ), linewidth = 0.8) +
      ggplot2::scale_linetype_manual(values = c(`TRUE` = "solid",
                                                `FALSE` = "22"),
                                     guide = "none") +
      scale_color_joinpoint(name = NULL)
  } else {
    g + ggplot2::geom_line(ggplot2::aes(y = .data$fit, color = .data$final,
                                        group = .data$piece),
                           linewidth = 0.8, show.legend = FALSE) +
      ggplot2::scale_color_manual(values = c(`TRUE` = jp_pal[1L],
                                             `FALSE` = jp_ink[["muted"]])) +
      ggplot2::facet_wrap(~model, ncol = ncol)
  }
  # Poor fits of small models can run far outside the data; the axis follows
  # the observations.
  g + ggplot2::coord_cartesian(ylim = range(pts$r)) +
    ggplot2::labs(x = jp_title(object$settings$x),
                  y = jp_ylab(object$settings),
                  title = jp_cohort_label(object, cohort)) +
    theme_joinpoint()
}

#' Plot segment APCs and AAPCs
#'
#' `plot_apc()` draws, for each cohort, the APC of every segment as a step
#' over the years it covers, with its confidence interval as a shaded band
#' and a zero reference line, so changes in trend read directly off the
#' time axis. `plot_aapc()` draws a forest plot of AAPCs with confidence
#' intervals by cohort and range.
#'
#' @param object A `joinpoint` object.
#' @param model `"final"` or a number of joinpoints.
#' @param ncol Number of facet columns.
#' @param interactive Draw interactive `ggiraph` layers (tooltips and linked
#'   highlighting); show the result with [jp_interactive()].
#' @return A ggplot object.
#' @examples
#' tb <- subset(us_mortality, cause == "Tuberculosis")
#' fit <- joinpoint(tb, year, rate, kmax = 2, ci_method = "parametric")
#' plot_apc(fit)
#' plot_aapc(fit)
#' @export
plot_apc <- function(object, model = "final", ncol = NULL,
                     interactive = FALSE) {
  ia <- isTRUE(interactive)
  if (ia) jp_need("ggiraph", "interactive graphics")
  geom <- function(name) jp_geom(name, ia)
  pd <- jp_plot_data(object, model)
  nm <- jp_stat_names(object$settings$interval, object$settings$log,
                       object$settings$family)
  digits <- if (object$settings$log) 1L else 3L
  if (ia) pd <- jp_trend_tips(pd, nm, digits, object$settings)
  sg <- pd$segments
  ylab <- if (object$settings$log) paste0(nm$apc, " (%)") else nm$apc
  g <- ggplot2::ggplot(sg, jp_ia_aes(ggplot2::aes(), ia)) +
    ggplot2::geom_hline(yintercept = 0, color = jp_ink[["axis"]],
                        linewidth = 0.4) +
    geom("geom_rect")(ggplot2::aes(xmin = .data$start, xmax = .data$end,
                                   ymin = .data$lower, ymax = .data$upper,
                                   fill = .data$trend), alpha = 0.18) +
    geom("geom_segment")(ggplot2::aes(x = .data$start, xend = .data$end,
                                      y = .data$estimate,
                                      yend = .data$estimate,
                                      color = .data$trend),
                         linewidth = 1, lineend = "round") +
    ggplot2::geom_text(ggplot2::aes(x = .data$x, y = .data$upper,
                                    label = .data$label),
                       vjust = -0.6, size = 3, color = jp_ink[["secondary"]]) +
    ggplot2::scale_color_manual(values = jp_trend_cols, name = NULL,
                                drop = TRUE) +
    ggplot2::scale_fill_manual(values = jp_trend_cols, name = NULL,
                               drop = TRUE) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.15))) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = jp_title(object$settings$x), y = ylab) +
    theme_joinpoint()
  if (nlevels(sg$cohort) > 1L) {
    g <- g + ggplot2::facet_wrap(~cohort, scales = "free_y", ncol = ncol)
  }
  g
}

#' @rdname plot_apc
#' @export
plot_aapc <- function(object, model = "final", interactive = FALSE) {
  ia <- isTRUE(interactive)
  if (ia) jp_need("ggiraph", "interactive graphics")
  geom <- function(name) jp_geom(name, ia)
  a <- aapc(object, model)
  if (is.null(a)) {
    stop("No AAPC available.", call. = FALSE)
  }
  a$cohort <- jp_row_labels(object, a)
  a$cohort <- factor(a$cohort, rev(unique(a$cohort)))
  a$range <- factor(a$range, unique(a$range))
  a$trend <- jp_trend(a$estimate, a$p_value, object$settings$control$alpha_aapc)
  # Each label sits above its interval, aligned inward near the panel edges.
  lo <- stats::ave(a$lower, a$range, FUN = min)
  hi <- stats::ave(a$upper, a$range, FUN = max)
  rel <- (a$estimate - lo) / pmax(hi - lo, 1e-12)
  a$hjust <- ifelse(rel < 0.3, 0, ifelse(rel > 0.7, 1, 0.5))
  nm <- jp_stat_names(object$settings$interval, object$settings$log,
                       object$settings$family)
  if (ia) {
    a$data_id <- paste0(a$cohort, "|aapc|", a$range)
    a$tooltip <- paste0(
      "<b>", jp_html(a$cohort), "</b><br>", jp_html(a$range), "<br>",
      jp_html(nm$aapc_abbr), " ", jp_fmt(a$estimate), ifelse(a$significant, "*", ""),
      jp_tip_ci(a$lower, a$upper, 1L, object$settings$control$alpha_aapc),
      jp_tip_p(a$p_value), "<br>",
      as.character(a$trend)
    )
  }
  ggplot2::ggplot(a, jp_ia_aes(ggplot2::aes(x = .data$estimate,
                                            y = .data$cohort), ia)) +
    ggplot2::geom_vline(xintercept = 0, color = jp_ink[["axis"]],
                        linewidth = 0.4) +
    geom("geom_errorbar")(ggplot2::aes(xmin = .data$lower,
                                       xmax = .data$upper,
                                       color = .data$trend),
                          width = 0, linewidth = 0.7, orientation = "y") +
    geom("geom_point")(ggplot2::aes(color = .data$trend), size = 2.4) +
    ggplot2::geom_text(ggplot2::aes(hjust = .data$hjust,
                                    label = paste0(jp_fmt(.data$estimate),
                                                   " (", jp_fmt(.data$lower),
                                                   ", ", jp_fmt(.data$upper),
                                                   ")")),
                       nudge_y = 0.3, size = 2.8,
                       color = jp_ink[["secondary"]]) +
    ggplot2::scale_color_manual(values = jp_trend_cols, name = NULL,
                                drop = TRUE) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.1)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::facet_wrap(~range, scales = "free_x") +
    ggplot2::labs(x = paste0(nm$aapc, if (object$settings$log) " (%)"),
                  y = NULL) +
    theme_joinpoint() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                   panel.grid.major.x = ggplot2::element_line(
                     color = jp_ink[["grid"]], linewidth = 0.3))
}

#' Plot model selection
#'
#' Selection statistic against the number of joinpoints for each cohort.
#' For the permutation test the sequence of tests is drawn instead: the
#' p value of each test against its significance level.
#'
#' @param object A `joinpoint` object.
#' @param interactive Draw interactive `ggiraph` layers (tooltips and linked
#'   highlighting); show the result with [jp_interactive()].
#' @return A ggplot object.
#' @examples
#' tb <- subset(us_mortality, cause == "Tuberculosis")
#' fit <- joinpoint(tb, year, rate, kmax = 2, ci_method = "parametric")
#' plot_selection(fit)
#' @export
plot_selection <- function(object, interactive = FALSE) {
  ia <- isTRUE(interactive)
  if (ia) jp_need("ggiraph", "interactive graphics")
  geom <- function(name) jp_geom(name, ia)
  ms <- model_selection(object)
  method <- object$settings$method
  coh <- function(d) jp_row_labels(object, d)
  if (method %in% c("permutation", "lrt")) {
    t <- ms$tests
    if (is.null(t)) stop("No tests were performed.", call. = FALSE)
    what <- if (method == "lrt") "Monte Carlo likelihood ratio" else "permutation"
    t$cohort <- coh(t)
    # In the order the sequential procedure performed the tests.
    lab <- paste0(t$null, " vs ", t$alternative)
    t$test <- factor(lab, levels = unique(lab))
    t$data_id <- paste0(t$cohort, "|test|", t$test)
    t$tooltip <- paste0("<b>", jp_html(t$cohort), "</b><br>", t$null,
                        " vs ", t$alternative, " joinpoints<br>p ",
                        jp_pformat(t$p_value), "<br>Level ", jp_num(t$alpha),
                        "<br>", ifelse(t$reject, "Null rejected",
                                       "Not rejected"))
    return(
      ggplot2::ggplot(t, jp_ia_aes(ggplot2::aes(x = .data$test,
                                                y = .data$p_value), ia)) +
        geom("geom_col")(ggplot2::aes(fill = .data$reject), width = 0.6) +
        ggplot2::geom_point(ggplot2::aes(y = .data$alpha), shape = 95,
                            size = 8, color = jp_ink[["primary"]]) +
        ggplot2::scale_fill_manual(values = c(`TRUE` = jp_pal[1L],
                                              `FALSE` = jp_ink[["muted"]]),
                                   labels = c(`TRUE` = "Null rejected",
                                              `FALSE` = "Not rejected"),
                                   name = NULL) +
        ggplot2::facet_wrap(~cohort) +
        ggplot2::labs(x = "Test (joinpoints under H0 vs H1)", y = "p value",
                      caption = paste0("Bars: ", what, " p value; ticks: significance level of the test.")) +
        theme_joinpoint()
    )
  }
  cr <- ms$criteria
  cr$cohort <- coh(cr)
  stats <- intersect(c("bic", "bic3", "wbic", "wbic_alt", "mbic"),
                     names(cr))
  long <- do.call(rbind, lapply(stats, function(s) {
    data.frame(cohort = cr$cohort, joinpoints = cr$joinpoints,
               criterion = jp_crit_label(s), value = cr[[s]],
               selected = cr$selected)
  }))
  long$criterion <- factor(long$criterion, jp_crit_label(stats))
  # Hovering a model highlights it under every criterion.
  long$data_id <- paste0(long$cohort, "|k|", long$joinpoints)
  long$tooltip <- paste0("<b>", jp_html(long$cohort), "</b><br>",
                         long$joinpoints, " joinpoint",
                         ifelse(long$joinpoints == 1, "", "s"), "<br>",
                         long$criterion, " ", jp_num(long$value),
                         ifelse(long$selected, "<br>Final selected model",
                                ""))
  sel <- long[long$selected & long$criterion == jp_crit_label(switch(
    method, dds = "bic", permutation = "bic", method)), ]
  ggplot2::ggplot(long, ggplot2::aes(x = .data$joinpoints, y = .data$value,
                                     color = .data$criterion)) +
    ggplot2::geom_line(linewidth = 0.7) +
    geom("geom_point")(jp_ia_aes(ggplot2::aes(), ia), size = 1.8) +
    ggplot2::geom_point(data = sel, shape = 21, size = 4, stroke = 1,
                        color = jp_ink[["primary"]], fill = NA) +
    scale_color_joinpoint(name = NULL) +
    ggplot2::scale_x_continuous(breaks = function(l) {
      seq(ceiling(l[1L]), floor(l[2L]))
    }) +
    ggplot2::facet_wrap(~cohort, scales = "free_y") +
    ggplot2::labs(x = "Number of joinpoints", y = "Criterion",
                  caption = "Circled: final selected model.") +
    theme_joinpoint()
}

#' Residual diagnostics
#'
#' Standardized residuals of the selected model (weighted by the error
#' structure, so constant variance is expected) against the independent
#' variable, as a normal quantile plot, or as an autocorrelation function
#' to judge whether an autocorrelated errors model is warranted.
#'
#' @param object A `joinpoint` object.
#' @param type `"time"`, `"qq"` or `"acf"`.
#' @param model `"final"` or a number of joinpoints.
#' @return A ggplot object.
#' @examples
#' tb <- subset(us_mortality, cause == "Tuberculosis")
#' fit <- joinpoint(tb, year, rate, kmax = 2, ci_method = "parametric")
#' plot_residuals(fit)
#' plot_residuals(fit, type = "acf")
#' @export
plot_residuals <- function(object, type = c("time", "qq", "acf"),
                           model = "final") {
  type <- match.arg(type)
  d <- do.call(rbind, lapply(seq_along(object$fits), function(g) {
    f <- object$fits[[g]]
    if (is.null(f)) {
      return(NULL)
    }
    m <- jp_pick(f, model)
    # As for the Durbin-Watson statistic: least squares residuals against
    # the rounding error of the responses, Pearson residuals of likelihood
    # fits (which do not depend on rate_per) against their own scale.
    tiny <- if (object$settings$family == "gaussian") {
      jp_tiny(jp_whiten_mat(f$S), f$y, f$x, f$extra, rel = 0)
    } else {
      length(f$y) * .Machine$double.eps
    }
    if (sum(m$wresid^2) <= tiny) {
      stop("Cohort ", jp_cohort_label(object, g), " is fitted exactly; its ",
           "residuals are numerically zero.", call. = FALSE)
    }
    r <- m$wresid / sqrt(sum(m$wresid^2) /
                           max(1, m$n - 2 * (m$k + 1) - length(m$extra_names)))
    # Position of each residual in the time sequence, excluded observations
    # included, so that autocorrelation lags count time steps as in the
    # fitted covariance.
    pos <- match(f$x, sort(unique(f$data$x)))
    data.frame(cohort = jp_cohort_label(object, g), x = f$x, resid = r,
               pos = pos)
  }))
  d$cohort <- factor(d$cohort, unique(d$cohort))
  facet <- if (nlevels(d$cohort) > 1L) ggplot2::facet_wrap(~cohort)
  ref <- ggplot2::geom_hline(yintercept = 0, color = jp_ink[["axis"]],
                             linewidth = 0.4)
  g <- switch(type,
    time = ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$resid)) +
      ref +
      ggplot2::geom_segment(ggplot2::aes(xend = .data$x, yend = 0),
                            color = jp_ink[["muted"]], linewidth = 0.3) +
      ggplot2::geom_point(color = jp_pal[1L], size = 1.4) +
      ggplot2::labs(x = jp_title(object$settings$x), y = "Standardized residual"),
    qq = ggplot2::ggplot(d, ggplot2::aes(sample = .data$resid)) +
      ggplot2::geom_qq_line(color = jp_ink[["muted"]], linewidth = 0.5) +
      ggplot2::geom_qq(color = jp_pal[1L], size = 1.4) +
      ggplot2::labs(x = "Normal quantile", y = "Standardized residual"),
    acf = {
      a <- do.call(rbind, lapply(split(d, d$cohort), function(dd) {
        full <- rep(NA_real_, max(dd$pos))
        full[dd$pos] <- dd$resid
        ac <- stats::acf(full, plot = FALSE, na.action = stats::na.pass,
                         lag.max = min(10L, nrow(dd) - 2L))
        data.frame(cohort = dd$cohort[1L], lag = drop(ac$lag)[-1L],
                   acf = drop(ac$acf)[-1L], bound = 1.96 / sqrt(nrow(dd)))
      }))
      ggplot2::ggplot(a, ggplot2::aes(x = .data$lag, y = .data$acf)) + ref +
        ggplot2::scale_x_continuous(breaks = function(l) {
          seq(ceiling(l[1L]), floor(l[2L]))
        }) +
        ggplot2::geom_hline(ggplot2::aes(yintercept = .data$bound),
                            linetype = "dashed", color = jp_ink[["muted"]]) +
        ggplot2::geom_hline(ggplot2::aes(yintercept = -.data$bound),
                            linetype = "dashed", color = jp_ink[["muted"]]) +
        ggplot2::geom_segment(ggplot2::aes(xend = .data$lag, yend = 0),
                              color = jp_pal[1L], linewidth = 0.9) +
        ggplot2::labs(x = "Lag", y = "Autocorrelation",
                      caption = "Dashed: approximate 95% limits under no autocorrelation.")
    }
  )
  g + facet + theme_joinpoint()
}

# Axis titles: column names with spaces and a capital first letter.
jp_title <- function(v) {
  v <- gsub("_", " ", v)
  paste0(toupper(substr(v, 1L, 1L)), substring(v, 2L))
}

# Default y axis title from the response specification.
jp_ylab <- function(s) {
  if (!is.null(s$y)) {
    return(jp_title(s$y))
  }
  switch(s$type,
    crude_rate = paste("Rate per", format(s$rate_per, big.mark = ",",
                                          scientific = FALSE)),
    proportion = "Proportion", percent = "Percent", count = "Count", "Value"
  )
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# Groups the rows of the data frame `keys` by their combination of values,
# in lexical order of the columns (each ordered as factor() orders it),
# leaving out rows with a missing key. Values are matched as tuples, so keys
# such as ("A.B", "C") and ("A", "B.C") stay apart. Returns a factor with one
# level per combination (NA for incomplete rows).
jp_key_factor <- function(keys) {
  keys <- as.data.frame(keys)
  if (!ncol(keys)) {
    return(factor(rep("1", nrow(keys))))
  }
  codes <- unname(lapply(keys, function(v) as.integer(factor(v))))
  id <- do.call(paste, c(codes, sep = "\r"))
  ok <- stats::complete.cases(keys)
  id[!ok] <- NA
  o <- do.call(order, codes)
  factor(id, levels = unique(id[o][ok[o]]))
}

jp_split_keys <- function(keys) {
  split(seq_len(nrow(as.data.frame(keys))), jp_key_factor(keys))
}

# Criterion names in figures.
jp_crit_label <- function(s) sub("WBIC_ALT", "WBIC-Alt", toupper(s))
