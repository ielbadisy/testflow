#' Plot a testflow object
#' @param x A testflow object.
#' @param title,subtitle,caption Optional label overrides. Left out, the
#'   stored label is kept; a character value replaces it; `NULL` removes it.
#' @param ... Unused. Any argument given here (e.g. `type = "posthoc"` on an
#'   object without a post hoc plot) is ignored with a warning.
#' @return The `ggplot` object stored in the `testflow` object, with the
#'   label overrides applied. If the test was run with `plot = FALSE` there is
#'   no stored plot and `plot()` stops with a message saying so.
#' @export
plot.testflow <- function(x, title, subtitle, caption, ...) {
  if (is.null(x$plot)) stop("No plot stored: the test was run with `plot = FALSE`. Rerun it with `plot = TRUE`.",
                            call. = FALSE)
  if (...length()) {
    nm <- names(list(...)) %||% rep("", ...length())
    warning("Unused argument(s) ignored by plot(): ", paste(ifelse(nzchar(nm), nm, paste0("..", seq_along(nm))),
                                                         collapse = ", "), ".", call. = FALSE)
  }
  # Only arguments actually given are applied, so an explicit NULL removes the stored label.
  lab <- list(); if (!missing(title)) lab["title"] <- list(title)
  if (!missing(subtitle)) lab["subtitle"] <- list(subtitle); if (!missing(caption)) lab["caption"] <- list(caption)
  if (length(lab)) x$plot + do.call(ggplot2::labs, lab) else x$plot
}

# Sober plot palette: greys/black plus two colour-blind-safe accents (Okabe-Ito blue and vermillion).
TFCOL <- c(ink = "grey15", pt = "grey45", line = "grey75", a1 = "#0072B2", a2 = "#D55E00")
OKABE <- c("#000000", "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442")
tfpal <- function(k) unname(if (k <= 3) TFCOL[c("ink", "a1", "a2")][seq_len(k)] else rep(OKABE, length.out = k))
# Fills for stacked categories: two levels grey and blue (event), more levels a light-to-dark grey ramp.
tfgrey <- function(k) if (k == 2) unname(c("grey80", TFCOL[["a1"]])) else
  paste0("grey", round(seq(88, 20, length.out = k)))
tftheme <- function() ggplot2::theme_minimal() + ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
  plot.caption = ggplot2::element_text(hjust = 0), legend.position = "right")
meanci <- function(y) {
  n <- length(y); m <- mean(y)
  h <- if (n > 1) stats::qt(0.975, n - 1) * stats::sd(y) / sqrt(n) else 0
  data.frame(y = m, ymin = m - h, ymax = m + h)
}
wraplab <- function(w) function(x) vapply(x, function(s) paste(strwrap(s, w), collapse = "\n"), "")
effstr <- function(e) {
  if (is.null(e) || !nrow(e)) return(NULL)
  ci <- if (!is.null(e$conf.low) && !is.na(e$conf.low[1]))
    paste0(" (95% CI ", format_stat(e$conf.low[1]), " to ", format_stat(e$conf.high[1]), ")")
  paste0(e$name[1], " = ", format_stat(e$estimate[1]), ci)
}
# Wrap between terms only, never inside "term p = x" (hard spaces until wrapped).
termp <- function(lab, tab) {
  tt <- gsub(" ", "\u00a0", paste0(tab$term, " ", vapply(tab$p.value, pstr, "")))
  gsub("\u00a0", " ", paste(strwrap(paste0(lab, ": ", paste(tt, collapse = "; ")), 45), collapse = "\n"))
}
# Within levels in design order: keep factor levels, sort numbers, else order of first appearance.
lvls <- function(x) if (is.factor(x)) levels(x) else if (is.numeric(x)) sort(unique(x)) else unique(x)
MEANCAP <- "Blue: mean and 95% CI."

plot_subtitle <- function(recommended, primary) paste0(recommended, ", ", pstr(primary$p.value %||% NA_real_))

make_plot <- function(workflow, data, outcome = NULL, group = NULL, recommended = NULL, primary = NULL, effect = NULL,
                      extra = list()) {
  eff <- effstr(effect)
  subtitle <- if (!is.null(recommended) && !is.null(primary)) plot_subtitle(recommended, primary) else NULL
  if (workflow == "one_sample") {
    mu <- extra$mu %||% 0; x <- data[[outcome]]; wil <- grepl("Wilcoxon", recommended %||% "")
    # Under the Wilcoxon test the plot marks the median and its order-statistic CI, not the mean and Cohen's d.
    m <- if (wil) extra$median_ci else meanci(x)
    m <- if (wil) c(m$estimate, m$conf.low, m$conf.high) else unlist(m)
    cap <- if (wil) paste0("Blue: median and ", format_stat(100 * (extra$median_ci$conf.level %||% 0.95), 1),
                           "% CI (order statistics); dashed: reference value") else
      paste(c(eff, "Blue: mean and 95% CI; dashed: reference value"), collapse = "\n")
    pos <- all(x >= 0)
    return(
      ggplot2::ggplot(data, ggplot2::aes(x = .data[[outcome]])) +
        ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)), bins = 20, fill = TFCOL[["line"]],
                                colour = "white", boundary = if (pos) 0) +
        # A positive variable gets a boundary-reflected density so the curve does not spill below 0.
        ggplot2::geom_density(colour = TFCOL[["ink"]], linewidth = 0.6, bounds = if (pos) c(0, Inf) else c(-Inf, Inf)) +
        ggplot2::geom_vline(xintercept = mu, linetype = "dashed", colour = TFCOL[["ink"]]) +
        ggplot2::annotate("rect", xmin = m[2], xmax = m[3], ymin = -Inf, ymax = Inf, fill = TFCOL[["a1"]],
                          alpha = 0.15) +
        ggplot2::geom_vline(xintercept = m[1], colour = TFCOL[["a1"]], linewidth = 0.8) +
        ggplot2::labs(subtitle = subtitle, caption = cap, x = outcome, y = "Density") +
        tftheme()
    )
  }
  if (workflow == "two_groups" || workflow == "groups") {
    # Means and CIs are computed on the data scale, so they stay arithmetic means if a log scale is added.
    g <- factor(data[[group]], lvls(data[[group]]))
    mc <- do.call(rbind, lapply(split(data[[outcome]], g), meanci)); mc[[group]] <- factor(levels(g), levels(g))
    return(
      ggplot2::ggplot(data, ggplot2::aes(x = .data[[group]], y = .data[[outcome]])) +
        ggplot2::geom_boxplot(outlier.shape = NA, width = 0.45, colour = TFCOL[["line"]], fill = NA) +
        ggplot2::geom_point(position = ggplot2::position_jitter(width = 0.1, height = 0, seed = 1),
                            colour = TFCOL[["pt"]], alpha = 0.6, size = 1.3) +
        ggplot2::geom_pointrange(ggplot2::aes(x = .data[[group]], y = .data$y, ymin = .data$ymin, ymax = .data$ymax),
                                 data = mc, colour = TFCOL[["a1"]], position = ggplot2::position_nudge(x = 0.32),
                                 inherit.aes = FALSE) +
        ggplot2::labs(subtitle = subtitle, caption = paste(c(eff, MEANCAP), collapse = "\n"), x = group,
                      y = outcome) +
        tftheme()
    )
  }
  if (workflow == "paired") {
    gr <- extra$group
    if (!is.null(gr)) data[[gr]] <- factor(data[[gr]], lvls(data[[gr]]))
    p <- (
      ggplot2::ggplot(data, ggplot2::aes(x = .data$time, y = .data$value)) +
        ggplot2::geom_line(ggplot2::aes(group = .data$row_id), colour = TFCOL[["line"]]) +
        ggplot2::geom_point(colour = TFCOL[["pt"]], size = 1.3) +
        ggplot2::stat_summary(ggplot2::aes(group = 1), fun = mean, geom = "line", linewidth = 1,
                              colour = TFCOL[["a1"]]) +
        ggplot2::stat_summary(fun.data = meanci, geom = "pointrange", colour = TFCOL[["a1"]]) +
        ggplot2::labs(subtitle = subtitle, caption = paste(c(eff, MEANCAP), collapse = "\n"),
                      x = extra$x %||% "Measurement", y = extra$y %||% "Value") +
        tftheme()
    )
    return(if (is.null(gr)) p else p + ggplot2::facet_wrap(gr))
  }
  ggplot2::ggplot(data, ggplot2::aes(x = seq_len(nrow(data)))) +
    ggplot2::geom_point(ggplot2::aes(y = 1)) +
    ggplot2::labs(subtitle = subtitle, caption = eff, x = NULL, y = NULL) +
    ggplot2::theme_minimal()
}

# Means with 95% CI of y over x, one colour/shape per level of z; faint subject lines when id is given.
profile_plot <- function(df, y, x, z = NULL, id = NULL, subtitle = NULL, caption = NULL, xlab = x, ylab = y) {
  df <- as.data.frame(df)
  df[[x]] <- factor(df[[x]], lvls(df[[x]]))
  if (is.null(z)) { df$.z <- factor(""); z <- ".z" } else df[[z]] <- factor(df[[z]], lvls(df[[z]]))
  k <- nlevels(df[[z]]); one <- k == 1
  col <- if (one) TFCOL[["a1"]] else tfpal(k)
  dg <- ggplot2::position_dodge(width = if (one) 0 else 0.3)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[x]], y = .data[[y]], colour = .data[[z]], shape = .data[[z]],
                                        group = .data[[z]]))
  grey <- if (one) list(colour = TFCOL[[if (is.null(id)) "pt" else "line"]])
  p <- p + if (is.null(id)) {
    do.call(ggplot2::geom_point, c(list(position = ggplot2::position_jitterdodge(jitter.width = 0.12,
      jitter.height = 0, dodge.width = if (one) 0.01 else 0.3, seed = 1), alpha = 0.3, size = 1.1), grey))
  } else {
    do.call(ggplot2::geom_line, c(list(ggplot2::aes(group = .data[[id]]), alpha = if (one) 0.6 else 0.15), grey))
  }
  p + ggplot2::stat_summary(fun = mean, geom = "line", linewidth = 0.9, position = dg) +
    ggplot2::stat_summary(fun.data = meanci, geom = "pointrange", position = dg) +
    ggplot2::scale_colour_manual(values = unname(col)) +
    ggplot2::scale_shape_manual(values = rep(c(16, 17, 15, 18, 1, 2), length.out = k)) +
    ggplot2::labs(subtitle = subtitle, caption = caption, x = xlab, y = ylab,
                  colour = if (one) NULL else z, shape = if (one) NULL else z) +
    tftheme() + if (one) ggplot2::theme(legend.position = "none")
}

# Readable term labels: "priorfracYes" -> "priorfrac: Yes"; numeric terms rescaled by `units` get "(per u)".
# `labels` maps a coefficient name (whole label) or a variable name (variable part) to a label; `unitlabels`
# adds a unit word to numeric terms ("(per 10 years)"); the "(per u)" suffix stays on relabelled numeric terms.
termlab <- function(term, vars, units = NULL, labels = NULL, unitlabels = NULL) vapply(term, function(t) {
  if (t %in% names(labels) && !t %in% vars) return(labels[[t]])
  one <- function(s) {
    if (s %in% names(labels) && !s %in% vars) return(labels[[s]])
    if (s %in% vars) {
      per <- trimws(paste(if (s %in% names(units)) units[[s]] else "", if (s %in% names(unitlabels)) unitlabels[[s]] else ""))
      lb <- if (s %in% names(labels)) labels[[s]] else s
      # A custom label that already states its unit ("Age per decade") keeps no extra suffix.
      return(paste0(lb, if (nzchar(per) && !grepl("per ", lb, fixed = TRUE)) paste0(" (per ", per, ")")))
    }
    v <- vars[startsWith(s, vars)]
    if (!length(v)) return(s)
    v <- v[which.max(nchar(v))]
    paste0(if (v %in% names(labels)) labels[[v]] else v, ": ", substring(s, nchar(v) + 1))
  }
  paste(vapply(strsplit(t, ":", fixed = TRUE)[[1]], one, ""), collapse = " x ")
}, "", USE.NAMES = FALSE)
unitof <- function(term, units) { u <- rep(1, length(term)); i <- term %in% names(units); u[i] <- units[term[i]]; u }

# Forest of exp(u * b) with CI from a log-scale table (term, estimate, conf.low, conf.high, optional y.level);
# `crude` (same layout) is drawn in grey under each adjusted estimate.
ratio_plot <- function(tab, xlab, vars, units = NULL, crude = NULL, subtitle = NULL, caption = NULL, labels = NULL,
                       unitlabels = NULL) {
  prep <- function(d, src) {
    d <- as.data.frame(d); d <- d[d$term != "(Intercept)", , drop = FALSE]; u <- unitof(d$term, units)
    data.frame(panel = if (is.null(d$y.level)) "" else as.character(d$y.level), term = d$term,
               est = exp(u * d$estimate), lo = exp(u * d$conf.low), hi = exp(u * d$conf.high), src = src)
  }
  d <- prep(tab, "Adjusted"); tl <- unique(d$term)
  # Panels follow the outcome levels as fitted (factor order), not the alphabet.
  pl <- unique(d$panel)
  if (!is.null(crude)) { cr <- prep(crude, "Crude"); d <- rbind(d, cr[cr$term %in% tl, ]) }
  d$y <- length(tl) + 1 - match(d$term, tl) + ifelse(d$src == "Crude", -0.22, if (is.null(crude)) 0 else 0.22)
  d$panel <- factor(d$panel, pl); two <- !is.null(crude)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$est, y = .data$y, colour = .data$src)) +
    ggplot2::geom_vline(xintercept = 1, linetype = "dashed", colour = TFCOL[["line"]]) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$lo, xend = .data$hi, yend = .data$y)) +
    ggplot2::geom_point(size = 2) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_y_continuous(breaks = rev(seq_along(tl)), labels = termlab(tl, vars, units, labels, unitlabels), expand =
                                  ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_colour_manual(values = c(Adjusted = TFCOL[["a1"]], Crude = "grey60"), breaks = c("Adjusted", "Crude")) +
    ggplot2::labs(x = xlab, y = NULL, colour = NULL, subtitle = subtitle, caption = caption) +
    tftheme() + ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                               legend.position = if (two) "top" else "none")
  if (length(unique(d$panel)) > 1) p + ggplot2::facet_wrap(~ panel) else p
}

# Post hoc table drawn as one row per pair: estimate (with simultaneous CI when the method gives one), or the
# adjusted p-value on a log scale when the method gives no estimate. Vermillion: adjusted p < alpha.
posthoc_plot <- function(tb, method, subtitle = NULL, alpha = 0.05, xlab = "Estimate") {
  d <- as.data.frame(tb); lab <- paste(d$group1, "-", d$group2)
  d$pair <- factor(lab, rev(lab)); d$sig <- !is.na(d$p.adj) & d$p.adj < alpha
  d$lab <- vapply(d$p.adj, function(p) if (is.na(p)) "" else sub("^p", "adj. p", pstr(p)), "")
  est <- !is.null(d$estimate) && any(!is.na(d$estimate)); ci <- est && any(!is.na(d$conf.low))
  # Tukey and Games-Howell give simultaneous intervals; pairwise Welch / Wilcoxon give one CI per pair.
  sim <- grepl("Tukey|Games-Howell", method)
  cap <- paste0(method, ". Vermillion: adjusted p < ", alpha,
                if (ci) if (sim) "; bars: simultaneous 95% CI" else "; bars: per-comparison (unadjusted) CI", ".")
  p <- if (est) {
    ggplot2::ggplot(d, ggplot2::aes(x = .data$estimate, y = .data$pair)) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = TFCOL[["line"]]) +
      (if (ci) ggplot2::geom_segment(ggplot2::aes(x = .data$conf.low, xend = .data$conf.high, yend = .data$pair),
                                     colour = ifelse(d$sig, TFCOL[["a2"]], TFCOL[["pt"]]))) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.12)) + ggplot2::labs(x = xlab)
  } else {
    ggplot2::ggplot(d, ggplot2::aes(x = .data$p.adj, y = .data$pair)) +
      ggplot2::geom_vline(xintercept = alpha, linetype = "dashed", colour = TFCOL[["line"]]) +
      ggplot2::scale_x_log10(expand = ggplot2::expansion(mult = 0.12)) +
      ggplot2::labs(x = "Adjusted p-value (log scale)")
  }
  p + ggplot2::geom_point(size = 2.2, colour = ifelse(d$sig, TFCOL[["a2"]], TFCOL[["ink"]])) +
    ggplot2::geom_text(ggplot2::aes(label = .data$lab), vjust = -0.9, size = 3, colour = "grey35") +
    ggplot2::labs(y = NULL, subtitle = subtitle, caption = paste(strwrap(cap, 90), collapse = "\n")) +
    ggplot2::coord_cartesian(clip = "off") +
    tftheme() + ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
}

POSTHOC_XLAB <- c(Tukey = "Mean difference", "Games-Howell" = "Mean difference", Dunn = "Mean rank difference",
                  "Conover" = "Mean rank difference", Dwass = "Hodges-Lehmann shift",
                  Nemenyi = "Mean rank difference", "Welch t" = "Mean difference",
                  "Wilcoxon rank-sum" = "Hodges-Lehmann shift")

# Axis label from the method name; the pair labels on the y axis read "group1 - group2".
phlab <- function(method) {
  hit <- names(POSTHOC_XLAB)[vapply(names(POSTHOC_XLAB), grepl, NA, x = method, fixed = TRUE)]
  if (length(hit)) POSTHOC_XLAB[[hit[1]]] else "Estimate"
}

noph <- function(x) if (is.null(x$posthoc))
  stop("No post hoc table stored: rerun with `posthoc` other than \"none\".", call. = FALSE)

#' Plot a comparison of more than two groups or of repeated measures
#'
#' @param x A `testflow_groups` object from [testgroups()] or a
#'   `testflow_repeated` object from [testrepeated()] or [testrepeatedlong()].
#' @param type `"data"` (default) draws the stored plot; `"posthoc"` draws the
#'   post hoc table, one row per pair (group1 minus group2): the estimate with
#'   its simultaneous 95% CI where the method gives one (Tukey, Games-Howell)
#'   or its per-comparison CI (pairwise Welch t and Wilcoxon rank-sum tests),
#'   the estimate alone for the rank tests (mean rank difference, or the
#'   Hodges-Lehmann shift for DSCF), or the adjusted p-value on a log scale
#'   when the method gives no estimate. Pairs with adjusted p below `alpha`
#'   are vermillion.
#' @param alpha Threshold for highlighting pairs in the post hoc plot.
#' @param ... Passed to [plot.testflow()] (`title`, `subtitle`, `caption`).
#' @return A `ggplot` object.
#' @examples
#' x <- testgroups(len ~ dose, data = transform(ToothGrowth, dose = factor(dose)), posthoc = "dscf")
#' plot(x, type = "posthoc")
#' @export
plot.testflow_groups <- function(x, ..., type = c("data", "posthoc"), alpha = 0.05) {
  if (match.arg(type) == "posthoc") {
    noph(x)
    x$plot <- posthoc_plot(x$posthoc$table, x$posthoc$method, plot_subtitle(x$recommended$test, x$primary_test),
                           alpha, phlab(x$posthoc$method))
  }
  plot.testflow(x, ...)
}

#' @rdname plot.testflow_groups
#' @export
plot.testflow_repeated <- function(x, ..., type = c("data", "posthoc"), alpha = 0.05) {
  if (match.arg(type) == "posthoc") {
    noph(x)
    m <- x$posthoc$method[1]; a <- x$posthoc$p.adjust.method[1]
    x$plot <- posthoc_plot(x$posthoc, if (a == "Nemenyi") m else paste0(m, " (", a, "-adjusted)"),
                           plot_subtitle(x$recommended$test, x$primary_test[1, ]), alpha, phlab(m))
  }
  plot.testflow(x, ...)
}
