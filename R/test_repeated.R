#' Run a repeated-measures workflow from wide data
#' @param data A data frame.
#' @param measures Repeated numeric columns selected with tidyselect syntax.
#' @param id Optional subject identifier.
#' @param between Optional between-subject factor (constant within each
#'   subject). When supplied, a mixed (split-plot) ANOVA,
#'   `outcome ~ within * between + Error(id / within)`, is added as
#'   `$alternative_tests$mixed_anova` (one row per term: between, within, and
#'   their interaction) and summarized in the report. The primary result stays
#'   the within-subject test (repeated-measures ANOVA or Friedman). The mixed
#'   ANOVA uses the sequential (Type I) sums of squares of [stats::aov()] on
#'   the subjects with every measure. The between term is alone in the
#'   subject stratum and the within term enters before the interaction, so
#'   the table equals the Type II table of `afex::aov_ez(type = 2)`. With
#'   unequal group sizes the within main effect differs from Type III
#'   (`afex`'s default), which averages the group profiles with equal
#'   weights; the interaction and the between term agree for both types.
#' @param alpha Significance level.
#' @param plot Logical; include a ggplot object.
#' @param na.rm Logical; remove missing values. The tests, the assumption
#'   checks (normality per measure, sphericity) and the plot (subject lines,
#'   means and CIs) all use the subjects with every measure, and the caption
#'   states how many they are. Only `$descriptives` use every observed value.
#' @param times Optional times of the measures, one per measure in order (for
#'   example `c(0, 2, 3, 5, 8)` months); the plot x axis is then titled
#'   "Time". Numeric `times` give a numeric axis, the measures placed at
#'   their times (unequal spacing kept); character `times` only relabel the
#'   measures. Only the plot changes.
#' @param xlab,ylab,legendtitle Optional plot labels for the x axis, the y
#'   axis and the legend of the `between` groups. Left out, the defaults are
#'   kept; a character value replaces them; `NULL` removes them.
#' @param posthoc Post-hoc method. `"auto"` (default) keeps paired t tests
#'   after the repeated-measures ANOVA and paired Wilcoxon signed-rank tests
#'   after the Friedman test. `"t"` or `"wilcoxon"` fixes them; `"nemenyi"`
#'   and `"conover"` give the all-pairs tests on within-subject ranks that
#'   follow a Friedman test (see Details); `"none"` skips post hoc tests. All
#'   use the subjects with every measure.
#' @param p.adjust.method Multiplicity adjustment passed to [stats::p.adjust()]
#'   for the `"t"`, `"wilcoxon"` and `"conover"` post hoc tests (Nemenyi
#'   carries its own studentized-range adjustment).
#' @param method Primary test. `"anova"` (default, repeated-measures ANOVA) or
#'   `"friedman"` fixes it, and the pre-tests are then descriptive checks only.
#'   `"auto"` picks it from the normality pre-tests (the default before 1.2.0).
#' @return A `testflow` object with class `testflow_repeated`. The object is a
#' list containing long-form repeated-measures data, numeric descriptives,
#' assumption checks, recommended repeated-measures ANOVA or Friedman test,
#' primary test result with null hypothesis, alternative repeated-measures
#' results, post-hoc paired comparisons, effect size, optional `ggplot`,
#' original call, and report text.
#'
#' The repeated-measures ANOVA rows (`$alternative_tests$anova`, and
#' `$primary_test` when it is the ANOVA) carry `gg.eps` and `hf.eps`
#' (Greenhouse-Geisser and Huynh-Feldt epsilon, from the subjects with all
#' measures) and `p.gg`, `p.hf`, the p-values with both df multiplied by
#' epsilon (Huynh-Feldt epsilon capped at 1), as `anova.mlm(test =
#' "Spherical")`. The mixed ANOVA rows carry the same columns for the within
#' term and the interaction (epsilon from the pooled within-group covariance;
#' `NA` for the between term).
#'
#' After a Friedman test, `$effect_size` is Kendall's W
#' \eqn{= \chi^2_F / (n(k - 1))}, labelled negligible (< 0.1), small
#' (0.1 to < 0.3), moderate (0.3 to < 0.5) or large (>= 0.5).
#' @details
#' Rank post hoc tests. Each subject's \eqn{k} measures are ranked (ties get
#' mid-ranks); \eqn{R_j} is the rank sum and \eqn{\bar R_j = R_j / n} the mean
#' rank of condition \eqn{j} over the \eqn{n} complete subjects. `estimate` is
#' \eqn{\bar R_i - \bar R_j} (group1 minus group2; the `"t"` and `"wilcoxon"`
#' statistics also take group1 minus group2).
#'
#' Nemenyi (1963): \deqn{q_{ij} = \sqrt{2}\,\frac{\bar R_i - \bar R_j}{\sqrt{k(k+1)/(6n)}},}
#' with p from the studentized range with \eqn{k} means and infinite df
#' (single step, `p.adj = p`). The variance is the untied one, so with many
#' within-subject ties the test is conservative.
#'
#' Conover (1999): with \eqn{A = \sum r^2} over all ranks,
#' \deqn{t_{ij} = \frac{R_i - R_j}{\sqrt{2 (n A - \sum_j R_j^2) / ((n-1)(k-1))}},}
#' referred to a t distribution with \eqn{(n-1)(k-1)} df, then adjusted by
#' `p.adjust.method`. \eqn{A} is computed from the observed ranks, which
#' corrects for ties.
#'
#' Both match `PMCMRplus::frdAllPairsNemenyiTest()` and
#' `PMCMRplus::frdAllPairsConoverTest()`.
#' @references
#' Fisher, R. A. (1925). \emph{Statistical Methods for Research Workers}.
#' Oliver and Boyd.
#'
#' Friedman, M. (1937). The use of ranks to avoid the assumption of normality
#' implicit in the analysis of variance. \emph{Journal of the American
#' Statistical Association}, 32(200), 675-701.
#'
#' Wilcoxon, F. (1945). Individual comparisons by ranking methods.
#' \emph{Biometrics Bulletin}, 1(6), 80-83.
#'
#' Girden, E. R. (1992). \emph{ANOVA: Repeated Measures}. Sage.
#'
#' Greenhouse, S. W., and Geisser, S. (1959). On methods in the analysis of
#' profile data. \emph{Psychometrika}, 24(2), 95-112.
#'
#' Huynh, H., and Feldt, L. S. (1976). Estimation of the Box correction for
#' degrees of freedom from sample data in randomized block and split-plot
#' designs. \emph{Journal of Educational Statistics}, 1(1), 69-82.
#'
#' Nemenyi, P. (1963). \emph{Distribution-free Multiple Comparisons}. PhD
#' thesis, Princeton University.
#'
#' Conover, W. J. (1999). \emph{Practical Nonparametric Statistics} (3rd ed.).
#' Wiley.
#' @export
testrepeated <- function(data, measures, id = NULL, between = NULL, alpha = 0.05, plot = TRUE, na.rm = TRUE,
                         times = NULL, xlab, ylab, legendtitle,
                         posthoc = c("auto", "t", "wilcoxon", "nemenyi", "conover", "none"),
                         p.adjust.method = "BH", method = c("anova", "friedman", "auto")) {
  measure_nms <- tidyselect_names(data, {{ measures }})
  warn_if_two_measures_repeated(measure_nms)
  id_nm <- if (missing(id) || is.null(substitute(id))) ".testflow_id" else rlang::as_name(rlang::ensym(id))
  df <- data
  if (id_nm == ".testflow_id") df[[id_nm]] <- seq_len(nrow(df))
  long <- .pivot_longer_simple(df, measure_nms, "time", "value")
  long$time <- factor(long$time, measure_nms) # checks and plot follow the order of `measures`
  between_nm <- if (is.null(substitute(between))) NULL else rlang::as_name(rlang::ensym(between))
  if (!is.null(times) && length(times) != length(measure_nms)) stop("`times` needs one label per measure.", call. = FALSE)
  out <- repeated_core(long, "value", "time", id_nm, outcome_label = paste(measure_nms, collapse = ", "), display_by_within = TRUE, alpha = alpha, plot = plot, na.rm = na.rm, call = match.call(), between_nm = between_nm,
                       posthoc = match.arg(posthoc), p.adjust.method = p.adjust.method, method = match.arg(method))
  if (!is.null(times) && !is.null(out$plot)) out$plot <- if (is.numeric(times)) {
    out$plot$data$time <- times[match(as.character(out$plot$data$time), measure_nms)]
    out$plot + ggplot2::scale_x_continuous(breaks = times) + ggplot2::labs(x = "Time")
  } else out$plot + ggplot2::scale_x_discrete(labels = stats::setNames(as.character(times), measure_nms)) +
    ggplot2::labs(x = "Time")
  out$plot <- relabel(out$plot, if (!missing(xlab)) list(x = xlab), if (!missing(ylab)) list(y = ylab),
                      if (!missing(legendtitle)) list(colour = legendtitle, shape = legendtitle))
  out
}

# Apply only the label overrides given (an explicit NULL removes the label).
relabel <- function(p, ...) {
  lab <- c(...)
  if (is.null(p) || !length(lab)) p else p + do.call(ggplot2::labs, lab)
}

#' Run a repeated-measures workflow from long data
#' @param data A data frame.
#' @param outcome Numeric outcome column.
#' @param within Within-subject time/condition column.
#' @param id Subject identifier column.
#' @param between Optional between-subject factor (constant within each
#'   subject). When supplied, a mixed (split-plot) ANOVA,
#'   `outcome ~ within * between + Error(id / within)`, is added as
#'   `$alternative_tests$mixed_anova` (one row per term: between, within, and
#'   their interaction) and summarized in the report. The primary result stays
#'   the within-subject test (repeated-measures ANOVA or Friedman). The mixed
#'   ANOVA uses the sequential (Type I) sums of squares of [stats::aov()] on
#'   the subjects with every measure. The between term is alone in the
#'   subject stratum and the within term enters before the interaction, so
#'   the table equals the Type II table of `afex::aov_ez(type = 2)`. With
#'   unequal group sizes the within main effect differs from Type III
#'   (`afex`'s default), which averages the group profiles with equal
#'   weights; the interaction and the between term agree for both types.
#' @param alpha Significance level.
#' @param plot Logical; include a ggplot object.
#' @param na.rm Logical; remove missing values. The tests, the assumption
#'   checks (normality per measure, sphericity) and the plot (subject lines,
#'   means and CIs) all use the subjects with every measure, and the caption
#'   states how many they are. Only `$descriptives` use every observed value.
#' @param xlab,ylab,legendtitle Optional plot labels for the x axis, the y
#'   axis and the legend of the `between` groups. Left out, the defaults are
#'   kept; a character value replaces them; `NULL` removes them.
#' @param posthoc Post-hoc method. `"auto"` (default) keeps paired t tests
#'   after the repeated-measures ANOVA and paired Wilcoxon signed-rank tests
#'   after the Friedman test. `"t"` or `"wilcoxon"` fixes them; `"nemenyi"`
#'   and `"conover"` give the all-pairs tests on within-subject ranks that
#'   follow a Friedman test (see Details); `"none"` skips post hoc tests. All
#'   use the subjects with every measure.
#' @param p.adjust.method Multiplicity adjustment passed to [stats::p.adjust()]
#'   for the `"t"`, `"wilcoxon"` and `"conover"` post hoc tests (Nemenyi
#'   carries its own studentized-range adjustment).
#' @param method Primary test. `"anova"` (default, repeated-measures ANOVA) or
#'   `"friedman"` fixes it, and the pre-tests are then descriptive checks only.
#'   `"auto"` picks it from the normality pre-tests (the default before 1.2.0).
#' @return A `testflow` object with class `testflow_repeated`. The object is a
#' list containing the cleaned long-format data, numeric descriptives,
#' assumption checks, recommended repeated-measures ANOVA or Friedman test,
#' primary test result with null hypothesis, alternative repeated-measures
#' results, post-hoc paired comparisons, effect size, optional `ggplot`,
#' original call, and report text.
#'
#' The repeated-measures ANOVA rows (`$alternative_tests$anova`, and
#' `$primary_test` when it is the ANOVA) carry `gg.eps` and `hf.eps`
#' (Greenhouse-Geisser and Huynh-Feldt epsilon, from the subjects with all
#' measures) and `p.gg`, `p.hf`, the p-values with both df multiplied by
#' epsilon (Huynh-Feldt epsilon capped at 1), as `anova.mlm(test =
#' "Spherical")`. The mixed ANOVA rows carry the same columns for the within
#' term and the interaction (epsilon from the pooled within-group covariance;
#' `NA` for the between term).
#' @inherit testrepeated details
#' @export
testrepeatedlong <- function(data, outcome, within, id, between = NULL, alpha = 0.05, plot = TRUE, na.rm = TRUE,
                             xlab, ylab, legendtitle,
                             posthoc = c("auto", "t", "wilcoxon", "nemenyi", "conover", "none"),
                             p.adjust.method = "BH", method = c("anova", "friedman", "auto")) {
  outcome_nm <- rlang::as_name(rlang::ensym(outcome))
  within_nm <- rlang::as_name(rlang::ensym(within))
  id_nm <- rlang::as_name(rlang::ensym(id))
  between_nm <- if (is.null(substitute(between))) NULL else rlang::as_name(rlang::ensym(between))
  out <- repeated_core(data, outcome_nm, within_nm, id_nm, outcome_label = outcome_nm, display_by_within = FALSE,
                       alpha = alpha, plot = plot, na.rm = na.rm, call = match.call(), between_nm = between_nm,
                       posthoc = match.arg(posthoc), p.adjust.method = p.adjust.method, method = match.arg(method))
  out$plot <- relabel(out$plot, if (!missing(xlab)) list(x = xlab), if (!missing(ylab)) list(y = ylab),
                      if (!missing(legendtitle)) list(colour = legendtitle, shape = legendtitle))
  out
}

repeated_core <- function(data, outcome_nm, within_nm, id_nm, outcome_label = NULL, display_by_within = FALSE, alpha = 0.05, plot = TRUE, na.rm = TRUE, call = NULL, between_nm = NULL,
                          posthoc = "auto", p.adjust.method = "BH", method = "auto") {
  if (is.null(outcome_label)) outcome_label <- outcome_nm
  df <- drop_missing(data, c(outcome_nm, within_nm, id_nm, between_nm), na.rm = na.rm)
  # aov()'s Error(id/within) requires id to be a factor to build the correct
  # id:within error stratum; a numeric/integer id (e.g. the auto-generated
  # subject index) silently produces the wrong stratum and wrong error df.
  df[[id_nm]] <- as.factor(df[[id_nm]])
  wide <- stats::reshape(
    as.data.frame(df[, c(id_nm, within_nm, outcome_nm), drop = FALSE]),
    idvar = id_nm, timevar = within_nm, direction = "wide"
  )
  # stats::reshape() names the new value columns "<outcome_nm>.<level>"; strip
  # the fixed prefix to match tidyr::pivot_wider()'s bare-level column names.
  value_cols <- setdiff(names(wide), id_nm)
  names(wide)[match(value_cols, names(wide))] <- substring(value_cols, nchar(outcome_nm) + 2)
  rownames(wide) <- NULL
  wide <- .as_bt(wide)
  measure_nms <- setdiff(names(wide), id_nm)
  cc <- stats::complete.cases(wide[, measure_nms, drop = FALSE])
  complete <- wide[cc, measure_nms, drop = FALSE]
  dfc <- droplevels(df[df[[id_nm]] %in% wide[[id_nm]][cc], , drop = FALSE]) # every test uses the same subjects
  dropped <- if (all(cc)) "" else paste0(sum(cc), " of ", length(cc), " subjects with every measure")
  normality <- check_normality(dfc, outcome_nm, within_nm, alpha)
  if (isTRUE(display_by_within)) {
    normality$name <- sub(paste0("^Normality: ", outcome_nm, " \\((.*)\\)$"), "Normality: \\1", normality$name)
    normality$variable <- normality$group
  }
  sphericity <- check_sphericity(as.matrix(complete), alpha)
  friedman <- stats::friedman.test(as.matrix(complete))
  eps <- sphericity_eps(as.matrix(complete))
  anova <- add_eps(repeated_anova_test(dfc, outcome_nm, within_nm, id_nm), eps)
  if (ncol(complete) > 2) {
    sphericity$details <- paste0("Greenhouse-Geisser epsilon = ", format_stat(eps[["gg"]]),
                                 "; Huynh-Feldt epsilon = ", format_stat(eps[["hf"]]))
  }
  rule <- if (method != "auto") method else if (all(normality$status == "acceptable")) "anova" else "friedman"
  recommendation <- c(anova = "Repeated-measures ANOVA", friedman = "Friedman test")[[rule]]
  h0 <- h0_mean_equal(outcome_label, within_nm); h0_rank <- h0_rank_equal(outcome_label, within_nm)
  primary <- if (recommendation == "Friedman test") {
    add_null_hypothesis(safe_tidy_htest(friedman, "Friedman test"), h0_rank)
  } else {
    add_null_hypothesis(anova, h0)
  }
  effect <- if (recommendation == "Friedman test") {
    friedman_effect_size(friedman, n = nrow(complete), k = length(measure_nms))
  } else {
    repeated_eta_squared(dfc, outcome_nm, within_nm, id_nm)
  }
  if (posthoc == "auto") posthoc <- if (recommendation == "Friedman test") "wilcoxon" else "t"
  posthoc_tests <- switch(posthoc, none = NULL,
    t = , wilcoxon = paired_posthoc_numeric(complete, c(t = "t", wilcoxon = "wilcox")[[posthoc]], p.adjust.method),
    friedman_pairs(complete, posthoc, p.adjust.method))
  alt <- list(anova = add_null_hypothesis(anova, h0), friedman = add_null_hypothesis(safe_tidy_htest(friedman, "Friedman test"), h0_rank))
  if (!is.null(between_nm)) {
    bw <- df[[between_nm]][match(wide[[id_nm]][cc], df[[id_nm]])]
    alt$mixed_anova <- mixed_anova_test(dfc, outcome_nm, within_nm, id_nm, between_nm)
    m <- alt$mixed_anova
    eb <- sphericity_eps(as.matrix(complete), bw)
    alt$mixed_anova <- add_eps(m, eb, df2 = m$den.df, rows = m$term != between_nm)
  }
  plt <- if (plot) {
    sub <- if (is.null(between_nm)) plot_subtitle(recommendation, primary[1, ]) else {
      m <- alt$mixed_anova
      termp("Mixed ANOVA", list(term = m$term, p.value = ifelse(is.na(m$p.gg), m$p.value, m$p.gg)))
    }
    lab <- if (display_by_within) c("Measurement", "Value") else c(within_nm, outcome_nm)
    profile_plot(dfc, outcome_nm, within_nm, between_nm, id_nm, subtitle = sub, xlab = lab[1], ylab = lab[2],
                 caption = paste0("Faint lines: subjects; bold: mean and 95% CI.",
                                  if (!is.null(between_nm) && ncol(complete) > 2) " Greenhouse-Geisser p values.", if (nzchar(dropped)) paste0("\nPlot and tests: ", dropped, ".")))
  } else NULL
  out <- new_testflow("repeated", "repeated numeric measurements", outcome_label, within_nm, id_nm, df, descriptives_numeric(df, outcome_nm, within_nm), assumption_checks(check_independence_note("Repeated measurements from the same subjects are assumed by design."), normality, sphericity), list(test = recommendation, rationale = if (method == "auto") recommend_rationale(recommendation, normality, alpha = alpha) else fixed_rationale(method)), primary, alt, posthoc = posthoc_tests, effect_size = effect, plot = plt, call = call, subclass = "repeated")
  out$interpretation <- paste0(make_report(out, alpha), if (nzchar(dropped)) paste0(" The tests use the ", dropped, "."))
  if (recommendation == "Repeated-measures ANOVA" && ncol(complete) > 2) {
    out$interpretation <- paste0(
      out$interpretation, " Sphericity corrections: Greenhouse-Geisser epsilon = ", format_stat(eps[["gg"]]),
      ", ", pstr(anova$p.gg), "; Huynh-Feldt epsilon = ", format_stat(eps[["hf"]]),
      ", ", pstr(anova$p.hf), "."
    )
  }
  if (!is.null(alt$mixed_anova)) {
    m <- alt$mixed_anova
    out$interpretation <- paste0(
      out$interpretation, " Mixed (split-plot) ANOVA with between-subject factor ", between_nm, ": ",
      paste0(m$term, ": ", mapply(function(s, a, b) stat_text("F", s, c(a, b)), m$statistic, m$parameter, m$den.df), ", ", pstr(m$p.value),
                                  ifelse(is.na(m$p.gg) | ncol(complete) < 3, "", paste0(" (", pstr(m$p.gg), " with the Greenhouse-Geisser correction)")), collapse = "; "),
      "."
    )
  }
  out
}

# Mixed (split-plot) ANOVA: outcome ~ within * between + Error(id / within).
# The between-subject term is tested in the subject stratum; the within term
# and the interaction in the subject-by-within stratum.
mixed_anova_test <- function(long, outcome, within, id, between) {
  long[[between]] <- as.factor(long[[between]])
  per_id <- tapply(as.character(long[[between]]), long[[id]], function(v) length(unique(v)))
  if (any(per_id > 1, na.rm = TRUE)) {
    stop("`between` must be constant within each subject.", call. = FALSE)
  }
  formula <- stats::as.formula(paste(
    tf_backtick(outcome), "~", tf_backtick(within), "*", tf_backtick(between),
    "+ Error(", tf_backtick(id), "/", tf_backtick(within), ")"
  ))
  fit <- stats::aov(formula, data = long)
  strata <- summary(fit)
  rows <- lapply(strata, function(st) {
    tb <- st[[1]]
    terms <- trimws(rownames(tb))
    is_res <- terms == "Residuals"
    if (!any(is_res) || !any(!is_res)) return(NULL)
    keep <- !is_res & !is.na(tb[["F value"]])
    .bt(
      method = "Mixed (split-plot) ANOVA",
      term = terms[keep],
      statistic = tb[["F value"]][keep],
      parameter = tb[["Df"]][keep],
      den.df = rep(tb[["Df"]][is_res][1], sum(keep)),
      p.value = tb[["Pr(>F)"]][keep]
    )
  })
  out <- .rbind_rows(rows)
  out$null_hypothesis <- ifelse(
    grepl(":", out$term, fixed = TRUE),
    paste0("H0: the change in ", outcome, " across ", within, " is the same at every level of ", between, " (no interaction)."),
    paste0("H0: the mean of ", outcome, " is equal across levels of ", out$term, ".")
  )
  out
}
