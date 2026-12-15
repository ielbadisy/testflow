#' Run a factorial ANOVA workflow
#' @param formula A formula such as `outcome ~ factor1 * factor2`, or a data frame when using data-first style.
#' @param data A data frame, or the outcome column when using data-first style.
#' @param factors Factor columns selected with tidyselect syntax. Optional when using formula style.
#' @param alpha Significance level.
#' @param type Sums-of-squares type: `1` (sequential, base `aov()`), `2`, or
#'   `3` (via `car::Anova()`, required for `type = 2`/`3`). Integer (`3L`) and
#'   character (`"3"`) values are accepted. For unbalanced
#'   designs these can give materially different p-values; `type = 2` is a
#'   reasonable default when there is no strong prior reason to test factors
#'   in a particular order. `type = 3` is always computed with sum-to-zero
#'   contrasts (`contr.sum`) on every factor, whatever the global
#'   `contrasts` option, as `afex::aov_car(type = 3)`.
#' @param plot Logical; include a ggplot object.
#' @param na.rm Logical; remove missing values.
#' @return A `testflow` object with class `testflow_factorial`. The object is a
#' list containing the cleaned data, descriptive statistics, residual and
#' variance assumption checks, recommended factorial ANOVA, primary results,
#' ANOVA table, effect size, optional `ggplot`, original call, and report text.
#' `primary_test` has one row per model term (main effects and interactions)
#' with columns `term`, `statistic` (F), `parameter` and `num.df` (term df),
#' `den.df` (residual df), `p.value`, the term's partial eta squared, and its
#' null hypothesis. `$effect_size` has one row per term (`effect` names the
#' term): partial eta squared with its magnitude; all rows are printed.
#' `$alternative_tests$effect_sizes` gives, per term, `eta.sq`,
#' `partial.eta.sq` and `generalized.eta.sq`. `$descriptives` are by design
#' cell (every combination of factor levels, `group` = `"level1:level2"`).
#' Levene's test for variance homogeneity is computed across all design
#' cells.
#' @details
#' Effect sizes. With \eqn{SS_t} the sum of squares of term \eqn{t} in the
#' table of the chosen `type` and \eqn{SS_e} the residual sum of squares,
#' partial eta squared is \eqn{SS_t / (SS_t + SS_e)}: the share of the
#' variance not explained by the other terms that term \eqn{t} explains. It
#' does not depend on the other terms' sums of squares, so it is the one
#' reported. Eta squared is \eqn{SS_t / \sum SS}, the sum running over the
#' terms and the residual of the same table. In a balanced design the sums
#' of squares partition the total and eta squared is the share of the total
#' variance explained by the term. With unequal cell sizes the Type II and
#' Type III sums of squares no longer add up to the total sum of squares, so
#' eta squared is then not a share of the total variance (it equals
#' `effectsize::eta_squared(partial = FALSE)`, with the same caveat).
#' Generalized eta squared (Olejnik and Algina 2003) equals partial eta
#' squared when every factor is manipulated (between-subject) and there is
#' no covariate, as here. Magnitude labels use the 0.01 / 0.06 / 0.14
#' thresholds of Cohen (1988).
#' @references
#' Fisher, R. A. (1925). \emph{Statistical Methods for Research Workers}.
#' Oliver and Boyd.
#'
#' Cohen, J. (1988). \emph{Statistical Power Analysis for the Behavioral
#' Sciences} (2nd ed.). Lawrence Erlbaum.
#'
#' Olejnik, S., and Algina, J. (2003). Generalized eta and omega squared
#' statistics: measures of effect size for some common research designs.
#' \emph{Psychological Methods}, 8(4), 434-447.
#' @export
testfactorial <- function(formula, data, factors = NULL, alpha = 0.05, type = 2, plot = TRUE, na.rm = TRUE) {
  first_expr <- tf_formula_arg(substitute(formula), parent.frame())
  second_expr <- tf_formula_arg(substitute(data), parent.frame())
  data_obj <- resolve_data_first_or_formula(formula, data)
  if (inherits(first_expr, "formula") || (is.call(first_expr) && identical(first_expr[[1]], as.name("~")))) {
    outcome_nm <- all.vars(first_expr[[2]])[1]
    factor_nms <- all.vars(first_expr[[3]])
    formula_obj <- stats::as.formula(paste(deparse(first_expr), collapse = " "))
  } else if (inherits(second_expr, "formula") || (is.call(second_expr) && identical(second_expr[[1]], as.name("~")))) {
    outcome_nm <- all.vars(second_expr[[2]])[1]
    factor_nms <- all.vars(second_expr[[3]])
    formula_obj <- stats::as.formula(paste(deparse(second_expr), collapse = " "))
  } else {
    outcome_nm <- rlang::as_name(second_expr)
    factor_nms <- tidyselect_names(data_obj, {{ factors }})
    formula_obj <- stats::as.formula(paste(tf_backtick(outcome_nm), "~", paste(tf_backtick(factor_nms), collapse = " * ")))
  }
  warn_if_two_groups_for_factorial(factor_nms)
  type <- suppressWarnings(as.integer(type))
  if (length(type) != 1 || !type %in% 1:3) stop("`type` must be 1, 2 or 3.", call. = FALSE)
  df <- drop_missing(data_obj, c(outcome_nm, factor_nms), na.rm = na.rm)
  df[factor_nms] <- lapply(df[factor_nms], as.factor)
  fit <- stats::aov(formula_obj, data = df)
  # Type III SS are only interpretable with sum-to-zero contrasts; under treatment contrasts they test
  # hypotheses about the reference levels. Set per factor so neither options() nor stored contrasts interfere.
  ctr <- if (type == 3L) stats::setNames(rep(list("contr.sum"), length(factor_nms)), factor_nms)
  ss_tab <- if (type == 1L) stats::anova(fit) else
    car::Anova(stats::lm(formula_obj, df, contrasts = ctr), type = type)
  tab <- broom::tidy(ss_tab)
  tab <- tab[tab$term != "(Intercept)", , drop = FALSE]
  residual_df <- .bt(.resid = stats::residuals(fit))
  normality <- .residual_normality(residual_df$.resid, alpha, "Residuals appear approximately normal.", "Residuals deviate from normality.")
  # Levene's test across all design cells (every factor-level combination),
  # not only the levels of the first factor.
  cell_df <- df
  cell_df$.cell <- interaction(df[factor_nms], drop = TRUE, sep = ":")
  levene_test <- check_variance_homogeneity(cell_df, outcome_nm, ".cell", alpha)
  levene <- assumption_check(
    "Variance homogeneity",
    levene_test$status[1],
    ifelse(levene_test$status[1] == "acceptable", "Variance homogeneity looks reasonable.", "Variance homogeneity may be violated."),
    method = levene_test$method[1],
    statistic = levene_test$statistic[1],
    p_value = levene_test$p_value[1],
    details = paste0("Across ", nlevels(cell_df$.cell), " cells of ", paste(factor_nms, collapse = " x "), "; Df1=", levene_test$df1[1], "; Df2=", levene_test$df2[1])
  )
  type_label <- c(`1` = "Type I (sequential)", `2` = "Type II", `3` = "Type III")[[as.character(type)]]
  unbal <- if (type == 1L) {
    paste("Cell sizes are unbalanced; Type I (sequential) sums of squares depend on the order of the terms in",
          "the formula; consider `type = 2` or `type = 3`.")
  } else paste0("Cell sizes are unbalanced; ", type_label,
                " sums of squares are used so the terms are not order-dependent.")
  balanced <- assumption_check("Balanced design", "not required", if (length(unique(table(df[factor_nms]))) > 1)
    unbal else "Cell sizes are balanced; Type I, II, and III sums of squares agree.")
  es <- factorial_effects(ss_tab)
  effect <- .bt(effect = es$term, name = paste0("partial eta squared (", es$term, ")"),
                estimate = es$partial.eta.sq,
                magnitude = magnitude_eta2(es$partial.eta.sq))
  keep_rows <- tab[!is.na(tab$term) & tab$term != "Residuals", , drop = FALSE]
  resid_df <- tab$df[!is.na(tab$term) & tab$term == "Residuals"][1]
  primary <- .bt(
    method = paste0("Factorial ANOVA (", type_label, ")"),
    term = keep_rows$term,
    statistic = keep_rows$statistic,
    parameter = keep_rows$df,
    p.value = keep_rows$p.value,
    num.df = keep_rows$df,
    den.df = rep(resid_df, nrow(keep_rows))
  )
  plt <- if (plot && length(factor_nms) >= 2) {
    profile_plot(df, outcome_nm, factor_nms[1], factor_nms[2], subtitle = termp("Factorial ANOVA", primary),
                 caption = "Points: observations; lines and bars: mean and 95% CI.")
  } else if (plot) make_plot("groups", df, outcome_nm, factor_nms[1], "Factorial ANOVA", list(p.value = min(primary$p.value, na.rm = TRUE)), effect) else NULL
  h0 <- h0_factorial_terms(outcome_nm, primary$term)
  out <- new_testflow("factorial", "factorial design", outcome_nm, paste(factor_nms, collapse = ", "), data = df, descriptives = descriptives_numeric(cell_df, outcome_nm, ".cell"), assumptions = assumption_checks(check_independence_note(), normality, levene, balanced), recommended = list(test = "Factorial ANOVA", rationale = "Primary workflow for factorial numeric outcomes."), primary_test = add_null_hypothesis(primary, h0), alternative_tests = list(anova_table = tab, effect_sizes = es), effect_size = effect, plot = plt, call = match.call(), subclass = "factorial")
  # One row per ANOVA term: attach each term's own partial eta squared.
  idx <- match(out$primary_test$term, effect$effect)
  out$primary_test$effect_size <- effect$estimate[idx]
  out$primary_test$effect_size_name <- "partial eta squared"
  out$primary_test$effect_size_magnitude <- effect$magnitude[idx]
  out$interpretation <- make_report(out, alpha)
  out
}

# Per-term eta squared (SS_t / sum of all SS in the table) and partial eta squared (SS_t / (SS_t + SS_e)).
factorial_effects <- function(tab) {
  tab <- tab[rownames(tab) != "(Intercept)", , drop = FALSE]
  ss <- tab[["Sum Sq"]]; k <- nrow(tab); sst <- ss[-k]; pe <- sst / (sst + ss[k])
  .bt(term = trimws(rownames(tab)[-k]), eta.sq = sst / sum(ss), partial.eta.sq = pe, generalized.eta.sq = pe)
}

h0_factorial_terms <- function(outcome, terms) {
  vapply(terms, function(tm) {
    parts <- strsplit(tm, ":", fixed = TRUE)[[1]]
    if (length(parts) > 1) {
      paste0("H0: there is no ", paste(parts, collapse = " x "), " interaction on the mean of ", outcome, ".")
    } else {
      paste0("H0: the population mean of ", outcome, " is equal across levels of ", tm, " (main effect).")
    }
  }, character(1), USE.NAMES = FALSE)
}

# Per-term summary used by print() and report() for factorial ANOVA.
factorial_terms_text <- function(x, alpha = NULL) {
  t <- x$primary_test
  vapply(seq_len(nrow(t)), function(i) {
    paste0(
      t$term[i], ": ", stat_text("F", t$statistic[i], c(t$num.df[i], t$den.df[i])), ", ", pstr(t$p.value[i]),
      if (!is.na(t$effect_size[i])) paste0(", ", t$effect_size_name[i], " = ", format_stat(t$effect_size[i])) else "",
      if (!is.null(alpha)) ifelse(t$p.value[i] < alpha, " (significant)", " (not significant)") else ""
    )
  }, character(1))
}
