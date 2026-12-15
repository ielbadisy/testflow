#' Diagnostic test accuracy workflow
#'
#' @param data A data frame.
#' @param test Binary test-result column (two levels; the alphabetically
#'   second level is treated as "positive").
#' @param reference Binary gold-standard column (two levels; the
#'   alphabetically second level is treated as "positive").
#' @param alpha Significance level.
#' @param plot Logical; include a ggplot object.
#' @param na.rm Logical; remove missing values.
#' @param ci Interval for sensitivity, specificity, predictive values and
#'   accuracy: `"exact"` (Clopper-Pearson, default) or `"wilson"` (Wilson
#'   score interval, narrower and closer to nominal coverage on average).
#' @param se0,sp0 Optional target sensitivity and specificity (single values
#'   in (0, 1)). Each gives a one-sided exact binomial test of
#'   \eqn{H_0: Se \le se_0} (or \eqn{Sp \le sp_0}) against the target being
#'   exceeded, stored in `$alternative_tests$targets` and shown by `print()`
#'   (a "Target tests" block), `summary()` (one line per target) and
#'   `report()` (a closing sentence). With both targets the table adds Holm
#'   adjusted p-values (`p.adj`). Default `NULL` (no target test).
#' @param primary `"accuracy"` (default) keeps the accuracy test as the
#'   primary result; `"targets"` (needs `se0` and/or `sp0`) makes the target
#'   test(s) the primary result: one row per target in `$primary_test`, with
#'   the Holm-adjusted p-value in `p.value` (and the raw one in
#'   `p.unadjusted`) when both targets are given, sensitivity and/or
#'   specificity with their CIs as the effect size, and the accuracy test
#'   moved to `$alternative_tests$accuracy`.
#' @return A `testflow` object with class `testflow_diagnostic`. The object
#' is a list containing the cleaned data, categorical descriptives, the
#' accuracy-vs-no-information-rate test as the primary result with null
#' hypothesis, a table of sensitivity/specificity/predictive values/
#' likelihood ratios with confidence intervals, the confusion matrix,
#' accuracy as the effect size, optional `ggplot`, original call, and report
#' text.
#' @details
#' With true positives \eqn{TP}, false positives \eqn{FP}, false negatives
#' \eqn{FN}, and true negatives \eqn{TN}:
#' \deqn{Sensitivity = \frac{TP}{TP+FN}, \qquad Specificity = \frac{TN}{TN+FP}}
#' \deqn{PPV = \frac{TP}{TP+FP}, \qquad NPV = \frac{TN}{TN+FN}}
#' \deqn{LR^+ = \frac{Sensitivity}{1-Specificity}, \qquad
#' LR^- = \frac{1-Sensitivity}{Specificity}}
#'
#' Sensitivity, specificity, PPV, NPV, and accuracy each get an exact
#' (Clopper-Pearson) confidence interval by default, or a Wilson score
#' interval with `ci = "wilson"`:
#' \deqn{\frac{\hat p + z^2/(2m) \pm z\sqrt{\hat p(1-\hat p)/m + z^2/(4m^2)}}{1 + z^2/m}} Likelihood ratios get the
#' closed-form log-scale interval of Simel, Samsa & Matchar (1991):
#' \deqn{SE[\log LR^+] = \sqrt{\frac1{TP}-\frac1{TP+FN}+\frac1{FP}-\frac1{FP+TN}}}
#'
#' The primary test compares overall accuracy to the no-information rate
#' (the larger of the two reference-class proportions) via a one-sided exact
#' binomial test, following the same convention as `caret::confusionMatrix()`:
#' the statistic is the number of correct classifications (out of
#' `$primary_test$trials`), the p-value is one-sided (accuracy greater than
#' the no-information rate) and the interval is the two-sided
#' \eqn{1-\alpha} interval for accuracy (the same as in the diagnostic table).
#'
#' With `se0` and/or `sp0`, the target tests use the cases (for sensitivity)
#' or the non-cases (for specificity) only:
#' \eqn{P(X \ge TP \mid X \sim Bin(TP + FN, se_0))} and
#' \eqn{P(X \ge TN \mid X \sim Bin(TN + FP, sp_0))}. They answer the usual
#' design question of a diagnostic study, whether the test reaches the
#' minimum acceptable sensitivity or specificity. When both are tested, the
#' Holm step-down adjustment over the two one-sided p-values keeps the
#' familywise error rate at \eqn{\alpha}: the smaller p is multiplied by 2,
#' the larger is kept, each capped at 1 and at the adjusted value before it
#' (`stats::p.adjust(method = "holm")`).
#' @references
#' Simel DL, Samsa GP, Matchar DB. Likelihood ratios with confidence:
#' sample size estimation for diagnostic test studies. *Journal of Clinical
#' Epidemiology*. 1991;44(8):763-770.
#'
#' Brown LD, Cai TT, DasGupta A. Interval estimation for a binomial
#' proportion. *Statistical Science*. 2001;16(2):101-133.
#'
#' Altman DG, Bland JM. Diagnostic tests 1: sensitivity and specificity.
#' *BMJ*. 1994;308(6943):1552.
#' @export
testdiagnostic <- function(data, test, reference, alpha = 0.05, plot = TRUE, na.rm = TRUE, ci = c("exact", "wilson"),
                           se0 = NULL, sp0 = NULL, primary = c("accuracy", "targets")) {
  ci <- match.arg(ci); primary <- match.arg(primary)
  if (primary == "targets" && is.null(se0) && is.null(sp0))
    stop("`primary = \"targets\"` needs `se0` and/or `sp0`.", call. = FALSE)
  test_nm <- rlang::as_name(rlang::ensym(test))
  reference_nm <- rlang::as_name(rlang::ensym(reference))
  df <- drop_missing(data, c(test_nm, reference_nm), na.rm = na.rm)

  test_levels <- assert_two_groups(df, test_nm)
  reference_levels <- assert_two_groups(df, reference_nm)
  df[[test_nm]] <- factor(df[[test_nm]], levels = test_levels)
  df[[reference_nm]] <- factor(df[[reference_nm]], levels = reference_levels)

  tab <- table(test = df[[test_nm]], reference = df[[reference_nm]])
  tn <- unname(tab[1, 1]); fp <- unname(tab[2, 1]); fn <- unname(tab[1, 2]); tp <- unname(tab[2, 2])
  n <- tp + fp + fn + tn

  sensitivity <- tp / (tp + fn)
  specificity <- tn / (tn + fp)
  ppv <- tp / (tp + fp)
  npv <- tn / (tn + fn)
  accuracy <- (tp + tn) / n
  lr_pos <- sensitivity / (1 - specificity)
  lr_neg <- (1 - sensitivity) / specificity

  exact_ci <- function(x, m) {
    if (m == 0) return(c(NA_real_, NA_real_))
    if (identical(ci, "wilson")) return(wilson_ci(x, m, alpha))
    as.numeric(stats::binom.test(x, m, conf.level = 1 - alpha)$conf.int)
  }
  sens_ci <- exact_ci(tp, tp + fn)
  spec_ci <- exact_ci(tn, tn + fp)
  ppv_ci <- exact_ci(tp, tp + fp)
  npv_ci <- exact_ci(tn, tn + fn)
  acc_ci <- exact_ci(tp + tn, n)

  z <- stats::qnorm(1 - alpha / 2)
  se_log_lrp <- sqrt(1 / tp - 1 / (tp + fn) + 1 / fp - 1 / (fp + tn))
  lrp_ci <- exp(log(lr_pos) + c(-1, 1) * z * se_log_lrp)
  se_log_lrn <- sqrt(1 / fn - 1 / (tp + fn) + 1 / tn - 1 / (fp + tn))
  lrn_ci <- exp(log(lr_neg) + c(-1, 1) * z * se_log_lrn)

  diagnostic_table <- .bt(
    metric = c("Sensitivity", "Specificity", "Positive predictive value", "Negative predictive value", "Accuracy", "Positive likelihood ratio", "Negative likelihood ratio"),
    estimate = c(sensitivity, specificity, ppv, npv, accuracy, lr_pos, lr_neg),
    conf.low = c(sens_ci[1], spec_ci[1], ppv_ci[1], npv_ci[1], acc_ci[1], lrp_ci[1], lrn_ci[1]),
    conf.high = c(sens_ci[2], spec_ci[2], ppv_ci[2], npv_ci[2], acc_ci[2], lrp_ci[2], lrn_ci[2])
  )

  nir <- max((tp + fn) / n, (fp + tn) / n)
  acc_test <- stats::binom.test(tp + tn, n, p = nir, alternative = "greater")
  # Number correct as the statistic, one-sided p, and the two-sided accuracy interval of the table (as caret).
  acc <- .bt(method = "Accuracy vs. no-information rate (one-sided exact binomial test, statistic = number correct)",
                 statistic = tp + tn, statistic.label = "number correct", trials = n, estimate = accuracy, nir = nir,
                 p.value = acc_test$p.value,
                 conf.low = acc_ci[1], conf.high = acc_ci[2], alternative = "greater")
  h0 <- paste0("H0: accuracy does not exceed the no-information rate (", format_stat(nir), ").")
  tg <- list(Sensitivity = c(se0, tp, tp + fn), Specificity = c(sp0, tn, tn + fp))
  tg <- tg[lengths(tg) == 3]
  targets <- if (length(tg)) .map_dfr(names(tg), function(m) {
    v <- tg[[m]]; b <- stats::binom.test(v[2], v[3], p = v[1], alternative = "greater")
    .bt(metric = m, estimate = v[2] / v[3], target = v[1], successes = as.integer(v[2]), trials = as.integer(v[3]), p.value = b$p.value,
        conf.low = exact_ci(v[2], v[3])[1], conf.high = exact_ci(v[2], v[3])[2])
  })
  if (NROW(targets) == 2) { targets$p.adj <- stats::p.adjust(targets$p.value, "holm"); targets$p.adjust.method <- "holm" }
  effect <- .bt(name = "Accuracy", estimate = accuracy, magnitude = NA_character_)
  acc <- add_null_hypothesis(acc, h0); first <- acc; rec <- "Diagnostic accuracy (2x2 table): exact binomial test of the number correct vs the no-information rate, one-sided"
  sub <- paste0("Accuracy ", round(100 * accuracy, 1), "% vs no-information rate ", round(100 * nir, 1), "%, ",
                pstr(acc_test$p.value))
  if (primary == "targets") {
    two <- nrow(targets) == 2
    first <- add_null_hypothesis(.bt(
      method = paste0(targets$metric, " vs target (one-sided exact binomial", if (two) ", Holm-adjusted", ")"),
      metric = targets$metric, statistic = targets$successes,
      statistic.label = c(Sensitivity = "true positives", Specificity = "true negatives")[targets$metric],
      trials = targets$trials, estimate = targets$estimate, target = targets$target,
      p.value = targets$p.adj %||% targets$p.value,
      p.unadjusted = targets$p.value, conf.low = targets$conf.low, conf.high = targets$conf.high,
      alternative = "greater"), paste0("H0: ", tolower(targets$metric), " <= ", format_stat(targets$target), "."))
    rec <- paste0("Target ", paste(tolower(targets$metric), collapse = " and "), ": one-sided exact binomial test",
                  if (two) "s, Holm-adjusted")
    effect <- .bt(name = targets$metric, estimate = targets$estimate, magnitude = NA_character_,
                  conf.low = targets$conf.low, conf.high = targets$conf.high)
    sub <- paste0(targets$metric, " ", round(100 * targets$estimate, 1), "% vs target ", round(100 * targets$target, 1),
                  "%, ", if (two) "Holm-adjusted ", vapply(first$p.value, pstr, ""), collapse = "\n")
  }

  plt <- if (plot) {
    pd <- diagnostic_table[1:5, ]; pd$metric <- factor(pd$metric, rev(pd$metric))
    pd$key <- pd$metric %in% c("Sensitivity", "Specificity")
    p <- ggplot2::ggplot(pd, ggplot2::aes(x = .data$estimate, y = .data$metric, colour = .data$key)) +
      ggplot2::geom_pointrange(ggplot2::aes(xmin = .data$conf.low, xmax = .data$conf.high)) +
      ggplot2::geom_text(ggplot2::aes(label = paste0(round(100 * .data$estimate), "%")), vjust = -0.9, size = 3,
                         show.legend = FALSE) +
      ggplot2::scale_colour_manual(values = c(`TRUE` = TFCOL[["a1"]], `FALSE` = TFCOL[["ink"]]), guide = "none") +
      ggplot2::scale_x_continuous(limits = c(0, 1), labels = function(x) paste0(100 * x, "%")) +
      ggplot2::labs(subtitle = sub,
                    caption = paste0(100 * (1 - alpha), "% CIs. TP ", tp, ", FP ", fp, ", FN ", fn, ", TN ", tn, "."),
                    x = NULL, y = NULL) +
      tftheme() + ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
    if (is.null(targets)) p else {
      # Targets as vertical ticks on their rows.
      td <- as.data.frame(targets); td$metric <- factor(td$metric, levels(pd$metric))
      p + ggplot2::geom_point(ggplot2::aes(x = .data$target, y = .data$metric), data = td, inherit.aes = FALSE,
                              shape = 124, size = 6, colour = TFCOL[["a2"]]) +
        ggplot2::labs(caption = paste0(100 * (1 - alpha), "% CIs; orange ticks: targets. TP ", tp, ", FP ", fp,
                                       ", FN ", fn, ", TN ", tn, "."))
    }
  } else NULL

  out <- new_testflow(
    "diagnostic",
    "diagnostic test accuracy",
    test_nm,
    reference_nm,
    data = df,
    descriptives = descriptives_categorical(df, c(test_nm, reference_nm)),
    assumptions = assumption_checks(check_independence_note("Test and reference results are assumed to be measured independently.")),
    recommended = list(test = rec, rationale = if (primary == "targets")
      "Prespecified minimum sensitivity and/or specificity tested against a binary gold-standard reference." else
      "Test result evaluated against a binary gold-standard reference."),
    primary_test = first,
    alternative_tests = c(list(diagnostic_table = diagnostic_table, confusion_matrix = tab),
                          if (!is.null(targets)) list(targets = targets), if (primary == "targets") list(accuracy = acc)),
    effect_size = effect,
    plot = plt,
    call = match.call(),
    subclass = "diagnostic"
  )
  # One effect size per target row (add_effect_size_result() copies only the first).
  if (primary == "targets") {
    out$primary_test$effect_size <- targets$estimate
    out$primary_test$effect_size_name <- targets$metric
  }
  tt <- if (!is.null(targets)) paste0(tolower(targets$metric), " ", round(100 * targets$estimate, 1), "% (",
                                      targets$successes, "/", targets$trials, ") vs target ",
                                      round(100 * targets$target, 1), "%, ", vapply(targets$p.value, pstr, ""),
                                      if (nrow(targets) == 2) paste0(" (Holm-adjusted ", vapply(targets$p.adj, pstr, ""),
                                                                     ")"), collapse = "; ")
  out$interpretation <- if (primary == "targets") paste0(
    "The diagnostic test accuracy workflow for ", test_nm, " tested the prespecified target", if (nrow(targets) == 2) "s",
    " with ", if (nrow(targets) == 2) "one-sided exact binomial tests and a Holm adjustment" else
      "a one-sided exact binomial test", ": ", tt, ". ",
    paste0(c(targets$metric[1], tolower(targets$metric[-1])), ifelse(first$p.value < alpha, " exceeded",
                                                                       " was not shown to exceed"), " its target",
           collapse = "; "), " at alpha = ", format(alpha), ". Accuracy ", round(100 * accuracy, 1),
    "% vs no-information rate ", round(100 * nir, 1), "%, ", pstr(acc_test$p.value), ". ",
    paste(first$null_hypothesis, collapse = " ")) else
    paste0(make_report(out, alpha), if (!is.null(targets)) paste0(" Target tests (one-sided exact binomial): ", tt, "."))
  out
}

wilson_ci <- function(x, m, alpha = 0.05) {
  z <- stats::qnorm(1 - alpha / 2)
  p <- x / m
  centre <- (p + z^2 / (2 * m)) / (1 + z^2 / m)
  half <- z * sqrt(p * (1 - p) / m + z^2 / (4 * m^2)) / (1 + z^2 / m)
  c(max(0, centre - half), min(1, centre + half))
}

#' Receiver operating characteristic (ROC) curve workflow
#'
#' @param data A data frame.
#' @param predictor Numeric predictor/biomarker column; higher values are
#'   assumed to indicate the positive class.
#' @param outcome Binary outcome column (two levels; the alphabetically
#'   second level is treated as the positive class).
#' @param alpha Significance level.
#' @param plot Logical; include a ggplot object.
#' @param na.rm Logical; remove missing values.
#' @param B Number of bootstrap resamples for a percentile CI of the
#'   Youden-optimal threshold. Default `0` (no bootstrap). When `B > 0`,
#'   cases and controls are resampled separately and
#'   `$alternative_tests$optimal_threshold` gains `threshold.conf.low`,
#'   `threshold.conf.high` and `B`.
#' @param seed Optional seed for the bootstrap.
#' @param method Standard-error method for the AUC: `"delong"` (default,
#'   DeLong, DeLong & Clarke-Pearson 1988 nonparametric structural-components
#'   variance, as in [testroccompare()]) or `"hanley"` (Hanley & McNeil 1982
#'   closed form). The default was `"hanley"` up to testflow 1.2.1.
#' @return A `testflow` object with class `testflow_roc`. The object is a
#' list containing the cleaned data, descriptive statistics by outcome
#' class, the test of AUC against 0.5 as the primary result with null
#' hypothesis, the full ROC curve and the Youden's-J-optimal threshold, AUC
#' as the effect size, optional `ggplot`, original call, and report text.
#' @details
#' The area under the ROC curve equals the probability that a randomly
#' chosen positive-class observation has a higher predictor value than a
#' randomly chosen negative-class observation, and is computed from the
#' Mann-Whitney U statistic:
#' \deqn{AUC = \frac{U}{n_1 n_0}}
#'
#' With `method = "hanley"` the standard error uses the closed-form
#' Hanley & McNeil (1982) formula, which assumes exponential-type score
#' distributions. It is NOT DeLong's method and gives numerically different
#' (usually similar) intervals. At AUC = 0.5 it equals the null variance of
#' the Wilcoxon statistic, so its z test is calibrated for identical class
#' distributions rather than for AUC = 0.5 with unequal spreads, where it
#' rejects too often; this is why DeLong is the default:
#' \deqn{SE(AUC) = \sqrt{\frac{AUC(1-AUC)+(n_1-1)(Q_1-AUC^2)+(n_0-1)(Q_2-AUC^2)}{n_1 n_0}}}
#' \deqn{Q_1 = \frac{AUC}{2-AUC}, \qquad Q_2 = \frac{2AUC^2}{1+AUC}}
#'
#' With `method = "delong"` (default) the variance is the DeLong et al. (1988)
#' nonparametric estimator \eqn{Var(AUC) = S_{10}/n_1 + S_{01}/n_0}, where
#' \eqn{S_{10}} and \eqn{S_{01}} are the sample variances of the
#' structural components \eqn{V_{10}(x_i) = n_0^{-1}\sum_j \psi(x_i, y_j)}
#' and \eqn{V_{01}(y_j) = n_1^{-1}\sum_i \psi(x_i, y_j)}, with
#' \eqn{\psi = 1} if \eqn{x > y}, \eqn{1/2} if tied, 0 otherwise. This
#' matches the SE used by `pROC::ci.auc(method = "delong")`. In both cases
#' the confidence interval is the Wald interval \eqn{AUC \pm z\,SE},
#' truncated to \eqn{[0, 1]}.
#'
#' The Youden's J statistic identifies the threshold maximizing
#' \eqn{J = Sensitivity + Specificity - 1}.
#' @references
#' Hanley JA, McNeil BJ. The meaning and use of the area under a receiver
#' operating characteristic (ROC) curve. *Radiology*. 1982;143(1):29-36.
#'
#' DeLong ER, DeLong DM, Clarke-Pearson DL. Comparing the areas under two or
#' more correlated receiver operating characteristic curves: a
#' nonparametric approach. *Biometrics*. 1988;44(3):837-845.
#'
#' Youden WJ. Index for rating diagnostic tests. *Cancer*.
#' 1950;3(1):32-35.
#'
#' Hosmer DW, Lemeshow S, Sturdivant RX. *Applied Logistic Regression* (3rd
#' ed.). Wiley; 2013. (AUC magnitude convention, p. 177.)
#' @export
testroc <- function(data, predictor, outcome, alpha = 0.05, plot = TRUE, na.rm = TRUE,
                    method = c("delong", "hanley"), B = 0, seed = NULL) {
  method <- match.arg(method)
  predictor_nm <- rlang::as_name(rlang::ensym(predictor))
  outcome_nm <- rlang::as_name(rlang::ensym(outcome))
  df <- drop_missing(data, c(predictor_nm, outcome_nm), na.rm = na.rm)

  outcome_levels <- assert_two_groups(df, outcome_nm)
  df[[outcome_nm]] <- factor(df[[outcome_nm]], levels = outcome_levels)
  pos <- df[[predictor_nm]][df[[outcome_nm]] == outcome_levels[2]]
  neg <- df[[predictor_nm]][df[[outcome_nm]] == outcome_levels[1]]
  n_pos <- length(pos); n_neg <- length(neg)

  wt <- stats::wilcox.test(pos, neg, exact = FALSE)
  auc <- unname(wt$statistic) / (n_pos * n_neg)

  if (method == "hanley") {
    q1 <- auc / (2 - auc)
    q2 <- 2 * auc^2 / (1 + auc)
    se_auc <- sqrt((auc * (1 - auc) + (n_pos - 1) * (q1 - auc^2) + (n_neg - 1) * (q2 - auc^2)) / (n_pos * n_neg))
  } else {
    if (n_pos < 2 || n_neg < 2) {
      stop("DeLong standard error needs at least two observations per outcome class.", call. = FALSE)
    }
    r_all <- rank(c(pos, neg))
    v10 <- (r_all[seq_len(n_pos)] - rank(pos)) / n_neg
    v01 <- 1 - (r_all[n_pos + seq_len(n_neg)] - rank(neg)) / n_pos
    se_auc <- sqrt(stats::var(v10) / n_pos + stats::var(v01) / n_neg)
  }
  z <- stats::qnorm(1 - alpha / 2)
  auc_ci <- pmin(pmax(auc + c(-1, 1) * z * se_auc, 0), 1)
  z_stat <- (auc - 0.5) / se_auc
  p_value <- 2 * stats::pnorm(-abs(z_stat))

  ord <- order(-df[[predictor_nm]])
  y_sorted <- df[[outcome_nm]][ord] == outcome_levels[2]
  pred_sorted <- df[[predictor_nm]][ord]
  cum_tp <- cumsum(y_sorted)
  cum_fp <- cumsum(!y_sorted)
  last_idx <- !duplicated(pred_sorted, fromLast = TRUE)
  roc_curve <- .bt(
    threshold = c(Inf, pred_sorted[last_idx]),
    sensitivity = c(0, cum_tp[last_idx] / n_pos),
    specificity = c(1, 1 - cum_fp[last_idx] / n_neg)
  )
  youden <- roc_curve$sensitivity + roc_curve$specificity - 1
  best <- which.max(youden)
  optimal <- roc_curve[best, ]
  yb <- if (B > 0) youden_boot_ci(pos, neg, B, alpha, seed)

  effect <- .bt(name = "AUC", estimate = auc, magnitude = magnitude_auc(auc))
  primary <- .bt(
    method = paste0("AUC vs. 0.5 (no discrimination), ",
                    if (method == "hanley") "Hanley-McNeil SE" else "DeLong SE"),
    statistic = z_stat,
    p.value = p_value,
    conf.low = auc_ci[1],
    conf.high = auc_ci[2]
  )
  h0 <- paste0("H0: AUC = 0.5 (", predictor_nm, " does not discriminate between levels of ", outcome_nm, ").")

  plt <- if (plot) {
    # Ties move sensitivity and 1 - specificity together, so the empirical ROC is a path, not a step.
    ggplot2::ggplot(roc_curve, ggplot2::aes(x = 1 - .data$specificity, y = .data$sensitivity)) +
      ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
      ggplot2::geom_path(colour = TFCOL[["a1"]], linewidth = 0.8) +
      ggplot2::geom_point(data = optimal, colour = TFCOL[["a2"]], size = 2.5) +
      ggplot2::annotate("text", x = 1 - optimal$specificity + 0.03, y = optimal$sensitivity - 0.03, hjust = 0, vjust = 1,
                        size = 3, label = paste0("Youden cut-off ", format_stat(optimal$threshold), "\nSe ",
                                                 round(100 * optimal$sensitivity), "%, Sp ",
                                                 round(100 * optimal$specificity), "%")) +
      ggplot2::coord_equal() +
      ggplot2::labs(subtitle = paste0("AUC = ", format_stat(auc), " (", 100 * (1 - alpha), "% CI ", format_stat(auc_ci[1]),
                                      " to ", format_stat(auc_ci[2]), "), ", pstr(p_value)),
                    x = "1 - Specificity", y = "Sensitivity") +
      tftheme()
  } else NULL

  out <- new_testflow(
    "roc",
    "ROC curve",
    predictor_nm,
    outcome_nm,
    data = df,
    descriptives = descriptives_numeric(df, predictor_nm, outcome_nm),
    assumptions = assumption_checks(check_independence_note("Higher predictor values are assumed to indicate the positive class.")),
    recommended = list(test = "ROC / AUC analysis", rationale = "Continuous predictor evaluated against a binary outcome."),
    primary_test = add_null_hypothesis(primary, h0),
    alternative_tests = list(
      roc_curve = roc_curve,
      optimal_threshold = .bt(threshold = optimal$threshold, sensitivity = optimal$sensitivity,
                              specificity = optimal$specificity, youden_j = youden[best],
                              threshold.conf.low = if (B > 0) yb[1], threshold.conf.high = if (B > 0) yb[2], B = if (B > 0) B)
    ),
    effect_size = effect,
    plot = plt,
    call = match.call(),
    subclass = "roc"
  )
  out$interpretation <- make_report(out, alpha)
  out
}

# Threshold maximising Youden's J (positive when predictor >= threshold), lowest J-maximiser first as in testroc().
youden_threshold <- function(pos, neg) {
  x <- sort(unique(c(pos, neg)), decreasing = TRUE)
  j <- vapply(x, function(t) mean(pos >= t) + mean(neg < t) - 1, numeric(1))
  x[which.max(j)]
}

youden_boot_ci <- function(pos, neg, B, alpha, seed) {
  if (!is.null(seed)) set.seed(seed)
  t <- vapply(seq_len(B), function(b) youden_threshold(sample(pos, replace = TRUE), sample(neg, replace = TRUE)), numeric(1))
  stats::quantile(t, c(alpha / 2, 1 - alpha / 2), names = FALSE)
}
