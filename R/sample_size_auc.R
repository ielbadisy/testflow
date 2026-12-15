#' Sample size for the area under the ROC curve (precision or power)
#'
#' Number of cases and controls to estimate an AUC with a given
#' confidence-interval half-width, or to test \eqn{H_0: AUC = AUC_0} against
#' an anticipated AUC, as in [testdiagnostic()] and [testroccompare()]
#' single-curve analyses.
#'
#' @param auc Anticipated AUC, in (0.5, 1).
#' @param auc0 AUC under the null hypothesis, for power planning (often
#'   `0.5`, a useless test). Give either `auc0` or `width`.
#' @param width Desired half-width of the confidence interval of the AUC,
#'   for precision planning (the interval is about `auc` +/- `width`).
#' @param ratio Number of controls (non-diseased) per case. Default `NULL`
#'   means 1 (or the ratio implied by `prevalence`).
#' @param prevalence Disease prevalence when subjects are recruited
#'   unselected (cohort or cross-sectional sampling); sets
#'   `ratio = (1 - prevalence) / prevalence` and the total to recruit.
#'   Give `ratio` or `prevalence`, not both.
#' @param variance `"hanleymcneil"` (default), the Hanley and McNeil (1982)
#'   variance, or `"binormal"`, the Obuchowski (1998) binormal variance used
#'   by `pROC::power.roc.test()`.
#' @param alpha Type I error rate (two-sided CI coverage is `1 - alpha`).
#' @param power Target power (power planning only).
#' @param alternative `"two.sided"` (default) or `"one.sided"` (power planning).
#' @param dropout Expected proportion of subjects without a usable result.
#' @return A `sample_size` object (print, summary, plot, report and
#'   `as.data.frame()` methods); `$n` is the unrounded number of cases,
#'   `$n_per_group` the rounded, dropout-inflated cases and controls (with
#'   `prevalence`, the expected numbers among the recruited) and `$n_total`
#'   the number to recruit.
#' @details
#' With \eqn{n_1} cases, \eqn{n_0 = r n_1} controls,
#' \eqn{Q_1 = A/(2-A)} and \eqn{Q_2 = 2A^2/(1+A)}, the Hanley-McNeil variance is
#' \deqn{V_{HM}(A) = \frac{A(1-A) + (n_1-1)(Q_1-A^2) + (n_0-1)(Q_2-A^2)}{n_1 n_0}.}
#' The binormal variance (Obuchowski 1998, equal variances) is
#' \eqn{V_{BN}(A) = 0.0099 e^{-a^2/2} \{(5a^2 + 8) + (a^2 + 8)/r\} / n_1},
#' with \eqn{a = \sqrt{2}\,\Phi^{-1}(A)}.
#'
#' Precision: \eqn{n_1} solves \eqn{z_{1-\alpha/2}\sqrt{V(A)} = w}.
#'
#' Power: \eqn{n_1} solves
#' \eqn{z_{1-\alpha/2}\sqrt{V(A_0)} + z_{1-\beta}\sqrt{V(A_1)} = |A_1 - A_0|}
#' (Obuchowski 1998), with \eqn{z_{1-\alpha}} for a one-sided test. With
#' `variance = "binormal"` and `auc0 = 0.5`, the number of cases is that of
#' `pROC::power.roc.test(auc =, kappa = ratio)`.
#'
#' With `prevalence` \eqn{\pi}, the total to recruit is \eqn{n_1 / \pi},
#' inflated for dropout.
#' @references
#' Hanley JA, McNeil BJ. The meaning and use of the area under a receiver
#' operating characteristic (ROC) curve. *Radiology*. 1982;143(1):29-36.
#'
#' Obuchowski NA. Sample size calculations in studies of test accuracy.
#' *Statistical Methods in Medical Research*. 1998;7(4):371-392.
#' @examples
#' samplesizeauc(auc = 0.8, width = 0.05)
#' samplesizeauc(auc = 0.75, auc0 = 0.5, ratio = 2, power = 0.9)
#' samplesizeauc(auc = 0.8, auc0 = 0.7, prevalence = 0.2)
#' @export
samplesizeauc <- function(auc, auc0 = NULL, width = NULL, ratio = NULL, prevalence = NULL,
                          variance = c("hanleymcneil", "binormal"), alpha = 0.05, power = 0.80,
                          alternative = c("two.sided", "one.sided"), dropout = 0) {
  variance <- match.arg(variance); alternative <- match.arg(alternative)
  sample_size_validate_probability(alpha, "alpha"); sample_size_validate_dropout(dropout)
  chk <- function(a, nm) if (length(a) != 1 || !is.numeric(a) || a <= 0.5 || a >= 1)
    stop("`", nm, "` must lie in (0.5, 1).", call. = FALSE)
  chk(auc, "auc")
  if (is.null(width) == is.null(auc0)) stop("Give either `width` (precision) or `auc0` (power).", call. = FALSE)
  if (!is.null(prevalence) && !is.null(ratio)) stop("Give `ratio` or `prevalence`, not both.", call. = FALSE)
  if (!is.null(prevalence)) sample_size_validate_probability(prevalence, "prevalence")
  r <- if (is.null(prevalence)) ratio %||% 1 else (1 - prevalence) / prevalence
  sample_size_validate_positive(r, "ratio")
  se <- function(a, n1) sqrt(aucvar(a, n1, r, variance))
  if (!is.null(width)) {
    sample_size_validate_positive(width, "width"); power <- NULL
    za <- stats::qnorm(1 - alpha / 2)
    n_raw <- stats::uniroot(function(n) za * se(auc, n) - width, c(1 + 1e-6, 1e8), tol = 1e-10)$root
    obj <- "precision"; pw <- NULL
  } else {
    sample_size_validate_probability(power, "power")
    if (length(auc0) != 1 || auc0 < 0.5 || auc0 >= 1) stop("`auc0` must lie in [0.5, 1).", call. = FALSE)
    if (auc == auc0) stop("`auc` and `auc0` must differ.", call. = FALSE)
    za <- stats::qnorm(1 - if (alternative == "two.sided") alpha / 2 else alpha); d <- abs(auc - auc0)
    n_raw <- stats::uniroot(function(n) za * se(auc0, n) + stats::qnorm(power) * se(auc, n) - d, c(1 + 1e-6, 1e8),
                            tol = 1e-10)$root
    obj <- "hypothesis test"
    pw <- function(n1) stats::pnorm((d - za * se(auc0, pmax(n1, 1 + 1e-6))) / se(auc, pmax(n1, 1 + 1e-6)))
  }
  if (is.null(prevalence)) {
    grp <- c(cases = sample_size_apply_dropout(sample_size_round(n_raw), dropout),
             controls = sample_size_apply_dropout(sample_size_round(r * n_raw), dropout))
    tot <- sum(grp); share <- 1 / (1 + r)
  } else {
    # Recruit enough for the rounded cases; the split is the expected one.
    tot <- sample_size_apply_dropout(sample_size_round(sample_size_round(n_raw) / prevalence), dropout)
    grp <- c(cases = as.integer(round(tot * prevalence)), controls = 0L); grp[["controls"]] <- tot - grp[["cases"]]
    share <- prevalence
  }
  vlab <- c(hanleymcneil = "Hanley-McNeil", binormal = "binormal (Obuchowski)")[[variance]]
  smp <- if (is.null(prevalence)) paste0(format_sample_value(r), " controls per case") else
    paste0("unselected sampling with prevalence ", format_sample_value(prevalence))
  what <- if (is.null(width)) paste0("AUC = ", format_sample_value(auc), " against AUC0 = ", format_sample_value(auc0),
                                     ", alpha = ", format_sample_value(alpha), " (", alternative, "), power = ",
                                     format_sample_value(power)) else
    paste0("AUC = ", format_sample_value(auc), ", half-width = ", format_sample_value(width), ", confidence level = ",
           format_sample_value(1 - alpha))
  ng <- sample_size_curve_grid(tot, length.out = 60)
  sample_size_result(
    endpoint = "diagnostic accuracy (AUC)", design = "cases and controls", objective = obj,
    method = paste0(if (is.null(width)) "z test of the AUC, " else "Wald interval, ", vlab, " variance"),
    n = if (is.null(pw)) n_raw else structure(n_raw, powerfun = function(N) pw(N * share)),
    n_adjusted = grp[["cases"]], n_per_group = grp, n_total = tot,
    assumptions = sample_size_assumptions(paste0("Cases and controls: ", smp, "."),
                                          paste0("Variance of the empirical AUC: ", vlab, ".")),
    report = paste0("AUC sample size was calculated with ", what, ", ", smp, " and the ", vlab,
                    " variance; required ", format_sample_count(grp[["cases"]]), " cases and ",
                    format_sample_count(grp[["controls"]]), " controls", if (!is.null(prevalence)) " (expected)",
                    ", ", format_sample_count(tot), " subjects in total."),
    plot_data = sample_size_plot_frame(names(grp), c(n_raw, r * n_raw), grp),
    curve_data = if (!is.null(pw)) sample_size_curve_bundle(tot, power, ng, pw(ng * (1 - dropout) * share),
                                                            "Total sample size", "auc"))
}

# Variance of the empirical AUC with n1 cases and r * n1 controls.
aucvar <- function(a, n1, r, variance) {
  if (variance == "binormal") {
    b <- sqrt(2) * stats::qnorm(a)
    return(0.0099 * exp(-b^2 / 2) * ((5 * b^2 + 8) + (b^2 + 8) / r) / n1)
  }
  q1 <- a / (2 - a); q2 <- 2 * a^2 / (1 + a); n0 <- r * n1
  (a * (1 - a) + (n1 - 1) * (q1 - a^2) + (n0 - 1) * (q2 - a^2)) / (n1 * n0)
}
