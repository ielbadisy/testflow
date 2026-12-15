#' Sample size for a multinomial goodness-of-fit test
#'
#' Number of observations for the Pearson chi-square goodness-of-fit test of
#' [testmultinomial()] to reach a target power, from the noncentral
#' chi-square distribution (Cohen 1988, ch. 7), as `pwr::pwr.chisq.test()`.
#'
#' @param w Cohen's effect size \eqn{w = \sqrt{\sum_j (p_{1j} - p_{0j})^2 / p_{0j}}}.
#'   Give `w` and `k`, or give `p1` (and optionally `p0`) and `w` is computed.
#' @param p1 Anticipated category probabilities under the alternative.
#' @param p0 Null probabilities (default `NULL`: equal, 1/k).
#' @param k Number of categories, needed when `w` is given without `p1`.
#' @param estimated Number of parameters estimated from the data to build the
#'   null probabilities (as in [testmultinomial()]); df = k - 1 - `estimated`.
#' @param alpha Type I error rate.
#' @param power Target power.
#' @param dropout Expected dropout proportion.
#' @return A `sample_size` object (print, summary, plot, report and
#'   `as_tibble()` methods); `$n` is the unrounded n and `$n_adjusted` the
#'   rounded, dropout-inflated n. `$curve_data` holds the exact power curve.
#' @details
#' With df \eqn{\nu = k - 1 - m} and critical value \eqn{c = \chi^2_{\nu, 1-\alpha}},
#' the power at total size \eqn{n} is \eqn{P(\chi^2_\nu(\lambda) > c)} with
#' noncentrality \eqn{\lambda = n w^2}; `$n` is the \eqn{n} where this equals
#' `power` (found with `uniroot()`).
#' @references
#' Cohen J. *Statistical Power Analysis for the Behavioral Sciences* (2nd ed.).
#' Erlbaum; 1988. Chapter 7.
#' @examples
#' samplesizemultinomial(w = 0.3, k = 4, power = 0.8)
#' samplesizemultinomial(p1 = c(0.4, 0.3, 0.2, 0.1))
#' @export
samplesizemultinomial <- function(w = NULL, p1 = NULL, p0 = NULL, k = NULL, estimated = 0, alpha = 0.05, power = 0.90,
                                  dropout = 0) {
  sample_size_validate_probability(alpha, "alpha"); sample_size_validate_probability(power, "power")
  sample_size_validate_dropout(dropout)
  if (!is.null(p1)) {
    k <- length(p1); p0 <- p0 %||% rep(1 / k, k)
    if (length(p0) != k || abs(sum(p1) - 1) > 1e-8 || abs(sum(p0) - 1) > 1e-8)
      stop("`p1` and `p0` must have the same length and each sum to 1.", call. = FALSE)
    w <- sqrt(sum((p1 - p0)^2 / p0))
  }
  if (is.null(w) || is.null(k) || w <= 0) stop("Give `w` > 0 and `k`, or `p1` different from `p0`.", call. = FALSE)
  df <- k - 1 - estimated
  if (df < 1) stop("`estimated` must leave at least 1 degree of freedom (k - 1 - estimated >= 1).", call. = FALSE)
  crit <- stats::qchisq(1 - alpha, df)
  pw <- function(n) stats::pchisq(crit, df, ncp = n * w^2, lower.tail = FALSE)
  n_raw <- stats::uniroot(function(n) pw(n) - power, c(1e-3, 1e8), tol = 1e-10)$root
  n_adj <- sample_size_apply_dropout(sample_size_round(n_raw), dropout)
  ng <- sample_size_curve_grid(n_adj, length.out = 60)
  null_txt <- if (is.null(p0)) "equal null probabilities" else
    paste0("null p0 = (", paste(signif(p0, 3), collapse = ", "), ")")
  sample_size_result(
    endpoint = "multinomial", design = "single sample", objective = "goodness of fit",
    method = "Noncentral chi-square", n = n_raw, n_adjusted = n_adj, n_total = n_adj,
    assumptions = sample_size_assumptions(
      paste0(k, " categories, df = ", df, if (estimated > 0) paste0(" (", estimated, " estimated)"), "."),
      if (!is.null(p1)) paste0("Alternative p1 = (", paste(signif(p1, 3), collapse = ", "), "), ", null_txt, ".")),
    report = paste0("Multinomial goodness-of-fit sample size was calculated with Cohen's w = ", format_sample_value(w),
                    ", df = ", df, ", alpha = ", format_sample_value(alpha), ", power = ", format_sample_value(power),
                    " (noncentral chi-square); required sample size = ", format_sample_count(n_adj), "."),
    plot_data = sample_size_plot_frame("Required observations", n_raw, n_adj),
    curve_data = sample_size_curve_bundle(n_adj, power, ng, vapply(ng, pw, 0), "Observations", "noncentral chi-square"))
}
