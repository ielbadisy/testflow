#' Sample size for one-way ANOVA
#'
#' Number of subjects per group for the one-way ANOVA F test comparing the
#' means of `k` independent groups of equal size, from the noncentral F
#' distribution (Cohen 1988, ch. 8), as `pwr::pwr.anova.test()` and
#' `stats::power.anova.test()`.
#'
#' @param f Cohen's effect size \eqn{f = \sigma_m / \sigma}, the standard
#'   deviation of the group means (divisor `k`) over the common within-group
#'   SD. Give `f` and `k`, or give `means` and `sd`.
#' @param means Anticipated group means (length `k`, names used as group labels).
#' @param sd Common within-group standard deviation (with `means`).
#' @param k Number of groups, needed when `f` is given without `means`.
#' @param alpha Type I error rate.
#' @param power Target power.
#' @param dropout Expected dropout proportion.
#' @return A `sample_size` object (print, summary, plot, report and
#'   `as.data.frame()` methods); `$n` is the unrounded size per group,
#'   `$n_per_group` the rounded, dropout-inflated size of each group and
#'   `$n_total` their sum. `$curve_data` holds the exact power curve.
#' @details
#' With \eqn{n} subjects per group, the F statistic has \eqn{k - 1} and
#' \eqn{k(n - 1)} degrees of freedom and noncentrality
#' \eqn{\lambda = k n f^2}. The power is
#' \eqn{P(F_{k-1, k(n-1)}(\lambda) > F_{k-1, k(n-1), 1-\alpha})}; `$n` is the
#' \eqn{n} where it equals `power` (found with `uniroot()`). From means
#' \eqn{\mu_j} and SD \eqn{\sigma},
#' \eqn{f = \sqrt{\sum_j (\mu_j - \bar\mu)^2 / k} / \sigma}. Cohen's
#' benchmarks are 0.10 (small), 0.25 (medium) and 0.40 (large).
#'
#' The formula assumes equal variances. When the group SDs are expected to
#' differ, [testgroups()] uses the Welch ANOVA; its power is close to this
#' one when the groups have equal sizes, but planning with the largest
#' anticipated SD is the safer choice.
#' @references
#' Cohen J. *Statistical Power Analysis for the Behavioral Sciences* (2nd ed.).
#' Erlbaum; 1988. Chapter 8.
#' @examples
#' samplesizeanova(f = 0.25, k = 3, power = 0.8)
#' samplesizeanova(means = c(A = 10, B = 12, C = 15), sd = 6)
#' @export
samplesizeanova <- function(f = NULL, means = NULL, sd = NULL, k = NULL, alpha = 0.05, power = 0.80, dropout = 0) {
  sample_size_validate_probability(alpha, "alpha"); sample_size_validate_probability(power, "power")
  sample_size_validate_dropout(dropout)
  # Inputs are kept unchanged (local ff, kk) so that plot(vary = ) reruns the design as called.
  ff <- f; kk <- k
  if (!is.null(means)) {
    if (is.null(sd)) stop("Give `sd` with `means`.", call. = FALSE)
    sample_size_validate_positive(sd, "sd"); kk <- length(means)
    ff <- sqrt(mean((means - mean(means))^2)) / sd
  }
  if (is.null(ff) || is.null(kk) || ff <= 0 || kk < 2)
    stop("Give `f` > 0 and `k` >= 2, or distinct `means` and `sd`.", call. = FALSE)
  lab <- if (!is.null(names(means)) && all(nzchar(names(means)))) names(means) else LETTERS[seq_len(kk)]
  pw <- function(n) {
    n <- pmax(n, 1 + 1e-6)
    stats::pf(stats::qf(1 - alpha, kk - 1, kk * (n - 1)), kk - 1, kk * (n - 1), ncp = kk * n * ff^2, lower.tail = FALSE)
  }
  n_raw <- stats::uniroot(function(n) pw(n) - power, c(1 + 1e-6, 1e7), tol = 1e-10)$root
  n_adj <- sample_size_apply_dropout(sample_size_round(n_raw), dropout)
  ng <- sample_size_curve_grid(kk * n_adj, n_min = 2 * kk, length.out = 60)
  sample_size_result(
    endpoint = "continuous", design = paste(kk, "independent groups"), objective = "superiority",
    method = "One-way ANOVA F test (noncentral F)", n = structure(n_raw, powerfun = function(N) pw(N / kk)),
    n_adjusted = n_adj, n_per_group = stats::setNames(rep(n_adj, kk), lab), n_total = kk * n_adj,
    assumptions = sample_size_assumptions(
      paste0(kk, " groups of equal size, normal outcome with a common SD; Cohen's f = ", format_sample_value(ff), "."),
      if (!is.null(means)) paste0("Group means ", paste(format_sample_value(means), collapse = ", "), ", SD = ",
                                  format_sample_value(sd), ".")),
    report = paste0("One-way ANOVA sample size was calculated for ", kk, " groups with Cohen's f = ",
                    format_sample_value(ff), ", alpha = ", format_sample_value(alpha), ", power = ",
                    format_sample_value(power), " (noncentral F); required sample size = ", format_sample_count(n_adj),
                    " per group, ", format_sample_count(kk * n_adj), " in total."),
    plot_data = sample_size_plot_frame(lab, rep(n_raw, kk), rep(n_adj, kk)),
    curve_data = sample_size_curve_bundle(kk * n_adj, power, ng, pw(ng * (1 - dropout) / kk), "Total sample size",
                                          "noncentral F"))
}
