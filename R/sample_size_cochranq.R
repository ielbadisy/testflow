#' Sample size for Cochran's Q test
#'
#' Number of subjects for Cochran's Q test of equal proportions over `k`
#' binary repeated measures (as in [testrepeatedcategorical()]), from a
#' noncentral chi-square approximation.
#'
#' @param p Expected proportions of the event at each of the `k` measures
#'   (names used as labels).
#' @param correlation Common correlation (phi) between any two measures.
#'   Give either `correlation` or `discordance`.
#' @param discordance Mean probability, over the pairs of measures, that a
#'   subject's two responses differ.
#' @param alpha Type I error rate.
#' @param power Target power.
#' @param dropout Expected dropout proportion.
#' @return A `sample_size` object (print, summary, plot, report and
#'   `as.data.frame()` methods); `$n` is the unrounded number of subjects
#'   and `$n_adjusted` (= `$n_total`) the rounded, dropout-inflated number.
#' @details
#' Cochran's Q is \eqn{Q = k(k-1) n^2 \sum_j (\hat p_j - \bar p)^2 / \sum_i R_i(k - R_i)},
#' with \eqn{R_i} the number of events of subject \eqn{i}. Since
#' \eqn{E[R(k - R)] = \sum_{j \ne l} P(X_j = 1, X_l = 0) = \binom{k}{2} d},
#' with \eqn{d} the mean pairwise discordance, Q is approximated by a
#' noncentral chi-square on \eqn{k - 1} df with noncentrality
#' \deqn{\lambda = \frac{2 n \sum_j (p_j - \bar p)^2}{d}}
#' and `$n` is the \eqn{n} where \eqn{P(\chi^2_{k-1}(\lambda) > \chi^2_{k-1,1-\alpha})}
#' equals `power`. With a common correlation \eqn{\rho}, the pairwise
#' discordance is \eqn{d_{jl} = p_j + p_l - 2(p_j p_l + \rho\sqrt{p_j(1-p_j)p_l(1-p_l)})}.
#' For \eqn{k = 2}, \eqn{\lambda = n (p_1 - p_2)^2 / d}, the McNemar
#' noncentrality given the discordant-pair proportion.
#'
#' The approximation keeps the null variance of Q; simulations against the
#' rejection rate of [testrepeatedcategorical()] give an empirical power
#' within about two percentage points of the target for moderate effects.
#' @references
#' Cochran WG. The comparison of percentages in matched samples.
#' *Biometrika*. 1950;37(3/4):256-266.
#' @examples
#' samplesizecochranq(p = c(0.3, 0.4, 0.5), correlation = 0.3)
#' samplesizecochranq(p = c(t1 = 0.2, t2 = 0.3, t3 = 0.35, t4 = 0.4), discordance = 0.35, power = 0.9)
#' @export
samplesizecochranq <- function(p, correlation = NULL, discordance = NULL, alpha = 0.05, power = 0.80, dropout = 0) {
  sample_size_validate_probability(alpha, "alpha"); sample_size_validate_probability(power, "power")
  sample_size_validate_dropout(dropout)
  k <- length(p)
  if (k < 2 || any(p <= 0 | p >= 1)) stop("`p` needs at least 2 proportions in (0, 1).", call. = FALSE)
  if (is.null(correlation) == is.null(discordance)) stop("Give either `correlation` or `discordance`.", call. = FALSE)
  pr <- utils::combn(k, 2)
  if (!is.null(correlation)) {
    a <- p[pr[1, ]]; b <- p[pr[2, ]]; p11 <- a * b + correlation * sqrt(a * (1 - a) * b * (1 - b))
    if (any(p11 < pmax(0, a + b - 1) - 1e-12 | p11 > pmin(a, b) + 1e-12))
      stop("`correlation` is not attainable with these proportions.", call. = FALSE)
  }
  # Local copy: overwriting `discordance` would leave both inputs set for plot(vary = ).
  d <- if (is.null(correlation)) discordance else mean(a + b - 2 * p11)
  if (d <= 0 || d > 1) stop("`discordance` must be in (0, 1].", call. = FALSE)
  s <- 2 * sum((p - mean(p))^2) / d
  if (s <= 0) stop("The proportions in `p` must differ.", call. = FALSE)
  crit <- stats::qchisq(1 - alpha, k - 1)
  pw <- function(n) stats::pchisq(crit, k - 1, ncp = n * s, lower.tail = FALSE)
  n_raw <- stats::uniroot(function(n) pw(n) - power, c(1e-3, 1e8), tol = 1e-10)$root
  n_adj <- sample_size_apply_dropout(sample_size_round(n_raw), dropout)
  ng <- sample_size_curve_grid(n_adj, length.out = 60)
  lab <- if (!is.null(names(p))) paste0(names(p), " = ", format_sample_value(unname(p)), collapse = ", ") else
    paste(format_sample_value(p), collapse = ", ")
  sample_size_result(
    endpoint = "binary", design = paste(k, "repeated measures"), objective = "equal proportions",
    method = "Cochran's Q (noncentral chi-square)", n = structure(n_raw, powerfun = pw), n_adjusted = n_adj,
    n_total = n_adj,
    assumptions = sample_size_assumptions(
      paste0("Expected proportions ", lab, "."),
      paste0("Mean pairwise discordance = ", format_sample_value(d),
             if (!is.null(correlation)) paste0(" (from a common correlation of ", format_sample_value(correlation), ")"),
             ".")),
    report = paste0("Cochran's Q sample size was calculated for ", k, " repeated binary measures with proportions ",
                    lab, ", mean pairwise discordance = ", format_sample_value(d), ", alpha = ",
                    format_sample_value(alpha), ", power = ", format_sample_value(power),
                    " (noncentral chi-square); required subjects = ", format_sample_count(n_adj), "."),
    plot_data = sample_size_plot_frame("Required subjects", n_raw, n_adj),
    curve_data = sample_size_curve_bundle(n_adj, power, ng, pw(ng * (1 - dropout)), "Subjects", "noncentral chi-square"))
}
