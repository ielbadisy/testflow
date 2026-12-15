#' Sample size for Cohen's kappa (precision or power)
#'
#' @param kappa Anticipated kappa.
#' @param kappa0 Kappa under the null hypothesis, for power planning (for
#'   example `0.4` to show that agreement is better than moderate).
#' @param width Desired confidence-interval half-width for kappa, for
#'   precision planning (the interval is kappa +/- `width`). Give either
#'   `width` or `kappa0`.
#' @param props Anticipated marginal category proportions, common to both
#'   raters (summing to 1). A single value `p` means two categories with
#'   proportions `c(1 - p, p)`. Default `0.5`.
#' @param weights `"unweighted"` (default, Cohen's kappa), `"linear"` or
#'   `"quadratic"` (weighted kappa for ordered categories, in the order of
#'   `props`; the weights of `vcd::Kappa()` `"Equal-Spacing"` and
#'   `"Fleiss-Cohen"`). With two categories all three are the same.
#' @param alpha Type I error rate (two-sided CI coverage is `1 - alpha`).
#' @param power Target power (power planning only).
#' @param alternative `"two.sided"` (default) or `"one.sided"` (power planning).
#' @param method `"asymptotic"` (default, any number of categories) uses the
#'   large-sample variance of kappa; `"goodness-of-fit"` (two categories,
#'   power planning only) is the Donner & Eliasziw (1992) chi-square method
#'   of `kappaSize::PowerBinary()`.
#' @param dropout Expected dropout proportion.
#' @return A `sample_size` object (print, summary, plot and [report()]
#'   methods); `$n` is the unrounded number of subjects rated by both raters
#'   and `$n_adjusted` (= `$n_total`) the rounded, dropout-inflated number.
#' @details
#' Ratings follow the common-margin model: with category proportions
#' \eqn{\pi_i}, the two raters' joint distribution is
#' \eqn{p_{ij} = (1-\kappa)\pi_i\pi_j + \kappa\pi_i[i=j]}, so that its kappa is
#' \eqn{\kappa}. The large-sample variance \eqn{V(\kappa)/n} of
#' \eqn{\hat\kappa} is that of Fleiss, Cohen & Everitt (1969) evaluated on this
#' table (the variance used for the interval in [testagreement()]).
#'
#' Weighted kappa: with agreement weights \eqn{w_{ij}} (\eqn{w_{ii} = 1};
#' linear \eqn{1 - |i-j|/(c-1)}, quadratic \eqn{1 - (i-j)^2/(c-1)^2}),
#' \eqn{p_e = \sum w_{ij}\pi_i\pi_j}, \eqn{\bar w_{i.} = \sum_j \pi_j w_{ij}} and
#' \eqn{\bar w_{.j} = \sum_i \pi_i w_{ij}}, the same table has weighted kappa
#' \eqn{\kappa} and
#' \deqn{V(\kappa) = \frac{\sum_{ij} p_{ij}\{w_{ij} - (\bar w_{i.} + \bar w_{.j})(1-\kappa)\}^2 -
#' \{\kappa - p_e(1-\kappa)\}^2}{(1-p_e)^2}}
#' (Fleiss, Cohen & Everitt 1969; the variance of `vcd::Kappa()`), which
#' reduces to the unweighted one for \eqn{w_{ij} = [i = j]}. The model puts
#' the agreement beyond chance on the diagonal only; disagreements are
#' spread as under independence.
#'
#' Precision: \eqn{n = z_{1-\alpha/2}^2 V(\kappa) / w^2}.
#'
#' Power (asymptotic), testing \eqn{H_0: \kappa = \kappa_0}:
#' \deqn{n = \left(\frac{z_{1-\alpha/2}\sqrt{V(\kappa_0)} + z_{1-\beta}\sqrt{V(\kappa)}}{\kappa - \kappa_0}\right)^2}
#' with \eqn{z_{1-\alpha}} for a one-sided test. With \eqn{\kappa_0 = 0},
#' \eqn{V(0)} is the null variance of the z test in [testagreement()].
#'
#' Power (goodness of fit, two categories): with the three cell
#' probabilities \eqn{P_l(\kappa)} (both negative, discordant, both
#' positive), \eqn{n = \lambda / \sum_l (P_l(\kappa) - P_l(\kappa_0))^2 /
#' P_l(\kappa_0)}, where \eqn{\lambda} is the noncentrality giving the target
#' power to a 1-df chi-square test at level \eqn{\alpha}.
#' @references
#' Fleiss JL, Cohen J, Everitt BS. Large sample standard errors of kappa and
#' weighted kappa. *Psychological Bulletin*. 1969;72(5):323-327.
#'
#' Donner A, Eliasziw M. A goodness-of-fit approach to inference procedures
#' for the kappa statistic: confidence interval construction, significance
#' testing and sample size estimation. *Statistics in Medicine*.
#' 1992;11(11):1511-1519.
#'
#' Cantor AB. Sample-size calculations for Cohen's kappa. *Psychological
#' Methods*. 1996;1(2):150-153.
#' @examples
#' samplesizekappa(kappa = 0.7, width = 0.1, props = 0.3)
#' samplesizekappa(kappa = 0.6, kappa0 = 0.4, props = 0.3, power = 0.8)
#' samplesizekappa(kappa = 0.7, width = 0.1, props = c(0.2, 0.3, 0.3, 0.2), weights = "quadratic")
#' @export
samplesizekappa <- function(kappa, kappa0 = NULL, width = NULL, props = 0.5, weights = c("unweighted", "linear", "quadratic"),
                            alpha = 0.05, power = 0.80, alternative = c("two.sided", "one.sided"),
                            method = c("asymptotic", "goodness-of-fit"), dropout = 0) {
  alternative <- match.arg(alternative); method <- match.arg(method); weights <- match.arg(weights)
  sample_size_validate_probability(alpha, "alpha"); sample_size_validate_dropout(dropout)
  if (length(props) == 1) props <- c(1 - props, props)
  if (any(props <= 0) || abs(sum(props) - 1) > 1e-8) stop("`props` must be positive and sum to 1.", call. = FALSE)
  if (is.null(width) == is.null(kappa0)) stop("Give either `width` (precision) or `kappa0` (power).", call. = FALSE)
  kmin <- max(-props / (1 - props))
  chk <- function(k, nm) if (length(k) != 1 || k <= kmin || k >= 1)
    stop("`", nm, "` must lie in (", format_sample_value(kmin), ", 1) for these `props`.", call. = FALSE)
  chk(kappa, "kappa")
  W <- kappaweights(length(props), weights); wk <- if (weights == "unweighted") "kappa" else paste(weights, "weighted kappa")
  cats <- paste0(length(props), " categories, proportions ", paste(format_sample_value(props), collapse = ", "),
                 if (weights != "unweighted") paste0(", ", weights, " weights"))
  if (!is.null(width)) {
    sample_size_validate_positive(width, "width")
    if (method != "asymptotic") stop("Precision planning uses `method = \"asymptotic\"`.", call. = FALSE)
    power <- NULL
    n_raw <- stats::qnorm(1 - alpha / 2)^2 * kappavar(kappa, props, W) / width^2
    n_adj <- sample_size_apply_dropout(sample_size_round(n_raw), dropout)
    return(sample_size_result(
      endpoint = "agreement (kappa)", design = "two raters", objective = "precision",
      method = "Large-sample variance (Fleiss, Cohen and Everitt)", n = n_raw, n_adjusted = n_adj, n_total = n_adj,
      assumptions = sample_size_assumptions(paste0("Both raters share the marginal distribution: ", cats, "."),
                                            "Wald interval kappa +/- z SE."),
      report = paste0("Kappa precision sample size was calculated with ", wk, " = ", format_sample_value(kappa),
                      ", half-width = ", format_sample_value(width), ", ", cats, ", confidence level = ",
                      format_sample_value(1 - alpha), "; required subjects = ", format_sample_count(n_adj), "."),
      plot_data = sample_size_plot_frame("Required subjects", n_raw, n_adj)))
  }
  sample_size_validate_probability(power, "power"); chk(kappa0, "kappa0")
  if (kappa == kappa0) stop("`kappa` and `kappa0` must differ.", call. = FALSE)
  a <- if (alternative == "two.sided") alpha / 2 else alpha
  za <- stats::qnorm(1 - a); d <- abs(kappa - kappa0)
  if (method == "asymptotic") {
    v0 <- kappavar(kappa0, props, W); v1 <- kappavar(kappa, props, W)
    n_raw <- ((za * sqrt(v0) + stats::qnorm(power) * sqrt(v1)) / d)^2
    pw <- function(n) stats::pnorm((d * sqrt(n) - za * sqrt(v0)) / sqrt(v1))
    lab <- "Large-sample z test (Fleiss, Cohen and Everitt variance)"
  } else {
    if (length(props) != 2) stop("`method = \"goodness-of-fit\"` needs two categories.", call. = FALSE)
    p <- props[2]; cell <- function(r) c((1 - p)^2 + r * p * (1 - p), 2 * (1 - r) * p * (1 - p), p^2 + r * p * (1 - p))
    s <- sum((cell(kappa) - cell(kappa0))^2 / cell(kappa0)); crit <- stats::qchisq(1 - 2 * a, 1)
    pw <- function(n) stats::pchisq(crit, 1, ncp = n * s, lower.tail = FALSE)
    n_raw <- stats::uniroot(function(l) stats::pchisq(crit, 1, ncp = l, lower.tail = FALSE) - power, c(0, 1e3),
                            tol = 1e-10)$root / s
    lab <- "Goodness-of-fit chi-square (Donner and Eliasziw)"
  }
  n_adj <- sample_size_apply_dropout(sample_size_round(n_raw), dropout)
  ng <- sample_size_curve_grid(n_adj, length.out = 60)
  sample_size_result(
    endpoint = "agreement (kappa)", design = "two raters", objective = "hypothesis test", method = lab,
    n = n_raw, n_adjusted = n_adj, n_total = n_adj,
    assumptions = sample_size_assumptions(paste0("Both raters share the marginal distribution: ", cats, "."),
                                          paste0("Null kappa0 = ", format_sample_value(kappa0), ".")),
    report = paste0("Kappa sample size was calculated with ", wk, " = ", format_sample_value(kappa), " against kappa0 = ",
                    format_sample_value(kappa0), ", ", cats, ", alpha = ", format_sample_value(alpha), " (", alternative,
                    "), power = ", format_sample_value(power), "; required subjects = ", format_sample_count(n_adj), "."),
    plot_data = sample_size_plot_frame("Required subjects", n_raw, n_adj),
    curve_data = sample_size_curve_bundle(n_adj, power, ng, pw(ng * (1 - dropout)), "Subjects", "kappa"))
}

# n * Var(kappa_hat) on the common-margin table with (weighted) kappa `k`, agreement weights W
# (Fleiss, Cohen & Everitt 1969; as vcd::Kappa()).
kappavar <- function(k, props, W = diag(length(props))) {
  p <- props; pe <- sum(W * outer(p, p)); tab <- (1 - k) * outer(p, p) + k * diag(p, length(p))
  (sum(tab * (W - outer(drop(W %*% p), drop(crossprod(W, p)), "+") * (1 - k))^2) - (k - pe * (1 - k))^2) / (1 - pe)^2
}

kappaweights <- function(c, weights) {
  d <- abs(outer(seq_len(c), seq_len(c), "-")) / (c - 1)
  switch(weights, unweighted = diag(c), linear = 1 - d, quadratic = 1 - d^2)
}

#' Sample size for the intraclass correlation (precision or power)
#'
#' @param icc Anticipated intraclass correlation.
#' @param width Desired confidence-interval half-width for the ICC, for
#'   precision planning (the interval is about icc +/- `width`).
#' @param icc0 ICC under the null hypothesis, for power planning. Give either
#'   `width` or `icc0`.
#' @param raters Number of raters (or repeated measurements) per subject,
#'   at least 2.
#' @param alpha Type I error rate (two-sided CI coverage is `1 - alpha`).
#' @param power Target power (power planning only).
#' @param alternative `"two.sided"` (default) or `"one.sided"` (power planning).
#' @param dropout Expected dropout proportion.
#' @return A `sample_size` object (print, summary, plot and [report()]
#'   methods); `$n` is the unrounded number of subjects and `$n_adjusted`
#'   (= `$n_total`) the rounded, dropout-inflated number.
#' @details
#' Both formulas are for the single-measure ICC of \eqn{k} = `raters`
#' ratings per subject under the one-way model; they are close for the
#' two-way forms when raters differ little.
#'
#' Precision (Bonett 2002), with half-width \eqn{w}:
#' \deqn{n = 1 + \frac{2 z_{1-\alpha/2}^2 (1-\rho)^2 (1 + (k-1)\rho)^2}{k(k-1) w^2}}
#'
#' Power (Walter, Eliasziw & Donner 1998), testing \eqn{H_0: \rho = \rho_0}
#' with the F test:
#' \deqn{n = 1 + \frac{2 k (z_{1-\alpha/2} + z_{1-\beta})^2}{(k-1) \ln(C)^2},
#' \qquad C = \frac{(1 + (k-1)\rho)/(1-\rho)}{(1 + (k-1)\rho_0)/(1-\rho_0)}}
#' with \eqn{z_{1-\alpha}} for a one-sided test; this is the formula of
#' `ICC.Sample.Size::calculateIccSampleSize()`.
#' @references
#' Bonett DG. Sample size requirements for estimating intraclass
#' correlations with desired precision. *Statistics in Medicine*.
#' 2002;21(9):1331-1335.
#'
#' Walter SD, Eliasziw M, Donner A. Sample size and optimal designs for
#' reliability studies. *Statistics in Medicine*. 1998;17(1):101-110.
#' @examples
#' samplesizeicc(icc = 0.8, width = 0.1, raters = 2)
#' samplesizeicc(icc = 0.8, icc0 = 0.6, raters = 2, power = 0.8)
#' @export
samplesizeicc <- function(icc, width = NULL, icc0 = NULL, raters = 2, alpha = 0.05, power = 0.80,
                          alternative = c("two.sided", "one.sided"), dropout = 0) {
  alternative <- match.arg(alternative)
  sample_size_validate_probability(alpha, "alpha"); sample_size_validate_dropout(dropout)
  sample_size_validate_probability(icc, "icc")
  if (length(raters) != 1 || raters < 2 || raters != round(raters)) stop("`raters` must be a whole number >= 2.", call. = FALSE)
  if (is.null(width) == is.null(icc0)) stop("Give either `width` (precision) or `icc0` (power).", call. = FALSE)
  k <- raters
  if (!is.null(width)) {
    sample_size_validate_positive(width, "width")
    power <- NULL
    n_raw <- 1 + 2 * stats::qnorm(1 - alpha / 2)^2 * (1 - icc)^2 * (1 + (k - 1) * icc)^2 / (k * (k - 1) * width^2)
    n_adj <- sample_size_apply_dropout(sample_size_round(n_raw), dropout)
    return(sample_size_result(
      endpoint = "reliability (ICC)", design = paste(k, "raters"), objective = "precision", method = "Bonett (2002)",
      n = n_raw, n_adjusted = n_adj, n_total = n_adj,
      assumptions = sample_size_assumptions("Single-measure ICC, normal ratings, one-way model."),
      report = paste0("ICC precision sample size was calculated with ICC = ", format_sample_value(icc), ", ", k,
                      " raters, half-width = ", format_sample_value(width), ", confidence level = ",
                      format_sample_value(1 - alpha), "; required subjects = ", format_sample_count(n_adj), "."),
      plot_data = sample_size_plot_frame("Required subjects", n_raw, n_adj)))
  }
  sample_size_validate_probability(power, "power"); sample_size_validate_probability(icc0, "icc0", allow_zero = TRUE)
  if (icc == icc0) stop("`icc` and `icc0` must differ.", call. = FALSE)
  za <- stats::qnorm(1 - if (alternative == "two.sided") alpha / 2 else alpha)
  lc <- log(((1 + (k - 1) * icc) / (1 - icc)) / ((1 + (k - 1) * icc0) / (1 - icc0)))
  n_raw <- 1 + 2 * k * (za + stats::qnorm(power))^2 / ((k - 1) * lc^2)
  n_adj <- sample_size_apply_dropout(sample_size_round(n_raw), dropout)
  ng <- sample_size_curve_grid(n_adj, length.out = 60)
  pw <- stats::pnorm(sqrt(pmax(ng * (1 - dropout) - 1, 0) * (k - 1) / (2 * k)) * abs(lc) - za)
  sample_size_result(
    endpoint = "reliability (ICC)", design = paste(k, "raters"), objective = "hypothesis test",
    method = "Walter, Eliasziw and Donner (1998)", n = n_raw, n_adjusted = n_adj, n_total = n_adj,
    assumptions = sample_size_assumptions("Single-measure ICC, normal ratings, one-way model.",
                                          paste0("Null ICC0 = ", format_sample_value(icc0), ".")),
    report = paste0("ICC sample size was calculated with ICC = ", format_sample_value(icc), " against ICC0 = ",
                    format_sample_value(icc0), ", ", k, " raters, alpha = ", format_sample_value(alpha), " (",
                    alternative, "), power = ", format_sample_value(power), "; required subjects = ",
                    format_sample_count(n_adj), "."),
    plot_data = sample_size_plot_frame("Required subjects", n_raw, n_adj),
    curve_data = sample_size_curve_bundle(n_adj, power, ng, pw, "Subjects", "icc"))
}
