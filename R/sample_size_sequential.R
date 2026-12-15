#' Group sequential design for a normal test statistic
#'
#' @description
#' `samplesizesequential()` computes the boundaries of a group sequential
#' design with `k` analyses of a normally distributed test statistic, the
#' inflation factor of the maximum sample size relative to a fixed design,
#' and, given the fixed-design sample size, the maximum and expected sample
#' sizes under the null and the alternative hypotheses.
#'
#' @param k Number of analyses (interim looks plus the final one).
#' @param timing Information fractions of the analyses, increasing in
#'   \eqn{(0, 1]}. `NULL` (default) gives equally spaced looks. A vector of
#'   length `k - 1` (or not ending at 1) gets the final analysis at 1 added,
#'   and then sets `k`.
#' @param alpha Type I error rate. For `alternative = "two.sided"` the total
#'   over both sides; each side gets `alpha / 2`.
#' @param power Target power.
#' @param alternative `two.sided` (symmetric efficacy bounds) or
#'   `one.sided` (upper efficacy bound, at level `alpha`).
#' @param boundary Efficacy boundary: `obf` (classical O'Brien-Fleming,
#'   \eqn{c/\sqrt{t_j}}), `pocock` (classical Pocock, constant \eqn{c}), or
#'   the Lan-DeMets spending functions `ldobf` (O'Brien-Fleming type) and
#'   `ldpocock` (Pocock type).
#' @param futility `NULL` (no futility bound) or the parameter \eqn{\gamma}
#'   of the Hwang-Shih-DeCani beta-spending function, which sets a
#'   futility bound (`one.sided` designs only). Negative values
#'   (e.g. `-2`, `-4`) spend little beta early.
#' @param binding Is the futility bound binding? `FALSE` (default): the
#'   efficacy bounds ignore it, so the type I error is kept whether or not
#'   the trial stops for futility. `TRUE`: the efficacy bounds count on
#'   stopping for futility, which lowers them (and the inflation factor), but
#'   the type I error exceeds `alpha` if a futility crossing is overruled.
#' @param n_fixed Optional sample size of the fixed (single-analysis) design
#'   with the same `alpha`, `power` and effect, e.g. from
#'   [samplesizecontinuous()] or [samplesizebinary()]: a number, or a
#'   `sample_size` object, whose `n_total` is used.
#' @return A `sample_size_sequential` object: a list with `bounds` (one row
#'   per analysis: information fraction, sample size if `n_fixed` is given,
#'   z boundaries, nominal p-values at the boundaries, cumulative alpha
#'   spent under the null, cumulative beta spent and cumulative power under
#'   the alternative), `inflation` (maximum over fixed sample size), `drift`
#'   (expected final z under the alternative), `n_fixed`, `n_max` (rounded
#'   up) and `n_expected` (under `H0` and `H1`), the inputs and a `report`.
#' @details
#' With information fractions \eqn{t_1<\dots<t_K=1}, the standardized
#' statistics \eqn{Z_j} are multivariate normal with
#' \eqn{E(Z_j)=\theta\sqrt{t_j}} and
#' \eqn{\mathrm{cov}(Z_i,Z_j)=\sqrt{t_i/t_j}} (\eqn{i\le j}). Crossing
#' probabilities are computed by the recursive numerical integration of
#' Armitage, McPherson and Rowe (1969), as in Jennison and Turnbull (2000,
#' ch. 19): the sub-density of \eqn{Z_j} on the continuation region is
#' carried from look to look on a Simpson grid, and the probability of
#' crossing at look \eqn{j} is its integral against a normal tail.
#'
#' Classical bounds solve for the constant \eqn{c} that gives total type I
#' error `alpha`. Spending bounds solve, look by look, for the bound that
#' spends \eqn{\alpha(t_j)-\alpha(t_{j-1})}, with the Lan-DeMets functions
#' \eqn{\alpha(t)=2-2\Phi(z_{1-\alpha/2}/\sqrt t)} (O'Brien-Fleming type)
#' and \eqn{\alpha(t)=\alpha\log(1+(e-1)t)} (Pocock type), applied to the
#' one-sided level (`alpha / 2` per side for two-sided designs, as in
#' `gsDesign` with `test.type = 2`).
#'
#' The drift \eqn{\theta} solves power = `power` (probability of crossing
#' the upper bound). The inflation factor is
#' \eqn{(\theta/(z_{1-\alpha_1}+z_{1-\beta}))^2}, with \eqn{\alpha_1} the
#' one-sided level, so \eqn{n_{max}} = inflation \eqn{\times} `n_fixed`.
#' With `futility`, the futility bound spends beta under the alternative
#' with \eqn{\beta(t)=\beta(1-e^{-\gamma t})/(1-e^{-\gamma})}
#' (\eqn{\beta t} for \eqn{\gamma=0}); \eqn{\theta} is then the drift at
#' which the final futility and efficacy bounds meet. A non-binding
#' futility bound (`gsDesign`, `test.type = 4`) is ignored by the efficacy
#' bounds and the cumulative alpha, while the expected sample sizes and the
#' power assume it is followed. A binding one (`test.type = 3`) also enters
#' the type I error: the alpha recursion integrates over the continuation
#' region (futility, efficacy) at earlier looks, so the efficacy bounds
#' depend on \eqn{\theta} and are solved jointly with the futility bounds,
#' look by look for spending bounds, through the constant \eqn{c} for
#' classical ones.
#'
#' Results are validated against `gsDesign::gsDesign()` (bounds and
#' inflation factor within 1e-5; `gsDesign` has no classical bounds with
#' futility) in the package tests.
#' @references
#' Armitage P, McPherson CK, Rowe BC. Repeated significance tests on
#' accumulating data. *Journal of the Royal Statistical Society, Series A*.
#' 1969;132(2):235-244.
#'
#' Jennison C, Turnbull BW. *Group Sequential Methods with Applications to
#' Clinical Trials*. Chapman & Hall/CRC; 2000.
#'
#' Lan KKG, DeMets DL. Discrete sequential boundaries for clinical trials.
#' *Biometrika*. 1983;70(3):659-663.
#'
#' Hwang IK, Shih WJ, DeCani JS. Group sequential designs using a family of
#' type I error probability spending functions. *Statistics in Medicine*.
#' 1990;9(12):1439-1445.
#' @examples
#' fx <- samplesizecontinuous(delta = 0.5, sd = 1, power = 0.9)
#' samplesizesequential(k = 3, boundary = "ldobf", n_fixed = fx)
#' samplesizesequential(timing = c(0.5, 1), alternative = "one.sided", alpha = 0.025,
#'                      boundary = "ldpocock", futility = -2, n_fixed = 170)
#' samplesizesequential(k = 3, alternative = "one.sided", alpha = 0.025, boundary = "ldobf",
#'                      futility = -2, binding = TRUE, n_fixed = 170)
#' @export
samplesizesequential <- function(k = 3, timing = NULL, alpha = 0.05, power = 0.90,
                                 alternative = c("two.sided", "one.sided"),
                                 boundary = c("obf", "pocock", "ldobf", "ldpocock"), futility = NULL,
                                 binding = FALSE, n_fixed = NULL) {
  alternative <- match.arg(alternative); boundary <- match.arg(boundary)
  sample_size_validate_probability(alpha, "alpha"); sample_size_validate_probability(power, "power")
  t <- if (is.null(timing)) seq_len(k) / k else if (timing[length(timing)] < 1) c(timing, 1) else timing
  if (any(diff(c(0, t)) <= 0) || t[length(t)] != 1) stop("`timing` must increase within (0, 1].", call. = FALSE)
  two <- alternative == "two.sided"
  if (two && !is.null(futility)) stop("`futility` needs `alternative = \"one.sided\"`.", call. = FALSE)
  if (binding && is.null(futility)) stop("`binding = TRUE` needs `futility`.", call. = FALSE)
  if (inherits(n_fixed, "sample_size")) {
    if (is.na(n_fixed$n_total)) stop("`n_fixed` has no sample size (survival without `survival_a`): give `survival_a`, ",
                                     "or pass `n_fixed = x$required_events` to inflate the events.", call. = FALSE)
    n_fixed <- n_fixed$n_total
  }
  k <- length(t); a1 <- if (two) alpha / 2 else alpha; beta <- 1 - power
  low <- function(b) if (two) -b else rep(-Inf, k)

  cls <- boundary %in% c("obf", "pocock")
  f <- if (boundary == "obf") 1 / sqrt(t) else rep(1, k)
  sf <- if (boundary == "ldobf") function(x) 2 * stats::pnorm(stats::qnorm(a1 / 2) / sqrt(x))
    else function(x) a1 * log(1 + (exp(1) - 1) * x)
  # Efficacy bounds under H0 ignoring futility (none, or non-binding).
  b <- if (cls) {
    f * stats::uniroot(function(c) sum(gsprob(low(c * f), c * f, t, 0)) - (1 + two) * a1, c(0.5, 10),
                       tol = 1e-12)$root
  } else gsspend(t, diff(c(0, sf(t))), 0, two)
  fixed <- stats::qnorm(1 - a1) + stats::qnorm(power)

  # Drift for the target power; with futility, the drift at which the beta-spending futility bound meets b_K.
  if (is.null(futility)) {
    a <- low(b)
    th <- stats::uniroot(function(th) sum(gsprob(a, b, t, th)[, 1]) - power, c(0.5, 3) * fixed, tol = 1e-12,
                         extendInt = "upX")$root
  } else {
    g <- futility
    bs <- if (g == 0) beta * t else beta * (1 - exp(-g * t)) / (1 - exp(-g))
    bi <- diff(c(0, bs))
    # Binding: the efficacy bounds depend on the futility bounds, hence on th.
    des <- if (!binding) function(th) gsfutility(t, bi, b, th)
      else if (cls) function(th) {
        cc <- stats::uniroot(function(c) sum(gsprob(gsfutility(t, bi, c * f, th)$a, c * f, t, 0)[, 1]) - a1,
                             c(0.5, 10), tol = 1e-12)$root
        gsfutility(t, bi, cc * f, th)
      } else function(th) gsfutility(t, bi, NULL, th, diff(c(0, sf(t))))
    th <- stats::uniroot(function(th) with(des(th), sum(gsprob(a, b, t, th)[, 2])) - beta, c(0.99, 3) * fixed,
                         tol = 1e-12, extendInt = "downX")$root
    d <- des(th); a <- d$a; b <- d$b
  }
  p0 <- gsprob(a, b, t, 0); p1 <- gsprob(a, b, t, th)
  alpha_cum <- cumsum(if (binding) p0[, 1] else rowSums(gsprob(low(b), b, t, 0)[, 1:(1 + two), drop = FALSE]))
  ifl <- (th / fixed)^2
  # Expected sample size: stop at look j with the probability of crossing either bound there.
  en <- function(p) sum(t * c(rowSums(p)[-k], 1 - sum(rowSums(p)[-k])))
  bd <- data.frame(look = seq_len(k), fraction = t,
                   n = if (is.null(n_fixed)) NA_integer_ else sample_size_round(ifl * n_fixed * t - 1e-9),
                   z_efficacy = b, p_efficacy = (1 + two) * stats::pnorm(b, lower.tail = FALSE),
                   z_futility = if (is.null(futility)) if (two) -b else NA_real_ else a,
                   p_futility = if (is.null(futility)) NA_real_ else stats::pnorm(a, lower.tail = FALSE),
                   alpha_spent = alpha_cum, beta_spent = if (is.null(futility)) NA_real_ else cumsum(p1[, 2]),
                   power = cumsum(p1[, 1]))
  if (is.null(n_fixed)) bd$n <- NULL
  lab <- c(obf = "O'Brien-Fleming", pocock = "Pocock", ldobf = "Lan-DeMets O'Brien-Fleming",
           ldpocock = "Lan-DeMets Pocock")[[boundary]]
  out <- list(k = k, timing = t, alpha = alpha, power = power, alternative = alternative, boundary = boundary,
              futility = futility, binding = binding, method = paste0(lab, if (!is.null(futility))
                paste0(", HSD(", format(futility), ") ", if (binding) "binding" else "non-binding", " futility")),
              bounds = bd, inflation = ifl, drift = th, n_fixed = n_fixed,
              n_max = if (!is.null(n_fixed)) sample_size_round(ifl * n_fixed - 1e-9),
              n_expected = if (!is.null(n_fixed)) c(H0 = en(p0), H1 = en(p1)) * ifl * n_fixed)
  out$report <- paste0(
    "A ", k, "-look group sequential design with ", lab, " efficacy bounds (", alternative, " alpha = ",
    format_sample_value(alpha), ", power = ", format_sample_value(power), ") inflates the fixed-design size by ",
    formatC(ifl, format = "f", digits = 3),
    if (!is.null(n_fixed)) paste0("; maximum n = ", format_sample_count(out$n_max), " (fixed design ",
      format(n_fixed), "), expected n = ", f1(out$n_expected[["H0"]]), " under H0 and ", f1(out$n_expected[["H1"]]),
      " under H1"), ".")
  class(out) <- c("sample_size_sequential", "testflow_sample_size")
  out
}

f1 <- function(x) formatC(x, format = "f", digits = 1)

SEQGRID <- 401L # odd number of Simpson nodes per look
SEQHALF <- 8    # grid half-width (in SD) around the mean of Z_j

# Simpson nodes and weights on the continuation region (a, b), cut to mean +- SEQHALF.
gsgrid <- function(a, b, mu) {
  lo <- max(a, mu - SEQHALF); hi <- min(b, mu + SEQHALF)
  if (hi <= lo) return(list(z = lo, w = 0))
  list(z = seq(lo, hi, length.out = SEQGRID),
       w = (hi - lo) / (SEQGRID - 1) / 3 * c(1, rep(c(4, 2), (SEQGRID - 3) / 2), 4, 1))
}

# P(cross above b, cross below a) at a look with fraction t, given the weighted sub-density s at fraction tp.
gscross <- function(s, a, b, t, tp, th) {
  if (is.null(s)) return(c(stats::pnorm(b - th * sqrt(t), lower.tail = FALSE), stats::pnorm(a - th * sqrt(t))))
  d <- t - tp; m <- s$z * sqrt(tp) + th * d
  c(sum(s$f * stats::pnorm((b * sqrt(t) - m) / sqrt(d), lower.tail = FALSE)),
    sum(s$f * stats::pnorm((a * sqrt(t) - m) / sqrt(d))))
}

# Weighted sub-density of Z on (a, b) at fraction t (Armitage-McPherson-Rowe step).
gsnext <- function(s, a, b, t, tp, th) {
  g <- gsgrid(a, b, th * sqrt(t))
  h <- if (is.null(s)) stats::dnorm(g$z - th * sqrt(t)) else {
    d <- t - tp
    sqrt(t / d) * colSums(s$f * stats::dnorm(outer(s$z * sqrt(tp) + th * d, g$z * sqrt(t), "-") / sqrt(d)))
  }
  list(z = g$z, f = g$w * h)
}

# Upper and lower crossing probabilities at each look (k x 2 matrix).
gsprob <- function(a, b, t, th) {
  s <- NULL; tp <- 0; p <- matrix(0, length(t), 2)
  for (j in seq_along(t)) {
    p[j, ] <- gscross(s, a[j], b[j], t[j], tp, th)
    if (j < length(t)) s <- gsnext(s, a[j], b[j], t[j], tp, th); tp <- t[j]
  }
  p
}

# Efficacy bounds spending `inc` look by look (symmetric when two-sided).
gsspend <- function(t, inc, th, two) {
  s <- NULL; tp <- 0; b <- numeric(length(t))
  for (j in seq_along(t)) {
    f <- function(x) sum(gscross(s, if (two) -x else -Inf, x, t[j], tp, th)[1:(1 + two)]) - (1 + two) * inc[j]
    b[j] <- stats::uniroot(f, c(0, 10), tol = 1e-12, extendInt = "downX")$root
    s <- gsnext(s, if (two) -b[j] else -Inf, b[j], t[j], tp, th); tp <- t[j]
  }
  b
}

# Futility bounds a spending beta increments `inc` under drift th, capped at the efficacy bound; a_K = b_K.
# With `ainc` (binding), each b_j is first solved to spend ainc[j] under H0 given continuation in (a, b) so far.
gsfutility <- function(t, inc, b, th, ainc = NULL) {
  s <- s0 <- NULL; tp <- 0; k <- length(t); a <- numeric(k)
  for (j in seq_len(k)) {
    # At extreme drifts the futility bound can leave less H0 mass than ainc[j]: then stop everyone (b_j = -20).
    g <- function(x) gscross(s0, -Inf, x, t[j], tp, 0)[1] - ainc[j]
    if (!is.null(ainc)) b[j] <- if (g(-20) <= 0) -20 else stats::uniroot(g, c(-20, 10), tol = 1e-12)$root
    f <- function(x) gscross(s, x, b[j], t[j], tp, th)[2] - inc[j]
    a[j] <- if (j == k || f(b[j]) <= 0) b[j] else stats::uniroot(f, c(-20, b[j]), tol = 1e-12)$root
    if (j < k) {
      s <- gsnext(s, a[j], b[j], t[j], tp, th)
      if (!is.null(ainc)) s0 <- gsnext(s0, a[j], b[j], t[j], tp, 0)
    }
    tp <- t[j]
  }
  list(a = a, b = b)
}

#' Print a group sequential design
#'
#' @param x A `sample_size_sequential` object.
#' @param digits Digits for the boundaries and probabilities.
#' @param ... Unused.
#' @return The object invisibly.
#' @export
print.sample_size_sequential <- function(x, digits = 4, ...) {
  tf_with_cli_colors({
    tf_title("Group sequential design")
    tf_field("Boundary", x$method)
    tf_field("Alternative", paste0(x$alternative, ", alpha = ", format_sample_value(x$alpha), ", power = ",
                                   format_sample_value(x$power)))
    tf_field("Inflation factor", formatC(x$inflation, format = "f", digits = digits))
    if (!is.null(x$n_fixed)) {
      tf_field("Fixed-design n", format(x$n_fixed))
      tf_field("Maximum n", format_sample_count(x$n_max))
      tf_field("Expected n", paste0(f1(x$n_expected), " (", names(x$n_expected), ")", collapse = ", "))
    }
    tf_blank()
    tf_section("Boundaries")
    bd <- x$bounds
    num <- vapply(bd, is.double, TRUE)
    bd[num] <- lapply(bd[num], function(v) ifelse(is.na(v), "", formatC(v, format = "f", digits = digits)))
    tf_table(bd)
    tf_blank()
    tf_section("Report")
    tf_line(x$report)
    invisible(x)
  })
}

#' Plot a group sequential design
#'
#' Draws the efficacy (and futility) z boundaries against the information
#' fraction, or against the sample size when the design has `n_fixed`.
#'
#' @param x A `sample_size_sequential` object.
#' @param ... Unused.
#' @return A `ggplot2` object.
#' @export
plot.sample_size_sequential <- function(x, ...) {
  bd <- x$bounds; byn <- !is.null(bd$n); xv <- if (byn) bd$n else bd$fraction; two <- x$alternative == "two.sided"
  d <- data.frame(x = xv, z = c(bd$z_efficacy, bd$z_futility), side = rep(c("u", "l"), each = nrow(bd)),
                  bound = rep(c("Efficacy", if (two) "Efficacy" else "Futility"), each = nrow(bd)))
  d <- d[!is.na(d$z), ]
  # Labels sit outside the continuation region: above the upper bound, below the lower one.
  ggplot2::ggplot(d, ggplot2::aes(x = .data$x, y = .data$z, colour = .data$bound, group = .data$side)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey80") +
    ggplot2::geom_line(linewidth = 0.8) + ggplot2::geom_point(size = 2.2) +
    ggplot2::geom_text(ggplot2::aes(label = formatC(.data$z, format = "f", digits = 2),
                                    vjust = ifelse(.data$side == "u", -0.9, 1.9)), size = 3, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = c(Efficacy = TFCOL[["a1"]], Futility = TFCOL[["a2"]]),
                                 guide = if (two) "none" else "legend") +
    ggplot2::scale_x_continuous(limits = c(0, max(xv) * 1.05)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.12)) +
    ggplot2::labs(subtitle = x$method, x = if (byn) "Cumulative sample size" else "Information fraction",
                  y = "z boundary", colour = NULL,
                  caption = paste0("Inflation factor ", formatC(x$inflation, format = "f", digits = 3), ".")) +
    tftheme() + ggplot2::theme(legend.position = "top")
}

#' @rdname print.sample_size_sequential
#' @export
report.sample_size_sequential <- function(x, ...) x$report
