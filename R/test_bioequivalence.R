#' Average bioequivalence test (TOST on the log scale)
#'
#' Tests whether the ratio of geometric means, test over reference, lies
#' inside bioequivalence limits (0.80 to 1.25 by default), for a 2x2
#' crossover or a parallel study. This is the analysis that
#' [samplesizebioequivalence()] and [powerbioequivalence()] plan for.
#'
#' @param formula A formula `outcome ~ treatment`. The outcome (AUC, Cmax) is
#'   given on its original scale, one row per measurement; the function takes
#'   the logarithm.
#' @param data A data frame in long format.
#' @param reference Level of the treatment that is the reference product. It
#'   has no default because it sets the direction of the ratio.
#' @param design `"crossover"` (two treatments, two periods, two sequences)
#'   or `"parallel"`.
#' @param id,period Subject and period columns, unquoted. Needed for
#'   `design = "crossover"`; the sequence is read from the treatment order.
#' @param lower,upper Bioequivalence limits on the ratio scale.
#' @param var.equal Logical, parallel design only: `FALSE` (default) uses
#'   Welch standard errors and df, `TRUE` the pooled variance.
#' @param alpha Significance level of each one-sided test. The confidence
#'   interval has level `1 - 2 * alpha` (90% at 0.05).
#' @param plot Logical; include a ggplot object (CI against the limits).
#' @param na.rm Logical; remove missing values.
#' @param xlab Optional x-axis label of the plot.
#' @return A `testflow` object with class `testflow_bioequivalence`. The
#'   primary result holds the ratio of geometric means, its confidence
#'   interval and the binding one-sided test (larger p-value).
#'   `$alternative_tests$one_sided` holds both one-sided tests and, for a
#'   crossover, `$alternative_tests$effects` the treatment, period and
#'   sequence effects as ratios. `$cv` is the estimated coefficient of
#'   variation, within subjects (crossover) or between subjects (parallel),
#'   ready for `cv_within` or `cv_between` in [samplesizebioequivalence()].
#' @details
#' With \eqn{\hat\theta} the estimated difference of mean logs, test minus
#' reference, bioequivalence is concluded when both one-sided tests reject,
#' \deqn{t_L = \frac{\hat\theta-\log L}{SE} > t_{1-\alpha,df}, \quad
#' t_U = \frac{\hat\theta-\log U}{SE} < -t_{1-\alpha,df},}
#' which is the same as the \eqn{1-2\alpha} CI
#' \eqn{\exp(\hat\theta \pm t_{1-\alpha,df}SE)} lying inside \eqn{(L, U)}.
#'
#' Crossover: with \eqn{D_i} the log difference, test minus reference, of
#' subject \eqn{i} and \eqn{\bar D_1, \bar D_2} its means in the two sequences,
#' \deqn{\hat\theta = \frac{\bar D_1+\bar D_2}{2}, \quad
#' SE = \frac{s_D}{2}\sqrt{\frac1{n_1}+\frac1{n_2}}, \quad df = n_1+n_2-2,}
#' where \eqn{s_D} is pooled over sequences. This is the treatment effect of
#' the ANOVA with sequence, subject within sequence, period and treatment,
#' for balanced and unbalanced sequences. The within-subject variance is
#' \eqn{s_D^2/2} and \eqn{CV_w = \sqrt{\exp(s_D^2/2)-1}}. Subjects without
#' both periods are left out and counted in the assumptions.
#'
#' The sequence effect is confounded with carryover and has low power. It is
#' shown for information and does not change the analysis; carryover is
#' prevented by the washout.
#'
#' Replicate designs, reference-scaled limits and more than two treatments
#' are not covered.
#' @references
#' Schuirmann DJ. A comparison of the two one-sided tests procedure and the
#' power approach for assessing the equivalence of average bioavailability.
#' *Journal of Pharmacokinetics and Biopharmaceutics*. 1987;15(6):657-680.
#' @seealso [testequivalence()] for a margin on a difference.
#' @examples
#' set.seed(3)
#' d <- data.frame(id = rep(1:24, each = 2), period = rep(1:2, 24),
#'                 drug = c(rep(c("T", "R"), 12), rep(c("R", "T"), 12)))
#' d$auc <- exp(4 + rep(rnorm(24, 0, 0.4), each = 2) + rnorm(48, 0, 0.2))
#' x <- testbioequivalence(auc ~ drug, d, reference = "R", id = id, period = period)
#' x
#' # plan the next study with the observed within-subject CV
#' samplesizebioequivalence(gmr = 0.95, cv_within = x$cv)
#' @export
testbioequivalence <- function(formula, data, reference, design = c("crossover", "parallel"), id, period,
                               lower = 0.80, upper = 1.25, var.equal = FALSE, alpha = 0.05, plot = TRUE,
                               na.rm = TRUE, xlab = NULL) {
  cross <- match.arg(design) == "crossover"
  if (cross && (missing(id) || missing(period)))
    stop("Give `id` and `period` for a crossover, or set design = \"parallel\".", call. = FALSE)
  if (lower <= 0 || lower >= upper) stop("`lower` must be positive and smaller than `upper`.", call. = FALSE)
  v <- formula_lhs_rhs(formula); y <- v$lhs; g <- v$rhs
  if (!all(vapply(as.list(formula)[-1], is.name, NA)))
    stop("Give the outcome on its original scale, as in auc ~ treatment; the logarithm is taken internally.",
         call. = FALSE)
  i <- if (cross) rlang::as_name(rlang::ensym(id)); p <- if (cross) rlang::as_name(rlang::ensym(period))
  df <- drop_missing(data, c(y, g, i, p), na.rm = na.rm)
  lv <- assert_two_groups(df, g)
  if (missing(reference) || !reference %in% lv)
    stop("`reference` must be one of the treatments: ", paste(lv, collapse = ", "), ".", call. = FALSE)
  if (any(df[[y]] <= 0)) stop("The outcome must be positive to take its logarithm.", call. = FALSE)
  lv <- c(setdiff(lv, reference), reference)
  df[[g]] <- factor(df[[g]], lv)

  fit <- if (cross) becross(df, y, g, i, p) else beparallel(df, y, g, var.equal)
  df <- fit$data; est <- fit$est; se <- fit$se; nu <- fit$df
  lim <- log(c(lower, upper)); t <- (est - lim) / se
  pv <- c(stats::pt(t[1], nu, lower.tail = FALSE), stats::pt(t[2], nu)); b <- which.max(pv)
  ci <- exp(est + c(-1, 1) * stats::qt(1 - alpha, nu) * se)
  lab <- paste0(lv[1], " / ", lv[2]); lims <- paste0("[", format_stat(lower), ", ", format_stat(upper), "]")
  h0 <- paste0("H0: the ratio of geometric means (", lab, ") lies outside ", lims, " (not bioequivalent).")
  pct <- function(x) paste0(format_stat(100 * x), "%")

  out <- new_testflow(
    "bioequivalence", paste0("average bioequivalence (", if (cross) "2x2 crossover" else "parallel", ")"), y, g, id = i,
    data = df, descriptives = descriptives_numeric(df, y, g),
    assumptions = assumption_checks(
      check_independence_note(if (cross) "Assumed between subjects, from study design." else "Assumed from study design."),
      assumption_check("Log-normal outcome", "assumed", "The analysis is on the log scale, as planned for AUC and Cmax."),
      if (cross) assumption_check("No carryover", "assumed", "Must come from an adequate washout, not from a test."),
      if (cross) assumption_check("Complete subjects", if (fit$dropped) "warning" else "acceptable", paste0(
        nrow(df) / 2, " subjects analysed (", paste(names(fit$seq), fit$seq, sep = ": ", collapse = ", "), "); ",
        fit$dropped, " without both periods left out."))
    ),
    recommended = list(test = fit$method, rationale = paste0("Bioequivalence needs the ", format(100 * (1 - 2 * alpha)),
      "% CI of the ratio inside ", lims, "; a non-significant difference is not enough.")),
    primary_test = .bt(method = fit$method, estimate = exp(est), statistic = t[b], parameter = nu, p.value = pv[b],
                       conf.low = ci[1], conf.high = ci[2], conf.level = 1 - 2 * alpha, null_hypothesis = h0),
    alternative_tests = list(
      one_sided = .bt(test = c("lower limit", "upper limit"), bound = c(lower, upper), statistic = t, parameter = nu,
                      p.value = pv, null_hypothesis = paste0("H0: ratio ", c("<= ", ">= "), format_stat(c(lower, upper)))),
      effects = fit$effects),
    effect_size = .bt(name = paste0("Ratio of geometric means (", lab, ")"), estimate = exp(est), magnitude = NA_character_),
    plot = if (plot) beplot(exp(est), ci, c(lower, upper), xlab %||% paste0("Ratio of geometric means (", lab, ")"),
                            paste0("TOST, limits ", lims, ", ", pstr(pv[b])), 1 - 2 * alpha),
    call = match.call(), subclass = "bioequivalence"
  )
  out$margin <- c(lower = lower, upper = upper); out$cv <- fit$cv
  out$interpretation <- paste0(
    "The ratio of geometric means of ", y, " (", lab, ") was ", pct(exp(est)), ", ", format(100 * (1 - 2 * alpha)),
    "% CI [", pct(ci[1]), ", ", pct(ci[2]), "], against the limits [", pct(lower), ", ", pct(upper), "] (", fit$method,
    ", ", pstr(pv[b]), "). Average bioequivalence was ", if (pv[b] < alpha) "" else "not ", "shown at these limits. The ",
    if (cross) "within" else "between", "-subject CV was ", format_stat(100 * fit$cv, 1), "%. ", h0)
  out
}

# Two-sample t on the per-subject log differences and sums: same tests as the ANOVA with subject within sequence.
becross <- function(df, y, g, i, p) {
  per <- sort(unique(df[[p]]))
  if (length(per) != 2) stop("`period` must have exactly two values.", call. = FALSE)
  if (anyDuplicated(df[c(i, p)])) stop("Each subject must have one row per period.", call. = FALSE)
  one <- df[df[[p]] == per[1], ]; two <- df[df[[p]] == per[2], ]
  m <- match(one[[i]], two[[i]]); ok <- !is.na(m); n <- length(unique(df[[i]]))
  one <- one[ok, ]; two <- two[m[ok], ]
  if (any(one[[g]] == two[[g]])) stop("Each subject must receive both treatments, one per period.", call. = FALSE)
  s <- factor(one[[g]] == levels(df[[g]])[1], c(TRUE, FALSE)); k <- table(s)
  if (any(k == 0) || sum(k) < 3) stop("Both sequences are needed, with at least 3 complete subjects.", call. = FALSE)
  names(k) <- paste(levels(df[[g]]), rev(levels(df[[g]])), sep = "-")
  nu <- sum(k) - 2; r <- sqrt(sum(1 / k)); a <- log(one[[y]]); b <- log(two[[y]])
  gap <- function(x) { u <- tapply(x, s, mean); c(u[[1]] - u[[2]], sqrt(sum((x - u[s])^2) / nu)) }
  d <- gap(a - b); tot <- gap(a + b); se <- d[2] * r / 2
  est <- c(d[1] / 2, -mean(tapply(a - b, s, mean)), tot[1] / 2); ses <- c(se, se, tot[2] * r / 2)
  list(data = rbind(one, two), est = est[1], se = se, df = nu, cv = sqrt(exp(d[2]^2 / 2) - 1), seq = k, dropped = n - sum(k),
       method = "TOST, 2x2 crossover t test on the log scale",
       effects = .bt(effect = c("treatment", "period (2 / 1)", paste0("sequence (", paste(names(k), collapse = " / "), ")")),
                     ratio = exp(est), statistic = est / ses, parameter = nu,
                     p.value = 2 * stats::pt(-abs(est / ses), nu)))
}

beparallel <- function(df, y, g, var.equal) {
  l <- log(df[[y]]); tt <- stats::t.test(l ~ df[[g]], var.equal = var.equal)
  s2 <- stats::sigma(stats::lm(l ~ df[[g]]))^2
  list(data = df, est = -diff(tt$estimate)[[1]], se = tt$stderr, df = tt$parameter[[1]], cv = sqrt(exp(s2) - 1),
       method = paste0("TOST, ", if (var.equal) "Student" else "Welch", " t test on the log scale"))
}

beplot <- function(est, ci, lim, xlab, sub, level) {
  ggplot2::ggplot() +
    ggplot2::annotate("rect", xmin = lim[1], xmax = lim[2], ymin = 0, ymax = 2, fill = TFCOL[["a1"]], alpha = 0.08) +
    ggplot2::geom_vline(xintercept = lim, linetype = "dashed", colour = TFCOL[["a1"]]) +
    ggplot2::geom_vline(xintercept = 1, colour = "grey60") +
    ggplot2::annotate("segment", x = ci[1], xend = ci[2], y = 1, yend = 1, colour = TFCOL[["ink"]], linewidth = 1.8) +
    ggplot2::annotate("point", x = est, y = 1, size = 3, shape = 21, fill = "white", colour = TFCOL[["ink"]]) +
    ggplot2::scale_x_log10(breaks = c(lim[1], 1, lim[2])) +
    ggplot2::scale_y_continuous(breaks = NULL) + ggplot2::coord_cartesian(ylim = c(0.6, 1.4)) +
    ggplot2::labs(subtitle = sub, caption = paste0("Bar: ", format(100 * level), "% CI (decision); dashed: limits; log axis."),
                  x = xlab, y = NULL) +
    tftheme() + ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank())
}
