# A transformed outcome becomes a column of its own; predictors stay raw, as the model formula transforms them.
reg_vars <- function(formula, data) {
  f <- stats::as.formula(paste(deparse(formula), collapse = " "))
  y <- term_name(formula[[2]]); f[[2]] <- as.name(y)
  environment(f) <- parent.frame()  # where update() and drop1() find `df`
  list(f = f, y = y, x = all.vars(f[[3]]), data = eval_terms(formula, data, list(formula[[2]])))
}

# Brant (1990) Wald test of parallel slopes from the J - 1 cumulative binary logits.
brant_test <- function(f, df, y) {
  X <- stats::model.matrix(f, df); K <- ncol(X) - 1; yi <- as.integer(y); J <- max(yi)
  fits <- lapply(seq_len(J - 1), function(m) stats::glm.fit(X, as.numeric(yi > m), family = stats::binomial()))
  pis <- vapply(fits, `[[`, numeric(nrow(X)), "fitted.values")
  inv <- lapply(seq_len(J - 1), function(m) solve(crossprod(X, X * (pis[, m] * (1 - pis[, m])))))
  b <- unlist(lapply(fits, function(m) m$coefficients[-1]))
  V <- matrix(0, (J - 1) * K, (J - 1) * K); ix <- function(m) ((m - 1) * K + 1):(m * K)
  for (m in seq_len(J - 1)) for (l in m:(J - 1)) {
    # Diagonal blocks are the glm covariances (IRLS weights of the last iteration), as brant::brant() uses.
    blk <- if (m == l) chol2inv(fits[[m]]$qr$qr[seq_len(K + 1), seq_len(K + 1), drop = FALSE]) else inv[[m]] %*% crossprod(X, X * (pis[, l] - pis[, m] * pis[, l])) %*% inv[[l]]
    V[ix(m), ix(l)] <- blk[-1, -1]; V[ix(l), ix(m)] <- t(blk[-1, -1])
  }
  D <- kronecker(cbind(1, -diag(J - 2)), diag(K))
  wald <- function(D) { d <- D %*% b; c(stat = drop(t(d) %*% solve(D %*% V %*% t(D)) %*% d), df = nrow(D)) }
  rows <- rbind(Omnibus = wald(D), t(vapply(seq_len(K), function(k) wald(D[seq(k, nrow(D), K), , drop = FALSE]), numeric(2))))
  .bt(term = c("Omnibus", colnames(X)[-1]), statistic = rows[, 1], parameter = rows[, 2],
      p.value = stats::pchisq(rows[, 1], rows[, 2], lower.tail = FALSE))
}

# Log likelihood of the non-proportional cumulative logit, logit P(Y <= j) = a_j - x'b_j, by nlminb from the
# proportional odds estimates of `fit` (b_j = b). Crossing cumulative probabilities give an infinite deviance,
# which nlminb steps back from; NA when the optimum is not reached.
npo_loglik <- function(fit, X, y) {
  y <- as.integer(y); J <- max(y); K <- ncol(X); n <- nrow(X); m <- seq_len(J - 1)
  W0 <- outer(y, m, "==") - outer(y, m + 1, "==")
  pr <- function(th) {
    F <- cbind(0, stats::plogis(sweep(-X %*% matrix(th[-m], K), 2, th[m], "+")), 1)
    list(F = F, p = F[cbind(seq_len(n), y + 1)] - F[cbind(seq_len(n), y)])
  }
  nll <- function(th) { p <- pr(th)$p; if (any(p <= 0)) Inf else -sum(log(p)) }
  gr <- function(th) {
    z <- pr(th); f <- z$F[, m + 1] * (1 - z$F[, m + 1]); W <- f * W0 / z$p
    c(-colSums(W), as.vector(crossprod(X, W)))
  }
  o <- stats::nlminb(c(fit$zeta, rep(stats::coef(fit), J - 1)), nll, gr,
                     control = list(eval.max = 2000, iter.max = 1000))
  if (o$convergence == 0) -o$objective else NA_real_
}

# Wald table on the log scale and exponentiated.
wald_tab <- function(term, est, se, alpha, ename, extra = NULL) {
  z <- stats::qnorm(1 - alpha / 2)
  out <- .bt(term = term, estimate = est, std.error = se, statistic = est / se, p.value = 2 * stats::pnorm(-abs(est / se)),
             conf.low = est - z * se, conf.high = est + z * se)
  if (!is.null(extra)) out <- cbind(extra, out)
  ex <- out; ex$estimate <- exp(out$estimate); ex$conf.low <- exp(out$conf.low); ex$conf.high <- exp(out$conf.high)
  names(ex)[names(ex) == "estimate"] <- ename
  list(log = .as_bt(out), exp = .as_bt(ex))
}

#' Ordinal logistic regression (proportional odds) workflow
#'
#' Fits a cumulative-logit proportional odds model with `MASS::polr()`,
#' reports cumulative odds ratios with Wald intervals, the likelihood-ratio
#' test against the null model and a check of the proportional odds
#' assumption.
#'
#' @param formula A formula such as `outcome ~ x1 + x2`. The outcome is used
#'   in its factor level order (lowest first).
#' @param data A data frame.
#' @param potest Proportional odds check: `"brant"` (default; Brant Wald
#'   test, omnibus and per coefficient) or `"lr"` (likelihood-ratio test of
#'   the proportional odds model against the non-proportional cumulative
#'   logit, which lets every slope vary across cut-points; the first model
#'   is nested in the second, so the statistic is chi-square on
#'   \eqn{(J - 2)K} df). Before 1.3.0 `"lr"` compared against the
#'   multinomial logit, in which the proportional odds model is not nested.
#' @param alpha Significance level.
#' @param plot Logical; include a ggplot object.
#' @param na.rm Logical; remove missing values.
#' @param units Optional named numeric vector of plotting units for numeric
#'   predictors, for example `c(age = 10)` to plot the odds ratio per 10
#'   years, \eqn{e^{10\beta}}. Only the plot changes; tables stay per unit.
#' @param labels,unitlabels Optional plot labels, see
#'   [testlogisticregression()]. An interaction coefficient is scaled by
#'   the product of the units of its components.
#' @param term Optional character vector of term labels naming the
#'   coefficient(s) of the question; their likelihood-ratio test becomes the
#'   primary result and the omnibus test moves to
#'   `$alternative_tests$omnibus`. See [testlogisticregression()]. Default
#'   `NULL` keeps the omnibus test.
#' @return A `testflow` object with class `testflow_ordinal_regression`.
#'   `$primary_test` is the LR test of all slopes (or of `term`) (`statistic`, `parameter`,
#'   `p.value`). `$alternative_tests` has `coefficients` (log odds, Wald
#'   SE, z, p, CI), `odds_ratios` (`odds_ratio`, `conf.low`, `conf.high`),
#'   `thresholds` (cut-points \eqn{\zeta_j}) and `proportional_odds` (Brant
#'   rows `Omnibus` and one per coefficient, or the LR row) and `terms` (LR
#'   test of each term). `$effect_size` is McFadden's pseudo \eqn{R^2},
#'   with no magnitude label (see [testlogisticregression()]); the fit is in
#'   `$model`.
#' @details
#' The model is \eqn{\mathrm{logit}\,P(Y \le j) = \zeta_j - x^\top\beta},
#' so \eqn{e^{\beta_k}} is the odds ratio for a higher rather than lower
#' outcome category per unit of \eqn{x_k}, the same at every cut-point. The
#' Brant test compares the slopes of the \eqn{J - 1} binary logits
#' \eqn{P(Y > j)} (Wald, \eqn{(J - 2)K} df). Per-coefficient rows match
#' `brant::brant()`; the omnibus row can differ slightly because brant
#' copies the upper covariance blocks below the diagonal without
#' transposing them, while this function keeps the matrix symmetric.
#'
#' `potest = "lr"` fits the non-proportional cumulative logit
#' \eqn{\mathrm{logit}\,P(Y \le j) = \zeta_j - x^\top\beta_j} by maximum
#' likelihood (the same model as `VGAM::vglm(family = cumulative(parallel =
#' FALSE))`) and compares it with the proportional odds fit. The fitted
#' cumulative probabilities of that model can cross; the test is then not
#' available and the check says so.
#' @references
#' McCullagh P. Regression models for ordinal data. *JRSS B*.
#' 1980;42:109-142.
#'
#' Brant R. Assessing proportionality in the proportional odds model for
#' ordinal logistic regression. *Biometrics*. 1990;46:1171-1178.
#' @examples
#' if (requireNamespace("MASS", quietly = TRUE)) {
#'   h <- MASS::housing[rep(1:72, MASS::housing$Freq), ]
#'   testordinalregression(Sat ~ Infl + Type, h, plot = FALSE)
#' }
#' @export
testordinalregression <- function(formula, data, potest = c("brant", "lr"), alpha = 0.05, plot = TRUE, na.rm = TRUE,
                                  units = NULL, labels = NULL, unitlabels = NULL, term = NULL) {
  if (!requireNamespace("MASS", quietly = TRUE)) stop("Package `MASS` is required.", call. = FALSE)
  potest <- match.arg(potest); v <- reg_vars(formula, data)
  df <- drop_missing(v$data, c(v$y, v$x), na.rm = na.rm)
  df[[v$y]] <- droplevels(as.factor(df[[v$y]]))
  if (nlevels(df[[v$y]]) < 3) stop("`", v$y, "` needs at least three ordered levels.", call. = FALSE)
  fit <- MASS::polr(v$f, data = df, Hess = TRUE)
  refit <- function(f) MASS::polr(f, data = df, Hess = TRUE)
  null_fit <- MASS::polr(stats::update(v$f, . ~ 1), data = df, Hess = TRUE)
  se <- sqrt(diag(stats::vcov(fit))); b <- stats::coef(fit); p <- length(b)
  wt <- wald_tab(names(b), b, se[seq_len(p)], alpha, "odds_ratio")
  thr <- .bt(threshold = names(fit$zeta), estimate = unname(fit$zeta), std.error = unname(se[-seq_len(p)]))
  lr <- 2 * (as.numeric(stats::logLik(fit)) - as.numeric(stats::logLik(null_fit)))
  po <- if (potest == "brant") brant_test(v$f, df, df[[v$y]]) else {
    st <- 2 * (npo_loglik(fit, stats::model.matrix(v$f, df)[, -1, drop = FALSE], df[[v$y]]) - as.numeric(stats::logLik(fit)))
    dd <- p * (nlevels(df[[v$y]]) - 2)
    .bt(term = "Omnibus (LR vs non-proportional cumulative logit)", statistic = st, parameter = dd,
        p.value = stats::pchisq(st, dd, lower.tail = FALSE))
  }
  pop <- po$p.value[1]
  k <- if (is.na(pop)) 1 else if (pop >= alpha) 2 else 3
  po_check <- assumption_check("Proportional odds", c("not checked", "acceptable", "not acceptable")[k],
                               c("The non-proportional cumulative logit did not converge; use potest = \"brant\".",
                                 "No evidence that slopes differ across cut-points.",
                                 "Slopes differ across cut-points; consider a partial proportional odds or multinomial model.")[k],
                               method = if (potest == "brant") "Brant test" else "LR test vs non-proportional cumulative logit",
                               statistic = po$statistic[1], p_value = pop)
  omni <- .bt(method = "Ordinal logistic regression (likelihood-ratio test)", statistic = lr, parameter = p,
              p.value = stats::pchisq(lr, p, lower.tail = FALSE))
  q <- reg_question(fit, term, refit, "Ordinal logistic regression", "likelihood-ratio test", omni, v$y,
                    "cumulative log-odds slopes")
  plt <- if (plot) ratio_plot(wt$log, paste0("Cumulative odds ratio, ", 100 * (1 - alpha), "% CI (log scale)"), v$x,
                              unitsx(units, wt$log$term), subtitle = reg_subtitle(q), labels = labels,
                              unitlabels = unitlabels) else NULL
  out <- new_testflow("ordinal_regression", "ordinal logistic regression", v$y, paste(v$x, collapse = ", "), data = df,
                      descriptives = descriptives_categorical(df, v$y),
                      assumptions = assumption_checks(check_independence_note(), po_check, check_multicollinearity(fit, refit)),
                      recommended = list(test = "Ordinal logistic regression (proportional odds)",
                                         rationale = "Ordered categorical outcome; one odds ratio per predictor across all cut-points."),
                      primary_test = q$primary,
                      alternative_tests = c(list(coefficients = wt$log, odds_ratios = wt$exp, thresholds = thr,
                                                 proportional_odds = po, terms = reg_termtab(fit, refit)), q$alt),
                      effect_size = mcfadden_r2(fit, null_fit), plot = plt, call = match.call(), subclass = "ordinal_regression")
  out$model <- fit
  out$interpretation <- make_report(out, alpha)
  out
}

#' Multinomial logistic regression workflow
#'
#' Fits a baseline-category logit model with `nnet::multinom()` and reports
#' relative risk ratios with Wald intervals, the likelihood-ratio test
#' against the null model and one likelihood-ratio test per predictor.
#'
#' @param formula A formula such as `outcome ~ x1 + x2`. The first level of
#'   the outcome is the baseline category.
#' @param data A data frame.
#' @param alpha Significance level.
#' @param plot Logical; include a ggplot object.
#' @param na.rm Logical; remove missing values.
#' @param units Optional named numeric vector of plotting units for numeric
#'   predictors (see [testordinalregression()]).
#' @param labels,unitlabels Optional plot labels, see
#'   [testlogisticregression()].
#' @param term Optional character vector of term labels naming the
#'   coefficient(s) of the question; their likelihood-ratio test becomes the
#'   primary result and the omnibus test moves to
#'   `$alternative_tests$omnibus`. See [testlogisticregression()]. Default
#'   `NULL` keeps the omnibus test.
#' @return A `testflow` object with class `testflow_multinomial_regression`.
#'   `$primary_test` is the LR test of all slopes (or of `term`).
#'   `$alternative_tests` has `coefficients` (log scale, one row per
#'   `y.level` and `term`, Wald SE, z, p, CI), `relative_risk_ratios`
#'   (`rrr`, `conf.low`, `conf.high`) and `terms`, the LR test of each term
#'   against the model without it, on \eqn{(J - 1)} df per coefficient (all
#'   baseline-category slopes of the term at once). `$effect_size` is
#'   McFadden's pseudo \eqn{R^2}, with no magnitude label; the fit is in
#'   `$model`.
#' @details
#' For each non-baseline category \eqn{j},
#' \eqn{\log\{P(Y = j)/P(Y = 1)\} = \alpha_j + x^\top\beta_j}, and
#' \eqn{e^{\beta_{jk}}} is the relative risk ratio of category \eqn{j}
#' versus the baseline per unit of \eqn{x_k}.
#' @references
#' Agresti A. *Categorical Data Analysis* (3rd ed.). Wiley; 2013. Chapter 8.
#'
#' Venables WN, Ripley BD. *Modern Applied Statistics with S* (4th ed.).
#' Springer; 2002.
#' @examples
#' if (requireNamespace("nnet", quietly = TRUE)) {
#'   testmultinomialregression(Species ~ Sepal.Width, iris, plot = FALSE)
#' }
#' @export
testmultinomialregression <- function(formula, data, alpha = 0.05, plot = TRUE, na.rm = TRUE, units = NULL,
                                      labels = NULL, unitlabels = NULL, term = NULL) {
  if (!requireNamespace("nnet", quietly = TRUE)) stop("Package `nnet` is required.", call. = FALSE)
  v <- reg_vars(formula, data)
  df <- drop_missing(v$data, c(v$y, v$x), na.rm = na.rm)
  df[[v$y]] <- droplevels(as.factor(df[[v$y]]))
  if (nlevels(df[[v$y]]) < 3) stop("`", v$y, "` needs at least three levels; use testlogisticregression() for two.", call. = FALSE)
  fit <- nnet::multinom(v$f, data = df, trace = FALSE, Hess = TRUE, maxit = 1000)
  refit <- function(f) nnet::multinom(f, data = df, trace = FALSE, maxit = 1000)
  null_fit <- nnet::multinom(stats::update(v$f, . ~ 1), data = df, trace = FALSE, maxit = 1000)
  b <- stats::coef(fit); se <- matrix(sqrt(diag(stats::vcov(fit))), nrow(b), byrow = TRUE)
  wt <- wald_tab(rep(colnames(b), nrow(b)), as.vector(t(b)), as.vector(t(se)), alpha, "rrr",
                 extra = .bt(y.level = rep(rownames(b), each = ncol(b))))
  lr <- 2 * (as.numeric(stats::logLik(fit)) - as.numeric(stats::logLik(null_fit))); dd <- fit$edf - null_fit$edf
  omni <- .bt(method = "Multinomial logistic regression (likelihood-ratio test)", statistic = lr, parameter = dd,
              p.value = stats::pchisq(lr, dd, lower.tail = FALSE))
  q <- reg_question(fit, term, refit, "Multinomial logistic regression", "likelihood-ratio test", omni, v$y,
                    "baseline-category slopes")
  rrr <- wt$exp[wt$exp$term != "(Intercept)", ]
  plt <- if (plot) ratio_plot(wt$log, paste0("Relative risk ratio vs ", levels(df[[v$y]])[1], ", ", 100 * (1 - alpha),
                                            "% CI (log scale)"), v$x, unitsx(units, wt$log$term),
                              subtitle = reg_subtitle(q), labels = labels,
                              unitlabels = unitlabels) else NULL
  out <- new_testflow("multinomial_regression", "multinomial logistic regression", v$y, paste(v$x, collapse = ", "), data = df,
                      descriptives = descriptives_categorical(df, v$y),
                      assumptions = assumption_checks(check_independence_note(), assumption_check(
                        "Independence of irrelevant alternatives", "assumed",
                        "Odds between two categories do not depend on the other categories.")),
                      recommended = list(test = "Multinomial logistic regression",
                                         rationale = paste0("Unordered outcome with ", nlevels(df[[v$y]]), " categories; baseline ",
                                                            levels(df[[v$y]])[1], ".")),
                      primary_test = q$primary,
                      alternative_tests = c(list(coefficients = wt$log, relative_risk_ratios = wt$exp,
                                                 terms = reg_termtab(fit, refit)), q$alt),
                      effect_size = mcfadden_r2(fit, null_fit), plot = plt, call = match.call(),
                      subclass = "multinomial_regression")
  out$model <- fit
  out$interpretation <- make_report(out, alpha)
  out
}
