#' Test paired categorical measurements
#' @param data A data frame.
#' @param before Before categorical column.
#' @param after After categorical column.
#' @param alpha Significance level.
#' @param plot Logical; include a ggplot object.
#' @param na.rm Logical; remove missing values.
#' @param correct Logical; apply the continuity correction in McNemar's test,
#'   \eqn{\chi^2 = (|b - c| - 1)^2 / (b + c)}, where `b` and `c` are the
#'   discordant counts. Defaults to `TRUE` (as in [stats::mcnemar.test()]);
#'   `FALSE` gives the uncorrected \eqn{(b - c)^2 / (b + c)}. Ignored when
#'   `exact = TRUE`.
#' @param exact Logical; if `TRUE`, run the exact McNemar test: a two-sided
#'   binomial test of \eqn{n_{01}} successes in \eqn{n_{01} + n_{10}}
#'   discordant pairs with probability 1/2 (`stats::binom.test()`, as
#'   `exact2x2::mcnemar.exact()`). Default `FALSE` (chi-square McNemar test).
#' @details
#' Both columns are recoded on their common set of levels, so the table of
#' pairs is always square. With levels `l1`, `l2` (second level = the
#' "event"), \eqn{n_{01}} counts pairs `l1` before and `l2` after, and
#' \eqn{n_{10}} the reverse. The null hypothesis is marginal homogeneity: the
#' proportion of `l2` is the same before and after.
#'
#' `$effect_size` has two rows. The marginal difference
#' \eqn{d = (n_{01} - n_{10})/n}, the proportion of `l2` after minus before,
#' with the Wald interval \eqn{d \pm z \sqrt{(n_{01} + n_{10})/n - d^2} / \sqrt{n}}
#' (Agresti 2013, Sec. 11.1). The discordant (conditional) odds ratio
#' \eqn{n_{01}/n_{10}} with the exact interval obtained from the
#' Clopper-Pearson interval \eqn{(p_L, p_U)} of \eqn{n_{01}/(n_{01} + n_{10})}
#' as \eqn{p/(1 - p)} (same as `exact2x2::mcnemar.exact()`).
#' @return A `testflow` object with class `testflow_paired_categorical`. The
#' object is a list containing the cleaned paired categorical data, categorical
#' descriptives, assumption checks, McNemar test result with null hypothesis,
#' discordant-pair table, effect sizes, optional `ggplot`, original call, and
#' report text.
#' @references
#' McNemar, Q. (1947). Note on the sampling error of the difference between
#' correlated proportions or percentages. \emph{Psychometrika}, 12(2), 153-157.
#'
#' Agresti, A. (2013). \emph{Categorical Data Analysis} (3rd ed.). Wiley.
#' @export
testpairedcategorical <- function(data, before, after, alpha = 0.05, plot = TRUE, na.rm = TRUE, correct = TRUE,
                                  exact = FALSE) {
  before_nm <- rlang::as_name(rlang::ensym(before)); after_nm <- rlang::as_name(rlang::ensym(after))
  df <- drop_missing(data, c(before_nm, after_nm), na.rm = na.rm)
  b <- df[[before_nm]]; a <- df[[after_nm]]
  lv <- if (is.factor(b) || is.factor(a)) union(lvls(b), lvls(a)) else sort(unique(c(b, a)))
  tab <- table(factor(b, lv), factor(a, lv))
  is22 <- all(dim(tab) == 2)
  warn_if(!is22, "McNemar's test requires a 2x2 table; the current input is not a binary paired design.")
  n01 <- if (is22) tab[1, 2] else NA_integer_; n10 <- if (is22) tab[2, 1] else NA_integer_
  discordant <- n01 + n10
  ex <- if (is22 && discordant > 0) stats::binom.test(n01, discordant, conf.level = 1 - alpha)
  label <- if (exact) "Exact McNemar test (binomial)" else "McNemar test"
  test <- if (exact) structure(list(statistic = c(n01 = n01), parameter = c(discordant = discordant),
                                    p.value = if (is.null(ex)) NA_real_ else ex$p.value, method = label),
                               class = "htest") else stats::mcnemar.test(tab, correct = correct)
  disc <- .bt(before_only = n10, after_only = n01)
  n <- sum(tab); d <- (n01 - n10) / n; z <- stats::qnorm(1 - alpha / 2)
  hw <- z * sqrt(max(discordant / n - d^2, 0) / n); orci <- if (is.null(ex)) c(NA, NA) else ex$conf.int / (1 - ex$conf.int)
  ev <- lv[min(2, length(lv))]
  effect <- .bt(name = c(paste0("Marginal difference, ", ev, " after - before"), "Discordant odds ratio (exact CI)"),
                estimate = c(d, n01 / n10), conf.low = c(d - hw, orci[1]), conf.high = c(d + hw, orci[2]),
                magnitude = NA_character_)
  h0 <- if (is22) paste0("H0: the proportion of ", ev, " is the same at ", before_nm, " and ", after_nm,
                         " (marginal homogeneity).") else
    paste0("H0: the paired table of ", before_nm, " and ", after_nm, " is symmetric.")
  plt <- if (plot) {
    # The 2 x 2 table of pairs: McNemar's test uses only the two off-diagonal (discordant) cells.
    td <- as.data.frame(tab, stringsAsFactors = FALSE); names(td) <- c("b", "a", "n")
    td$b <- factor(td$b, rev(rownames(tab))); td$a <- factor(td$a, colnames(tab))
    td$cell <- ifelse(as.character(td$b) == as.character(td$a), "same", ifelse(as.integer(factor(td$b, rownames(tab))) <
                      as.integer(td$a), "up", "down"))
    ggplot2::ggplot(td, ggplot2::aes(x = .data$a, y = .data$b, fill = .data$cell)) +
      ggplot2::geom_tile(colour = "white", linewidth = 1) +
      ggplot2::geom_text(ggplot2::aes(label = .data$n, colour = .data$cell == "same"), size = 4.5) +
      ggplot2::scale_fill_manual(values = c(same = "grey92", up = TFCOL[["a1"]], down = TFCOL[["a2"]]), guide = "none") +
      ggplot2::scale_colour_manual(values = c(`TRUE` = "grey15", `FALSE` = "white"), guide = "none") +
      ggplot2::coord_fixed() +
      ggplot2::labs(subtitle = plot_subtitle(label, test),
                    caption = "Coloured cells: discordant pairs (the only ones McNemar's test uses).",
                    x = after_nm, y = before_nm) +
      tftheme() + ggplot2::theme(panel.grid = ggplot2::element_blank())
  } else NULL
  discordant_message <- if (is.na(discordant)) {
    "Discordant pairs could not be counted."
  } else if (exact) {
    "Exact binomial test on the discordant pairs; no large-sample approximation needed."
  } else if (discordant >= 10) {
    "Discordant pairs are adequate for the McNemar approximation."
  } else {
    "Small numbers of discordant pairs favor the exact McNemar test (exact = TRUE)."
  }
  out <- new_testflow("paired_categorical", "paired categorical measurements", paste(before_nm, after_nm, sep = " -> "), data = df, descriptives = descriptives_categorical(df, c(before_nm, after_nm)), assumptions = assumption_checks(assumption_check("Paired binary measurements", "assumed", "Same subjects should be measured twice."), assumption_check("Discordant pairs", ifelse(is.na(discordant) || exact || discordant >= 10, "acceptable", "warning"), discordant_message, details = paste0("discordant = ", discordant))), recommended = list(test = label), primary_test = add_null_hypothesis(safe_tidy_htest(test, label), h0), alternative_tests = list(discordant_pairs = disc), effect_size = effect, plot = plt, call = match.call(), subclass = "paired_categorical")
  out$interpretation <- make_report(out, alpha)
  out
}
