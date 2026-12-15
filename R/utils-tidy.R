new_testflow <- function(
  workflow,
  design,
  outcome = NULL,
  group = NULL,
  id = NULL,
  data = NULL,
  descriptives = NULL,
  assumptions = NULL,
  recommended = NULL,
  primary_test = NULL,
  alternative_tests = NULL,
  posthoc = NULL,
  effect_size = NULL,
  interpretation = NULL,
  plot = NULL,
  call = NULL,
  subclass = NULL
) {
  x <- list(
    workflow = workflow,
    design = design,
    outcome = outcome,
    group = group,
    id = id,
    data = data,
    descriptives = descriptives,
    assumptions = if (is.data.frame(assumptions) && "p" %in% names(assumptions)) assumption_checks(assumptions) else assumptions,
    recommended = recommended,
    primary_test = bt_if_df(add_effect_size_result(primary_test, effect_size)),
    alternative_tests = if (is.list(alternative_tests) && !is.data.frame(alternative_tests))
      lapply(alternative_tests, bt_if_df) else bt_if_df(alternative_tests),
    posthoc = posthoc,
    effect_size = effect_size,
    interpretation = interpretation,
    plot = plot,
    call = call
  )

  class(x) <- c(paste0("testflow_", subclass %||% workflow), "testflow")
  x
}

# broom::tidy() returns tibbles; every stored table is a basetable.
bt_if_df <- function(x) if (is.data.frame(x) && !inherits(x, "basetable")) .as_bt(x) else x

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

# basetable/base-R replacements for purrr::map_dfr()/purrr::imap_dfr(): map
# (or index-map) .f over .x and row-bind the results, matching purrr's
# silent drop of NULL results (basetable::rbindfill() already drops NULLs).
.map_dfr <- function(.x, .f, ...) {
  .rbind_rows(basetable::map(.x, .f, ...))
}

.imap_dfr <- function(.x, .f) {
  idx <- if (!is.null(names(.x))) names(.x) else seq_along(.x)
  .rbind_rows(basetable::traverse(list(.x, idx), .f))
}

# Row-bind data frames like dplyr::bind_rows(). basetable::rbindfill() stops on
# any column type mismatch; before binding, widen only the safe cases:
# integer + double -> double (e.g. median() is integer for an odd-sized group
# and double for an even-sized one), and all-NA logical columns -> the type of
# the other inputs. Other mismatches (e.g. numeric vs character) still error.
.rbind_rows <- function(...) {
  dfs <- list(...)
  if (length(dfs) == 1L && is.list(dfs[[1]]) && !is.data.frame(dfs[[1]])) dfs <- dfs[[1]]
  dfs <- Filter(Negate(is.null), dfs)
  if (length(dfs) == 0L) return(.bt())
  cols <- unique(unlist(lapply(dfs, names)))
  for (col in cols) {
    has <- vapply(dfs, function(d) col %in% names(d), logical(1))
    vals <- lapply(dfs[has], `[[`, col)
    all_na_lgl <- vapply(vals, function(v) is.logical(v) && all(is.na(v)), logical(1))
    types <- unique(vapply(vals[!all_na_lgl], typeof, character(1)))
    target <- if (length(types) == 0L) {
      NULL
    } else if (all(types %in% c("integer", "double")) && length(types) == 2L) {
      "double"
    } else if (length(types) == 1L && any(all_na_lgl)) {
      types
    } else {
      NULL
    }
    if (is.null(target)) next
    idx <- which(has)
    for (i in idx) {
      v <- dfs[[i]][[col]]
      if (is.factor(v) || inherits(v, c("Date", "POSIXt"))) next
      if (target == "double" && is.integer(v)) {
        dfs[[i]][[col]] <- as.double(v)
      } else if (is.logical(v) && all(is.na(v)) && target != "logical") {
        dfs[[i]][[col]] <- as.vector(v, mode = target)
      }
    }
  }
  .as_bt(basetable::rbindfill(dfs, fill = TRUE))
}

# tidyr::pivot_longer() replacement for the simple "melt these columns, keep
# everything else as id columns" case used throughout this package (no
# multi-value-column / names_pattern features).
.pivot_longer_simple <- function(df, cols, names_to, values_to) {
  id_cols <- setdiff(names(df), cols)
  n <- nrow(df)
  k <- length(cols)
  row_idx <- rep(seq_len(n), each = k)
  id_part <- df[row_idx, id_cols, drop = FALSE]
  name_part <- rep(cols, times = n)
  value_cols <- df[, cols, drop = FALSE]
  value_part <- do.call(c, lapply(seq_len(n), function(i) unlist(value_cols[i, ], use.names = FALSE)))
  out <- cbind(id_part, stats::setNames(
    data.frame(name_part, value_part, stringsAsFactors = FALSE),
    c(names_to, values_to)
  ))
  rownames(out) <- NULL
  .as_bt(out)
}

primary_p <- function(x) {
  if (is.null(x$primary_test$p.value)) NA_real_ else unname(x$primary_test$p.value[[1]])
}

primary_statistic <- function(x) {
  if (is.null(x$primary_test$statistic)) NA_real_ else unname(x$primary_test$statistic[[1]])
}

primary_df <- function(x) primary_dfs(x)[1]

# Numerator and denominator df of the primary test (Welch ANOVA, F tests: num.df/den.df or
# parameter/df.error); the second is NA for single-df tests.
primary_dfs <- function(t) {
  if (!is.null(t$primary_test)) t <- t$primary_test
  one <- function(nm) if (nm %in% names(t)) unname(t[[nm]][[1]]) else NA_real_
  first <- function(...) { v <- c(...); if (all(is.na(v))) NA_real_ else v[!is.na(v)][1] }
  c(first(one("parameter"), one("num.df")), first(one("den.df"), one("df.error")))
}

# Statistic, df and p of the primary test as text, e.g. "t(33.10) = 1.50, p = .143". F tests carry both
# df (num.df or parameter, then den.df or df.error); other tests carry a single `parameter`.
# A `statistic.label` column names the statistic (no df; counts print as integers); a one-sided test that
# stores its signed `z` (log-rank) prints z.
primary_text <- function(x) {
  t <- x$primary_test; stat <- primary_statistic(x); p <- pstr(primary_p(x))
  z <- first_or_na(t$z); lab <- first_or_na(t$statistic.label)
  if (!is.na(z) && !identical(first_or_na(t$alternative), "two.sided")) return(paste0(stat_text("z", z), ", ", p))
  if (!is.na(lab) && !is.na(stat))
    return(paste0(lab, " = ", if (stat == round(stat)) format_count(stat) else format_stat(stat), ", ", p))
  sym <- stat_symbol(x$recommended$test %||% x$recommended)
  df <- switch(sym, "F" = primary_dfs(x), "t" = , "Q" = , "chi-square" = primary_dfs(x)[1])
  paste0(if (!is.na(stat)) paste0(stat_text(sym, stat, df), ", "), p)
}

primary_ci <- function(x) {
  if (is.null(x$primary_test$conf.low) || is.null(x$primary_test$conf.high)) {
    return(c(NA_real_, NA_real_))
  }
  c(x$primary_test$conf.low[[1]], x$primary_test$conf.high[[1]])
}

# CI level label; a `conf.level` column in primary_test overrides the 95% default. An interval with
# one infinite bound (non-inferiority) is labelled one-sided.
primary_ci_level_text <- function(x) {
  t <- if (!is.null(x$primary_test)) x$primary_test else x
  lvl <- if ("conf.level" %in% names(t)) t[["conf.level"]][[1]] else NA
  ci <- c(first_or_na(t$conf.low), first_or_na(t$conf.high))
  paste0(if (is.na(lvl)) "95" else format(100 * lvl), "%", if (sum(is.infinite(ci)) == 1) " one-sided")
}

primary_h0 <- function(x) {
  if (is.null(x$primary_test$null_hypothesis)) NA_character_ else x$primary_test$null_hypothesis[[1]]
}

# Fisher's exact test that does not crash on large tables: when the exact
# network algorithm runs out of workspace (FEXACT error), fall back to a
# Monte Carlo p-value (B = 10000) and say so in the method label.
.fisher_safe <- function(tab) {
  res <- tryCatch(stats::fisher.test(tab), error = function(e) NULL)
  if (!is.null(res)) return(res)
  res <- stats::fisher.test(tab, simulate.p.value = TRUE, B = 10000)
  res$method <- "Fisher exact test (Monte Carlo p-value, B = 10000)"
  res
}

# Shapiro-Wilk on model residuals with the same guards as check_normality():
# "not enough data" below 3 observations, "not checked" above 5000
# (stats::shapiro.test() errors outside 3..5000).
.residual_normality <- function(resid, alpha, ok_text, bad_text) {
  resid <- resid[!is.na(resid)]
  n <- length(resid)
  if (n < 3 || n > 5000) {
    return(assumption_check(
      "Normality of residuals",
      if (n < 3) "not enough data" else "not checked",
      if (n < 3) "Too few observations for a useful normality check." else "Shapiro-Wilk is not used for n > 5000; inspect the residual Q-Q plot instead.",
      method = "Shapiro-Wilk", statistic = NA_real_, p_value = NA_real_
    ))
  }
  test <- stats::shapiro.test(resid)
  assumption_check(
    "Normality of residuals",
    ifelse(test$p.value >= alpha, "acceptable", "not acceptable"),
    ifelse(test$p.value >= alpha, ok_text, bad_text),
    method = "Shapiro-Wilk",
    statistic = unname(test$statistic),
    p_value = test$p.value
  )
}

# .bt() replacement returning a basetable. Columns are evaluated in
# order, so later columns can use earlier ones; NULL columns are dropped,
# length-one values are recycled, list values become list-columns and names
# are kept as given.
.bt <- function(...) {
  dots <- as.list(substitute(list(...)))[-1L]
  nms <- names(dots) %||% rep("", length(dots))
  env <- new.env(parent = parent.frame())
  cols <- list()
  for (i in seq_along(dots)) {
    val <- eval(dots[[i]], env)
    if (is.null(val)) next
    if (!nzchar(nms[i])) {
      if (!is.data.frame(val)) stop("All columns must be named.", call. = FALSE)
      for (nm in names(val)) {
        cols[[nm]] <- val[[nm]]
        assign(nm, val[[nm]], envir = env)
      }
      next
    }
    cols[[nms[i]]] <- val
    assign(nms[i], val, envir = env)
  }
  .bt_list(cols)
}

# .bt_row() replacement: one row from a named list of scalars.
.bt_row <- function(x) {
  .bt_list(lapply(x, function(v) if (length(v) == 1L) v else list(v)))
}

# Build a basetable from a named list of columns (tibble recycling rules).
.bt_list <- function(cols) {
  if (length(cols) == 0L) return(basetable::asbasetable(data.frame()))
  lens <- vapply(cols, function(v) if (is.data.frame(v)) nrow(v) else length(v), integer(1))
  n <- if (any(lens != 1L)) max(lens[lens != 1L]) else 1L
  bad <- names(cols)[!lens %in% c(1L, n)]
  if (length(bad)) {
    stop("Columns must have compatible sizes: ", paste(bad, collapse = ", "), call. = FALSE)
  }
  cols <- lapply(cols, function(v) {
    if (length(v) == 1L && n != 1L) v <- rep(v, n)
    if (is.list(v) && !is.data.frame(v)) I(v) else v
  })
  out <- data.frame(cols, stringsAsFactors = FALSE, check.names = FALSE)
  if (n == 0L) out <- out[0, , drop = FALSE]
  .as_bt(out)
}

# .as_bt() replacement for data frames.
.as_bt <- function(x) {
  x <- as.data.frame(x, stringsAsFactors = FALSE, optional = TRUE)
  for (nm in names(x)) {
    if (inherits(x[[nm]], "AsIs")) class(x[[nm]]) <- setdiff(class(x[[nm]]), "AsIs")
  }
  rownames(x) <- NULL
  basetable::asbasetable(x)
}
