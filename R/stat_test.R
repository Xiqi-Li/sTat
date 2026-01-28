#' Compare a numeric metric between two groups (t-test or Wilcoxon)
#'
#' Performs a two-sample comparison of `value_col` across exactly two levels of
#' `group_col`, returning per-group summaries and test statistics. For Wilcoxon,
#' returns rank-biserial correlation as an effect size; for t-test, returns
#' Cohen's d and Hedges' g.
#'
#' @param dat A data frame containing the metric and grouping variables.
#' @param value_col Character scalar. Column name of the numeric metric to test.
#' @param group_col Character scalar. Column name of the grouping variable.
#' @param method Character scalar. Either `"t.test"` or `"wilcox"`.
#'
#' @return A tibble with group summaries, effect estimate, test statistic,
#'   confidence interval (when available), and effect size. In the typical valid
#'   case (exactly two groups), this is a single-row tibble. If `group_col` does
#'   not have exactly two levels after filtering, returns a tibble with a
#'   `warning` column.
#'
#' @examples
#' # compare_two_groups(df, value_col = "RankChange", group_col = "clinical_benefit", method = "wilcox")
#' @export
compare_two_groups <- function(dat,
                               value_col = "RankChange",
                               group_col = "clinical_benefit",
                               method = c("t.test", "wilcox")) {

  method <- match.arg(method)

  dat <- dat %>%
    dplyr::filter(
      !is.na(.data[[value_col]]),
      !is.na(.data[[group_col]])
    ) %>%
    dplyr::mutate(
      group = as.factor(.data[[group_col]])
    )

  if (dplyr::n_distinct(dat$group) != 2) {
    return(tibble::tibble(
      warning = "Metric skipped: grouping variable does not have exactly two levels."
    ))
  }

  levs <- levels(dat$group)
  g1 <- levs[1]
  g2 <- levs[2]

  # Per-group summaries
  grp <- dat %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(
      n      = dplyr::n(),
      mean   = mean(.data[[value_col]]),
      sd     = sd(.data[[value_col]]),
      median = median(.data[[value_col]]),
      iqr    = IQR(.data[[value_col]]),
      .groups = "drop"
    ) %>%
    tidyr::pivot_wider(
      names_from = group,
      values_from = c(n, mean, sd, median, iqr),
      names_sep = "_"
    )

  n1 <- grp[[paste0("n_", g1)]]
  n2 <- grp[[paste0("n_", g2)]]

  # --------------------
  # t-test
  # --------------------
  if (method == "t.test") {

    tt <- stats::t.test(dat[[value_col]] ~ dat$group)

    m1  <- grp[[paste0("mean_", g1)]]
    m2  <- grp[[paste0("mean_", g2)]]
    sd1 <- grp[[paste0("sd_", g1)]]
    sd2 <- grp[[paste0("sd_", g2)]]

    diff_means <- m1 - m2

    sp <- sqrt(((n1 - 1) * sd1^2 + (n2 - 1) * sd2^2) / (n1 + n2 - 2))
    cohens_d <- diff_means / sp
    J <- 1 - (3 / (4 * (n1 + n2) - 9))
    hedges_g <- J * cohens_d

    return(tibble::tibble(
      n_total = nrow(dat),

      !!paste0("n_", g1)    := n1,
      !!paste0("n_", g2)    := n2,
      !!paste0("mean_", g1) := m1,
      !!paste0("mean_", g2) := m2,

      estimate      = diff_means,
      estimate_type = "mean_difference",

      statistic  = unname(tt$statistic),
      df         = if (is.null(tt$parameter)) NA_real_ else as.numeric(unname(tt$parameter)),
      p_value    = tt$p.value,
      conf_low   = tt$conf.int[1],
      conf_high  = tt$conf.int[2],

      method     = tt$method,
      cohens_d   = cohens_d,
      hedges_g   = hedges_g
    ))
  }

  # --------------------
  # Wilcoxon
  # --------------------
  if (method == "wilcox") {

    wt <- stats::wilcox.test(
      dat[[value_col]] ~ dat$group,
      conf.int = TRUE
    )

    med1 <- grp[[paste0("median_", g1)]]
    med2 <- grp[[paste0("median_", g2)]]

    U <- unname(wt$statistic)
    rank_biserial <- 1 - (2 * U) / (n1 * n2)

    return(tibble::tibble(
      n_total = nrow(dat),

      !!paste0("n_", g1) := n1,
      !!paste0("n_", g2) := n2,
      !!paste0("median_", g1) := med1,
      !!paste0("median_", g2) := med2,

      estimate      = med1 - med2,
      estimate_type = "median_difference",

      statistic  = U,
      df         = NA_real_,
      p_value    = wt$p.value,
      conf_low   = wt$conf.int[1],
      conf_high  = wt$conf.int[2],

      method        = wt$method,
      rank_biserial = rank_biserial
    ))
  }
}

#' Add p-value adjustment to a results table
#'
#' Adds a `p_adj` column computed by `stats::p.adjust()` using the specified
#' method. Optionally performs adjustment within strata defined by `group_cols`.
#'
#' @param df A data frame containing a p-value column.
#' @param p_col Character scalar. Column name containing p-values.
#' @param method Character scalar. Any value in `p.adjust.methods` (e.g., "BH").
#' @param group_cols Character vector or NULL. If provided, p-values are adjusted
#'   within each group defined by these columns.
#'
#' @return `df` with an added `p_adj` column.
#'
#' @examples
#' # add_p_adjust(res, p_col = "p_value", method = "BH")
#' # add_p_adjust(res, p_col = "p_value", method = "BH", group_cols = c("outcome"))
#' @export
add_p_adjust <- function(df,
                         p_col = "p_value",
                         method = "BH",
                         group_cols = NULL) {

  if (length(method) != 1) stop("`method` must be a single p.adjust method.")
  method <- match.arg(method, choices = p.adjust.methods)

  if (is.null(group_cols)) {
    df %>%
      dplyr::mutate(
        p_adj = stats::p.adjust(.data[[p_col]], method = .env$method)
      )
  } else {
    df %>%
      dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) %>%
      dplyr::mutate(
        p_adj = stats::p.adjust(.data[[p_col]], method = .env$method)
      ) %>%
      dplyr::ungroup()
  }
}

#' Safe wrapper to compare two groups for a single feature
#'
#' Convenience wrapper that subsets `dat` to two selected groups, enforces
#' minimum sample sizes, handles constant-value features, and returns NA-safe
#' output.
#'
#' @param dat A data frame.
#' @param value_col Character scalar. Numeric feature column to test.
#' @param group_col Character scalar. Grouping column.
#' @param method Character scalar. Passed to `compare_two_groups()` ("wilcox" or "t.test").
#' @param groups NULL or character vector of length 2 specifying the two groups
#'   to compare. If NULL, uses the first two observed group values after filtering
#'   missingness.
#'
#' @return A tibble with test results (typically one row), with appended `n1` and
#'   `n2` sample sizes for the two groups in `groups`.
#'
#' @examples
#' # safe_compare_two_groups(df, value_col = "change_rank_TIDE", group_col = "clinical_benefit", groups = c("CB","NCB"))
#' @export
safe_compare_two_groups <- function(dat,
                                    value_col,
                                    group_col,
                                    method = "wilcox",
                                    groups = NULL) {

  d <- dat %>%
    dplyr::select(dplyr::all_of(c(value_col, group_col))) %>%
    dplyr::filter(!is.na(.data[[group_col]]), !is.na(.data[[value_col]])) %>%
    dplyr::mutate(.group = trimws(as.character(.data[[group_col]])))

  # determine which two groups to compare
  if (is.null(groups)) {
    levs <- unique(d$.group)
    if (length(levs) < 2) {
      return(tibble::tibble(
        p_value   = NA_real_,
        statistic = NA_real_,
        n1        = NA_integer_,
        n2        = NA_integer_
      ))
    }
    groups <- levs[1:2]
  } else {
    if (length(groups) != 2) stop("`groups` must be a character vector of length 2.")
    d <- d %>% dplyr::filter(.group %in% groups)
  }

  # need both groups present
  if (dplyr::n_distinct(d$.group) < 2) {
    return(tibble::tibble(
      p_value   = NA_real_,
      statistic = NA_real_,
      n1        = NA_integer_,
      n2        = NA_integer_
    ))
  }

  n_tab <- table(d$.group)
  n1 <- unname(n_tab[groups[1]])
  n2 <- unname(n_tab[groups[2]])

  # insufficient sample size
  if (is.na(n1) || is.na(n2) || n1 < 2 || n2 < 2) {
    return(tibble::tibble(
      p_value   = NA_real_,
      statistic = NA_real_,
      n1        = as.integer(n1),
      n2        = as.integer(n2)
    ))
  }

  # constant feature -> test not defined
  if (stats::sd(d[[value_col]]) == 0) {
    return(tibble::tibble(
      p_value   = NA_real_,
      statistic = NA_real_,
      n1        = as.integer(n1),
      n2        = as.integer(n2)
    ))
  }

  # run comparison safely
  out <- tryCatch(
    compare_two_groups(
      dat       = d,
      value_col = value_col,
      group_col = ".group",
      method    = method
    ),
    error = function(e) tibble::tibble(
      p_value   = NA_real_,
      statistic = NA_real_
    )
  )

  out %>%
    dplyr::mutate(
      n1 = as.integer(n1),
      n2 = as.integer(n2)
    )
}

#' Compare multiple features to multiple outcomes by association or correlation
#'
#' Computes either (i) regression associations (linear or logistic, depending on
#' outcome type) for each outcome-feature pair, optionally adjusted for `ctrlVs`,
#' or (ii) correlations for each outcome-feature pair using `rstatix::cor_test`.
#' Supports stratified analysis by `groupCol`, and multiple-testing adjustment.
#'
#' @param D A data frame containing outcomes, features, and optional covariates.
#' @param features Character vector of feature column names.
#' @param outcomes Character vector of outcome column names.
#' @param method Either `"association"` or `"correlation"`.
#' @param ctrlVs Character vector of covariate column names (or NULL).
#' @param padjMethod P-value adjustment method passed to `p.adjust()`.
#' @param padjByOutcome Logical. If TRUE, adjust within each outcome (and group, if provided).
#' @param corMethod Character. Correlation method for `rstatix::cor_test` (e.g., "pearson", "spearman").
#' @param alternative Character. Alternative hypothesis for correlation ("two.sided", "less", "greater").
#' @param binSize Integer. Number of features per bin (for correlation to reduce memory usage).
#' @param groupCol Character scalar. Column used to split the analysis (or NULL).
#'
#' @return A data frame with results per pair. For association:
#'   `outcome`, `exposure`, `coef`, `conf_low`, `conf_high`, `p_value`, `p_adj`, etc.
#'   For correlation: columns from `rstatix::cor_test` plus `p_adj` (raw p-value is `p`).
#'
#' @examples
#' # res1 <- compareFeatures(D, features = feats, outcomes = outs, method = "association", ctrlVs = c("age"))
#' # res2 <- compareFeatures(D, features = feats, outcomes = outs, method = "correlation", corMethod = "spearman")
#' @export
compareFeatures <- function(D,
                            features,
                            outcomes,
                            method = c("association", "correlation"),
                            ctrlVs = NULL,
                            padjMethod = "BH",
                            padjByOutcome = FALSE,
                            corMethod = "pearson",
                            alternative = "two.sided",
                            binSize = 500,
                            groupCol = NULL) {

  method <- match.arg(method)

  # --- sanitize column names ---
  origNames <- colnames(D)
  safeNames <- make.names(origNames, unique = TRUE)
  nameMap <- setNames(origNames, safeNames)
  colnames(D) <- safeNames

  features <- make.names(features)
  outcomes <- make.names(outcomes)
  ctrlVs <- if (!is.null(ctrlVs)) make.names(ctrlVs) else NULL
  if (!is.null(groupCol)) groupCol <- make.names(groupCol)

  nameMapFn <- function(x) ifelse(x %in% names(nameMap), unname(nameMap[x]), x)

  # -------- association helper --------
  run_assoc <- function(subD) {
    tmp_res <- data.frame()
    for (out in outcomes) {
      for (pred in features) {
        cols_to_use <- c(out, pred, ctrlVs)
        if (!all(cols_to_use %in% colnames(subD))) next

        df <- subD[, cols_to_use, drop = FALSE]

        df[[out]]  <- suppressWarnings(as.numeric(df[[out]]))
        df[[pred]] <- suppressWarnings(as.numeric(df[[pred]]))
        if (!is.null(ctrlVs)) {
          for (ctrl in ctrlVs) df[[ctrl]] <- suppressWarnings(as.numeric(df[[ctrl]]))
        }

        df <- df[complete.cases(df[, cols_to_use, drop = FALSE]), , drop = FALSE]
        if (nrow(df) < 3) next

        if (all(df[[out]] %in% c(0, 1))) {
          mod <- stats::glm(
            as.formula(paste0(out, " ~ ", paste(c(pred, ctrlVs), collapse = " + "))),
            data = df, family = stats::binomial()
          )
          s <- summary(mod)
          coef_val <- s$coefficients[2, 1]
          p_val    <- s$coefficients[2, 4]
          ci <- tryCatch(stats::confint(mod, parm = 2), error = function(e) c(NA_real_, NA_real_))
          method_str <- "logistic"
          R2_val <- NA_real_
          SD_val <- NA_real_
        } else {
          mod <- stats::lm(
            as.formula(paste0(out, " ~ ", paste(c(pred, ctrlVs), collapse = " + "))),
            data = df
          )
          s <- summary(mod)
          coef_val <- s$coefficients[2, 1]
          p_val    <- s$coefficients[2, 4]
          ci <- tryCatch(stats::confint(mod, level = 0.95)[2, ], error = function(e) c(NA_real_, NA_real_))
          method_str <- "lm"
          R2_val <- s$r.squared
          SD_val <- s$sigma
        }

        tmp_res <- rbind(tmp_res, data.frame(
          outcome   = out,
          exposure  = pred,
          n_total   = nrow(df),
          n         = nrow(df),
          coef      = coef_val,
          conf_low  = ci[1],
          conf_high = ci[2],
          p_value   = p_val,
          R2        = R2_val,
          SD_resid  = SD_val,
          method    = method_str,
          stringsAsFactors = FALSE
        ))
      }
    }
    tmp_res
  }

  # -------- correlation helper --------
  run_corr <- function(subD) {
    vars_out <- outcomes[outcomes %in% colnames(subD)]
    if (length(vars_out) == 0L) return(data.frame())

    feats_present <- features[features %in% colnames(subD)]
    if (length(feats_present) == 0L) return(data.frame())

    nCols <- length(feats_present)
    nBins <- ceiling(nCols / binSize)

    corRes <- vector("list", nBins)
    idx <- 0L

    for (i in seq_len(nBins)) {
      r1 <- (i - 1L) * binSize + 1L
      r2 <- min(i * binSize, length(feats_present))

      vars2 <- feats_present[r1:r2]
      vars2 <- setdiff(vars2, vars_out)
      if (length(vars2) == 0L) next

      df <- subD[, c(vars_out, vars2), drop = FALSE]
      for (nm in colnames(df)) df[[nm]] <- suppressWarnings(as.numeric(df[[nm]]))

      cr <- tryCatch(
        rstatix::cor_test(
          df,
          vars        = vars_out,
          vars2       = vars2,
          method      = corMethod,
          alternative = alternative,
          conf.level  = 0.95,
          use         = "pairwise.complete.obs"
        ),
        error = function(e) data.frame()
      )
      if (nrow(cr) == 0) next

      if ("n" %in% names(cr)) {
        cr <- dplyr::rename(cr, n_total = n)
      } else if ("n.obs" %in% names(cr)) {
        cr <- dplyr::rename(cr, n_total = n.obs)
      } else if (!("n_total" %in% names(cr))) {
        cr$n_total <- NA_integer_
      }

      idx <- idx + 1L
      corRes[[idx]] <- cr
    }

    if (idx == 0L) return(data.frame())
    Reduce(rbind, corRes[seq_len(idx)])
  }

  # -------- main execution --------
  res <- data.frame()

  if (method == "association") {
    if (!is.null(groupCol) && groupCol %in% colnames(D)) {
      groups <- unique(D[[groupCol]])
      for (g in groups) {
        subD <- D[D[[groupCol]] == g, , drop = FALSE]
        grp_res <- run_assoc(subD)
        if (nrow(grp_res) > 0) grp_res[[groupCol]] <- g
        res <- rbind(res, grp_res)
      }
    } else {
      res <- run_assoc(D)
    }

    if (nrow(res) > 0) {
      if (padjByOutcome) {
        group_vars <- c(if (!is.null(groupCol) && groupCol %in% colnames(res)) groupCol else NULL, "outcome")
        res <- res %>%
          dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) %>%
          dplyr::mutate(p_adj = stats::p.adjust(p_value, method = padjMethod)) %>%
          dplyr::ungroup()
      } else {
        if (!is.null(groupCol) && groupCol %in% colnames(res)) {
          res <- res %>%
            dplyr::group_by(dplyr::across(dplyr::all_of(groupCol))) %>%
            dplyr::mutate(p_adj = stats::p.adjust(p_value, method = padjMethod)) %>%
            dplyr::ungroup()
        } else {
          res$p_adj <- stats::p.adjust(res$p_value, method = padjMethod)
        }
      }
    } else {
      res$p_adj <- numeric()
    }

  } else if (method == "correlation") {
    if (!is.null(groupCol) && groupCol %in% colnames(D)) {
      groups <- unique(D[[groupCol]])
      for (g in groups) {
        subD <- D[D[[groupCol]] == g, , drop = FALSE]
        grp_res <- run_corr(subD)
        if (nrow(grp_res) > 0) grp_res[[groupCol]] <- g
        res <- rbind(res, grp_res)
      }
    } else {
      res <- run_corr(D)
    }

    if (nrow(res) > 0) {
      if (!("p" %in% names(res))) res$p <- NA_real_

      if (padjByOutcome) {
        group_vars <- c(if (!is.null(groupCol) && groupCol %in% colnames(res)) groupCol else NULL, "var1")
        res <- res %>%
          dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) %>%
          dplyr::mutate(p_adj = stats::p.adjust(p, method = padjMethod)) %>%
          dplyr::ungroup()
      } else {
        if (!is.null(groupCol) && groupCol %in% colnames(res)) {
          res <- res %>%
            dplyr::group_by(dplyr::across(dplyr::all_of(groupCol))) %>%
            dplyr::mutate(p_adj = stats::p.adjust(p, method = padjMethod)) %>%
            dplyr::ungroup()
        } else {
          res$p_adj <- stats::p.adjust(res$p, method = padjMethod)
        }
      }
    } else {
      res$p_adj <- numeric()
    }
  }

  # -------- map back original column names --------
  if ("outcome" %in% colnames(res)) res$outcome <- nameMapFn(res$outcome)
  if ("exposure" %in% colnames(res)) res$exposure <- nameMapFn(res$exposure)
  if ("var1" %in% colnames(res))    res$var1    <- nameMapFn(res$var1)
  if ("var2" %in% colnames(res))    res$var2    <- nameMapFn(res$var2)

  res
}

#' Wilcoxon comparisons for multi-group designs (pairwise and one-vs-rest)
#'
#' Computes Wilcoxon rank-sum tests for:
#' (i) all pairwise group comparisons; and/or
#' (ii) one-vs-rest comparisons for each group vs all others pooled.
#'
#' Returns tidy outputs with per-side sample sizes, medians/IQRs, median
#' difference (group - comparator), and rank-biserial correlation effect size.
#'
#' @param dat A data frame.
#' @param value_col Character scalar. Numeric metric column.
#' @param group_col Character scalar. Grouping column (>=2 groups required).
#' @param mode Character vector indicating which analyses to run:
#'   `"pairwise"`, `"one_vs_rest"`, or both.
#' @param p_adjust_method Character scalar. P-value adjustment method for
#'   `stats::p.adjust()` applied within each `mode`.
#' @param min_n Integer. Minimum samples required per side of a comparison.
#'
#' @return A tibble with one row per comparison, including:
#'   `mode`, `group1`, `group2`, `n1`, `n2`, `median_1`, `median_2`, `iqr_1`,
#'   `iqr_2`, `estimate` (median difference), `statistic` (W), `p_value`,
#'   `p_adj`, and `rank_biserial`.
#'
#' @examples
#' # compare_multi_groups_wilcox(df, value_col = "RankChange", group_col = "EIScat",
#' #                            mode = c("one_vs_rest","pairwise"), p_adjust_method = "BH")
#' @export
compare_multi_groups_wilcox <- function(dat,
                                        value_col,
                                        group_col,
                                        mode = c("one_vs_rest", "pairwise"),
                                        p_adjust_method = "BH",
                                        min_n = 2) {
  mode <- match.arg(mode, choices = c("one_vs_rest", "pairwise"), several.ok = TRUE)
  p_adjust_method <- match.arg(p_adjust_method, choices = p.adjust.methods)

  d <- dat %>%
    dplyr::filter(!is.na(.data[[value_col]]), !is.na(.data[[group_col]])) %>%
    dplyr::mutate(.group = as.factor(.data[[group_col]]))

  ng <- dplyr::n_distinct(d$.group)
  if (ng < 2) {
    return(tibble::tibble(
      warning = "Metric skipped: grouping variable has fewer than 2 levels after filtering."
    ))
  }

  # group summaries for quick lookup
  summ <- d %>%
    dplyr::group_by(.group) %>%
    dplyr::summarise(
      n = dplyr::n(),
      median = stats::median(.data[[value_col]]),
      iqr = stats::IQR(.data[[value_col]]),
      .groups = "drop"
    )

  groups <- levels(d$.group)
  out_list <- list()

  # ---------- one vs rest ----------
  if ("one_vs_rest" %in% mode) {
    ov_list <- list()
    k <- 0L
    for (g in groups) {
      d2 <- d %>%
        dplyr::mutate(
          .g2 = dplyr::if_else(.group == g, as.character(g), "REST"),
          .g2 = factor(.g2, levels = c(as.character(g), "REST"))
        )

      n_tab <- table(d2$.g2)
      n1 <- unname(n_tab[as.character(g)])
      n2 <- unname(n_tab["REST"])
      if (is.na(n1) || is.na(n2) || n1 < min_n || n2 < min_n) next
      if (stats::sd(d2[[value_col]]) == 0) next

      wt <- stats::wilcox.test(d2[[value_col]] ~ d2$.g2, conf.int = TRUE)

      med1 <- summ$median[summ$.group == g]
      iqr1 <- summ$iqr[summ$.group == g]

      # rest summary from raw
      rest_vals <- d2[[value_col]][d2$.g2 == "REST"]
      med2 <- stats::median(rest_vals)
      iqr2 <- stats::IQR(rest_vals)

      W <- unname(wt$statistic)
      rbc <- 1 - (2 * W) / (n1 * n2)

      k <- k + 1L
      ov_list[[k]] <- tibble::tibble(
        mode = "one_vs_rest",
        group1 = as.character(g),
        group2 = "REST",
        n1 = as.integer(n1),
        n2 = as.integer(n2),
        median_1 = med1,
        median_2 = med2,
        iqr_1 = iqr1,
        iqr_2 = iqr2,
        estimate = med1 - med2,
        estimate_type = "median_difference",
        statistic = W,
        p_value = wt$p.value,
        conf_low = wt$conf.int[1],
        conf_high = wt$conf.int[2],
        method = wt$method,
        rank_biserial = rbc
      )
    }

    ov <- if (length(ov_list)) dplyr::bind_rows(ov_list) else tibble::tibble()
    if (nrow(ov) > 0) ov$p_adj <- stats::p.adjust(ov$p_value, method = p_adjust_method)
    out_list[["one_vs_rest"]] <- ov
  }

  # ---------- pairwise ----------
  if ("pairwise" %in% mode) {
    pw_list <- list()
    k <- 0L
    for (i in seq_len(length(groups) - 1L)) {
      for (j in (i + 1L):length(groups)) {
        g1 <- groups[i]
        g2 <- groups[j]

        d2 <- d %>%
          dplyr::filter(.group %in% c(g1, g2)) %>%
          { droplevels(.) }

        n_tab <- table(d2$.group)
        n1 <- unname(n_tab[g1])
        n2 <- unname(n_tab[g2])
        if (is.na(n1) || is.na(n2) || n1 < min_n || n2 < min_n) next
        if (stats::sd(d2[[value_col]]) == 0) next

        wt <- stats::wilcox.test(d2[[value_col]] ~ d2$.group, conf.int = TRUE)

        med1 <- summ$median[summ$.group == g1]
        med2 <- summ$median[summ$.group == g2]
        iqr1 <- summ$iqr[summ$.group == g1]
        iqr2 <- summ$iqr[summ$.group == g2]

        W <- unname(wt$statistic)
        rbc <- 1 - (2 * W) / (n1 * n2)

        k <- k + 1L
        pw_list[[k]] <- tibble::tibble(
          mode = "pairwise",
          group1 = as.character(g1),
          group2 = as.character(g2),
          n1 = as.integer(n1),
          n2 = as.integer(n2),
          median_1 = med1,
          median_2 = med2,
          iqr_1 = iqr1,
          iqr_2 = iqr2,
          estimate = med1 - med2,
          estimate_type = "median_difference",
          statistic = W,
          p_value = wt$p.value,
          conf_low = wt$conf.int[1],
          conf_high = wt$conf.int[2],
          method = wt$method,
          rank_biserial = rbc
        )
      }
    }

    pw <- if (length(pw_list)) dplyr::bind_rows(pw_list) else tibble::tibble()
    if (nrow(pw) > 0) pw$p_adj <- stats::p.adjust(pw$p_value, method = p_adjust_method)
    out_list[["pairwise"]] <- pw
  }

  dplyr::bind_rows(out_list)
}

#' get t-test result by group, pairwise
#'
#' get t-test result by group, pairwise
#' @param dataMatrix The data matrix
#' @param classVector vector matching column names to categories
#' @return A data frame of mean differences and p-values
#' @export
performTtestsAllClassesEachPair <- function(dataMatrix, classVector) {
  if (ncol(dataMatrix) != length(classVector)) {
    stop("Number of columns of data matrix must be equal to the length of the class vector")
  }
  possibleClasses = unique(classVector)
  nClasses = length(possibleClasses)

  allPValues = NULL
  allDiffMeans = NULL
  names = NULL
  for (i in 1:(nClasses - 1)) {
    for (j in (i + 1):nClasses) {
      class1 = possibleClasses[i]
      class2 = possibleClasses[j]
      names = c(names, paste(class1, class2, sep = "."))
      result = performTtestsAllRows(dataMatrix[, classVector == class1],
                                    dataMatrix[, classVector == class2])
      allPValues = cbind(allPValues, result[, 1])
      allDiffMeans = cbind(allDiffMeans, result[, 2] - result[, 3])
    }
  }
  colnames(allPValues) = names
  colnames(allDiffMeans) = names
  result = list(allPValues, allDiffMeans)
  names(result) = c("P.Values", "Difference.Between.Means")
  return(result)
}

#' get t-test result
#'
#' get t-test result by group, one versus the rest
#' @param dataMatrix The data matrix
#' @param classVector vector matching column names to categories
#' @return A data frame of mean differences and p-values
#' @export
performTtestsAllClassesOneVsRest <- function(dataMatrix, classVector) {
  if (ncol(dataMatrix) != length(classVector)) {
    stop("Number of columns of data matrix must be equal to the length of the class vector")
  }
  possibleClasses = unique(classVector)
  nClasses = length(possibleClasses)

  allPvalues = matrix(NA, nrow = nrow(dataMatrix), ncol = nClasses)
  allDiffMeans = matrix(NA, nrow = nrow(dataMatrix), ncol = nClasses)
  colnames(allPvalues) = possibleClasses
  rownames(allPvalues) = rownames(dataMatrix)
  colnames(allDiffMeans) = possibleClasses
  rownames(allDiffMeans) = rownames(dataMatrix)

  for (i in 1:nClasses) {
    class = possibleClasses[i]
    resultTest = performTtestsAllRows(dataMatrix[, classVector == class],
                                      dataMatrix[, classVector != class])
    allPvalues[, i] = resultTest[, 1]
    allDiffMeans[, i] = resultTest[, 2] - resultTest[, 3]
  }
  result = list(allPvalues, allDiffMeans)
  names(result) = c("P.Values", "Difference.Between.Means")
  return(result)
}

#' get t-test result
#'
#' perform profile-wise t-test by row
#' @param dataGroup1 The group 1 data matrix. Feature by row, sample by column.
#' @param dataGroup2 The group 2 data matrix. Feature by row, sample by column.
#' @return A data frame of mean differences and p-values
#' @export
performTtestsAllRows <- function(dataGroup1, dataGroup2) {
  nGroup1 = ncol(dataGroup1)
  nGroup2 = ncol(dataGroup2)
  dataAll = cbind(dataGroup1, dataGroup2)

  tTestWithErrorHandling = function(x) {
    if (nGroup1 == 1) {
      testResult = try(stats::t.test(mu = unlist(x[1:nGroup1]),
                                     x[(nGroup1 + 1):(nGroup1 + nGroup2)]), silent = TRUE)
      if (is.character(testResult)) {
        warning(testResult)
        c(NA, NA, NA)
      } else {
        c(testResult$p.value, unlist(x[1:nGroup1]), testResult$estimate)
      }

    } else if (nGroup2 == 1) {
      testResult = try(stats::t.test(x[1:nGroup1],
                                     mu = unlist(x[(nGroup1 + 1):(nGroup1 + nGroup2)])), silent = TRUE)
      if (is.character(testResult)) {
        warning(testResult)
        c(NA, NA, NA)
      } else {
        c(testResult$p.value, testResult$estimate, unlist(x[(nGroup1 + 1):(nGroup1 + nGroup2)]))
      }
    } else {
      testResult = try(stats::t.test(x[1:nGroup1],
                                     x[(nGroup1 + 1):(nGroup1 + nGroup2)]), silent = TRUE)
      if (is.character(testResult)) {
        warning(testResult)
        c(NA, NA, NA)
      } else {
        c(testResult$p.value, testResult$estimate)
      }
    }
  }

  results = matrix(unlist(apply(dataAll, 1, tTestWithErrorHandling)), ncol = 3, byrow = TRUE)
  colnames(results) = c("P.value", "Mean.group.1", "Mean.group.2")
  rownames(results) = rownames(dataGroup1)
  results
}
