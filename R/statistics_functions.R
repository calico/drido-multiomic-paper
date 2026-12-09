#' Linear mixed modeling
#'
#' @description
#' This function trains a linear mixed model through \code{lmer} as specified
#'
#' @param data_use a dataframe with \code{value_var} numeric values
#' corresponding to the feature identified by \code{feature_id_test},
#' containing columns associated with covariates in \code{forms_to_test}
#' @param feature_id_test name of feature being tested. This is not a string
#' for filtering, but is used for print messages during model running. Helpful
#' when model fitting features in parallel
#' @param forms_to_test formulates to test, as character vector. Only include
#' covariates to the right of the tilde
#' @param value_var column names of dependent values, as a string. Defaults to
#' \code{norm_abundance} and is pasted to the left of the tilde in the formula
#' @param n_samples number of unique samples in experiment. Defaults to
#' \code{NULL} to ignore parameter.
#' @param n_sample_threshold percent of \code{n_samples} below which model
#' fitting will skip. Defaults to 0.1 for 10%.
#' @param model_type type of model to run, one of \code{"mixed"} for
#' \code{lmer()} fit, or \code{"simple"} for \code{lm()} fit
#'
#' @importFrom magrittr %>%
#'
#' @returns a dataframe containing the feature_id, model_term, model, coef,
#' se_coef, p_value_coef, t_value, and AIC of the model fit
#'
#' @export
lmer_multi_formula <- function(data_use,
                               feature_id_test,
                               forms_to_test,
                               value_var = "norm_abundance",
                               n_samples = NULL,
                               n_sample_threshold = 0.1,
                               model_type = "mixed",
                               center_data = TRUE,
                               verbose = TRUE) {
  checkmate::assertNumeric(data_use[[value_var]])

  # Initialized empty dataframe
  da <- data.frame()

  # Drop NA values and center, if assigned
  dfx <- data_use %>%
    tidyr::drop_na(!!rlang::sym(value_var))

  if (center_data) {
    dfx <- dfx %>%
      dplyr::mutate(!!rlang::sym(value_var) := as.numeric(
        scale(!!rlang::sym(value_var),
          scale = FALSE,
          center = TRUE
        )
      ))
  }

  # If there is no data or if data is only present in < n_sample_threshold
  # percent of n_samples, skip modeling
  if (nrow(dfx) == 0) {
    if (verbose) {
      print(paste0(
        "For feature_id ", feature_id_test,
        ", skipping modeling; no data points"
      ))
    }
    return(da)
  }
  if (!is.null(n_samples)) {
    if (nrow(dfx) < n_samples * n_sample_threshold) {
      if (verbose) {
        print(paste0(
          "For feature_id ", feature_id_test,
          paste0(
            ", skipping modeling; data present in < ",
            as.character(n_sample_threshold * 100), " % of samples"
          )
        ))
      }
      return(da)
    }
  }

  # Run analysis through all formulas
  for (f_use in forms_to_test) {
    for (v in all.vars(as.formula(f_use))) {
      if (v %in% colnames(dfx) && (all(is.na(dfx[[v]])) || length(unique(na.omit(dfx[[v]]))) < 2)) {
        f_use <- gsub(paste0(v, " \\+"), "", f_use)
        if (verbose) message("Dropped rank-deficient term: ", v)
      }
    }

    if (model_type == "mixed") {
      # If only one data point per mouse id, change random intercept to
      # generation_wave
      # Will skip if these columns are not in dataframe (for DO-CR)
      # Use complete cases for all formula variables so the check matches
      # what lmer will actually fit on (lmer drops rows with NA covariates)
      if (!grepl("generation_wave", f_use) && all(c("mouse_id", "generation_wave") %in% colnames(dfx))) {
        formula_vars <- intersect(all.vars(as.formula(f_use)), colnames(dfx))
        dfx_complete <- tidyr::drop_na(dfx, dplyr::any_of(formula_vars))
        if (length(unique(dfx_complete$mouse_id)) >= nrow(dfx_complete)) {
          f_use <- gsub("mouse_id", "generation_wave", f_use)
          if (verbose) {
            print(paste0(
              "For feature_id ", feature_id_test, ", formula ",
              f_use, ", random intercept changed to generation_wave"
            ))
          }
        }
      }

      # Run linear mixed model on data subset, for each formula
      model1 <- tryCatch(
        suppressMessages(lmerTest::lmer(formula = f_use, data = dfx)),
        error = function(e) {
          if (verbose) warning(paste0("Model failed for ", feature_id_test, " (", f_use, "): ", e$message))
          return(NULL)
        }
      )
      if (is.null(model1)) next

      # Extract model summary data, including coefficient
      # P-values derived from the lmerTest library
      dfc <- as.data.frame(coef(summary(model1)))
      colnames(dfc) <- c("coef", "se_coef", "df", "t_value", "p_value_coef")


      # Test effect of entire fixed term (type II ignores interaction effects)
      type_use <- if (grepl("baseline", f_use)) "III" else "II"
      ftest_df <- anova(model1, type = type_use) %>%
        as.data.frame() %>%
        tibble::rownames_to_column(var = "anova_term") %>%
        dplyr::select(anova_term,
          sum_sq = `Sum Sq`,
          F_value = `F value`, p_value_anova = `Pr(>F)`
        )

      # Map each coefficient to its parent term
      term_mapping <- model.matrix(model1) %>%
        attr("assign") %>%
        setNames(colnames(model.matrix(model1))) %>%
        tibble::enframe(name = "model_term", value = "term_idx") %>%
        dplyr::filter(term_idx > 0) %>% # drop intercept
        dplyr::mutate(anova_term = attr(terms(model1), "term.labels")[term_idx]) %>%
        dplyr::select(model_term, anova_term)

      # Add other information that we want in DA dataframe
      dfc <- dfc %>%
        tibble::rownames_to_column(var = "model_term") %>%
        dplyr::left_join(term_mapping, by = "model_term") %>%
        dplyr::left_join(ftest_df, by = "anova_term")
    } else if (model_type == "simple") {
      # Run simple linear model on data subset, for each formula
      model1 <- stats::lm(formula = f_use, data = dfx)

      # Extract model summary data, including coefficient
      dfc <- as.data.frame(coef(summary(model1)))
      colnames(dfc) <- c("coef", "se_coef", "t_value", "p_value_coef")

      dfc <- dfc %>%
        tibble::rownames_to_column(var = "model_term")
    } else {
      if (verbose) print("'model_type' must be one of 'mixed' or 'simple'; skipping modeling")
      return(da)
    }

    # Add other information that we want in DA dataframe
    dfc <- dfc %>%
      dplyr::mutate(
        model_term = factor(model_term),
        feature_id = .env$feature_id_test,
        model = .env$f_use,
        AIC = AIC(.env$model1),
        sqrt_sigma = sqrt(sigma(model1))
      ) %>%
      dplyr::select(tidyselect::any_of(c(
        "feature_id", "model_term", "model",
        "coef", "se_coef", "sqrt_sigma", "p_value_coef",
        "t_value", "AIC", "anova_term", "sum_sq", "p_value_anova", "F_value"
      )))

    # Bind with results from other models
    da <- da %>%
      dplyr::bind_rows(dfc)
  }

  return(da)
}


#' Calculate qvalues
#'
#' @param term_data dataframe of linear regression containing p.value
#'
#' @param pval_var column name of pvalues in \code{term_data}, as a string.
#' Defaults to \code{"p.value"}
#'
#' @returns dataframe of linear regression with qvalues added
#'
#' @export
fdr_test <- function(term_data,
                     pval_var = "p.value") {
  if (nrow(term_data) == 0) {
    warning("No data; returning empty dataframe")
    return(data.frame())
  }
  if (!all(dplyr::between(term_data[[pval_var]], 0, 1), na.rm = TRUE)) {
    stop("All values in \"pval_var\" must be between 0 and 1")
  }

  p_values <- term_data[[pval_var]]
  q_values <- try(qvalue::qvalue(p_values)$qvalues, silent = TRUE)

  if ("try-error" %in% class(q_values)) {
    # if qvalue fails this is probably because there are no p-values greater
    # than 0.95 (the highest lambda value)
    # if so add a single p-value of 1 to try to combat the problem

    q_values <- try(qvalue::qvalue(c(p_values, 1))$qvalues, silent = TRUE)

    # If q-value STILL won't calculate, perform BH
    if ("try-error" %in% class(q_values)) {
      q_values <- qvalue::qvalue(p_values, pi0 = 1)$qvalues

      # If p_values didn't need to be handled by BH, remove the last
      # value, since it was corrected by adding a 1 to the end
    } else {
      q_values <- q_values[-length(q_values)]
    }
  }

  term_data <- term_data %>%
    dplyr::mutate(qvalue = q_values)
  return(term_data)
}

#' Calculate q-values on multi-model or multi-term dataframes
#'
#' @param term_data dataframe containing pvalues columns requiring
#' adjustment
#'
#' @param pval_var column name of pvalues to adjust, as a string
#'
#' @param nest_vars column name(s) of nesting variables, if there are
#' multiple models, model terms, outcomes, etc. contained in \code{term_data}
#'
#' @param padj_var column name for column with adjusted pvalues
#'
#' @importFrom magrittr %>%
#'
#' @returns dataframe of linear regression with qvalues added
#'
#' @export
fdr_multi <- function(term_data,
                      pval_var = "pvalue",
                      nest_vars = NULL,
                      padj_var = "padj") {
  if (!(pval_var %in% colnames(term_data))) {
    stop("\"pval_var\":", pval_var, ", not present in df")
  }
  if (!all(nest_vars %in% colnames(term_data))) {
    stop(
      "Not all \"nest_vars\":", paste(nest_vars, collapse = ", "),
      ", present as column names in df"
    )
  }

  term_data_return <- term_data %>%
    tidyr::nest(., data = -all_of(nest_vars)) %>%
    dplyr::mutate(adjusted_data = purrr::map(
      .x = data,
      .f = ~ if (nrow(.x) > 2) {
        fdr_test(
          term_data = .x,
          pval_var = pval_var
        )
      } else {
        .x %>%
          dplyr::mutate(qvalue = NA)
      }
    )) %>%
    dplyr::select(-data) %>%
    tidyr::unnest(adjusted_data, keep_empty = TRUE) %>%
    dplyr::rename(`:=`(!!rlang::sym(padj_var), qvalue))

  return(term_data_return)
}


#' Check DOCR factors for statistical analyses
#'
#' @description
#' This is function checks that all required columns are present in a dataframe
#' for statistical analyses, and that factors are correctly ordered.
#'
#' @param df a dataframe with columns corresponding to necessary variables
#'
#' @returns \code{invisible()}
#'
#' @export
docr_check_factors <- function(df) {
  missing_columns <- setdiff(
    c(
      "weekday_collection", "generation_wave",
      "surv_years", "norm_abundance", "mouse_id",
      "BW_Loess", "age_years", "diet"
    ),
    colnames(df)
  )

  if (length(missing_columns) > 0) {
    stop(paste0(
      "Columns: ", paste(missing_columns, collapse = ", "),
      " are required but not present in dataframe"
    ))
  } else {
    checkmate::assertFactor(df$generation_wave)
    checkmate::assertFactor(df$mouse_id)

    checkmate::assertFactor(df$diet)
    checkmate::assertTRUE(identical(
      levels(df$diet),
      c("AL", "1D", "2D", "20", "40")
    ))

    checkmate::assertFactor(df$age_years)
    checkmate::assertTRUE(identical(
      levels(df$age_years),
      c("year1", "year2", "year3")
    ))

    checkmate::assertFactor(df$weekday_collection)
    checkmate::assertTRUE(identical(
      levels(df$weekday_collection),
      c("TWT", "Monday")
    ))

    checkmate::assertNumeric(df$surv_years)
    checkmate::assertNumeric(df$BW_Loess)
    checkmate::assertNumeric(df$norm_abundance)
  }

  print("All columns are present and correctly factored")
  return(invisible())
}


# Summarize a vector of mediate() simulation/bootstrap draws for a derived
# effect, using the same rules mediate() applies to its own effects: BCa
# (mediate()'s implementation) or percentile CI, and
# p = 2 * min(share > 0, share < 0)
mediation_sims_summary <- function(sims, est, bca = FALSE, conf_level = 0.95) {
  sims <- sims[!is.na(sims)]
  n <- length(sims)
  low <- (1 - conf_level) / 2
  high <- 1 - low
  if (bca) {
    z <- qnorm(sum(sims < mean(sims)) / n)
    U <- (n - 1) * (mean(sims) - sims)
    a <- sum(U^3) / (6 * sum(U^2)^(3 / 2))
    probs <- pnorm(z + (z + qnorm(c(low, high))) / (1 - a * (z + qnorm(c(low, high)))))
  } else {
    probs <- c(low, high)
  }
  ci <- unname(quantile(sims, probs, na.rm = TRUE))
  p <- if (est == 0) 1 else min(2 * min(sum(sims > 0), sum(sims < 0)) / n, 1)
  c(est = est, lo = ci[1], hi = ci[2], p = p)
}


#' Counterfactual (natural direct/indirect effect) mediation, via `mediation`
#'
#' @description
#' Replaces the earlier (removed) product-of-coefficients + Sobel
#' test with Imai/Keele/Tingley's counterfactual mediation framework
#' (\code{mediation::mediate()}). The outcome model includes an
#' intervention x mediator interaction, so the mediator's effect on the
#' outcome is allowed to depend on the intervention level -- the Sobel
#' approach assumes no such interaction. Because of the interaction, ACME
#' (indirect effect), ADE (direct effect), and proportion mediated are each
#' reported under the control condition, under the treated condition, and
#' averaged across the two (mirroring \code{summary.mediate()}'s d0/d1/d.avg,
#' z0/z1/z.avg, n0/n1/n.avg). The total effect (tau) does not depend on the
#' interaction and is reported once.
#'
#' Since \code{mediate()} only contrasts two intervention levels at a time,
#' one pair of models is fit per \code{mediation_var} (shared across all
#' comparisons), then \code{mediate()} is called once per level in
#' \code{treat_values} against the shared \code{control_value}.
#'
#' The ACME(treated) - ACME(control) difference (= the interaction's
#' contribution to the indirect effect) is summarized from the per-draw
#' \code{d1.sims - d0.sims} (\code{long = TRUE}), with the same CI/p-value
#' rules \code{mediate()} uses for its own effects.
#'
#' @param data_use a dataframe with columns corresponding to necessary variables
#' @param outcome_var column name(s) for outcome variable of interest, as a string
#' @param intervention_var column name for intervention variable of interest, as a string
#' @param mediation_var column name for mediation variable of interest, as a string
#' @param co_vars_a covariates included in model
#' @param control_value reference level of \code{intervention_var}
#' @param treat_values levels of \code{intervention_var} to contrast against
#'   \code{control_value}; numeric for a continuous intervention
#' @param n_sims number of quasi-Bayesian or bootstrap draws per \code{mediate()} call
#' @param boot_use use the nonparametric bootstrap instead of quasi-Bayesian draws
#' @param boot_ci_type bootstrap CI type passed to \code{mediate()}, "bca" or "perc"
#' @param min_samples minimum non-missing sample size required to run
#' @param min_level_n with \code{boot_use}, minimum mice per \code{generation_wave}
#'   level before falling back to \code{generation}
#'
#' @returns a dataframe, one row per outcome_var x treat_values level
#'
#' @export
docr_counterfactual_mediation <- function(data_use,
                                          outcome_var,
                                          intervention_var,
                                          mediation_var,
                                          co_vars_a = character(0),
                                          control_value,
                                          treat_values,
                                          n_sims = 500,
                                          boot_use = FALSE,
                                          boot_ci_type = "bca",
                                          min_samples = 10,
                                          min_level_n = 15) {
  if (!is.data.frame(data_use)) {
    stop("data_use must be a data.frame")
  }

  all_vars <- unique(c(outcome_var, intervention_var, mediation_var, co_vars_a))
  missing_vars <- setdiff(all_vars, names(data_use))
  if (length(missing_vars) > 0) {
    stop("Missing variables in data_use: ", paste(missing_vars, collapse = ", "))
  }

  data_use <- data_use %>%
    tidyr::drop_na(rlang::sym(mediation_var))

  if (nrow(data_use) < min_samples) {
    return(data.frame())
  }

  filter_covars <- function(cv, df) {
    cv[sapply(cv, function(v) v %in% colnames(df) && length(unique(df[[v]])) > 1)]
  }

  make_cov_string <- function(cv) {
    if (length(cv) > 0) paste(" +", paste(cv, collapse = " + ")) else ""
  }

  all_outcome_results <- data.frame()

  for (ov in outcome_var) {
    data_current <- data_use %>%
      tidyr::drop_na(rlang::sym(ov)) %>%
      droplevels() # avoid all-zero dummy columns for levels with no rows left

    if (nrow(data_current) < min_samples) next

    cv_use <- filter_covars(co_vars_a, data_current)

    # If any generation_wave level is sparse, a bootstrap resample can miss it
    # and mediate() errors on "new levels"; fall back to generation
    if (boot_use && "generation_wave" %in% cv_use && "generation" %in% colnames(data_current)) {
      model_vars <- c(ov, intervention_var, mediation_var, cv_use)
      dfx_complete <- tidyr::drop_na(data_current, dplyr::any_of(model_vars))
      if (min(table(as.character(dfx_complete$generation_wave))) < min_level_n) {
        cv_use[cv_use == "generation_wave"] <- "generation"
      }
    }

    cv_a <- make_cov_string(cv_use)

    # Path a: intervention -> mediator
    f_m <- paste0(mediation_var, " ~ ", intervention_var, cv_a)
    # Outcome model with the intervention x mediator interaction
    f_y <- paste0(ov, " ~ ", intervention_var, " * ", mediation_var, cv_a)

    # Fit via do.call() rather than lm(as.formula(f_m), ...) directly -- mediate()'s
    # cluster-robust SE path calls update(model.m, data = dta) deep inside the
    # mediation package, which re-evaluates the model's stored formula expression
    # by dynamic scoping from wherever update() is called. A formula built from a
    # local variable (f_m) isn't visible from there and update() errors with
    # "object 'f_m' not found" -- do.call() embeds the evaluated formula/data
    # objects directly in the model's call instead of a reference to the name.
    model_m <- tryCatch(do.call("lm", list(formula = as.formula(f_m), data = data_current)), error = function(e) NULL)
    model_y <- tryCatch(do.call("lm", list(formula = as.formula(f_y), data = data_current)), error = function(e) NULL)
    if (is.null(model_m) || is.null(model_y)) next

    # Need to loop through the different diets; a continuous intervention
    # uses the supplied contrast values as-is
    treat_values_use <- if (is.numeric(treat_values)) {
      treat_values
    } else {
      intersect(treat_values, unique(as.character(data_current[[intervention_var]])))
    }

    # Define mouse_id clusters
    mouse_ids <- data_current$mouse_id
    names(mouse_ids) <- rownames(data_current)

    for (tv in treat_values_use) {
      med_fit <- tryCatch(
        mediation::mediate(
          model.m = model_m,
          model.y = model_y,
          treat = intervention_var,
          mediator = mediation_var,
          control.value = control_value,
          treat.value = tv,
          sims = n_sims,
          boot = boot_use,
          boot.ci.type = boot_ci_type,
          cluster = if (!boot_use) mouse_ids else NULL,
          long = TRUE
        ),
        error = function(e) NULL
      )
      if (is.null(med_fit)) next
      s <- summary(med_fit)

      # ACME(treated) - ACME(control), from the per-draw sims
      acme_diff <- mediation_sims_summary(
        sims = as.numeric(med_fit$d1.sims) - as.numeric(med_fit$d0.sims),
        est = s$d1 - s$d0,
        bca = boot_use && boot_ci_type == "bca"
      )

      result_row <- data.frame(
        model_term = if (is.numeric(treat_values)) intervention_var else paste0(intervention_var, tv),
        control_value = as.character(control_value),
        treat_value = as.character(tv),
        # ACME (indirect effect, a x b): differs by condition because of the
        # intervention x mediator interaction in model_y
        acme_control = s$d0, acme_control_lo = s$d0.ci[1], acme_control_hi = s$d0.ci[2], acme_control_p = s$d0.p,
        acme_treated = s$d1, acme_treated_lo = s$d1.ci[1], acme_treated_hi = s$d1.ci[2], acme_treated_p = s$d1.p,
        acme_avg = s$d.avg, acme_avg_lo = s$d.avg.ci[1], acme_avg_hi = s$d.avg.ci[2], acme_avg_p = s$d.avg.p,
        # ACME(treated) - ACME(control): the interaction's contribution
        acme_diff = acme_diff[["est"]], acme_diff_lo = acme_diff[["lo"]], acme_diff_hi = acme_diff[["hi"]], acme_diff_p = acme_diff[["p"]],
        # ADE (direct effect)
        ade_control = s$z0, ade_control_lo = s$z0.ci[1], ade_control_hi = s$z0.ci[2], ade_control_p = s$z0.p,
        ade_treated = s$z1, ade_treated_lo = s$z1.ci[1], ade_treated_hi = s$z1.ci[2], ade_treated_p = s$z1.p,
        ade_avg = s$z.avg, ade_avg_lo = s$z.avg.ci[1], ade_avg_hi = s$z.avg.ci[2], ade_avg_p = s$z.avg.p,
        # Total effect (tau): does not depend on the interaction
        total_effect = s$tau.coef, total_effect_lo = s$tau.ci[1], total_effect_hi = s$tau.ci[2], total_effect_p = s$tau.p,
        # Proportion mediated
        prop_mediated_control = s$n0, prop_mediated_control_lo = s$n0.ci[1], prop_mediated_control_hi = s$n0.ci[2], prop_mediated_control_p = s$n0.p,
        prop_mediated_treated = s$n1, prop_mediated_treated_lo = s$n1.ci[1], prop_mediated_treated_hi = s$n1.ci[2], prop_mediated_treated_p = s$n1.p,
        prop_mediated_avg = s$n.avg, prop_mediated_avg_lo = s$n.avg.ci[1], prop_mediated_avg_hi = s$n.avg.ci[2], prop_mediated_avg_p = s$n.avg.p,
        row.names = NULL
      )
      # Sim-based p of 0 means no draws crossed 0; floor at two-sided add-one bound 2/(n_sims + 1)
      p_cols <- grep("_p$", names(result_row), value = TRUE)
      result_row[p_cols] <- lapply(result_row[p_cols], function(p) pmax(p, 2 / (n_sims + 1)))
      result_row$outcome_var <- ov
      result_row$mediation_var <- mediation_var
      result_row$intervention_var <- intervention_var
      result_row$n_obs <- nrow(data_current)
      result_row$batch_covar <- intersect(c("generation_wave", "generation"), cv_use)[1]

      all_outcome_results <- dplyr::bind_rows(all_outcome_results, result_row)
    }
  }

  return(all_outcome_results)
}


# Extract summary stats and predictions from GAM model
docr_gam_predict <- function(gam_model,
                             smooth_term,
                             new_data) {
  # Add a single real RE to the model for correct error estimation
  # Also minimizes warnings
  temp_re <- as.character(unique(gam_model$model$mouse_id))[1]
  new_data <- new_data %>%
    dplyr::mutate(mouse_id = as.factor(temp_re))

  # Error from RE is included, but estimate is zeroed via exclude
  predictions <- mgcv::predict.gam(
    gam_model,
    newdata = new_data,
    se.fit = TRUE,
    exclude = "s(mouse_id)"
  )

  first_derivative <- gratia::derivatives(
    gam_model,
    select = smooth_term,
    type = "central",
    order = 1L,
    data = new_data
  ) %>%
    dplyr::select(
      deriv.1st = .derivative,
      se.deriv.1st = .se,
      upper.95.ci.derive.1st = .upper_ci,
      lower.95.ci.derive.1st = .lower_ci,
      PLL
    )

  second_derivative <- gratia::derivatives(
    gam_model,
    select = smooth_term,
    type = "central",
    order = 2L,
    data = new_data
  ) %>%
    dplyr::select(
      deriv.2nd = .derivative,
      se.deriv.2nd = .se,
      upper.95.ci.derive.2nd = .upper_ci,
      lower.95.ci.derive.2nd = .lower_ci,
      PLL
    ) %>%
    dplyr::mutate(
      inflection.pt = !is.na(lag(deriv.2nd)) & abs(sign(deriv.2nd) - sign(lag(deriv.2nd))) == 2
    )

  # Calculate confidence intervals and errors
  # Calculating 95% with 1.96 multiplier
  new_data_return <- new_data %>%
    dplyr::select(-mouse_id) %>%
    dplyr::mutate(
      smooth_term = smooth_term,
      fit = predictions$fit,
      se.fit = predictions$se.fit,
      upper.95.ci = fit + (1.96 * se.fit),
      lower.95.ci = fit - (1.96 * se.fit),
      se.pred = sqrt(se.fit^2 + gam_model$sig2),
      upper.95.pi = fit + (1.96 * se.pred),
      lower.95.pi = fit - (1.96 * se.pred)
    ) %>%
    dplyr::full_join(first_derivative,
      by = "PLL",
      relationship = "many-to-many"
    ) %>%
    dplyr::full_join(second_derivative,
      by = "PLL",
      relationship = "many-to-many"
    )

  # Residuals
  resids <- residuals(gam_model)

  # Summary stats
  sts <- data.frame(
    pvalue = summary(gam_model)$s.table[smooth_term, "p-value"],
    adj.rsquared = summary(gam_model)$r.sq,
    deviation.exp = summary(gam_model)$dev.expl,
    edf = summary(gam_model)$s.table[smooth_term, "edf"],
    AIC = gam_model$aic,
    smooth_term = smooth_term
  )

  return(list(
    new_data = new_data_return,
    residuals = resids,
    summary_stats = sts
  ))
}


docr_gam_process <- function(mt,
                             new_data) {
  # Initialize data
  all_summary_data <- tibble()
  all_prediction_data <- tibble()
  all_residual_data <- list()

  rds <- tryCatch(readRDS(mt), error = function(e) NULL)
  if (is.null(rds)) {
    return(NULL)
  }

  # Extract information from model file
  trait_id <- names(rds)

  # Extract information from each model file
  for (gm in names(rds[[1]])) {
    gam_model <- rds[[1]][[gm]]
    if (!inherits(gam_model, "gam")) next

    # Extract information from each smooth_grep smooth term
    terms_use <- grep("s\\(PLL\\)",
      rownames(summary(gam_model)$s.table),
      value = TRUE
    )

    for (tu in terms_use) {
      # If on diet_group before diet to avoid errors
      if (grepl("diet_group", tu)) {
        new_data_temp <- data.frame(
          diet = strsplit(gsub("s\\(PLL\\):diet_group", "", tu), "-")[[1]]
        ) %>%
          tidyr::expand_grid(new_data) %>%
          dplyr::mutate(diet_group = gsub(
            "s\\(PLL\\):diet_group",
            "", tu
          ))
      } else if (grepl("diet", tu)) {
        new_data_temp <- new_data %>%
          dplyr::mutate(diet = gsub("s\\(PLL\\):diet", "", tu))
      } else {
        new_data_temp <- new_data %>%
          dplyr::mutate(diet = "AL")
      }

      # Extract prediction data
      res1 <- docr_gam_predict(
        gam_model = gam_model,
        smooth_term = tu,
        new_data = new_data_temp
      )

      # Combine summary data
      all_summary_data <- dplyr::bind_rows(
        all_summary_data,
        res1$summary_stats %>% dplyr::mutate(trait = trait_id, mod = gm)
      )

      # Combine prediction data
      all_prediction_data <- dplyr::bind_rows(
        all_prediction_data,
        res1$new_data %>% dplyr::mutate(trait = trait_id, mod = gm)
      )

      # Create residual data list
      all_residual_data[[paste(gm, tu, sep = ":")]] <- res1$residuals %>%
        as.data.frame()
    } # End term for-loop
  } # End model for-loop

  return(list(
    summary = all_summary_data,
    prediction = all_prediction_data,
    residual = setNames(list(all_residual_data), trait_id)
  ))
}


docr_elastic_train_test_parse <- function(final_data,
                                          train_frac = 0.8,
                                          seed = 212,
                                          regress_bw = TRUE,
                                          family = c("cox", "gaussian")) {
  checkmate::assertSubset(c(
    "mouse_id", "fasting", "bw_test", "diet",
    "age_days", "surv_days"
  ), colnames(final_data))
  family <- match.arg(family)

  # make metabolite matrix
  X_metabo_matrix_initial <- final_data %>%
    dplyr::select(-fasting, -bw_test, -diet, -age_days, -surv_days) %>%
    tibble::column_to_rownames("mouse_id") %>%
    dplyr::select(where(~ mean(is.na(.)) <= 0.20)) %>%
    dplyr::mutate(dplyr::across(dplyr::everything(), scale)) %>%
    glmnet::makeX(na.impute = TRUE)

  # clear covariates
  if (regress_bw) {
    X_metabo_matrix_clean <- limma::removeBatchEffect(
      x = t(X_metabo_matrix_initial),
      batch = final_data %>% dplyr::pull(fasting),
      batch2 = final_data %>% dplyr::pull(diet),
      covariates = final_data %>% dplyr::pull(bw_test) %>% scale()
    ) %>%
      t()
  } else {
    X_metabo_matrix_clean <- limma::removeBatchEffect(
      x = t(X_metabo_matrix_initial),
      batch = final_data %>% dplyr::pull(fasting),
      batch2 = final_data %>% dplyr::pull(diet)
    ) %>%
      t()
  }

  # make test and train mouse_id sets
  set.seed(seed)
  mouse_id_train <- final_data %>%
    dplyr::group_by(diet, fasting) %>%
    dplyr::mutate(
      surv_quartile = ntile(surv_days, 4),
      mouse_id = as.character(mouse_id)
    ) %>%
    dplyr::ungroup() %>%
    dplyr::group_by(fasting, diet, surv_quartile) %>%
    dplyr::slice_sample(prop = train_frac) %>%
    dplyr::ungroup() %>%
    dplyr::pull(mouse_id)
  mouse_id_test <- final_data %>%
    dplyr::mutate(mouse_id = as.character(mouse_id)) %>%
    dplyr::filter(!mouse_id %in% mouse_id_train) %>%
    dplyr::pull(mouse_id)

  # make control data frames
  X_control_df_train <- final_data %>%
    dplyr::select(mouse_id, fasting, bw_test, diet, age_days, surv_days) %>%
    dplyr::filter(mouse_id %in% mouse_id_train)
  X_control_df_test <- final_data %>%
    dplyr::select(mouse_id, fasting, bw_test, diet, age_days, surv_days) %>%
    dplyr::filter(mouse_id %in% mouse_id_test)

  # order rows
  train_idx <- match(X_control_df_train$mouse_id, rownames(X_metabo_matrix_clean))
  test_idx <- match(X_control_df_test$mouse_id, rownames(X_metabo_matrix_clean))
  X_metabo_matrix_train <- X_metabo_matrix_clean[train_idx, ]
  X_metabo_matrix_test <- X_metabo_matrix_clean[test_idx, ]

  # make survival objects
  if (family == "cox") {
    surv_obj_train <- survival::Surv(
      time = X_control_df_train$age_days,
      time2 = X_control_df_train$surv_days,
      event = rep(1, nrow(X_control_df_train))
    )
    surv_obj_test <- survival::Surv(
      time = X_control_df_test$age_days,
      time2 = X_control_df_test$surv_days,
      event = rep(1, nrow(X_control_df_test))
    )
  } else {
    surv_obj_train <- X_control_df_train %>%
      dplyr::pull(surv_days, mouse_id)
    surv_obj_test <- X_control_df_test %>%
      dplyr::pull(surv_days, mouse_id)
  }

  return(list(
    X_control_df_train = X_control_df_train,
    X_control_df_test = X_control_df_test,
    X_metabo_matrix_train = X_metabo_matrix_train,
    X_metabo_matrix_test = X_metabo_matrix_test,
    surv_obj_train = surv_obj_train,
    surv_obj_test = surv_obj_test
  ))
}


docr_elastic_train_test_parse_diet <- function(final_data,
                                               train_frac = 0.8) {
  checkmate::assertSubset(c(
    "mouse_id", "fasting", "bw_test", "dietAL",
    "diet1D", "diet2D", "diet20", "diet40",
    "age_days", "surv_days"
  ), colnames(final_data))

  # make metabolite matrix
  X_metabo_matrix_initial <- final_data %>%
    dplyr::select(
      -dietAL, -diet1D, -diet2D, -diet20, -diet40,
      -fasting, -bw_test, -age_days, -surv_days
    ) %>%
    tibble::column_to_rownames("mouse_id") %>%
    dplyr::select(where(~ mean(is.na(.)) <= 0.20)) %>%
    dplyr::mutate(dplyr::across(dplyr::everything(), scale)) %>%
    glmnet::makeX(na.impute = TRUE)

  # clear covariates
  X_metabo_matrix_clean <- limma::removeBatchEffect(
    x = t(X_metabo_matrix_initial),
    batch = final_data %>% dplyr::pull(fasting),
    covariates = final_data %>% dplyr::pull(bw_test) %>% scale()
  ) %>%
    t() %>%
    dplyr::bind_cols(final_data %>%
      dplyr::select(dietAL, diet1D, diet2D, diet20, diet40), .)
  rownames(X_metabo_matrix_clean) <- rownames(X_metabo_matrix_initial)

  # make test and train mouse_id sets
  set.seed(212)
  mouse_id_train <- final_data %>%
    tidyr::pivot_longer(
      cols = starts_with("diet", ignore.case = FALSE),
      names_to = "diet",
      values_to = "Is_Present"
    ) %>%
    dplyr::filter(Is_Present == 1) %>%
    dplyr::group_by(diet, fasting) %>%
    dplyr::mutate(
      surv_quartile = ntile(surv_days, 4),
      mouse_id = as.character(mouse_id)
    ) %>%
    dplyr::ungroup() %>%
    dplyr::group_by(fasting, diet, surv_quartile) %>%
    dplyr::slice_sample(prop = train_frac) %>%
    dplyr::ungroup() %>%
    dplyr::pull(mouse_id)
  mouse_id_test <- final_data %>%
    dplyr::mutate(mouse_id = as.character(mouse_id)) %>%
    dplyr::filter(!mouse_id %in% mouse_id_train) %>%
    dplyr::pull(mouse_id)

  # make control data frames
  X_control_df_train <- final_data %>%
    dplyr::select(mouse_id, fasting, bw_test, age_days, surv_days) %>%
    dplyr::filter(mouse_id %in% mouse_id_train)
  X_control_df_test <- final_data %>%
    dplyr::select(mouse_id, fasting, bw_test, age_days, surv_days) %>%
    dplyr::filter(mouse_id %in% mouse_id_test)

  # order rows
  train_idx <- match(X_control_df_train$mouse_id, rownames(X_metabo_matrix_clean))
  test_idx <- match(X_control_df_test$mouse_id, rownames(X_metabo_matrix_clean))
  X_metabo_matrix_train <- X_metabo_matrix_clean[train_idx, ]
  X_metabo_matrix_test <- X_metabo_matrix_clean[test_idx, ]

  # make survival objects
  surv_obj_train <- survival::Surv(
    time = X_control_df_train$age_days,
    time2 = X_control_df_train$surv_days,
    event = rep(1, nrow(X_control_df_train))
  )
  surv_obj_test <- survival::Surv(
    time = X_control_df_test$age_days,
    time2 = X_control_df_test$surv_days,
    event = rep(1, nrow(X_control_df_test))
  )

  return(list(
    X_control_df_train = X_control_df_train,
    X_control_df_test = X_control_df_test,
    X_metabo_matrix_train = X_metabo_matrix_train,
    X_metabo_matrix_test = X_metabo_matrix_test,
    surv_obj_train = surv_obj_train,
    surv_obj_test = surv_obj_test
  ))
}


# LASSO coefficients from a pooled bootstrap matrix (draws x variables): median of all draws (zeros included), and
# median and 95% CI of the selected (nonzero) draws (NA if never selected), with selection count and frequency
docr_lasso_selected_coefs <- function(coef_bootstrap) {
  nz_stats <- apply(coef_bootstrap, 2, function(col) {
    nz <- col[col != 0]
    c(if (length(nz) == 0) rep(NA_real_, 3) else stats::quantile(nz, c(0.5, 0.025, 0.975), names = FALSE), length(nz))
  })
  data.frame(
    variable = colnames(coef_bootstrap),
    coef_estimate_all = apply(coef_bootstrap, 2, stats::median),
    coef_estimate_selected = nz_stats[1, ], ci_lower_selected = nz_stats[2, ], ci_upper_selected = nz_stats[3, ],
    n_selection = nz_stats[4, ], per_selection = nz_stats[4, ] / nrow(coef_bootstrap),
    row.names = NULL
  )
}


# define elastic net model
docr_elastic_model_fit <- function(i,
                                   X_data,
                                   Y_data,
                                   alpha_value,
                                   penalty_vec,
                                   bootstrap = FALSE,
                                   bootstrap_lamdba = c(
                                     "lambda.min",
                                     "lambda.1se"
                                   ),
                                   fixed_lambda = NULL,
                                   fold_vec = NULL,
                                   maxit = 1e+06,
                                   nlambda = 100,
                                   family = c("cox", "gaussian"),
                                   type_measure = c("default", "C", "mse", "deviance") # default is partial likelihood
) {
  type_measure <- match.arg(type_measure)
  family <- match.arg(family)
  bootstrap_lamdba <- match.arg(bootstrap_lamdba)

  if (bootstrap) {
    boot_idx <- sample(nrow(X_data), replace = TRUE)
    X_data <- X_data[boot_idx, ]
    if (!is.null(dim(Y_data))) {
      Y_data <- Y_data[boot_idx, ]
    } else {
      Y_data <- Y_data[boot_idx]
    }
  }

  if (!is.null(fixed_lambda) && bootstrap) {
    fit <- glmnet(
      x = X_data,
      y = Y_data,
      family = family,
      alpha = alpha_value,
      penalty.factor = penalty_vec,
      maxit = maxit,
      nlambda = nlambda
    )
    coef_vec <- as.matrix(coef(fit, s = fixed_lambda))
    if (rownames(coef_vec)[1] == "(Intercept)") coef_vec <- coef_vec[-1, , drop = FALSE]
    return(as.numeric(coef_vec))
  }

  if (family %in% c("gaussian") && type_measure == "C") {
    type_measure <- "default"
  }

  cv_model <- cv.glmnet(
    x = X_data,
    y = Y_data,
    family = family,
    alpha = alpha_value,
    penalty.factor = penalty_vec,
    maxit = maxit,
    nlambda = nlambda,
    type.measure = type_measure,
    foldid = fold_vec
  )

  if (bootstrap) {
    coef_vec <- as.matrix(coef(cv_model, s = bootstrap_lamdba))
    if (rownames(coef_vec)[1] == "(Intercept)") coef_vec <- coef_vec[-1, , drop = FALSE]
    return(as.numeric(coef_vec))
  } else {
    return(cv_model)
  }
}
