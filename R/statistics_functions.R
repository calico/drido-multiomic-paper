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
    if (verbose) print(paste0(
      "For feature_id ", feature_id_test,
      ", skipping modeling; no data points"
    ))
    return(da)
  }
  if (!is.null(n_samples)) {
    if (nrow(dfx) < n_samples * n_sample_threshold) {
      if (verbose) print(paste0(
        "For feature_id ", feature_id_test,
        paste0(
          ", skipping modeling; data present in < ",
          as.character(n_sample_threshold * 100), " % of samples"
        )
      ))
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
          if (verbose) print(paste0(
            "For feature_id ", feature_id_test, ", formula ",
            f_use, ", random intercept changed to generation_wave"
          ))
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
        dplyr::select(anova_term, sum_sq = `Sum Sq`, 
                      F_value = `F value`, p_value_anova = `Pr(>F)`)
      
      # Map each coefficient to its parent term
      term_mapping <- model.matrix(model1) %>%
        attr("assign") %>%
        setNames(colnames(model.matrix(model1))) %>%
        tibble::enframe(name = "model_term", value = "term_idx") %>%
        dplyr::filter(term_idx > 0) %>%  # drop intercept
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
        "t_value", "AIC", "anova_term", "sum_sq", "p_value_anova", "F_value")
      )
      )

    # Bind with results from other models
    da <- da %>%
      dplyr::bind_rows(dfc)
  }

  return(da)
}


#' ANOVA modeling for variance partitioning
#'
#' @description
#' This function runs \code{anova()} on one or more formulas to determine the
#' percent variance explained by each variable.
#'
#' @param data_use a dataframe with \code{value_var} numeric values
#' corresponding to the feature identified by \code{feature_id_test},
#' containing columns associated with covariates in \code{forms_to_test}
#' @param feature_id_test name of feature being tested. This is not a string
#' for filtering, but is used for print messages during model running.
#' Helpful when model fitting features in parallel
#' @param forms_to_test formulates to test, as character vector. Only
#' include covariates to the right of the tilde
#' @param value_var column names of dependent values, as a string. Defaults to
#' \code{norm_abundance} and is pasted to the left of the tilde in the formula
#' @param n_min minimum number of unique samples required to run ANOVA
#' @param model_type type of model to run, one of \code{"mixed"} for
#' \code{lmer()} fit, or \code{"simple"} for \code{lm()} fit
#' @param per_exp_var variable on which to calculate the percent of variance
#' explained, one of \code{"Sum Sq"} for net sum of squares, or
#' \code{"Mean Sq"} for mean sum of squares for each variable (sum of squares
#' divided by the degrees of freedom)
#'
#' @importFrom magrittr %>%
#'
#' @returns a dataframe containing the model terms and percent variance
#' explained from \code{anova()}
#'
#' @export
anova_multi_formula <- function(data_use,
                                feature_id_test,
                                forms_to_test,
                                value_var = "norm_abundance",
                                n_min = 100,
                                model_type = "simple",
                                per_exp_var = "Sum Sq") {
  checkmate::assertNumeric(data_use[[value_var]])

  # Initialized empty dataframe
  da <- data.frame()

  # Drop NA values and assign `norm_abundance` to the value variable
  dfx <- data_use %>%
    tidyr::drop_na(!!rlang::sym(value_var)) %>%
    dplyr::mutate(norm_abundance = scale(!!rlang::sym(value_var), scale = F, center = T))

  # If there is no data or if data is only present in < n_min samples, skip modeling
  if (nrow(dfx) == 0 || nrow(dfx) < n_min) {
    print(paste0("For feature_id ", feature_id_test, ", skipping modeling; not enough data points"))
    return(da)
  }

  # DOCR specific check
  if ("diet" %in% colnames(dfx)) {
    if (length(unique(dfx$diet)) < 5) {
      print(paste0("For feature_id ", feature_id_test, ", skipping modeling; < 5 diets represented"))
      return(da)
    }
  }

  # Run Variance analysis
  for (f in forms_to_test) {
    # Properly format equation
    if (!grepl("~", f)) {
      f_use <- paste0("norm_abundance ~ ", f)
    } else {
      f_use <- paste0("norm_abundance ", f)
    }

    # Run linear model on data subset, and run anova to determine percent
    # of variance explained. The variance can be decomposed on the linear mixed
    # effect model as well, but the residual variance cannot be extracted
    if (model_type == "simple") {
      anova_model <- stats::anova(stats::lm(formula = f_use, data = dfx))
    } else if (model_type == "mixed") {
      anova_model <- stats::anova(lme4::lmer(formula = f_use, data = dfx))
    } else {
      stop("model_type must be one of `simple` for lm() linear model, or `mixed` for lmer() mixed effects model")
    }

    ss <- anova_model[[per_exp_var]]
    percent_explained <- anova_model %>%
      dplyr::bind_cols(PerExp = ss / sum(ss) * 100) %>%
      as.data.frame() %>%
      tibble::rownames_to_column("model_term") %>%
      dplyr::mutate(
        model = .env$f,
        feature_id = .env$feature_id_test
      )

    # Bind with results from other models
    da <- da %>%
      dplyr::bind_rows(percent_explained)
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


#' Extract summary statistics from DOCR mediation test
#'
#' @description
#' This is function runs an \code{lm()} for all mediation tests
#' and extract summary statistics and AIC, tryCatch-wrapped for
#' error handling
#'
#' @param df a dataframe with columns corresponding to necessary variables
#' @param form a n \code{lm()} formula
#' @param mt the model type as string, for identification and sorting
#'
#' @returns a dataframe
#'
#' @export
docr_lm_med_test <- function(df,
                             form,
                             mt) {
  return_data <- tryCatch(
    expr = {
      model1 <- lm(as.formula(form), data = df)
      model1_data <- as.data.frame(summary(model1)$coef)
      colnames(model1_data) <- c("coef", "se_coef", "t-stat", "p_value_coef")
      model1_data$model_term <- row.names(model1_data)
      model1_data <- model1_data %>%
        dplyr::mutate(
          model = form,
          model_type = mt,
          df = df.residual(model1),
          AIC = AIC(model1)
        )

      return(model1_data)
    }, error = function(e) {
      return(data.frame())
    }
  )

  return(return_data)
}


#' Systemically run all DOCR mediation tests
#'
#' @description
#' This is function wraps \code{docr_lm_med_test()} for all mediation tests,
#' organizes dataframe, and computes mediation test
#'
#' @param data_use a dataframe with columns corresponding to necessary variables
#' @param outcome_var column name for outcome variable of interest, as as string
#' @param intervention_var column name for intervention variable of interest, as as string
#' @param mediation_var column name for mediation variable of interest, as as string
#' @param co_vars column name(s) for covariate variables to adjust for, as a string
#' @param n_samples number of samples in experiment
#' @param n_sample_percent minimum percent of \code{n_samples} that are non-missing
#' that are required to run model
#'
#' @returns a dataframe of all outcome results
#'
#' @export
docr_lm_sobel_mediation_test <- function(data_use,
                                         outcome_var,
                                         intervention_var,
                                         mediation_var,
                                         co_vars,
                                         n_samples,
                                         n_sample_percent = 0.1) {
  # Input validation
  if (!is.data.frame(data_use)) {
    stop("data_use must be a data.frame")
  }

  if (!all(c(outcome_var, intervention_var, mediation_var, co_vars) %in% names(data_use))) {
    stop("All specified variables must exist in data_use")
  }

  # Clean data for mediation variable
  data_use <- data_use %>%
    tidyr::drop_na(rlang::sym(mediation_var))

  # Early return if insufficient data for mediation variable
  min_sample_size <- n_samples * n_sample_percent
  if (nrow(data_use) == 0 || nrow(data_use) < min_sample_size) {
    return(data.frame())
  }

  all_outcome_results <- data.frame()

  for (ov in outcome_var) {
    data_current <- data_use %>%
      tidyr::drop_na(rlang::sym(ov))

    # Skip if insufficient data for this outcome variable
    if (nrow(data_current) == 0 || nrow(data_current) < min_sample_size) {
      next
    }

    # Filter covariates to only include those with variation
    co_vars_use <- co_vars[sapply(co_vars, function(cv) {
      length(unique(data_current[[cv]])) > 1
    })]

    # Create covariate string
    cov_string <- if (length(co_vars_use) > 0) {
      paste(" +", paste(co_vars_use, collapse = " + "))
    } else {
      ""
    }

    # Model formulas
    f2 <- paste0(mediation_var, " ~ ", intervention_var, cov_string)
    f3 <- paste0(ov, " ~ ", intervention_var, cov_string)
    f4 <- paste0(ov, " ~ ", intervention_var, " + ", mediation_var, cov_string)

    # Fit models with error handling
    models <- list(
      m2 = tryCatch(docr_lm_med_test(df = data_current, form = f2, mt = "Intervention>Mediator"),
        error = function(e) data.frame()
      ),
      m3 = tryCatch(docr_lm_med_test(df = data_current, form = f3, mt = "Intervention>Outcome"),
        error = function(e) data.frame()
      ),
      m4 = tryCatch(docr_lm_med_test(df = data_current, form = f4, mt = "Intervention+Mediator>Outcome"),
        error = function(e) data.frame()
      )
    )

    # Check if any models failed
    if (any(sapply(models, function(x) nrow(x) == 0))) {
      next
    }

    # Determine intervention variable terms
    intervention_vars <- if (is.character(data_current[[intervention_var]]) || is.factor(data_current[[intervention_var]])) {
      paste0(intervention_var, levels(as.factor(data_current[[intervention_var]])))
    } else {
      intervention_var
    }

    # Extract coefficients for Sobel test
    sobel_results <- docr_extract_sobel_med_effects(
      models,
      intervention_vars,
      mediation_var
    )

    # Add metadata to results
    if (nrow(sobel_results) > 0) {
      sobel_results$outcome_var <- ov
      sobel_results$mediation_var <- mediation_var
      sobel_results$intervention_var <- intervention_var
      sobel_results$n_obs <- nrow(data_current)

      all_outcome_results <- dplyr::bind_rows(
        all_outcome_results,
        sobel_results
      )
    }

    # Explicit garbage collection
    rm(data_current, models)
    invisible(gc())
  }

  return(all_outcome_results)
}

# Helper function to extract all mediation effects
docr_extract_sobel_med_effects <- function(models,
                                           intervention_vars,
                                           mediation_var) {
  m2 <- models$m2 # Intervention -> Mediator
  m3 <- models$m3 # Intervention -> Outcome (total effect)
  m4 <- models$m4 # Intervention + Mediator -> Outcome

  # Extract path a coefficients (intervention -> mediator)
  path_a <- m2 %>%
    dplyr::filter(model_term %in% intervention_vars) %>%
    dplyr::select(model_term, coef, se_coef, p_value_coef) %>%
    dplyr::rename(a_coeff = coef, a_se = se_coef, a_p = p_value_coef)

  # Extract path b coefficient (mediator -> outcome, controlling for intervention)
  path_b <- m4 %>%
    dplyr::filter(model_term == mediation_var) %>%
    dplyr::select(coef, se_coef, p_value_coef) %>%
    dplyr::rename(b_coeff = coef, b_se = se_coef, b_p = p_value_coef)

  # Extract total effect (c path: intervention -> outcome without mediator)
  total_effect <- m3 %>%
    dplyr::filter(model_term %in% intervention_vars) %>%
    dplyr::select(model_term, coef, se_coef, p_value_coef) %>%
    dplyr::rename(total_effect = coef, total_se = se_coef, total_p = p_value_coef)

  # Extract direct effect (c' path: intervention -> outcome controlling for mediator)
  direct_effect <- m4 %>%
    dplyr::filter(model_term %in% intervention_vars) %>%
    dplyr::select(model_term, coef, se_coef, p_value_coef) %>%
    dplyr::rename(direct_effect = coef, direct_se = se_coef, direct_p = p_value_coef)

  # Check if we have the required coefficients
  if (nrow(path_a) == 0 || nrow(path_b) == 0 || nrow(total_effect) == 0 || nrow(direct_effect) == 0) {
    return(data.frame())
  }

  # Merge all effects by intervention term
  all_effects <- path_a %>%
    dplyr::left_join(total_effect, by = "model_term") %>%
    dplyr::left_join(direct_effect, by = "model_term") %>%
    dplyr::mutate(
      # Add path b coefficients (same for all intervention terms)
      b_coeff = path_b$b_coeff[1],
      b_se = path_b$b_se[1],
      b_p = path_b$b_p[1],
      # Calculate indirect effect and Sobel test
      indirect_effect = a_coeff * b_coeff,
      sobel_se = sqrt(a_se^2 * b_coeff^2 + b_se^2 * a_coeff^2),
      sobel_Z_stat = indirect_effect / sobel_se,
      sobel_p = 2 * pnorm(-abs(sobel_Z_stat)),
      # Calculate proportion mediated (indirect/total)
      prop_mediated = ifelse(total_effect != 0, indirect_effect / total_effect, NA)
    ) %>%
    dplyr::select(
      model_term,
      # Path coefficients
      a_coeff, a_se, a_p, # Intervention -> Mediator
      b_coeff, b_se, b_p, # Mediator -> Outcome
      # Effects
      total_effect, total_se, total_p, # Total effect (c)
      direct_effect, direct_se, direct_p, # Direct effect (c')
      indirect_effect, sobel_se, sobel_p, # Indirect effect (a*b)
      sobel_Z_stat, # Sobel Z statistic
      prop_mediated
    ) # Proportion mediated

  return(all_effects)
}


docr_sobel_mediation <- function(data_use,
                                 outcome_var,
                                 intervention_var,
                                 mediation_var,
                                 co_vars_a = character(0),
                                 co_vars_total = character(0),
                                 co_vars_direct = character(0),
                                 min_samples = 10) {
  if (!is.data.frame(data_use)) {
    stop("data_use must be a data.frame")
  }

  all_vars <- unique(c(outcome_var, intervention_var, mediation_var,
                        co_vars_a, co_vars_total, co_vars_direct))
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
      tidyr::drop_na(rlang::sym(ov))

    if (nrow(data_current) < min_samples) next

    cv_a <- filter_covars(co_vars_a, data_current)
    cv_total <- filter_covars(co_vars_total, data_current)
    cv_direct <- filter_covars(co_vars_direct, data_current)

    # Path a: intervention -> mediator
    f2 <- paste0(mediation_var, " ~ ", intervention_var, make_cov_string(cv_a))
    # Total effect: intervention -> outcome
    f3 <- paste0(ov, " ~ ", intervention_var, make_cov_string(cv_total))
    # Direct + path b: intervention + mediator -> outcome
    f4 <- paste0(ov, " ~ ", intervention_var, " + ", mediation_var, make_cov_string(cv_direct))

    models <- list(
      m2 = tryCatch(docr_lm_med_test(df = data_current, form = f2, mt = "Intervention>Mediator"),
        error = function(e) data.frame()),
      m3 = tryCatch(docr_lm_med_test(df = data_current, form = f3, mt = "Intervention>Outcome"),
        error = function(e) data.frame()),
      m4 = tryCatch(docr_lm_med_test(df = data_current, form = f4, mt = "Intervention+Mediator>Outcome"),
        error = function(e) data.frame())
    )

    if (any(sapply(models, function(x) nrow(x) == 0))) next

    intervention_vars <- if (is.character(data_current[[intervention_var]]) || is.factor(data_current[[intervention_var]])) {
      paste0(intervention_var, levels(as.factor(data_current[[intervention_var]])))
    } else {
      intervention_var
    }

    sobel_results <- docr_extract_sobel_med_effects(models, intervention_vars, mediation_var)

    if (nrow(sobel_results) > 0) {
      sobel_results$outcome_var <- ov
      sobel_results$mediation_var <- mediation_var
      sobel_results$intervention_var <- intervention_var
      sobel_results$n_obs <- nrow(data_current)
      all_outcome_results <- dplyr::bind_rows(all_outcome_results, sobel_results)
    }
  }

  return(all_outcome_results)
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
#' Replaces \code{docr_sobel_mediation()}'s product-of-coefficients + Sobel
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
  family = match.arg(family)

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
      type_measure = "default"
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



docr_regularization_paths <- function(model_fit,
                                      name_conversion_use,
                                      highlight_var = NULL,
                                      ylim = NULL,
                                      plot_title = "LASSO Regularization Path") {

  lambda_min <- model_fit$lambda.min
  lambda_1se <- model_fit$lambda.1se

  # Classify variables by selection threshold
  coef_at_min <- coef(model_fit, s = "lambda.min")
  coef_at_1se <- coef(model_fit, s = "lambda.1se")
  vars_min <- setdiff(rownames(coef_at_min)[coef_at_min[,1] != 0], "(Intercept)")
  vars_1se <- setdiff(rownames(coef_at_1se)[coef_at_1se[,1] != 0], "(Intercept)")
  vars_min_only <- setdiff(vars_min, vars_1se)

  # Build coefficient paths with names joined once
  beta_matrix <- as.matrix(model_fit$glmnet.fit$beta)
  lambda_seq <- model_fit$glmnet.fit$lambda

  paths <- beta_matrix %>%
    as.data.frame() %>%
    tibble::rownames_to_column("variable") %>%
    tidyr::pivot_longer(-variable, names_to = "step", values_to = "coefficient") %>%
    dplyr::mutate(
      step_idx = as.integer(gsub("^s", "", step)) + 1L,
      log_lambda = log(lambda_seq[step_idx])
    ) %>%
    dplyr::select(-step, -step_idx) %>%
    dplyr::group_by(variable) %>%
    dplyr::filter(any(coefficient != 0)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      feature_id = gsub("^`|`$", "", variable),
      group = dplyr::case_when(
        variable %in% vars_1se ~ "1se",
        variable %in% vars_min_only ~ "min_only",
        TRUE ~ "other"
      )
    ) %>%
    dplyr::left_join(name_conversion_use, by = "feature_id") %>%
    dplyr::mutate(name_use = dplyr::coalesce(name_use, feature_id))

  # Labels at 90% of final value, post-stabilization
  final_values <- data.frame(
    variable = rownames(coef_at_min),
    final_coef = as.numeric(coef_at_min[, 1])
  ) %>% dplyr::filter(final_coef != 0)

  # Identify which variables to label and assign evenly-spaced x positions
  label_vars <- paths %>%
    dplyr::filter(group %in% c("1se", "min_only")) %>%
    dplyr::inner_join(final_values, by = "variable") %>%
    dplyr::filter(coefficient != 0) %>%
    dplyr::mutate(dist = abs(coefficient - 0.9 * final_coef)) %>%
    dplyr::group_by(variable) %>%
    dplyr::slice_min(dist, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::select(variable, group, name_use) %>%
    dplyr::left_join(
      paths %>%
        dplyr::filter(coefficient != 0) %>%
        dplyr::group_by(variable) %>%
        dplyr::slice_max(log_lambda, n = 1, with_ties = FALSE) %>%
        dplyr::ungroup() %>%
        dplyr::select(variable, orig_x = log_lambda),
      by = "variable"
    )

  x_range <- range(paths$log_lambda)
  x_pad <- diff(x_range) * 0.1
  if (nrow(label_vars) > 1) {
    label_vars <- label_vars %>%
      dplyr::arrange(orig_x) %>%
      dplyr::mutate(target_x = seq(x_range[1] + x_pad, x_range[2] - x_pad,
                                    length.out = dplyr::n()))
  } else {
    label_vars$target_x <- label_vars$orig_x
  }

  # Anchor each label on its variable's path at the nearest point to target_x
  labels <- label_vars %>%
    dplyr::mutate(label_id = dplyr::row_number()) %>%
    dplyr::left_join(
      paths %>% dplyr::select(variable, log_lambda, coefficient),
      by = "variable", relationship = "many-to-many"
    ) %>%
    dplyr::mutate(x_dist = abs(log_lambda - target_x)) %>%
    dplyr::group_by(label_id) %>%
    dplyr::slice_min(x_dist, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::select(variable, coefficient, log_lambda, group, name_use)

  # Lambda label y-position: use ylim if supplied, otherwise data range
  label_y <- if (!is.null(ylim)) ylim[2] * 0.95 else max(paths$coefficient) * 0.95

  # Build plot
  if (!is.null(highlight_var)) {
    hl_pattern <- paste0("^`?(", paste(highlight_var, collapse = "|"), ")`?$")
    hl_data <- paths %>% dplyr::filter(grepl(hl_pattern, variable))
    bg_data <- paths %>% dplyr::filter(!variable %in% unique(hl_data$variable))

    hl_labels <- labels %>% dplyr::filter(variable %in% unique(hl_data$variable))
    # Fallback for variables that never stabilize: use rightmost point
    missing <- setdiff(unique(hl_data$variable), hl_labels$variable)
    if (length(missing) > 0) {
      hl_labels <- dplyr::bind_rows(hl_labels,
        hl_data %>%
          dplyr::filter(variable %in% missing) %>%
          dplyr::group_by(variable) %>%
          dplyr::slice_min(log_lambda, n = 1) %>%
          dplyr::ungroup() %>%
          dplyr::select(variable, coefficient, log_lambda, group, name_use)
      )
    }

    color_map <- c("1se" = "red", "min_only" = "#2166AC", "other" = "black")
    y_range <- diff(range(paths$coefficient))

    g <- ggplot() +
      geom_line(data = bg_data,
                aes(x = log_lambda, y = coefficient, group = variable),
                color = "grey85", alpha = 0.2) +
      geom_line(data = hl_data,
                aes(x = log_lambda, y = coefficient,
                    group = variable, color = group),
                linewidth = 1.2) +
      scale_color_manual(values = color_map, guide = "none") +
      geom_vline(xintercept = log(lambda_min), linetype = "dashed") +
      geom_vline(xintercept = log(lambda_1se), linetype = "dotted") +
      annotate("text", x = log(lambda_min), y = label_y,
               label = "lambda*'.min'", parse = TRUE,
               vjust = -0.5, hjust = -0.1, size = 3,
               color = "#2166AC") +
      annotate("text", x = log(lambda_1se), y = label_y,
               label = "lambda*'.1se'", parse = TRUE,
               vjust = -0.5, hjust = -0.1, size = 3,
               color = "red") +
      ggrepel::geom_text_repel(
        data = hl_labels,
        aes(x = log_lambda, y = coefficient, label = name_use, color = group),
        size = 4, hjust = 0, segment.size = 0.3,
        nudge_y = ifelse(hl_labels$coefficient > 0, 1, -1) * y_range * 0.1,
        force = 2, max.overlaps = Inf) +
      labs(x = expression(log(lambda)), y = "Coefficient",
           title = plot_title,
           subtitle = paste0("Regularization Path: ",
                          paste(hl_labels$name_use, collapse = ", "))) +
      theme_classic()
  } else {
    y_range <- diff(range(paths$coefficient))

    g <- ggplot() +
      geom_line(data = paths %>% dplyr::filter(group == "other"),
                aes(x = log_lambda, y = coefficient, group = variable),
                color = "grey70", alpha = 0.3) +
      geom_line(data = paths %>% dplyr::filter(group == "min_only"),
                aes(x = log_lambda, y = coefficient, group = variable),
                color = "#2166AC", linewidth = 0.5) +
      geom_line(data = paths %>% dplyr::filter(group == "1se"),
                aes(x = log_lambda, y = coefficient, group = variable),
                color = "red", linewidth = 0.5) +
      geom_vline(xintercept = log(lambda_min), linetype = "dashed") +
      geom_vline(xintercept = log(lambda_1se), linetype = "dotted") +
      annotate("text", x = log(lambda_min), y = label_y,
               label = "lambda*'.min'", parse = TRUE,
               vjust = -0.5, hjust = -0.1, size = 3,
               color = "#2166AC") +
      annotate("text", x = log(lambda_1se), y = label_y,
               label = "lambda*'.1se'", parse = TRUE,
               vjust = -0.5, hjust = -0.1, size = 3,
               color = "red") +
      ggrepel::geom_text_repel(
        data = labels,
        aes(x = log_lambda, y = coefficient, label = name_use, color = group),
        size = 3,
        hjust = 0, segment.size = 0.3,
        nudge_y = ifelse(labels$coefficient > 0, 1, -1) * y_range * 0.1,
        force = 2, max.overlaps = Inf) +
      scale_color_manual(values = c("1se" = "red", "min_only" = "#2166AC"),
                         guide = "none") +
      labs(x = expression(log(lambda)), y = "Coefficient",
           title = plot_title) +
      theme_classic()
  }

  if (!is.null(ylim)) {
    g <- g + coord_cartesian(ylim = ylim)
  }

  return(g)
}


#' GO enrichment per feature group, for proteins, metabolites, and lipid classes
#'
#' @description
#' Runs the Figure 3 enrichment pipelines once per group: proteins via gene
#' symbol -> Entrez ID and \code{clusterProfiler::enricher()} against MSigDB M5
#' (GO) gene sets; metabolites (lipids excluded) via
#' \code{docr_inchikey_enrichment()} (source \code{R/metab_enrichment_IDSLGOA.R}).
#' Lipids, which are poorly covered by InChIKey GO sets, are instead tested for
#' enrichment of their \code{Broad_Group} class with the same hypergeometric
#' test, fold enrichment, and overlap > 3 rule as IDSL GOA. q-values are
#' computed as in Figure 3. All use only the tested features
#' (\code{universe_ids}) of that omics type as background, and a group is
#' tested per omics type only if it has at least \code{min_n} annotated features.
#'
#' @param group_df dataframe with \code{feature_id} and one group per feature
#' @param group_var name of the grouping column in \code{group_df}, as a string
#' @param universe_ids feature_ids tested (enrichment background)
#' @param annotation dataframe with \code{feature_id}, \code{modality}, \code{gene_name}, \code{Broad_Group} (Table S1)
#' @param inchi_key dataframe with \code{feature_id}, \code{inchi_key}
#' @param go_names_filepath,go_inchi_key_filepath metabolite GO files for \code{docr_inchikey_enrichment()}
#' @param min_n minimum annotated features per group and omics type to run enrichment
#'
#' @returns dataframe with one row per group x term: group column, omics ("P"/"M"/"L"),
#'   GO_term, Process, Overlap, All, Input, Fold Enrichment, Pvalue, qvalue, Overlap_Compounds
#'
#' @export
docr_go_enrichment <- function(group_df,
                               group_var,
                               universe_ids,
                               annotation,
                               inchi_key,
                               go_names_filepath,
                               go_inchi_key_filepath,
                               min_n = 10) {
  # Proteins: tested proteins with an Entrez ID, and MSigDB M5 GO sets
  prot <- annotation %>%
    dplyr::filter(feature_id %in% universe_ids, modality == "proteomics", !is.na(gene_name), gene_name != "") %>%
    dplyr::mutate(entrez_id = suppressMessages(AnnotationDbi::mapIds(
      org.Mm.eg.db::org.Mm.eg.db, keys = gene_name, column = "ENTREZID", keytype = "SYMBOL", multiVals = "first"
    ))) %>%
    dplyr::filter(!is.na(entrez_id))
  prot_universe <- unique(prot$entrez_id)
  term2gene <- msigdbr::msigdbr(species = "mouse", db_species = "MM", collection = "M5") %>%
    dplyr::select(gs_name, ncbi_gene)

  # Metabolites only (lipids excluded): tested features with an InChIKey (fix the stray byte as in Figure 3)
  metab_ids <- annotation$feature_id[annotation$modality == "metabolomics"]
  metab <- inchi_key %>%
    dplyr::filter(feature_id %in% universe_ids, feature_id %in% metab_ids) %>%
    dplyr::mutate(inchi_key = gsub("\\xca", "E", inchi_key, useBytes = TRUE))
  metab_universe <- unique(metab$inchi_key)

  # Lipids: tested lipids with a class, tested for Broad_Group enrichment
  lipid <- annotation %>%
    dplyr::filter(feature_id %in% universe_ids, modality == "lipidomics", !is.na(Broad_Group), Broad_Group != "")

  # q-values as in Figure 3, falling back to BH if qvalue() can't estimate pi0 (few tests)
  to_q <- function(p) {
    tryCatch(qvalue::qvalue(p, lambda = 0.05, pi0.method = "bootstrap")$qvalues,
             error = function(e) p.adjust(p, method = "BH"))
  }

  purrr::map_dfr(unique(as.character(group_df[[group_var]])), function(g) {
    ids <- group_df$feature_id[as.character(group_df[[group_var]]) == g]

    genes_sig <- unique(prot$entrez_id[prot$feature_id %in% ids])
    res_p <- NULL
    if (length(genes_sig) >= min_n) {
      er <- clusterProfiler::enricher(gene = genes_sig, universe = prot_universe, TERM2GENE = term2gene)
      if (!is.null(er) && nrow(er@result) > 0) {
        res_p <- er@result %>%
          dplyr::transmute(
            omics = "P", GO_term = Description,
            Process = as.integer(sub("/.*", "", BgRatio)), Overlap = Count,
            All = length(prot_universe), Input = length(genes_sig),
            `Fold Enrichment` = FoldEnrichment, Pvalue = pvalue, qvalue,
            Overlap_Compounds = geneID
          )
      }
    }

    iks_sig <- unique(metab$inchi_key[metab$feature_id %in% ids])
    res_m <- NULL
    if (length(iks_sig) >= min_n) {
      mr <- docr_inchikey_enrichment(
        input_inchi_vector = iks_sig, go_names_filepath = go_names_filepath,
        go_inchi_key_filepath = go_inchi_key_filepath, input_universe = metab_universe
      )
      if (!is.null(mr) && nrow(mr) > 0) {
        res_m <- mr %>%
          dplyr::transmute(
            omics = "M", GO_term = GO_name, Process, Overlap, All, Input,
            `Fold Enrichment`, Pvalue, qvalue = to_q(Pvalue),
            Overlap_Compounds = gsub("\\|", "/", Overlap_Compounds)
          )
      }
    }

    lipids_sig <- unique(lipid$feature_id[lipid$feature_id %in% ids])
    res_l <- NULL
    if (length(lipids_sig) >= min_n) {
      # Same test as IDSL GOA: hypergeometric P(overlap >= xm), fold enrichment (xm / xk) / (pl / xn)
      xn <- dplyr::n_distinct(lipid$feature_id)
      xk <- length(lipids_sig)
      res_l <- lipid %>%
        dplyr::summarise(
          Process = dplyr::n_distinct(feature_id),
          Overlap = sum(feature_id %in% lipids_sig),
          Overlap_Compounds = paste(sort(feature_id[feature_id %in% lipids_sig]), collapse = "/"),
          .by = Broad_Group
        ) %>%
        dplyr::mutate(
          omics = "L", GO_term = Broad_Group, All = xn, Input = xk,
          Pvalue = stats::phyper(Overlap - 1, Process, xn - Process, xk, lower.tail = FALSE),
          `Fold Enrichment` = (Overlap / xk) / (Process / xn)
        ) %>%
        dplyr::filter(Overlap > 3) %>%
        dplyr::mutate(qvalue = if (dplyr::n() > 0) to_q(Pvalue) else numeric(0)) %>%
        dplyr::select(omics, GO_term, Process, Overlap, All, Input, `Fold Enrichment`, Pvalue, qvalue, Overlap_Compounds)
    }

    dplyr::bind_rows(res_p, res_m, res_l) %>%
      dplyr::mutate(!!group_var := g)
  })
}
