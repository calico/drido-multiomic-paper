# Install and load necessary packages
suppressMessages(library(mgcv))
suppressMessages(library(tidyverse))
library(future)
library(furrr)

# set
local_filepath <- "~/workspace/drido-multiomic-paper"
output_filepath <- "~/workspace/docr_data/MS1553"
new_folder <- "gam_models_PLL_7"

source(file.path(local_filepath, "R/normalization_functions.R"))
source(file.path(local_filepath, "R/statistics_functions.R"))
source(file.path(local_filepath, "R/figure_functions.R"))

print("Libraries loaded")

### Load and clean molecular data ----
lipidomics_data <- "inst/extdata/20250128-Normalized-Lipidomics-Data.Rds"
metabolomics_data <- "inst/extdata/20260901-Normalized-Metabolomics-Data.Rds"
proteomics_data <- "inst/extdata/20250129-Normalized-Proteomics-Data.Rds"
phenotype_data <- "inst/extdata/DOCR_Phenotype_Data.csv"
name_conv_file <- "inst/supp_tables/Table_S1_CompoundAnnotations.csv"
name_conversion_use <- read.csv(file.path(local_filepath, name_conv_file)) %>%
  dplyr::select(feature_id, name_use)

# import data
data_use <- docr_make_final_data(
  metabolomics_data_filepath = file.path(local_filepath, metabolomics_data),
  proteomics_data_filepath = file.path(local_filepath, proteomics_data),
  lipidomics_data_filepath = file.path(local_filepath, lipidomics_data),
  phenotype_data_filepath = file.path(local_filepath, phenotype_data),
  name_conversion_key = name_conversion_use
)

print("Functions and files loaded")

# get baseline data
data_use <- data_use %>%
  dplyr::filter(modality != "physiological") %>% 
  dplyr::group_by(trait_id) %>%
  dplyr::mutate(trait_value = as.numeric(scale(trait_value, center = T, scale = F))) %>%
  dplyr::ungroup()

baseline <- data_use %>%
  dplyr::group_by(mouse_id, trait_id) %>%
  dplyr::arrange(desc(days_remaining)) %>%
  dplyr::slice_head(n = 1)

non_baseline <- data_use %>%
  dplyr::anti_join(baseline,
                   by = c("mouse_id", "trait_id", "days_remaining")) %>%
  dplyr::left_join(baseline %>% 
                     dplyr::select(mouse_id, trait_id, baseline_value = trait_value),
                   by = c("mouse_id", "trait_id"))

invisible(gc())

print("Data combined; starting models")

future::plan(future::multisession, workers = future::availableCores() - 1)

furrr::future_walk(
  .x = unique(non_baseline$trait_id),
  .progress = TRUE,
  function(current_phenotype = .x) {
    tryCatch(
      {
        phenotype_subset <- non_baseline %>%
          dplyr::filter(trait_id == current_phenotype)
    
          model_b <- mgcv::gam(
            trait_value ~ s(PLL) + diet + fasting + baseline_value + s(mouse_id, bs = "re"),
            data = phenotype_subset, method = "REML"
          )

        # Save models
        model_pll_return <- list()
        model_pll_return[[current_phenotype]] <- list(
          with_baseline = model_b)

        saveRDS(model_pll_return,
          file = paste0(file.path(output_filepath, new_folder, gsub("\\/|:|\\\\", "-", current_phenotype)), ".Rds")
        )

        return(invisible())
      },
      error = function(e) {
        cat("Error for ", current_phenotype, ": ", e$message, "\n",
            file = file.path(output_filepath, "gam_errors.log"), append = TRUE)
      },
      warning = function(w) {
        cat("Warning for ", current_phenotype, ": ", w$message, "\n",
            file = file.path(output_filepath, "gam_errors.log"), append = TRUE)
      }
    ) # end tryCatch
  }
) # End future walk

future::plan(sequential)

### Process Models ### -------

# Make new data
# mouse_id added in docr_gam_predict() fxn
new_data <- data.frame(
  PLL = seq(0.3, 1, by = 0.01), # predict every 1% PLL
  fasting = "No",
  baseline_value = 0
)

print("Reading in files")

# Collect results from models
future::plan(future::multisession, workers = future::availableCores() - 1)
results <- furrr::future_map(
  .x = list.files(file.path(output_filepath, new_folder), full.names = TRUE),
  ~ docr_gam_process(
    mt = .x,
    new_data = new_data
  ),
  .options = furrr_options(seed = TRUE),
  .progress = TRUE
)
future::plan(future::sequential)
print("Files read")

# Combine all results
all_summary_data <- purrr::map_dfr(results, ~ .x$summary)
all_prediction_data <- purrr::map_dfr(results, ~ .x$prediction)

# Process residual data
all_residual_data <- list()
for (res in results) {
  if (is.null(res$residual) || length(names(res$residual)) == 0) next
  trait <- names(res$residual)[1]
  if (length(res$residual[[trait]]) == 0) next
  all_residual_data[[trait]] <- res$residual[[trait]]
}

# Parsed models kept next to the model files (as before), so clustering can be rerun without reprocessing
saveRDS(
  list(all_summary_data, all_prediction_data, all_residual_data),
  file = file.path(local_filepath, "inst/extdata", paste0(gsub("-", "", Sys.Date()), "-GAM-Models-Parsed-Baseline.Rds"))
)
print("Parsed models saved")
