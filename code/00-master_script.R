# =============================================================================
# Project: PARP Inhibitor Resistance Structural Biomarker Study
# Purpose: Master script for running complete analysis pipeline
# Author: Research Team
# Date: 2026-05-13
# =============================================================================

cat("\n")
cat("========================================\n")
cat("PARP Inhibitor Resistance Structural\n")
cat("Biomarker Analysis Pipeline\n")
cat("========================================\n\n")

# Get script directory
script_dir <- tryCatch({
  dirname(sys.frame(1)$ofile)
}, error = function(e) {
  getwd()
})

# Load configuration
config_file <- file.path("config", "project_config.R")
if (!file.exists(config_file)) {
  config_file <- file.path("..", "config", "project_config.R")
}
source(config_file)

# Start time
start_time <- Sys.time()

# -----------------------------------------------------------------------------
# Run Analysis Steps
# -----------------------------------------------------------------------------

steps <- list(
  list(name = "Data Download", file = "01-data_download.R"),
  list(name = "BRCA Mutation Analysis", file = "02-brca_mutation_analysis.R"),
  list(name = "Structure Prediction", file = "03-structure_prediction.R"),
  list(name = "Reversion Mutation Analysis", file = "04-reversion_mutation_analysis.R"),
  list(name = "PARP1 Variant Analysis", file = "05-parp1_variant_analysis.R"),
  list(name = "Sensitivity Prediction Model", file = "06-sensitivity_prediction_model.R"),
  list(name = "Main Figures", file = "07-main_figures.R")
)

results <- list()

for (step in steps) {
  cat(sprintf("\n=== Step: %s ===\n", step$name))
  
  step_start <- Sys.time()
  
  tryCatch({
    source(file.path("code", step$file))
    results[[step$name]] <- list(
      status = "SUCCESS",
      time = as.numeric(difftime(Sys.time(), step_start, units = "secs"))
    )
    cat(sprintf("[%s] Completed in %.1f seconds\n", 
                results[[step$name]]$status,
                results[[step$name]]$time))
  }, error = function(e) {
    results[[step$name]] <- list(
      status = paste("ERROR:", e$message),
      time = NA
    )
    cat(sprintf("[ERROR] %s\n", e$message))
  })
}

# -----------------------------------------------------------------------------
# Summary
# -----------------------------------------------------------------------------

cat("\n\n")
cat("========================================\n")
cat("Pipeline Summary\n")
cat("========================================\n\n")

total_time <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))

for (name in names(results)) {
  r <- results[[name]]
  cat(sprintf("  %-30s %s (%.1fs)\n", name, r$status, r$time))
}

cat(sprintf("\n  Total time: %.1f seconds\n", total_time))
cat("========================================\n")

# Log pipeline run
log_entry <- data.frame(
  timestamp = Sys.time(),
  total_time_sec = total_time,
  steps_completed = sum(sapply(results, function(x) x$status == "SUCCESS")),
  steps_total = length(steps)
)

log_file <- file.path(DIR_RESULTS, "pipeline_run_log.csv")
if (file.exists(log_file)) {
  log_all <- read.csv(log_file)
  log_all <- rbind(log_all, log_entry)
} else {
  log_all <- log_entry
}
write.csv(log_all, log_file, row.names = FALSE)

cat("\nPipeline log saved.\n")
