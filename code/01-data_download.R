# =============================================================================
# Project: PARP Inhibitor Resistance Structural Biomarker Study
# Purpose: Data download and import from TCGA, COSMIC, ClinVar
# Note: Most data already downloaded during initial setup
# Author: Research Team
# Date: 2026-05-13
# =============================================================================

# Load Configuration
tryCatch(source("config/project_config.R"), error=function(e) source("../config/project_config.R"))

cat("=== Step 1: Data Download and Import ===\n")

# -----------------------------------------------------------------------------
# Check Data Status
# -----------------------------------------------------------------------------

cat("  Checking data availability...\n")

# TCGA-OV mutations
tcga_file <- file.path(DIR_DATA_RAW, "tcga_ov_somatic_mutation.rds")
if (file.exists(tcga_file)) {
  size <- file.info(tcga_file)$size / 1024 / 1024
  cat(sprintf("    [OK] TCGA-OV mutations: %.2f MB\n", size))
} else {
  cat("    [MISSING] TCGA-OV mutations not found\n")
  cat("    Run: source('code/01-data_download.R') to download\n")
}

# BRCA mutations extracted
brca_file <- file.path(DIR_DATA_PROCESSED, "brca_mutations_tcga_ov.rds")
if (file.exists(brca_file)) {
  brca_data <- readRDS(brca_file)
  n_samples <- length(unique(brca_data$Tumor_Sample_Barcode))
  n_mutations <- nrow(brca_data)
  cat(sprintf("    [OK] BRCA mutations: %d mutations in %d samples\n", n_mutations, n_samples))
}

# AlphaFold structures
af_brca1 <- file.path(DIR_DATA_EXTERNAL, "AF-P38398-F1-model_v6.pdb")
af_parp1 <- file.path(DIR_DATA_EXTERNAL, "AF-P09874-F1-model_v6.pdb")

if (file.exists(af_brca1)) {
  cat(sprintf("    [OK] BRCA1 AlphaFold structure (%.1f KB)\n", file.info(af_brca1)$size/1024))
}
if (file.exists(af_parp1)) {
  cat(sprintf("    [OK] PARP1 AlphaFold structure (%.1f KB)\n", file.info(af_parp1)$size/1024))
}
cat("    [NOTE] BRCA2: AlphaFold structure not available (protein too large)\n")

# ClinVar data
clinvar_file <- file.path(DIR_DATA_RAW, "clinvar_info.rds")
if (file.exists(clinvar_file)) {
  cat("    [OK] ClinVar info present\n")
}

# -----------------------------------------------------------------------------
# Summary
# -----------------------------------------------------------------------------

cat("\n  === Data Status Summary ===\n")

all_files <- list.files(DIR_DATA_RAW, full.names = FALSE)
processed_files <- list.files(DIR_DATA_PROCESSED, full.names = FALSE, pattern = "\\.rds$")
external_files <- list.files(DIR_DATA_EXTERNAL, full.names = FALSE, pattern = "\\.pdb$")

cat(sprintf("    Raw data files: %d\n", length(all_files)))
cat(sprintf("    Processed files: %d\n", length(processed_files)))
cat(sprintf("    External structures: %d\n", length(external_files)))

cat("  ============================\n\n")

cat("Step 1 Complete\n")
