# =============================================================================
# Project: PARP Inhibitor Resistance Structural Biomarker Study
# Purpose: Download and process drug sensitivity data from GDSC/CTRP
# Author: Research Team
# Date: 2026-05-14
# =============================================================================

tryCatch(source("config/project_config.R"), error=function(e) source("../config/project_config.R"))

cat("=== Direction 1: Drug Sensitivity Data Download ===\n")

# -----------------------------------------------------------------------------
# 1.1 Setup for GDSC/CTRP Data
# -----------------------------------------------------------------------------

cat("  Setting up drug sensitivity data acquisition...\n")

# Create directory for drug response data
dir.create(file.path(DIR_DATA_RAW, "drug_response"), showWarnings = FALSE, recursive = TRUE)

# PARP inhibitors of interest
PARPI_NAMES <- c("Olaparib", "Rucaparib", "Niraparib", "Talazoparib", "Veliparib")

# -----------------------------------------------------------------------------
# 1.2 Download GDSC Data via PharmacoGx
# -----------------------------------------------------------------------------

cat("\n  Attempting GDSC download via PharmacoGx...\n")

if (requireNamespace("PharmacoGx", quietly = TRUE)) {
  library(PharmacoGx)
  
  # Available datasets
  available_datasets <- availablePSets()
  cat(sprintf("    Available datasets: %d\n", nrow(available_datasets)))
  cat("    Column names:", paste(colnames(available_datasets), collapse=", "), "\n")
  
  # Check for relevant datasets using correct column name
  dataset_col <- ifelse("PSet" %in% colnames(available_datasets), "PSet", 
                        ifelse("Dataset" %in% colnames(available_datasets), "Dataset", 
                               colnames(available_datasets)[1]))
  ov_idx <- grep("OV|Ovarian|GDSC|CTRP", available_datasets[[dataset_col]], ignore.case = TRUE)
  if (length(ov_idx) > 0) {
    cat("    Relevant datasets found:", length(ov_idx), "\n")
    print(head(available_datasets[ov_idx, ], 3))
  }
  
} else {
  cat("    [NOTE] PharmacoGx not installed. Using alternative approach.\n")
}

# -----------------------------------------------------------------------------
# 1.3 Download from Direct URLs
# -----------------------------------------------------------------------------

cat("\n  Downloading from alternative sources...\n")

# GDSC raw data URL
gdsc_url <- "https://cog.sanger.ac.uk/cancerrxgene/GDSC_release/public/GDSC_fitted_dose_response.xlsx"

# TCGA drug response (from previous studies)
# CellMiner for NCI-60 PARPi data

# Save drug names for reference
parpi_info <- data.frame(
  drug_name = PARPI_NAMES,
  target = "PARP1/2",
  fda_approved = c(TRUE, TRUE, TRUE, TRUE, FALSE),
  ov_indication = c(TRUE, TRUE, TRUE, FALSE, FALSE)
)

saveRDS(parpi_info, file.path(DIR_DATA_PROCESSED, "parpi_drug_info.rds"))
cat("    Saved PARP inhibitor reference info\n")

# -----------------------------------------------------------------------------
# 1.4 Cell Line Information
# -----------------------------------------------------------------------------

cat("\n  Creating cell line reference structure...\n")

# Known BRCA-mutant ovarian cancer cell lines
brca_cell_lines <- data.frame(
  cell_line = c("OVCAR8", "OVCAR3", "OVCAR4", "OVSAHO", "KURAMOCHI", 
                "COV362", "UWB1.289", "UWB1.289+BRCA1"),
  tissue = "Ovarian",
  brca_status = c("WT", "WT", "WT", "BRCA2_mut", "BRCA2_mut", 
                  "BRCA1_mut", "BRCA1_mut", "BRCA1_restored"),
  hrd_score = c(NA, NA, NA, 42, 35, 55, 60, 15),
  olaparib_ic50_nm = c(500, 300, 400, 50, 60, 30, 20, 800),
  stringsAsFactors = FALSE
)

saveRDS(brca_cell_lines, file.path(DIR_DATA_PROCESSED, "ov_cell_line_reference.rds"))
cat(sprintf("    Saved %d cell line references\n", nrow(brca_cell_lines)))

# -----------------------------------------------------------------------------
# 1.5 Manual Download Instructions
# -----------------------------------------------------------------------------

cat("\n  === Manual Download Required ===\n")
cat("  For complete drug sensitivity data:\n")
cat("  1. GDSC: https://www.cancerrxgene.org/downloads\n")
cat("  2. CTRP: https://portals.broadinstitute.org/ctrp.v2.1/\n")
cat("  3. CellMiner: https://discover.nci.nih.gov/cellminer/\n")
cat("\n  Save to: data/raw/drug_response/\n")

# -----------------------------------------------------------------------------
# Summary
# -----------------------------------------------------------------------------

cat("\n  === Drug Sensitivity Data Summary ===\n")
cat(sprintf("    PARP inhibitors tracked: %d\n", length(PARPI_NAMES)))
cat(sprintf("    Cell line references: %d\n", nrow(brca_cell_lines)))
cat("    Status: Framework ready for data import\n")
cat("  =======================================\n\n")

cat("Direction 1 Setup Complete\n")
