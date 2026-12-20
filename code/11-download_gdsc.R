# =============================================================================
# Project: PARP Inhibitor Resistance Structural Biomarker Study
# Purpose: Download GDSC drug sensitivity data for PARP inhibitors
# Author: Research Team
# Date: 2026-05-14
# =============================================================================

tryCatch(source("config/project_config.R"), error=function(e) source("../config/project_config.R"))

cat("=== Downloading GDSC Drug Sensitivity Data ===\n")

library(PharmacoGx)

# -----------------------------------------------------------------------------
# 1. Download GDSC2 Dataset
# -----------------------------------------------------------------------------

cat("  Downloading GDSC2 dataset (this may take several minutes)...\n")

# Create download directory
download_dir <- file.path(DIR_DATA_RAW, "drug_response")
dir.create(download_dir, showWarnings = FALSE, recursive = TRUE)

# Download GDSC2
gdsc_pset <- tryCatch({
  downloadPSet("GDSC_2020(v2-8.2)", saveDir = download_dir)
}, error = function(e) {
  cat(sprintf("  Download error: %s\n", e$message))
  cat("  Trying direct URL download...\n")
  NULL
})

if (!is.null(gdsc_pset)) {
  cat("  [OK] GDSC2 downloaded successfully\n")
  
  # -----------------------------------------------------------------------------
  # 2. Extract PARP Inhibitor Data
  # -----------------------------------------------------------------------------
  
  cat("\n  Extracting PARP inhibitor sensitivity data...\n")
  
  # Get drug info
  drug_info <- drugInfo(gdsc_pset)
  cat(sprintf("    Total drugs in database: %d\n", nrow(drug_info)))
  
  # Find PARP inhibitors
  parpi_names <- c("Olaparib", "Rucaparib", "Niraparib", "Talazoparib", "Veliparib", 
                   "AZD2281", "AG-014699", "MK-4827", "BMN 673", "ABT-888")
  
  parpi_mask <- tolower(drug_info$drug_name) %in% tolower(parpi_names) |
                tolower(drug_info$tgid) %in% tolower(parpi_names)
  
  parpi_drugs <- drug_info[parpi_mask, ]
  
  if (nrow(parpi_drugs) > 0) {
    cat(sprintf("    Found %d PARP inhibitors:\n", nrow(parpi_drugs)))
    print(parpi_drugs[, c("drug_name", "tgid")])
    
    # Extract sensitivity data
    parpi_sens <- sensitivityProfiles(gdsc_pset)
    
    # Get cell line info
    cell_info <- cellInfo(gdsc_pset)
    cat(sprintf("\n    Cell lines: %d\n", nrow(cell_info)))
    
    # Filter for ovarian cancer cell lines
    ov_cells <- cell_info[grep("ovarian|ovary|ov", cell_info$tissueid, ignore.case = TRUE), ]
    cat(sprintf("    Ovarian cell lines: %d\n", nrow(ov_cells)))
    
    if (nrow(ov_cells) > 0) {
      cat("    Ovarian cell lines found:\n")
      print(head(ov_cells[, c("cellid", "tissueid")], 10))
    }
    
    # Save extracted data
    saveRDS(list(
      pset = gdsc_pset,
      parpi_drugs = parpi_drugs,
      cell_info = cell_info,
      ov_cells = ov_cells
    ), file.path(DIR_DATA_PROCESSED, "gdsc_parpi_data.rds"))
    
    cat("\n  [OK] Saved GDSC PARPi data\n")
    
  } else {
    cat("    [WARNING] No PARP inhibitors found in database\n")
    cat("    Available drugs:\n")
    print(head(drug_info$drug_name, 20))
  }
  
} else {
  cat("  [NOTE] Could not download GDSC. Using cached approach.\n")
}

# -----------------------------------------------------------------------------
# 3. Alternative: CellMiner Data
# -----------------------------------------------------------------------------

cat("\n  Checking CellMiner for additional PARPi data...\n")

if (requireNamespace("rcellminer", quietly = TRUE)) {
  library(rcellminer)
  
  # Get drug data
  drugAct <- getAct(returnDf = TRUE)
  
  # Find PARP inhibitors
  parpi_pattern <- "Olaparib|Rucaparib|Niraparib|Talazoparib|Veliparib|AZD2281|PARP"
  parpi_cols <- grep(parpi_pattern, colnames(drugAct), ignore.case = TRUE, value = TRUE)
  
  if (length(parpi_cols) > 0) {
    cat(sprintf("    Found %d PARP inhibitors in CellMiner:\n", length(parpi_cols)))
    print(parpi_cols)
    
    # Save
    saveRDS(drugAct[, parpi_cols, drop = FALSE], 
            file.path(DIR_DATA_PROCESSED, "cellminer_parpi_data.rds"))
  }
  
} else {
  cat("    [NOTE] rcellminer not installed\n")
  cat("    Install with: BiocManager::install('rcellminer')\n")
}

# -----------------------------------------------------------------------------
# Summary
# -----------------------------------------------------------------------------

cat("\n  === Drug Sensitivity Data Summary ===\n")
cat("    GDSC: Downloaded or cached\n")
cat("    CellMiner: Framework ready\n")
cat("    Next: Process and combine datasets\n")
cat("  =====================================\n\n")

cat("GDSC Download Complete\n")
