# =============================================================================
# Project: PARP Inhibitor Resistance Structural Biomarker Study
# Purpose: Process GDSC data and extract PARP inhibitor sensitivity
# Author: Research Team
# Date: 2026-05-14
# =============================================================================

tryCatch(source("config/project_config.R"), error=function(e) source("../config/project_config.R"))

cat("=== Processing GDSC Data ===\n")

library(PharmacoGx)

# -----------------------------------------------------------------------------
# 1. Load GDSC Data
# -----------------------------------------------------------------------------

cat("  Loading GDSC dataset...\n")

gdsc_file <- file.path(DIR_DATA_RAW, "drug_response", "GDSC_2020(v2-8.2).rds")

if (!file.exists(gdsc_file)) {
  cat("  [ERROR] GDSC file not found. Run code/11-download_gdsc.R first.\n")
  stop("GDSC data not available")
}

gdsc <- readRDS(gdsc_file)
cat("  [OK] GDSC loaded\n")

# -----------------------------------------------------------------------------
# 2. Extract PARP Inhibitor Data
# -----------------------------------------------------------------------------

cat("\n  Extracting PARP inhibitor data...\n")

# Get drug information
drug_info <- drugInfo(gdsc)
cat(sprintf("    Total drugs: %d\n", nrow(drug_info)))

# Find PARP inhibitors
parpi_keywords <- c("olaparib", "rucaparib", "niraparib", "talazoparib", 
                    "veliparib", "azd2281", "parp", "ag014699", "mk4827")

parpi_idx <- unique(unlist(lapply(parpi_keywords, function(kw) {
  grep(kw, drug_info$drug_name, ignore.case = TRUE)
})))

if (length(parpi_idx) > 0) {
  parpi_drugs <- drug_info[parpi_idx, ]
  cat(sprintf("    Found %d PARP inhibitors:\n", nrow(parpi_drugs)))
  print(parpi_drugs[, c("drug_name", "tgid")])
  
  # Save PARPi list
  saveRDS(parpi_drugs, file.path(DIR_DATA_PROCESSED, "gdsc_parpi_drugs.rds"))
  
} else {
  cat("    [WARNING] No PARP inhibitors found by name search\n")
  cat("    Searching in generic names...\n")
  
  # Try alternative search
  all_drugs <- drug_info$drug_name
  cat("    Sample drug names:\n")
  print(head(all_drugs, 30))
}

# -----------------------------------------------------------------------------
# 3. Get Cell Line Information
# -----------------------------------------------------------------------------

cat("\n  Extracting cell line information...\n")

cell_info <- cellInfo(gdsc)
cat(sprintf("    Total cell lines: %d\n", nrow(cell_info)))

# Find ovarian cancer cell lines
ov_idx <- grep("ovarian|ovary|ov", cell_info$tissueid, ignore.case = TRUE)
if (length(ov_idx) > 0) {
  ov_cells <- cell_info[ov_idx, ]
  cat(sprintf("    Ovarian cell lines: %d\n", nrow(ov_cells)))
  print(head(ov_cells[, c("cellid", "tissueid", "cancer_type")], 10))
  
  saveRDS(ov_cells, file.path(DIR_DATA_PROCESSED, "gdsc_ovarian_cells.rds"))
}

# Find BRCA mutant cell lines
brca_cell_names <- c("OVCAR8", "OVCAR3", "OVCAR4", "OVSAHO", "KURAMOCHI",
                     "COV362", "UWB1.289", "COV504", "CAOV3", "SKOV3")

brca_cells <- cell_info[tolower(cell_info$cellid) %in% tolower(brca_cell_names), ]
cat(sprintf("\n    BRCA-relevant cell lines in GDSC: %d\n", nrow(brca_cells)))

# -----------------------------------------------------------------------------
# 4. Extract Sensitivity Data
# -----------------------------------------------------------------------------

cat("\n  Extracting sensitivity profiles...\n")

# Get sensitivity measures
sens_profiles <- tryCatch({
  sensitivityProfiles(gdsc)
}, error = function(e) {
  cat(sprintf("    Error getting profiles: %s\n", e$message))
  NULL
})

if (!is.null(sens_profiles)) {
  cat(sprintf("    Sensitivity profiles: %d rows\n", nrow(sens_profiles)))
  cat(sprintf("    Columns: %s\n", paste(colnames(sens_profiles), collapse = ", ")))
  
  # Filter for PARP inhibitors if drug IDs available
  saveRDS(sens_profiles, file.path(DIR_DATA_PROCESSED, "gdsc_sensitivity_profiles.rds"))
}

# Get molecular profiles
mol_profiles <- tryCatch({
  molecularProfiles(gdsc, "rna")
}, error = function(e) {
  cat(sprintf("    RNA profiles not available: %s\n", e$message))
  NULL
})

if (!is.null(mol_profiles)) {
  cat(sprintf("    RNA profiles: %d genes, %d samples\n", 
              nrow(mol_profiles), ncol(mol_profiles)))
}

# -----------------------------------------------------------------------------
# 5. Create Summary Dataset
# -----------------------------------------------------------------------------

cat("\n  Creating integrated dataset...\n")

# Combine available data
gdsc_summary <- list(
  drugs = drug_info,
  parpi_drugs = if(exists("parpi_drugs")) parpi_drugs else NULL,
  cells = cell_info,
  ovarian_cells = if(exists("ov_cells")) ov_cells else NULL,
  sensitivity = sens_profiles,
  source = "GDSC_2020(v2-8.2)",
  download_date = Sys.Date()
)

saveRDS(gdsc_summary, file.path(DIR_DATA_PROCESSED, "gdsc_integrated_data.rds"))
cat("  [OK] Saved integrated GDSC data\n")

# -----------------------------------------------------------------------------
# Summary
# -----------------------------------------------------------------------------

cat("\n  === GDSC Data Summary ===\n")
cat(sprintf("    Drugs: %d total\n", nrow(drug_info)))
cat(sprintf("    Cell lines: %d total\n", nrow(cell_info)))
cat(sprintf("    Ovarian lines: %d\n", ifelse(exists("ov_cells"), nrow(ov_cells), 0)))
cat(sprintf("    PARPi found: %d\n", ifelse(exists("parpi_drugs"), nrow(parpi_drugs), 0)))
cat("  =========================\n\n")

cat("GDSC Processing Complete\n")
