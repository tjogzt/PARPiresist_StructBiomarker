# =============================================================================
# Project: PARP Inhibitor Resistance Structural Biomarker Study
# Purpose: Quick verification of project setup
# Inputs: All project files
# Outputs: Verification report
# Author: Research Team
# Date: 2026-05-13
# =============================================================================

# -----------------------------------------------------------------------------
# Load Configuration
# -----------------------------------------------------------------------------

cat("=== Project Verification Script ===\n\n")

# Test path detection
source("config/project_config.R")

# Check directories
cat("1. Directory Structure:\n")
dirs_to_check <- c(DIR_DATA_RAW, DIR_DATA_PROCESSED, DIR_DATA_EXTERNAL,
                   DIR_CODE, DIR_RESULTS, DIR_FIGURES, DIR_TABLES)
for (d in dirs_to_check) {
  status <- ifelse(dir.exists(d), "[OK]", "[MISSING]")
  cat(sprintf("   %s %s\n", status, d))
}

# Check code files
cat("\n2. Code Files:\n")
code_files <- list.files(DIR_CODE, pattern = "\\.R$", full.names = FALSE)
for (f in sort(code_files)) {
  cat(sprintf("   [OK] %s\n", f))
}

# Check configuration
cat("\n3. Configuration:\n")
cat(sprintf("   Project Seed: %d\n", PROJECT_SEED))
cat(sprintf("   Base Font Size: %d pt\n", FONT_SIZE_BASE))
cat(sprintf("   Panel Width (Single): %.2f inch\n", PANEL_W_SINGLE))

# Summary
cat("\n========================================\n")
cat("Project verification complete!\n")
cat("========================================\n")
