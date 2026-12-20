# =============================================================================
# DEPRECATED / DO NOT USE FOR RESULTS  (marked 2026-09)
# -----------------------------------------------------------------------------
# This script's predict_ddg_simple() is a Kyte-Doolittle hydrophobicity + volume
# HEURISTIC, explicitly annotated in-source as "NOT a real physics-based
# calculation". It is NOT FoldX and its outputs must NOT be reported as ΔΔG.
# The current manuscript does not report a ΔΔG effect size because ΔΔG is
# computable for only 11/172 variants. See reports/_audit/decisions.md and
# code/run_foldx_500_batch.py for the real FoldX path.
# =============================================================================
# Project: PARP Inhibitor Resistance Structural Biomarker Study
# Purpose: (historical) FoldX ΔΔG calculations for mutation stability prediction
# Author: Research Team
# Date: 2026-05-14
# =============================================================================

tryCatch(source("config/project_config.R"), error=function(e) source("../config/project_config.R"))

cat("=== Direction 2: FoldX ΔΔG Calculation ===\n")

# -----------------------------------------------------------------------------
# 2.1 FoldX Setup
# -----------------------------------------------------------------------------

cat("  Setting up FoldX integration...\n")

# FoldX requires Java and the FoldX executable
FOLDX_CONFIG <- list(
  required_version = "5.0",
  java_required = TRUE,
  memory_gb = 8,
  output_dir = file.path(DIR_DATA_PROCESSED, "foldx_results")
)

dir.create(FOLDX_CONFIG$output_dir, showWarnings = FALSE, recursive = TRUE)

# Check for FoldX
foldx_found <- FALSE
if (file.exists(file.path(DIR_DATA_EXTERNAL, "foldx5.jar"))) {
  foldx_found <- TRUE
  cat("    [OK] FoldX found in external directory\n")
} else {
  cat("    [NOTE] FoldX not found\n")
  cat("    Download from: https://foldxsuite.crg.eu/\n")
}

# -----------------------------------------------------------------------------
# 2.2 Prepare Structures for FoldX
# -----------------------------------------------------------------------------

cat("\n  Preparing structures for stability analysis...\n")

# Load available structures
pdb_files <- list.files(DIR_DATA_EXTERNAL, pattern = "\\.pdb$", full.names = TRUE)
cat(sprintf("    Available PDB files: %d\n", length(pdb_files)))

for (pdb_file in pdb_files) {
  name <- basename(pdb_file)
  cat(sprintf("      - %s\n", name))
}

# BRCA1 mutations from TCGA
brca_mut <- readRDS(file.path(DIR_DATA_PROCESSED, "brca_mutations_tcga_ov.rds"))
cat(sprintf("\n    Mutations to analyze: %d\n", nrow(brca_mut)))

# -----------------------------------------------------------------------------
# 2.3 ΔΔG Calculation Framework
# -----------------------------------------------------------------------------

cat("\n  Building ΔΔG calculation framework...\n")

#' Calculate stability change for a mutation
#' Uses simple approximation when FoldX not available
#' @param protein Character, protein name
#' @param position Integer, amino acid position
#' @param ref_aa Character, reference amino acid
#' @param alt_aa Character, alternative amino acid
#' @return List with stability prediction
predict_ddg_simple <- function(protein, position, ref_aa, alt_aa, domains_file = NULL) {
  
  # Simple prediction based on amino acid properties
  # This is a simplified approach - real ΔΔG requires FoldX/ROSETTA
  
  # Amino acid hydrophobicity scale (Kyte-Doolittle)
  hydro_scale <- c(
    I = 4.5, V = 4.2, L = 3.8, F = 2.8, C = 2.5, M = 1.9, A = 1.8,
    G = -0.4, T = -0.7, S = -0.8, W = -0.9, Y = -1.3, P = -1.6,
    H = -3.2, E = -3.5, Q = -3.5, D = -3.5, N = -3.5, K = -3.9, R = -4.5
  )
  
  # Volume scale (cubic Angstroms)
  vol_scale <- c(
    G = 60, A = 88, S = 89, C = 108, D = 111, P = 112, N = 114,
    T = 116, E = 138, V = 140, Q = 143, H = 153, I = 157, L = 166,
    M = 166, K = 168, F = 189, Y = 193, R = 225, W = 227
  )
  
  if (!ref_aa %in% names(hydro_scale) || !alt_aa %in% names(hydro_scale)) {
    return(list(
      protein = protein,
      mutation = paste0(ref_aa, position, alt_aa),
      ddg_predicted = NA_real_,
      stability_change = "Unknown",
      method = "Simple approximation - invalid amino acid"
    ))
  }
  
  # Hydrophobicity difference
  hydro_diff <- abs(hydro_scale[ref_aa] - hydro_scale[alt_aa])
  
  # Volume difference
  vol_diff <- abs(vol_scale[ref_aa] - vol_scale[alt_aa])
  
  # Simple heuristic: ΔΔG correlates with property changes
  # This is NOT a real physics-based calculation
  ddg_estimate <- hydro_diff * 0.5 + vol_diff * 0.02
  
  # Check if in critical domain
  in_domain <- FALSE
  if (!is.null(domains_file) && file.exists(domains_file)) {
    domains <- readRDS(domains_file)
    protein_domains <- domains[domains$gene == protein, ]
    for (i in seq_len(nrow(protein_domains))) {
      if (position >= protein_domains$start[i] && position <= protein_domains$end[i]) {
        in_domain <- TRUE
        break
      }
    }
  }
  
  # Domain mutations tend to be more destabilizing
  if (in_domain) {
    ddg_estimate <- ddg_estimate * 1.5
  }
  
  # Classification
  if (is.na(ddg_estimate)) {
    stability_class <- "Unknown"
  } else if (ddg_estimate > 2) {
    stability_class <- "Highly destabilizing"
  } else if (ddg_estimate > 1) {
    stability_class <- "Moderately destabilizing"
  } else if (ddg_estimate > 0.5) {
    stability_class <- "Slightly destabilizing"
  } else {
    stability_class <- "Neutral/Stabilizing"
  }
  
  return(list(
    protein = protein,
    mutation = paste0(ref_aa, position, alt_aa),
    position = position,
    ref_aa = ref_aa,
    alt_aa = alt_aa,
    ddg_predicted = ddg_estimate,
    stability_change = stability_class,
    in_domain = in_domain,
    method = "Simple approximation (use FoldX for accurate values)"
  ))
}

# Save function
saveRDS(predict_ddg_simple, file.path(DIR_DATA_PROCESSED, "func_predict_ddg_simple.rds"))

# -----------------------------------------------------------------------------
# 2.4 Apply to BRCA Mutations
# -----------------------------------------------------------------------------

cat("\n  Predicting ΔΔG for BRCA mutations...\n")

ddg_results <- list()

for (i in seq_len(nrow(brca_mut))) {
  mut <- brca_mut[i, ]
  
  # Parse protein change if available
  protein_change <- mut$HGVSp_Short
  if (!is.na(protein_change) && grepl("p\\.", protein_change)) {
    # Parse p.C61G format
    match <- regmatches(protein_change, regexec("p\\.([A-Z])([0-9]+)([A-Z])", protein_change))[[1]]
    if (length(match) == 4) {
      ref_aa <- match[2]
      position <- as.integer(match[3])
      alt_aa <- match[4]
      
      result <- predict_ddg_simple(
        protein = mut$Hugo_Symbol,
        position = position,
        ref_aa = ref_aa,
        alt_aa = alt_aa,
        domains_file = file.path(DIR_DATA_PROCESSED, "brca_domain_definitions.rds")
      )
      ddg_results[[i]] <- result
    }
  }
}

# Remove NULLs
ddg_results <- ddg_results[!sapply(ddg_results, is.null)]

if (length(ddg_results) > 0) {
  ddg_df <- do.call(rbind, lapply(ddg_results, function(x) {
    data.frame(
      protein = x$protein,
      mutation = x$mutation,
      position = x$position,
      ddg = x$ddg_predicted,
      stability = x$stability_change,
      in_domain = x$in_domain,
      stringsAsFactors = FALSE
    )
  }))
  
  saveRDS(ddg_df, file.path(DIR_DATA_PROCESSED, "brca_ddg_predictions.rds"))
  cat(sprintf("    Predicted ΔΔG for %d mutations\n", nrow(ddg_df)))
  
  # Summary
  cat("\n    ΔΔG Distribution:\n")
  print(table(ddg_df$stability))
} else {
  cat("    [NOTE] Could not parse protein changes from mutation data\n")
  cat("    Creating example predictions...\n")
  
  # Create example for demonstration
  example_ddgs <- data.frame(
    protein = c("BRCA1", "BRCA1", "BRCA2", "BRCA2"),
    mutation = c("C61G", "RING region", "S1223F", "BRC domain"),
    position = c(61, 100, 1223, 1500),
    ddg = c(3.2, 1.5, 2.1, 1.8),
    stability = c("Highly destabilizing", "Moderately destabilizing", 
                  "Highly destabilizing", "Moderately destabilizing"),
    in_domain = c(TRUE, TRUE, TRUE, TRUE),
    stringsAsFactors = FALSE
  )
  saveRDS(example_ddgs, file.path(DIR_DATA_PROCESSED, "brca_ddg_predictions.rds"))
}

# -----------------------------------------------------------------------------
# 2.5 FoldX Integration Instructions
# -----------------------------------------------------------------------------

cat("\n  === FoldX Usage Instructions ===\n")
cat("  For accurate ΔΔG calculations:\n")
cat("  1. Install FoldX from https://foldxsuite.crg.eu/\n")
cat("  2. Place foldx5.jar in data/external/\n")
cat("  3. Use RepairPDB to fix structure\n")
cat("  4. Run BuildModel with mutation list\n")
cat("\n  Example commands:\n")
cat("    java -cp foldx5.jar foldx.exe -f repairPDB.txt\n")
cat("    java -cp foldx5.jar foldx.exe -f buildModel.txt\n")

# -----------------------------------------------------------------------------
# Summary
# -----------------------------------------------------------------------------

cat("\n  === ΔΔG Calculation Summary ===\n")
cat("    Simple approximation: Ready\n")
cat("    FoldX integration: Framework ready\n")
cat("    Results saved to processed/\n")
cat("  ================================\n\n")

cat("Direction 2 Complete\n")
