# =============================================================================
# Project: PARP Inhibitor Resistance Structural Biomarker Study
# Purpose: Analyze reversion mutations and predict structural restoration
# Inputs: BRCA mutation data and structure models
# Outputs: Reversion mutation predictions and structural restoration analysis
# Author: Research Team
# Date: 2026-05-13
# =============================================================================

# Load Configuration
tryCatch(source("config/project_config.R"), error=function(e) source("../config/project_config.R"))
set_project_seed(PROJECT_SEED)

cat("=== Step 4: Reversion Mutation Analysis ===\n")

# -----------------------------------------------------------------------------
# 4.1 Define Reversion Mutation Categories
# -----------------------------------------------------------------------------

cat("  Defining reversion mutation categories...\n")

REVERSION_TYPES <- list(
  IN_FRAME_DELETION = list(
    name = "In-frame Deletion",
    mechanism = "Deletion removes frameshift but preserves reading frame",
    structural_impact = "May retain critical domains",
    frequency = "Common"
  ),
  SECONDARY_MUTATION = list(
    name = "Secondary Point Mutation",
    mechanism = "Second mutation restores original reading frame",
    structural_impact = "Depends on position and amino acid change",
    frequency = "Most common"
  ),
  SPLICE_VARIANT = list(
    name = "Alternative Splicing",
    mechanism = "Alternative splicing skips mutated exon",
    structural_impact = "Domain truncation possible",
    frequency = "Variable"
  ),
  BACK_MUTATION = list(
    name = "Back Mutation",
    mechanism = "Exact reversal of original mutation",
    structural_impact = "Full restoration",
    frequency = "Rare"
  )
)

saveRDS(REVERSION_TYPES, file.path(DIR_DATA_PROCESSED, "reversion_types.rds"))
cat(sprintf("    Defined %d reversion types\n", length(REVERSION_TYPES)))

# -----------------------------------------------------------------------------
# 4.2 Reading Frame Analysis
# -----------------------------------------------------------------------------

cat("  Setting up reading frame analysis...\n")

analyze_reading_frame <- function(gene, mutation_position, length_aa) {
  
  target_proteins <- readRDS(file.path(DIR_DATA_PROCESSED, "target_proteins_info.rds"))
  protein_length <- target_proteins[[gene]]$length
  
  # Residues affected by frameshift
  affected_residues <- protein_length - mutation_position
  
  # Possible restoration scenarios
  restoration_scenarios <- list(
    double_frameshift = list(
      description = "Second frameshift restoring reading frame",
      typical_distance = affected_residues %% 3,
      probability = "Medium"
    ),
    inframe_deletion = list(
      description = "Deletion of mutation-containing region",
      min_deletion = ((mutation_position - 1) %% 3) + 1,
      probability = "Variable"
    )
  )
  
  return(list(
    original_position = mutation_position,
    affected_residues = affected_residues,
    protein_length = protein_length,
    restoration_scenarios = restoration_scenarios
  ))
}

saveRDS(analyze_reading_frame, file.path(DIR_DATA_PROCESSED, "func_analyze_reading_frame.rds"))

# -----------------------------------------------------------------------------
# 4.3 Reversion Scoring System
# -----------------------------------------------------------------------------

cat("  Creating reversion scoring system...\n")

score_reversion_resistance <- function(original_mutation, reversion_details) {
  
  score_components <- list(
    reading_frame = ifelse(reversion_details$reading_frame_restored, 0.4, 0),
    domain_retention = length(reversion_details$critical_domains_retained) / 
                       length(reversion_details$critical_domains_total) * 0.3,
    structural_stability = ifelse(reversion_details$predicted_stable, 0.2, 0.1),
    literature_evidence = ifelse(reversion_details$previously_reported, 0.1, 0)
  )
  
  total_score <- sum(unlist(score_components))
  
  return(list(
    score = total_score,
    components = score_components,
    interpretation = ifelse(total_score > 0.7, "High confidence resistance",
                           ifelse(total_score > 0.4, "Moderate confidence resistance",
                                  "Low confidence resistance"))
  ))
}

saveRDS(score_reversion_resistance, file.path(DIR_DATA_PROCESSED, "func_score_reversion_resistance.rds"))

# Summary
cat("\n  === Reversion Mutation Analysis Summary ===\n")
cat(sprintf("    Reversion types defined: %d\n", length(REVERSION_TYPES)))
cat("    Reading frame analysis: Ready\n")
cat("    Reversion scoring system: Ready\n")
cat("  ===========================================\n\n")

cat("Step 4 Complete\n")
