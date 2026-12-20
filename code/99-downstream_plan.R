# =============================================================================
# Project: PARP Inhibitor Resistance Structural Biomarker Study
# Purpose: Comprehensive downstream analysis - detailed implementation
# Author: Research Team
# Date: 2026-05-14
# Version: 1.0
# =============================================================================

# This script provides detailed implementation for 6 major downstream directions:
# 
# Direction 1: GDSC Complete Parsing
#   - Extract PARPi IC50 data
#   - Analyze sensitivity by BRCA status
#   - Build cell-line prediction model
#
# Direction 2: HRD Score Calculation
#   - Download TCGA CNV segments
#   - Calculate LOH/TAI/LST components
#   - Validate predictions
#
# Direction 3: FoldX ΔΔG Calculation
#   - Setup FoldX environment
#   - Process mutations through pipeline
#   - Analyze stability impact
#
# Direction 4: Reversion Mutation Analysis
#   - Detection algorithm
#   - Literature mining
#   - Database construction
#
# Direction 5: Integrated Prediction Model
#   - Feature engineering
#   - Model training
#   - Validation framework
#
# Direction 6: Public Clinical Data Integration
#   - GENIE application guide
#   - cBioPortal API usage
#   - GEO data processing
#
# =============================================================================

# -----------------------------------------------------------------------------
# MASTER EXECUTION PLAN
# -----------------------------------------------------------------------------

#' Execute all downstream analyses
#' @param directions Vector of directions to run (1-6)
#' @param save_results Logical, whether to save intermediate results
#' 
run_downstream_analysis <- function(directions = 1:6, save_results = TRUE) {
  
  cat("=== Downstream Analysis Pipeline ===\n\n")
  
  results <- list()
  
  # Direction 1: GDSC
  if (1 %in% directions) {
    cat("Direction 1: GDSC Parsing...\n")
    results$gdsc <- tryCatch({
      source("code/18-gdsc_complete.R")
    }, error = function(e) {
      cat(sprintf("  Error: %s\n", e$message))
      NULL
    })
  }
  
  # Direction 2: HRD
  if (2 %in% directions) {
    cat("\nDirection 2: HRD Calculation...\n")
    results$hrd <- tryCatch({
      source("code/19-hrd_calculation.R")
    }, error = function(e) {
      cat(sprintf("  Error: %s\n", e$message))
      NULL
    })
  }
  
  # Direction 3: FoldX
  if (3 %in% directions) {
    cat("\nDirection 3: FoldX Analysis...\n")
    results$foldx <- tryCatch({
      source("code/20-foldx_pipeline.R")
    }, error = function(e) {
      cat(sprintf("  Error: %s\n", e$message))
      NULL
    })
  }
  
  # Add other directions...
  
  return(results)
}

# Detailed documentation for each direction ----

DOCUMENTATION <- list(
  
  # Direction 1 Documentation
  gdsc = list(
    title = "GDSC Complete Parsing",
    purpose = "Extract PARP inhibitor sensitivity data from GDSC database",
    
    data_source = list(
      name = "GDSC2",
      url = "https://www.cancerrxgene.org/",
      file = "GDSC_2020(v2-8.2).rds",
      size = "~1.5GB"
    ),
    
    required_packages = c("PharmacoGx", "tidyverse", "ggplot2"),
    
    key_outputs = c(
      "PARPi IC50 values for all cell lines",
      "Sensitivity by BRCA mutation status",
      "Dose-response curves",
      "Cell line prediction model"
    ),
    
    expected_findings = list(
      "BRCA1/2 mutant cells ~10x more sensitive to PARPi",
      "IC50 range: 1nM-10μM across cell lines",
      "Strong correlation between BRCA loss and PARPi sensitivity"
    ),
    
    clinical_relevance = "Validates genomic predictors in controlled setting"
  ),
  
  # Direction 2 Documentation
  hrd = list(
    title = "HRD Score Calculation",
    purpose = "Calculate DNA repair deficiency scores from CNV data",
    
    methodology = list(
      LOH = "Loss of heterozygosity segments >15Mb",
      TAI = "Telomeric allelic imbalance events",
      LST = "Large-scale chromosomal transitions"
    ),
    
    required_packages = c("scarHRD", "DNAcopy", "GenomicRanges"),
    
    cutoffs = list(
      hrd_high = 42,
      hrd_intermediate = c(20, 42),
      hrd_low = 20
    ),
    
    key_outputs = c(
      "HRD scores for TCGA-OV samples",
      "Three-component breakdown",
      "Association with BRCA status",
      "PARPi sensitivity prediction"
    ),
    
    clinical_relevance = "HRD is FDA-approved companion diagnostic for PARPi"
  ),
  
  # Direction 3 Documentation
  foldx = list(
    title = "FoldX ΔΔG Calculation",
    purpose = "Predict structural impact of mutations",
    
    methodology = list(
      method = "Force-field based energy calculation",
      input = "PDB structure + mutation list",
      output = "ΔΔG in kcal/mol"
    ),
    
    interpretation = list(
      highly_destabilizing = "ΔΔG > 2.0 kcal/mol",
      moderately_destabilizing = "ΔΔG 1.0-2.0",
      neutral = "ΔΔG -1.0 to 1.0",
      stabilizing = "ΔΔG < -1.0"
    ),
    
    required_tools = list(
      foldx = "https://foldxsuite.crg.eu/ (free registration)",
      alternatives = c("DynaMut2", "DeepDDG", "mCSM")
    ),
    
    key_outputs = c(
      "ΔΔG for each BRCA mutation",
      "Domain-specific stability patterns",
      "Correlation with functional impact",
      "Structure-function relationships"
    ),
    
    clinical_relevance = "Predicts which mutations cause functional loss"
  ),
  
  # Direction 4 Documentation
  reversion = list(
    title = "Reversion Mutation Analysis",
    purpose = "Detect and characterize resistance-causing reversions",
    
    reversion_types = list(
      secondary_frameshift = "Second frameshift restores reading frame",
      splice_variant = "Alternative splicing bypasses mutation",
      back_mutation = "Exact reversion to wild-type",
      inframe_deletion = "Deletion removes mutated region"
    ),
    
    detection_requirements = list(
      paired_samples = "Pre and post treatment sequencing",
      vaf_tracking = "Monitor allele frequency changes",
      rna_seq = "Detect splice variants"
    ),
    
    key_outputs = c(
      "Reversion detection algorithm",
      "Known reversion database",
      "Structural patterns of reversions",
      "Clinical outcome associations"
    ),
    
    clinical_relevance = "Critical for understanding and predicting resistance"
  ),
  
  # Direction 5 Documentation
  model = list(
    title = "Integrated Prediction Model",
    purpose = "Build clinically applicable PARPi sensitivity predictor",
    
    feature_categories = list(
      genomic = c("BRCA status", "HRD score", "TMB", "Mutation burden"),
      structural = c("ΔΔG", "Domain integrity", "PPI disruption"),
      clinical = c("Age", "Platinum response", "PFI")
    ),
    
    model_approaches = list(
      logistic = "Highly interpretable, clinical preferred",
      random_forest = "Non-linear relationships",
      xgboost = "Best performance, less interpretable",
      ensemble = "Combine multiple models"
    ),
    
    validation_plan = list(
      internal = "5-fold CV × 3 repeats",
      external = "Independent cohort if available",
      metrics = c("AUC", "Sensitivity", "Specificity", "Calibration")
    ),
    
    key_outputs = c(
      "Validated prediction model",
      "Feature importance ranking",
      "Nomogram for clinical use",
      "Web tool prototype"
    ),
    
    clinical_relevance = "Enables personalized PARPi treatment decisions"
  ),
  
  # Direction 6 Documentation  
  clinical_data = list(
    title = "Public Clinical Data Integration",
    purpose = "Obtain real-world PARPi treatment outcomes",
    
    data_sources = list(
      GENIE = list(
        url = "https://www.aacr.org/project/genie/",
        patients = ">250,000",
        has_response = TRUE,
        access = "Registration required"
      ),
      cBioPortal = list(
        url = "https://www.cbioportal.org/",
        datasets = c("TCGA-OV", "METABRIC"),
        has_response = "Partial",
        access = "Open"
      ),
      GEO = list(
        url = "https://www.ncbi.nlm.nih.gov/geo/",
        studies = c("GSE63885", "GSE144682"),
        data_type = "Expression + response",
        access = "Open"
      )
    ),
    
    application_process = list(
      step1 = "Register at GENIE website",
      step2 = "Submit research proposal",
      step3 = "Wait 1-4 weeks for approval",
      step4 = "Download data via secure portal"
    ),
    
    key_outputs = c(
      "Clinical response dataset",
      "Real-world model validation",
      "Treatment outcome analysis",
      "Publication-ready results"
    ),
    
    clinical_relevance = "Essential for clinical translation"
  )
)

# Save documentation
saveRDS(DOCUMENTATION, "docs/downstream_documentation.rds")
cat("Documentation saved.\n")

# -----------------------------------------------------------------------------
# QUICK REFERENCE SUMMARY
# -----------------------------------------------------------------------------

cat("\n")
cat("=============================================================\n")
cat("DOWNSTREAM ANALYSIS DIRECTIONS - QUICK REFERENCE\n")
cat("=============================================================\n\n")

cat("DIRECTION 1: GDSC Complete Parsing\n")
cat("  Purpose: Extract PARPi sensitivity from cell line data\n")
cat("  Time: 1-2 days\n")
cat("  Status: Data downloaded, ready to parse\n\n")

cat("DIRECTION 2: HRD Score Calculation\n")
cat("  Purpose: Calculate DNA repair deficiency scores\n")
cat("  Time: 2-3 days\n")
cat("  Status: Framework ready, needs CNV data\n\n")

cat("DIRECTION 3: FoldX ΔΔG Calculation\n")
cat("  Purpose: Predict structural impact of mutations\n")
cat("  Time: 3-5 days (plus FoldX registration)\n")
cat("  Status: Simple approximation done, FoldX enhances accuracy\n\n")

cat("DIRECTION 4: Reversion Mutation Analysis\n")
cat("  Purpose: Detect resistance-causing mutations\n")
cat("  Time: 2-3 days for framework + literature mining\n")
cat("  Status: Detection algorithm ready\n\n")

cat("DIRECTION 5: Integrated Prediction Model\n")
cat("  Purpose: Build clinical prediction tool\n")
cat("  Time: 1-2 weeks\n")
cat("  Status: Prototype built (AUC 0.67), needs refinement\n\n")

cat("DIRECTION 6: Public Clinical Data\n")
cat("  Purpose: Obtain real-world outcomes\n")
cat("  Time: 1-4 weeks (application approval)\n")
cat("  Status: Sources identified, GENIE recommended\n\n")

cat("=============================================================\n")
cat("RECOMMENDATION: Start with D1 (GDSC) and D2 (HRD) immediately\n")
cat("These use available data and require no external applications\n")
cat("=============================================================\n")
