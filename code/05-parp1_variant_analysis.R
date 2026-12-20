# =============================================================================
# Project: PARP Inhibitor Resistance Structural Biomarker Study
# Purpose: Analyze PARP1 variants and predict drug binding impact
# Inputs: PARP1 structure and variant data
# Outputs: Variant annotations and drug binding predictions
# Author: Research Team
# Date: 2026-05-13
# =============================================================================

# Load Configuration
tryCatch(source("config/project_config.R"), error=function(e) source("../config/project_config.R"))
set_project_seed(PROJECT_SEED)

cat("=== Step 5: PARP1 Variant Analysis ===\n")

# -----------------------------------------------------------------------------
# 5.1 PARP1 Domain Structure
# -----------------------------------------------------------------------------

cat("  Defining PARP1 domain structure...\n")

PARP1_DOMAINS <- list(
  ZF1 = list(start = 1, end = 101, 
             function_desc = "Zinc finger 1, DNA binding"),
  ZF2 = list(start = 105, end = 203, 
             function_desc = "Zinc finger 2, DNA binding"),
  ZF3 = list(start = 231, end = 373, 
             function_desc = "Zinc finger 3, DNA binding"),
  WGR = list(start = 375, end = 525, 
             function_desc = "WGR domain, HPF1 interaction"),
  PRD = list(start = 662, end = 784, 
             function_desc = "PARP regulatory domain"),
  CAT = list(start = 785, end = 1014, 
             function_desc = "Catalytic domain, PARP inhibitor target")
)

# Key residues for PARP inhibitor binding
PARPI_BINDING_RESIDUES <- list(
  olaparib = c(862, 904, 896, 903, 907),
  rucaparib = c(862, 904, 896, 903, 907),
  niraparib = c(862, 904, 896, 903, 907)
)

# Create domain table
parp1_domain_table <- data.frame(
  domain = names(PARP1_DOMAINS),
  start = sapply(PARP1_DOMAINS, function(x) x$start),
  end = sapply(PARP1_DOMAINS, function(x) x$end),
  function_desc = sapply(PARP1_DOMAINS, function(x) x$function_desc),
  stringsAsFactors = FALSE
)

saveRDS(list(
  domains = PARP1_DOMAINS,
  domain_table = parp1_domain_table,
  binding_residues = PARPI_BINDING_RESIDUES
), file.path(DIR_DATA_PROCESSED, "parp1_domain_info.rds"))

cat(sprintf("    Defined %d PARP1 domains\n", length(PARP1_DOMAINS)))

# -----------------------------------------------------------------------------
# 5.2 PARP Inhibitor Information
# -----------------------------------------------------------------------------

cat("  Setting up PARP inhibitor information...\n")

PARP_INHIBITORS <- list(
  olaparib = list(
    name = "Olaparib (Lynparza)",
    ic50_nm = 1.9,
    trapping_strength = "Strong",
    fda_approved = TRUE
  ),
  rucaparib = list(
    name = "Rucaparib (Rubraca)",
    ic50_nm = 1.4,
    trapping_strength = "Strong",
    fda_approved = TRUE
  ),
  niraparib = list(
    name = "Niraparib (Zejula)",
    ic50_nm = 3.8,
    trapping_strength = "Very Strong",
    fda_approved = TRUE
  )
)

saveRDS(PARP_INHIBITORS, file.path(DIR_DATA_PROCESSED, "parp_inhibitor_info.rds"))
cat(sprintf("    Defined %d PARP inhibitors\n", length(PARP_INHIBITORS)))

# -----------------------------------------------------------------------------
# 5.3 Variant Impact Classification
# -----------------------------------------------------------------------------

cat("  Creating variant impact classification...\n")

classify_parp1_variant <- function(position, ref_aa, alt_aa) {
  
  # Load domain info
  parp1_info <- readRDS(file.path(DIR_DATA_PROCESSED, "parp1_domain_info.rds"))
  domains <- parp1_info$domains
  binding_residues <- parp1_info$binding_residues
  
  # Determine affected domain
  affected_domain <- NULL
  for (dom_name in names(domains)) {
    dom <- domains[[dom_name]]
    if (position >= dom$start && position <= dom$end) {
      affected_domain <- dom_name
      break
    }
  }
  
  # Check if affects binding site
  binding_site_affected <- FALSE
  affected_drug <- character(0)
  for (drug in names(binding_residues)) {
    if (position %in% binding_residues[[drug]]) {
      binding_site_affected <- TRUE
      affected_drug <- c(affected_drug, drug)
    }
  }
  
  # Classification
  if (affected_domain == "CAT" && binding_site_affected) {
    impact_class <- "Critical"
  } else if (affected_domain == "CAT") {
    impact_class <- "High"
  } else if (affected_domain %in% c("ZF1", "ZF2", "ZF3")) {
    impact_class <- "Medium"
  } else if (affected_domain == "WGR") {
    impact_class <- "Medium"
  } else {
    impact_class <- "Low"
  }
  
  return(list(
    position = position,
    ref_aa = ref_aa,
    alt_aa = alt_aa,
    affected_domain = affected_domain,
    binding_site_affected = binding_site_affected,
    affected_drugs = affected_drug,
    impact_class = impact_class
  ))
}

saveRDS(classify_parp1_variant, file.path(DIR_DATA_PROCESSED, "func_classify_parp1_variant.rds"))

# Summary
cat("\n  === PARP1 Variant Analysis Summary ===\n")
cat(sprintf("    PARP1 domains defined: %d\n", length(PARP1_DOMAINS)))
cat(sprintf("    PARP inhibitors cataloged: %d\n", length(PARP_INHIBITORS)))
cat("    Variant classification system: Ready\n")
cat("  ======================================\n\n")

cat("Step 5 Complete\n")
