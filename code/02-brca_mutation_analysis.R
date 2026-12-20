# =============================================================================
# Project: PARP Inhibitor Resistance Structural Biomarker Study
# Purpose: Analyze BRCA1/BRCA2 mutations and classify by structural impact
# Inputs: Raw mutation data from COSMIC, TCGA, ClinVar
# Outputs: Processed mutation data with structure annotations
# Author: Research Team
# Date: 2026-05-13
# =============================================================================

# -----------------------------------------------------------------------------
# Load Configuration
# -----------------------------------------------------------------------------

tryCatch(source("config/project_config.R"), error=function(e) source("../config/project_config.R"))
set_project_seed(PROJECT_SEED)

cat("=== Step 2: BRCA Mutation Analysis ===\n")

# -----------------------------------------------------------------------------
# 2.1 Load Raw Data
# -----------------------------------------------------------------------------

cat("  Loading mutation data...\n")

# Load TCGA-OV BRCA mutations
tcga_brca_file <- file.path(DIR_DATA_PROCESSED, "brca_mutations_tcga_ov.rds")

if (file.exists(tcga_brca_file)) {
  brca_mutations <- readRDS(tcga_brca_file)
  cat(sprintf("    Loaded %d BRCA mutations from TCGA-OV\n", nrow(brca_mutations)))
} else {
  cat("    No BRCA mutation data found.\n")
}

# -----------------------------------------------------------------------------
# 2.2 Define BRCA Domain Structure
# -----------------------------------------------------------------------------

cat("  Defining BRCA domain structure...\n")

# BRCA1 Domain Definition (UniProt P38398)
BRCA1_DOMAINS <- list(
  RING = list(start = 1, end = 100, function_desc = "E3 ubiquitin ligase activity, BARD1 binding"),
  COILED_COIL = list(start = 1364, end = 1437, function_desc = "PALB2 binding, homologous recombination"),
  BRCT1 = list(start = 1646, end = 1736, function_desc = "Phosphopeptide binding"),
  BRCT2 = list(start = 1760, end = 1855, function_desc = "Phosphopeptide binding, BRIP1 binding")
)

# BRCA2 Domain Definition (UniProt P51587)
BRCA2_DOMAINS <- list(
  BRC_RPT1 = list(start = 1000, end = 1036, function_desc = "RAD51 binding"),
  BRC_RPT2 = list(start = 1215, end = 1251, function_desc = "RAD51 binding"),
  BRC_RPT3 = list(start = 1421, end = 1457, function_desc = "RAD51 binding"),
  BRC_RPT4 = list(start = 1517, end = 1553, function_desc = "RAD51 binding"),
  BRC_RPT5 = list(start = 1664, end = 1700, function_desc = "RAD51 binding"),
  BRC_RPT6 = list(start = 1826, end = 1862, function_desc = "RAD51 binding"),
  BRC_RPT7 = list(start = 1931, end = 1967, function_desc = "RAD51 binding"),
  BRC_RPT8 = list(start = 2059, end = 2095, function_desc = "RAD51 binding"),
  DBD = list(start = 2479, end = 2932, function_desc = "DNA binding domain"),
  OD = list(start = 3270, end = 3327, function_desc = "Oligomerization domain")
)

# Create domain table for analysis
domain_table <- data.frame(
  gene = character(),
  domain = character(),
  start = integer(),
  end = integer(),
  function_desc = character(),
  stringsAsFactors = FALSE
)

for (domain_name in names(BRCA1_DOMAINS)) {
  domain <- BRCA1_DOMAINS[[domain_name]]
  domain_table <- rbind(domain_table, data.frame(
    gene = "BRCA1",
    domain = domain_name,
    start = domain$start,
    end = domain$end,
    function_desc = domain$function_desc,
    stringsAsFactors = FALSE
  ))
}

for (domain_name in names(BRCA2_DOMAINS)) {
  domain <- BRCA2_DOMAINS[[domain_name]]
  domain_table <- rbind(domain_table, data.frame(
    gene = "BRCA2",
    domain = domain_name,
    start = domain$start,
    end = domain$end,
    function_desc = domain$function_desc,
    stringsAsFactors = FALSE
  ))
}

saveRDS(domain_table, file.path(DIR_DATA_PROCESSED, "brca_domain_definitions.rds"))
cat(sprintf("    Saved BRCA domain definitions (%d domains)\n", nrow(domain_table)))

# -----------------------------------------------------------------------------
# 2.3 Classify Mutations by Structural Impact
# -----------------------------------------------------------------------------

cat("  Setting up mutation classification system...\n")

#' Classify mutation by structural impact
#' @param position Integer, amino acid position
#' @param gene Character, "BRCA1" or "BRCA2"
#' @param mutation_type Character, variant classification
#' @return List with classification details
classify_structural_impact <- function(position, gene, mutation_type) {
  
  # Load domain definitions
  domains <- readRDS(file.path(DIR_DATA_PROCESSED, "brca_domain_definitions.rds"))
  gene_domains <- domains[domains$gene == gene, ]
  
  # Find affected domain
  domain_affected <- NULL
  for (i in seq_len(nrow(gene_domains))) {
    if (position >= gene_domains$start[i] && position <= gene_domains$end[i]) {
      domain_affected <- gene_domains$domain[i]
      break
    }
  }
  
  # Classify impact
  if (is.null(domain_affected)) {
    impact_class <- "Non-domain"
    critical <- FALSE
  } else if (domain_affected %in% c("RING", "BRCT1", "BRCT2") && gene == "BRCA1") {
    impact_class <- "Critical domain"
    critical <- TRUE
  } else if (domain_affected %in% c("BRC_RPT1", "DBD", "OD") && gene == "BRCA2") {
    impact_class <- "Critical domain"
    critical <- TRUE
  } else {
    impact_class <- "Domain region"
    critical <- FALSE
  }
  
  # Mutation type classification
  truncating_types <- c("Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site")
  is_truncating <- mutation_type %in% truncating_types
  
  return(list(
    position = position,
    gene = gene,
    domain_affected = domain_affected,
    impact_class = impact_class,
    critical_domain = critical,
    is_truncating = is_truncating,
    likely_hr_deficient = is_truncating || critical
  ))
}

saveRDS(classify_structural_impact, file.path(DIR_DATA_PROCESSED, "func_classify_structural_impact.rds"))

# -----------------------------------------------------------------------------
# 2.4 Resistance Mechanism Classification
# -----------------------------------------------------------------------------

cat("  Defining resistance mechanism categories...\n")

RESISTANCE_MECHANISMS <- list(
  REVERSION_MUTATION = list(
    mechanism = "Secondary mutation restoring reading frame",
    structural_effect = "Partial protein function restoration",
    clinical_impact = "High - typical resistance mechanism"
  ),
  BRCA2_SECONDARY_MUTATION = list(
    mechanism = "Secondary frameshift in BRCA2",
    structural_effect = "Reading frame restoration",
    clinical_impact = "High - common in BRCA2"
  ),
  ALTERNATIVE_SPLICING = list(
    mechanism = "Alternative splicing bypasses mutation",
    structural_effect = "Truncated but functional protein",
    clinical_impact = "Moderate"
  ),
  HR_REVERSION = list(
    mechanism = "Restoration of HR through other genes",
    structural_effect = "Compensatory effect",
    clinical_impact = "Variable"
  ),
  DRUG_EFFLUX = list(
    mechanism = "Increased drug efflux (P-gp)",
    structural_effect = "None - pharmacokinetic",
    clinical_impact = "Moderate"
  ),
  PARP1_MUTATION = list(
    mechanism = "PARP1 mutation affecting drug binding",
    structural_effect = "Altered drug affinity",
    clinical_impact = "Under investigation"
  )
)

saveRDS(RESISTANCE_MECHANISMS, file.path(DIR_DATA_PROCESSED, "resistance_mechanisms.rds"))
cat("    Saved resistance mechanism definitions\n")

# -----------------------------------------------------------------------------
# 2.5 Summary
# -----------------------------------------------------------------------------

cat("\n  === BRCA Mutation Analysis Summary ===\n")
cat(sprintf("    BRCA1 domains: %d\n", length(BRCA1_DOMAINS)))
cat(sprintf("    BRCA2 domains: %d\n", length(BRCA2_DOMAINS)))
cat(sprintf("    Resistance mechanisms: %d\n", length(RESISTANCE_MECHANISMS)))
cat("  =========================================\n\n")

cat("Step 2 Complete\n")
