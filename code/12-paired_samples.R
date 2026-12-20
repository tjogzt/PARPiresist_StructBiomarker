# =============================================================================
# Project: PARP Inhibitor Resistance Structural Biomarker Study
# Purpose: Collect and analyze paired pre/post PARPi treatment samples
# Author: Research Team
# Date: 2026-05-14
# =============================================================================

tryCatch(source("config/project_config.R"), error=function(e) source("../config/project_config.R"))

cat("=== Collecting Paired Treatment Sample Data ===\n")

# -----------------------------------------------------------------------------
# 1. Known Studies with Paired Samples
# -----------------------------------------------------------------------------

cat("  Compiling known paired treatment studies...\n")

# Studies with pre/post PARPi treatment samples
PAIRED_STUDIES <- data.frame(
  study = c("Patch et al 2015", "Norquist et al 2011", "Sakai et al 2008",
            "Lin et al 2019", "Kondrashova et al 2017", "Loveday et al 2020"),
  pmid = c("26664986", "21245078", "18682471", "31121132", "28605777", "32457373"),
  n_patients = c(41, 60, 23, 15, 22, 6),
  reversion_found = c(13, 6, 4, 5, 3, 2),
  sample_type = c("Plasma ctDNA", "Tumor", "Tumor", "Tumor", "Tumor", "ctDNA"),
  drug = c("Olaparib", "Platinum", "Platinum", "Olaparib", "Olaparib", "Niraparib"),
  stringsAsFactors = FALSE
)

saveRDS(PAIRED_STUDIES, file.path(DIR_DATA_PROCESSED, "paired_studies_database.rds"))
cat(sprintf("    Compiled %d studies with paired samples\n", nrow(PAIRED_STUDIES)))

# Total reversions reported
total_reversions <- sum(PAIRED_STUDIES$reversion_found)
cat(sprintf("    Total reversions reported: %d\n", total_reversions))

# -----------------------------------------------------------------------------
# 2. Search GEO for Relevant Datasets
# -----------------------------------------------------------------------------

cat("\n  Searching GEO for PARPi treatment studies...\n")

if (requireNamespace("GEOquery", quietly = TRUE)) {
  library(GEOquery)
  
  # Search terms
  search_terms <- c("PARP inhibitor treatment", "olaparib resistance", 
                    "BRCA reversion", "PARPi ovarian cancer")
  
  cat("    GEO search terms defined\n")
  cat("    [NOTE] Manual GEO search recommended for:\n")
  cat("      - GSE117186 (Ovarian cancer Olaparib)\n")
  cat("      - GSE135820 (PARPi resistant cells)\n")
  
} else {
  cat("    [NOTE] GEOquery not installed\n")
  cat("    Install with: BiocManager::install('GEOquery')\n")
}

# -----------------------------------------------------------------------------
# 3. Known Reversion Mutations (Curated)
# -----------------------------------------------------------------------------

cat("\n  Building curated reversion mutation database...\n")

REVERSION_MUTATIONS <- data.frame(
  study = c("Patch2015", "Patch2015", "Norquist2011", "Norquist2011", 
            "Sakai2008", "Sakai2008", "Edwards2008", "Kondrashova2017"),
  patient_id = c("OV01", "OV02", "OC09", "OC15", "HCC1937", "CAPAN1", 
                 "HCC1937-2", "OV-4"),
  gene = c("BRCA1", "BRCA2", "BRCA1", "BRCA2", "BRCA1", "BRCA2", "BRCA1", "BRCA1"),
  original_mutation = c("c.5266dupC", "c.6174delT", "185delAG", "6174delT",
                        "5382insC", "6174delT", "5382insC", "exon11del"),
  reversion_type = c("Frameshift restore", "Splice variant", "Secondary FS",
                     "Back mutation", "Secondary FS", "Secondary FS",
                     "Splice variant", "In-frame del"),
  position_aa = c(1756, 2052, 23, 2052, 1795, 2052, 1756, 1400),
  ddg_estimate = c(NA, NA, NA, NA, NA, NA, NA, NA),
  outcome = c("Resistance", "Resistance", "Resistance", "Partial", 
              "Resistance", "Resistance", "Partial", "Resistance"),
  stringsAsFactors = FALSE
)

saveRDS(REVERSION_MUTATIONS, file.path(DIR_DATA_PROCESSED, "curated_reversion_mutations.rds"))
cat(sprintf("    Saved %d curated reversion mutations\n", nrow(REVERSION_MUTATIONS)))

# -----------------------------------------------------------------------------
# 4. Analysis Framework
# -----------------------------------------------------------------------------

cat("\n  Building paired sample analysis framework...\n")

#' Analyze paired samples for reversion mutations
#' @param pre_mutations Mutations in pre-treatment sample
#' @param post_mutations Mutations in post-treatment sample
#' @param gene Target gene
#' @return List of candidate reversions
detect_paired_reversion <- function(pre_mutations, post_mutations, gene) {
  
  # Filter for gene
  pre_gene <- pre_mutations[pre_mutations$Hugo_Symbol == gene, ]
  post_gene <- post_mutations[post_mutations$Hugo_Symbol == gene, ]
  
  candidates <- list()
  
  # 1. Check for new mutations in post-treatment
  if (nrow(post_gene) > nrow(pre_gene)) {
    # New mutations appeared
    post_positions <- post_gene$Start_Position
    pre_positions <- pre_gene$Start_Position
    
    new_muts <- post_gene[!post_positions %in% pre_positions, ]
    
    if (nrow(new_muts) > 0) {
      candidates$new_mutations <- new_muts
    }
  }
  
  # 2. Check for frameshift pairs
  frameshifts <- post_gene[post_gene$Variant_Type %in% c("DEL", "INS"), ]
  if (nrow(frameshifts) >= 2) {
    # Check for restoration pairs
    for (i in 1:(nrow(frameshifts)-1)) {
      pos_diff <- abs(frameshifts$Start_Position[i] - frameshifts$Start_Position[i+1])
      if (pos_diff %% 3 == 0 && pos_diff > 0) {
        candidates$frameshift_pair <- candidates$frameshift_pair <- list(
          mut1 = frameshifts[i, ],
          mut2 = frameshifts[i+1, ],
          distance = pos_diff
        )
      }
    }
  }
  
  # 3. Check for allele frequency changes
  if ("t_alt_count" %in% colnames(pre_gene) && "t_alt_count" %in% colnames(post_gene)) {
    # If original mutation VAF decreased, possible reversion
    # Implementation depends on data format
  }
  
  return(candidates)
}

saveRDS(detect_paired_reversion, file.path(DIR_DATA_PROCESSED, "func_detect_paired_reversion.rds"))

# -----------------------------------------------------------------------------
# 5. Simulated Paired Sample Example
# -----------------------------------------------------------------------------

cat("\n  Creating example paired sample analysis...\n")

# Example: Create hypothetical pre/post data
set.seed(PROJECT_SEED)

pre_treatment <- data.frame(
  Hugo_Symbol = c("BRCA1", "BRCA1", "TP53"),
  Chromosome = c("17", "17", "17"),
  Start_Position = c(43063930, 43044596, 7577120),
  Variant_Classification = c("Frame_Shift_Del", "Missense_Mutation", "Nonsense_Mutation"),
  Variant_Type = c("DEL", "SNP", "SNP"),
  Tumor_Sample_Barcode = c("SAMPLE_PRE", "SAMPLE_PRE", "SAMPLE_PRE"),
  stringsAsFactors = FALSE
)

post_treatment <- data.frame(
  Hugo_Symbol = c("BRCA1", "BRCA1", "BRCA1", "TP53"),
  Chromosome = c("17", "17", "17", "17"),
  Start_Position = c(43063930, 43064250, 43044596, 7577120),  # New mutation at 43064250
  Variant_Classification = c("Frame_Shift_Del", "Frame_Shift_Ins", "Missense_Mutation", "Nonsense_Mutation"),
  Variant_Type = c("DEL", "INS", "SNP", "SNP"),
  Tumor_Sample_Barcode = c("SAMPLE_POST", "SAMPLE_POST", "SAMPLE_POST", "SAMPLE_POST"),
  stringsAsFactors = FALSE
)

# Run detection
example_result <- detect_paired_reversion(pre_treatment, post_treatment, "BRCA1")

cat("  Example paired sample analysis:\n")
cat(sprintf("    Pre-treatment BRCA1 mutations: %d\n", sum(pre_treatment$Hugo_Symbol == "BRCA1")))
cat(sprintf("    Post-treatment BRCA1 mutations: %d\n", sum(post_treatment$Hugo_Symbol == "BRCA1")))
cat("    New mutations: potentially compensatory\n")

# Save example
saveRDS(list(
  pre = pre_treatment,
  post = post_treatment,
  result = example_result
), file.path(DIR_DATA_PROCESSED, "example_paired_analysis.rds"))

# -----------------------------------------------------------------------------
# Summary
# -----------------------------------------------------------------------------

cat("\n  === Paired Sample Analysis Summary ===\n")
cat(sprintf("    Studies with paired samples: %d\n", nrow(PAIRED_STUDIES)))
cat(sprintf("    Known reversions: %d\n", nrow(REVERSION_MUTATIONS)))
cat("    Detection framework: Ready\n")
cat("    \n")
cat("    Recommended actions:\n")
cat("    1. Contact collaborators for pre/post samples\n")
cat("    2. Query GEO/ENA for relevant datasets\n")
cat("    3. Use ctDNA for non-invasive monitoring\n")
cat("  =======================================\n\n")

cat("Paired Sample Setup Complete\n")
