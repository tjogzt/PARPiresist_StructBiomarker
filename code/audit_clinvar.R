# -------------------------------------------------------------------------
# Audit ClinVar BRCA missense classifications.
# Inspects AA_Change annotations and classification consistency.
# -------------------------------------------------------------------------

# library(dplyr)

# clinvar <- read.csv("data/external/clinvar_brca_missense_classified.csv", stringsAsFactors=FALSE)

# cat("=== AA_Change examples ===\n")
# print(head(clinvar$AA_Change, 30))

# Check for non-standard entries
# cat("\n=== Types of AA_Change values ===\n")
# Synonymous: p.Ala938Ala (matches p.XXXdddXXX where XXX is same)
# Nonsense: p.Leu2740Ter, p.Asp123*
# Frameshift: p.Val1234fs
# Missense: p.Ala938Pro (p.XXXdddYYY where XXX != YYY)

# Mark different types
# clinvar$variant_type <- ifelse(grepl("Ter|fs|\\*|del|dup|ins|ext|=", clinvar$AA_Change), "non_missense", "candidate_missense")

# cat("\n=== Variant type distribution ===\n")
# print(table(clinvar$variant_type))

# Among candidate_missense, check for synonymous
# candidates <- clinvar[clinvar$variant_type == "candidate_missense", ]
# cat("\nCandidate missense count:", nrow(candidates), "\n")

# Parse ref and alt aa
# parse_aa <- function(x) {
  # p.Ala938Pro format
# m <- regmatches(x, regexec("p\\.([A-Z][a-z]?)([0-9]+)([A-Z][a-z]?)$", x))[[1]]
# if (length(m) == 4) return(c(m[2], as.numeric(m[3]), m[4]))
# return(c(NA, NA, NA))
# }

# Apply to first 1000 to check pattern
# cat("\n=== Parse check (first 20) ===\n")
# for (i in 1:min(20, nrow(candidates))) {
# result <- parse_aa(candidates$AA_Change[i])
# cat(sprintf("%-20s ref=%s pos=%s alt=%s syn=%s\n", 
# candidates$AA_Change[i], result[1], result[2], result[3], result[1]==result[3]))
# }

# Full parse
# parsed <- t(sapply(candidates$AA_Change, parse_aa))
# candidates$ref_aa <- parsed[,1]
# candidates$pos <- as.numeric(parsed[,2])
# candidates$alt_aa <- parsed[,3]
# candidates$is_synonymous <- candidates$ref_aa == candidates$alt_aa

# cat("\n=== Synonymous in candidates ===\n")
# cat("Total synonymous:", sum(candidates$is_synonymous, na.rm=TRUE), "\n")
# cat("Total NA parse:", sum(is.na(candidates$ref_aa)), "\n")

# Clean missense dataset
# missense_clean <- candidates[!candidates$is_synonymous & !is.na(candidates$ref_aa), ]
# cat("\n=== Final clean missense ===\n")
# cat("Count:", nrow(missense_clean), "\n")
# cat("Label distribution:\n")
# print(table(missense_clean$Label))
# cat("\nGene distribution:\n")
# print(table(missense_clean$Gene))
# cat("\nReviewStatus distribution:\n")
# print(table(missense_clean$ReviewStatus))
# cat("\nClinicalSignificance distribution:\n")
# print(table(missense_clean$ClinicalSignificance))
