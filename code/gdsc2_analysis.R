## ============================================================
## GDSC2 pharmacogenomic analysis — BRCA mutation vs olaparib sensitivity
## Corrected analysis: WT defined as "wt"/""/NA; truncating = fs/nonsense
## Output: data/processed/gdsc2_brca_ic50.csv (cell-line-level truth table)
## ============================================================
suppressMessages({library(SummarizedExperiment); library(data.table)})

set.seed(49)
tryCatch(source("config/project_config.R"), error = function(e) source("../config/project_config.R"))
gdsc <- readRDS(file.path(DATA_ROOT, "GDSC2_updated.rds"))

## ---- 1. Olaparib IC50 (dedupe cell lines by median) ----
info <- gdsc@treatmentResponse$info
prof <- gdsc@treatmentResponse$profiles
sdat <- as.data.table(cbind(info, prof))
sdat[, treatmentid := as.character(treatmentid)]
olap <- sdat[tolower(treatmentid) == "olaparib",
             .(ic50 = median(ic50_recomputed, na.rm = TRUE)), by = sampleid]

## ---- 2. BRCA status (WT = "wt"/""/NA) ----
mut <- gdsc@molecularProfiles[['mutation']]
mm <- assay(mut)
bc <- data.table(
  sampleid = colnames(mm),
  brca1    = trimws(as.character(mm['BRCA1', ])),
  brca2    = trimws(as.character(mm['BRCA2', ]))
)
is_mut <- function(x) !is.na(x) & x != "" & x != "wt" & x != "WT"
bc[, mut1 := is_mut(brca1)]
bc[, mut2 := is_mut(brca2)]
bc[, any_mut := mut1 | mut2]
bc[, trunc := (mut1 & grepl("fs|\\*", brca1)) | (mut2 & grepl("fs|\\*", brca2))]
## Missense: explicit single-amino-acid substitution (one-letter -> one-letter, e.g. V1688L).
## We deliberately do NOT use "any_mut & !trunc": that would misclassify synonymous, in-frame
## indel, splice, or other non-missense variant strings as missense. The mutation annotation
## format is e.g. "V1688L" (missense), "R1751fs" (frameshift), "Q2934*" (nonsense).
bc[, missense := grepl("^[A-Z][0-9]+[A-Z]$", brca1) | grepl("^[A-Z][0-9]+[A-Z]$", brca2)]

## ---- 3. Intersection ----
merged <- merge(olap, bc, by = "sampleid", all = FALSE)

## ---- 4. IC50 usability flag (exclude out-of-range / non-finite) ----
merged[, ic50_usable := is.finite(ic50) & ic50 <= 100]

## ---- 5. Export truth table ----
out <- merged[, .(sampleid, brca1, brca2, any_mut, trunc, missense, ic50, ic50_usable)]
fwrite(out, "data/processed/gdsc2_brca_ic50.csv")

## ---- 6. Summary (for manuscript) ----
cat(sprintf("Intersection (olaparib IC50 + BRCA status): %d\n", nrow(merged)))
cat(sprintf("  truncating: %d | missense: %d | WT: %d\n",
    sum(merged$trunc), sum(merged$missense), sum(!merged$any_mut)))
tr <- merged[trunc == TRUE]
cat(sprintf("  truncating with usable IC50: %d (median %.2f uM)\n",
    sum(tr$ic50_usable),
    ifelse(sum(tr$ic50_usable) > 0, median(tr$ic50[tr$ic50_usable]), NA_real_)))
cat("Truncating lines:\n")
for (i in seq_len(nrow(tr))) {
  cat(sprintf("    %-14s BRCA1=[%s] BRCA2=[%s] IC50=%s\n",
      tr$sampleid[i], tr$brca1[i], tr$brca2[i],
      ifelse(is.finite(tr$ic50[i]), sprintf("%.2f", tr$ic50[i]), "NA")))
}
cat("Done. Truth table saved to data/processed/gdsc2_brca_ic50.csv\n")
