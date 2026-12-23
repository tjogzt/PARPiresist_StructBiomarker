#!/usr/bin/env Rscript
# Purpose: Prepare the GDSC2 olaparib truth table used for Supplementary Figure S2 / Note 1.
# Author: Research Team (refactor)
# Created: 2026-12-20
# Inputs: inputs.gdsc2_rds (a complete ORCESTRA/PharmacoGx GDSC2 PSet RDS, e.g. Zenodo record 5787145).
# Outputs: results/intermediate/processed/gdsc2_brca_ic50.csv.
# Usage: Rscript scripts/10_prepare_gdsc2.R --config config/config.yaml
# Compatibility: legacy ORCESTRA RDS objects are upgraded in memory with PharmacoGx::updateObject before slot access.
# Refactor: 2026-12-22 English comments added; dense statements were reflowed by parse/deparse without semantic changes.
# Load only the packages required by this analysis step.
suppressMessages({
    library(SummarizedExperiment)
    library(PharmacoGx)
    library(data.table)
    library(yaml)
})

# Resolve the script directory so the project root is independent of the caller current working directory.
argv_all <- commandArgs(trailingOnly = FALSE)

file_arg <- grep("^--file=", argv_all, value = TRUE)

root <- if (length(file_arg)) dirname(dirname(normalizePath(sub("^--file=", "", file_arg[1])))) else normalizePath(".")

argv <- commandArgs(trailingOnly = TRUE)

ci <- which(argv == "--config")

cfg_path <- if (length(ci) && length(argv) > ci[1]) argv[ci[1] + 1] else file.path(root, "config/config.yaml")

# Read all paths, cohort expectations, thresholds, seeds and model parameters from the centralized YAML configuration.
cfg <- yaml::read_yaml(cfg_path)

# Convert configured relative paths into absolute paths anchored at the submission root.
res_path <- function(x) if (grepl("^/", x)) x else file.path(root, x)

data_dir <- res_path(cfg$paths$data_dir)

inp_path <- function(k) {
    x <- cfg$inputs[[k]]
    if (grepl("^/", x)) 
        x
    else file.path(data_dir, x)
}

out_path <- function(k) {
    p <- file.path(res_path(cfg$paths$intermediate_dir), k)
    dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
    p
}

# Set the configured random seed before the stochastic operation for reproducibility.
set.seed(as.integer(cfg$project$random_seed_default))

gdsc_path <- inp_path("gdsc2_rds")

# Fail fast if the external RDS is missing, truncated, or differs from the pinned ORCESTRA/Zenodo record.
if (!file.exists(gdsc_path)) stop("ERROR: complete GDSC2 RDS not found: ", gdsc_path)
expected_size <- as.numeric(cfg$inputs$gdsc2_rds_expected_size)
actual_size <- as.numeric(file.info(gdsc_path)$size)
if (!is.na(expected_size) && actual_size != expected_size) stop(sprintf("ERROR: GDSC2 RDS size %s != expected %s", actual_size, expected_size))
expected_md5 <- as.character(cfg$inputs$gdsc2_rds_expected_md5)
actual_md5 <- unname(tools::md5sum(gdsc_path))
if (!is.na(expected_md5) && actual_md5 != expected_md5) stop(sprintf("ERROR: GDSC2 RDS MD5 %s != expected %s", actual_md5, expected_md5))
cat(sprintf("GDSC2 RDS verified: %s bytes; md5=%s\n", actual_size, actual_md5))

gdsc <- readRDS(gdsc_path)

# The published ORCESTRA PSet predates the installed PharmacoGx class definition; upgrade only in memory.
gdsc <- updateObject(gdsc)

info <- gdsc@treatmentResponse$info

prof <- gdsc@treatmentResponse$profiles

sdat <- as.data.table(cbind(info, prof))

sdat[, `:=`(treatmentid, as.character(treatmentid))]

gdsc_cfg <- cfg$gdsc

olap <- sdat[tolower(treatmentid) == tolower(gdsc_cfg$drug_id), .(ic50 = median(ic50_recomputed, 
    na.rm = TRUE)), by = sampleid]

mut <- gdsc@molecularProfiles[["mutation"]]

mm <- assay(mut)

bc <- data.table(sampleid = colnames(mm), brca1 = trimws(as.character(mm["BRCA1", ])), brca2 = trimws(as.character(mm["BRCA2", 
    ])))

wt_tokens <- unlist(gdsc_cfg$wt_tokens)

is_mut <- function(x) !is.na(x) & !(x %in% wt_tokens)

bc[, `:=`(mut1, is_mut(brca1))]

bc[, `:=`(mut2, is_mut(brca2))]

bc[, `:=`(any_mut, mut1 | mut2)]

bc[, `:=`(trunc, (mut1 & grepl(gdsc_cfg$truncating_pattern, brca1)) | (mut2 & grepl(gdsc_cfg$truncating_pattern, 
    brca2)))]

bc[, `:=`(missense, grepl(gdsc_cfg$missense_pattern, brca1) | grepl(gdsc_cfg$missense_pattern, brca2))]

merged <- merge(olap, bc, by = "sampleid", all = FALSE)

merged[, `:=`(ic50_usable, is.finite(ic50) & ic50 >= as.numeric(gdsc_cfg$ic50_min_um) & ic50 <= as.numeric(gdsc_cfg$ic50_max_um))]

out <- merged[, .(sampleid, brca1, brca2, any_mut, trunc, missense, ic50, ic50_usable)]

dest <- out_path("processed/gdsc2_brca_ic50.csv")

fwrite(out, dest)

cat(sprintf("GDSC2 truth table: %d cell lines; truncating=%d; missense=%d; wild-type=%d; usable IC50 (<=%.0f uM)=%d\n", 
    nrow(merged), sum(merged$trunc), sum(merged$missense), sum(!merged$any_mut), as.numeric(gdsc_cfg$ic50_max_um), 
    sum(merged$ic50_usable)))

cat("wrote", dest, "\n")

