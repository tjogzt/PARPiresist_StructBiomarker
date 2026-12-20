# =============================================================================
# Project: PARP Inhibitor Resistance Structural Biomarker Study
# Purpose: Download REAL TCGA-OV CNV data for HRD calculation
# Author: Research Team
# Date: 2026-05-14
# =============================================================================

cat("=== Downloading REAL TCGA-OV CNV Data ===\n\n")
cat("CRITICAL: Using ONLY real data, no simulation\n\n")

library(TCGAbiolinks)

# Download Masked Copy Number Segments - REAL data from GDC
cat("Querying GDC for TCGA-OV CNV segments...\n")

query <- GDCquery(
  project = "TCGA-OV",
  data.category = "Copy Number Variation",
  data.type = "Masked Copy Number Segment"
)

cat(sprintf("Found %d segment files\n", nrow(query$results[[1]])))

# Download
cat("Downloading... (this is REAL patient data from TCGA)\n")
GDCdownload(query, method = "api")

# Prepare data
cat("Processing CNV segments...\n")
cnv_segments <- GDCprepare(query)

cat(sprintf("\nDownloaded REAL CNV data:\n"))
cat(sprintf("  Total segments: %d\n", nrow(cnv_segments)))
cat(sprintf("  Samples: %d\n", length(unique(cnv_segments$Sample))))

# Save
saveRDS(cnv_segments, "data/processed/tcga_ov_cnv_segments_real.rds")
cat("\nSaved real CNV segment data\n")

# Also download clinical data with treatment info
cat("\nDownloading TCGA-OV clinical data...\n")

clinical_query <- GDCquery(
  project = "TCGA-OV",
  data.category = "Clinical",
  data.type = "Clinical Supplement",
  data.format = "BCR XML"
)

GDCdownload(clinical_query, method = "api")
clinical <- GDCprepare_clinic(clinical_query, clinical.info = "patient")

cat(sprintf("Clinical records: %d patients\n", nrow(clinical)))
saveRDS(clinical, "data/processed/tcga_ov_clinical_real.rds")
cat("Saved real clinical data\n")
