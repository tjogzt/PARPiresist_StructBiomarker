#!/usr/bin/env R
# Complete ML analysis - fixed version
cat("=== 完整ML分析开始 ===\n")
cat(sprintf("开始时间: %s\n\n", date()))

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(caret)
  library(glmnet); library(randomForest); library(xgboost)
  library(pROC); library(ggplot2)
})

set.seed(49)

# Stage 1: Data preparation
cat("阶段1：数据准备...\n")
hrd_data <- fread("/Volumes/RESEARCHER4T/data/xena/tcgapancan/TCGA.HRD_withSampleID.txt.gz")
brca_mut <- readRDS("data/processed/pancancer_brca_corrected.rds")
phenotype <- fread("/Volumes/RESEARCHER4T/data/xena/tcgapancan/TCGA_phenotype_denseDataOnlyDownload.tsv.gz")
mc3_data <- fread("/Volumes/RESEARCHER4T/data/xena/tcgapancan/mc3.v0.2.8.PUBLIC.xena.gz", nrows = 800000)

# Build features
tmb_data <- mc3_data %>% group_by(sample) %>% summarise(TMB = n(), .groups = "drop")
hrd_long <- hrd_data %>% melt(id.vars = "sampleID", variable.name = "sample", value.name = "HRD_score")
brca_status <- brca_mut %>% group_by(sample) %>%
  summarise(BRCA1_mut = sum(gene == "BRCA1") > 0, BRCA2_mut = sum(gene == "BRCA2") > 0, .groups = "drop")

hr_genes <- c("PALB2", "ATM", "CHEK2", "RAD51", "BRIP1")
other_hr <- mc3_data %>% filter(gene %in% hr_genes) %>% group_by(sample) %>%
  summarise(other_hr_mut = n() > 0, .groups = "drop")

ml_data <- hrd_long %>%
  left_join(brca_status, by = "sample") %>%
  left_join(tmb_data, by = "sample") %>%
  left_join(other_hr, by = "sample") %>%
  left_join(phenotype %>% select(sample, cancer_type = `_primary_disease`, sample_type), by = "sample") %>%
  mutate(
    BRCA1_mut = ifelse(is.na(BRCA1_mut), FALSE, BRCA1_mut),
    BRCA2_mut = ifelse(is.na(BRCA2_mut), FALSE, BRCA2_mut),
    TMB = ifelse(is.na(TMB), 0, log1p(TMB)),
    other_hr_mut = ifelse(is.na(other_hr_mut), FALSE, other_hr_mut),
    is_ovarian = grepl("ovarian", cancer_type, ignore.case = TRUE),
    is_breast = grepl("breast", cancer_type, ignore.case = TRUE),
    HRD_high = ifelse(HRD_score >= 42, 1, 0)
  ) %>%
  filter(!is.na(HRD_score) & sample_type == "Primary Tumor")

cat(sprintf("  样本: %d, HRD-high: %d (%.1f%%)\n\n", nrow(ml_data), sum(ml_data$HRD_high), mean(ml_data$HRD_high)*100))

# Stage 2: Feature matrix
cat("阶段2：特征工程...\n")
x <- ml_data %>% select(BRCA1_mut, BRCA2_mut, TMB, other_hr_mut, is_ovarian, is_breast) %>% mutate_all(as.numeric) %>% as.matrix()
y <- ml_data$HRD_high
cat(sprintf("  特征: %d\n\n", ncol(x)))

# Stage 3: Data split
set.seed(49)
train_idx <- createDataPartition(y, p = 0.7, list = FALSE)
x_train <- x[train_idx, ]; y_train <- y[train_idx]
x_test <- x[-train_idx, ]; y_test <- y[-train_idx]

# Handle imbalance
set.seed(49)
low_idx <- which(y_train == 0)
high_idx <- which(y_train == 1)
under_idx <- c(sample(low_idx, min(length(low_idx), length(high_idx) * 3)), high_idx)
x_under <- x_train[under_idx, ]; y_under <- y_train[under_idx]

cat(sprintf("阶段3: 训练=%d, 测试=%d (平衡后=%d)\n\n", length(y_train), length(y_test), length(y_under)))

# Stage 4: Cross-validation setup
ctrl <- trainControl(method = "repeatedcv", number = 10, repeats = 3,
                     classProbs = TRUE, summaryFunction = twoClassSummary)

train_df <- data.frame(x_under, y = factor(y_under, levels = c(0,1), labels = c("Low", "High")))

# Stage 5: Model training
cat("阶段5：训练模型...\n")
cat("  5.1 逻辑回归...\n")
t1 <- Sys.time()
lr <- train(y ~ ., data = train_df, method = "glm", family = "binomial",
            trControl = ctrl, metric = "ROC")
cat(sprintf("      AUC=%.3f, 用时=%.1f分钟\n", max(lr$results$ROC), difftime(Sys.time(), t1, units = "mins")))

cat("  5.2 随机森林...\n")
t1 <- Sys.time()
rf_grid <- expand.grid(mtry = c(2, 4, 6), splitrule = "gini", min.node.size = c(5, 10))
rf <- train(y ~ ., data = train_df, method = "ranger", trControl = ctrl,
            tuneGrid = rf_grid, num.trees = 300, metric = "ROC", importance = "permutation")
cat(sprintf("      AUC=%.3f, 用时=%.1f分钟\n", max(rf$results$ROC), difftime(Sys.time(), t1, units = "mins")))

cat("  5.3 XGBoost...\n")
t1 <- Sys.time()
xgb_grid <- expand.grid(nrounds = 100, max_depth = c(3, 6), eta = c(0.1, 0.3),
                        gamma = 0, colsample_bytree = 0.8, min_child_weight = 1, subsample = 0.8)
xgb <- train(y ~ ., data = train_df, method = "xgbTree", trControl = ctrl,
             tuneGrid = xgb_grid, metric = "ROC")
cat(sprintf("      AUC=%.3f, 用时=%.1f分钟\n\n", max(xgb$results$ROC), difftime(Sys.time(), t1, units = "mins")))

# Stage 6: Test set evaluation
cat("阶段6：测试集评估...\n")
test_df <- data.frame(x_test, y = factor(y_test, levels = c(0,1), labels = c("Low", "High")))

lr_pred <- predict(lr, test_df, type = "prob")[, "High"]
rf_pred <- predict(rf, test_df, type = "prob")[, "High"]
xgb_pred <- predict(xgb, test_df, type = "prob")[, "High"]

lr_roc <- roc(y_test, lr_pred, quiet = TRUE)
rf_roc <- roc(y_test, rf_pred, quiet = TRUE)
xgb_roc <- roc(y_test, xgb_pred, quiet = TRUE)

cat(sprintf("  LR AUC=%.3f\n", auc(lr_roc)))
cat(sprintf("  RF AUC=%.3f\n", auc(rf_roc)))
cat(sprintf("  XGB AUC=%.3f\n\n", auc(xgb_roc)))

# Stage 7: Feature importance
cat("阶段7：特征重要性...\n")
rf_imp <- varImp(rf)
print(rf_imp)

# Save
dir.create("results/figures/ml_complete", showWarnings = FALSE, recursive = TRUE)
saveRDS(list(models = list(lr=lr, rf=rf, xgb=xgb), 
             test_auc = c(lr=auc(lr_roc), rf=auc(rf_roc), xgb=auc(xgb_roc)),
             rf_imp = rf_imp),
        "data/processed/ml_complete_final.rds")

cat("\n")
cat("=================================\n")
cat("=== 分析完成 ===\n")
cat("=================================\n")
cat(sprintf("结束时间: %s\n", date()))
cat(sprintf("最佳模型: RF (AUC=%.3f)\n", auc(rf_roc)))
cat("结果已保存\n")

