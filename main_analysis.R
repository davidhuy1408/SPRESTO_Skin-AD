# ============================================================================
# Multi-Omic Feature Selection and Network Analysis (Simplified Demo)
# ============================================================================

# 1) IMPORT PACKAGES
rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(dplyr)
  library(glmnet)
  library(caret)
  library(pROC)
  library(igraph)
  library(Hmisc)
})

set.seed(123)

# ============================================================================
# 2) GENERATE DEMO DATASET
# ============================================================================
cat("Generating demo dataset...\n")
n_samples <- 60
demo_data <- data.frame(
  Subject_TP = paste0("S", 1:n_samples),
  TimePoint = rep(c("W1", "M3"), each = n_samples/2),
  Outcome = factor(sample(c("Healthy", "AD"), n_samples, replace = TRUE), levels=c("Healthy", "AD"))
)

# Simulate omics variables (10 Bacteria, 5 AMPs, 3 NMFs)
for(i in 1:10) demo_data[[paste0("Bact_", i)]] <- abs(rnorm(n_samples, 5, 2))
for(i in 1:5)  demo_data[[paste0("AMP_", i)]] <- abs(rnorm(n_samples, 10, 3))
for(i in 1:3)  demo_data[[paste0("NMF_", i)]] <- abs(rnorm(n_samples, 20, 5))

# Define variable groups
bacteria_vars <- paste0("Bact_", 1:10)
amp_vars <- paste0("AMP_", 1:5)
nmf_vars <- paste0("NMF_", 1:3)
all_features <- c(bacteria_vars, amp_vars, nmf_vars)

# ============================================================================
# 3) CORE FUNCTIONS
# ============================================================================

# A. Elastic Net Stability Selection
stability_elastic_net <- function(X, y, n_bootstrap = 20) { # reduced bootstrap for demo speed
  n_features <- ncol(X)
  selection_matrix <- matrix(0, nrow = n_bootstrap, ncol = n_features)
  colnames(selection_matrix) <- colnames(X)
  
  for (i in 1:n_bootstrap) {
    boot_idx <- sample(1:nrow(X), nrow(X), replace = TRUE)
    cv_fit <- cv.glmnet(X[boot_idx, ], y[boot_idx], family = "binomial", alpha = 0.5, nfolds = 3)
    coefs <- coef(cv_fit, s = "lambda.1se")[-1]
    selection_matrix[i, ] <- as.numeric(coefs != 0)
  }
  
  data.frame(Feature = colnames(X), Stability = colMeans(selection_matrix)) %>% 
    arrange(desc(Stability))
}

# B. Nested CV ROC-AUC
nested_cv_roc <- function(X, y) {
  folds <- createFolds(y, k = 5, list = TRUE, returnTrain = FALSE)
  predictions <- numeric(nrow(X))
  actual <- numeric(nrow(X))
  
  for (i in seq_along(folds)) {
    test_idx <- folds[[i]]
    train_idx <- setdiff(1:nrow(X), test_idx)
    cv_fit <- cv.glmnet(X[train_idx, ], y[train_idx], family = "binomial", alpha = 0.5, nfolds = 3)
    predictions[test_idx] <- predict(cv_fit, newx = X[test_idx, ], s = "lambda.1se", type = "response")
    actual[test_idx] <- as.numeric(y[test_idx]) - 1
  }
  
  roc_obj <- roc(actual, predictions, levels = c(0, 1), direction = "<", quiet=TRUE)
  list(AUC = as.numeric(auc(roc_obj)), CI = as.numeric(ci.auc(roc_obj)))
}

# C. Compute Correlation Network
compute_network <- function(data_matrix) {
  cor_res <- rcorr(as.matrix(data_matrix), type = "spearman")
  cor_mat <- cor_res$r
  p_mat <- cor_res$P
  
  # Filter edges (cor > 0.3, p < 0.05)
  cor_mat[abs(cor_mat) < 0.3 | p_mat > 0.05] <- 0
  diag(cor_mat) <- 0
  
  edge_list <- as.data.frame(as.table(cor_mat)) %>% filter(Freq != 0)
  if(nrow(edge_list) == 0) return("No significant edges")
  
  graph_from_data_frame(edge_list, directed = FALSE)
}

# ============================================================================
# 4) RUN DEMO PIPELINE
# ============================================================================
cat("\n--- Running W1 Analysis Demo ---\n")
data_w1 <- demo_data %>% filter(TimePoint == "W1")
X_w1 <- scale(as.matrix(data_w1[, all_features]))
y_w1 <- data_w1$Outcome

# 1. Feature Selection
cat("Calculating Feature Stability...\n")
stability_results <- stability_elastic_net(X_w1, y_w1)
print(head(stability_results, 5))

# 2. Predictive Performance (AUC)
cat("\nCalculating ROC-AUC (Top 10 features)...\n")
top_10_features <- stability_results$Feature[1:10]
auc_results <- nested_cv_roc(X_w1[, top_10_features], y_w1)
cat(sprintf("Model AUC: %.3f (95%% CI: %.3f - %.3f)\n", auc_results$AUC, auc_results$CI[1], auc_results$CI[2]))

# 3. Network Topology
cat("\nComputing Correlation Network (AD cohort only)...\n")
X_w1_AD <- scale(as.matrix(data_w1[data_w1$Outcome == "AD", all_features]))
net <- compute_network(X_w1_AD)
cat("Network Edges: ", ecount(net), "| Network Nodes: ", vcount(net), "\n")
cat("Pipeline executed successfully.\n")