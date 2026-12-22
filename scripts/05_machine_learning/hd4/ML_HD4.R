library(DESeq2)
library(glmnet)
library(caret)
library(pROC)
library(randomForest)
library(e1071)
library(xgboost)
library(Boruta)
library(dplyr)
library(tidyverse)
library(class)
library(lightgbm)
library(nnet)        # MLP
library(rpart)       # Decision Tree
library(rpart.plot)# KNN
library(iml)





dds <- readRDS("dds_GSE64810.rds")

dds <- dds[, dds$vonsattel_grade %in% c("0","4")]
colData(dds) <- droplevels(colData(dds))

vsd <- vst(dds, blind = FALSE)
expr <- assay(vsd)

meta <- as.data.frame(colData(dds))
meta$vonsattel_grade <- factor(meta$vonsattel_grade, levels = c("0","4"))



res_hd4 <- read.csv("DEG_HD4_vs_Control25.csv")
res_hd4_sorted <- res_hd4[order(abs(res_hd4$avg_log2FC), decreasing = TRUE), ]
genes<- res_hd4_sorted$X[1:100]
genes <- unique(genes)

common_genes <- intersect(genes, rownames(expr))

expr_subset <- expr[common_genes, ]
expr_subset <- expr_subset[!duplicated(rownames(expr_subset)), ]

expr_ml <- t(expr_subset)

metadata <- meta[match(rownames(expr_ml), rownames(meta)), ]

data_ml <- as.data.frame(expr_ml)

data_ml$group <- factor(
  ifelse(metadata$vonsattel_grade == "4", "HD4", "Control")
)

feature_cols <- setdiff(colnames(data_ml), "group")
data_ml[, feature_cols] <- scale(data_ml[, feature_cols])


set.seed(123)

boruta_model <- Boruta(group ~ ., data = data_ml, doTrace = 0)
boruta_genes <- getSelectedAttributes(boruta_model, withTentative = TRUE)

print(boruta_genes)


set.seed(123)

n <- nrow(data_ml)

pred_rf  <- c()
pred_svm <- c()
pred_xgb <- c()
pred_log <- c()
pred_knn <- c()
pred_dt <- c()
pred_lgb <- c()
pred_mlp <- c()

true_labels <- c()
feature_list <- list()

for(i in 1:n){
  
  test <- data_ml[i, , drop=FALSE]
  train <- data_ml[-i, ]
  
  if(any(table(train$group) < 2)) next
  
  # 🔥 BALANCE
  train_bal <- downSample(
    x = train[, -which(names(train) == "group")],
    y = train$group
  )
  
  X_train <- as.matrix(train_bal[, -ncol(train_bal)])
  y_train <- as.numeric(train_bal$Class) - 1
  
  # =========================
  # 🔹 LASSO
  # =========================
  cv_lasso <- cv.glmnet(X_train, y_train, family="binomial", alpha=1)
  
  lasso_model <- glmnet(
    X_train, y_train,
    family="binomial",
    alpha=1,
    lambda=cv_lasso$lambda.min
  )
  
  genes_lasso <- rownames(coef(lasso_model))[coef(lasso_model)[,1] != 0]
  genes_lasso <- genes_lasso[genes_lasso != "(Intercept)"]
  
  # =========================
  # 🔹 ELASTIC NET
  # =========================
  cv_enet <- cv.glmnet(X_train, y_train, family="binomial", alpha=0.5)
  
  enet_model <- glmnet(
    X_train, y_train,
    family="binomial",
    alpha=0.5,
    lambda=cv_enet$lambda.min
  )
  
  genes_enet <- rownames(coef(enet_model))[coef(enet_model)[,1] != 0]
  genes_enet <- genes_enet[genes_enet != "(Intercept)"]
  
  # =========================
  # 🔥 FEATURE COMBINATION
  # =========================
  selected_features <- unique(c(genes_lasso, genes_enet))
  
  
  # =========================
  # 🔥 FEATURE CAP (COMBINED LASSO + ENET)
  # =========================
  
  # Get coefficients
  coef_lasso <- coef(lasso_model)[,1]
  coef_enet  <- coef(enet_model)[,1]
  
  # Combine importance
  combined_coef <- abs(coef_lasso) + abs(coef_enet)
  
  # Keep only selected features
  combined_coef <- combined_coef[names(combined_coef) %in% selected_features]
  
  # Remove intercept
  combined_coef <- combined_coef[names(combined_coef) != "(Intercept)"]
  
  # Rank features
  ranked_features <- names(sort(combined_coef, decreasing = TRUE))
  
  #  APPLY CAP
  max_features <- 10   # HD4: 5–10, HD3: 10–15
  
  selected_features <- ranked_features[1:min(max_features, length(ranked_features))]
  
  if(length(selected_features) < 2) next
  
  feature_list[[i]] <- selected_features
  
  X_train_sel <- train_bal[, selected_features, drop=FALSE]
  X_test_sel  <- test[, selected_features, drop=FALSE]
  
  # =========================
  # 🌳 RF
  # =========================
  rf_model <- randomForest(x = X_train_sel, y = train_bal$Class, ntree = 1000)
  pred_rf <- c(pred_rf, predict(rf_model, X_test_sel, type="prob")[,2])
  
  # =========================
  # 🔷 SVM
  # =========================
  svm_model <- svm(x = X_train_sel, y = train_bal$Class, probability = TRUE)
  svm_prob <- attr(predict(svm_model, X_test_sel, probability=TRUE), "probabilities")[,2]
  pred_svm <- c(pred_svm, svm_prob)
  
  
  # =========================
  # ⚡ XGBoost (HD4 SAFE)
  # =========================
  
  X_train_mat <- as.matrix(X_train_sel)
  X_test_mat  <- as.matrix(X_test_sel)
  
  # 🔥 IMPORTANT: use balanced labels
  y_train_bal <- as.numeric(train_bal$Class) - 1
  
  # 🔥 SAFETY CHECKS
  if(length(unique(y_train_bal)) < 2) next
  if(nrow(X_train_mat) != length(y_train_bal)) next
  
  xgb_model <- tryCatch(
    xgboost(
      x = X_train_mat,
      y = y_train_bal,
      nrounds = 30,   # 🔥 reduced
      params = list(
        objective = "binary:logistic",
        max_depth = 2,         # 🔥 very shallow
        eta = 0.05,
        subsample = 0.8,
        colsample_bytree = 0.8,
        min_child_weight = 1
      ),
      print_every_n = 0
    ),
    error = function(e) NULL
  )
  
  if(!is.null(xgb_model)){
    prob_xgb <- predict(xgb_model, X_test_mat)
    pred_xgb <- c(pred_xgb, prob_xgb)
  }
  
  
  # =========================
  # 📈 LOGISTIC
  # =========================
  log_model <- glm(Class ~ ., data=train_bal[, c(selected_features,"Class")], family=binomial)
  pred_log <- c(pred_log, predict(log_model, X_test_sel, type="response"))
  
  # =========================
  # 🔹 KNN
  # =========================
  knn_pred <- knn(
    train = X_train_sel,
    test  = X_test_sel,
    cl    = train_bal$Class,
    k = 3,
    prob = TRUE
  )
  
  knn_prob <- ifelse(knn_pred == levels(train_bal$Class)[2],
                     attr(knn_pred,"prob"),
                     1 - attr(knn_pred,"prob"))
  
  pred_knn <- c(pred_knn, knn_prob)
  
  # =========================
  # 🌳 Decision Tree
  # =========================
  dt_model <- rpart(Class ~ ., data=train_bal[, c(selected_features,"Class")])
  dt_prob <- predict(dt_model, X_test_sel, type="prob")[,2]
  pred_dt <- c(pred_dt, dt_prob)
  
  
  
  # =========================
  # ⚡ LightGBM (HD4 SAFE)
  # =========================
  
  train_matrix <- as.matrix(X_train_sel)
  test_matrix  <- as.matrix(X_test_sel)
  
  # 🔥 IMPORTANT: use balanced labels
  y_train_bal <- as.numeric(train_bal$Class) - 1
  
  # 🔥 SAFETY CHECKS
  if(length(unique(y_train_bal)) < 2) next
  if(nrow(train_matrix) != length(y_train_bal)) next
  
  dtrain <- lgb.Dataset(
    data = train_matrix,
    label = y_train_bal
  )
  
  params <- list(
    objective = "binary",
    metric = "auc",
    learning_rate = 0.05,
    num_leaves = 4,        # 🔥 smaller than before (HD4 safe)
    max_depth = 3,
    min_data_in_leaf = 2,  # 🔥 allow tiny leaves
    feature_fraction = 0.8,
    bagging_fraction = 0.8,
    bagging_freq = 1,
    verbose = -1
  )
  
  lgb_model <- tryCatch(
    lgb.train(
      params = params,
      data = dtrain,
      nrounds = 30   # 🔥 reduced rounds
    ),
    error = function(e) NULL
  )
  
  if(!is.null(lgb_model)){
    prob_lgb <- predict(lgb_model, test_matrix)
    pred_lgb <- c(pred_lgb, prob_lgb)
  }
  
  
  # =========================
  # 🧠 MLP (SMALL ONLY)
  # =========================
  mlp_model <- nnet(
    x = X_train_sel,
    y = class.ind(train_bal$Class),
    size = 2,
    decay = 0.01,
    maxit = 200,
    trace = FALSE
  )
  
  mlp_prob <- predict(mlp_model, X_test_sel)[,2]
  pred_mlp <- c(pred_mlp, mlp_prob)
  
  true_labels <- c(true_labels, as.character(test$group))
}

feature_freq <- sort(table(unlist(feature_list)), decreasing = TRUE)
print(feature_freq)

stable_genes <- names(feature_freq[feature_freq >= 10])
print(stable_genes)

final_genes <- intersect(stable_genes, boruta_genes)
print(final_genes)

write.csv(final_genes, "HD4_final_genes_last.csv")

true_labels <- as.factor(true_labels)

roc_rf  <- roc(true_labels, pred_rf)
roc_svm <- roc(true_labels, pred_svm)
roc_xgb <- roc(true_labels, pred_xgb)
roc_log <- roc(true_labels, pred_log)
roc_knn <- roc(true_labels, pred_knn)
roc_dt  <- roc(true_labels, pred_dt)
roc_lgb <- roc(true_labels, pred_lgb)
roc_mlp <- roc(true_labels, pred_mlp)


auc_rf  <- auc(roc_rf)
auc_svm <- auc(roc_svm)
auc_xgb <- auc(roc_xgb)
auc_log <- auc(roc_log)
auc_knn <- auc(roc_knn)
auc_dt  <- auc(roc_dt)
auc_lgb <- auc(roc_lgb)
auc_mlp <- auc(roc_mlp)

print(auc_rf)
print(auc_svm)
print(auc_xgb)
print(auc_log)
print(auc_knn)
print(auc_dt)
print(auc_lgb)
print(auc_mlp)


auc_values <- c(
  RF  = auc_rf,
  SVM = auc_svm,
  KNN = auc_knn,
  MLP = auc_mlp
)

weights <- auc_values / sum(auc_values)
print(weights)


ensemble_pred <- (
  weights["RF"]  * pred_rf +
    weights["SVM"] * pred_svm +
    weights["KNN"] * pred_knn +
    weights["MLP"] * pred_mlp
)
roc_wei <- roc(true_labels, ensemble_pred)

ens_pred2<- (
  pred_rf +
    pred_svm +
    pred_knn +
    pred_mlp 
) / 4

roc_simple <- roc(true_labels, ens_pred2)



stack_data <- data.frame(
  RF  = pred_rf,
  SVM = pred_svm,
  KNN = pred_knn,
  MLP = pred_mlp
)

stack_data$label <- as.numeric(true_labels) - 1

stack_model <- glm(
  label ~ .,
  data = stack_data,
  family = binomial
)

stack_pred <- predict(stack_model, type = "response")

roc_stack <- roc(true_labels, stack_pred)



auc_wei <- auc(roc_wei)
auc_simple <- auc(roc_simple)
auc_stack <- auc(roc_stack)

print(auc_wei)
print(auc_simple)
print(auc_stack)


true_labels <- as.factor(true_labels)
levels(true_labels)

# Convert probabilities → predicted class
pred_rf_class  <- ifelse(pred_rf  > 0.5, levels(true_labels)[2], levels(true_labels)[1])
pred_svm_class <- ifelse(pred_svm > 0.5, levels(true_labels)[2], levels(true_labels)[1])
pred_xgb_class <- ifelse(pred_xgb > 0.5, levels(true_labels)[2], levels(true_labels)[1])
pred_log_class <- ifelse(pred_log > 0.5, levels(true_labels)[2], levels(true_labels)[1])
pred_knn_class <- ifelse(pred_knn > 0.5, levels(true_labels)[2], levels(true_labels)[1])
pred_dt_class <- ifelse(pred_dt > 0.5, levels(true_labels)[2], levels(true_labels)[1])
pred_lgb_class <- ifelse(pred_lgb > 0.5, levels(true_labels)[2], levels(true_labels)[1])
pred_mlp_class <- ifelse(pred_mlp > 0.5, levels(true_labels)[2], levels(true_labels)[1])
pred_ens_class <- ifelse(ensemble_pred > 0.5, levels(true_labels)[2], levels(true_labels)[1])
pred_ens2_class <- ifelse(ens_pred2 > 0.5, levels(true_labels)[2], levels(true_labels)[1])
pred_stack_class <- ifelse(stack_pred > 0.5,levels(true_labels)[2],levels(true_labels)[1])


pred_rf_class  <- as.factor(pred_rf_class)
pred_svm_class <- as.factor(pred_svm_class)
pred_xgb_class <- as.factor(pred_xgb_class)
pred_log_class <- as.factor(pred_log_class)
pred_knn_class <- as.factor(pred_knn_class)
pred_dt_class <- as.factor(pred_dt_class)
pred_lgb_class <- as.factor(pred_lgb_class)
pred_mlp_class <- as.factor(pred_mlp_class)
pred_ens_class <- as.factor(pred_ens_class)
pred_ens2_class <- as.factor(pred_ens2_class)
pred_stack_class <- as.factor(pred_stack_class)



conf_rf  <- confusionMatrix(pred_rf_class,  true_labels)
conf_svm <- confusionMatrix(pred_svm_class, true_labels)
conf_xgb <- confusionMatrix(pred_xgb_class, true_labels)
conf_log <- confusionMatrix(pred_log_class, true_labels)
conf_knn <- confusionMatrix(pred_knn_class, true_labels)
conf_dt <- confusionMatrix(pred_dt_class, true_labels)
conf_lgb <- confusionMatrix(pred_lgb_class, true_labels)
conf_mlp <- confusionMatrix(pred_mlp_class, true_labels)
conf_ens <- confusionMatrix(pred_ens_class, true_labels)
conf_ens2 <- confusionMatrix(pred_ens2_class, true_labels)
conf_stack <- confusionMatrix(pred_stack_class, true_labels)





print(conf_rf)
print(conf_svm)
print(conf_xgb)
print(conf_log)
print(conf_knn)
print(conf_dt)
print(conf_lgb)
print(conf_mlp)
print(conf_ens)
print(conf_ens2)
print(conf_stack)





get_metrics <- function(conf){
  c(
    Accuracy     = conf$overall["Accuracy"],
    Sensitivity  = conf$byClass["Sensitivity"],
    Specificity  = conf$byClass["Specificity"],
    Precision    = conf$byClass["Precision"],
    F1           = conf$byClass["F1"]
  )
}

metrics_rf  <- get_metrics(conf_rf)
metrics_svm <- get_metrics(conf_svm)
metrics_xgb <- get_metrics(conf_xgb)
metrics_log <- get_metrics(conf_log)
metrics_knn <- get_metrics(conf_knn)
metrics_lgb <- get_metrics(conf_lgb)
metrics_mlp <- get_metrics(conf_mlp)
metrics_wei <- get_metrics(conf_ens)
metrics_simple <- get_metrics(conf_ens2)
metrics_stack <- get_metrics(conf_stack)



metrics_df <- rbind(
  RF  = metrics_rf,
  SVM = metrics_svm,
  XGB = metrics_xgb,
  Log = metrics_log,
  KNN = metrics_knn,
  LGBM = metrics_lgb,
  MLP = metrics_mlp,
  Weigted_Ensemble = metrics_wei,
  Stacking = metrics_stack
)

print(metrics_df)


plot(roc_rf, col="blue", lwd=2, main="ROC Comparison")
plot(roc_svm, col="red", lwd=2, add=TRUE)
plot(roc_xgb, col="green", lwd=2, add=TRUE)
plot(roc_log, col="yellow", lwd=2, add=TRUE)
plot(roc_knn, col="pink", lwd=2, add=TRUE)
plot(roc_dt, col="violet", lwd=2, add=TRUE)
plot(roc_lgb, col="cyan", lwd=2, add=TRUE)
plot(roc_mlp, col="darkgreen", lwd=2, add=TRUE)
plot(roc_wei, col="orange", lwd=2, add=TRUE)
plot(roc_simple, col="skyblue", lwd=2, add=TRUE)
plot(roc_stack, col="black", lwd=2, add=TRUE)


legend("bottomright",
       legend=c(
         paste("RF:", round(auc_rf,3)),
         paste("SVM:", round(auc_svm,3)),
         paste("XGB:", round(auc_xgb,3)),
         paste("Log:", round(auc_log,3)),
         paste("KNN:", round(auc_knn,3)),
         paste("DT:", round(auc_dt,3)),
         paste("GBM:", round(auc_lgb,3)),
         paste("MLP:", round(auc_mlp,3)),
         paste("Weighted_ens:", round(auc_wei,3)),
         paste("Sim_ens:", round(auc_simple,3)),
         paste("Stack:", round(auc_stack,3))
       ),
       col=c("blue","red","green","yellow","pink","violet","cyan","darkgreen","orange","skyblue","black"),
       lwd=2)


plot_conf_matrix <- function(conf, title){
  
  cm <- as.data.frame(conf$table)
  
  ggplot(cm, aes(Prediction, Reference, fill = Freq)) +
    geom_tile() +
    geom_text(aes(label = Freq), color = "white", size = 6) +
    labs(title = title) +
    theme_minimal()
}

pdf("MODEL_HD4_conf_last.pdf")
plot_conf_matrix(conf_rf,  "RF Confusion Matrix")
plot_conf_matrix(conf_svm, "SVM Confusion Matrix")
plot_conf_matrix(conf_xgb, "XGBoost Confusion Matrix")
plot_conf_matrix(conf_log, "Logistic regression Confusion Matrix")
plot_conf_matrix(conf_knn, "KNN Confusion Matrix")
plot_conf_matrix(conf_dt, "DecisionTree Confusion Matrix")
plot_conf_matrix(conf_lgb, "LightGBM Confusion Matrix")
plot_conf_matrix(conf_mlp, "MLP Confusion Matrix")
plot_conf_matrix(conf_ens, "Weighted Ensemble Confusion Matrix")
plot_conf_matrix(conf_ens2, "Simple Ensemble Confusion Matrix")
plot_conf_matrix(conf_stack, "Stacking Confusion Matrix")



metrics_long <- as.data.frame(metrics_df)
metrics_long$Model <- rownames(metrics_long)



metrics_long <- pivot_longer(metrics_long,
                             cols = -Model,
                             names_to = "Metric",
                             values_to = "Value")

ggplot(metrics_long, aes(x = Metric, y = Value, fill = Model)) +
  geom_bar(stat = "identity", position = "dodge") +
  ylim(0,1) +
  theme_minimal() +
  ggtitle("Model Performance Comparison") + scale_fill_hue()

dev.off()






#Permutation test on RF
set.seed(123)
perm_auc <- replicate(100, {
  shuffled <- sample(true_labels)
  auc(roc(shuffled, pred_rf))
})

mean(perm_auc)#0.620625



###XAI###

set.seed(123)

rf_final <- randomForest(
  x = data_ml[, final_genes],
  y = data_ml$group,
  ntree = 1500,
  importance = TRUE
)

rf_imp <- randomForest::importance(rf_final)

rf_imp_df <- data.frame(
  feature = rownames(rf_imp),
  RF_importance = rf_imp[,1]
)

rf_imp_df <- rf_imp_df[order(-rf_imp_df$RF_importance), ]

print(head(rf_imp_df, 10))

#SHAP

predictor_rf <- Predictor$new(
  model = rf_final,
  data  = data_ml[, final_genes],
  y     = data_ml$group,
  type  = "prob"
)



set.seed(123)

sample_idx <- sample(1:nrow(data_ml), min(20, nrow(data_ml)))

library(dplyr)

shap_values_list <- lapply(sample_idx, function(i){
  
  shap <- Shapley$new(
    predictor_rf,
    x.interest = data_ml[i, final_genes]
  )
  
  df <- shap$results
  df$feature <- colnames(data_ml[, final_genes])
  df$sample  <- i
  
  return(df)
})

shap_all <- bind_rows(shap_values_list)
# Ensure feature column is correct
shap_all$feature <- as.character(shap_all$feature)

# Aggregate manually
shap_summary <- aggregate(
  cbind(mean_abs_phi = abs(phi), mean_phi = phi) ~ feature,
  data = shap_all,
  FUN = function(x) mean(x, na.rm = TRUE)
)

# Sort
shap_summary_RF <- shap_summary[order(-shap_summary$mean_abs_phi), ]

print(shap_summary_RF)



#SVM
set.seed(123)

svm_final <- svm(
  x = data_ml[, final_genes],
  y = data_ml$group,
  probability = TRUE
)

predict_svm_prob <- function(model, newdata){
  pred <- predict(model, newdata, probability = TRUE)
  probs <- attr(pred, "probabilities")
  return(probs[,2])
}

predictor_svm <- Predictor$new(
  model = svm_final,
  data  = data_ml[, final_genes],
  y     = data_ml$group,
  predict.function = predict_svm_prob
)

# Sample few points (avoid slow computation)
svm_shap_list <- lapply(1:10, function(i){
  shap <- Shapley$new(predictor_svm, x.interest = data_ml[i, final_genes])
  df <- shap$results
  df$feature <- colnames(data_ml[, final_genes])
  df
})

svm_shap_all <- do.call(rbind, svm_shap_list)

svm_summary <- aggregate(
  abs(phi) ~ feature,
  data = svm_shap_all,
  mean
)

svm_summary <- svm_summary[order(-svm_summary[,2]), ]
print(svm_summary)




#LOG
log_model_final <- glm(
  group ~ ., 
  data = data_ml[, c(final_genes, "group")],
  family = binomial
)


predict_log <- function(model, newdata){
  predict(model, newdata, type = "response")
}

predictor_log <- Predictor$new(
  model = log_model_final,
  data  = data_ml[, final_genes],
  y     = data_ml$group,
  predict.function = predict_log
)

log_shap_list <- lapply(1:10, function(i){
  shap <- Shapley$new(
    predictor_log,
    x.interest = data_ml[i, final_genes]
  )
  
  df <- shap$results
  df$feature <- colnames(data_ml[, final_genes])
  df
})

log_shap_all <- do.call(rbind, log_shap_list)

log_summary <- aggregate(
  abs(phi) ~ feature,
  data = log_shap_all,
  mean
)

log_summary <- log_summary[order(-log_summary[,2]), ]

print(log_summary)



#gbm
#not stable




#mlp
predict_mlp <- function(model, newdata){
  pred <- tryCatch({
    predict(model, newdata)
  }, error = function(e) {
    return(matrix(0.5, nrow = nrow(newdata), ncol = 2))
  })
  
  pred <- as.matrix(pred)
  
  # Replace NA/NaN
  pred[is.na(pred)] <- 0.5
  
  return(pred[,2])  # HD probability
}

predictor_mlp <- Predictor$new(
  model = mlp_model,
  data  = data_ml[, final_genes],
  y     = data_ml$group,
  predict.function = predict_mlp
)

mlp_shap_list <- lapply(1:10, function(i){
  
  shap <- Shapley$new(
    predictor_mlp,
    x.interest = data_ml[i, final_genes]
  )
  
  df <- shap$results
  df$feature <- colnames(data_ml[, final_genes])
  
  return(df)
})

mlp_shap_all <- do.call(rbind, mlp_shap_list)

mlp_summary <- aggregate(
  abs(phi) ~ feature,
  data = mlp_shap_all,
  mean
)

mlp_summary <- mlp_summary[order(-mlp_summary[,2]), ]

print(mlp_summary)



final_xai <- Reduce(function(x,y) merge(x,y, by="feature", all=TRUE),
                    list(
                      shap_summary,      # RF
                      svm_summary,
                      log_summary,
                      mlp_summary
                    )
)

print(final_xai)





final_table <- data.frame(
  Gene = final_genes,
  RF_importance = rf_imp_df,
  SHAP = shap_summary_RF,
  SVM_SHAP = svm_summary,
  Logistic_shap = log_summary
)

pdf("Shap_plots_HD4.pdf")
ggplot(shap_summary,
       aes(x = reorder(feature, mean_abs_phi),
           y = mean_abs_phi)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  coord_flip() +
  labs(
    title = "SHAP Global Importance (RF)",
    x = "Gene",
    y = "Mean |SHAP value|"
  ) +
  theme_minimal()

ggplot(svm_summary,
       aes(x = reorder(feature, `abs(phi)`),
           y = `abs(phi)`)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  coord_flip() +
  labs(
    title = "SHAP Global Importance (SVM)",
    x = "Gene",
    y = "Mean |SHAP value|"
  ) +
  theme_minimal()

ggplot(log_summary,
       aes(x = reorder(feature, `abs(phi)`),
           y = `abs(phi)`)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  coord_flip() +
  labs(
    title = "SHAP Global Importance (LOG)",
    x = "Gene",
    y = "Mean |SHAP value|"
  ) +
  theme_minimal()


ggplot(mlp_summary,
       aes(x = reorder(feature, `abs(phi)`),
           y = `abs(phi)`)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  coord_flip() +
  labs(
    title = "SHAP Global Importance (MLP)",
    x = "Gene",
    y = "Mean |SHAP value|"
  ) +
  theme_minimal()

dev.off()



hd4_score <- colMeans(expr[final_genes, ])

boxplot(hd4_score ~ meta$vonsattel_grade)



hd3<-read.csv("sig_hd3.csv")$X
hd4<-read.csv("sig_hd4.csv")$X
inter<-intersect(hd3,hd4)
ipsc<-read.csv("markers_significant_final025.csv")$X
inter2<-intersect(ipsc,inter)
inter
inter2
