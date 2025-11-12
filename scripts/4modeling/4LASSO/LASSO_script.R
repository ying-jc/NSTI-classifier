rm(list = ls())
library(randomForest)
library(caret)
library(pROC)
library(PRROC)
library(ggplot2)
library(tidyr)
library(readr)
library(MASS)
library(gbm3)
library(glmnet)
library(e1071)
library(nnet)
library(extraTrees)
library(kknn)
library(fastAdaboost)
library(doParallel)
load("folds1.RData")

# ******
cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)
#LASSO
run_model <- function(i) {
  data <- read.csv(paste0(i, ".csv"), row.names = NULL, as.is = FALSE)
  ctrl <- trainControl(method = "cv", 
                       number = 5, 
                       savePredictions = "final", 
                       summaryFunction = twoClassSummary, 
                       classProbs = TRUE, 
                       index = folds)
  lasso_model <- train(group ~ ., 
                       data = data, 
                       method = "glmnet",
                       tuneGrid = expand.grid(alpha = 1,lambda = seq(0.001, 0.1, length = 10)),
                       trControl = ctrl,
                       metric = "ROC",
                       tuneLength = 10)
  saveRDS(lasso_model, file = paste0("lasso_model", i, ".rds"))
  
  # ********
  val_data_path <- paste0("E:/R**/****/NEW/**/000000000****/4******/4****/0TEST/", i, ".csv")
  if (file.exists(val_data_path)) {
    val_data <- read.csv(val_data_path, row.names = NULL, as.is = FALSE)
    # *********
    val_predictions <- predict(lasso_model, newdata = val_data, type = "prob")#prob**
    val_pred <- predict(lasso_model, newdata = val_data)
    
    # *****
    print(table(val_data$group))
    print(table(val_pred))
    
    # **ROC***AUC*
    val_roc <- roc(response = val_data$group, predictor = val_predictions[, 2])
    val_auc <- auc(val_roc)
    
    # ******
    cm <- confusionMatrix(val_pred, val_data$group)
    accuracy <- cm$overall['Accuracy']
    sensitivity <- cm$byClass['Sensitivity']
    specificity <- cm$byClass['Specificity']
    F1 <- 2 * cm$byClass['Sensitivity'] * cm$byClass['Specificity'] / (cm$byClass['Sensitivity'] + cm$byClass['Specificity'])
    
    tn <- cm$table[1,1]
    fp <- cm$table[2,1]
    fn <- cm$table[1,2]
    tp <- cm$table[2,2]
    MCC <- (tp*tn - fp*fn) / sqrt((tp+fp)*(tp+fn)*(tn+fp)*(tn+fn))
    
    # **PR***AUC*
    pr_obj <- pr.curve(scores.class0 = val_predictions[, 2], weights.class0 = val_data$group == levels(val_data$group)[1], curve = TRUE)
    pr_auc <- pr_obj$auc.integral
    
    # ******
    val_pred_df <- data.frame(val_data[, !names(val_data) %in% "group"], pred = val_predictions[, 2])
    write.csv(val_pred_df, paste0("val_pred_", i, ".csv"), row.names = FALSE)
    
    # **ROC***AUC*
    pdf(paste0("val_roc_", i, ".pdf"), paper = "a4")
    plot(val_roc, print.auc = TRUE, main = paste0("Validation ROC Curve for Model ", i))
    dev.off()
    
    # *******
    validation_results <- data.frame(
      Model = i,
      Accuracy = accuracy,
      Sensitivity = sensitivity,
      Specificity = specificity,
      F1 = F1,
      MCC = MCC,
      AUC = val_auc,
      PR_AUC = pr_auc
    )
    
    write.csv(validation_results, paste0("validation_results_", i, ".csv"), row.names = FALSE)
    
    print(paste0("Validation predictions saved to file: val_pred_", i, ".csv"))
    print(paste0("Validation ROC curve saved to file: val_roc_", i, ".pdf"))
    print(paste0("Validation results saved to file: validation_results_", i, ".csv"))
    
  } else {
    print(paste0("Validation data file lasso ", val_data_path, " does not exist."))
  }  
  
  
  
  # *******
  accuracy_list <- vector("list", length(folds))
  sensitivity_list <- vector("list", length(folds))
  specificity_list <- vector("list", length(folds))
  F1_list <- vector("list", length(folds))
  MCC_list <- vector("list", length(folds))
  roc_list <- vector("list", length(folds))
  auc_list <- vector("list", length(folds))
  pr_auc_list <- vector("list", length(folds))
  pr_list <- vector("list", length(folds))
  colors <- c("red", "blue", "green", "yellow", "purple")
  
  for(j in seq_along(folds)) {
    fold_predictions <- lasso_model$pred[lasso_model$pred$Resample == paste0("Fold", j),]
    roc_obj <- roc(response = fold_predictions$obs, predictor = fold_predictions$NSTI)
    roc_list[[j]] <- roc_obj
    auc_list[j] <- auc(roc_obj)
    truth <- fold_predictions$obs
    pred <- fold_predictions$pred
    cm <- confusionMatrix(pred, truth)
    accuracy_list[[j]] <- cm$overall['Accuracy']
    sensitivity_list[[j]] <- cm$byClass['Sensitivity']
    specificity_list[[j]] <- cm$byClass['Specificity']
    F1_list[[j]] <- 2 * cm$byClass['Sensitivity'] * cm$byClass['Specificity'] / (cm$byClass['Sensitivity'] + cm$byClass['Specificity'])
    tn <- cm$table[1,1]
    fp <- cm$table[2,1]
    fn <- cm$table[1,2]
    tp <- cm$table[2,2]
    MCC <- (tp*tn - fp*fn) / sqrt((tp+fp)*(tp+fn)*(tn+fp)*(tn+fn))
    MCC_list[[j]] <- MCC
    pr_obj <- pr.curve(scores.class0 = fold_predictions$NSTI, weights.class0 = fold_predictions$obs == "NSTI", curve = TRUE)
    pr_list[[j]] <- pr_obj
    pr_auc_list[[j]] <- pr_obj$auc.integral
  }
  
  accuracy_mean <- mean(unlist(accuracy_list))
  sensitivity_mean <- mean(unlist(sensitivity_list))
  specificity_mean <- mean(unlist(specificity_list))
  F1_mean <- mean(unlist(F1_list))
  MCC_mean <- mean(unlist(MCC_list))
  mean_auc <- mean(unlist(auc_list))
  pr_auc_mean <- mean(unlist(pr_auc_list))
  
  results <- data.frame(
    Fold = c(paste0("Fold", seq_along(folds)), "Mean"),
    Accuracy = c(unlist(accuracy_list), accuracy_mean),
    Sensitivity = c(unlist(sensitivity_list), sensitivity_mean),
    Specificity = c(unlist(specificity_list), specificity_mean),
    F1 = c(unlist(F1_list), F1_mean),
    MCC = c(unlist(MCC_list), MCC_mean),
    AUC = c(unlist(auc_list), mean_auc),
    PR_AUC = c(unlist(pr_auc_list), pr_auc_mean)
  )
  
  write.csv(results, paste0("results_lasso_model", i, ".csv"), row.names = FALSE)
  
  #*** 
  file_path <- sprintf("results_lasso_model%d.csv", i)
  if (!file.exists(file_path)) {
    next
  }
  results_df <- read_csv(file_path)
  pdf_file_name <- sprintf("A%d_lasso_model.pdf", i)
  pdf(pdf_file_name, paper = "a4")
  long_df <- tidyr::pivot_longer(results_df, -Fold, names_to = "Metric", values_to = "Value")
  print(
    ggplot(long_df, aes(x = Metric, y = Value, fill = Fold)) +
      geom_bar(stat = "identity", position = position_dodge()) +
      theme_minimal() +
      labs(title = sprintf("lasso_model Evaluation indicator bar chart for result %d", i), x = "Metric", y = "Value") +
      scale_fill_brewer(palette = "Set3", name = "Fold/Mean") +
      geom_text(aes(label = sprintf("%.2f", Value)), position = position_dodge(width = 0.9), vjust = -0.25)
  )
  dev.off()   
  
  #ROC**
  roc_list <- vector("list", length(folds))
  auc_list <- numeric(length(folds))
  for(j in seq_along(folds)) {
    fold_predictions <- lasso_model$pred[lasso_model$pred$Resample == paste0("Fold", j),]
    roc_obj <- roc(fold_predictions$obs, fold_predictions$NSTI)
    roc_list[[j]] <- roc_obj
    auc_list[j] <- auc(roc_obj)
  }
  mean_auc <- mean(auc_list)
  overall_roc <- roc(lasso_model$pred$obs, lasso_model$pred$NSTI)
  overall_auc <- auc(overall_roc)
  pdf(paste0("B", i, "_lasso_model.pdf"), paper = "a4")
  plot(roc_list[[1]], print.auc = FALSE, type = "n", main = "ROC Curves for Cross-Validation")
  colors <- hcl(seq(15, 375, length.out = length(folds) + 1), l = 65, c = 100)[-1]
  for(j in seq_along(folds)) {
    lines(roc_list[[j]], col = colors[j])
  }
  lines(overall_roc, col = "red", lwd = 2)
  legend_text <- paste0("Fold ", seq_along(folds), ", AUC=", round(auc_list, 2))
  legend_text <- c(legend_text, paste0("Overall AUC=", round(overall_auc, 2)))
  legend_colors <- c(colors, "red")
  legend("bottomright", legend = legend_text, fill = legend_colors, cex = 0.75, inset = c(0, 0))
  dev.off()
  print(paste0("The mean AUC for model ", i, " is: ", round(mean_auc, 2)))
  print(paste0("The overall AUC for model ", i, " is: ", round(overall_auc, 2)))
  
  # **PRC**
  pdf(paste0("C", i, "_lasso_model.pdf"), paper = "a4")
  for(j in seq_along(folds)) {
    pr_data <- pr_list[[j]]$curve
    auc_value <- pr_auc_list[[j]]
    if(j == 1) {
      plot(pr_data[,1], pr_data[,2], type = 'l', col = colors[j], xlab = "Recall", ylab = "Precision", main = "PR Curves for Cross-Validation")
    } else {
      lines(pr_data[,1], pr_data[,2], col = colors[j])
    }
  }
  legend("bottomleft", legend = paste("Fold", seq_along(folds), "AUC:", round(unlist(pr_auc_list), 3)), col = colors[1:length(folds)], lty = 1)  
  dev.off()
}
# *********
numbers <- c(1:13)
for (i in numbers) {
  run_model(i)
}


# *********
stopCluster(cl)
registerDoSEQ()
