library(caret)
library(pROC)
library(ggplot2)

# **********

# **3
trainingC <- read.csv("3.csv", row.names = NULL, as.is = FALSE)
testingC <- read.csv("a3.csv", row.names = NULL, as.is = FALSE)
model6 <- readRDS("gbm_model3.rds")
model63 <- readRDS("rf_model3.rds")

# **4
trainingF <- read.csv("4.csv", row.names = NULL, as.is = FALSE)
testingF <- read.csv("a4.csv", row.names = NULL, as.is = FALSE)
model10 <- readRDS("xgboost_model4.rds")

# **5
trainingB <- read.csv("5.csv", row.names = NULL, as.is = FALSE)
testingB <- read.csv("a5.csv", row.names = NULL, as.is = FALSE)
model5 <- readRDS("rf_model5.rds")
model53 <- readRDS("xgboost_model5.rds")

# **7
trainingA <- read.csv("7.csv", row.names = NULL, as.is = FALSE)
testingA <- read.csv("a7.csv", row.names = NULL, as.is = FALSE)
model2 <- readRDS("rf_model7.rds")
model4 <- readRDS("xgboost_model7.rds")
model41 <- readRDS("gbm_model7.rds")

# **8
trainingD <- read.csv("8.csv", row.names = NULL, as.is = FALSE)
testingD <- read.csv("a8.csv", row.names = NULL, as.is = FALSE)
model7 <- readRDS("xgboost_model8.rds")

# **9
trainingk <- read.csv("9.csv", row.names = NULL, as.is = FALSE)
testingk <- read.csv("a9.csv", row.names = NULL, as.is = FALSE)
modelk2 <- readRDS("gbm_model9.rds")

# **10
trainingE <- read.csv("10.csv", row.names = NULL, as.is = FALSE)
testingE <- read.csv("a10.csv", row.names = NULL, as.is = FALSE)
model8 <- readRDS("xgboost_model10.rds")
model9 <- readRDS("AdaBoost_model10.rds")
model93 <- readRDS("gbm_model10.rds")
model94 <- readRDS("rf_model10.rds")

# **11
trainingL <- read.csv("11.csv", row.names = NULL, as.is = FALSE)
testingL <- read.csv("a11.csv", row.names = NULL, as.is = FALSE)
modelL1 <- readRDS("AdaBoost_model11.rds")
modelL2 <- readRDS("rf_model11.rds")
modelL3 <- readRDS("sda_model11.rds")

# ************£¨********£©
predC6 <- predict(model6, newdata = trainingC, type = "prob")[, "NSTI"]
predC63 <- predict(model63, newdata = trainingC, type = "prob")[, "NSTI"]

predF10 <- predict(model10, newdata = trainingF, type = "prob")[, "NSTI"]

predB5 <- predict(model5, newdata = trainingB, type = "prob")[, "NSTI"]
predB53 <- predict(model53, newdata = trainingB, type = "prob")[, "NSTI"]

predA2 <- predict(model2, newdata = trainingA, type = "prob")[, "NSTI"]
predA4 <- predict(model4, newdata = trainingA, type = "prob")[, "NSTI"]
predA41 <- predict(model41, newdata = trainingA, type = "prob")[, "NSTI"]

predD7 <- predict(model7, newdata = trainingD, type = "prob")[, "NSTI"]

predk2 <- predict(modelk2, newdata = trainingk, type = "prob")[, "NSTI"]

predE8 <- predict(model8, newdata = trainingE, type = "prob")[, "NSTI"]
predE9 <- predict(model9, newdata = trainingE, type = "prob")[, "NSTI"]
predE93 <- predict(model93, newdata = trainingE, type = "prob")[, "NSTI"]
predE94 <- predict(model94, newdata = trainingE, type = "prob")[, "NSTI"]

predL1 <- predict(modelL1, newdata = trainingL, type = "prob")[, "NSTI"]
predL2 <- predict(modelL2, newdata = trainingL, type = "prob")[, "NSTI"]
predL3 <- predict(modelL3, newdata = trainingL, type = "prob")[, "NSTI"]

# ********
stacked_features <- data.frame(
  gbm3 = predC6,
  rf3 = predC63,
  xgboost4 = predF10,
  rf5 = predB5,
  xgboost5 = predB53,
  rf7 = predA2,
  xgboost7 = predA4,
  gbm7 = predA41,
  xgboost8 = predD7,
  gbm9 = predk2,
  xgboost10 = predE8,
  AdaBoost10 = predE9,
  gbm10 = predE93,
  rf10 = predE94,
  AdaBoost11 = predL1,
  rf11 = predL2,
  sda11 = predL3,
  true_label = trainingC$group # ************
)

write.csv(stacked_features, "stacked_features.csv")

# ******
stackControl <- trainControl(method = "cv",
                             number = 10,
                             savePredictions = "final",
                             classProbs = TRUE,
                             summaryFunction = twoClassSummary)

# ******
stack.glm <- train(
  true_label ~ .,
  data = stacked_features,
  method = "cforest",
  trControl = stackControl,
  metric = "ROC"
)
saveRDS(stack.glm, "model.rds")

# ******
print(stack.glm)
summary(stack.glm)

# ************£¨********£©
test_predC6 <- predict(model6, newdata = testingC, type = "prob")[, "NSTI"]
test_predC63 <- predict(model63, newdata = testingC, type = "prob")[, "NSTI"]

test_predF10 <- predict(model10, newdata = testingF, type = "prob")[, "NSTI"]

test_predB5 <- predict(model5, newdata = testingB, type = "prob")[, "NSTI"]
test_predB53 <- predict(model53, newdata = testingB, type = "prob")[, "NSTI"]

test_predA2 <- predict(model2, newdata = testingA, type = "prob")[, "NSTI"]
test_predA4 <- predict(model4, newdata = testingA, type = "prob")[, "NSTI"]
test_predA41 <- predict(model41, newdata = testingA, type = "prob")[, "NSTI"]

test_predD7 <- predict(model7, newdata = testingD, type = "prob")[, "NSTI"]

test_predk2 <- predict(modelk2, newdata = testingk, type = "prob")[, "NSTI"]

test_predE8 <- predict(model8, newdata = testingE, type = "prob")[, "NSTI"]
test_predE9 <- predict(model9, newdata = testingE, type = "prob")[, "NSTI"]
test_predE93 <- predict(model93, newdata = testingE, type = "prob")[, "NSTI"]
test_predE94 <- predict(model94, newdata = testingE, type = "prob")[, "NSTI"]

test_predL1 <- predict(modelL1, newdata = testingL, type = "prob")[, "NSTI"]
test_predL2 <- predict(modelL2, newdata = testingL, type = "prob")[, "NSTI"]
test_predL3 <- predict(modelL3, newdata = testingL, type = "prob")[, "NSTI"]

# **********£¬*****
test_stacked_features <- data.frame(
  gbm3 = test_predC6,
  rf3 = test_predC63,
  xgboost4 = test_predF10,
  rf5 = test_predB5,
  xgboost5 = test_predB53,
  rf7 = test_predA2,
  xgboost7 = test_predA4,
  gbm7 = test_predA41,
  xgboost8 = test_predD7,
  gbm9 = test_predk2,
  xgboost10 = test_predE8,
  AdaBoost10 = test_predE9,
  gbm10 = test_predE93,
  rf10 = test_predE94,
  AdaBoost11 = test_predL1,
  rf11 = test_predL2,
  sda11 = test_predL3,
  true_label = testingC$group # ************
)
write.csv(test_stacked_features, "test_stacked_features.csv")

# **********
ens_preds <- predict(stack.glm, newdata = test_stacked_features, type = "prob")

# **AUC
roc_curve <- roc(test_stacked_features$true_label, ens_preds[, "NSTI"])
auc_value <- auc(roc_curve)
print(auc_value)

# **ROC******PDF**
pdf("ROC_Curves.pdf", width = 11.69, height = 8.27) # A4**

# ************ROC**
plot_roc_curve <- function(true_labels, pred_probs, model_name, color, plot=TRUE) {
  roc_curve <- roc(true_labels, pred_probs)
  auc_value <- auc(roc_curve)
  if (plot) {
    plot(roc_curve, col = color, lwd = 2, main = "ROC Curves", add = TRUE)
  }
  return(list(roc = roc_curve, auc = auc_value))
}

# ***ROC***
stacked_roc <- plot_roc_curve(test_stacked_features$true_label, ens_preds[, "NSTI"], "Stacked Model", "blue", plot=FALSE)
plot(stacked_roc$roc, col = "red", main = "ROC Curves", lwd = 2)
legend_labels <- c(paste("Stacked Model (AUC = ", sprintf("%.3f", stacked_roc$auc), ")", sep=""))

# ********ROC**
models <- list(
  gbm3 = test_predC6,
  rf3 = test_predC63,
  xgboost4 = test_predF10,
  rf5 = test_predB5,
  xgboost5 = test_predB53,
  rf7 = test_predA2,
  xgboost7 = test_predA4,
  gbm7 = test_predA41,
  xgboost8 = test_predD7,
  gbm9 = test_predk2,
  xgboost10 = test_predE8,
  AdaBoost10 = test_predE9,
  gbm10 = test_predE93,
  rf10 = test_predE94,
  AdaBoost11 = test_predL1,
  rf11 = test_predL2,
  sda11 = test_predL3
)

colors <- c("blue", "green", "purple", "orange", "brown", "pink", "yellow", "cyan", "magenta", "gray", "darkgreen", "darkblue", "darkred", "darkorange", "lightblue", "lightgreen", "darkviolet")

for (i in seq_along(models)) {
  model_name <- names(models)[i]
  preds <- models[[i]]
  roc_info <- plot_roc_curve(test_stacked_features$true_label, preds, model_name, colors[i])
  legend_labels <- c(legend_labels, paste(model_name, " (AUC = ", sprintf("%.3f", roc_info$auc), ")", sep=""))
}

legend("bottomright", legend = legend_labels, col = c("red", colors), lwd = 2, cex = 0.8, bty = "n")

# ****
title(main = "ROC Curves for Stacked Model and Base Models")

dev.off() # **PDF**
