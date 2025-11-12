
library(xgboost)
library(doParallel)

#
cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)

#5
data5 <- read.csv("5.csv")
data5$group <- as.numeric(factor(data5$group)) - 1
features5 <- as.matrix(data5[, -1])
label5 <- data5$group 
params5 <- list(
  booster = "gbtree",
  objective = "binary:logistic",
  eval_metric = "logloss",
  max_depth = 6, # 
  min_child_weight = 7, # 
  gamma = 1, # 
  lambda = 1, # 
  alpha = 1 # 
)
dtrain5 <- xgb.DMatrix(data = features5, label = label5)
bst5 <- xgb.train(
  params = params5,
  data = dtrain5,
  nrounds = 100,
  verbose = 1
)
# 
importance_matrix5 <- xgb.importance(feature_names = colnames(features5), model = bst5)
write.csv(importance_matrix5, "a5.csv")

# 
stopCluster(cl)
registerDoSEQ()

