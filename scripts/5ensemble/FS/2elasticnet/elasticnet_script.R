library("caret")
library("e1071")
library("glmnet")
library("mlbench")
library(doParallel)

cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)

train1 <- read.csv("NEW.csv",row.names = NULL,as.is = F) 
model1 <- train(
  group ~., data = train1, method = "glmnet",
  trControl = trainControl("cv", number = 10),
  tuneLength = 50
)
a1 <- coef(model1$finalModel, model1$bestTune$lambda)
lasso_fea1 <- a1@Dimnames[[1]][which(a1 != 0 )]
(lasso_fea1 <- lasso_fea1[-1])
a1 <-lasso_fea1 
write.csv(a1,"feature.csv")
plot(model1$finalModel, xvar = "lambda")

# *********
stopCluster(cl)
registerDoSEQ()
