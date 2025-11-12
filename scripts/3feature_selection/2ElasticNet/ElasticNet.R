
library("caret")
library("e1071")
library("glmnet")
library("mlbench")
library(doParallel)

cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)


train5 <- read.csv("5.csv",row.names = NULL,as.is = F) 
model5 <- train(
  group ~., data = train5, method = "glmnet",
  trControl = trainControl("cv", number = 10),
  tuneLength = 50
)
a5 <- coef(model5$finalModel, model5$bestTune$lambda)
lasso_fea5 <- a5@Dimnames[[1]][which(a5 != 0 )]
(lasso_fea5 <- lasso_fea5[-1])
a5 <-lasso_fea5 
write.csv(a5,"feature5.csv")
plot(model5$finalModel, xvar = "lambda")

# 
stopCluster(cl)
registerDoSEQ()


