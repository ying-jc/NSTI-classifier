setwd('E:/FS/1LASSO/5/')
library("caret")
library("e1071")
library("glmnet")
library("mlbench")


train <- read.csv("5.csv",row.names = NULL,as.is = F) 
x <- as.matrix(train[,-1])
(y <- ifelse(train$group == "NSTI", 1,0)) #
fit = glmnet(x, y, family = "binomial", alpha = 1, lambda = NULL)
#
pdf("2A_lasso.pdf", width = 30, height = 15)
plot(fit, xvar = "dev", label = TRUE,cex.axis = 1,cex.lab = 1.3)
dev.off()

pdf("1A_lasso.pdf", width = 30, height = 15)
plot(fit, xvar = "lambda", label = TRUE,cex.axis = 1,cex.lab = 1.3)
dev.off()
#
cvfit = cv.glmnet(x, y,                  
                  family = "binomial",alpha=1,nfolds=10)
pdf("2cvfit.pdf")
plot(cvfit)
dev.off() 

cvfit2 = cv.glmnet(x, y,                   
                   family = "binomial",alpha=1,nfolds=10,type.measure = "class")
pdf("3cvfit.pdf")
plot(cvfit2,cex.axis = 1.5,cex.lab = 2.5)
dev.off() 

#
cvfit$lambda.min

# 
myCoefs <- coef(cvfit, s="lambda.min")
lasso_fea <- myCoefs@Dimnames[[1]][which(myCoefs != 0 )]
(lasso_fea <- lasso_fea[-1])
a <-lasso_fea 
# 
write.csv(lasso_fea,"feature_lasso5.csv")



#
library(glmnet)
# 
train <- read.csv("5.csv", row.names = NULL, as.is = FALSE)
# 
variable_counts <- numeric(200)
# 
#set.seed(43)
# 
for (i in 1:200) {
  # 
  x <- as.matrix(train[,-1])
  y <- ifelse(train$group == "NSTI", 0, 1) # 
  # 
  cvfit <- cv.glmnet(x, y, family = "binomial", alpha = 1, nfolds = 10)
  # 
  myCoefs <- coef(cvfit, s = "lambda.min")
  #
  lasso_fea <- myCoefs@Dimnames[[1]][which(myCoefs != 0)]
  # 
  variable_counts[i] <- length(lasso_fea) - 1
}
# 
variable_count_table <- data.frame(Iteration = 1:200, NumOfVariables = variable_counts)
# 
print(variable_count_table)
# 
write.csv(variable_count_table, "variable_counts_per_iteration200.csv")



