library("caret")
library("e1071")
library("glmnet")
library("mlbench")

#LASSO***SVM-REF******
train <- read.csv("NEW.csv",row.names = NULL,as.is = F) #**svmRFE****group****factor
# **lasso*****
x <- as.matrix(train[,-1])
(y <- ifelse(train$group == "NSTI", 1,0)) #*******01
fit = glmnet(x, y, family = "binomial", alpha = 1, lambda = NULL)
#**LASSO*****
pdf("2A_lasso.pdf", width = 30, height = 15)
plot(fit, xvar = "dev", label = TRUE,cex.axis = 1,cex.lab = 1.3)
dev.off()

pdf("1A_lasso.pdf", width = 30, height = 15)
plot(fit, xvar = "lambda", label = TRUE,cex.axis = 1,cex.lab = 1.3)
dev.off()
#**LASSO**10******
cvfit = cv.glmnet(x, y,
                  #****£º10-fold cross-validation
                  
                  family = "binomial",alpha=1,nfolds=10)
pdf("2cvfit.pdf")
plot(cvfit)
dev.off() 

cvfit2 = cv.glmnet(x, y,
                   #****£º10-fold cross-validation
                   
                   family = "binomial",alpha=1,nfolds=10,type.measure = "class")
pdf("3cvfit.pdf")
plot(cvfit2,cex.axis = 1.5,cex.lab = 2.5)
dev.off() 

#****lambda
cvfit$lambda.min

# **LASSO******
myCoefs <- coef(cvfit, s="lambda.min")
lasso_fea <- myCoefs@Dimnames[[1]][which(myCoefs != 0 )]
(lasso_fea <- lasso_fea[-1])
a <-lasso_fea 
# *lasso**********
write.csv(lasso_fea,"feature_lasso.csv")



#**
library(glmnet)
# *****
train <- read.csv("NEW.csv", row.names = NULL, as.is = FALSE)
# **********************
variable_counts <- numeric(200)
# *****************
#set.seed(43)
# **LASSO**100*
for (i in 1:200) {
  # *****LASSO*****
  x <- as.matrix(train[,-1])
  y <- ifelse(train$group == "NSTI", 0, 1) # **********0*1
  # **LASSO*******
  cvfit <- cv.glmnet(x, y, family = "binomial", alpha = 1, nfolds = 10)
  # *****lambda****
  myCoefs <- coef(cvfit, s = "lambda.min")
  # **********£¨**LASSO*****£©
  lasso_fea <- myCoefs@Dimnames[[1]][which(myCoefs != 0)]
  # *********£¨*****£©
  variable_counts[i] <- length(lasso_fea) - 1
}
# ********************
variable_count_table <- data.frame(Iteration = 1:200, NumOfVariables = variable_counts)
# *****
print(variable_count_table)
# ****£¬********CSV**
write.csv(variable_count_table, "variable_counts_per_iteration200.csv")
