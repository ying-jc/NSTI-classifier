
library(caret)
library(doParallel)


#5
data5 <- read.csv("5.csv",row.names = NULL,as.is = F)
# 
cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)

treebagFuncs5 <- rfe(data5[,2:88], data5[,1],
                     sizes = c(1:88),
                     rfeControl = rfeControl(functions = treebagFuncs,
                                             method = "cv",
                                             number = 10))
# 
b5 <- predictors(treebagFuncs5)
# 
stopCluster(cl)
registerDoSEQ()
# 
print(treebagFuncs5) 
b5 <- predictors(treebagFuncs5)
write.csv(b5,"treebagFuncs5.csv")
pdf("5.pdf")
plot(treebagFuncs5, type=c("g", "o"))
dev.off()

