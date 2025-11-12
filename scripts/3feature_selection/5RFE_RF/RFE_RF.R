
library(caret)
library(doParallel)

#5
data5 <- read.csv("5.csv",row.names = NULL,as.is = F)
# 
cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)

rfFuncs5 <- rfe(data5[,2:88], data5[,1],
                sizes = c(1:88),
                rfeControl = rfeControl(functions = rfFuncs,
                                        method = "cv",
                                        number = 10))
# 
b5 <- predictors(rfFuncs5)
# 
stopCluster(cl)
registerDoSEQ()
# 
print(rfFuncs5) 
b5 <- predictors(rfFuncs5)
write.csv(b5,"rfFuncs5.csv")
pdf("5.pdf")
plot(rfFuncs5, type=c("g", "o"))
dev.off()

