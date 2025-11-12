
library(caret)
library(doParallel)

#5
data5 <- read.csv("5.csv",row.names = NULL,as.is = F)
# 
cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)

caretFuncs5 <- rfe(data5[,2:88], data5[,1],
                   sizes = c(1:88),
                   rfeControl = rfeControl(functions = caretFuncs,
                                           method = "cv",
                                           number = 10),
                   method = "svmRadial")
# 
b5 <- predictors(caretFuncs5)
# 
stopCluster(cl)
registerDoSEQ()
# 
print(caretFuncs5) 
b5 <- predictors(caretFuncs5)
write.csv(b5,"caretFuncs5.csv")
pdf("5.pdf")
plot(caretFuncs5, type=c("g", "o"))
dev.off()
