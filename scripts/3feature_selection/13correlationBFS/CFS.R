
library(FSelector)
library(doParallel)
data5 <- read.csv("5.csv",row.names = NULL,as.is = F)

cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)

#5
data5 <- read.csv("5.csv",row.names = NULL,as.is = F)
result5 <- cfs(group ~ ., data5)
write(result5,"result5.csv")


stopCluster(cl)
registerDoSEQ()
