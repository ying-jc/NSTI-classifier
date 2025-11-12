
library(randomForestSRC)
library(doParallel)
data5 <- read.csv("5.csv",row.names = NULL,as.is = F)

cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)

#5
set.seed(5)
result5 <- var.select.rfsrc(group~.,data= data5,method = "vh.vimp")
print(result5)
a5 <-result5$topvars 
write.csv(a5,"a5.csv")


stopCluster(cl)
registerDoSEQ()