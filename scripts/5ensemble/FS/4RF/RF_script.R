library(randomForestSRC)
library(doParallel)

data1 <- read.csv("NEW.csv",row.names = NULL,as.is = F)

cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)

#1#md#vh
result1 <- var.select.rfsrc(group~.,data= data1,method = "vh.vimp")
print(result1)
a1 <-result1$topvars 
write.csv(a1,"a1.csv")

stopCluster(cl)
registerDoSEQ()
