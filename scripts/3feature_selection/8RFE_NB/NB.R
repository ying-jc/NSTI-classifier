
library(caret)
library(klaR)

data5 <- read.csv("5.csv",row.names = NULL,as.is = F)

#5

nbFuncs5 <- rfe(data5[,2:88], data5[,1],
                
                sizes = c(2:88),
                
                rfeControl = rfeControl(functions = nbFuncs,method = "cv", number = 5))

# 
print(nbFuncs5)                                                                                
# 
b5 <- predictors(nbFuncs5)
b5
write.csv(b5,"nbFuncs5.csv")
# 
pdf("5.pdf")
plot(nbFuncs5, type=c("g", "o"))
dev.off()


