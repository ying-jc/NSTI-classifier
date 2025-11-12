
library(rJava)
library(FSelector)

#5
data5 <- read.csv("5.csv")
# 
formula5 <- group ~ . 
#
result5 <- consistency(formula5, data5) 
#  
write.csv(result5,"result5.csv")


