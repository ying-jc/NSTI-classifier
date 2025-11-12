
#install.packages('Boruta')

# Load Packages
library(caret)
library(Boruta)
set.seed(1)
trainData <- read.csv("5.csv",row.names = NULL,as.is = F) 
# Perform Boruta search
boruta_output <- Boruta(group ~ ., data=na.omit(trainData), doTrace=0)
names(boruta_output)

#
boruta_signif <- getSelectedAttributes(boruta_output, withTentative = TRUE)
print(boruta_signif)  

#
roughFixMod <- TentativeRoughFix(boruta_output)
boruta_signif2 <- getSelectedAttributes(roughFixMod)
print(boruta_signif2)
# 
imps <- attStats(roughFixMod)
imps2 = imps[imps$decision != 'Rejected', c('meanImp', 'decision')]
head(imps2[order(-imps2$meanImp), ])  # descending sort
a <- imps2[order(-imps2$meanImp), ]
write.csv(a,"Boruta5.csv")
# Plot variable importance
pdf("5.pdf", width = 300, height =8)
plot(boruta_output, cex.axis=.7, las=2, xlab="", main="Variable Importance")  
dev.off()