# Load Packages
library(caret)
library(Boruta)

trainData <- read.csv("NEW.csv",row.names = NULL,as.is = F) 
# Perform Boruta search
boruta_output <- Boruta(group ~ ., data=na.omit(trainData), doTrace=0)
names(boruta_output)

#******£¬************ (tentative)
boruta_signif <- getSelectedAttributes(boruta_output, withTentative = TRUE)
print(boruta_signif)  
write.csv(boruta_signif,"boruta_signif.csv")

#TentativeRoughFix************** (tentative) ***
roughFixMod <- TentativeRoughFix(boruta_output)
boruta_signif2 <- getSelectedAttributes(roughFixMod)
print(boruta_signif2)
# *************
imps <- attStats(roughFixMod)
imps2 = imps[imps$decision != 'Rejected', c('meanImp', 'decision')]
head(imps2[order(-imps2$meanImp), ])  # descending sort
a <- imps2[order(-imps2$meanImp), ]
write.csv(a,"Boruta.csv")
# Plot variable importance
pdf("1.pdf", width = 300, height =8)
plot(boruta_output, cex.axis=.7, las=2, xlab="", main="Variable Importance")  
dev.off()
print(boruta_signif2)
