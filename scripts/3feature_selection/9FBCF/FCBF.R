
#install.packages("C:/Users/Administrator/AppData/Local/Temp/RtmpqIw3Kw/downloaded_packages/FCBF_2.10.0.zip", repos = NULL, type = "win.binary")
library(FCBF)
#BiocManager::install("SingleCellExperiment")

data5 <- read.csv("5.csv",row.names = NULL,as.is = F)

#5
data5[, 2:88] <- lapply(data5[, 2:88], as.factor)
a5 <- discretize_exprs(t(data5[,2:88]))
b5 <- data5$group
result5 <- fcbf(a5,b5,minimum_su = 0.001,verbose = F,n_genes_selected_in_first_step = NULL,
                samples_in_rows = FALSE,
                balance_classes = FALSE)
write.csv(result5,"result5.csv")

