# library(DESeq2)
library(tidyverse)
library(patchwork)
library(gplots)
library(openxlsx)
options(max.print = 50)


#-------------------------------------------------------------------------------

#
exp_data <- read.csv("./data2.csv",row.names = 1)
group_data <- read.csv("./trait.csv",row.names = 1)


#
col_names <- group_data$group %>% as.factor() %>% levels()
trait <- model.matrix(~0 + group_data$group) %>% as.data.frame()
colnames(trait) <-  col_names
rownames(trait) = rownames(group_data)
trait = trait[colnames(exp_data),,drop = F]
trait


data = exp_data
trait = trait

#-------------------------------------------------------------------------------

# 
#-------------------------------------------------------------------------------


out_path <- "./result/"


method ="log"                


sampletree_cut_height <- NULL      


filter_gene_method = "mad"      
keep_gene_num = 5000            



cor_type = "pearson"
net_type = "signed"        # signed unsigned
TOM_type = "signed"        # 
max_blockSize = nrow(data)+1
mergeCutHeight = 0.25      # 

#
GS_threshold = 0.2
MM_threshold = 0.8


dir.create(paste0(out_path,"/plot/"),recursive = T)

#-------------------------------------------------------------------------------
# 
exp_data <- read.csv("./data1.csv",row.names = 1)
data = exp_data
method ="vst" 
# 
#-------------------------------------------------------------------------------
if (is.null(method) ) {
  data <- data
}else if (method == "vst") {
  data <- DESeq2::varianceStabilizingTransformation(as.matrix(data) ,blind = T)
}else if (method == "cpm") {
  data <- edgeR::cpm(data)
}else if (method == "logcpm") {
  data <- log10(edgeR::cpm(data)+1)
}else if (method == "log") {
  data <- log2(data+1)  
}else{
  stop(paste0("not method :",method))
}
data <- as.data.frame(data)
write.csv(data,"vst_data1.csv")
#-------------------------------------------------------------------------------


# 
exp_data <- read.csv("./vst_data1.csv",row.names = 1)
data = exp_data

method ="log" 

# 
#-------------------------------------------------------------------------------
if (is.null(method) ) {
  data <- data
}else if (method == "vst") {
  data <- DESeq2::varianceStabilizingTransformation(as.matrix(data) ,blind = T)
}else if (method == "cpm") {
  data <- edgeR::cpm(data)
}else if (method == "logcpm") {
  data <- log10(edgeR::cpm(data)+1)
}else if (method == "log") {
  data <- log2(data+1)  
}else{
  stop(paste0("not method :",method))
}
data <- as.data.frame(data)
write.csv(data,"vst_log_data1.csv")
#-------------------------------------------------------------------------------



# 
exp_data <- read.csv("./data2.csv",row.names = 1)
data = exp_data
method ="vst" 
# 
#-------------------------------------------------------------------------------
if (is.null(method) ) {
  data <- data
}else if (method == "vst") {
  data <- DESeq2::varianceStabilizingTransformation(as.matrix(data) ,blind = T)
}else if (method == "cpm") {
  data <- edgeR::cpm(data)
}else if (method == "logcpm") {
  data <- log10(edgeR::cpm(data)+1)
}else if (method == "log") {
  data <- log2(data+1)  
}else{
  stop(paste0("not method :",method))
}
data <- as.data.frame(data)
write.csv(data,"vst_data2.csv")
#-------------------------------------------------------------------------------


# 
exp_data <- read.csv("./vst_data2.csv",row.names = 1)
data = exp_data

method ="log" 

# 
#-------------------------------------------------------------------------------
if (is.null(method) ) {
  data <- data
}else if (method == "vst") {
  data <- DESeq2::varianceStabilizingTransformation(as.matrix(data) ,blind = T)
}else if (method == "cpm") {
  data <- edgeR::cpm(data)
}else if (method == "logcpm") {
  data <- log10(edgeR::cpm(data)+1)
}else if (method == "log") {
  data <- log2(data+1)  
}else{
  stop(paste0("not method :",method))
}
data <- as.data.frame(data)
write.csv(data,"vst_log_data2.csv")
#-------------------------------------------------------------------------------
