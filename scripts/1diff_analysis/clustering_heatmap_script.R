# ******
library(pheatmap)

# *****
data <- read.csv('a2.csv', row.names = 1)

# ** data ***
str(data)
class(data)

# ** data *****£¬***********
if (is.list(data)) {
  data <- as.matrix(data)
}

# ***16**VST*£¬*19**CON*
annotation_col <- data.frame(Group = c(rep("NSTI", 47), rep("NNSTI", 35)))
rownames(annotation_col) <- colnames(data)

#*******-----------------
# *************
dist_method <- "canberra"
clust_method <- "ward.D2"


#fisher
# ****
datattt_correct <- matrix(c(43, 4, 13, 22), nrow=2, byrow=TRUE)
colnames(datattt_correct) <- c("NSTI£¨**£©", "NNSTI£¨**£©")
rownames(datattt_correct) <- c("NSTI£¨**£©", "NNSTI£¨**£©")
# Fisher**
result_fisher <- fisher.test(datattt_correct)
result_fisher$p.value
# ***p*
if(result_fisher$p.value < 0.0001) {
  p_value <- "<0.0001"
} else {
  p_value <- round(result_fisher$p.value, 4)
}
p_value




# ****PDF*****
file_name <- "heatmapLAST.pdf"

# **PDF**£¬*****8.27x11.69**
pdf(file_name, width = 8.27, height = 3.44)

# ****
pheatmap(data, 
         scale = "row",  # *******
         cluster_rows = TRUE,  # ******
         cluster_cols = TRUE,  # ******
         treeheight_row = 10,  # ******£¨**£©
         treeheight_col = 10,  # ******£¨**£©
         cutree_cols = 2,  # *********
         clustering_distance_cols = dist_method,  # **********
         clustering_method = clust_method,  # *****
         color = colorRampPalette(c("navy", "white", "firebrick3"))(50),  # ******
         show_rownames = FALSE,  # ****
         show_colnames = TRUE,  #****
         fontsize_row = 8,  # ******
         fontsize_col = 8,  # ******
         annotation_col = annotation_col,  # *******
         main = paste("Clustering heatmap of 87 potential candidate biomarkers", 
                      "-X-squared's p-value:", p_value),  # **p****
         fontsize = 8,# ********
         border_color = "NA"  # ****£º*********£¨*** NA ****£©
)  

# **PDF**
dev.off()
