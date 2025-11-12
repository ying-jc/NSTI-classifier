#
setwd("E:/diff_analysis")
library(DESeq2)
library(edgeR)
library(limma)
library(pheatmap)
library(ggplot2)
# 
count_data <- read.csv("data1.csv", row.names = 1)
# 
sample_info <- data.frame(
  row.names = colnames(count_data),
  condition = c(rep("NSTI", 47), rep("NNSTI", 35))
)
# 
sample_info$condition <- factor(sample_info$condition, levels = c("NNSTI", "NSTI"))


#--------------------------------------
# 
dds <- DESeqDataSetFromMatrix(countData = count_data, 
                              colData = sample_info, 
                              design = ~ condition)
# 
dds <- DESeq(dds)
res_deseq2 <- results(dds, alpha = 0.05)
# 
deseq2_genes <- res_deseq2[abs(res_deseq2$log2FoldChange) > log2(2) & res_deseq2$pvalue < 0.05, ]
# 
deseq2_up <- rownames(deseq2_genes[deseq2_genes$log2FoldChange > log2(2), ])
# 
deseq2_down <- rownames(deseq2_genes[deseq2_genes$log2FoldChange < -log2(2), ])



#-------------------------------------------
# 
sample_info$condition <- factor(sample_info$condition, levels = c("NNSTI", "NSTI"))
group <- factor(c(rep("NSTI", 47), rep("NNSTI", 35)))
# 
group <- factor(c(rep("NSTI", 47), rep("NNSTI", 35)), levels = c("NNSTI", "NSTI"))
y <- DGEList(counts = count_data, group = group)
# 
y <- calcNormFactors(y)
y <- estimateDisp(y)
fit <- glmFit(y)
lrt <- glmLRT(fit)
# 
res_edger <- topTags(lrt, n = nrow(count_data))$table
# 
edger_genes <- res_edger[abs(res_edger$logFC) > log2(2) & res_edger$PValue < 0.05, ]
edger_up <- rownames(edger_genes[res_edger$logFC > log2(2), ])
edger_down <- rownames(edger_genes[res_edger$logFC < -log2(2), ])


# 
common_genes <- intersect(rownames(deseq2_genes), rownames(edger_genes))
common_up <- intersect(deseq2_up, edger_up)
common_down <- intersect(deseq2_down, edger_down)


# 
common_genes_res <- count_data[common_genes, ]
write.csv(common_genes_res, "common_diff_genes2.csv")
write.csv(deseq2_up, "deseq2_up.csv")
write.csv(deseq2_down, "deseq2_down.csv")
write.csv(edger_up, "edger_up.csv")
write.csv(edger_genes, "edger_genes.csv")
