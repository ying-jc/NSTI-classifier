#**KEGG***
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
# ****
deg <- read.csv("1.csv", as.is = T)
head(deg)
deg <- na.omit(deg)
# ID **
deg.id <- bitr(deg$Gene, 
               fromType = "ENSEMBL", 
               toType = "ENTREZID",  
               OrgDb = "org.Hs.eg.db")
idvec <- deg.id$ENTREZID
names(idvec) <- deg.id$ENSEMBL
deg$ENTREZID <- idvec[deg$Gene]
# *********
down_genes <- deg$ENTREZID[deg$result == "DOWN"]
# KEGG**** - ****
ekk_down <- enrichKEGG(gene = down_genes,
                       keyType = 'kegg',
                       organism = 'hsa',
                       pvalueCutoff = 1,
                       qvalueCutoff = 1,
                       pAdjustMethod = "BH")
# ***********
ekk_down <- as.data.frame(ekk_down)
# ************
ekk_down$Direction <- "Downregulated"
# ***********
ekk_combined <- ekk_down
# ********
write.csv(ekk_combined, "enrichKEGG_with_direction.csv", quote = F)
# ******
library(ggplot2)
library(dplyr)
# ** pvalue < 0.05 ***
filtered_results <- ekk_combined %>% filter(pvalue < 0.05)
# *****PDF
output_file <- "kegg_bubble_plot1.pdf"
pdf(output_file, width = 8.27, height = 7.56)

# *****£¨******£©
ggplot(filtered_results, aes(x = reorder(Description, -pvalue),  # **-pvalue******
                             y = -log10(pvalue), 
                             size = Count, 
                             color = pvalue)) +
  geom_point(alpha = 0.7) +
  coord_flip() +
  labs(title = "KEGG Pathway Enrichment Analysis",
       x = "Pathway",
       y = "-log10(P-value)") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),
        plot.title = element_text(hjust = 0.5, size = 14),
        axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12)) +
  scale_color_gradientn(colors = c("red", "green", "blue"), 
                        values = scales::rescale(c(0, 0.05, 0.1)), 
                        name = "P-value")

# ****
dev.off()
