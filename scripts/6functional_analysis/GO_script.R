#**KEGG***
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
# GO**** - ****£¨BP**£©
ego_down <- enrichGO(gene = down_genes,
                     OrgDb = org.Hs.eg.db,
                     keyType = "ENTREZID",
                     ont = "BP",
                     pvalueCutoff = 0.05,
                     qvalueCutoff = 1,
                     readable = TRUE)

# ****GO**£¨*******£©
ego_down_simplified <- clusterProfiler::simplify(
  ego_down,
  cutoff = 0.7,
  by = "p.adjust",
  select_fun = min
)

# ***********£¨**25*£©
ego_df <- as.data.frame(ego_down_simplified) %>% 
  arrange(pvalue) %>%  # *p***
  head(25) %>%        # **25*
  mutate(Direction = "Downregulated",
         # **str_wrap******£¨*45****£©
         WrappedDescription = stringr::str_wrap(Description, width = 45))

# **GO**
write.csv(ego_df, "enrichGO_BP_simplified_top25.csv", quote = F)

# **GO***
output_file_go <- "GO-BP-0.7.pdf"
pdf(output_file_go, width = 8.27, height = 7.56)  # ***A4*********

# **WrappedDescription*******
ggplot(ego_df, 
       aes(x = reorder(WrappedDescription, -pvalue),  # **-pvalue********
           y = -log10(pvalue), 
           size = Count, 
           color = pvalue)) +
  geom_point(alpha = 0.7) +
  coord_flip() +
  labs(title = "GO Biological Processes Enrichment Analysis",
       x = "Biological Process",  # **x***
       y = "-log10(P-value)") +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    plot.title = element_text(hjust = 0.5, size = 14),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    axis.text.y = element_text(size = 10)) +  # ****y*****
  scale_color_gradientn(
    colors = c("red", "blue", "green"),
    values = scales::rescale(c(0, 0.05, 0.1)),
    name = "P-value"
  ) +
  scale_size_continuous(range = c(3, 8))  # ********

dev.off()

cat("The GO BP bubble plot with wrapped labels has been saved as", output_file_go, "\n")
