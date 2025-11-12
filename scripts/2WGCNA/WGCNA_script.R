# library(DESeq2)
library(tidyverse)
library(WGCNA)
library(patchwork)
library(gplots)
library(openxlsx)
options(max.print = 50)
enableWGCNAThreads(nThreads = round(0.3*parallel::detectCores()) ) 
cor <- WGCNA::cor


#
#-------------------------------------------------------------------------------

#
exp_data <- read.csv("./vst_log_data1.csv",row.names = 1)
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
out_path <- "./WGCNA_result/"

#
method = NULL                 

# 
sampletree_cut_height <- NULL      

# 
filter_gene_method = "mad"      
keep_gene_num = 0.3            


#
cor_type = "pearson"
net_type = "unsigned"        # signed unsigned
TOM_type = "unsigned"        
max_blockSize = nrow(data)+1
mergeCutHeight = 0.25      

#
GS_threshold = 0.2
MM_threshold = 0.8


dir.create(paste0(out_path,"/plot/"),recursive = T)

#-------------------------------------------------------------------------------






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
#-------------------------------------------------------------------------------





# 
#-------------------------------------------------------------------------------


if (keep_gene_num > 1) {
  
  data <- data %>% mutate(mad = pmap_dbl(data,~ mad(c(...)))) %>%    
    arrange(desc(mad)) %>%                                           
    .[1:keep_gene_num,] %>%                                                                             
    dplyr::select(-(mad))                                            
  dim(data)
}else{
  data <- data %>% mutate(mad = pmap_dbl(data,~ mad(c(...)))) %>%    
    arrange(desc(mad)) %>%                                           
    .[1:round(nrow(data)*keep_gene_num),] %>%                        
    dplyr::select(-(mad))
  dim(data)
}




# 
#-------------------------------------------------------------------------------


# 
#-------------------------------------------------------------------------------
# 
data <- as.data.frame(t(data))
dim(data)
#-------------------------------------------------------------------------------


# 
#-------------------------------------------------------------------------------

gsg = goodSamplesGenes(data,verbose = 3)
gsg


if (!gsg$allOK){
  
  
  if (sum(!gsg$goodGenes)>0)
    printFlush(paste("Removing genes:",
                     paste(names(data)[!gsg$goodGenes], collapse = ",")));
  if (sum(!gsg$goodSamples)>0)
    printFlush(paste("Removing samples:",
                     paste(rownames(data)[!gsg$goodSamples], collapse = ",")));
  
  
  #
  data <-  data[gsg$goodSamples, gsg$goodGenes]
  trait <- trait[gsg$goodSamples,,drop = F]
}
#-------------------------------------------------------------------------------


# 
#-------------------------------------------------------------------------------
sampleTree <- hclust(dist(data),method = "average") 
traitColors = numbers2colors(trait, signed = FALSE)
colnames(traitColors) <- colnames(trait)


pdf(paste0(out_path,"/plot/Sample_dendrogram_and_trait_heatmap.pdf"),width = 9,height = 6)
plotDendroAndColors(sampleTree, traitColors,
                    groupLabels = colnames(trait), 
                    main = "Sample dendrogram and trait heatmap") 

dev.off()
#-------------------------------------------------------------------------------


# 
#-------------------------------------------------------------------------------
if (!is.null(sampletree_cut_height)) {
  
  cutHeight = sampletree_cut_height

  abHeight = cutHeight 
  pdf(paste0(out_path,"/plot/Sample_dendrogram_and_trait_heatmap_add_line.pdf"),width = 9,height = 6)
  plotDendroAndColors(sampleTree, traitColors,
                    groupLabels = colnames(trait), abHeight = abHeight,
                    main = "Sample dendrogram and trait heatmap")

  dev.off()

	
  # 
  sampleTree <- hclust(dist(data),method = "average") 
  
  clust = cutreeStatic(sampleTree, cutHeight = cutHeight,minSize = 10)
  print(table(clust))
  
  
  #
  keepSamples = (clust==1)
  data = data[keepSamples,]
  trait <- trait[keepSamples,,drop = F]
  
  nGenes = ncol(data)
  nSamples = nrow(data)
  
  
  sampleTree <- hclust(dist(data),method = "average") 
  traitColors = numbers2colors(trait, signed = FALSE); 
  
  pdf(paste0(out_path,"/plot/Sample_dendrogram_and_trait_heatmap_remove_outline_sample.pdf"),width = 9,height = 6)
  plotDendroAndColors(sampleTree, traitColors, 
                      groupLabels = colnames(trait), 
                      main = "Sample dendrogram and trait heatmap") 
  dev.off()
  
}
#-------------------------------------------------------------------------------




#
#-------------------------------------------------------------------------------
powers = c(1:30)
sft <- pickSoftThreshold(blockSize = max_blockSize,data, powerVector = powers, verbose = 3,networkType =net_type) 
sft
write.csv(sft,file = paste0(out_path,"/sft.csv"))

 

power <- sft$powerEstimate 
power



nSamples = nrow(data)
type = net_type
if (is.na(power)){
  power = ifelse(nSamples<20, ifelse(type == "unsigned", 9, 18),
                 ifelse(nSamples<30, ifelse(type == "unsigned", 8, 16),
                        ifelse(nSamples<40, ifelse(type == "unsigned", 7, 14),
                               ifelse(type == "unsigned", 6, 12))
                 )
  )
}

power
#-------------------------------------------------------------------------------


# 
#-------------------------------------------------------------------------------
pdf(paste0(out_path,"/plot/power_R2_Connectivity_relation.pdf"),width = 9,height = 6)
par(mfrow = c(1,2));
cex1 = 0.8;
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     xlab="Soft Threshold (power)",ylab="Scale Free Topology Model Fit,signed R^2",type="n",
     main = paste("Scale independence"))
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3])*sft$fitIndices[,2],
     labels=powers,cex=cex1,col="red")

abline(h=0.85,col="red")

plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab="Soft Threshold (power)",ylab="Mean Connectivity", type="n",
     main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels=powers, cex=cex1,col="red")
dev.off()
#-------------------------------------------------------------------------------


#
#-------------------------------------------------------------------------------
net = blockwiseModules(data, 
                       power = power,
                       maxBlockSize = max_blockSize,                              
                       networkType = net_type,                             
                       TOMType = TOM_type,                                 
                       minModuleSize =30,                                  
                       reassignThreshold = 0, 
                       mergeCutHeight = mergeCutHeight,                   
                       numericLabels = TRUE, 
                       pamRespectsDendro = FALSE,
                       saveTOMs = TRUE,
                       saveTOMFileBase = paste0(out_path,"/TOM"),          
                       verbose = 3)

#-------------------------------------------------------------------------------




#-------------------------------------------------------------------------------
print(table(net$colors))
moduleColors <- labels2colors(net$colors)
table(moduleColors) %>% as_tibble() %>% 
  arrange(desc(n)) %>% 
  set_names(c("module","gene_count") ) %>% 
  write.csv(file = paste0(out_path,"/module_gene_count.csv"),row.names = F)
#-------------------------------------------------------------------------------




#-------------------------------------------------------------------------------
MEs0 = moduleEigengenes(data, moduleColors)$eigengenes          
MEs = orderMEs(MEs0)                             
head(MEs)
#-------------------------------------------------------------------------------




#-------------------------------------------------------------------------------
pdf(file = paste0(out_path,"/plot/plotDendroAndColors.pdf"),width =9,height = 6)
plotDendroAndColors(net$dendrograms[[1]], moduleColors[net$blockGenes[[1]]],"Module colors",
                    dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05)
dev.off()
#-------------------------------------------------------------------------------





#-------------------------------------------------------------------------------

#
moduleTraitCor = cor(MEs,trait, use = "p")           
nSamples = nrow(data)
nGenes = ncol(data)

#
moduleTraitPvalue = corPvalueStudent(moduleTraitCor, nSamples)   ##


moduleTraitCor_Pvalue <- cbind(moduleTraitCor,moduleTraitPvalue)
colnames(moduleTraitCor_Pvalue) <- c(paste0(colnames(moduleTraitCor),"_Cor"),paste0(colnames(moduleTraitCor),"_Pvalue"))
head(moduleTraitCor_Pvalue)
write.csv(moduleTraitCor_Pvalue,file = paste0(out_path,"/moduleTraitCor_Pvalue.csv"),row.names = T)

# 
textMatrix = paste(signif(moduleTraitCor, 2), "\n(",
                   signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) = dim(moduleTraitCor)

pdf(file = paste0(out_path,"/plot/Module-trait_relationships.pdf"),width =9,height = 6)

mar = c(8,8,4,3)
par(mar = mar)      ## 
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = colnames(trait),
               yLabels = names(MEs),
               ySymbols = names(MEs),
               colorLabels = FALSE,yLabelsPosition = "left",
               colors = blueWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.8,
               #textAdj = c(0.5, 0.5),
               font.lab.x = 0.8,
               font.lab.y = 0.8,
               zlim = c(-1,1),
               main = paste("Module-trait relationships"))
dev.off()

#-------------------------------------------------------------------------------


# 
#-------------------------------------------------------------------------------
total_mod <- rownames(moduleTraitPvalue)

significent_mod <- total_mod[rowSums(moduleTraitPvalue < 0.05) >= 1]      
significent_mod <- significent_mod[significent_mod != "MEgrey"]    #
significent_mod<- substr(significent_mod,3,20)
significent_mod
#-------------------------------------------------------------------------------


# 
#-------------------------------------------------------------------------------
dir.create(paste0(out_path,"/significent_module_genes/txt"),recursive = T)

list_module_gene <- list()                 #
i = 1
for (i in 1:length(significent_mod)) {
  
  
  module = significent_mod[i]                                                       
  moduleGenes = moduleColors == module
  Genes <- colnames(data)[moduleGenes]
  
  list_module_gene[[module]] <- Genes
  
  write.table(x = Genes,file = paste0(out_path,"/significent_module_genes/txt/",module,"_genes.txt"),
              quote = F,row.names = F,col.names = F)
  
}
#-------------------------------------------------------------------------------




# 
#-------------------------------------------------------------------------------
dir.create(paste0(out_path,"/plot/MEs_heatmap_plot"),recursive = T)
for (col in colnames(MEs)) {
  
  ME=MEs[,col]
  ME_color <- str_remove_all(col,pattern = "ME")
  
  ## heatmap data
  h <- t(scale(data[,moduleColors == ME_color]))
  head(h)
  x = reshape2::melt(data = h,id.var = rownames(h))
  
  ## barplot data
  b <- data.frame(Sample = factor(rownames(data),levels = rownames(data)) ,
                  Eigengene = ME)
  
  p1 <- ggplot(x, aes(Var2, Var1)) +
    geom_tile(aes(fill = value),colour = alpha("white",0)) +
    scale_fill_gradient2(low = "skyblue",mid = "white",high = "red")+
    theme_classic()+
    theme(legend.position = "none",
          axis.title = element_blank(),
          axis.text.y = element_blank(),
          axis.text.x = element_text(angle = 90,vjust = 0.5,size = 10),
          axis.line.y = element_blank(),
          axis.ticks.y = element_blank(),
          axis.line.x = element_blank())
  
  ## barplot
  p2 <- ggplot(b,mapping  = aes(x = Sample,y = Eigengene)) + geom_bar(stat='identity',fill = ME_color)+
    theme_classic()+
    theme(axis.title = element_blank(),
          axis.line = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank())
  p3 <-  p1/p2
  
  
  pdf(paste0(out_path,"/plot/MEs_heatmap_plot/",col,".pdf"),width = 9,height = 6)
  print(p3)
  dev.off()
}
#-------------------------------------------------------------------------------




#
#-------------------------------------------------------------------------------

nSamples <- nrow(data)
tmp_MEs <- MEs %>% set_names(str_remove_all(colnames(.),"ME"))

geneModuleMembership = as.data.frame(cor(data, tmp_MEs, use = "p")) %>% 
  rename_with(~paste0("MM.",.))

geneModuleMembership[1:4,1:4]

geneModuleMembership_Pvalue = as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nSamples)) %>% 
  rename_with(~paste0("p.",.))


MM_table <- cbind(geneModuleMembership,geneModuleMembership_Pvalue) %>% mutate(module = moduleColors,.before = 1)
head(MM_table)
write.csv(MM_table,file = paste0(out_path,"/MM_pMM_table.csv"),row.names = T)
#-------------------------------------------------------------------------------



#
#-------------------------------------------------------------------------------
dir.create(paste0(out_path,"./GS_table"))
dir.create(paste0(out_path,"/plot/GS_MM_plot"))
dir.create(paste0(out_path,"/plot/GS_MM_plot/plot_data"),recursive = T)

trait_col = colnames(trait)[1]
for (trait_col in colnames(trait)) {
  
  nSamples <- nrow(data)
  trait_select <- trait[,trait_col,drop = F]
  
  #
  geneTraitSignificance = as.data.frame(cor(data, trait_select, use = "p")) %>% 
    set_names(paste("GS.", trait_col , sep=""))
  
  geneTraitSignificance[1:10,1,drop = F]
  
  geneTraitSignificance_pvalue = as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nSamples)) %>% 
    set_names(paste("p.GS.", trait_col, sep=""))
  
  GS_table <- bind_cols(geneTraitSignificance,geneTraitSignificance_pvalue)
  write.csv(GS_table,file = paste0(out_path,"/GS_table/","gene_",trait_col,"_GS.csv"),row.names = T)
  
  for ( module in significent_mod ) {
    
    #  module = "brown"
    
    moduleGenes = moduleColors==module
    if (moduleTraitPvalue[rownames(moduleTraitPvalue) == paste0("ME",module),trait_col ] > 0.05 ) {
      next
    }
    
    
    # 
    gs_mm_plot_data <- bind_cols(geneModuleMembership[,paste0("MM.",module),drop = F],geneTraitSignificance) %>% 
      mutate_all(.funs = ~abs(.)) %>% 
      # modify_if(is.numeric,abs) %>% 
      filter(moduleGenes) %>% 
      arrange(desc(.data[[paste0("MM.",module)]]),desc(.data[[colnames(geneTraitSignificance)]]) )
    
    
    write.csv(gs_mm_plot_data,file = paste0(out_path,"/plot/GS_MM_plot/plot_data/",
                                            module,"_",trait_col,".csv"),row.names = T)
    
    
    
    pdf(file = paste0(out_path,"/plot/GS_MM_plot/cor_",paste0(module,"_",trait_col,".pdf")),width = 9,height = 6)
    verboseScatterplot(abs(geneModuleMembership[moduleGenes,paste0("MM.",module)]),         
                       abs(geneTraitSignificance[moduleGenes, 1]),
                       xlab = paste("Module Membership in", module, "module"),
                       ylab = "Gene significance",
                       main = paste("Module membership vs. gene significance\n"),
                       cex.main = 1.2, cex.lab = 1.2, cex.axis = 1.2, col = module) 
    
    dev.off()
    
  }

}
#-------------------------------------------------------------------------------


# 
#-------------------------------------------------------------------------------
MM_table <- read.csv(paste0(out_path,"/MM_pMM_table.csv"),row.names = 1)
GS_file <- list.files( paste0(out_path,"/GS_table"),full.names = T )
GS_table_all <- map_dfc(GS_file,read.csv,row.names = 1)

dim(MM_table)
dim(GS_table_all)
merge_GS_MM_table <- bind_cols(MM_table,GS_table_all)
write.csv(merge_GS_MM_table,file = paste0(out_path,"/merge_GS_MM_table.csv"))
#-------------------------------------------------------------------------------



#
#-------------------------------------------------------------------------------
# 
load(net$TOMFiles)
TOM <- as.matrix(TOM)
TOM[1:6,1:6]


# 
geneTree = net$dendrograms[[1]]
moduleColors = labels2colors(net$colors)

#
dissTOM = 1 - TOM
plotTOM = dissTOM ^ 7
diag(plotTOM) = NA



nselect = 800
set.seed(10)
nGenes <- ncol(data)
select <- sample(nGenes,size = nselect)
selectTOM <- dissTOM[select,select]
selectTOM[1:4,1:4]
dim(selectTOM)

#
select_tree <- hclust(as.dist(selectTOM),method = "average")
selectColors <- moduleColors[select]
selectColors %>%head()

plot_select_TOM = selectTOM ^ 7
diag(plot_select_TOM) <- NA


pdf(file = paste0(out_path,"/plot/Network_heatmap_plot_selected_genes.pdf"),width = 9)
TOMplot(plot_select_TOM,select_tree,selectColors,main = paste0("Network heatmap plot select ",nselect," genes" ),col=gplots::colorpanel(250,'red',"orange",'lemonchiffon'))
dev.off()

# png(file = paste0(out_path,"/plot/Network_heatmap_plot_selected_genes.png"),width = 900,height = 900)
# TOMplot(plotTOM,geneTree,moduleColors,main = paste0("Network heatmap plot"),col=gplots::colorpanel(250,'red',"orange",'lemonchiffon'))
# dev.off()


#-------------------------------------------------------------------------------



#
#-------------------------------------------------------------------------------
MEs_col <- net$MEs
colnames(MEs_col) <- paste0("ME", labels2colors(
  as.numeric(str_replace_all(colnames(MEs_col),"ME",""))))
MEs_col <- orderMEs(MEs_col)
head(MEs_col)

pdf(paste0(out_path,"/plot/Eigengene heatmap.pdf"),width = 9,height = 6)

plotEigengeneNetworks(MEs_col, "Eigengene adjacency heatmap",
                      marDendro = c(2,3,2,4),
                      marHeatmap = c(3,4,2,2), plotDendrograms = T, 
                      xLabelsAngle = 90)
dev.off()
#-------------------------------------------------------------------------------



#
#-------------------------------------------------------------------------------

#
adj_matrix = adjacency(datExpr= data, power = power,type = net_type)
adj_matrix[1:3,1:3]



dir.create(paste0(out_path,"/intramodularconnectivity/"),recursive = T)
connect <- intramodularConnectivity(adj_matrix, colors = moduleColors)
connect[,"module"] <- moduleColors


connect[1:10,]
connect %>% 
  mutate(module  = moduleColors ) %>% 
  mutate(gene_id = rownames(.)) %>% 
  group_by(module) %>% 
  group_walk(~ write.csv(.x, file = paste0(out_path,"./intramodularconnectivity/",.y$module, "_connectivity.csv") ,row.names = F)  )

write.csv(connect,file = paste0(out_path,"intramodularconnectivity/all_intramodularconnectivity.csv"),row.names = T)
#-------------------------------------------------------------------------------



#-------------------------------------------------------------------------------

dir.create(paste0(out_path,"/Cytoscape/module_gene_to_Cytoscape"),recursive = T)
for (module in significent_mod) {
  
  genenames = colnames(data)
  
  inModule = (moduleColors == module)
  modgene = genenames[inModule]
  
  modTOM = TOM[inModule, inModule]
  dim(modTOM)
  
  dimnames(modTOM) = list(modgene, modgene)
  
  # Export the network into edge and node list files Cytoscape can read
  cyt = exportNetworkToCytoscape(modTOM,
                                 edgeFile = paste(out_path,"/Cytoscape/module_gene_to_Cytoscape/CytoscapeInput-edges-", paste(module, collapse="-"), ".txt", sep=""),
                                 # nodeFile = paste(out_path,"module_gene_to_Cytoscape/CytoscapeInput-nodes-", paste(module, collapse="-"), ".txt", sep=""),
                                 weighted = TRUE,
                                 threshold = 0.02,                          # 
                                 nodeNames = modgene,                               
                                 # nodeAttr = moduleColors[inModule]
                                 
  )
  
  
}
#-------------------------------------------------------------------------------



# 
#-------------------------------------------------------------------------------
#
# GS_threshold = 0.4
# MM_threshold = 0.8


dir.create(paste0(out_path,"hubgene_GS",GS_threshold,"_MM",MM_threshold,"/"))
dir.create(paste0(out_path,"hubgene_GS",GS_threshold,"_MM",MM_threshold,"/","txt"))
dir.create(paste0(out_path,"hubgene_GS",GS_threshold,"_MM",MM_threshold,"/","csv"))
dir.create(paste0(out_path,"hubgene_GS",GS_threshold,"_MM",MM_threshold,"/","plot"))


list_gs_mm_hubgene <- list()
#
for ( module in significent_mod ) {

  moduleGenes = moduleColors==module
  #
  for (trait_col in colnames(trait)) {
    #
    if (moduleTraitPvalue[rownames(moduleTraitPvalue) == paste0("ME",module),trait_col ] > 0.05 ) {
      next
    }


    nSamples <- nrow(data)
    trait_select <- trait[,trait_col,drop = F]

    geneTraitSignificance = as.data.frame(cor(data, trait_select, use = "p")) %>%
      set_names(paste("GS.", trait_col , sep=""))
    head(geneTraitSignificance)


    # index <- abs(geneModuleMembership[,paste0("MM",module)])>MM_threshold &
    #   abs(geneTraitSignificance[, 1])>GS_threshold &
    #   moduleGenes
    # hubgene <- colnames(data)[index]

    hubgene_gsmm <- bind_cols(geneModuleMembership[,paste0("MM.",module),drop = F],geneTraitSignificance) %>%
      # modify_if(is.numeric,abs) %>%
      mutate_all(~abs(.)) %>% 
      filter(moduleGenes) %>%
      filter(.data[[paste0("MM.",module)]]>MM_threshold,.data[[colnames(geneTraitSignificance)]] > GS_threshold) %>%
      arrange(desc(.data[[paste0("MM.",module)]]),desc(.data[[colnames(geneTraitSignificance)]]) )


    # hubgene_gsmm <-
    #   hubgene_gsmm %>% mutate(ensembl_gene_id = rownames(hubgene_gsmm)) %>% left_join(gene_anno) %>% column_to_rownames("ensembl_gene_id")
    #
    #


    write.csv(hubgene_gsmm,file = paste0(out_path,"hubgene_GS",GS_threshold,"_MM",MM_threshold,"/","csv/",module,"_",trait_col,".csv"),row.names = T)
    write.table(rownames(hubgene_gsmm),
                file = paste0(out_path,"hubgene_GS",GS_threshold,"_MM",MM_threshold,"/","txt/",module,"_",trait_col,".txt"),quote = F,row.names = F,col.names = F)


    list_name <- paste0(module,"_",trait_col)
    list_gs_mm_hubgene[[list_name]] <- rownames(hubgene_gsmm)



    pdf(file = paste0(out_path,"hubgene_GS",GS_threshold,"_MM",MM_threshold,"/","plot/",paste0(module,"_",trait_col,".pdf")),width = 9,height = 6)
    verboseScatterplot(abs(geneModuleMembership[moduleGenes,paste0("MM.",module)]),
                       abs(geneTraitSignificance[moduleGenes, 1]),
                       xlab = paste("Module Membership in", module, "module"),
                       ylab = "Gene significance",
                       main = paste("Module membership vs. gene significance\n"),
                       cex.main = 1.2, cex.lab = 1.2, cex.axis = 1.2, col = module)

    abline(v = MM_threshold, col = "red", lty = 2,lwd = 2)
    abline(h = GS_threshold, col = "red", lty = 2,lwd = 2)
    dev.off()

  }

}
#-------------------------------------------------------------------------------




rmarkdown::render('./wgcna_info_summary.qmd', output_file = paste0(out_path,"/WGCNA_info_summary") )
