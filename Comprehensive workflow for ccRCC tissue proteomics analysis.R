############################################################
### Comprehensive workflow for ccRCC tissue proteomics analysis
### Including data cleaning, QC, PCA, DEG analysis, GSEA, volcano plots, heatmaps
############################################################

### Load required packages
library(tidyverse)
library(magrittr)
library(matrixStats)
library(stringr)
library(ggpubr)
library(ggplot2)
library(ggrepel)
library(ComplexHeatmap)
library(circlize)
library(gplots)
library(clusterProfiler)
library(ReactomePA)
library(org.Hs.eg.db)

############################################################
### Step 1. Import and clean raw proteinGroups data
############################################################

# Filter out contaminants and reverse hits
proteinGroups_clean = proteinGroups %>% 
  filter(Potential.contaminant != "+") %>% 
  filter(Reverse != "+")   # ~9398 proteins remain

# Keep proteins with at least one unique peptide
proteinGroups_clean = proteinGroups_clean %>% 
  filter(Unique.peptides >= 1)   # ~9381 proteins

# Extract UniProt ID from fasta headers and add as a new column
proteinGroups_clean = data.frame(
  uniprot = as.character(str_match(proteinGroups_clean$Fasta.headers,"sp[|](.*?)[|]")[,2]),
  proteinGroups_clean,
  stringsAsFactors = FALSE
)

# Check duplicated UniProt IDs
which(duplicated(proteinGroups_clean$uniprot))  # should return empty

############################################################
### Step 2. Extract iBAQ values and protein numbers
############################################################

IBAQ = data.frame(
  row.names = proteinGroups_clean$uniprot,
  proteinGroups_clean[,substr(colnames(proteinGroups_clean),1,5)=="iBAQ."]
)

# Calculate number of quantified proteins per sample
Pro_numbers = data.frame(
  id = colnames(IBAQ),
  condition = ifelse(substr(colnames(IBAQ),1,1) == "N", "Normal", "Tumor"),
  numbers = colSums2(as.matrix(IBAQ) > 0)
) %>%
  mutate(patient_id = str_sub(.$id,-3,-1)) %>% 
  select(-id)

# Wide format for paired tumor/normal comparison
pro_numbers_wide = Pro_numbers %>% spread(key = condition,value = numbers)

# Summary statistics
mean(Pro_numbers$numbers[Pro_numbers$condition == "Normal"])
mean(Pro_numbers$numbers[Pro_numbers$condition == "Tumor"])

# Wilcoxon test between tumor and normal
wilcox.test(numbers~condition, data = Pro_numbers)

# Plot paired tumor vs normal protein numbers
ggplot() +
  geom_segment(data = pro_numbers_wide[!is.na(pro_numbers_wide$Normal),], 
               aes(x    = patient_id, xend = patient_id, 
                   y    = Normal, yend = Tumor),
               size = 0.6, colour = '#4a4444') +
  geom_point(data = Pro_numbers,
             aes(x = patient_id, y = numbers, colour = condition),
             size = 2) +
  ylim(4800,7500)+
  geom_smooth(data = Pro_numbers,
              aes(x = patient_id, y = numbers, group = condition, 
                  color = condition, fill = condition), alpha = 0.2) +
  labs(x = NULL, y = NULL) +
  scale_colour_manual(values = c('#1082CD', '#ff2332')) +
  scale_fill_manual(values = c('#1082CD', '#ff2332'))+
  theme_bw() +
  theme(legend.position = c(0.45, 0.15),
        legend.title = element_blank(),
        legend.box.background = element_rect(colour = 'black'),
        axis.ticks = element_line(colour = '#E6E6E6'))

############################################################
### Step 3. Log2 iBAQ density distribution (QC)
############################################################

IBAQ %>% 
  gather(sample_id, expr) %>% 
  filter(!is.na(expr)) %>% 
  mutate(log2expr = log2(expr)) %>% 
  mutate(condition = substr(sample_id,1,1)) %>%
  ggplot(aes(x = log2expr, group = sample_id, color = condition)) + 
  geom_density()+
  scale_colour_manual(values = c('#1082CD', '#ff2332'))+
  theme_classic()+
  theme(panel.background = element_rect(fill="transparent",colour = NA),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        plot.background = element_rect(fill="transparent",colour = NA))

############################################################
### Step 4. PCA analysis
############################################################

IBAQ_log2 = log2(IBAQ + 1)
IBAQ_log2 = IBAQ_log2[rowSums(IBAQ_log2 > 0) > ncol(IBAQ_log2)/2, ]  # filter proteins

pca_res = prcomp(t(IBAQ_log2), scale. = TRUE)

# Build condition labels
condition_labels = ifelse(substr(colnames(IBAQ_log2),1,1) == "N","Normal","Tumor")

# PCA plot
autoplot(pca_res, data = data.frame(condition = condition_labels),
         colour = 'condition') +
  scale_colour_manual(values = c('#1082CD', '#ff2332')) +
  theme_minimal()

############################################################
### Step 5. Differential expression (Tumor vs Normal)
### (example: using limma or t-test, here assume Tumor_vs_Normal_result is generated)
############################################################

# Tumor_vs_Normal_result should contain logFC, adj.P.Val, sig, symbol, etc.
# Add symbol & entrezID mapping
Tumor_vs_Normal_result$symbol = idtrans$hgnc_symbol[match(rownames(Tumor_vs_Normal_result),
                                                         idtrans$uniprotswissprot)]
Tumor_vs_Normal_result$entrezid = idtrans$entrezgene_id[match(rownames(Tumor_vs_Normal_result),
                                                             idtrans$uniprotswissprot)]

############################################################
### Step 6. Prepare data for GSEA
############################################################

IBAQ_fill = IBAQ_fill[,sort(colnames(IBAQ_fill))]

IBAQ_fill %>% 
  rownames_to_column("uniprot") %>% 
  mutate(symbol = idtrans$hgnc_symbol[match(uniprot, idtrans$uniprotswissprot)]) %>%
  relocate("uniprot") %>%
  relocate("symbol") %>%
  write.table("ibaq_noNor_fill.txt",quote = F,row.names = F,sep = "\t")

write.table(t(data.frame(groups = ifelse(substr(colnames(IBAQ_fill),1,1) == "T",1,0))),
            "groups.txt", col.names = F,row.names = F,quote = F,sep = "\t")

############################################################
### Step 7. Volcano plot
############################################################

ggplot(Tumor_vs_Normal_result, aes(logFC, -log10(adj.P.Val)))+
  geom_point(aes(col=sig),size=0.8)+
  geom_vline(xintercept=c(-log2(2),log2(2)),linetype = "dashed")+
  geom_hline(yintercept=-log10(0.01),linetype = "dashed")+
  scale_color_manual(values =c('#1082CD',"#aaaaaa", '#ff2332'))+
  theme_bw()+
  theme(panel.background = element_rect(fill="transparent",colour = NA),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        plot.background = element_rect(fill="transparent",colour = NA))+
  labs(title = "Tumor VS normal")+
  theme(legend.position = "none")+
  geom_text_repel(data= Tumor_vs_Normal_result %>% top_n(20,-log10(adj.P.Val)) , 
                  aes(label= symbol),
                  box.padding = 0.5)

############################################################
### Step 8. Heatmap of significant proteins
############################################################

col_fun = colorRamp2(breaks = seq(-1.5,1.5,by=0.1), 
                     colors = colorRampPalette(c("#4c44ef","white","#ef444c"))(31))

Heatmap(t(scale(t(log2(IBAQ_fill[rownames(Tumor_vs_Normal_result)[Tumor_vs_Normal_result$symbol != "not_sig"],])))),
        cluster_columns = T, cluster_rows = T,
        show_row_names = F,show_column_names = F,col = col_fun,
        column_split = group_list,show_row_dend = F,show_column_dend = F,
        top_annotation = HeatmapAnnotation(sample = ifelse(substr(colnames(IBAQ_fill),1,1)=="N","Normal","Tumor"),
                                           col = list(sample = c("Normal" = "#0003ce", 
                                                                 "Tumor" = "#ce0300"))))

# Heatmap of specific upregulated protein list
ibaq_fill_symbol_1 = as.data.frame(IBAQ_fill) %>% 
  rownames_to_column("uniprot") %>%
  mutate(symbol = idtrans$hgnc_symbol[match(uniprot, idtrans$uniprotswissprot)]) %>%
  filter(symbol %in% PL_upr_in_ccRCC_t$Pro) %>%
  select(- uniprot) %>% 
  column_to_rownames("symbol")

Heatmap(t(scale(t(log2(ibaq_fill_symbol_1)))),
        cluster_columns = T, cluster_rows = T,
        show_row_names = T,show_column_names = F,col = col_fun,
        column_split = group_list,show_row_dend = F,show_column_dend = F,
        top_annotation = HeatmapAnnotation(sample = ifelse(substr(colnames(IBAQ_fill),1,1)=="N","Normal","Tumor"),
                                           col = list(sample = c("Normal" = "#0003ce", 
                                                                 "Tumor" = "#ce0300"))))

############################################################
### Step 9. GSEA / enrichment analysis
############################################################

sig_genes_list = list(
  down = Tumor_vs_Normal_result$entrezid[which(Tumor_vs_Normal_result$sig=="down")],
  up   = Tumor_vs_Normal_result$entrezid[which(Tumor_vs_Normal_result$sig=="up")]
)

# Example enrichment (Reactome / KEGG / GO)
enrich_up = enrichPathway(gene = sig_genes_list$up, organism = "human", readable = TRUE)
enrich_down = enrichPathway(gene = sig_genes_list$down, organism = "human", readable = TRUE)

############################################################
### End of pipeline
############################################################
