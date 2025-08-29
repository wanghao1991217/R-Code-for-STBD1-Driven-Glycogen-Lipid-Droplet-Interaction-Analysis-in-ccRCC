##############################################
# Lipidomics Analysis
##############################################

library(tidyverse)
library(matrixStats)
library(ggpubr)
library(magrittr)
library(cowplot)
library(matrixTests)
library(xlsx)
library(ggrepel)
library(Rcpm)

##############################################
# 1. Integration of lipidomics data
##############################################

lipidtomic_inte <- Lipidomics %>%
  select(c(5,6,18:30)) %>%
  mutate(name = paste0(Class, FattyAcid)) %>%
  relocate(name) %>%
  select(-c(2,3)) %>%
  group_by(name) %>%
  summarise_all(sum) %>%
  column_to_rownames("name")

lipidtomic_inte[is.na(lipidtomic_inte)] <- 0
matrixStats::colMeans2(as.matrix(lipidtomic_inte))

##############################################
# 2. PCA
##############################################

pca <- prcomp(t(log2(lipidomics_data_qpn_qc + 1)))
pcs <- data.frame(pca$x, condition = ifelse(substr(colnames(lipidomics_data_qpn_qc),1,3)=="si4","si4",
                                   ifelse(substr(colnames(lipidomics_data_qpn_qc),1,3)=="siN","siNC","QC")))  

percentage <- round(pca$sdev / sum(pca$sdev) * 100, 2)
percentage <- paste(colnames(pcs), "(", paste0(as.character(percentage), "%)"))

ggplot(pcs, aes(x=PC1, y=PC2, color=condition)) +
  geom_point() +
  xlab(percentage[1]) + ylab(percentage[2]) +
  stat_ellipse(level = 0.90, show.legend = F, alpha = 0.5) +
  theme_classic() +
  scale_color_manual(values = c('#1082CD', '#ff2332',"green")) +
  geom_label_repel(aes(label = rownames(pcs)), size = 5, segment.size = 1)

##############################################
# 3. Normalization
##############################################

# Mean normalization
lipidomics_data_Nor <- t(t(lipidtomic_inte) / (colMeans2(as.matrix(lipidtomic_inte), na.rm = T) / 487.7762))

# Probabilistic Quotient Normalization (PQN)
lipidomics_data_t <- t(lipidtomic_inte)
lipidomics_data_qpn_qc <- pqn(lipidomics_data_t, n = "median", QC = c(11,12,13))
lipidomics_data_qpn_qc <- t(lipidomics_data_qpn_qc)
matrixStats::colMeans2(lipidomics_data_qpn_qc)

# Save results
merge.data.frame(lipidomics_data_qpn_qc, result, by="row.names") %>%
  write.xlsx(., "Lipidomics.xlsx", append = TRUE, sheetName = "diff_result_full")

write.xlsx(Lipidomics, "Lipidomics.xlsx")
write.xlsx(lipidomics_data_qpn_qc, "Lipidomics.xlsx", append = TRUE, sheetName = "PQN_nor")
write.xlsx(result, "Lipidomics.xlsx", append = TRUE, sheetName = "diff_result")

##############################################
# 4. Lipid class summary: MG, DG, TG and PE, PC, PG
##############################################

plot_class_box <- function(classes){
  as.data.frame(lipidomics_data_qpn_qc[,1:10]) %>%
    mutate(class = unlist(lapply(str_split(rownames(.), "[(]"), function(x){x[[1]]}))) %>%
    group_by(class) %>%
    summarise_all(sum) %>%
    `colnames<-`(gsub("-", "_", colnames(.))) %>%
    gather(-class, key="sample", value="expr") %>%
    filter(class %in% classes) %>%
    mutate(condition = ifelse(substr(sample,1,3)=="si4","si4","siNC")) %>%
    mutate(condition = factor(condition, levels = c("siNC","si4"))) %>%
    mutate(class = factor(class, levels = classes)) %>%
    ggplot(aes(x=class, y=log2(expr), colour=condition)) +
    geom_boxplot(linetype="solid", outlier.shape=NA) +
    geom_point(position=position_jitterdodge(jitter.width=0.2), size=0.8) +
    theme_classic(base_size=14) +
    scale_color_manual(values=c("#007efe","#6e04a9")) +
    theme(panel.background = element_rect(fill="transparent", colour=NA),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          plot.background = element_rect(fill="transparent", colour=NA)) +
    labs(x="", y="ng", title="") +
    stat_compare_means(method="t.test")
}

plot_class_box(c("MG","DG","TG"))
plot_class_box(c("PE","PC","PG"))

##############################################
# 5. Differential analysis by lipid class
##############################################

get_significant_lipids <- function(class_name){
  result %>%
    mutate(class = unlist(lapply(str_split(rownames(.), "[(]"), function(x){x[[1]]}))) %>%
    filter(class == class_name & pvalue < 0.05) %>%
    arrange(FC)
}

PCs <- get_significant_lipids("PC")
PEs <- get_significant_lipids("PE")
LPCs <- get_significant_lipids("LPC")

plot_lipid_bar <- function(lipid_class, fill_color){
  result %>%
    mutate(class = unlist(lapply(str_split(rownames(.), "[(]"), function(x){x[[1]]}))) %>%
    filter(class == lipid_class & pvalue < 0.05) %>%
    arrange(FC) %>%
    rownames_to_column("species") %>%
    mutate(species = factor(species, levels=species)) %>%
    ggplot(aes(species, log2(FC))) +
    geom_bar(stat="identity", fill=fill_color) +
    theme_classic() +
    theme(axis.text.x = element_text(angle=45, vjust=0.85, hjust=0.75))
}

plot_lipid_bar("DG", "#b28247")
plot_lipid_bar("MG", "#a48b78")

##############################################
# 6. Saturation analysis for PC, PE, PG, TG
##############################################

compute_DBE_group <- function(lipid_data, lipid_class, n_FA=2){
  lipid_df <- as.data.frame(lipid_data) %>%
    mutate(class = unlist(lapply(str_split(rownames(.), "[(]"), function(x){x[[1]]}))) %>%
    filter(class == lipid_class)
  
  # Extract FA and DBE
  if(n_FA == 2){
    lipid_df <- lipid_df %>%
      mutate(FA1 = ifelse(str_detect(rownames(.), "_"),
                          as.character(str_match(rownames(.), paste0(lipid_class,"[(](.*?)_"))[,2]),
                          as.character(str_match(rownames(.), paste0(lipid_class,"[(](.*?)[)]"))[,2]))) %>%
      mutate(FA2 = as.character(str_match(rownames(.), "_(.*?)[)]")[,2])) %>%
      mutate(DBE1 = as.numeric(str_sub(unlist(lapply(str_split(FA1, ":"), function(x){x[[2]]})),1,1)),
             DBE2 = as.numeric(str_match(FA2,"^\\d+:(\\d+)")[,2]))
  } else if(n_FA == 3){
    lipid_df <- lipid_df %>%
      mutate(FA1 = as.character(str_match(rownames(.), "TG[(](.*?)_")[,2]),
             FA2 = as.character(str_match(rownames(.), "_(.*?)_")[,2]),
             FA3 = as.character(str_match(rownames(.), "_(.*?)_(.*?)[)]")[,3])) %>%
      mutate(DBE1 = as.numeric(str_match(FA1,"^\\d+:(\\d+)")[,2]),
             DBE2 = as.numeric(str_match(FA2,"^\\d+:(\\d+)")[,2]),
             DBE3 = as.numeric(str_match(FA3,"^\\d+:(\\d+)")[,2])) %>%
      mutate(DBE2 = replace_na(DBE2,0), DBE3 = replace_na(DBE3,0))
  }
  
  lipid_df <- lipid_df %>%
    mutate_all(~replace(., is.na(.), 0)) %>%
    mutate(DBE = rowSums(select(., starts_with("DBE")))) %>%
    mutate(group = ifelse(DBE >= 6,"6+",DBE)) %>%
    select(c(1:10, ncol(.)-1)) %>%
    mutate(group = as.factor(group)) %>%
    group_by(group) %>%
    summarise_all(sum) %>%
    `colnames<-`(gsub("-", "_", colnames(.))) %>%
    gather(-group, key="sample", value="expr") %>%
    mutate(condition = ifelse(substr(sample,1,3)=="si4","si4","siNC"),
           condition = factor(condition, levels=c("siNC","si4"))) %>%
    ggplot(aes(x=group, y=log2(expr), colour=condition)) +
    geom_boxplot(linetype="solid", outlier.shape=NA) +
    geom_point(position=position_jitterdodge(jitter.width=0.2), size=0.8) +
    theme_classic(base_size=14) +
    scale_color_manual(values=c("#007efe","#6e04a9")) +
    labs(x="", y="log2 intensity", title=paste(lipid_class,"saturation")) +
    stat_compare_means(method="t.test", label="p.signif")
}

compute_DBE_group(lipidomics_data_qpn_qc, "PC", 2)
compute_DBE_group(lipidomics_data_qpn_qc, "PE", 2)
compute_DBE_group(lipidomics_data_qpn_qc, "PG", 2)
compute_DBE_group(lipidomics_data_qpn_qc, "TG", 3)

##############################################
# 7. Main lipid class comparison with Welch t-test
##############################################

all_class_compare <- as.data.frame(lipidomics_data_qpn_qc[,1:10]) %>%
  mutate(class  = unlist(lapply(str_split(rownames(.),"[(]"), function(x){x[[1]]}))) %>%
  group_by(class) %>%
  summarise_all(sum) %>%
  column_to_rownames("class") %$%
  matrixTests::row_t_welch(.[,1:5], .[,6:10]) %>%
  mutate(log2FC = log2(mean.x / mean.y)) %>%
  select(pvalue, log2FC) %>%
  arrange(pvalue) %>%
  filter(pvalue < 0.05) %>%
  rownames_to_column("class") %>%
  mutate(class = factor(class, level=class)) %>%
  ggplot(aes(class, log2FC, fill=pvalue)) +
  geom_bar(stat="identity") +
  theme_classic() +
  theme(axis.text.x = element_text(angle=45, hjust=1)) +
  geom_hline(yintercept=0)
