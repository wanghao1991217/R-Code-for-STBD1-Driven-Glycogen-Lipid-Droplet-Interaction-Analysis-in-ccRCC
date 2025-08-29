############################################################
# LD proximity proteomic data analysis pepline

############################################################

### Load required libraries
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(ggplot2)
library(reshape2)

############################################################
# Part 1: Data preprocessing & differential analysis
############################################################

# Load protein quantification data
# Expected format: rows = proteins, columns = samples
data_full <- read.csv("protein_data.csv", row.names = 1)

# Perform normalization (log2 + scaling)
data_norm <- log2(data_full[,1:14] + 1)

# Perform differential expression analysis (example: t-test / limma)
# Here "sig" is assumed to be already annotated in data_full
# sig = "sig" means significant proteins
DE_proteins <- data_full %>% filter(sig == "sig")

############################################################
# Part 2: PCA analysis
############################################################

# PCA on normalized data
pca_res <- prcomp(t(data_norm), scale. = TRUE)

# Extract explained variance
explained_var <- round(100 * pca_res$sdev^2 / sum(pca_res$sdev^2), 1)

# Plot PCA
autoplot(prcomp(t(data_norm)),
         data = data.frame(condition = factor(c(rep("RCC4_Bio",2),
                                                rep("RCC4_HIL",2),
                                                rep("RCC4_NES_Bio",6),
                                                rep("RCC4_HIL_Bio",4)))),
         colour = "condition") +
  labs(x = paste0("PC1 (", explained_var[1], "%)"),
       y = paste0("PC2 (", explained_var[2], "%)")) +
  theme_bw()

############################################################
# Part 3: Heatmap visualization
############################################################

# Heatmap input matrix: significant proteins only
mat <- t(scale(t(log2((data_full %>% filter(sig == "sig") %>%
                          select(c(1:14)))+1))))

# Sample group list (extracted from column names)
group_list <- str_sub(colnames(data_full[,1:14]), -100, -5)

# Define color mapping
col_fun <- colorRamp2(breaks = seq(-1.5,1.5,by=0.1),
                      colorRampPalette(c("#4c44ef","white","#ef444c"))(31))

# Extract protein symbols for annotation
NMs <- data.frame(data_full %>% filter(sig == "sig") %>% select("symbol")) %>%
  rownames_to_column("uniprot")

# Highlight selected LD-related proteins
LD_markers <- c("PLIN2","HILPDA","PNPLA2","PLIN3","ATG2B","RAB3GAP1",
                "LDAF1","ATG2A","PNPLA3","RNF213","BCAP31")
NMs$uniprot[which(!NMs$symbol %in% LD_markers)] <- ""
NMs$symbol[which(!NMs$symbol %in% LD_markers)] <- ""

# Row split by protein subcellular location (from external annotation table)
row_split <- data_full %>% filter(sig == "sig") %>% select(symbol) %>%
  mutate(loca = pl_pros_net_loca$location[match(symbol,pl_pros_net_loca$pros)]) %>%
  select(-symbol)

# Draw heatmap
Heatmap(mat,
        show_row_names = T,
        show_column_names = F,
        col = col_fun,
        column_split = factor(group_list, 
                              levels = c("iBAQ.bio","iBAQ.HIL","iBAQ.Nes.bio","iBAQ.HIL.bio")),
        show_row_dend = F,
        show_column_dend = F,
        cluster_row_slices = F,
        cluster_column_slices = F,
        row_labels = NMs$symbol) +
  Heatmap(row_split, name = "location", show_row_names = F,
          col = RColorBrewer::brewer.pal(10, name = "Paired"))

############################################################
# Part 4: STBD1 expression analysis
############################################################

# Boxplot for STBD1 (Uniprot ID = O95210)
data_full["O95210",1:14] %>%
  gather(., sample, expr) %>%
  mutate(log_expr = log2(expr+1)) %>%
  mutate(condition = rep(c("RCC4_Bio","RCC4_HIL","RCC4_HIL_Bio","RCC4_NES_Bio"),c(2,2,6,4))) %>%
  mutate(condition = factor(condition,levels = c("RCC4_Bio","RCC4_NES_Bio","RCC4_HIL","RCC4_HIL_Bio"))) %>%
  ggplot(aes(x=condition, y=expr, colour=condition)) +
  geom_boxplot(linetype="solid", outlier.shape=NA) +
  geom_point(position=position_jitterdodge(jitter.width=0.15), size=0.8) +
  theme_bw(base_size = 14) +
  scale_color_manual(values=c('#1082CD', "green",'purple',"#ff2332")) +
  theme(panel.background = element_rect(fill="transparent",colour=NA),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        plot.background = element_rect(fill="transparent",colour=NA),
        legend.position = "none") +
  labs(x="", y="Expression", title="STBD1")

############################################################
# Part 5: ProteinAtlas annotation
############################################################

# Intersect DE proteins with ProteinAtlas annotation
intersect(data_full$symbol[which(data_full$sig == "sig")], proaltas$`Gene name`)

PL_pros_proaltas <- data.frame(symbol = data_full$symbol[which(data_full$sig == "sig")]) %>%
  mutate(proaltas_mainl = proaltas$Mainlocation[match(symbol, proaltas$Genename)])

# Check localization categories
table(unlist(lapply(str_split(PL_pros_proaltas$proaltas_mainl,";"),function(x){x[[1]]})))
table(is.na(PL_pros_proaltas$proaltas_mainl))

############################################################
# Part 6: GO-BP network analysis
############################################################

# Define overlap ratio between GO terms
overlap_ratio <- function(x, y) {
  length(intersect(x, y))/length(unique(c(x,y)))
}

# Build overlap matrix
overlap_matrix <- matrix(NA, nrow = nrow(Go_bp_s), ncol = nrow(Go_bp_s))
for (i in seq_len(nrow(Go_bp_s) - 1)){
  for (j in (i+1):nrow(Go_bp_s)){
    overlap_matrix[i,j] <- overlap_ratio(unlist(str_split(Go_bp_s$Genes[[i]],",")[[1]]),
                                         unlist(str_split(Go_bp_s$Genes[[j]],",")[[1]]))
  }
}
colnames(overlap_matrix) <- rownames(overlap_matrix) <- Go_bp_s$Term

# Extract overlap edges
overlap <- melt(overlap_matrix) %>% filter(Var1 != Var2) %>%
  filter(!is.na(value)) %>%
  filter(value > 0.1)

# Replenish isolated nodes
overlap <- rbind(overlap, data.frame(Var1 = Go_bp_s$Term[-which(Go_bp_s$Term %in% overlap$Var1)],
                                     Var2 = NA, value = NA))

colnames(overlap) <- c("Node1","Node2","overlap_ratio")

# Match GO term information
overlap <- overlap %>% mutate(Count = Go_bp_s$Count[match(Node1, Go_bp_s$Term)],
                              PValue = Go_bp_s$PValue[match(Node1, Go_bp_s$Term)])
overlap[is.na(overlap)] <- " "

# Save network file for Cytoscape
write.table(overlap,"pl_pros_bp_s_network.txt",quote=F,row.names=F,sep="\t")

############################################################
# End of pipeline
############################################################
