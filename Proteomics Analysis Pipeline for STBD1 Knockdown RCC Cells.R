library(tidyverse)
library(magrittr)
library(ggrepel)
library(matrixTests)
library(ComplexHeatmap)
library(limma)
library(RColorBrewer)
library(diann)
library(matrixStats)
library(preprocessCore)
library(xlsx)

#Load  DIA-NN report

df <- diann_load("report.tsv")

###diann
protein.groups <- diann_maxlfq(df[df$Q.Value <= 0.01 & df$PG.Q.Value <= 0.01,], 
                               group.header="Protein.Group", id.header = "Precursor.Id", 
                               quantity.header = "Precursor.Normalised")
  
STBD1_DF = protein.groups[,substr(colnames(protein.groups),31,32) == "ST"] 
colnames(STBD1_DF) = c("siNC1","siNC2","siNC3","siSTBD1_1","siSTBD1_2","siSTBD1_3")



###remove rows with 6 missing value

table(rowSums2(is.na(DF_raw)))

DF_raw_filter = DF_raw[rowSums2(is.na(DF_raw[,1:3]))<=1 & rowSums2(is.na(DF_raw[,4:6]))<=1,] 


###duplicated uniprot id 

DF_raw_filterID = DF_raw_filter %>% mutate(uniprot = unlist(lapply(str_split(rownames(.),";"),function(x){x[[1]]}))) %>% 
  rownames_to_column("uniprot_raw") %>%
  arrange(uniprot,uniprot_raw) %>% filter(!duplicated(uniprot)) %>%
  column_to_rownames("uniprot") %>%
  dplyr::select(-uniprot_raw)

##match ID

write.table(data.frame(uniprot = rownames(DF_raw_filterID)),"id_uniprot.txt",quote = F,row.names = F,sep = "\t")


###PCA
PCA = prcomp(t(as.data.frame(DF_imputation) %>% 
  mutate_all(~replace(., is.na(.), 0)) %>%
  mutate_if(.,is.numeric,log2) %>%
  mutate_all(~replace(., is.infinite(.), 0))))

percentage<-round(PCA$sdev / sum(PCA$sdev) *100,2)[1:2]
percentage<-paste(c("PC1","PC2"),"(", paste(as.character(percentage),"%",")", sep=""))
  
data.frame(PCA$x) %>%
  dplyr::select(1:2) %>%
  mutate(condition = ifelse(substr(rownames(.),3,4) == "NC","siNC","siSTBD1")) %>%
  ggplot(.,aes(x=PC1,y=PC2,color=condition))+ geom_point()+
  xlab(percentage[1]) +ylab(percentage[2])+
  stat_ellipse(level = 0.90, show.legend = F,alpha = 0.5)+
  theme_classic()+scale_color_manual(values = c('#1082CD', '#ff2332'))+
  geom_label_repel(aes(label = rownames(PCA$x)),size = 5,segment.size = 1)+
  theme(legend.position = "none")


###normalization

DF_Nor = t(t(DF_raw_filterID) / (colMeans2(as.matrix(DF_raw_filterID), na.rm = T) / 6944045))
  

###impute data with the min VALUE

DF_Nor = as.matrix(DF_Nor)



DF_imputation = cbind(t(apply(t(DF_Nor[,1:3]),2,function(x){replace_na(x,mean(x,na.rm = T))})),
                      t(apply(t(DF_Nor[,4:6]),2,function(x){replace_na(x,mean(x,na.rm = T))})))



DF_raw_filterID %>% 
  gather(.,sample,expr) %>%
  mutate(log2expr = log2(expr)) %>%
  mutate(condition = ifelse(substr(.$sample,3,3)=="N","siNC","siSTBD1")) %>% 
  mutate(sample = factor(.$sample,levels = c("siNC1","siNC2","siNC3","siSTBD1_1","siMSTBD1_2","siSTBD1_3"))) %>%
  ggplot(., aes(x = sample, y = log2expr))+
  geom_boxplot(aes(color = condition),outlier.size=-1)+
  theme_bw()+theme(axis.text.x=element_blank())+scale_color_manual(values = c('#1082CD', '#ff2332'))


###limma
group_list <- factor(c(rep(c("siNC","siSTBD1"),c(3,3))),
                     levels =  c("siNC","siSTBD1"))

design <- model.matrix(~0+group_list)

colnames(design) <- levels(group_list)

fit = lmFit(log2(DF_imputation), design)

contrast.matrix = makeContrasts(siSTBD1VSsiSTBD1 = siSTBD1 - siNC,
                                levels = design)

fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 = eBayes(fit2,trend = T)

result <- topTable(fit2, coef="siSTBD1VSsiSTBD1", adjust="BH",n=Inf) %>% 
  mutate(sig = ifelse(logFC > log2(1.2) & adj.P.Val < 0.05,"UP",ifelse(
    logFC < -log2(1.2) & adj.P.Val < 0.05,"Down","others"
  )))



result_full = merge.data.frame(DF_raw_filterID,result,by="row.names")

###p < 0.05 & log2FC > lgo2(1.2)

result_p_0.05_log1.2 = result %>% filter(adj.P.Val < 0.05) %>%
  filter(logFC>log2(1.2) | logFC < -log2(1.2))


rank_list = data.frame(result_p_0.05_log1.2[,c(8,1)]) %>% arrange(desc(logFC))

write.table(rank_list,"rank_list.txt",
            sep = "\t",quote = F,col.names = F,row.names = F)


###vocano plot
ggplot(result, aes(logFC, -log10(adj.P.Val)))+
  geom_point(aes(col=sig),size=0.4)+
  geom_vline(xintercept=c(-log2(1.2),log2(1.2)),linetype = "dashed")+
  geom_hline(yintercept=-log10(0.05),linetype = "dashed")+
  scale_color_manual(values =c('#1082CD',"#aaaaaa", '#ff2332'))+
  theme_bw()+
  theme(panel.background = element_rect(fill="transparent",colour = NA),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        plot.background = element_rect(fill="transparent",colour = NA))+
  labs(title = "siSTBD1 VS siNC")+
  geom_text_repel(data= result %>% filter(symbol %in% c("STBD1","PLIN2","SQSTM1",
                                                        "MAP1LC3A","OPTN","SCD1",
                                                        "FADS1","ATG2B")) , 
                  aes(label= ( result %>% filter(symbol %in% c("STBD1","PLIN2","SQSTM1",
                                                               "MAP1LC3A","OPTN","SCD1",
                                                               "FADS1","ATG2B")))$symbol),
                  box.padding = 3)


### 
library(GSEABase)
library(circlize)
library(ComplexHeatmap)
c2MSigDB = getGmt("c2.cp.v2023.1.Hs.symbols.gmt")
c5MSigDB = getGmt("c5.go.v2023.1.Hs.symbols.gmt")

col_fun = colorRamp2(breaks = seq(-2,2,by=0.1), 
                     colorRampPalette(c("blue","white","red"))(41))


###DF_imputation_symbol

DF_imputation_symbol = as.data.frame(DF_imputation) %>% 
  mutate(symbol = id_uniprot$To[match(unlist(lapply(str_split(rownames(.),";"),function(x){x[[1]]})),
                                                                             id_uniprot$From)])

which(duplicated(DF_imputation_symbol$symbol))



###
library(fgsea)

rank_list_1 = rank_list$logFC

names(rank_list_1) = rank_list$symbol

Rgsea_result <- GSEA(rank_list_1,TERM2GENE = c2MSigDB)




###AUTOPHAGY 
REACTOME_AUTOPHAGY = intersect(c2MSigDB[["REACTOME_AUTOPHAGY"]]@
                                 geneIds , result_p_0.05_log1.2$symbol)


GOBP_SELECTIVE_AUTOPHAGY = intersect(c5MSigDB[["GOBP_SELECTIVE_AUTOPHAGY"]]@
  geneIds, result_p_0.05_log1.2$symbol)

Heatmap(t(scale(t((DF_imputation_symbol %>% 
                    dplyr::filter(symbol %in% c(REACTOME_AUTOPHAGY,GOBP_SELECTIVE_AUTOPHAGY)) %>%
                    remove_rownames(.) %>%
                    column_to_rownames("symbol"))))),col = col_fun,
        show_column_names = T,cluster_column_slices = F,row_title = 
          tolower("AUTOPHAGY"),rect_gp = gpar(col = "#efefef",lwd = 1.5),
        heatmap_legend_param = list(title = "Z-scored \n intensity"),
        show_row_dend = T,show_column_dend = F,column_split = factor(c(1,1,1,2,2,2)))

result  %>% filter(symbol %in% c(REACTOME_AUTOPHAGY,GOBP_SELECTIVE_AUTOPHAGY)) %>% arrange(logFC) %>% filter(adj.P.Val<0.05)

write.table(result  %>% filter(symbol %in% c(REACTOME_AUTOPHAGY,GOBP_SELECTIVE_AUTOPHAGY)) %>% arrange(logFC) %>% filter(adj.P.Val<0.05),
            "autophagy.txt",quote = F,sep = "\t",row.names = F)

write.xlsx(rbind(autophagy_inter, data.frame(node1 = unique(c(REACTOME_AUTOPHAGY,GOBP_SELECTIVE_AUTOPHAGY)),
                                  node2 = NA)) %>%
  mutate(logFC = result$logFC[match(node1, result$symbol)],
         pvalue = result$P.Value[match(node1, result$symbol)],
         LD = LD_PL$sig[match(node1, LD_PL$symbol)]) %>%
  mutate(LD = replace_na(LD, "not_sig")),
  "analysis_full.xlsx",append = T,sheetName = "autophagy_inter_full")

##REACTOME_METABOLISM_OF_LIPIDS

REACTOME_METABOLISM_OF_LIPIDS = unique(c(intersect(c(c2MSigDB[["REACTOME_METABOLISM_OF_LIPIDS"]]@geneIds,
                                            c2MSigDB[["KEGG_SPHINGOLIPID_METABOLISM"]]@geneIds ) , result_p_0.05_log1.2$symbol),
                                 unlist(str_split(adp_kegg_all[which(adp_kegg_all$Term %in% c("hsa04979:Cholesterol metabolism",
                                                                                              "hsa00600:Sphingolipid metabolism")),]$Genes,", "))))

Heatmap(t(scale(t((DF_imputation_symbol %>% 
                     dplyr::filter(symbol %in% REACTOME_METABOLISM_OF_LIPIDS) %>%
                     remove_rownames(.) %>%
                     column_to_rownames("symbol"))))),col = col_fun,
        show_column_names = T,cluster_column_slices = F,row_title = 
          tolower("REACTOME_METABOLISM_OF_LIPIDS"),rect_gp = gpar(col = "#efefef",lwd = 1),
        heatmap_legend_param = list(title = "Z-scored \n intensity"),
        show_column_dend = F,
        column_split = factor(c(1,1,1,2,2,2)))


result  %>% filter(symbol %in% REACTOME_METABOLISM_OF_LIPIDS) %>% arrange(logFC)

lipid_pros = data.frame(pro = REACTOME_METABOLISM_OF_LIPIDS)  %>%
  mutate(log2fc = result$logFC[match(pro, result$symbol)],
         adjp = result$adj.P.Val[match(pro, result$symbol)]) 

write.table(lipid_pros, "lipid_pros.txt",quote = F, sep = "\t",row.names = F)



