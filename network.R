setwd("work space")
library(microeco)
library(mecodev)
library(vegan)
library(GUniFrac)
library(picante)
library(phangorn)
library(ggplot2)
library(ggthemes)
library(ggpubr)
library(ade4)
library(dplyr)
library(magrittr)
library(readxl)
#fungi
sample_info_ITS<-read_excel("dataset.xlsx", sheet = "map")
sample_info_ITS <-as.data.frame(sample_info_ITS)
rownames(sample_info_ITS)<-sample_info_ITS[,1] 
otu_table_ITS<-read_excel("dataset.xlsx", sheet = "asv")
otu_table_ITS <-as.data.frame(otu_table_ITS)
rownames(otu_table_ITS)<-otu_table_ITS[,1] 
otu_table_ITS<-otu_table_ITS[,-1]
#############################################network#########################################
#group
library(reshape2)
totu_table_ITS<-as.data.frame(t(otu_table_ITS))
###MIX
tMIX_table_ITS<- filter(totu_table_ITS, sample_info_ITS$Group == "MIX")
tMIX_table_ITS0 <- cbind(Name = rownames(tMIX_table_ITS), tMIX_table_ITS)
MIX_f_l<-melt(tMIX_table_ITS0,id.vars = "Name",variable.name="ASVID", value.name="value")
#calculate occupy
MIX_f_oc <- MIX_f_l %>% 
  group_by(ASVID) %>% 
  summarise(MeanRelAb = mean(value),
            Occupancy = sum(value>0)/246 * 100) 
#filter the ASV that appear only once
MIX_f_id<- filter(MIX_f_oc, Occupancy > 1)
MIX_table_ITS<-as.data.frame(t(tMIX_table_ITS))
MIX_f_f<-MIX_table_ITS[MIX_f_id$ASVID,]
sapply(MIX_f_f, class)
MIX_f_f<-as.data.frame(MIX_f_f)
MIX_info_ITS<- filter(sample_info_ITS, sample_info_ITS$Group == "MIX")
MIXdataset <- microtable$new(sample_table = MIX_info_ITS,                         
                             otu_table = MIX_f_f,                     
                             tax_table = taxonomy_table_ITS,               
                             phylo_tree = phylo_tree_ITS)
class(MIXdataset)
MIX <- trans_network$new(dataset = MIXdataset, cor_method = "spearman", use_WGCNA_pearson_spearman = TRUE,filter_thres = 0.00005)#filter_thres = 0.0001
MIX$cal_network(COR_p_thres = 0.05, COR_optimization = TRUE)
MIX$cal_module(method = "cluster_fast_greedy")
MIX$save_network(filepath = "MIXnetwork.gexf")
MIX$get_node_table(node_roles = TRUE)
write.csv(MIX$res_node_table,"MIX_node.csv")
MIX$get_edge_table()
write.csv(MIX$res_edge_table,"MIX_edge.csv")
MIX$get_adjacency_matrix()
write.csv(MIX$res_adjacency_matrix,"MIX_matrix.csv")
MIX$plot_taxa_roles(use_type = 1)
###NSS
tNSS_table_ITS<- filter(totu_table_ITS, sample_info_ITS$Group == "NSS")
tNSS_table_ITS0 <- cbind(Name = rownames(tNSS_table_ITS), tNSS_table_ITS)
NSS_f_l<-melt(tNSS_table_ITS0,id.vars = "Name",variable.name="ASVID", value.name="value")
NSS_f_oc <- NSS_f_l %>% 
  group_by(ASVID) %>% 
  summarise(MeanRelAb = mean(value),
            Occupancy = sum(value>0)/274 * 100) 
NSS_f_id<- filter(NSS_f_oc, Occupancy > 1) #3594 
NSS_table_ITS<-as.data.frame(t(tNSS_table_ITS))
NSS_f_f<-NSS_table_ITS[NSS_f_id$ASVID,]
NSS_f_f<-as.data.frame(NSS_f_f)
NSS_info_ITS<- filter(sample_info_ITS, sample_info_ITS$Group == "NSS")
NSSdataset <- microtable$new(sample_table = NSS_info_ITS,                         
                             otu_table = NSS_f_f,                     
                             tax_table = taxonomy_table_ITS,               
                             phylo_tree = phylo_tree_ITS)
class(NSSdataset)
NSS <- trans_network$new(dataset = NSSdataset, cor_method = "spearman", use_WGCNA_pearson_spearman = TRUE,filter_thres = 0.00005)#filter_thres = 0.0001
NSS$cal_network(COR_p_thres = 0.05, COR_optimization = TRUE)
NSS$cal_module(method = "cluster_fast_greedy")
NSS$save_network(filepath = "NSSnetwork.gexf")
NSS$get_node_table(node_roles = TRUE)
write.csv(NSS$res_node_table,"NSS_node.csv")
NSS$get_edge_table()
write.csv(NSS$res_edge_table,"NSS_edge.csv")
NSS$get_adjacency_matrix()
write.csv(NSS$res_adjacency_matrix,"NSS_matrix.csv")
NSS$plot_taxa_roles(use_type = 1)
###SS
tSS_table_ITS<- filter(totu_table_ITS, sample_info_ITS$Group == "SS")
tSS_table_ITS0 <- cbind(Name = rownames(tSS_table_ITS), tSS_table_ITS)
SS_f_l<-melt(tSS_table_ITS0,id.vars = "Name",variable.name="ASVID", value.name="value")
SS_f_oc <- SS_f_l %>% 
  group_by(ASVID) %>% 
  summarise(MeanRelAb = mean(value),
            Occupancy = sum(value>0)/87*100) 
SS_f_id<- filter(SS_f_oc, Occupancy > 1) #5547
SS_table_ITS<-as.data.frame(t(tSS_table_ITS))
SS_f_f<-SS_table_ITS[SS_f_id$ASVID,]
SS_f_f<-as.data.frame(SS_f_f)
sapply(SS_f_f, class)
SS_f_f[] <- lapply(SS_f_f, function(x) as.numeric(as.character(x)))
SS_info_ITS<- filter(sample_info_ITS, sample_info_ITS$Group == "SS")
SSdataset <- microtable$new(sample_table = SS_info_ITS,                         
                            otu_table = SS_f_f,                     
                            tax_table = taxonomy_table_ITS,               
                            phylo_tree = phylo_tree_ITS)
class(SSdataset)
SS <- trans_network$new(dataset = SSdataset, cor_method = "spearman", use_WGCNA_pearson_spearman = TRUE,filter_thres = 0.00005)#filter_thres = 0.0001
SS$cal_network(COR_p_thres = 0.05, COR_optimization = TRUE)
SS$cal_module(method = "cluster_fast_greedy")
SS$save_network(filepath = "SSnetwork.gexf")
SS$get_node_table(node_roles = TRUE)
write.csv(SS$res_node_table,"SS_node.csv")
SS$get_edge_table()
write.csv(SS$res_edge_table,"SS_edge.csv")
SS$get_adjacency_matrix()
write.csv(SS$res_adjacency_matrix,"SS_matrix.csv")
SS$plot_taxa_roles(use_type = 1)
###TST
tTST_table_ITS<- filter(totu_table_ITS, sample_info_ITS$Group == "TST")
tTST_table_ITS0 <- cbind(Name = rownames(tTST_table_ITS), tTST_table_ITS)
TST_f_l<-melt(tTST_table_ITS0,id.vars = "Name",variable.name="ASVID", value.name="value")
TST_f_oc <- TST_f_l %>% 
  group_by(ASVID) %>% 
  summarise(MeanRelAb = mean(value),
            Occupancy = sum(value>0)/399* 100) 
TST_f_id<- filter(TST_f_oc, Occupancy > 1) #4236
TST_table_ITS<-as.data.frame(t(tTST_table_ITS))
TST_f_f<-TST_table_ITS[TST_f_id$ASVID,]
sapply(TST_f_f, class)
TST_f_f<-as.data.frame(TST_f_f)
TST_info_ITS<- filter(sample_info_ITS, sample_info_ITS$Group == "TST")
TSTdataset <- microtable$new(sample_table = TST_info_ITS,                         
                             otu_table = TST_f_f,                     
                             tax_table = taxonomy_table_ITS,               
                             phylo_tree = phylo_tree_ITS)
class(TSTdataset)
TST <- trans_network$new(dataset = TSTdataset, cor_method = "spearman", use_WGCNA_pearson_spearman = TRUE,filter_thres = 0.00005)#filter_thres = 0.0001
TST$cal_network(COR_p_thres = 0.05, COR_optimization = TRUE)
TST$cal_module(method = "cluster_fast_greedy")
TST$save_network(filepath = "TSTnetwork.gexf")
TST$get_node_table(node_roles = TRUE)
write.csv(TST$res_node_table,"TST_node.csv")
TST$get_edge_table()
write.csv(TST$res_edge_table,"TST_edge.csv")
TST$get_adjacency_matrix()
write.csv(TST$res_adjacency_matrix,"TST_matrix.csv")
TST$plot_taxa_roles(use_type = 1)
###########evolutionary tree diagram####################
library(readxl)
library(dplyr)
library(rstatix)
library(reshape2)
library(vegan)
library(ape)
library(ggplot2)
library(treeio)
library(ggtree)
f_key<-read_excel("tax_sum.xlsx", sheet = "sum")
ftree = read.tree( "rooted_tree.nwk")
as_tibble(ftree)
f_key_id<-f_key$ASVID
f_key_tree <- keep.tip(ftree,f_key_id)
f_key_tree_id <- f_key_tree$tip.label
f_key0<-f_key[f_key$ASVID %in% f_key_tree_id, ]
fasv<-otu_table_ITS_f[f_key0$ASVID,]
row_names <- rownames(fasv)
fasv <- data.frame(ASVID = row_names, fasv)
f_key1<-cbind(f_key0, fasv)
f_key2 <- f_key1[!duplicated(f_key1[, 1]), ]
f_key3<-f_key2[,-c(1:20)]
f_key4<-f_key2[,-c(3:1026)]
tf_key3<-as.data.frame(t(f_key3))
#MIX
tfMIX_key<-tf_key3[sample_info_ITS$Group=="MIX",]
fMIX_key<-as.data.frame(t(tfMIX_key))
fMIX_key1<-cbind(f_key4,fMIX_key)
fMIX_key1$fMIX<- rowMeans(fMIX_key1[, 3:248], na.rm = TRUE)
fMIX<- fMIX_key1 %>% select(1:2, 249)
#NSS
tfNSS_key<-tf_key3[sample_info_ITS$Group=="NSS",]
fNSS_key<-as.data.frame(t(tfNSS_key))
fNSS_key1<-cbind(f_key4,fNSS_key)
fNSS_key1$fNSS<- rowMeans(fNSS_key1[, 3:276], na.rm = TRUE)
fNSS<- fNSS_key1 %>% select(1:2, 277)
#SS
tfSS_key<-tf_key3[sample_info_ITS$Group=="SS",]
fSS_key<-as.data.frame(t(tfSS_key))
fSS_key1<-cbind(f_key4,fSS_key)
fSS_key1$fSS<- rowMeans(fSS_key1[, 3:89], na.rm = TRUE)
fSS<- fSS_key1 %>% select(1:2, 90)
#TST
tfTST_key<-tf_key3[sample_info_ITS$Group=="TST",]
fTST_key<-as.data.frame(t(tfTST_key))
fTST_key1<-cbind(f_key4,fTST_key)
fTST_key1$fTST<- rowMeans(fTST_key1[, 3:401], na.rm = TRUE)
fTST<- fTST_key1 %>% select(1:2, 402)
#bind
f_df<-cbind(fMIX,fNSS,fSS,fTST)
f_df0<-subset(f_df, select = -c(ASVID,phylum))
f_df1<-subset(f_df0, select = -c(ASVID,phylum,ASVID.1,phylum.1,ASVID.2,phylum.2))
#plot
fcirc <- ggtree(f_key_tree, layout = "circular",branch.length='none')
valid_phyla <- c("Ascomycota", "Basidiomycota", "Chytridiomycota", "Glomeromycota", "Kickxellomycota",
                 "Mortierelomycota")
f_key4$phylum <- ifelse(f_key4$phylum %in% valid_phyla, f_key4$phylum, "unidentified")
taxid <- unique(f_key4$phylum)
grp <- list()
for (i in taxid){
  grp[[i]] <- rownames(f_key4)[f_key4$phylum == i]
}
phylum_colors <- c("Ascomycota" ="#b94042" , "Basidiomycota" = "#3279b5", "Chytridiomycota" ="#87a0d6", "Glomeromycota" = "#1d8e87", 
                   "Kickxellomycota" = "#62388c", "Mortierellomycota" = "#ec918c","unidentified" = "grey")
p00 <- groupOTU(fcirc, grp, 'phylum') + 
  aes(color = phylum) +
  scale_color_manual(values = phylum_colors)+
  theme(legend.position = "top")
library(ggnewscale)
p11 <- p00 + new_scale_fill()
library(ggtreeExtra)
f_key4$phylum2 <- f_key4$phylum
p22 <-  p00 + new_scale_fill() +
  geom_fruit(data=f_key4, geom=geom_tile,width=1.2,
             mapping=aes(y=ASVID, fill=phylum2,color = phylum2),
             offset = 0.03,size = 0.02,alpha = 1) 

p22
f_df1$ASVID <- rownames(f_df1)
f_df2 <- melt(f_df1,value = "ASVID")
#log value
f_df2$log_value <- log(f_df2$value)
f_df2$log_value <- replace(f_df2$log_value, is.infinite(f_df2$log_value) & f_df2$log_value < 0, 0)
p33 <- p22 + new_scale_fill() + new_scale_color() +
  geom_fruit(data=f_df2, geom=geom_tile,
             mapping=aes(x = variable,y=ASVID, fill=value,color = value),
             offset = 0.06,size = 0.2,alpha = 1) +
  scale_color_gradientn(colors=c("white","#FF6A6A","#FFE4C4","#2E8B57","#FF3030","#A020F0","blue","yellow","orange","green"))
# scale_fill_gradient2(low = "white", mid = "#8eb9df", high = "red") +
#scale_color_gradient2(low = "white", mid = "#8eb9df", high = "red")
p33
p44 <- open_tree(p33, 15)
p44
ggsave('Fig4.pdf', p44, width = 6, height = 6)
