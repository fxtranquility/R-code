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
sample_info_ITS<-read_excel("data/dataset.xlsx", sheet = "map")
sample_info_ITS <-as.data.frame(sample_info_ITS)
rownames(sample_info_ITS)<-sample_info_ITS[,1] 
otu_table_ITS<-read_excel("data/dataset.xlsx", sheet = "asv")
otu_table_ITS <-as.data.frame(otu_table_ITS)
rownames(otu_table_ITS)<-otu_table_ITS[,1] 
otu_table_ITS<-otu_table_ITS[,-1]
taxonomy_table_ITS<-read_excel("data/dataset.xlsx", sheet = "tax")
taxonomy_table_ITS <-as.data.frame(taxonomy_table_ITS)
rownames(taxonomy_table_ITS)<-taxonomy_table_ITS[,1] 
taxonomy_table_ITS<-taxonomy_table_ITS[,-1]
taxonomy_table_ITS %<>% tidy_taxonomy
phylo_tree_ITS=read.tree("data/rooted_tree.nwk")
dataset_ITS <- microtable$new(sample_table = sample_info_ITS,                         
                          otu_table = otu_table_ITS,                     
                          tax_table = taxonomy_table_ITS,               
                          phylo_tree = phylo_tree_ITS)
class(dataset_ITS)
#####################alpha diversity################
t1 <- trans_alpha$new(dataset = dataset_ITS, group = "Group")
head(t1$data_stat)
unique(sample_info_ITS$Group)
#Dunn’s Kruskal-Wallis Multiple Comparisons
t1$cal_diff(method = "KW_dunn")
t1$res_diff
write.csv(t1$res_diff,"t1$res_diff.csv")
write.csv(t1$data_alpha,"t1$data_alpha.csv")
#convert longdata 
library(tidyverse)
alpha <- t1$data_alpha %>%
  pivot_wider(names_from = Measure, values_from = Value)
write.csv(alpha,"alpha.csv")
#plot
t1$cal_diff(method = "KW_dunn")
measures <- c("Observed","Chao1","ACE","Shannon", "Simpson", "InvSimpson","Fisher","Pielou","Coverage") 
dir.create("alpha_plots")
for (measure in measures) {
  p <- t1$plot_alpha(measure = measure, y_increase = 0.3)
  plot_file <- paste0("alpha_plots/", measure, "_plot.pdf")#.png
  ggsave(filename = plot_file, plot = p, width = 8, height = 6)
  print(p)
}
######################beta diversity###################
library(microeco)
library(magrittr)
library(ggplot2)
library(aplot)
dataset_ITS$tidy_dataset()
dataset_ITS$cal_betadiv(method = "bray")
t2 <- trans_beta$new(dataset = dataset_ITS, group = "Group", measure = "bray")
t2$cal_ordination(method = "PCoA")
class(t2$res_ordination)
t2$plot_ordination(plot_color = "Group", plot_type = c("point", "ellipse"))
t2$cal_anosim()
t2[["res_anosim"]]
write.csv(t2$res_anosim,"b_res_anosim.csv")
#extract the axis scores
t2 <- trans_beta$new(dataset = dataset_ITS, group = "Group", measure = "bray")
t2$cal_ordination(method = "PCoA")
class(t2$res_ordination)
tmp <- t2$res_ordination$scores
# differential test with trans_env class
t21 <- trans_env$new(dataset = dataset_ITS, add_data = tmp[, 1:2])
# 'KW_dunn' for non-parametric test
p1 <- t2$plot_ordination(plot_color = "Group", plot_type = c("point", "ellipse"))+
  theme_bw()+theme(legend.position = "none")
p2 <- t21$plot_diff(measure = "PCo1", add_sig = T) + theme_bw() + coord_flip() + 
  theme(legend.position = "none", axis.title.x = element_blank(), 
        axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.text.x = element_blank())
p3 <- t21$plot_diff(measure = "PCo2", add_sig = T) + theme_bw() + 
  theme(legend.position = "none", axis.title.y = element_blank(), 
        axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.y = element_blank())
p1.2 <- p1 %>% insert_top(p2, height = 0.3) %>% insert_right(p3, width = 0.3)
p1.2
ggsave('Figb2.pdf', p1.2, width = 5, height = 5)
#########further analysis
#within group
t2$cal_group_distance()
within_bray <- t2$res_group_distance
colnames(within_bray)[1] <- "Bray-Curtis_distance"
within_bray[ , 2] <- as.factor(within_bray[ , 2])
class(within_bray$Group)
a <- c(1-within_bray[ , 1])
within_bray <- cbind(within_bray, a)
colnames(within_bray)[3] <- "Bacterial_similarity"
#between group
t2$cal_group_distance(within_group = FALSE)
between_bray <- t2$res_group_distance
colnames(between_bray)[1] <- "Bray-Curtis_distance"
between_bray[ , 2] <- as.factor(between_bray[ , 2])
class(between_bray$Host)
a <- c(1-between_bray[ , 1])
between_bray <- cbind(between_bray, a)
colnames(between_bray)[3] <- "Bacterial_similarity"
write.csv(between_bray, "between_bray.csv")
######plot
sim <- rbind(within_bray, between_bray)
library(ggplot2)
library(reshape2)
library(ggpubr)
library(RColorBrewer)
library(dplyr)
plot_paired_sim <- function(sim, group1, group2, group3, mycol, filename) {
  sim1 <- subset(sim, Group == group1 | Group == group2 | Group == group3)
  nom1 <- bartlett.test(sim1$Bacterial_similarity ~ sim1$Group, data = sim1)
  if(nom1$p.value > 0.05)
    print("Yes") else
      print("No")
  p_global <- compare_means(Bacterial_similarity ~ Group, data = sim1, method = "kruskal.test") 
  write.csv(p_global, file = "sim_global.csv")
  p_paired <- compare_means(Bacterial_similarity ~ Group, data = sim1, method = "wilcox.test") 
  write.csv(p_paired, file = "sim_paired.csv")
  label_rank <- aggregate(Bacterial_similarity ~ Group, data = sim1, median)
  write.csv(label_rank, file = "label_rank.csv")
  ggplot(sim1, aes(x = Group, y = Bacterial_similarity))+
    geom_boxplot(aes(color = Group), width = 0.15, size = 0.6)+
        geom_violin(aes(fill = Group, color = Group), size = 0.6, alpha = 0.4)+
    theme_base()+
    stat_compare_means(method = "kruskal.test", label.x.npc = 0.2, label.y.npc = 0.95, size = 5)+ 
    scale_y_continuous(limits = c(0, 1))+
    labs(x = NULL, y = "Bacterial similarity\n")+ 
    theme(legend.position = "none")+
    theme(aspect.ratio=1)
}
p3.1 <- plot_paired_sim(sim = sim, group1 = "MIX", group2 = "NSS", group3 = "MIX vs NSS")
p3.1
ggsave('Figb3.1.pdf', p3.1, width = 2, height = 2)
p3.2 <- plot_paired_sim(sim = sim, group1 = "MIX", group2 = "SS", group3 = "MIX vs SS")
p3.2
ggsave('Figb3.2.pdf', p3.2, width = 2, height = 2)
p3.3 <- plot_paired_sim(sim = sim, group1 = "MIX", group2 = "TST", group3 = "MIX vs TST")
p3.3
ggsave('Figb3.3.pdf', p3.3, width = 2, height = 2)
p3.4 <- plot_paired_sim(sim = sim, group1 = "NSS", group2 = "SS", group3 = "NSS vs SS")
p3.4
ggsave('Figb3.4.pdf', p3.4, width = 2, height = 2)
p3.5 <- plot_paired_sim(sim = sim, group1 = "NSS", group2 = "TST", group3 = "NSS vs TST")
p3.5
ggsave('Figb3.5.pdf', p3.5, width = 2, height = 2)
p3.6 <- plot_paired_sim(sim = sim, group1 = "SS", group2 = "TST", group3 = "SS vs TST")
p3.6
ggsave('Figb3.6.pdf', p3.6, width = 2, height = 2)
