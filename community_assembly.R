setwd("work space")
library(microeco)
library(mecodev)
library(vegan)
library(GUniFrac)
library(picante)
library(phangorn)#root tree
library(ggplot2)
library(ggthemes)
library(ggpubr)
library(ade4)
library(dplyr)
library(magrittr)
library(readxl)
#fungi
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
##########################ncm####################
library(minpack.lm)
library(Hmisc)
library(stats4)
library(vegan)
tASV<-as.data.frame(t(otu_table_ITS))
MIX<-tASV[sample_info_ITS$Group=="MIX",]
##MIX
N <- mean(apply(MIX, 1, sum))
p.m <- apply(MIX, 2, mean)
p.m <- p.m[p.m != 0]
p <- p.m/N
bi <- 1*(MIX>0)
freq <- apply(bi, 2, mean)
freq <- freq[freq != 0]
C <- merge(p, freq, by=0)
C <- C[order(C[,2]),]
C <- as.data.frame(C)
C.0 <- C[!(apply(C, 1, function(y) any(y == 0))),]
p <- C.0[,2]
freq <- C.0[,3]
names(p) <- C.0[,1]
names(freq) <- C.0[,1]
d = 1/N
m.fit <- nlsLM(freq ~ pbeta(d, N*m*p, N*m*(1 -p), lower.tail=FALSE),start=list(m=0.1))
m.fit  
m.ci <- confint(m.fit, 'm', level=0.95)
freq.pred <- pbeta(d, N*coef(m.fit)*p, N*coef(m.fit)*(1 -p), lower.tail=FALSE)
pred.ci <- binconf(freq.pred*nrow(MIX), nrow(MIX), alpha=0.05, method="wilson", return.df=TRUE)
Rsqr <- 1 - (sum((freq - freq.pred)^2))/(sum((freq - mean(freq))^2))
Rsqr
bacnlsALL <-data.frame(p,freq,freq.pred,pred.ci[,2:3])
inter.col<-rep('red',nrow(bacnlsALL))
inter.col[bacnlsALL$freq <= bacnlsALL$Lower]<-'#b22222'
inter.col[bacnlsALL$freq >= bacnlsALL$Upper]<-'#d5231f'
library(grid)
grid.newpage()
pushViewport(viewport(h=0.6,w=0.6))
pushViewport(dataViewport(xData=range(log10(bacnlsALL$p)), yData=c(0,1.02),extension=c(0.02,0)))
grid.rect()
grid.points(log10(bacnlsALL$p), bacnlsALL$freq,pch=20,gp=gpar(col=inter.col,cex=0.7))
grid.yaxis()
grid.xaxis()
grid.lines(log10(bacnlsALL$p),bacnlsALL$freq.pred,gp=gpar(col='black',lwd=2),default='native')
grid.lines(log10(bacnlsALL$p),bacnlsALL$Lower ,gp=gpar(col='black',lwd=2,lty=2),default='native') 
grid.lines(log10(bacnlsALL$p),bacnlsALL$Upper,gp=gpar(col='black',lwd=2,lty=2),default='native')  
grid.text(y=unit(0,'npc')-unit(2.5,'lines'),label='Mean Relative Abundance (log10)', gp=gpar(fontface=2)) 
grid.text(x=unit(0,'npc')-unit(3,'lines'),label='Frequency of Occurance',gp=gpar(fontface=2),rot=90) 
draw.text <- function(just, i, j) {
  grid.text(paste("Rsqr=",round(Rsqr,3),"\n","m=",round(coef(m.fit),3)), x=x[j], y=y[i], just=just)
}
x <- unit(1:4/5, "npc")
y <- unit(1:4/5, "npc")
draw.text(c("centre", "bottom"), 4, 1)
####pie#####
table(inter.col)
color_counts <- table(inter.col)  # Count the frequencies of red, yellow, blue
color_proportions <- color_counts / sum(color_counts)  # Calculate proportions
# Plot the pie chart
pie(color_proportions, 
    labels = paste(names(color_proportions), round(color_proportions * 100, 1), "%"), 
    col = c('#b22222', '#d5231f', 'red'),
    main = "Proportions of Frequency Categories")

