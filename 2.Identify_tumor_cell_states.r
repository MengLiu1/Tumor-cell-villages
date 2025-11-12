
library(clusterProfiler)
library(org.Hs.eg.db)
library(tidyverse)
library(openxlsx)
library(igraph)
library(WGCNA)
library(reshape2)
library(parallel) 
library(msigdb)
library(NMF)
options(stringsAsFactors = F)
options(scipen = 999)
options(digits = 4)
library(data.table)
source('0.functions.R')
library(Seurat)
library(parallel)
detectCores() #16
library(scales)
library(M3C)
library(patchwork)
library(wesanderson)
#===========================================================================================
#load module expression & spatial data
#===========================================================================================

####load gene module data 
moduleEXPR=readRDS('moduleEXPR.RDS')
dim(moduleEXPR)#1073629      10

####load spatial data 
sc_spatial_obj_epithelial=readRDS('sc_spatial_obj_epithelial_all.RDS')
sc_spatial_obj_epithelial=NormalizeData(sc_spatial_obj_epithelial,scale.factor = 1000)
sc_spatial_obj_epithelial ##1073629 
mtable=sc_spatial_obj_epithelial@meta.data

#===========================================================================================
#perform umap
#===========================================================================================

####merge information
all.equal(rownames(mtable),rownames(moduleEXPR))
moduleEXPR=moduleEXPR[rownames(mtable),]
all.equal(rownames(mtable),rownames(moduleEXPR))

c=t(moduleEXPR)
dim(c)
module_obj=CreateSeuratObject(counts = c,meta.data = mtable)
module_obj
module_obj@assays$RNA@counts[1:4,1:4]

module_obj@assays$RNA@data[1:4,1:4]


module_obj=FindVariableFeatures(module_obj)
g=module_obj@assays$RNA@meta.features

VariableFeatures(module_obj)=paste0('module.',c(1,3,5:11))#rownames(module_obj)


#scale module score to [0,1]
a=module_obj[['RNA']]@counts %>% as.matrix()
dim(a)
a=apply(a,1,rescale)
a[1:4,1:4]
dim(a)
module_obj[['RNA']]@data =t(a) %>% as.matrix()
module_obj[['RNA']]@scale.data=t(a) %>% as.matrix()


module_obj=RunPCA(module_obj)
ElbowPlot(module_obj,ndims = 50)

module_obj=RunUMAP(module_obj,
                   n.neighbors = 10L,
                   n.components = 2L,
                   metric = "cosine",
                   n.epochs = NULL,
                   learning.rate = 1,
                   min.dist = 0.5,
                   spread = 0.5,
                   set.op.mix.ratio = 1,
                   dims = 1:8)


module_obj=FindNeighbors(module_obj,dims = 1:8)
module_obj=FindClusters(module_obj,resolution =0.8)
saveRDS(module_obj,file='2.epithelial_all/module_obj.RDS')

#===========================================================================================
#plot UMAP distribution
#===========================================================================================

table(module_obj@meta.data$CellType_assigned_v3)
table(module_obj$sample_id,module_obj$seurat_clusters)
table(module_obj$seurat_clusters)
table(module_obj$seurat_clusters,module_obj$CellType_assigned_v3)

DimPlot(module_obj,raster=F,group.by='sample_id',
        cols = c('red','blue','orange','green','pink',
                 'purple','lightblue','yellow','yellowgreen',
                 '#AA3538','#C92127','magenta','#8C4F7B','#1E9082'))
ggsave('2.epithelial_all/Umap_byslides.png',height=6,width=8)



#===========================================================================================
#merge clusters based on mean module score  for each seurat cluster
#===========================================================================================


plot.d=lapply(unique(module_obj$seurat_clusters),function(x) {
  message(x)
  c=module_obj@meta.data %>% filter(seurat_clusters==x) %>% rownames()
  d=module_obj@assays$RNA@scale.data[,c] %>% rowMeans()
  d
}) %>% bind_cols() %>% as.data.frame()
colnames(plot.d)=unique(module_obj$seurat_clusters)
rownames(plot.d)=rownames(module_obj@assays$RNA@scale.data)

plot(p$tree_row)
abline(h=0.3,col='red')
dev.off()
c=cutree(p$tree_row,h=0.3)
table(c)
length(unique(c))


c=data.frame(seurat_clusters=as.character(names(c)),
             new_clusters=as.character(c))

rownames(c)<- c$seurat_clusters



plot.d2=apply(plot.d,1,scales::rescale)
p=pheatmap::pheatmap(plot.d2,
                   border_color = NA,
                   annotation_row = c,
                   color = colorRampPalette(colors = c('blue','white','red'))(100))

ggsave('2.epithelial_all/check_clusters.pdf',p$gtable)


ggtree::ggtree(p$tree_row,color='black',size=1,branch.length='none')  +
  #geom_point()+
  geom_tiplab()+
  theme_tree2()+
  theme(plot.title = element_text(hjust = .5),
        title =element_text(size=50, face='bold'),
        legend.key.height= unit(4, 'cm'),
        legend.key.width= unit(4, 'cm'),
        legend.text = element_text(size=50))

ggsave('2.epithelial_all/check_clusters_1.pdf')



pdf('2.epithelial_all/check_clusters_1.pdf')
plot(p$tree_row)
abline(h=0.3,col='red')
dev.off()
c=cutree(p$tree_row,h=0.3)
table(c)
length(unique(c))


c=data.frame(seurat_clusters=names(c),
             new_clusters=c)

rownames(c)<- c$seurat_clusters

mtable$new_clusters=''
for( x in unique(c$seurat_clusters)){
  message(x)
  mtable$new_clusters[mtable$seurat_clusters==x] <- c[c$seurat_clusters==x,]$new_clusters
}

table(mtable$seurat_clusters,mtable$new_clusters)

table(mtable$RNA_snn_res.0.5)
table(mtable$RNA_snn_res.0.8)
table(mtable$new_clusters)
mtable$new_clusters=factor(mtable$new_clusters,levels = 1:32)

module_obj@meta.data=mtable
module_obj=SetIdent(module_obj,value = 'new_clusters')
head(Idents(module_obj))
saveRDS(module_obj,file='2.epithelial_all/module_obj.RDS')

a= table(module_obj$seurat_clusters,module_obj$new_clusters) %>%as.data.frame() %>%
  pivot_wider(names_from = 'Var2',values_from = 'Freq') %>% as.data.frame()

#======================================================================
#replot figures use merged clusters 
#======================================================================

cluster_colors <- c(
  "#A1E29C",  # 1  - similar to #98df8a
  "#D62728",  # 2  - group red
  "#1F77B4",  # 3  - group blue
  "#559ED6",  # 4  - similar blue
  "#ff7f0e",  # 5  - unique (purple)
  "#FFCC9E",  # 6  - similar to #ffbb78
  "#A87864",  # 7  - similar to #8c564b
  "#E04141",  # 8  - similar to #d62728
  "#9CDE9B",  # 9  - similar to #98df8a
  "#bcbd22",  # 10 - unique (olive-yellow)
  "#96D78F",  # 11 - similar to #98df8a
  "#e377c2",  # 12 - unique (light purple)
  "#B03A3A",  # 13 - similar to #d62728
  "#3C89C6",  # 14 - similar to #1f77b4
  "#3DAA3D",  # 15 - similar to #2ca02c
  "#936050",  # 16 - similar to #8c564b
  "#aec7e8" ,  # 17 - unique (pink)
  "#FFB877",  # 18 - similar to #ffbb78
  "#9467bd",  # 19 - unique (soft brown)
  "#1ABECF",  # 20 - similar to #17becf
  "#7A4E3E",  # 21 - similar to #8c564b
  "#18AECB",  # 22 - similar to #17becf
  "#92DC91",  # 23 - similar to #98df8a
  "#805345",  # 24 - similar to #8c564b
  "#19B6C8",  # 25 - similar to #17becf
  "#3B8FC2",  # 26 - similar to #1f77b4
  "#15B3C6",  # 27 - similar to #17becf
  "#9DE79F",  # 28 - similar to #98df8a
  "#8FD78E",  # 29 - similar to #98df8a
  "#A0E79B",  # 30 - similar to #98df8a
  "#32B43A",  # 31 - similar to #2ca02c
  "#13B5C7"   # 32 - similar to #17becf
)

p=DimPlot(module_obj,raster=F,label=F,group.by = 'new_clusters',alpha=0.2,
          cols=cluster_colors)
p
ggsave('2.epithelial_all/Umap_byclusters_merged2.png',height = 12,width = 16)



mtable=module_obj@meta.data
plot.d=table(mtable$sample_id,mtable$new_clusters) %>%
  as.data.frame()
ggplot(plot.d,aes(Var1,Freq,fill=Var2))+
  geom_bar(stat='identity',position='fill')+
  scale_fill_manual(values = rep(c('red','blue','orange','green','pink',
                                   'purple','lightblue'),13))+
  theme_classic()

ggsave('2.epithelial_all/cluster_composition_merged.png',height = 12,width = 22)


#======================================================================
#calculate DEGs of gene expression
#======================================================================


all.equal(rownames(mtable),
          rownames(sc_spatial_obj_epithelial@meta.data))

sc_spatial_obj_epithelial@meta.data=mtable
sc_spatial_obj_epithelial

table(sc_spatial_obj_epithelial$new_clusters)
table(sc_spatial_obj_epithelial$anno_sub)


sc_spatial_obj_epithelial=NormalizeData(sc_spatial_obj_epithelial,scale.factor = 1000)
sc_spatial_obj_epithelial=FindVariableFeatures(sc_spatial_obj_epithelial,
                                               nfeatures = 800)
sc_spatial_obj_epithelial=ScaleData(sc_spatial_obj_epithelial)
sc_spatial_obj_epithelial=SetIdent(sc_spatial_obj_epithelial,
                                   value = 'new_clusters')


sc_spatial_obj_epithelial@reductions$umap =module_obj@reductions$umap
saveRDS(sc_spatial_obj_epithelial,file='2.epithelial_all/sc_spatial_obj_epithelial.RDS')



all.markers=FindAllMarkers(sc_spatial_obj_epithelial,only.pos = T,
                           logfc.threshold = 0.25,min.pct = 0.1)
#all.markers=all.markers[all.markers$p_val_adj<0.05,]

all.markers=all.markers %>%
  group_by(cluster) %>%
  arrange(-avg_log2FC,.by_group = T)

write.xlsx(all.markers,file='2.epithelial_all/clusterDEGs_merged.xlsx')


#=====================================================================================================================================
# assigned dominant gene module for each cell/cluster
#=====================================================================================================================================


#===============================================
##########use highest averaged module score
#===============================================
module.anno=read.delim('geneModuleNames_own_anno.txt')

module_obj=readRDS('2.epithelial_all/module_obj.RDS')

all.equal(rownames(module_obj@meta.data),
          rownames(sc_spatial_obj_epithelial@meta.data))

#T

plot.d=cbind(as.data.frame(t(module_obj@assays$RNA@counts)),sc_spatial_obj_epithelial$new_clusters)
plot.d$new_clusters=paste0('cluster_',plot.d$`sc_spatial_obj_epithelial$new_clusters`)
plot.d=reshape2::melt(plot.d[,-11])

#set score <2 as 0 .equals to not expressed
plot.d$value[plot.d$value<2]<-0

plot.d1=plot.d%>%
  filter(value>0)%>%
  group_by(new_clusters,variable) %>%
  summarise(ncell=n(),
            .groups = 'keep')


plot.d=plot.d%>%
  group_by(new_clusters,variable) %>%
  summarise(sum_score=mean(value),
            .groups = 'keep')



plot.d$module.anno='unassigned'
for (x in module.anno$moduleID){
  m=module.anno %>%filter(moduleID==x) %>% pull(anno)
  plot.d$module.anno[plot.d$variable==x]<-m
}
table(plot.d$module.anno)

plot.d=plot.d[,c(1,3,4)] %>%
  pivot_wider(names_from = 'module.anno',values_from = 'sum_score') %>%
  as.data.frame()
rownames(plot.d)=plot.d$new_clusters
my_break=c(seq(-3.5,0,0.01),seq(0.01,3.5,0.01))
p=pheatmap::pheatmap(plot.d[paste0('cluster_',1:32),-1],
                     scale = 'row',
                     main='module score',
                     display_numbers = T,
                     color = colorRampPalette(c('blue','white','red'))(length(my_break)),
                     breaks = my_break)

ggsave('2.epithelial_all/Heatmap_for_module_annotation_2.pdf',p$gtable,
       height = 7,width = 7,
       limitsize = FALSE)
a=plot.d[,c(2,3,5:11)]

rowSums(a) %>% sort()

plt.d1=plot.d %>%
  filter(new_clusters %in% paste0('cluster_',c(7,10,16,21,24)) )

plt.d1=plt.d1[,c('new_clusters',"Stress","Metallothionein")] %>%
  reshape2::melt()

ggplot(plt.d1,aes(variable,value,fill = variable))+
  geom_bar(stat = 'identity')+
  theme_bw()+
  facet_wrap(.~new_clusters,scale='free',ncol=5)+
  labs(x='',y='Average module score')+scale_y_continuous(expand = c(0, 0))
ggsave('2.epithelial_all/Barplot_module_annotation_3.pdf', height = 5,width = 7)


plt.d1=plot.d %>%
  filter(new_clusters %in% paste0('cluster_',c(7,10,16,21,24)) )

plt.d1=plt.d1[,c('new_clusters',"Stress","Metallothionein")] %>%
  mutate(log2FC=log2((Stress+0.001)/(Metallothionein+0.001))) %>%
  mutate(ratio=(Stress+0.001)/(Metallothionein+0.001))
  #mutate(log2FC=(Metallothionein/Stress))

ggplot(plt.d1,aes(new_clusters,log2FC))+
  theme_bw()+
  geom_bar(stat = 'identity',fill="#8c564b",width = 0.6)+
  labs(x='',y='Log2FC module score(Stress / Metallothionein)')+scale_y_continuous(expand = c(0, 0))+
  geom_hline(yintercept = 1,linetype='dashed')
ggsave('2.epithelial_all/Barplot_module_annotation_3_log2FC.pdf', height = 4,width = 5)




module_anno=read.xlsx('/gpfs/gsfs12/users/lium9/10.geneModule_detection_scRNA/2.epithelial_all/cluster_anno_tumor.xlsx')


a=cbind(plot.d[paste0('cluster_',1:32),],module_anno)
b=a%>%
  group_by(Anno_sub)%>%
  summarise(mean_v=mean(EMT),
            sd=sd(mean(EMT)))

ggplot(a,aes(Anno_sub,EMT))+
  geom_boxplot()+
  theme_classic()

ggplot(b,aes(Anno_sub,mean_v))+
  geom_bar(stat = 'identity')+
  theme_classic()


#============================================
plot.d1=plot.d%>%
  filter(value>0)%>%
  group_by(new_clusters,variable) %>%
  summarise(ncell=n(),
            .groups = 'keep')

plot.d1$module.anno='unassigned'
for (x in module.anno$moduleID){
  m=module.anno %>%filter(moduleID==x) %>% pull(anno)
  plot.d1$module.anno[plot.d1$variable==x]<-m
}
table(plot.d1$module.anno)

plot.d1=plot.d1[,c(1,3,4)] %>%
  pivot_wider(names_from = 'module.anno',values_from = 'ncell') %>%
  as.data.frame()
rownames(plot.d1)=plot.d1$new_clusters

rowSums(plot.d1[paste0('cluster_',1:32),c(2,3,5:11)],na.rm=T) %>% sort()

#rm cluster 20 32 22 27 25due to low sum number
my_break=c(seq(-3.5,0,0.01),seq(0.01,3.5,0.01))
p=pheatmap::pheatmap(plot.d[paste0('cluster_',c(1:19,21,23:24,26,28:31)),c(2,3,5:11)],
                     scale = 'row',
                     main='module score',
                     display_numbers = T,
                     color = colorRampPalette(c('blue','white','red'))(length(my_break)),
                     breaks = my_break)
ggsave('2.epithelial_all/Heatmap_for_module_annotation_2.1.pdf',p$gtable,
       height = 7,width = 7,
       limitsize = FALSE)


plt.d=plot.d
plt.d$`Hep-like`=ifelse(plt.d$new_clusters %in% paste0('cluster_',c(20 ,32 ,22 ,27 ,25)),
                        plt.d$`Hep-like`,0)
p=pheatmap::pheatmap(plt.d[,-1],
                     scale = 'row',
                     main='module score',
                     display_numbers = T,
                     color = colorRampPalette(c('blue','white','red'))(100))

#####!!!!!!!!!!!!!!!!
rowSums(plot.d[paste0('cluster_',1:32),c(2,3,5:11)]) %>% sort()

#cluster_20 cluster_32 cluster_22 cluster_27 cluster_25 cluster_31  cluster_7 cluster_26  cluster_6 cluster_14 cluster_23 
#0.00       0.00      14.22      37.89      41.36     232.27     238.24     360.98     370.21     492.11     831.02 
#cluster_10 cluster_24 cluster_28 cluster_30 cluster_13 cluster_17  cluster_5  cluster_8 cluster_11  cluster_9 cluster_29 
#1192.53    1213.99    1344.24    2044.82    2372.58    3457.60    3465.51    3836.08    3839.44    6417.52    6506.92 
#cluster_19 cluster_12 cluster_15 cluster_21 cluster_18  cluster_4  cluster_1 cluster_16  cluster_3  cluster_2 
#16565.16   33834.58   39655.63   67247.37  108562.00  207859.70  212324.04  221343.23  233429.58  308181.66 


#========================================================================================
#annotate each cluster by modules
#========================================================================================

module_anno=read.xlsx('/gpfs/gsfs12/users/lium9/10.geneModule_detection_scRNA/2.epithelial_all/cluster_anno_tumor.xlsx')


mtable=sc_spatial_obj_epithelial@meta.data
mtable$cluster_anno=''


for(x in module_anno$cluster) {
  mtable$cluster_anno[mtable$new_clusters==x]<- module_anno[module_anno$cluster==x,]$label
}
table(mtable$cluster_anno)
unique(mtable$cluster_anno)

mtable$subType=''

for(x in module_anno$cluster) {
  mtable$subType[mtable$new_clusters==x]<- module_anno[module_anno$cluster==x,]$anno
}

mtable$anno_sub=''

for(x in module_anno$cluster) {
  mtable$anno_sub[mtable$new_clusters==x]<- module_anno[module_anno$cluster==x,]$Anno_sub
}
table(mtable$anno_sub)
unique(mtable$anno_sub)
table(mtable$cluster_anno,mtable$anno_sub)

save(mtable,file='2.epithelial_all/mtable_epithelial.rdata')

all.equal(rownames(mtable),rownames(sc_spatial_obj_epithelial@meta.data))
sc_spatial_obj_epithelial@meta.data=mtable

DimPlot(sc_spatial_obj_epithelial,raster = F,label = F,group.by = 'cluster_anno',
        cols = c('red','blue','orange','green','pink',
                 'purple','magenta','darkgreen','yellow','cyan','black','cyan3',
                 'aquamarine','antiquewhite','cadetblue1','navajowhite1','gold','tan1',
                 'gold','olivedrab1','lightsalmon','mediumorchid1','palegreen','rosybrown1','salmon1',
                 'pink1','plum1','thistle1','slategray1','purple1','pink','red','blue','orange',
                 'purple','lightblue','green','steelblue','darkgreen','yellow',
                 'yellowgreen','grey','cyan','violet','skyblue','cyan3',
                 'navajowhite1','gold','tan1',
                 'gold','olivedrab1','palegreen','rosybrown1',
                 'plum1','thistle1','slategray1'))

ggsave('2.epithelial_all/Umap_byStatus.png',height = 16,width = 20)

DimPlot(sc_spatial_obj_epithelial,raster = F,label = T,group.by = 'subType',
        cols = c('lightgreen','green','steelblue','red','pink','yellow',
                 'yellowgreen','orange','cyan','violet','skyblue','lightgoldenrodyellow','cyan3',
                 'aquamarine','antiquewhite','cadetblue1','navajowhite1','gold','tan1',
                 'gold','olivedrab1','lightsalmon','mediumorchid1','palegreen','rosybrown1','salmon1',
                 'pink1','plum1','thistle1','slategray1','darkgreen','purple1'))
ggsave('2.epithelial_all/Umap_bysubType.png',height = 16,width = 20)

saveRDS(sc_spatial_obj_epithelial,file='2.epithelial_all/sc_spatial_obj_epithelial.RDS')


table(sc_spatial_obj_epithelial@meta.data$CellType_assigned_v3)
#Epithelial Tumorcells 
#159694     913935 
sc_spatial_obj_epithelial=readRDS('2.epithelial_all/sc_spatial_obj_epithelial.RDS')
save(mtable,file='2.epithelial_all/mtable_epithelial.rdata')
load('2.epithelial_all/mtable_epithelial.rdata')

table(mtable$CellType_assigned_v3)
table(mtable$anno_sub)
