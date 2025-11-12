suppressPackageStartupMessages(library(openxlsx))
suppressPackageStartupMessages(library(Seurat))      
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(sctransform))
suppressPackageStartupMessages(library(glmGamPoi))
suppressPackageStartupMessages(library(future))
suppressPackageStartupMessages(library(Hmisc))
options(scipen = 999,digits = 4)
options(future.globals.maxSize= 38912896000)


#=====================================================================
#load spatial data
#=====================================================================
sc_spatial_obj_1H=readRDS('filteredSeuratObj_8samples.RDS')
sc_spatial_obj_1H
sc_spatial_obj_1H=NormalizeData(sc_spatial_obj_1H,scale.factor = 1000)


#=====================================================================
#load scRNA-seq data
#=====================================================================

sc_liver_obj_multiR_selected=readRDS('sc_liver_obj_multiR.RDS')
table(sc_liver_obj_multiR_selected$Type)
#B-cell            CAF  cholangiocyte    hepatocytes Malignant cell         T-cell            TAM            TEC 
#3138           1696            211            182           1574          10000           8632           1488 


#=====================================================================
#identify HVGs
#=====================================================================
sc_liver_obj_multiR_selected
sc_liver_obj_multiR_selected$data_type='singleCell'
sc_liver_obj_multiR_selected=FindVariableFeatures(sc_liver_obj_multiR_selected,
                                                  selection.method = 'vst',nfeatures = 15000)

sc_spatial_obj_1H
sc_spatial_obj_1H$data_type='singleCellSpatial'
sc_spatial_obj_1H=NormalizeData(sc_spatial_obj_1H)
sc_spatial_obj_1H=FindVariableFeatures(sc_spatial_obj_1H,
                                           selection.method = 'vst',
                                           nfeatures = 1000)


g=intersect(VariableFeatures(sc_spatial_obj_1H),
            VariableFeatures(sc_liver_obj_multiR_selected))

length(g) #652


#=====================================================================
#merge data
#=====================================================================

rawSeuratObj_merged <- merge(sc_liver_obj_multiR_selected, 
                             y = sc_spatial_obj_1H,
                             merge.data = TRUE, #merge both raw counts and normalized data
                             #add.cell.ids =c('singleCell','singleCellSpatial'),
                             project = "CosMx_mix")



#=====================================================================
#run PCA
#=====================================================================
VariableFeatures(rawSeuratObj_merged)<-g

rawSeuratObj_merged=ScaleData(rawSeuratObj_merged,
                              #features=g,
                              vars.to.regress = 'nFeature_RNA')
rawSeuratObj_merged  <- RunPCA(rawSeuratObj_merged)

ElbowPlot(rawSeuratObj_merged,ndims = 50)

#=====================================================================
#run harmony
#=====================================================================

rawSeuratObj_merged =RunHarmony(rawSeuratObj_merged ,
                                dims.use = 1:20,
                                lambda=1, #strength of remove batch
                                theta=2, #clusters diversity
                                group.by.vars='data_type',
                                plot_convergence=T)

rawSeuratObj_merged =RunUMAP(rawSeuratObj_merged ,
                             reduction = 'harmony',
                             dims = 1:20,
                             verbose = T
rawSeuratObj_merged  <- FindNeighbors(rawSeuratObj_merged , reduction = "harmony",dims = 1:20)
rawSeuratObj_merged  <- FindClusters(rawSeuratObj_merged , resolution=0.8)


table(rawSeuratObj_merged$seurat_clusters)
saveRDS(rawSeuratObj_merged ,'rawSeuratObj_merged.RDS')


#=====================================================================
#check UMAP distribution
#=====================================================================


DimPlot(rawSeuratObj_merged , raster = F,
        group.by = 'data_type',
        cols =c('red','blue') ,
        reduction = 'umap',label = F)
ggsave('QC_bysample/Umap_1H_bydatatype.png',height = 6,width = 8)



DimPlot(rawSeuratObj_merged , raster = F,
        reduction = 'umap',label = T)

ggsave('QC_bysample/Umap_1H_bycluster.png',height = 6,width = 8)



tmp=subset(rawSeuratObj_merged,data_type=='singleCell')
DimPlot(tmp, raster = F,
        group.by = 'Type',
        cols =c('red','blue','black','lightblue',
                'purple','yellow','pink','magenta',
                'grey','darkred') ,
        reduction = 'umap',label = F)
ggsave('QC_bysample/Umap_1H_bycelltype_ref.png',height = 6,width = 8)


#=====================================================================
#phenotyping of CosMx data based on scRNA-seq data
#=====================================================================
tmp$Type_v2= ifelse(tmp$Type %in% c('cholangiocyte','hepatocytes', 'Malignant cell'),
                    'Epithelial',tmp$Type)
table(tmp$Type_v2)



s_cluster_celltype=table(tmp$seurat_clusters,
                         tmp$Type_v2) %>%
  as.data.frame ()%>%  
  pivot_wider(values_from = Freq,names_from = 'Var2') %>%
  as.data.frame()

table(tmp$seurat_clusters)
s_cluster_celltype$Var1=as.numeric(as.character(s_cluster_celltype$Var1))


s_cluster_celltype$max_p=apply(s_cluster_celltype[,2:7],1,function(x) max(x)/sum(x)*100 )
s_cluster_celltype$sec_p=apply(s_cluster_celltype[,2:7],1,function(x) sort(x,decreasing = T)[2]/max(x)*100 )
s_cluster_celltype$nsum=apply(s_cluster_celltype[,2:7],1,function(x) sum(x) )

s_cluster_celltype$max_anno=apply(s_cluster_celltype[,2:7],1,
                                  function(x) colnames(s_cluster_celltype)[2:7][which.max(x)])
s_cluster_celltype$max_value=apply(s_cluster_celltype[,2:7],1,
                                   function(x) max(x))

s_cluster_celltype$celltype=ifelse(s_cluster_celltype$max_p>=50 & 
                                     s_cluster_celltype$sec_p <=50,
                                   s_cluster_celltype$max_anno,'unclassified')
s_cluster_celltype$celltype=ifelse(is.na(s_cluster_celltype$celltype),'unclassified',
                                   s_cluster_celltype$celltype)

write.xlsx(s_cluster_celltype,file='QC_bysample/stable_clusters_1H.xlsx')


rawSeuratObj_merged@meta.data$CellType_assigned = "unclassified"

for(j in unique(s_cluster_celltype$Var1)){
  cl_type = s_cluster_celltype[s_cluster_celltype$Var1==j,]; 
  rawSeuratObj_merged@meta.data$CellType_assigned[rawSeuratObj_merged@meta.data$seurat_clusters == j] = as.character(cl_type$celltype)
}

table(rawSeuratObj_merged$CellType_assigned)

#=====================================================================
#check results
#=====================================================================

tmp=subset(rawSeuratObj_merged,data_type=='singleCellSpatial')
table(tmp$seurat_clusters)
table(tmp$CellType_assigned)
#B-cell          CAF   Epithelial       T-cell          TAM          TEC unclassified 
#17245       106047       248861        24450       148675        17102            2 
DimPlot(tmp, raster = F,
        group.by = 'CellType_assigned',
        cols =c('red','blue','orange','lightblue',
                'purple','yellow',
                'grey') ,
        reduction = 'umap',label = F)
ggsave('QC_bysample/Umap_1H_bycelltype.png',height = 6,width = 8)

selected_marker=list(TAMs=c('CD68','CD63','AIF1','TYROBP'),
                    Epithelial=c('KRT7','TTR','FGG','APOA1'),
                    TECs=c('PECAM1','ENG','CDH5','FLT1'),
                    CAFs=c('COL1A2','COL3A1','COL6A3','COL6A1'),
                    Tcells=c('CD2','CD3D','CD3E','GZMK'),
                    Bcells=c('IGHG2','IGKC','IGHG1','IGHA1')
)

g=unlist(selected_marker) %>%as.character()

#g=intersect(c(genelist_cellmarkers_my$TAMs),rownames(tmp))
tmp2=subset(tmp,CellType_assigned!='unclassified')
DotPlot(tmp2,
        features=g,
        #cols = c('')
        group.by = 'CellType_assigned')+
  theme(axis.text.x = element_text(hjust = 1,vjust = 0.5,angle = 90))+
  scale_color_gradientn(colors = c('white','grey','grey','grey','yellowgreen','yellow','red','red'))

ggsave('QC_bysample/Dotplot_1H_marker.png',height = 3,width = 10)

DotPlot(tmp,
        features=g,)+
  theme(axis.text.x = element_text(hjust = 1,vjust = 0.5,angle = 90))+
  scale_color_gradientn(colors = c('white','grey','grey','grey','yellowgreen','yellow','red','red'))

ggsave('QC_bysample/1H/Dotplot_1H_marker_bycluster.png',height = 8,width = 10)



table(tmp$CellType_assigned)


#=====================================================================
#protein expr
#=====================================================================

plot.d=tmp@meta.data
plot.d$CellType_assigned_v2=plot.d$CellType_assigned
table(plot.d$CellType_assigned_v2)

plot.d=plot.d[plot.d$CellType_assigned_v2 !='unclassified',]
plot.d$CellType_assigned_v2=factor(plot.d$CellType_assigned_v2,
                                   levels = c("Epithelial" ,
                                              "T-cell","B-cell","TAM",
                                              "TEC","CAF"))


t.test(plot.d[plot.d$CellType_assigned_v2 %in% c('Epithelial'),'Mean.PanCK'],
            plot.d[plot.d$CellType_assigned_v2 %nin% c('Epithelial'),'Mean.PanCK'],
			alternative='greater')

t.test(plot.d[plot.d$CellType_assigned_v2 %in% c('T-cell','B-cell','TAM'),'Mean.CD45'],
            plot.d[plot.d$CellType_assigned_v2 %nin% c('T-cell','B-cell','TAM'),'Mean.CD45'],
			alternative='greater')

t.test(plot.d[plot.d$CellType_assigned_v2 %in% c('TAM'),'Mean.CD68'],
            plot.d[plot.d$CellType_assigned_v2 %nin% c('TAM'),'Mean.CD68'],
			alternative='greater')





ggplot(plot.d,aes(CellType_assigned_v2,Mean.PanCK,fill=CellType_assigned_v2))+
  stat_boxplot(geom = 'errorbar',width=.3)+
  geom_boxplot(width=.5,outlier.colour = NA,show.legend = F)+
  theme_bw()+labs(x='')+
  scale_fill_manual(values = c('red','lightblue',
                               'purple','yellow','pink','magenta',
                               'grey','darkred'))+
  theme(axis.text.x = element_text(hjust=1,vjust =.5,angle = 90))+
  ylim(0,6000)+
  geom_signif(y_position = c(5400), xmin = c(1), xmax = c(1),
              annotations = c("****"), tip_length = 0)+
  
  ggplot(plot.d,aes(CellType_assigned_v2,Mean.CD45,fill=CellType_assigned_v2))+
  stat_boxplot(geom = 'errorbar',width=.3)+
  geom_boxplot(width=.5,outlier.colour = NA,show.legend = F)+
  theme_bw()+labs(x='')+
  scale_fill_manual(values = c('red','lightblue',
                               'purple','yellow','pink','magenta',
                               'grey','darkred'))+
  theme(axis.text.x = element_text(hjust=1,vjust =.5,angle = 90))+
  ylim(0,600)+
  geom_signif(y_position = c(530), xmin = c(2), xmax = c(4),
              annotations = c("****"), tip_length = 0)+
  ggplot(plot.d,aes(CellType_assigned_v2,Mean.CD68,fill=CellType_assigned_v2))+
  stat_boxplot(geom = 'errorbar',width=.3)+
  geom_boxplot(width=.5,outlier.colour = NA,show.legend = F)+
  theme_bw()+labs(x='')+
  scale_fill_manual(values = c('red','lightblue',
                               'purple','yellow','pink','magenta',
                               'grey','darkred'))+
  theme(axis.text.x = element_text(hjust=1,vjust =.5,angle = 90))+
  ylim(0,2000)+
  geom_signif(y_position = c(1700), xmin = c(4), xmax = c(4),
              annotations = c("****"), tip_length = 0)

ggsave('QC_bysample/1H/Proteinexpr_1H.png',height = 5,width = 12)



ggplot(mtable,aes(CellType_assigned_v2,nCount_RNA))+
  stat_boxplot(geom = 'errorbar',width=.3)+
  geom_boxplot(width=.5,outlier.colour = NA,show.legend = F)+
  theme_bw()+labs(x='')+
  scale_fill_manual(values = c('red','lightblue',
                               'purple','yellow','pink','magenta',
                               'grey','darkred'))+
  theme(axis.text.x = element_text(hjust=1,vjust =.5,angle = 90))+
  ylim(0,1000)+
  ggplot(mtable,aes(CellType_assigned_v2,nFeature_RNA))+
  stat_boxplot(geom = 'errorbar',width=.3)+
  geom_boxplot(width=.5,outlier.colour = NA,show.legend = F)+
  theme_bw()+labs(x='')+
  scale_fill_manual(values = c('red','lightblue',
                               'purple','yellow','pink','magenta',
                               'grey','darkred'))+
  theme(axis.text.x = element_text(hjust=1,vjust =.5,angle = 90))+
  #ylim(0,600)+
  ggplot(mtable,aes(CellType_assigned_v2,nCount_falsecode))+
  stat_boxplot(geom = 'errorbar',width=.3)+
  geom_boxplot(width=.5,outlier.colour = NA,show.legend = F)+
  theme_bw()+labs(x='')+
  scale_fill_manual(values = c('red','lightblue',
                               'purple','yellow','pink','magenta',
                               'grey','darkred'))+
  theme(axis.text.x = element_text(hjust=1,vjust =.5,angle = 90))+
  ylim(0,25)+
  ggplot(mtable,aes(CellType_assigned_v2,nCount_negprobes))+
  stat_boxplot(geom = 'errorbar',width=.3)+
  geom_boxplot(width=.5,outlier.colour = NA,show.legend = F)+
  theme_bw()+labs(x='')+
  scale_fill_manual(values = c('red','lightblue',
                               'purple','yellow','pink','magenta',
                               'grey','darkred'))+
  theme(axis.text.x = element_text(hjust=1,vjust =.5,angle = 90))
#ylim(0,3)
ggsave('QC_bysample/1H/QC_clusters_1H_v2.png',height=7,width = 8)  

