suppressPackageStartupMessages(library(openxlsx))
suppressPackageStartupMessages(library(Seurat))      
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(glmGamPoi))
suppressPackageStartupMessages(library(future))
suppressPackageStartupMessages(library(Hmisc))
suppressPackageStartupMessages(library(patchwork))
library(ggnewscale)
library(ggSCvis)
library(ggsankey)
library(dplyr)

options(scipen = 999,digits = 4)
options(future.globals.maxSize= 38912896000)
theme_custom <- theme(text = element_text(size=10,color='black',family="sans",face = "plain"),
                      #panel.grid.major = element_blank(),
                      #panel.grid.minor = element_blank(),
                      axis.text.x   = element_text(size=10,color='black',hjust = 1,vjust = 0.5,angle = 90),
                      axis.text.y   = element_text(size=10,color='black'),
                      axis.title.x  = element_text(size=10,color='black'),
                      axis.title.y  = element_text(size=10,color='black'),
                      axis.title = element_text(size=10,color='black',face = "plain"),
                      plot.title = element_text(size=10,color='black',face = "plain"),
                      legend.text= element_text(size=10),
                      legend.title= element_text(size=10))

dir.create('/gpfs/gsfs12/users/lium9/5.CosMx_res/7.Niche_explore_byGeneModules/0.tumor_cells')


#=========================================================================
#load cell type/ subtype proportion data
#=========================================================================

mtable=readRDS('6.spatial_CCC_res/mtable.RDS')
mtable$subType=paste0(mtable$CellType_assigned_v3,':',
                      mtable$subType)
table(mtable$CellType_assigned_v3)
mtable_tumor=mtable[mtable$CellType_assigned_v3=='Tumorcells',]
dim(mtable_tumor)
table(mtable_tumor$subType)

matx_raw=readRDS('4.Identify_niche/40/rawCount_matx.RDS')
matx_raw=matx_raw[['RNA']]@counts
matx_raw[1:4,1:4]
dim(matx_raw) #145 2243189
matx_raw_tumor=matx_raw[,mtable_tumor$cell_id]
dim(matx_raw_tumor) #145 791541


unique(mtable$CellType_assigned_v3)
rownames(matx_raw)
#############add cell type info
ct_mat=lapply(unique(mtable$CellType_assigned_v3),function(x) {
  subtype_l=mtable[mtable$CellType_assigned_v3==x,]$label %>%
    as.character() %>% unique()
  subtype_l=intersect(subtype_l,rownames(matx_raw_tumor))
  colSums(matx_raw_tumor[subtype_l,])
}) %>% bind_rows() 
ct_mat=as.matrix(ct_mat)

rownames(ct_mat)<-unique(mtable$CellType_assigned_v3)
dim(ct_mat)
ct_mat[1:4,1:4]
#############add cell state info
head(mtable$subType)

state_mat=lapply(unique(mtable$subType),function(x) {
  message(x)
  subtype_l=mtable[mtable$subType==x,]$label %>%
    as.character() %>% unique()
  subtype_l=intersect(subtype_l,rownames(matx_raw_tumor))
  if(length(subtype_l)==1){
    matx_raw_tumor[subtype_l,]
  }else{
    if(length(subtype_l)>0) {colSums(matx_raw_tumor[subtype_l,]) }
  }
  
}) %>% bind_rows() 

state_mat=as.matrix(state_mat)
rownames(state_mat)<-unique(mtable$subType)
dim(state_mat)
state_mat[1:4,1:4]



ct_mat.fraction=apply(ct_mat,1,function(x) x/colSums(ct_mat))  %>%
  t()#change to proportion of the niche
colSums(ct_mat.fraction) %>%
  head()
ct_mat.fraction[1:4,1:4]

state_mat.fraction=apply(state_mat,1,function(x) x/colSums(state_mat))  %>%
  t()#change to proportion of the niche
colSums(state_mat.fraction) %>%
  head()
state_mat.fraction[1:4,1:4]



matx_raw_tumor[1:4,1:4]
matx_raw_tumor.fraction=apply(matx_raw_tumor,1,function(x) x/colSums(matx_raw_tumor)) %>%
  t()#change to proportion of the niche
colSums(matx_raw_tumor.fraction) %>%
  head()
matx_raw_tumor.fraction[1:4,1:4]


save(state_mat,state_mat.fraction,
        ct_mat,ct_mat.fraction,
        matx_raw_tumor,matx_raw_tumor,
        file='7.Niche_explore_byGeneModules/0.tumor_cells/Data_info.rdata')

#=========================================================================
#create seurat object for niche information of tumor cells
#=========================================================================

my_mat=rbind(ct_mat,state_mat,matx_raw_tumor)
dim(my_mat)#225 791541
my_mat[1:4,1:4]

my_mat.fraction=rbind(ct_mat.fraction,state_mat.fraction,matx_raw_tumor.fraction)
dim(my_mat.fraction)#225 791541
my_mat.fraction[1:4,1:4]

###################filter cells
my_mat=my_mat[rowSums(my_mat)>=100,]
my_mat=my_mat[,colSums(my_mat)>=15]
dim(my_mat) #218 790337

all.equal(rownames(mtable_tumor[colnames(my_mat),]),
          colnames(my_mat))
		  
nn_obj_tumor<- CreateSeuratObject(counts = my_mat,meta.data = mtable_tumor[colnames(my_mat),])
nn_obj_tumor@assays$RNA$data<-my_mat.fraction[,colnames(my_mat)]
VariableFeatures(nn_obj_tumor)<-rownames(nn_obj_tumor)
nn_obj_tumor=ScaleData(nn_obj_tumor)


#==============================
#perform clustering analysis
#==============================

nn_obj_tumor <- RunPCA(nn_obj_tumor, npcs = 50)

ElbowPlot(nn_obj_tumor,ndims = 50)

nn_obj_tumor <- FindNeighbors(nn_obj_tumor, reduction = "pca", dims = 1:10)
nn_obj_tumor <- FindClusters(nn_obj_tumor, resolution = 0.6)
nn_obj_tumor <- RunUMAP(nn_obj_tumor, dims = 1:10)

nn_obj_tumor$subType=gsub('Tumorcells:','',nn_obj_tumor$subType)
saveRDS(nn_obj_tumor,file='7.Niche_explore_byGeneModules/0.tumor_cells/nn_obj_tumor.RDS')


table(nn_obj_tumor$seurat_clusters)
DimPlot(nn_obj_tumor,raster = F,label = T,label.size = 15,
        cols = c(randomcoloR::distinctColorPalette(100)))
ggsave(paste0('7.Niche_explore_byGeneModules/0.tumor_cells/Umap_bycluster.png'),height = 24,width = 32)

DimPlot(nn_obj_tumor,raster = F,group.by = 'orig.ident',label = T,
        cols = c('red','yellow','green','blue','orange','pink','lightblue',
                 'grey','magenta','yellowgreen','purple','aquamarine','chocolate','cyan'))
ggsave(paste0('7.Niche_explore_byGeneModules/0.tumor_cells/Umap_bypatient.png'),height = 6,width = 8)

DimPlot(nn_obj_tumor,raster = F,group.by = 'sample_id',label = T,
        cols = c('red','yellow','green','blue','orange','pink','lightblue',
                 'grey','magenta','yellowgreen','purple','aquamarine','chocolate','cyan'))
ggsave(paste0('7.Niche_explore_byGeneModules/0.tumor_cells/Umap_bysample.png'),height = 6,width = 8)


#==============================
#check state/cell composition for each niche
#==============================
mtable_tmp=nn_obj_tumor@meta.data
load('4.Identify_niche/mtable_all.rdata')
table(mtable_tmp$seurat_clusters)
table(mtable_tmp$subType) %>% sort()

plt.d %>%
  reframe(value=sum(value),
            .by = clusters)

state_compo=lapply(unique(mtable_tmp$seurat_clusters),
                  function(x) {
                    cds=mtable_tmp[mtable_tmp$seurat_clusters==x,]$cell_id
                    tmp=state_mat.fraction[,cds]
                    rowMeans(tmp)
                  }) %>%
  bind_rows() %>% as.data.frame()
rownames(state_compo)<-paste0('c',unique(mtable_tmp$seurat_clusters))
state_compo=state_compo[,sort(colnames(state_compo))]

plt.d2=cor(t(state_compo),method = 'pearson')
p=pheatmap::pheatmap(plt.d2,
                     display_numbers = T,
                     color = colorRampPalette(c('white','white','grey','orange','yellow','red'))(100))

p=pheatmap::pheatmap(state_compo,scale = 'none',
                     cluster_cols = F,
                     color = colorRampPalette(c('white','darkgreen','green','yellowgreen','yellow','orange','red','darkred'))(100),
                     border_color = NA)


plt.d=state_compo 
plt.d$clusters=rownames(plt.d)
plt.d=reshape2::melt(plt.d)
plt.d$clusters=factor(plt.d$clusters,levels =rev(paste0('c',niche_anno$cluster)))
plt.d$cellType=unlist(lapply(as.character(plt.d$variable),function(x) unlist(strsplit(x,split = ':'))[1]))
plt.d$variable=lapply(as.character(plt.d$variable),function(x) unlist(strsplit(x,split = ':'))[2])%>% unlist()


p2=ggplot(plt.d %>% filter(value>=0.01),
          aes(variable,clusters,color=value,size=value))+
  geom_point()+
  scale_color_gradientn(colors = c('black','blue',
                                   'green','yellow','orange','red','#C4452E','#AA3538','red4','red4'))+
  scale_size_continuous(breaks=c(0.2,0.4,0.6,0.8), limits = c(0.01,1),
                        range = c(0,8))+
  theme_bw()+#scale_size_area()+
  theme_custom+
  facet_grid(.~cellType,scales = 'free',space = 'free')
p2
ggsave('7.Niche_explore_byGeneModules/0.tumor_cells/Niche_compos_dotplot.pdf',height =7,width = 8)



cell_compo=lapply(unique(mtable_tmp$seurat_clusters),
                  function(x) {
                    cds=mtable_tmp[mtable_tmp$seurat_clusters==x,]$cell_id
                    tmp=ct_mat.fraction[,cds]
                    rowMeans(tmp)
                  }) %>%
  bind_rows() %>% as.data.frame()
rownames(cell_compo)<-paste0('c',unique(mtable_tmp$seurat_clusters))

plt.d2=cell_compo 
plt.d2$clusters=rownames(plt.d2)
plt.d2=reshape2::melt(plt.d2)

plt.d2$clusters=factor(plt.d2$clusters,levels =levels(plt.d$clusters))

p1=ggplot(plt.d2,aes(variable,clusters,color=value,size=value))+
  geom_point()+
  scale_color_gradientn(colors = c('black','blue',
                                   'green','yellow','orange','red','#C4452E','#AA3538','red4','red4'))+
  scale_size_continuous(breaks=c(0.2,0.4,0.6,0.8), limits = c(0.01,1),range = c(0,8))+
  theme_bw()+#scale_size_area()+
  theme_custom
p1
ggsave('7.Niche_explore_byGeneModules/0.tumor_cells/Niche_compos_dotplot.pdf',height =6,width = 3.5)

#===============================
#load niche annotation
#===============================

niche_anno=read.xlsx('7.Niche_explore_byGeneModules/0.tumor_cells/Niche_annotation.xlsx')

nn_obj_tumor$niche_anno='unassigned'
for(x in 0:21){
  m=niche_anno[niche_anno$cluster==x,]$anno
  message(m)
  nn_obj_tumor$niche_anno[nn_obj_tumor$seurat_clusters==x]<-m
}
table(nn_obj_tumor$seurat_clusters,nn_obj_tumor$niche_anno)

mycolor=c('red','lightblue','yellow','orange','green',
          'pink','cyan','purple','magenta','yellowgreen','#8C4F7B',
          '#1E9082','#C92127','chocolate',randomcoloR::distinctColorPalette(30))


DimPlot(nn_obj_tumor,raster = F,label = T,group.by = 'niche_anno',
        cols = alpha(mycolor,0.001),pt.size = 0.01)+NoLegend()


ggsave(paste0('7.Niche_explore_byGeneModules/0.tumor_cells/Umap_byniche_anno.jpg'),height =20,width = 21,
       dpi=300,quality=30)

#=========================================
#check SNM composition sample-wise
#========================================
mtable_tmp=nn_obj_tumor@meta.data
plt.d1=as.data.frame(table(mtable_tmp$sample_id,mtable_tmp$niche_anno))

plt.d0=as.data.frame(pivot_wider(plt.d1,names_from = Var2,values_from = Freq))
rownames(plt.d0)<-plt.d0$Var1
plt.d0=plt.d0[,-1]
plt.d0=apply(plt.d0,1,function(x) x/sum(x)) 
p=pheatmap::pheatmap(plt.d0,
                     clustering_method = 'ward.D2',
                     clustering_distance_cols = 'correlation',
                     clustering_distance_rows = 'correlation',
                     color = colorRampPalette(c('white',
                                                'red'))(100))

colnames(plt.d0)[p$tree_col$order]

plt.d1$Var1=factor(plt.d1$Var1,levels = colnames(plt.d0)[p$tree_col$order])
plt.d1$Var2=factor(plt.d1$Var2,levels = rownames(plt.d0)[p$tree_row$order])
my_color<- c("#d62728", "#ff7f0e", "#7f7f7f",# 2
             "#1f77b4", "#e377c2", "#2ca02c",  "#aec7e8",  "#9467bd",  "#bcbd22",  "#17becf",  "#98df8a", # 10
             "#ffbb78",  "#8c564b", "#ff9896",   "#c5b0d5",  "#c49c94" ,  'white'
)


p2=ggplot(plt.d1 ,aes(Var1,Freq,fill=Var2))+
  geom_bar(stat = 'identity',position = 'fill')+
  scale_fill_manual(values = my_color)+
  theme_bw()+
  theme(axis.text.x = element_text(hjust = 1,vjust = 0.5,angle = 90))

patchwork::wrap_plots(list(p$gtable,p2),ncol = 1)

ggsave('7.Niche_explore_byGeneModules/0.tumor_cells/SNM_composition_bysample.pdf',height = 7,width = 6)

