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
library(reticulate) 
np <-import("numpy")

#=================================================================================
#load data from GAT
#==============================================================

mtable_tumor=readRDS('7.Niche_explore_byGeneModules/0.tumor_cells/mtable_tumor.RDS')
table(mtable_tumor$sample_id)

max_dist=40
#load embedings files
myf1=paste0(max_dist,'/All_samples-dist',max_dist,'-128hidden-15output-3layer-2sample-100epoch-barcodes.npy')
bcd=np$load(myf1,allow_pickle=T)
myf2=paste0(max_dist,'/All_samples-dist',max_dist,'-128hidden-15output-3layer-2sample-100epoch-embedding.npy')
embd=np$load(myf2,allow_pickle=T)
myf3=paste0(x,'_cellIdIndex.csv')
cellid_index=read.csv(myf3)
cellid_index2=cellid_index$cell_id
names(cellid_index2)<- cellid_index$index
head(cellid_index2)
    
bcd=cellid_index2[bcd]
head(bcd)
    
rownames(embd)<-bcd



#========================================================================
#create seurat object
embd_mat=embd
all.equal(rownames(embd_mat),rownames(mtable_tumor))
dim(embd_mat)
dim(mtable_tumor)
a=intersect(rownames(mtable_tumor),rownames(embd_mat))
mtable_tumor=mtable_tumor[a,]
embd_mat=embd_mat[a,]
all.equal(rownames(embd_mat),rownames(mtable_tumor))
  
nn_obj=CreateSeuratObject(t(embd_mat),meta.data=mtable_tumor)
nn_obj[['RNA']]$scale.data=t(embd_mat)
VariableFeatures(nn_obj)<-rownames(nn_obj)
  
nn_obj
  
#========================================================================
#define neighborhoods

nn_obj=RunPCA(nn_obj)
ElbowPlot(nn_obj,ndims = 50)
  
nn_obj<-RunUMAP(nn_obj,dims = 1:10) 
nn_obj <- FindNeighbors(nn_obj, dims = 1:10)
nn_obj <- FindClusters(nn_obj, resolution=0.5)
cat(table(nn_obj$seurat_clusters),'\n')
  
DimPlot(nn_obj,group.by = 'sample_id')
DimPlot(nn_obj)
DimPlot(nn_obj,group.by = 'niche_anno')
