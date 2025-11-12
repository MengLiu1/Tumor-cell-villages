library(Seurat)
library(data.table)
library(tidyverse)
library(harmony)
library(dbscan)
library(Hmisc)

#=======================================================
#load data
#=======================================================

seuratObj_village=readRDS('Dist_40/SeuratObj_community_Dist_40.RDS')
table(seuratObj_village$seurat_clusters)

mtable_village=seuratObj_village@meta.data
mtable_village$village=paste0('village_',as.numeric(as.character(mtable_village$seurat_clusters))+1)
table(mtable_village$village)
mtable_village=mtable_village %>% filter(village %in% paste0('village_',1:8))
table(mtable_village$village)
#village_1 village_2 village_3 village_4 village_5 village_6 village_7 village_8 
#151671    142594    138786    119110     70611     57812     53414     49960 


Niche_info=readRDS('Niche_cell_list_byvillage.RDS')
tmp=lapply(paste0('village_',1:8),function(x) {
  message(x)
  lapply(names(Niche_info),function(y) {
    Niche_info[[y]][[x]]
  })%>%unlist() %>% unique()
})
names(tmp)<-paste0('village_',1:8)
Niche_info<- tmp


load('4.Identify_niche/mtable_all.rdata')
table(mtable$CellType_assigned_v3)
#B-cell        CAF Epithelial     T-cell        TAM        TEC Tumorcells 
#66683     357562     281437     110003     465537     176226     792192 


#=======================================================
#select observed cell type within 40 um
#=======================================================

my_v='village_8'
my_type='CAF'
n_cases=1000
iteration=1000

for (my_v in paste0('village_',1:8)) {
  message(my_v)
  database_tumor=mtable_village%>%
    filter(village==my_v)%>%
    pull(cell_id)
  query_tumor=database_tumor#sample(database_tumor,5000,replace = F)
  
  query_tumor_sample=mtable_village%>%
    filter(cell_id %in% query_tumor)%>%
    pull(sample_id) %>%
    unique()
  cat(query_tumor_sample,'\n')
  
  #include observed cells
  for (my_type in c('CAF','TAM','TEC','T-cell','B-cell')) {
    message(my_type)
    cells_selected=lapply(query_tumor_sample,function(x) {
      message(x)
      tmp_niche=readRDS(paste0('4.Identify_niche/detailed_Niche_info_40/',x,'_40_cellComposition_niche.RDS'))
      tmp_cell_id=intersect(names(tmp_niche),query_tumor)
      lapply(tmp_cell_id,function(c){
        observed_tmp=tmp_niche[[c]] %>%
          filter(grepl(my_type,label)) %>%
          pull(cell_id) 
        if(length(observed_tmp)==0) {
          a=NA
        }else{
          a=sample(observed_tmp,1,replace = F)
        }
        data.frame(query_tumor=c,observed_neighbor=a)
      }) %>%bind_rows() %>%as.data.frame()
    })%>%bind_rows() %>%as.data.frame()
    
    cells_selected=na.omit(cells_selected)
    
    if(nrow(cells_selected)>5000){
      print('Enough observation. Continue!')
      background_cell=mtable %>%
        filter(cell_id %nin% Niche_info[[my_v]]) %>%
        filter(CellType_assigned_v3=='Tumorcells') %>% #!!!!!!!!!!!!!my_type for random neighbors
        pull(cell_id)
      
      
      cells_selected=lapply(1:iteration,function(i) {
        cells_tmp=cells_selected[sample(1:nrow(cells_selected),n_cases,replace = F),]
        background_type<-sample(background_cell,n_cases,replace=F)
        cells_tmp[,'background']<- background_type
        cells_tmp[,'iteration']<-paste0('Iter',i)
        cells_tmp
      })
      names(cells_selected)<-paste0('Iter',1:1000)
      
      save(cells_selected,
           file = paste0('10.gene_codependency_of_tumor_tme/cells_selected_40um/',
                         my_v,':',my_type,'_case1000iteration1000.rdata'))
    }else{
      print('Not enough observation. Skip!')
    }
    
  }
}


#=================================================================================
#plot gene correlation 
#=======================================================================================

my_files=list.files(path = '10.gene_codependency_of_tumor_tme/Random_neighbor/cor_res_40um',
                    pattern = 'cor.RDS')
my_files <- gsub('cor.RDS','',my_files,fixed = T)
my_files

my_list=lapply(paste0('village_',1:8),function(x) {
  my_files[grepl(x,my_files)] %>%
    lapply( function (i) unlist(strsplit(i,split=':'))[2]) %>%
    unlist()
  
})
names(my_list)<-paste0('village_',1:8)
my_list


mycolor=c(rep('red',1000),rep('lightgrey',1000))
names(mycolor)<-c(paste0('observed_Iter',1:1000),paste0('background_Iter',1:1000))


my_v='village_8'
my_type='CAF'
for (my_v in paste0('village_',1:8)){
  ps=lapply(my_list[[my_v]],function(my_type){
    message(my_type)
    cor_matx=readRDS(paste0('7.Niche_explore_byGeneModules/10.gene_codependency_of_tumor_tme/Random_neighbor/cor_res_40um/',
                            my_v,':',my_type,'cor.RDS'))
    cor_matx$plt_label=paste0(cor_matx$label,'_',cor_matx$iteration)
    p=ggplot(cor_matx,aes(correlation,color=plt_label))+
      geom_density(show.legend = F)+
      scale_color_manual(values = mycolor)+
      theme_classic()+
      labs(title = paste0(my_v,':',my_type))+
      geom_vline(xintercept = 0,linetype='dashed')
    p
  })
  
  Reduce('+',ps)+patchwork::plot_layout(ncol = 2)
  ggsave(paste0('10.gene_codependency_of_tumor_tme/',
                my_v,'_cor_distribution.pdf'))
}



#=================================================================================
#calculate p-values for gene correlation 
#=======================================================================================

my_path='10.gene_codependency_of_tumor_tme/Random_neighbor/cor_res_40um_w_pvalues'
my_files=list.files(path = my_path)
my_files

myf="village_8:CAF_CorrPvalue.RDS"

cor_tables=lapply(my_files,function(myf){
  message(myf)
  my_cor_table=readRDS(paste0(my_path,'/',myf))
  
  my_cor_table=my_cor_table %>%
    mutate(label=ifelse(pvalue<0.05 & cor_mean>=0.15,'positive',
                        ifelse(pvalue<0.05 & cor_mean<= -0.15, 'negative', 'none')))
  cat(table(my_cor_table$label))
  cat('\n')
  return(my_cor_table)
}) 

names(cor_tables)<-gsub('_CorrPvalue.RDS','',my_files)
saveRDS(cor_tables,file=paste0(my_path,'/CorrPvalue_tables.RDS'))


cor_tables=readRDS(paste0(my_path,'/CorrPvalue_tables.RDS'))


#####plot highly correlated gene pairs
cor_table_idx=names(cor_tables)
type_list=c('CAF','TAM','TEC','T-cell','B-cell')

mycolor=c('cyan2','lightgrey','magenta2')
names(mycolor)<-c('negative','none','positive')

my_type='CAF'
for (my_type in type_list) {
  message(my_type)
  tmp_cor_table=cor_table_idx[grepl(my_type,cor_table_idx)]
  
  ps=lapply(tmp_cor_table,function(x){
    message(x)
    my_v=unlist(strsplit(x,split = ':'))[1]
    my_type=unlist(strsplit(x,split = ':'))[2]
    
    tmp_table=cor_tables[[x]]
    tmp_table$p.adjust=p.adjust(tmp_table$pvalue,method = 'fdr')
    tmp_table$text_label=ifelse(tmp_table$label=='none',NA,tmp_table$gene_pair)
    
    p=ggplot(tmp_table,aes(cor_mean,-log10(pvalue),color=label))+
      geom_point()+
      ggrepel::geom_text_repel(aes(y =-log10(pvalue), label = text_label), 
                               size = 3, min.segment.length = 0, box.padding = 0.5) +
      theme_classic()+
      scale_color_manual(values=mycolor)+
      #scale_y_sqrt()+
      geom_vline(xintercept = c(-0.1,0.1),linetype='dashed')+
      geom_hline(yintercept = c(-log10(0.05)),linetype='dashed')+
      labs(title = x)
    return(p)
  })
  Reduce('+',ps)+patchwork::plot_layout(ncol = 3)
  ggsave(paste0('10.gene_codependency_of_tumor_tme/Random_neighbor/TopCorrelation_',
                my_type,'.pdf'),height = 8,width = 16)
  
  
  }





