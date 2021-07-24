#  .libPaths("/home/shiny/rlibs")
#shiny: was shiny_0.12.2


#load("data/plotme.rda") #loads scaled data, required for tSNE
#load("data/001_clusterings.rda")

# load("data/LCM.rda")
# load("data/001_limma.rda")
# filterInfo$Sample.type[filterInfo$Sample.type %in% c("BIG VESSEL","ARTERIES SMALL","ARTERIES LOW")] <- "ARTERIES"
#Pos_seu<-readRDS("Data/BM_Mofa.rds")
#Idents(Pos_seu)<-Pos_seu$Prediction_All
#WhichCells(Luca_small,idents = 9,expression = ds =='U1')




require(ggplot2)
require(reshape2)
require(plyr)
require(gridExtra)
require(grid)
require(DT)
require(Seurat)
require(ggrepel)
require(RColorBrewer)
require(dplyr)
require(plotly)
require(shinycustomloader)
require(aws.s3)
require(future)
require(shinyBS)
#require(minio.s3)

plan("multiprocess", workers = 4)
options(shiny.maxRequestSize = 3000*1024^2)
#require(minio.s3)


load("Data/Manuscript.rda")
is.integer0 <- function(x)
{
  is.integer(x) && length(x) == 0L
}


g_legend <- function(a.gplot){ 
  tmp <- ggplot_gtable(ggplot_build(a.gplot)) 
  leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box") 
  legend <- tmp$grobs[[leg]] 
  legend
} 

#   
# otsu <- function(h) {
#     total = sum(h$counts)
#     sumB = 0;
#     wB = 0;
#     maximum = 0.0;
#     sum1 <- 0
#     for (j in 1:(length(h$breaks)-1)) {
#       sum1 <- sum1 + h$breaks[j] * h$counts[j]
#     }
#     for (ii in 1:(length(h$breaks)-1)) {
#       wB = wB + h$counts[ii]
#       wF = total - wB;
#       if (wB == 0 || wF == 0) next;
#       sumB = sumB +  h$breaks[ii] * h$counts[ii];
#       mF = (sum1 - sumB) / wF;
#       between = wB * wF * ((sumB / wB) - mF) * ((sumB / wB) - mF);
#       if ( between >= maximum ){
#         level = h$breaks[ii];
#         maximum = between;
#       }
#     }
#     return(level)
# }

# 
# Pos_seu<-readRDS("Data/BM1.rds")
# OtsuTresh<-NULL
# for(i in rownames(Pos_seu@assays$AB@data))
# {
#   file <- try(otsu(hist(Pos_seu@assays$AB@data[i,],breaks=100)))
#   if (class(file) == 'try-error') {
#     OtsuTresh[i]<-0
#   }
#   else{OtsuTresh[i]<-file}
# 
# }
# BM1<-Pos_seu
# OtsuTresh_BM1<-OtsuTresh
# rm(Pos_seu)
# rm(file)
# rm(i)
# rm(OtsuTresh)
# save.image('Data/BM1.rda')


# Pos_seu<-readRDS("Data/BM_Mofa.rds")
# Idents(Pos_seu)<-Pos_seu$Prediction_All
# OtsuTresh<-NULL
# for(i in rownames(Pos_seu@assays$AB@data))
# {
#   file <- try(otsu(hist(Pos_seu@assays$AB@data[i,],breaks=100)))
#   if (class(file) == 'try-error') {
#     OtsuTresh[i]<-0
#   }
#   else{OtsuTresh[i]<-file}
# 
# }
# 
# BM123<-Pos_seu
# OtsuTresh_BM123<-OtsuTresh
# rm(Pos_seu)
# rm(file)
# rm(i)
# rm(OtsuTresh)
# save.image('Data/BM_123.rda')
# 
# BM1@meta.data$Cell_Type3<-factor(x = BM1@meta.data$Cell_Type3, levels =  order$X1)
# Idents(BM1)<-BM1@meta.data$Cell_Type3
# plot<-DimPlot(BM1, reduction = "MOFAUMAP",label = T)+NoLegend()
# BM1 <- CellSelector(plot = plot, object = BM1, ident = "Doublet and Triplets")
# BM1<-subset(BM1,idents = c("Doublet and Triplets","Doublet T and Neutrophils"),invert=T)
# 
# 
# BM123@meta.data$Prediction_All<-factor(x = BM123@meta.data$Prediction_All, levels =  order$X1)
# Idents(BM123)<-BM123@meta.data$Prediction_All
# DimPlot(BM123, reduction = "MOFAUMAP",label = T)+NoLegend()
# save.image('Data/BM_123.rda')

# s3load("Luca.rda", bucket = "triana-shiny/SpaceM",base_url="s3.embl.de",key="triana-shiny",secret= "ammdD0s8b61RHUnTOtzC8u8uc2GfOKAI",use_https=TRUE,region = "", check_region = F, verbose = T)
# 
# Manuscript_small@reductions$umap<-Manuscript_small@reductions$UMAP.INTEGRATED
# Manuscript_small
# Manuscript<-DietSeurat(
#   Manuscript_small,
#   counts = F,
#   data = TRUE,
#   scale.data = FALSE,
#   features = NULL,
#   assays = "RNA",
#   dimreducs = "umap",
#   graphs = NULL
# )
# 
# BM_All<-Manuscript
# rm(Healthy)
# BM_All2<-BM_All
# rm(BM_All)
# Manuscript$Batch<-Manuscript$ds
# save(Manuscript,file = 'Data/Manuscript.rda')

#Miniexample
# Manuscript$UMAPx<-Manuscript@reductions$umap@cell.embeddings[,1]
# Manuscript$UMAPy<-Manuscript@reductions$umap@cell.embeddings[,2]
# write.csv(Manuscript@meta.data[1:100,],file = "metadata_example.csv")
# write.csv(Manuscript@assays$RNA[,1:100],file = "matrix_example.csv")
