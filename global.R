#  .libPaths("/home/shiny/rlibs")
#shiny: was shiny_0.12.2


#load("data/plotme.rda") #loads scaled data, required for tSNE
#load("data/001_clusterings.rda")

# load("data/LCM.rda")
# load("data/001_limma.rda")
# filterInfo$Sample.type[filterInfo$Sample.type %in% c("BIG VESSEL","ARTERIES SMALL","ARTERIES LOW")] <- "ARTERIES"
#Pos_seu<-readRDS("Data/BM_Mofa.rds")
#Idents(Pos_seu)<-Pos_seu$Prediction_All

options(stringsAsFactors = F)


require(ggplot2)
require(reshape2)
require(BIOMOD)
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
require(hypergate)
require(cowplot)
require(rpart)
require(rpart.plot)
require(tidyr)
require(aws.s3)
#require(minio.s3)


#get_bucket(bucket = 'triana-shiny',base_url="s3.embl.de",key="triana-shiny",secret= "ammdD0s8b61RHUnTOtzC8u8uc2GfOKAI",use_https=F,region = "", check_region = F, verbose = T)


s3load("BM_123.rda", bucket = "triana-shiny/SpaceM",base_url="s3.embl.de",key="triana-shiny",secret= "ammdD0s8b61RHUnTOtzC8u8uc2GfOKAI",use_https=F,region = "", check_region = F, verbose = T)
s3load("BM1.rda", bucket = "triana-shiny/SpaceM",base_url="s3.embl.de",key="triana-shiny",secret= "ammdD0s8b61RHUnTOtzC8u8uc2GfOKAI",use_https=F,region = "", check_region = F, verbose = T)
s3load("LUCA_small.rds", bucket = "triana-shiny/SpaceM",base_url="s3.embl.de",key="triana-shiny",secret= "ammdD0s8b61RHUnTOtzC8u8uc2GfOKAI",use_https=F,region = "", check_region = F, verbose = T)
s3load("Manuscript_small.rds", bucket = "triana-shiny/SpaceM",base_url="s3.embl.de",key="triana-shiny",secret= "ammdD0s8b61RHUnTOtzC8u8uc2GfOKAI",use_https=F,region = "", check_region = F, verbose = T)
s3load("Simon_small.rds", bucket = "triana-shiny/SpaceM",base_url="s3.embl.de",key="triana-shiny",secret= "ammdD0s8b61RHUnTOtzC8u8uc2GfOKAI",use_https=F,region = "", check_region = F, verbose = T)


#load("Data/BM1.rda")
#load("Data/BM_123.rda")
#load("Data/fateID_curves.rda")
#load("Data/WTA_sh.rda")

g_legend <- function(a.gplot){ 
  tmp <- ggplot_gtable(ggplot_build(a.gplot)) 
  leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box") 
  legend <- tmp$grobs[[leg]] 
  legend
} 
Gates<-function(result,data){
  j=1
  
  Final=length(result$channels)
  PlotGates<-list()
  CellperGate<-list()
  for(i in seq(1,Final, by = 2) ){
    print(j)
    if(i>Final-1){
      if(i-1==0){
        z=i
      }else{z=i-1}
      x <- data[result$channels[i],]
      y <- data[result$channels[z],]
      df <- data.frame(x,y)
      
      ## Use densCols() output to get density at each point
      dens <- densCols(x,y, colramp=colorRampPalette(c("black", "white")))
      df$dens <- col2rgb(dens)[1,] + 1L
      ## Map densities to colors
      cols <-  colorRampPalette(c("#000099", "#00FEFF", "#45FE4F", 
                                  "#FCFF00", "#FF9400", "#FF3100"))(256)
      df$col <- cols[df$dens]
      ## Plot it, reordering rows so that densest points are plotted on top
      plotd<-df[order(df$dens),]
      P<-ggplot(plotd) + geom_point(aes(x, y, color = dens,alpha = 1/2))+
        scale_color_gradientn(colours =cols)+ylab(result$channels[z])+xlab(result$channels[i])+theme_cowplot()+NoLegend()
      
      if(result$sign[i]=='+'){
        P<-P+ geom_segment(aes_(y=0,yend=max(plotd$y),x=result$threshold[i],xend=result$threshold[i]),linetype = 2,lwd=1.2)+
          geom_segment(aes_(y=max(y),yend=max(plotd$y),x=result$threshold[i],xend=max(plotd$x)),linetype = 2,lwd=1.2)
        data<-data[,x>=result$threshold[i]]
        
      } else{
        P<-P+ geom_segment(aes_(y=0,yend=max(y),x=result$threshold[i],xend=result$threshold[i]),linetype = 2,lwd=1.2)+
          geom_segment(aes_(y=max(y),yend=max(y),xend=result$threshold[i],x=0),linetype = 2,lwd=1.2)
        data<-data[,x<=result$threshold[i]]
        
      }
    } else{
      
      x <- data[result$channels[i],]
      y <- data[result$channels[i+1],]
      df <- data.frame(x,y)
      
      ## Use densCols() output to get density at each point
      dens <- densCols(x,y, colramp=colorRampPalette(c("black", "white")))
      df$dens <- col2rgb(dens)[1,] + 1L
      ## Map densities to colors
      cols <-  colorRampPalette(c("#000099", "#00FEFF", "#45FE4F", 
                                  "#FCFF00", "#FF9400", "#FF3100"))(256)
      df$col <- cols[df$dens]
      ## Plot it, reordering rows so that densest points are plotted on top
      plotd<-df[order(df$dens),]
      
      P<-ggplot(plotd) + geom_point(aes(x, y, color = dens,alpha = 1/2))+
        scale_color_gradientn(colours =cols)+ylab(result$channels[i+1])+xlab(result$channels[i])+theme_cowplot()+NoLegend()
      
      if(result$sign[i]=='+' &result$sign[i+1]=='+'){
        print(i) 
        P<-P+geom_segment(aes_(y=result$threshold[i+1],yend=result$threshold[i+1],x=result$threshold[i],xend=max(x)),linetype = 2,lwd=1.2)+
          geom_segment(aes_(y=result$threshold[i+1],yend=max(y),x=result$threshold[i],xend=result$threshold[i]),linetype = 2,lwd=1.2)
        
        data<-data[,x>=result$threshold[i] & y >= result$threshold[i+1]]
      } else if(result$sign[i]=='+' &result$sign[i+1]=='-')
      {
        P<-P+ geom_segment(aes_(y=result$threshold[i+1],yend=result$threshold[i+1],x=result$threshold[i],xend=max(x)),linetype = 2,lwd=1.2)+
          geom_segment(aes_(y=result$threshold[i+1],yend=0,x=result$threshold[i],xend=result$threshold[i]),linetype = 2,lwd=1.2)
        
        data<-data[,x>=result$threshold[i] & y <= result$threshold[i+1]]
      } else if(result$sign[i]=='-' &result$sign[i+1]=='+')
      {
        P<-P+ geom_segment(aes_(y=result$threshold[i+1],yend=result$threshold[i+1],x=result$threshold[i],xend=0),linetype = 2,lwd=1.2)+
          geom_segment(aes_(y=result$threshold[i+1],yend=max(y),x=result$threshold[i],xend=result$threshold[i]),linetype = 2,lwd=1.2)
        
        data<-data[,x<=result$threshold[i] & y >= result$threshold[i+1]]
      } else{
        P<-P+ geom_segment(aes_(y=result$threshold[i+1],yend=result$threshold[i+1],x=result$threshold[i],xend=0),linetype = 2,lwd=1.2)+
          geom_segment(aes_(y=result$threshold[i+1],yend=0,x=result$threshold[i],xend=result$threshold[i]),linetype = 2,lwd=1.2)
        data<-data[,x<=result$threshold[i] & y <= result$threshold[i+1]]
        
      }
    }
    
    CellperGate[j]<-list(colnames(data))
    PlotGates[j]<-list(P+ggtitle(paste("Gate: ",j)))
    j=j+1
    
  }
  return(list(plots=PlotGates,cells=CellperGate))
}
#   
otsu <- function(h) {
    total = sum(h$counts)
    sumB = 0;
    wB = 0;
    maximum = 0.0;
    sum1 <- 0
    for (j in 1:(length(h$breaks)-1)) {
      sum1 <- sum1 + h$breaks[j] * h$counts[j]
    }
    for (ii in 1:(length(h$breaks)-1)) {
      wB = wB + h$counts[ii]
      wF = total - wB;
      if (wB == 0 || wF == 0) next;
      sumB = sumB +  h$breaks[ii] * h$counts[ii];
      mF = (sum1 - sumB) / wF;
      between = wB * wF * ((sumB / wB) - mF) * ((sumB / wB) - mF);
      if ( between >= maximum ){
        level = h$breaks[ii];
        maximum = between;
      }
    }
    return(level)
}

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
# BM1_small<-subset(BM1,idents=c("LMPPs & pro-B cells",
#                                "Hematopoietic stem cells and early MPPs (HSCs)",
#                                "Plasmacytoid dendritic cells (pDCs)","pDC progenitors"))
# DimPlot(BM1_small,reduction = "MOFAUMAP",label = T)+NoLegend()
# DimPlot(BM1_small,reduction = "MOFAUMAP",label = T,group.by = "ClusterID")+NoLegend()
# BM1_small <- FindNeighbors(BM1_small, dims = 1:30,reduction = 'MOFA')
# BM1_small <- FindClusters(BM1_small, resolution =1,verbose = T)
# P1<-DimPlot(BM1_small,reduction = "MOFAUMAP",label = T)+NoLegend()
# P2<-DimPlot(BM1_small,reduction = "MOFAUMAP",label = T,group.by ="Cell_Type3")+NoLegend()
# plot_grid(P1,P2)
# Idents(object = BM1, cells = WhichCells(BM1_small,idents = 5)) <- "LMPPs"
# BM1 <- RenameIdents(object = BM1, `LMPPs & pro-B cells` = "pro-B cells")
# DimPlot(BM1,reduction = "MOFAUMAP",label = T)+NoLegend()
# rm(BM1_small)
# rm(P1,P2)
# save.image('Data/BM_123.rda')
# save.image('Data/BM1.rda')
##SPLIT CLUSTERS of HSCS and MPPS
# BM1$Cell_Type4<-Idents(BM1)
# BM1_small<-subset(BM1,idents=c("Multipotent progenitors (MPPs)",
#                                "Hematopoietic stem cells and early MPPs (HSCs)",
#                                "Erythroid / Megakaryocyte progenitors"))
# P1<-DimPlot(BM1_small,reduction = "MOFAUMAP",label = T)+NoLegend()
# DimPlot(BM1_small,reduction = "MOFAUMAP",label = T,group.by = "ClusterID")+NoLegend()
# BM1_small <- CellSelector(plot = P1, object = BM1_small, ident = "Others")
# BM1_small<-subset(BM1_small,idents = c("Others"))
# Idents(BM1_small)<-BM1_small$Cell_Type3
# DimPlot(BM1_small,reduction = "MOFAUMAP",label = T)+NoLegend()
# 
# BM1_small <- FindNeighbors(BM1_small, dims = 1:30,reduction = 'MOFA')
# BM1_small <- FindClusters(BM1_small, resolution =1,verbose = T)
# P1<-DimPlot(BM1_small,reduction = "MOFAUMAP",label = T)+NoLegend()
# P2<-DimPlot(BM1_small,reduction = "MOFAUMAP",label = T,group.by ="Cell_Type3")+NoLegend()
# plot_grid(P1,P2)
# BM1_small <- BuildClusterTree(object = BM1_small)
# PlotClusterTree(object = BM1_small)
# # 7<-"Early EMP"
# # 5<-"Hematopoietic stem cells (HSCs)"
# # 4<-"Early GMP"
# # 0,2<-"Multipotent progenitors (MPPs)"
# # 8<-"Metaphase MPPs"
# # 1,6<-"Early MPPs"
# 
# new.cluster.ids<-c("Multipotent progenitors (MPPs)",
#   "Early MPPs",
#   "Multipotent progenitors (MPPs)",
#   "Erythroid / Megakaryocyte progenitors","Early GMP","Hematopoietic stem cells (HSCs)",
#   "Early MPPs","Early EMP","Metaphase MPPs")
# names(new.cluster.ids) <- levels(BM1_small)
# BM1_small <- RenameIdents(BM1_small, new.cluster.ids)
# DimPlot(BM1_small,reduction = "MOFAUMAP",label = T)+NoLegend()
# 
# 
# #markers<-FindAllMarkers(BM1_small)
# for(i in levels(BM1_small)){
# Idents(object = BM1, cells = WhichCells(BM1_small,idents = i)) <- i
# }
# 
# OtsuTresh<-NULL
# Pos_seu<-BM1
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
# OtsuTresh_BM1<-OtsuTresh
# 
# 
# DimPlot(BM1,reduction = "MOFAUMAP",label = T,repel = T)+NoLegend()
# rm(BM1_small)
# rm(P1,P2,P3,file,i,new.cluster.ids,Pos_seu,markers)
#save.image('Data/BM_123.rda')



#DimPlot(BM1,reduction = "bothUMAP",label=T)+NoLegend()
#DimPlot(BM3,reduction = "bothUMAP",label=T,group.by = "Prediction_Ind",repel = T)+NoLegend()
#DimPlot(BM2,reduction = "bothUMAP",label=T,group.by = "Prediction_Ind",repel = T)+NoLegend()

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


#Q59@meta.data$Prediction_Ind<-factor(x = Q59@meta.data$Prediction_Ind, levels =  order$X1)
#Idents(Q59)<-Q59@meta.data$Prediction_Ind
#Q59$ClusterID<-Q59$BOTH_snn_res.1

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

# 
# set<-list(AML1,BM2,Q59)
# 
# seurat<-Q59
# OtsuTresh<-NULL
# for(i in rownames(seurat@assays$AB@data))
#   {
#    file <- try(otsu(hist(seurat@assays$AB@data[i,],breaks=100)))
#    if (class(file) == 'try-error') {
#      OtsuTresh[i]<-0
#    }
#    else{OtsuTresh[i]<-file}
#  }
#  
# 
# seurat@meta.data$Prediction_Ind<-factor(x = seurat@meta.data$Prediction_Ind, levels =  order$X1)
# Idents(seurat)<-seurat@meta.data$Prediction_Ind
# seurat$ClusterID<-seurat$BOTH_snn_res.1
# Q59<-Seurat
# assign(paste0("OtsuTresh_",deparse(substitute(Q59))),OtsuTresh)
# rm(i,j,file,set,seurat,OtsuTresh)
# save.image('Data/BM_123.rda')

# AML<-readRDS("/Users/sergiotriana/ownCloud/ABseq_ST/BM_AML_Mofa.rds")
# Healthy<-readRDS("/Users/sergiotriana/ownCloud/ABseq_ST/BMHealthy_Mofa.rds")
#
# seurat<-AML
# OtsuTresh<-NULL
# for(i in rownames(seurat@assays$AB@data))
#   {
#    file <- try(otsu(hist(seurat@assays$AB@data[i,],breaks=100)))
#    if (class(file) == 'try-error') {
#      OtsuTresh[i]<-0
#    }
#    else{OtsuTresh[i]<-file}
#  }
#
#
# #seurat@meta.data$Prediction_Ind<-factor(x = seurat@meta.data$Prediction_AML, levels =  order$X1)
# Idents(seurat)<-seurat@meta.data$Prediction_Ind
# seurat$ClusterID<-seurat$BOTH_snn_res.1
# AML<-seurat
#Idents(AML)<-AML@meta.data$Prediction_AML

# assign(paste0("OtsuTresh_",deparse(substitute(AML))),OtsuTresh)
# rm(i,j,file,set,seurat,OtsuTresh)
#
# seurat<-Healthy
# OtsuTresh<-NULL
# for(i in rownames(seurat@assays$AB@data))
# {
#   file <- try(otsu(hist(seurat@assays$AB@data[i,],breaks=100)))
#   if (class(file) == 'try-error') {
#     OtsuTresh[i]<-0
#   }
#   else{OtsuTresh[i]<-file}
# }

#
# #seurat@meta.data$Prediction_Ind<-factor(x = seurat@meta.data$Prediction_Ind, levels =  order$X1)
# Idents(seurat)<-seurat@meta.data$Prediction_Ind
# seurat$ClusterID<-seurat$BOTH_snn_res.1
# Healthy<-seurat
#Idents(Healthy)<-Healthy@meta.data$Prediction_All
# assign(paste0("OtsuTresh_",deparse(substitute(Healthy))),OtsuTresh)
# rm(i,j,file,set,seurat,OtsuTresh)

# BM3<-readRDS("/Users/sergiotriana/ownCloud/ABseq_ST/BM3d_Mofa.rds")
#
# seurat<-BM3
# OtsuTresh<-NULL
# for(i in rownames(seurat@assays$AB@data))
#  {
#   file <- try(otsu(hist(seurat@assays$AB@data[i,],breaks=100)))
#   if (class(file) == 'try-error') {
#     OtsuTresh[i]<-0
#   }
#   else{OtsuTresh[i]<-file}
# }
#
#
# #seurat@meta.data$Prediction_Ind<-factor(x = seurat@meta.data$Prediction_Ind, levels =  order$X1)
# Idents(seurat)<-seurat@meta.data$Prediction_Ind
# seurat$ClusterID<-seurat$BOTH_snn_res.1
# seurat$Batch<-"BM3"
# BM3<-seurat
# assign(paste0("OtsuTresh_",deparse(substitute(BM3))),OtsuTresh)
# rm(i,j,file,set,seurat,OtsuTresh)
#
# rm(BM123)
# rm(OtsuTresh_BM123)
# BM1$Batch<-"BM1"
# BM2$Batch<-"BM2"
# save.image('Data/BM_123.rda')
# Healthy <- FindClusters(Healthy, resolution =1.5)
#Healthy$ClusterID<-Healthy$integrated_snn_res.1.5
# DimPlot(Healthy,reduction = "MOFAUMAP",label = T,group.by = "Prediction_All",repel = T)
#MarkersHealthy<-FindAllMarkers(Healthy,test.use = "roc")
#write.csv2(MarkersHealthy,"../MarkersHealthy.csv")
#rm(MarkersHealthy)
#
#  Healthy <- NormalizeData(Healthy,assay = "RNA")
#  Healthy <- NormalizeData(Healthy, assay = "AB", normalization.method = "CLR")
#  Healthy <- ScaleData(Healthy, assay = "AB")
#  Healthy <- ScaleData(Healthy, assay = "RNA")
#  merge<-rbind(Healthy@assays$RNA@data, Healthy@assays$AB@data)
#  merge_raw<-rbind(Healthy@assays$RNA@counts, Healthy@assays$AB@counts)
# Healthy@assays$BOTH@counts<-merge_raw
#  Healthy<-SetAssayData(object = Healthy,slot = 'data',merge,assay = "BOTH")
# #Idents(Healthy)<-Healthy@meta.data$Prediction_All
#
# AML <- NormalizeData(AML,assay = "RNA")
# AML <- NormalizeData(AML, assay = "AB", normalization.method = "CLR")
# AML <- ScaleData(AML, assay = "AB")
# AML <- ScaleData(AML, assay = "RNA")
# merge<-rbind(AML@assays$RNA@data, AML@assays$AB@data)
# merge_raw<-rbind(AML@assays$RNA@counts, AML@assays$AB@counts)
# AML@assays$BOTH@counts<-merge_raw
# AML<-SetAssayData(object = AML,slot = 'data',merge,assay = "BOTH")
#rm(merge,merge_raw)
#save.image('Data/BM_123.rda')

##Healthy modify
# Idents(Healthy)<-Healthy$ClusterID
# Healthy<-subset(Healthy,subset = ClusterID=='33',invert=T)
# P1<-DimPlot(Healthy,label = T,reduction = "MOFAUMAP")
# Healthy <- CellSelector(plot = P1, object = Healthy, ident = "Others")
# Healthy<-subset(Healthy,idents = c("Others"),invert=T)
# DimPlot(Healthy,label = T,reduction = "MOFAUMAP")
# #Split 27
# c27<-subset(Healthy,subset = ClusterID=='27')
# DimPlot(c27,label = T,reduction = "MOFAUMAP")
# c27<-FindNeighbors(c27,reduction = "MOFA")
# c27<-FindClusters(c27, resolution =0.9)
# new.cluster.ids<-c("27_1","27_2","27_1")
# names(new.cluster.ids) <- levels(c27)
# c27 <- RenameIdents(c27, new.cluster.ids)
# DimPlot(c27,reduction = "MOFAUMAP",label = T)+NoLegend()
# for(i in levels(c27)){Idents(object = Healthy, cells = WhichCells(c27,idents = i)) <- i}
#
# #Split 3
# c3<-subset(Healthy,subset = ClusterID=='3')
# DimPlot(c3,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# c3<-FindNeighbors(c3,reduction = "MOFA")
# c3<-FindClusters(c3, resolution =0.4)
# DimPlot(c3,reduction = "MOFAUMAP",label = T)+NoLegend()
#
# new.cluster.ids<-c("3_1","3_2","3_3","3_4")
# names(new.cluster.ids) <- levels(c3)
# c3 <- RenameIdents(c3, new.cluster.ids)
# for(i in levels(c3)){Idents(object = Healthy, cells = WhichCells(c3,idents = i)) <- i}
#
#
# #Split 11
# c11<-subset(Healthy,subset = ClusterID=='11')
# DimPlot(c11,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# c11<-FindNeighbors(c11,reduction = "MOFA")
# c11<-FindClusters(c11, resolution =0.2)
# DimPlot(c11,reduction = "MOFAUMAP",label = T)+NoLegend()
#
# new.cluster.ids<-c("11_1","11_2","11_3")
# names(new.cluster.ids) <- levels(c11)
# c11 <- RenameIdents(c11, new.cluster.ids)
# for(i in levels(c11)){Idents(object = Healthy, cells = WhichCells(c11,idents = i)) <- i}
#
# #Split 18
# c18<-subset(Healthy,subset = ClusterID=='18')
# DimPlot(c18,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# c18<-FindNeighbors(c18,reduction = "MOFA")
# c18<-FindClusters(c18, resolution =0.12)
# DimPlot(c18,reduction = "MOFAUMAP",label = T)+NoLegend()
#
# new.cluster.ids<-c("18_1","18_2")
# names(new.cluster.ids) <- levels(c18)
# c18 <- RenameIdents(c18, new.cluster.ids)
# for(i in levels(c18)){Idents(object = Healthy, cells = WhichCells(c18,idents = i)) <- i}
#
# #Split 12
# c12<-subset(Healthy,subset = ClusterID=='12')
# DimPlot(c12,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# c12<-FindNeighbors(c12,reduction = "MOFA")
# c12<-FindClusters(c12, resolution =0.2)
# DimPlot(c12,reduction = "MOFAUMAP",label = T)+NoLegend()
#
# new.cluster.ids<-c("12_1","12_2","12_3")
# names(new.cluster.ids) <- levels(c12)
# c12 <- RenameIdents(c12, new.cluster.ids)
# for(i in levels(c12)){Idents(object = Healthy, cells = WhichCells(c12,idents = i)) <- i}
# rm(c12,c11,c3,i,c18,c27)
# Healthy$ClusterID<-Idents(Healthy)
# Idents(Healthy)<-Healthy$Prediction_All
 # order<-as.data.frame(table(Healthy$ClusterID))
 # order<-order[order(order$Freq),]
# write.csv2(order,"order.csv")
# library(readr)
# order <- read_delim("~/ownCloud/ShinyTutorial/AB1/order.csv",
#                     ";", escape_double = FALSE, trim_ws = TRUE)
# Healthy@meta.data$ClusterID<-factor(x = Healthy@meta.data$ClusterID, levels =  order$Var1)
# DimPlot(Healthy,label = T,reduction = "MOFAUMAP",group.by = "ClusterID",repel = T)
# rm(merge,merge_raw,order)
# save.image('Data/BM_123.rda')
# Idents(Healthy)<-Healthy$ClusterID
# MarkersHealthy<-FindAllMarkers(Healthy,test.use = "roc")
# write.csv2(MarkersHealthy,"../MarkersHealthy_V2.csv")




#Split 18
# Idents(Healthy)<-Healthy$ClusterID
# c1<-subset(Healthy,subset = ClusterID=='1')
# DimPlot(c1,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# c1<-FindNeighbors(c1,reduction = "MOFA")
# c1<-FindClusters(c1, resolution =0.12)
# DimPlot(c1,reduction = "MOFAUMAP",label = T)+NoLegend()
#
# new.cluster.ids<-c("1_1","1_1","1_2")
# names(new.cluster.ids) <- levels(c1)
# c1 <- RenameIdents(c1, new.cluster.ids)
# for(i in levels(c1)){Idents(object = Healthy, cells = WhichCells(c1,idents = i)) <- i}
# Healthy$ClusterID<-Idents(Healthy)
# DimPlot(Healthy,label = T,reduction = "MOFAUMAP",group.by = "ClusterID",repel = T)
# Idents(Healthy)<-Healthy$Prediction_All
# save.image('Data/BM_123.rda')
# Idents(Healthy)<-Healthy$ClusterID
# MarkersHealthy<-FindAllMarkers(Healthy,test.use = "roc")
# write.csv2(MarkersHealthy,"../MarkersHealthy_V2.csv")
# Idents(Healthy)<-Healthy$ClusterID
# new.cluster.ids<-c("3","3","11","11","18","18")
# names(new.cluster.ids) <- c("3_1","3_2","11_2","11_3","18_1","18_2")
# Healthy<- RenameIdents(Healthy, new.cluster.ids)
# DimPlot(Healthy,label = T,reduction = "MOFAUMAP",group.by = "ClusterID",repel = T)
# Healthy$ClusterID<-Idents(Healthy)
# Idents(Healthy)<-Healthy$Prediction_All
# save.image('Data/BM_123.rda')


##BM2 splits
# #Split 8
# Idents(BM2)<-BM2$ClusterID
# c8<-subset(BM2,subset = ClusterID=='8')
# DimPlot(c8,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# c8<-FindNeighbors(c8,reduction = "MOFA")
# c8<-FindClusters(c8, resolution =0.2)
# DimPlot(c8,reduction = "MOFAUMAP",label = T)+NoLegend()
# 
# new.cluster.ids<-c("8_1","8_2")
# names(new.cluster.ids) <- levels(c8)
# c8 <- RenameIdents(c8, new.cluster.ids)
# for(i in levels(c8)){Idents(object = BM2, cells = WhichCells(c8,idents = i)) <- i}
# 
# DimPlot(BM2,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# 
# # #Split 10
# c10<-subset(BM2,subset = ClusterID=='10')
# DimPlot(c10,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# c10<-FindNeighbors(c10,reduction = "MOFA")
# c10<-FindClusters(c10, resolution =0.2)
# DimPlot(c10,reduction = "MOFAUMAP",label = T)+NoLegend()
# 
# new.cluster.ids<-c("10_1","10_2")
# names(new.cluster.ids) <- levels(c10)
# c10 <- RenameIdents(c10, new.cluster.ids)
# for(i in levels(c10)){Idents(object = BM2, cells = WhichCells(c10,idents = i)) <- i}
# 
# DimPlot(BM2,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# 
# # #Split 10
# c11<-subset(BM2,subset = ClusterID=='11')
# DimPlot(c11,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# c11<-FindNeighbors(c11,reduction = "MOFA")
# c11<-FindClusters(c11, resolution =0.3)
# DimPlot(c11,reduction = "MOFAUMAP",label = T)+NoLegend()
# 
# new.cluster.ids<-c("11_1","11_2")
# names(new.cluster.ids) <- levels(c11)
# c11 <- RenameIdents(c11, new.cluster.ids)
# for(i in levels(c11)){Idents(object = BM2, cells = WhichCells(c11,idents = i)) <- i}
# 
# DimPlot(BM2,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# 
# # #Split 11
# c12<-subset(BM2,subset = ClusterID=='12')
# DimPlot(c12,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# c12<-FindNeighbors(c12,reduction = "MOFA")
# c12<-FindClusters(c12, resolution =0.3)
# DimPlot(c12,reduction = "MOFAUMAP",label = T)+NoLegend()
# 
# new.cluster.ids<-c("12_1","12_2")
# names(new.cluster.ids) <- levels(c12)
# c12 <- RenameIdents(c12, new.cluster.ids)
# for(i in levels(c12)){Idents(object = BM2, cells = WhichCells(c12,idents = i)) <- i}
# 
# DimPlot(BM2,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# 
# # #Split 15
# c15<-subset(BM2,subset = ClusterID=='15')
# DimPlot(c15,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# c15<-FindNeighbors(c15,reduction = "MOFA")
# c15<-FindClusters(c15, resolution =0.3)
# DimPlot(c15,reduction = "MOFAUMAP",label = T)+NoLegend()
# 
# new.cluster.ids<-c("15_1","15_2","15_3","15_4")
# names(new.cluster.ids) <- levels(c15)
# c15 <- RenameIdents(c15, new.cluster.ids)
# for(i in levels(c15)){Idents(object = BM2, cells = WhichCells(c15,idents = i)) <- i}
# 
# DimPlot(BM2,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# 

# #Split 0
# Idents(BM2)<-BM2$ClusterID
# c0<-subset(BM2,subset = ClusterID=='0')
# DimPlot(c0,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# c0<-FindNeighbors(c0,reduction = "MOFA")
# c0<-FindClusters(c0, resolution =0.3)
# DimPlot(c0,reduction = "MOFAUMAP",label = T)+NoLegend()
# 
# new.cluster.ids<-c("0_1","0_2","0_3")
# names(new.cluster.ids) <- levels(c0)
# c0 <- RenameIdents(c0, new.cluster.ids)
# for(i in levels(c0)){Idents(object = BM2, cells = WhichCells(c0,idents = i)) <- i}
# 
# DimPlot(BM2,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# 
# # #Split 8_1
# c8_1<-subset(BM2,subset = ClusterID=='8_1')
# DimPlot(c8_1,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# c8_1<-FindNeighbors(c8_1,reduction = "MOFA")
# c8_1<-FindClusters(c8_1, resolution =0.4)
# DimPlot(c8_1,reduction = "MOFAUMAP",label = T)+NoLegend()
# 
# new.cluster.ids<-c("8_1_a","8_1_b")
# names(new.cluster.ids) <- levels(c8_1)
# c8_1 <- RenameIdents(c8_1, new.cluster.ids)
# for(i in levels(c8_1)){Idents(object = BM2, cells = WhichCells(c8_1,idents = i)) <- i}
# 
# DimPlot(BM2,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# 
# #Merge 11
# new.cluster.ids<-c("11","11")
# names(new.cluster.ids) <- c("11_1","11_2")
# BM2 <- RenameIdents(BM2, new.cluster.ids)
# DimPlot(BM2,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# 
# # #Split 3
# c3<-subset(BM2,subset = ClusterID=='3')
# DimPlot(c3,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# c3<-FindNeighbors(c3,reduction = "MOFA")
# c3<-FindClusters(c3, resolution =0.2)
# DimPlot(c3,reduction = "MOFAUMAP",label = T)+NoLegend()
# 
# new.cluster.ids<-c("3_1","3_2","3_3")
# names(new.cluster.ids) <- levels(c3)
# c3 <- RenameIdents(c3, new.cluster.ids)
# for(i in levels(c3)){Idents(object = BM2, cells = WhichCells(c3,idents = i)) <- i}
# 
# DimPlot(BM2,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# ##SAVE BM2
# 
# BM2$ClusterID<-Idents(BM2)
# DimPlot(BM2,label = T,reduction = "MOFAUMAP",group.by = "ClusterID",repel = T)
# Idents(BM2)<-BM2$Prediction_All
# Idents(Healthy)<-Healthy$ClusterID
# library(readr)
# Annotation_Healthy <- read_delim("/g/scb2/alexandr/triana/SingleCell/ABseq/Annotation_Healthy.csv",
#                                   ";", escape_double = FALSE, col_names = FALSE,
#                                   trim_ws = TRUE)
# View(Annotation_Healthy)
# 
# new.cluster.ids<-Annotation_Healthy$X2
# names(new.cluster.ids) <- Annotation_Healthy$X1
# Healthy <- RenameIdents(Healthy, new.cluster.ids)
# DimPlot(Healthy,reduction = "MOFAUMAP",label = T,repel = T)+NoLegend()|DimPlot(Healthy,reduction = "MOFAUMAP",label = T,group.by = "ClusterID")+NoLegend()
# Healthy$Cell_Type4<-Idents(Healthy)
# save.image('app/Data/BM_123.rda')

# #Split 9
# Idents(AML1)<-AML1$ClusterID
# c9<-subset(AML1,subset = ClusterID=='9')
# DimPlot(c9,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# c9<-FindNeighbors(c9,reduction = "MOFA")
# c9<-FindClusters(c9, resolution =0.3)
# DimPlot(c9,reduction = "MOFAUMAP",label = T)+NoLegend()
# 
# new.cluster.ids<-c("9_1","9_2")
# names(new.cluster.ids) <- levels(c9)
# c9 <- RenameIdents(c9, new.cluster.ids)
# for(i in levels(c9)){Idents(object = AML1, cells = WhichCells(c9,idents = i)) <- i}
# 
# DimPlot(AML1,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# 
# 
# c11<-subset(AML1,subset = ClusterID=='11')
# DimPlot(c11,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# c11<-FindNeighbors(c11,reduction = "MOFA")
# c11<-FindClusters(c11, resolution =1)
# DimPlot(c11,reduction = "MOFAUMAP",label = T)+NoLegend()
# 
# new.cluster.ids<-c("11_1","11_2")
# names(new.cluster.ids) <- levels(c11)
# c11 <- RenameIdents(c11, new.cluster.ids)
# for(i in levels(c11)){Idents(object = AML1, cells = WhichCells(c11,idents = i)) <- i}
# DimPlot(AML1,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# 
# ##C12
# c12<-subset(AML1,subset = ClusterID=='12')
# DimPlot(c12,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# c12<-FindNeighbors(c12,reduction = "MOFA")
# c12<-FindClusters(c12, resolution =1)
# DimPlot(c12,reduction = "MOFAUMAP",label = T)+NoLegend()
# 
# new.cluster.ids<-c("12_1","12_2","12_3")
# names(new.cluster.ids) <- levels(c12)
# c12 <- RenameIdents(c12, new.cluster.ids)
# for(i in levels(c12)){Idents(object = AML1, cells = WhichCells(c12,idents = i)) <- i}
# DimPlot(AML1,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# 
# 
# ##C4
# c4<-subset(AML1,subset = ClusterID=='4')
# DimPlot(c4,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# c4<-FindNeighbors(c4,reduction = "MOFA")
# c4<-FindClusters(c4, resolution =0.3)
# DimPlot(c4,reduction = "MOFAUMAP",label = T)+NoLegend()
# 
# new.cluster.ids<-c("4_1","4_2","4_3")
# names(new.cluster.ids) <- levels(c4)
# c4 <- RenameIdents(c4, new.cluster.ids)
# for(i in levels(c4)){Idents(object = AML1, cells = WhichCells(c4,idents = i)) <- i}
# DimPlot(AML1,label = T,reduction = "MOFAUMAP",pt.size = 0.2)
# 
# # ##SAVE BM2
# 
# AML1$ClusterID<-Idents(AML1)
# DimPlot(AML1,label = T,reduction = "MOFAUMAP",group.by = "ClusterID",repel = T)
# Idents(AML1)<-AML1$Prediction_Ind
# DimPlot(Healthy)
# save.image('Data/BM_123.rda')


###ALL
# 
# BM_All<-readRDS("/Users/sergiotriana/ownCloud/ABseq_ST/BM_ALL_MOFA.rds")
# 
# seurat<-BM_All
# OtsuTresh<-NULL
# for(i in rownames(seurat@assays$AB@data))
#  {
#   file <- try(otsu(hist(seurat@assays$AB@data[i,],breaks=100)))
#   if (class(file) == 'try-error') {
#     OtsuTresh[i]<-0
#   }
#   else{OtsuTresh[i]<-file}
# }
# 
# 
# #seurat@meta.data$Prediction_Ind<-factor(x = seurat@meta.data$Prediction_Ind, levels =  order$X1)
# Idents(seurat)<-seurat@meta.data$Prediction_All
# BM_All$ClusterID<-BM_All$integrated_snn_res.1
# BM_All<-seurat
# assign(paste0("OtsuTresh_",deparse(substitute(BM_All))),OtsuTresh)
# rm(i,j,file,set,seurat,OtsuTresh)
# 
# BM_All <- NormalizeData(BM_All,assay = "RNA")
# BM_All <- NormalizeData(BM_All, assay = "AB", normalization.method = "CLR")
# BM_All <- ScaleData(BM_All, assay = "AB")
# BM_All <- ScaleData(BM_All, assay = "RNA")
# merge<-rbind(BM_All@assays$RNA@data, BM_All@assays$AB@data)
# merge_raw<-rbind(BM_All@assays$RNA@counts, BM_All@assays$AB@counts)
# BM_All@assays$BOTH@counts<-merge_raw
# BM_All<-SetAssayData(object = BM_All,slot = 'data',merge,assay = "BOTH")
# #Idents(BM_All)<-BM_All@meta.data$Prediction_All
# save.image('Data/BM_123.rda')



