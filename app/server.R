#
# This is the server logic of a Shiny web application. You can run the 
# application by clicking 'Run App' above.
#
# Find out more about building applications with Shiny here:
# 
#    http://shiny.rstudio.com/
#
library(shiny)


# Define server logic required to draw a histogram
shinyServer(function(input, output, session) {
  
  
  ColorSamples<-c("Aged1"="#393659", "Aged2"="#5F4672","Aged3"="Purple",
     "Young1"="#964b00","Young2"="#D19B73","Young3"="#DECDA6",
    "WTA_BM3"="#DECDA6")
 

  
  colors3<-c("Purple","Green")
  names(colors3)<-c("Bone Marrow","Blood")
  

  NewSeurat <- reactiveValues(Metadata= NULL,Matrix=NULL,Seurat=NULL)
  



  RA_s <- reactiveValues(ra_otsu= NULL,label=NULL,color=NULL,Size=1,showlabel=FALSE,features=NULL)
  
  # output$Select_Experiment = renderUI({
  #   
  # selectizeInput("Experiment", "Experiment to Use", 
  #                choices = c("SpaceM Manuscript",
  #                            "BM (young healthy x3, aged healthy x3, AMLs x9, APLs x6) - 97 ABs - targeted"),
  #                selected="SpaceM Manuscript")
  # })
 
  Seurat_raw <- reactive({
    if(is.null(input$Experiment)){
      Seurat_raw=Manuscript
    }else{
      Seurat_raw=switch(input$Experiment,"SpaceM Manuscript"=Manuscript,"New dataset"=NewSeurat$Seurat)
    }
  }
  )   
  output$Select_Experiment = renderUI({
    if(is.null(NewSeurat$Seurat)){
      selectizeInput("Experiment", "Experiment to Use",
                     choices = c("SpaceM Manuscript"),selected="SpaceM Manuscript")
    }else{
      selectizeInput("Experiment", "Experiment to Use",
                     choices = c("SpaceM Manuscript","New dataset"
                     ),selected="SpaceM Manuscript")
    }

  })
 
  
  output$umap.labels = renderUI({
    if(input$tsne.type == "Metabolites/Features"){
      selectizeInput("sample.image", "Sample to show", choices = c(unique(Pos_seu()$Batch)),
                     multiple = FALSE,options = list(placeholder = 'select a cell type'),
                     selected=unique(Pos_seu()$Batch)[2])
    }
    else if(input$tsne.type == "Cell type"){
      radioButtons("umap.labels", label="Show labels en UMAP", selected = "No", choices = c("No","Yes"), inline=T)
    }
    else if(input$tsne.type == "Samples"){
      NULL
      }
    else{
      NULL
    }
  })
  
  output$cell.size = renderUI({
    if(input$tsne.type == "Metabolites/Features"){
      sliderInput(inputId = "Cell.size", 
                  label = "Choose a value for the cell size", 
                  value =1, min =0.1, max =6,step = 0.2)
    }
    else if(input$tsne.type == "Cell type"){
      NULL
    }
    else if(input$tsne.type == "Samples"){
      NULL
    }
    else{
      NULL
    }
  })
  
  Showlabel <- observe({
    if(length(input$umap.labels)==1){
    if(input$umap.labels=="Yes"){
      RA_s$showlabel=TRUE
    }
      else{
        RA_s$showlabel=FALSE  
      }}
  }
  )

  

  
  
  Features <- observe({
    RA_s$features=rownames(Pos_seu()@assays$RNA)
    
  })
  
  
  
  OtsuTresh <- observe({
    RA_s$label=switch(input$diff.type,
                      "Clusters"=Pos_seu()$ClusterID,"Sample"=Pos_seu()$Batch)
  })
  

  
  Values1<-reactiveValues(omic=NULL,umap=NULL)
  Omics <- observe({
    if(is.null(input$tsne.gene))
    {
      Values1$omic=GetAssayData(Pos_seu(),slot = 'data',assay = 'RNA')
    }
    else{
      if(input$tsne.gene %in% rownames(Pos_seu())){
        Values1$omic=GetAssayData(Pos_seu(),slot = 'data',assay = 'RNA')
      }
      else{
        Values1$omic=t(Pos_seu()@meta.data)
      }
    }}
  )

  
  output$slide_percentage = renderUI({
    
    sliderInput(inputId = "PercentageSample", 
                label = paste("Percetage of",nrow(Seurat_raw()@meta.data %>% filter(Batch %in% input$samples_use)),"cells to use"), 
                value = 0.2, min = 0.1, max = 1 ,step = 0.1)
                })
  
  
  
  output$Select_samples = renderUI({
    selectizeInput("samples_use", "Samples to use",
                   choices = unname(Seurat_raw()$Batch),multiple = TRUE,
                   options = list(placeholder = 'select a sample'),selected=unique(Seurat_raw()$Batch))
  })
  
  
  # Size_Sample <- observe({
  #   if(is.integer0(input$PercentageSample*ncol(Seurat_raw()))){
  #     RA_s$Size=1
  #   }else{
  #     RA_s$Size=input$PercentageSample*ncol(Seurat_raw()) 
  #   }
  #   })
  #if(is.integer0(input$PercentageSample*ncol(Seurat_raw()))){size=
  Pos_seu<- reactive({
    if(is.integer0(input$PercentageSample*ncol(Seurat_raw()))){
      Pos_seu<-Seurat_raw()
    }else{
      Pos_seu<-Seurat_raw()[,sample(colnames(Seurat_raw()),size =input$PercentageSample*ncol(Seurat_raw()),
                                           replace=F)]
      Idents(Pos_seu)<-droplevels(Idents(Pos_seu))
      samples<-input$samples_use
      
      print(samples)
      if(is.integer0(samples)){
        Pos_seu<-Seurat_raw()
      }else{
        if(samples  %in% unique(Pos_seu$Batch)){
        Pos_seu <- eval(rlang::expr(subset(Pos_seu, subset = Batch %in% !!samples)))
        }
        else{
          Pos_seu<-Pos_seu
        }
        #Pos_seu <- eval(rlang::expr(subset(Pos_seu, subset = Batch %in% !!samples)))
        #Pos_seu <- eval(rlang::expr(subset(Pos_seu, subset = Batch %in% samples)))
        #
      }
      
    }
      
  }
  )
  output$columns = renderUI({
    if(input$tsne.type == "Metabolites/Features"){
      selectizeInput("tsne.gene", "Metabolite or Feature to display", choices = unname(c(rownames(Pos_seu()@assays$RNA),colnames(Pos_seu()@meta.data))),multiple = F,options = list(placeholder = 'select a marker ') )
      
      }
    else if(input$tsne.type == "Cell type"){
      selectizeInput("tsne.gene", "Celltype to Highlight", choices = c("None",unique(Pos_seu()$ClusterID)),multiple = TRUE,options = list(placeholder = 'select a cell type'),selected="None")
    }
    else if(input$tsne.type == "Samples"){
      
    }
    
  })
  
  output$order = renderUI({
    if(input$tsne.type == "Metabolites/Features"){
      
      radioButtons("order", label="Select if you want your Violin plot ordered by labels or the gene expression", selected = "Label", choices = c("Label","Expression"))
    }
    else if(input$tsne.type == "Cell type"){
      NULL
    }
    else if(input$tsne.type == "Samples"){
      NULL
    }
    else{
      NULL
    }
  })
  
  
  
  output$Second_plot = renderUI({
    if(input$tsne.type == "Metabolites/Features"){
      tags$div(tags$strong("Violin plots"), tags$br(),
      tags$i("This plot shows the expression distribution of the selected marker"))
    }
    else if(input$tsne.type == "Cell type"){
      tags$div(tags$strong("Cell type Highlight"), tags$br(),
               tags$i("Highlight of the selected cell types in the UMAP"))
      
    }
    else if(input$tsne.type == "Samples"){
      tags$div(tags$strong("Sample distribution"), tags$br(),
               tags$i("This plot shows the sample distribution in the selected experiment"))
      
    }
    
  })
  
  
  
  output$label = renderUI({
    if(input$tsne.type == "Metabolites/Features"){
      
      radioButtons("label", label="Label to use", selected = "Cell type", choices = c("Cell type","Sample"))
    }
    else if(input$tsne.type == "Cell type"){
      NULL
    }
    else if(input$tsne.type == "Samples"){
      NULL
    }
    
  })
  #Flip <- reactiveValues(flip='NoLegend()')
  
  OrderVln <- reactive(
    {
      if(input$order=='Label') {
        if(input$label=='Sample'){
          VlnPlot(Pos_seu(),assay = "RNA",features = input$tsne.gene,sort = F,group.by ="Batch",pt.size = 0.1)+NoLegend()+ coord_flip()+xlab(NULL)
        }
        else{
          VlnPlot(Pos_seu(),assay = "RNA",features = input$tsne.gene,sort = F,pt.size = 0.1,group.by ="ClusterID")+NoLegend()+ coord_flip()+xlab(NULL)
        }
        
      }
      else{
       if(input$label=='Sample'){
          VlnPlot(Pos_seu(),assay = "RNA",features = input$tsne.gene,sort = T,group.by ="Batch",pt.size = 0.1)+NoLegend()+ coord_flip()+xlab(NULL)
        }
        else{
          VlnPlot(Pos_seu(),assay = "RNA",features = input$tsne.gene,sort = T,pt.size = 0.1,group.by ="ClusterID")+NoLegend()+ coord_flip()+xlab(NULL)
        }
      }
    })
  
  OrderRidge <- reactive(
    {
      if(input$orderRidge=='Label') {
        
          RidgePlot(Pos_seu(),features =input$otsu_ab,assay = "RNA",sort = F)+NoLegend()
        
      }
      else{
        
          RidgePlot(Pos_seu(),features =input$otsu_ab,assay = "RNA",sort = T)+NoLegend()
        
      }
    })
  
  
  
  #})
  
  
  
  output$hover_info <- renderPrint({
    tsne<-Pos_seu()@reductions$umap@cell.embeddings
    x <- (tsne[,1] - input$plot_hover$x)^2
    y <- (tsne[,2] - input$plot_hover$y)^2
    
    point <- which.min(x + y)
    if(min(x+y) < 1) {
      if(input$tsne.type =='Metabolites/Features'){
        cat(paste("Expression of",input$tsne.gene,': '), as.character(round(Values1$omic[input$tsne.gene,][point],digits = 3)),"\n")
      }
      cat("Dataset: ", as.character(Pos_seu()$Batch[point]),"\n")
      cat("Raw Cluster: ", as.character(Pos_seu()$ClusterID[point]))
    } else {
      cat("Hover over a point to get info.")
    }
  })
  
  output$plotTsne = renderUI({
    plotOutput(outputId = "tsne.pl",hover = hoverOpts(id = "plot_hover"),width = (0.4 * as.numeric(input$dimension[1])),
               height = (0.6 * as.numeric(input$dimension[2])))})
  
  output$plotPie = renderUI({
    plotOutput(outputId = "image.pl",width = (0.55 * as.numeric(input$dimension[1])),
               height = (0.6 * as.numeric(input$dimension[2])))})
  
  
  
  output$tsne.pl <- renderPlot({
    tsne<-Pos_seu()@reductions$umap@cell.embeddings
   if (input$tsne.type == "Cell type"){
      
      # p<-qplot(x = tsne[,1] , y= tsne[,2], color = Idents(Pos_seu()),size=I(0.5))+xlab("UMAP1")+ylab("UMAP2")+
      #   theme_classic(base_size = 16) + theme(axis.text = element_blank(),axis.ticks=element_blank()) +NoLegend() 
       p<-DimPlot(Pos_seu(),reduction =  "umap",label=RA_s$showlabel,repel = T,group.by = "ClusterID")+xlab("UMAP1")+ylab("UMAP2")+
        theme_classic(base_size = 16) + theme(axis.text = element_blank(),axis.ticks=element_blank()) +NoLegend() 
      p<-p+labs(fill='Cell types')
      #p<-p+geom_point(aes(text=map(paste('<b>Cell type:</b>', Idents(Pos_seu()) , '<br>', '<b>Cluster:</b>', Pos_seu()$ClusterID), HTML)))
      #p<-p+geom_text_repel(aes(label = Idents(Pos_seu())))
      p
      ##ggplotly(p, tooltip="text" )
      
    }
    else if(input$tsne.type == "Samples"){
      p<-qplot(x = tsne[,1] , y= tsne[,2], color = Pos_seu()$Batch,size=I(0.5))+xlab("UMAP1")+ylab("UMAP2")+
        theme_classic(base_size = 16) + theme(axis.text = element_blank(),axis.ticks=element_blank()) +NoLegend() 
      p<-p+labs(fill='Samples')
      #p<-p+geom_point(aes(text=map(paste('<b>Cell type:</b>', Idents(Pos_seu()) , '<br>', '<b>Cluster:</b>', Pos_seu()$ClusterID), HTML)))
      #p<-p+geom_text_repel(aes(label = Idents(Pos_seu())))
      p
    }
    else if (input$tsne.type == "Metabolites/Features"){
      
      p<-qplot(x = tsne[,1] , y= tsne[,2],size=I(0.6), color = as.numeric(Values1$omic[input$tsne.gene,])) + scale_color_gradientn(name = input$tsne.gene, colours = c("black","blue","red","yellow"))+xlab("UMAP1")+ylab("UMAP2")+
        theme_classic(base_size = 16) + theme(axis.text = element_blank(),axis.ticks=element_blank())+theme(legend.position = "bottom",legend.title=element_text(size=8), 
                                                                                                            legend.text=element_text(size=8))
      p<-p+labs(fill='Scale')
      #p<-p+geom_point(aes(text=map(paste('<b>Cell type:</b>', Idents(Pos_seu()) , '<br>', '<b>Cluster:</b>', Pos_seu()$ClusterID), HTML)))
      p
      ##ggplotly(p, tooltip="text" )
      
    }
    
    
  })
  
  #Dim<-reactiveVal(dim=input$dimension)
  
  
  
  output$image.pl <- renderPlot({  
    if (input$tsne.type == "Cell type"){
      tsne<-Pos_seu()@reductions$umap@cell.embeddings
      col<-as.character(Pos_seu()$ClusterID)
      col[!(Pos_seu()$ClusterID) %in% input$tsne.gene]="other"
      col[(Pos_seu()$ClusterID) %in% input$tsne.gene]="selected"
      p<-qplot(x = tsne[,1] , y= tsne[,2], color = col,size=I(0.5))+xlab("UMAP1")+ylab("UMAP2")+
        theme_classic(base_size = 16) + theme(axis.text = element_blank(),axis.ticks=element_blank()) +NoLegend()+scale_color_manual(values = c("other"="gray","selected"="#831A03")) 
      p<-p+labs(fill='Cell types')
      #p<-p+geom_point(aes(text=map(paste('<b>Cell type:</b>', Idents(Pos_seu()) , '<br>', '<b>Cluster:</b>', Pos_seu()$ClusterID), HTML)))
      #p<-p+geom_text_repel(aes(label = Idents(Pos_seu())))
      p
      
    }
    else if (input$tsne.type == "Samples"){
      proportion<-melt(table(Pos_seu()$Batch)) %>% mutate(freq = value / sum(value))
      pie = ggplot(proportion, aes(x="", y=freq, fill=Var1)) + geom_bar(stat="identity", width=1)
      
      # Convert to pie (polar coordinates) and add labels
      pie = pie + coord_polar("y", start=0) + geom_text_repel(aes(label = paste0(Var1,":",round(freq*100), "%")), position = position_stack(vjust = 0.5)) + theme_minimal(base_size = 16) + theme(axis.title = element_blank(), axis.text = element_blank(), panel.grid = element_blank())+NoLegend()
      pie
    }
    
    else if (input$tsne.type == "Metabolites/Features"){
      OrderVln()
    }
    
    else {
      
      
      proportion<-melt(table((Pos_seu()$ClusterID)[dataInput()$scheme]))
      
      proportion<-group_by(proportion, Var1) %>%
        tally(value, sort = TRUE) %>%
        group_by(Var1 = factor(c(as.character(Var1[1:8]), rep("Other", n() - 8)),
                               levels = c(as.character(Var1[1:8]), "Other"))) %>%
        tally(n) %>% mutate(freq = n / sum(n))
      pie = ggplot(proportion, aes(x="", y=freq, fill=Var1)) + geom_bar(stat="identity", width=1)+ scale_fill_manual(values = brewer.pal(n = 9, name = "Set3"))
      
      # Convert to pie (polar coordinates) and add labels
      pie = pie + coord_polar("y", start=0) + geom_text_repel(aes(label = paste0(Var1,":",round(freq*100), "%")), position = position_stack(vjust = 0.5)) + theme_minimal(base_size = 16) + theme(axis.title = element_blank(), axis.text = element_blank(), panel.grid = element_blank())+NoLegend()
      pie
      
      #pie = ggplot(proportion, aes(x=Var1, y=freq,fill=Var1)) + geom_bar(stat="identity", width=1)+ coord_flip()
      #pie
    } 
  })
  
  output$plotLegend = renderUI({
    if(input$tsne.type=="Metabolites/Features"){
      plotOutput("legend.tsne",height = '500px')}
    else{plotOutput("legend.tsne",height = '200px')}
  })
  
  output$legend.tsne <- renderPlot({  
    tsne<-Pos_seu()@reductions$umap@cell.embeddings
    if (input$tsne.type == "Cell type"){
      a <- qplot(x = tsne[,1] , y= tsne[,2], color = as.character(Pos_seu()$ClusterID))+labs(color = "Cell type")+
        guides(col = guide_legend(nrow = 12))+
        theme(legend.position = "bottom",legend.title=element_text(size=14), 
              legend.text=element_text(size=12))
      legend <- g_legend(a)
      grid.newpage()
      grid.draw(legend)
    }
    else if (input$tsne.type == "Samples"){
      a <- qplot(x = tsne[,1] , y= tsne[,2], color = as.character(Pos_seu()$Batch ))+labs(color = "Samples")+
        theme(legend.position = "bottom",legend.title=element_text(size=14), 
              legend.text=element_text(size=12))+guides(col = guide_legend(nrow = 3))
      legend <- g_legend(a)
      grid.newpage()
      grid.draw(legend)
    }
    else if (input$tsne.type == "Metabolites/Features"){
      plf <- data.frame(
        id = colnames(Pos_seu()),
        Met = as.numeric(Values1$omic[input$tsne.gene,]),
        class =as.factor(Pos_seu()$Batch),
        X=Pos_seu()$Location_Center_X,
        Y=Pos_seu()$Location_Center_Y,
        cluster=Pos_seu()$ClusterID
      )
      plf<-plf %>% filter(class==input$sample.image)
      qplot(x = X,
            y = Y,
            geom = "point", color=Met,data=plf,size=I(input$Cell.size),shape='.')+ scale_color_gradientn(name =input$tsne.gene, colours = c("black","blue","red","yellow"))+theme_classic(base_size = 16) + theme(axis.text = element_blank(),axis.ticks=element_blank()) +NoLegend()+ggtitle('Spatial Distribution')
    }
    
    
    
  })
  
  ##TABDE
  output$Cell1 = renderUI({
    print(unique(as.character(RA_s$label)))
    selectizeInput("cells1", "Cell type 1", choices = unique(as.character(RA_s$label)),multiple = T,options = list(placeholder = 'Select the cell type 1 to compare '))
  })
  
  output$Cell2 = renderUI({
    print(unique(as.character(RA_s$label)))
    selectizeInput("cells2", "Cell type 2", choices = c('All other cell types',unique(as.character(RA_s$label))),multiple = T,options = list(placeholder = 'Select the cell type 2 to compare '))
  })
  

  
  output$Cond1 = renderUI({
    selectizeInput("cond1", "Condition 1", choices =  unname(unique(Pos_seu()$Condition)),multiple = T,options = list(placeholder = 'Select the conditions to compare '),selected=unname(unique(Pos_seu()$Condition)))
  })
  
  output$Cond2 = renderUI({
    selectizeInput("cond2", "Condition 2", choices = unname(unique(Pos_seu()$Condition)),multiple = T,options = list(placeholder = 'Select the conditions to compare '),selected=unname(unique(Pos_seu()$Condition)))
  })
  
  CellsInput <- eventReactive(input$calculate, {
      assay='RNA'
      slot='data'
    
    # if(input$cond1=='All Conditions')
    #   {cond1=unique(Pos_seu()$Condition)}
    # if(input$cond2=='All Conditions'){cond2=unique(Pos_seu()$Condition)}
    # 
    # 
    temp<-Pos_seu()
    if(input$diff.type=="Clusters"){
    if(input$cells2=="All other cell types"){
      ident2=unique(Pos_seu()$ClusterID)[(!unique(Pos_seu()$ClusterID) %in% (input$cells1))]
      id1<-rownames(temp@meta.data)[temp@meta.data$Condition %in% input$cond1 & temp@meta.data$ClusterID %in% input$cells1 ]
      Idents(object = temp, cells = id1) <- "Ident1"
      id2<-rownames(temp@meta.data)[temp@meta.data$Condition %in% input$cond2 & temp@meta.data$ClusterID %in% ident2 ]
      Idents(object = temp, cells = id2) <- "Ident2"
      Markers<-FindMarkers(temp,assay = assay,slot=slot,ident.1 = "Ident1", ident.2 = "Ident2",logfc.threshold = 0,min.pct = 0,pseudocount.use = 1)
    }
    else{
      #print(input$cond1)
      id1<-rownames(temp@meta.data)[temp@meta.data$Condition %in% input$cond1 & temp@meta.data$ClusterID %in% input$cells1 ]
      #print(id1)
      Idents(object = temp, cells = id1) <- "Ident1"
      id2<-rownames(temp@meta.data)[temp@meta.data$Condition %in% input$cond2 & temp@meta.data$ClusterID %in% input$cells2 ]
      Idents(object = temp, cells = id2) <- "Ident2"
      #print(levels(Idents(temp)))
      Markers<-FindMarkers(temp,assay = assay,slot=slot,ident.1 = "Ident1", ident.2 = "Ident2",logfc.threshold = 0,min.pct = 0,pseudocount.use=0.1)
    }}else{
      if(input$cells2=="All other cell types"){
        ident2=unique(Pos_seu()$ClusterID)[(!unique(Pos_seu()$ClusterID) %in% (input$cells1))]
        id1<-rownames(temp@meta.data)[temp@meta.data$Condition %in% input$cond1 & temp@meta.data$Batch %in% input$cells1 ]
        Idents(object = temp, cells = id1) <- "Ident1"
        id2<-rownames(temp@meta.data)[temp@meta.data$Condition %in% input$cond2 & temp@meta.data$Batch %in% ident2 ]
        Idents(object = temp, cells = id2) <- "Ident2"
        Markers<-FindMarkers(temp,assay = assay,slot=slot,ident.1 = "Ident1", ident.2 = "Ident2",logfc.threshold = 0,min.pct = 0,pseudocount.use = 1)
      }
      else{
        #print(input$cond1)
        id1<-rownames(temp@meta.data)[temp@meta.data$Condition %in% input$cond1 & temp@meta.data$Batch %in% input$cells1 ]
        #print(id1)
        Idents(object = temp, cells = id1) <- "Ident1"
        id2<-rownames(temp@meta.data)[temp@meta.data$Condition %in% input$cond2 & temp@meta.data$Batch %in% input$cells2 ]
        Idents(object = temp, cells = id2) <- "Ident2"
        #print(levels(Idents(temp)))
        Markers<-FindMarkers(temp,assay = assay,slot=slot,ident.1 = "Ident1", ident.2 = "Ident2",logfc.threshold = 0,min.pct = 0,pseudocount.use=0.1)
        
    }}
    rm(temp)
    return(Markers)
  })
  
  
# 
#   CellsInput <- eventReactive(input$calculate, {
#     if(input$cells2=="All other cell types"){
#       ident2=unique(RA_s$label)[(!unique(RA_s$label) %in% input$cells1)]
#       if(input$diff.type=="Clusters"){
#         Markers<-FindMarkers(Pos_seu(),assay = "RNA", ident.1 =input$cells1, ident.2 =ident2,logfc.threshold = 0,min.pct = 0,features = RA_s$features,group.by="ClusterID")
#       }else if(input$diff.type=="Sample"){
#         Markers<-FindMarkers(Pos_seu(),assay = "RNA", ident.1 =input$cells1, ident.2 =input$cells2,logfc.threshold = 0,min.pct = 0,group.by="Batch",features = RA_s$features)
#       }
#     }else{
#       if(input$diff.type=="Clusters"){
#         Markers<-FindMarkers(Pos_seu(),assay = "RNA", ident.1 =input$cells1, ident.2 =input$cells2,logfc.threshold = 0,min.pct = 0,features = RA_s$features,group.by="ClusterID")
#       }else if(input$diff.type=="Sample"){
#         Markers<-FindMarkers(Pos_seu(),assay = "RNA", ident.1 =input$cells1, ident.2 =input$cells2,logfc.threshold = 0,min.pct = 0,group.by="Batch",features = RA_s$features)
#       }
#     }
#   })
#   
  
  output$Voldano.pl <- renderPlot({
    Cell1VsCell2<-CellsInput()
    Cell1VsCell2$gene<-rownames(Cell1VsCell2)
    Cell1VsCell2$avg_logFC<-log2(exp(1))*Cell1VsCell2$avg_logFC
    Cell1VsCell2 = mutate(Cell1VsCell2, sig=ifelse(Cell1VsCell2$p_val_adj<0.05, "FDR<0.05", "Not Sig"))
    top<-rbind(top_n(x = Cell1VsCell2,wt=(avg_logFC),n = 5),top_n(x = Cell1VsCell2,wt=-avg_logFC,n = 5))
    
    p = ggplot(Cell1VsCell2, aes(avg_logFC, -log10(p_val))) +
      geom_point(aes(col=sig)) +xlab("Log2 FC")+ylab("-Log10(P value)")+theme_cowplot()+
      scale_color_manual(values=c("red", "black"),name="Significance")+geom_text_repel(data=top, aes(label=gene),box.padding = 0.5)+
      theme( plot.title=element_text(size=16,face="bold"),
             axis.text=element_text(size=18),
             axis.title=element_text(size=20,face="bold"),legend.text=element_text(size=18),legend.title=element_text(size=20,face="bold"))
    p
  }) 
  
  output$tableDE <- renderDT({
    out <-CellsInput()
    out$gene<-rownames(out)
    out<-filter(out,p_val_adj<0.05)
    data.frame("Gene/AB" = out$gene, "Adjusted P-value (FDR)" = formatC(out$p_val_adj, format = "e", digits = 1), "Log2 FC"=round(out$avg_logFC,digits = 3))
  })
  
  
  output$downloadData <- downloadHandler(
    filename = 'DE.csv',
    content = function(file) {
      out <-CellsInput()
      out$gene<-rownames(out)
      out<-filter(out,p_val_adj<0.05)
      tabledown<-data.frame("Gene/AB" = out$gene, "Adjusted P-value (FDR)" = formatC(out$p_val_adj, format = "e", digits = 1), "Log2 FC"=round(out$avg_logFC,digits = 3))
      write.csv(tabledown, file, row.names = FALSE)
    }
  )
  
  
 ######Upload
  
  
  output$LinkMatrix <- downloadHandler(
    filename <- function() {
      paste("Matrix","csv",sep=".")
    },
    
    content <- function(file) {
      file.copy("Data/matrix_example.csv", file)
    },
    contentType = "text/csv"
  )
  
  output$LinkMeta <- downloadHandler(
    filename <- function() {
      paste("Metadata","csv",sep=".")
    },
    
    content <- function(file) {
      file.copy("Data/metadata_example.csv", file)
    },
    contentType = "text/csv"
  )
  
  UploadFile <- observeEvent(input$file1,{
    
    # input$file1 will be NULL initially. After the user selects
    # and uploads a file, head of that data file by default,
    # or all rows if selected, will be shown.
    
    req(input$file1)
    df <- read.csv(input$file1$datapath,
                   header = input$header,
                   sep = input$sep,
                   quote = input$quote,check.names = FALSE)
    
    NewSeurat$Matrix<-df
    
  })
  
  UploadFile2 <- observeEvent(input$file2,{
    
    # input$file2 will be NULL initially. After the user selects
    # and uploads a file, head of that data file by default,
    # or all rows if selected, will be shown.
    
    req(input$file2)
    df <- read.csv(input$file2$datapath,
                   header = input$header2,
                   sep = input$sep2,
                   quote = input$quote2,check.names = FALSE)
    
    NewSeurat$Metadata<-df
    
  })

  output$UmapX = renderUI({
    if(is.null(NewSeurat$Metadata)){
      NULL
    }else{
      selectizeInput("umapx", "UMAPX", choices = colnames(NewSeurat$Metadata),multiple = F,options = list(placeholder = 'Select the UMAPX coordinate'))
    }
  })
  output$SelectColumn = renderUI({
    if(is.null(NewSeurat$Metadata)){
      NULL
    }else{
      helpText("Please select the columns that correspond to the following variables")
          }
  })
  
  output$UmapY = renderUI({
    if(is.null(NewSeurat$Metadata)){
      NULL
    }else{
      selectizeInput("umapy", "UMAPY", choices = colnames(NewSeurat$Metadata),multiple = F,options = list(placeholder = 'Select the UMAPY coordinate'))
    }
  })
  
  
  output$MetaSamples = renderUI({
    if(is.null(NewSeurat$Metadata)){
      NULL
    }else{
      selectizeInput("metaSamples", "Samples", choices = colnames(NewSeurat$Metadata),multiple = F,options = list(placeholder = 'Select the samples'))
    }
  })
  
  output$MetaConditions = renderUI({
    if(is.null(NewSeurat$Metadata)){
      NULL
    }else{
      selectizeInput("metaConditions", "Conditions", choices = colnames(NewSeurat$Metadata),multiple = F,options = list(placeholder = 'Select the conditions used'))
    }
  })
  
  output$MetaClusters = renderUI({
    if(is.null(NewSeurat$Metadata)){
      NULL
    }else{
      selectizeInput("metaClusters", "Clusters", choices = colnames(NewSeurat$Metadata),multiple = F,options = list(placeholder = 'Select the clusters'))
    }
  })
  
  output$MetaX = renderUI({
    if(is.null(NewSeurat$Metadata)){
      NULL
    }else{
      selectizeInput("metaX", "Cell coordinate X", choices = colnames(NewSeurat$Metadata),multiple = F,options = list(placeholder = 'Select the X coordinate'))
    }
  })
  
  output$MetaY = renderUI({
    if(is.null(NewSeurat$Metadata)){
      NULL
    }else{
      selectizeInput("metaY", "Cell coordinate Y", choices = colnames(NewSeurat$Metadata),multiple = F,options = list(placeholder = 'Select the Y coordinate'))
    }
  })
  
  output$Createbutton = renderUI({
    if(is.null(NewSeurat$Metadata) || is.null(NewSeurat$Matrix)){
      NULL
    }else{
      actionButton("create", "Create new dataset",style='padding:20px; font-size:100%')
    }
  })
  
  CreateSeurat <- observeEvent(input$create, {
    print("running creation")
    matrix<-as.matrix(NewSeurat$Matrix)
    rownames(matrix)<-matrix[,1]
    matrix<-matrix[,-1]
    NewDataset <- CreateSeuratObject(counts = matrix)
    print(NewDataset)
    metadata<-as.data.frame(NewSeurat$Metadata)
    rownames(metadata)<-metadata[,1]
    NewDataset<-AddMetaData(NewDataset,metadata)
    #print(head(NewDataset@meta.data))
    NewDataset$Batch<-NewDataset@meta.data[input$metaSamples]
    NewDataset$ClusterID<-NewDataset@meta.data[input$metaClusters]
    NewDataset$Location_Center_X<-NewDataset@meta.data[input$metaX]
    NewDataset$Location_Center_Y<-NewDataset@meta.data[input$metaY]
    NewDataset$Conditions<-NewDataset@meta.data[input$metaConditions]
    
    umap<-data.frame(NewDataset@meta.data[input$umapx],NewDataset@meta.data[input$umapy])
    colnames(umap) <- paste0("UMAP_", 1:2)
    # We will now store this as a custom dimensional reduction called 'mds'
    NewDataset[["umap"]] <- CreateDimReducObject(embeddings = as.matrix(umap), key = "UMAP_", assay = DefaultAssay(NewDataset))
    
      NewDataset@assays$RNA@data<- NewDataset@assays$RNA@counts
      NewDataset<-DietSeurat(
      NewDataset,
      counts = F,
      data = TRUE,
      scale.data = FALSE,
      features = NULL,
      assays = "RNA",
      dimreducs =  "umap",
      graphs = NULL
    )
      
    NewSeurat$Seurat=NewDataset
    print(unique(NewSeurat$Seurat@meta.data["Batch"]))
    
        
  })
  
 
  
  output$TextCreated <- renderText({
    if(is.null(NewSeurat$Seurat)){
      NULL
    }else{
      print("Dataset has been created")
    }
  })
  
  
  
 
})

