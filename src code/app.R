library(shiny)
library(tidyverse)
library(readr)
library(dtplyr)

variantes_relevantes <- read.table("variantes_rel", sep = "\t", header = T)
Descriptions <- read.table("Descriprions.tsv",sep = "\t",header = T)

ui <- fluidPage(
  titlePanel("Strain Visualizer"),
  
  sidebarLayout(
    sidebarPanel(
      # The checkbox group is always visible
      checkboxGroupInput(
        inputId = "impacts", 
        label = "Impacts to show:",
        choices = unique(variantes_relevantes$Impact), 
        #selected = unique(variantes_relevantes$Impact)
        selected = "HIGH"
      ),
    checkboxGroupInput(
      inputId = "genot", 
      label = "genotype to show:",
      choices = c("1/1","0/1"), 
      selected = c("1/1","0/1")
    ),
    tableOutput("mytable2")
    ),
    
  
    mainPanel(
      # Directly display the table without any tabs
      dataTableOutput("mytable1")
    )
)
)


server <- function(input, output, session) {
  shared_data <- reactive({
    
  req(input$impacts)
  req(input$genot)
  
  variants_clean <- variantes_relevantes[variantes_relevantes$Impact %in% input$impacts, , drop = F]
  index <- grep("*_GT",colnames(variants_clean))
  var_tbl <- variants_clean[,c(7,index,6)]
  
  aa <- rbind(
    which(var_tbl =="1/1",arr.ind = T),
    which(var_tbl =="0/1",arr.ind = T)
  )
  
  aa <- arrayInd(which(unlist(var_tbl) %in% input$genot),.dim = dim(var_tbl))
  
  strains <- colnames(var_tbl)[aa[,2]]
  geno <- as.character(as.matrix(var_tbl)[aa])
  gene <- var_tbl[aa[,1],1]
  matches <- match(gene,colnames(Descriptions),nomatch = 27)
  
  #edit final tbl
  cc <- data.frame(
    gene,
    "strain" = strains,
    "genotype" = geno,
    "IMPACT" = var_tbl[aa[,1],167],
    "Description" = as.character(Descriptions[1,matches])
    )
    
  return(cc)
  
  })
  
  
  
  output$mytable1 <- DT::renderDT({
    cc <- shared_data()
     cc
    })
  
  
  output$mytable2 <-  renderTable({
    
    cc <- shared_data()
    
    bb <- cc[cc$IMPACT %in% input$impacts,]
    
    bc <- sort(table("strains" = bb$strain),decreasing = T)
    
    bc
    
  })
}

shinyApp(ui, server)