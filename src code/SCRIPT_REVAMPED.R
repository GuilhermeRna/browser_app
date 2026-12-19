#building another table 2 

#library(readxl)
library(data.table)
#variants <- read_excel("variants.xlsx")
#View(variants)

variants <- read.table("relevant_variants.tsv", sep = "\t", header = T)
Descriptions <- read.table("DDescriptions.tsv",sep = "\t")


# chunk ####


xx <- melt.data.table(as.data.table(variants[,]),
                      id.vars = c(1,6,7,8),
                      measure.vars = patterns("_GT$","_AD$","_DP$"),
                      variable.name = "strain" ,
                      value.name = c("GT","AD","DP")
                      )

index <- grepv("_GT$",names(variants))
index <- gsub("...$", "",index)
levels(xx$strain) <- index
xx <- xx[,c(2,3,5,6,7,4)]

filter1 <- function(){
  input <- c()
  input$impacts <- c(
    "HIGH"
    #"MODERATE"
  )
  input$genot <- c("1/1",
                   "0/1"
  )
  return(input)
} # High 1/1 + 0/1 (so existem heterozigotico 0/1)
filter2 <- function(){
  input <- c()
  input$impacts <- c(
    "HIGH",
    "MODERATE"
  )
  input$genot <- c("1/1"
                  #"0/1"
                   )
  return(input)
} # homozigotico 1/1 moderate + high (nao ha high mas for future)

input <- filter1() #High 0/1
input <- filter2() #moderate 1/1
#correr 1 para eescolher

#ativação dos filtros selecionados
cc <- xx[xx$GT %in% input$genot & xx$Impact %in% input$impacts, ]
###

matches <- match(cc$Gene_name , Descriptions[,1] , nomatch = 27)
cc <- cbind(cc , "descriptions" = as.character(Descriptions[matches,2]))

tblgo <- read.delim("tabela_GO", sep = "\t")





#tables
cc$Gene_name <- factor(cc$Gene_name, levels = unique(variants$Gene_name))
dd <- table(cc$strain,cc$Gene_name)
#makes a tabela binaria e sem escala 
dd <- +( dd > 0)


#ordena os genes e as strains para aprecerem no heatmap
dc <- dd[order(rowSums(dd),decreasing = T),order(colSums(dd),decreasing = T)]

heatmap(dc,Rowv=NA,Colv = NA,col = c("lightgray", "steelblue"),scale = "none")
heatmap(dd)

colSums(dd) |> sort(decreasing = T) #gene counts
rowSums(dd) |> sort(decreasing = T) #strain counts






















#teste
ee <- dc[,1:90]
heatmap(ee,Rowv=NA,Colv = NA,col = c("lightgray", "steelblue"),scale = "none")
###






# App     ####

library(shiny)
library(readxl)
library(data.table)

#inputing tabeles

#variants <- read_excel("variants.xlsx")
variants <- read.table("relevant_variants.tsv", sep = "\t", header = T)
Descriptions <- read.table("Descriprions.tsv",sep = "\t",header = T)

ui <- fluidPage(
  titlePanel("Strain Visualizer"),
  
  sidebarLayout(
    sidebarPanel(
      # The checkbox group is always visible
      checkboxGroupInput(
        inputId = "impacts", 
        label = "Impacts to show:",
        choices = unique(variants$Impact), 
        #selected = unique(variants$Impact)
        selected = "HIGH"
      ),
      checkboxGroupInput(
        inputId = "genot", 
        label = "genotype to show:",
        choices = c("1/1","0/1"), 
        selected = c("1/1","0/1")
      ),
      tableOutput("mytable2"),
      tableOutput("mytable3")
    ),
    
    
    mainPanel(

            dataTableOutput("mytable1")
    )
  )
)


server <- function(input, output, session) {
  shared_data <- reactive({
    
    req(input$impacts)
    req(input$genot)
    
    
    xx <- melt.data.table(as.data.table(variants[,]),
                          id.vars = c(1,6,7,8),
                          measure.vars = patterns("_GT$","_AD$","_DP$"),
                          variable.name = "strain" ,
                          value.name = c("GT","AD","DP")
    )
    
    index <- grepv("_GT$",names(variants))
    index <- gsub("...$", "",index)
    levels(xx$strain) <- index
    xx <- xx[,c(2,3,5,6,7,4)]
    
    #retirar coment en cima
    
    ## debuging 
    #xx <- xx[seq(0,70000,100),c(2,3,5,6,7,4)]
    ## comentar isto acma
    
    #filtros aplicar
    
    
    
    ##debug
    debug2 <- function(){
      input <- c()
    input$impact <- c(
      "HIGH",
      "MODIFIER"
    )
    input$gt <- c("1/1","0/1")
    
    
    cc <- xx[xx$GT %in% input$gt]
    cc <- cc[cc$Impact %in% input$impact,]
    
    return(cc)
    }
    #cc <- debug2() 
    ### ^^ comentar a linha acima , ou nao
    
    cc <- xx[xx$GT %in% input$genot,]
    cc <- cc[cc$Impact %in% input$impacts,]
    
    
    matches <- match(cc$Gene_name , Descriptions[,1] , nomatch = 27)
    cc <- cbind(cc , "descriptions" = as.character(Descriptions[matches,2]))
    
    return(cc)
    
  })
  
  
  
  output$mytable1 <- DT::renderDT({
    cc <- shared_data()
    cc
  })
  
  
  output$mytable2 <-  renderTable({
    cc <- shared_data()
    bb <- cc[cc$Impact %in% input$impacts,]
    bc <- sort(table("strains" = bb$strain),decreasing = T)
    head(bc,10)
  })
  
  output$mytable3 <- renderTable({
    cc <- shared_data()
    aa <- sort(table("gene_count" = cc$Gene_name), decreasing = T)
    aa
  })
  
}

shinyApp(ui, server)