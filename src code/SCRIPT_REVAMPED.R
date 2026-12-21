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


# ####

#
#
#
#
#
#
#
#
#
#
#input <- filter1() #High 0/1
input <- filter2() #moderate 1/1
#correr 1 para eescolher

#ativação dos filtros selecionados # funciona como reset de cc
cc <- xx[xx$GT %in% input$genot & xx$Impact %in% input$impacts, ]
###
###
#
#
#
#
#
#
#


#matches <- match(cc$Gene_name , Descriptions[,1] , nomatch = 27)
#cc <- cbind(cc , "descriptions" = as.character(Descriptions[matches,2]))
#descriptions depecrated






####### GO terms filtragem
tblgo <- read.delim("tabela_GO", sep = "\t")

tabela_GO_GENE_TERM <- read.delim("tabela_GO_GENE_TERM.tsv",sep = "\t",header = T)

unique(tabela_GO_GENE_TERM$TERM)

table(tabela_GO_GENE_TERM$TERM) |> sort()









#################################heatmap1

#tables tem de se por em fator para ele contar os zeros
cc$Gene_name <- factor(cc$Gene_name, levels = unique(variants$Gene_name))
dd <- table(cc$strain,cc$Gene_name)
#makes a tabela binaria e sem escala 
dd <- +( dd > 0)


#ordena os genes e as strains para aprecerem no heatmap
dc <- dd[order(rowSums(dd),decreasing = T),    #strain
         order(colSums(dd),decreasing = T)]    #gene

heatmap(dc,Rowv=NA,Colv = NA,col = c("lightgray", "steelblue"),scale = "none")
heatmap(dd)

colSums(dd) |> sort(decreasing = T) #gene counts
rowSums(dd) |> sort(decreasing = T) #strain counts

###############################
#heatmap2


#join genename com hgvs

cc$ID <- paste(cc$Gene_name, cc$HGVS.c)

table2 <- (table(cc$strain,cc$ID))
heatmap(table2[,colSums(table2)>50],scale = "none")




dim(table2)








#variant caller XDDDDD

genetbl<-c()
gene<-c()
code<-c()

for (line in B) {
  
  if (startsWith(line,">")) {
    if(line == ">"){break}
    if (!is.null(gene)){genetbl <- rbind(genetbl, c(gene,code))}
    gene <- strsplit(line,split = " ")[[1]][1]
    code <- c()
    next
    } 
  
  code <- paste0(code,line)
  }

#genetblA <- genetbl
#genetblB <- genetbl

genetblB[,1] <- sub("_B$","_A",genetblB[,1])


genetblB <- read.table("genetblB",header = T,sep = " ")
genetblA <- read.table("genetblA",header = T,sep = " ")


genetblB[genetblB[,1] %notin% genetblA[,1],1]
genetblA[genetblA[,1] %notin% genetblB[,1],1]


genetblA <- genetblA[order(genetblA[,1]),]
genetblB <- genetblB[order(genetblB[,1]),]


indvar <- which(genetblA[,2] != genetblB[,2])

#agora temos de fazer o variant caller


variantcaller <- function(table1,table2){
  #garantir que as tabelas teem os genes iguais
  
  
  writing <- function(genename,indice,codeA,codeB){
    for (i in indice){
      
      text <- paste0("c.",i,codeA[i], ">",codeB[i])
      print(c(genename,text))
    }
  }
  
  for (i in indvar){
    geneA <- table1[i,1]
    geneB <- table2[i,1]
    sequenceA <- table1[i,2]
    sequenceB <- table2[i,2]
    
    codeA <- strsplit(sequenceA,"")[[1]]
    codeB <- strsplit(sequenceB,"")[[1]]
    
    print(c(length(codeA),length(codeB)))
    
    if (length(codeA) > length(codeB)){
      codeB[(length(codeB)+1):length(codeA)] <- "NA"
    }
    
    if (length(codeA) < length(codeB)){
      codeA[(length(codeA)+1):length(codeB)] <- "NA"
    }
    
    
    indbase <- which(codeA != codeB)
    genename <- sub(">","",geneA)
    
    writing(genename,indbase,codeA,codeB)
  }
}

variantcaller(genetblA,genetblB)

genetblA == genetblB

tapply(genetblA[,2],genetblA[,1],FUN = nchar)==tapply(genetblB[,2],genetblB[,1],FUN = nchar)
