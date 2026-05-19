#renv
library(renv)
renv::init()
renv::activate()
renv::snapshot()

suppressMessages({
  library(stringr)
  library(dplyr)
  library(tidyverse)
  library(tidyr)
  library(corrplot)
})

resDir <- "../results/correlation"
if(!file.exists(resDir)){dir.create(resDir)}

countFiles <- list.files(path = "../results/fragCount_genomicBins", pattern = ".bed", full.names = T)
sampleNames <- countFiles %>% basename() %>% str_remove(".fragmentsCount.bin500.bed")
names(countFiles) <- sampleNames

reprod = c()
fragCount = NULL
for(i in 1:length(countFiles)){
  
  if(is.null(fragCount)){
    
    fragCount = read.table(countFiles[[i]], header = FALSE) 
    colnames(fragCount) = c("chrom", "bin", names(countFiles)[i])
    
  }else{
    
    fragCountTmp = read.table(countFiles[[i]], header = FALSE)
    colnames(fragCountTmp) = c("chrom", "bin", names(countFiles)[i])
    fragCount = full_join(fragCount, fragCountTmp, by = c("chrom", "bin"))
    
  }
}



M = cor(fragCount %>% select(-c("chrom", "bin")) %>% log2(), use = "complete.obs") 

png(filename = file.path(resDir,"corMatrix.sampleNumbers.png"))
corrplot(M, method = "color", outline = T, addgrid.col = "darkgray", order="hclust", addrect = 3, rect.col = "black", rect.lwd = 3,cl.pos = "b", tl.col = "indianred4", tl.cex = 1, cl.cex = 1, addCoef.col = "black", number.digits = 2, number.cex = 1, col = colorRampPalette(c("midnightblue","white","darkred"))(100))
dev.off()

