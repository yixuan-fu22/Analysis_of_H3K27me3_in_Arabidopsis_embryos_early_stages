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
  #
  library(VennDiagram)
  library(eulerr)
  # go terms
  library(clusterProfiler)
  library(org.At.tair.db)
})

# Plot overlap between genes marked by different histone marks

# Read peak files
geneDir <- "../results/ChIPseeker_consensuspeaks/markedGenes"
samplefiles <- list.files(geneDir,pattern = "consensusPeaks.tsv",full.names = T)
samplenames <- str_remove(basename(samplefiles),".consensusPeaks.tsv")

markedGenes <- vector(mode = "list", length = length(samplefiles))
for(i in 1:length(samplefiles)){
  markedGenes[[i]] <- read.table(samplefiles[i])$V1
}
names(markedGenes) <- samplenames

# make dir
vennDir="../results/geneOverlaps"
if (!file.exists(vennDir)){dir.create(vennDir)}

colorplatte <- c("#440154ff", '#21908dff', '#fdb125ff')
fillplatte <- c(alpha("#440154ff",0.3), alpha('#21908dff',0.3), alpha('#fde725ff',0.3))
# make overlap of all
venn.diagram(
  x = markedGenes,
  category.names = samplenames,
  filename = file.path(vennDir, "allmarks.venndiagram.png"),
  disable.logging=T,
  col=colorplatte,
  fill=fillplatte,
  lwd=1,
  cat.col=colorplatte,
  fontfamily = "sans",
  cat.fontfamily = "sans"
)

# make pairwise
for(i in 1:length(samplefiles)){
  for(j in i:length(samplefiles)){
    if(i!=j){
      venn.diagram(
        x = markedGenes[c(i,j)],
        category.names = samplenames[c(i,j)],
        filename = file.path(vennDir, paste0(samplenames[i],"_",samplenames[j],".venndiagram.png")),
        disable.logging=T,
        col=colorplatte[c(i,j)],
        fill=fillplatte[c(i,j)],
        lwd=1,
        cat.col=colorplatte[c(i,j)],
        fontfamily = "sans",
        cat.fontfamily = "sans"
      )
    }
  }
}

# eulerr
# eulerr make area-propotional 3-way venn but not as easy to costumize as venndiagram 
v <- euler(markedGenes)
png(filename = file.path(vennDir, "allmarks.eulerr.png"), hight = 1000, width = 1000)
plot(v, counts = TRUE, width = 1000, hight = 1000)
dev.off()

# get list of overlapped and non-overlapped genes
# and GO term for overlaps

K27me3ANDK4me3 <- intersect(markedGenes$K27me3, markedGenes$K4me3)

goEnrichDir <- file.path(vennDir, "GOterms")
if (!file.exists(goEnrichDir)){dir.create(goEnrichDir)}

getGOterms <- function(genes, background, name){
  egos <- enrichGO(gene = genes, 
                  keyType = "TAIR", 
                  OrgDb = org.At.tair.db, 
                  ont = "BP", 
                  pAdjustMethod = "BH", 
                  qvalueCutoff = 0.05, 
                  readable = TRUE,
                  pool = TRUE,
                  universe = background)
  godotplot <- dotplot(egos, showCategory=50, title = name)
  cluster_summary <- data.frame(egos)
  write.csv(cluster_summary, file.path(goEnrichDir, paste0(name,".clusterprofiler_summary.txt")))
  #also write down the gene list
  write.table(genes, file.path(goEnrichDir, paste0(name,".genelist.txt")))
  if(nrow(godotplot$data) > 0){
    ggsave(file.path(goEnrichDir, paste0(name,".godotplot.png"))
           ,godotplot, width = 7, height = 4+nrow(godotplot$data)/1.5)
  }else{}
}

getGOterms(intersect(markedGenes$K27me3, markedGenes$K4me3),
           union(markedGenes$K27me3, markedGenes$K4me3),
           "K27me3_K4me3")

getGOterms(intersect(intersect(markedGenes$K27me3, markedGenes$K4me3), markedGenes$K27Ac),
           union(union(markedGenes$K27me3, markedGenes$K4me3), markedGenes$K27Ac),
           "K27me3_K4me3_K27Ac") 
## sreenshot for TCP15, UBP15, TCP2

getGOterms(setdiff(markedGenes$K27me3, markedGenes$K4me3),
           union(markedGenes$K27me3, markedGenes$K4me3),
           "K27me3_noK4me3")

getGOterms(setdiff(markedGenes$K4me3, markedGenes$K27me3),
           union(markedGenes$K4me3, markedGenes$K27me3),
           "K4me3_noK27me3")
