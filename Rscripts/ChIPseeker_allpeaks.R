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
  library(ChIPseeker)
  library(AnnotationDbi)
  library(TxDb.Athaliana.BioMart.plantsmart25)
  library(TxDb.Athaliana.BioMart.plantsmart22)
  library(org.At.tair.db)
  library(clusterProfiler)
  #
  library(gridExtra)
  library(ggimage)
})


# load all peaks and annotation db 

samplefiles <- list.files("../results/broadPeaks", pattern= ".broadPeak", full.names=T)
samplenames <- str_remove(basename(samplefiles),".broad.q0.05_peaks.broadPeak")
samplefiles <- as.list(samplefiles)
names(samplefiles) <- samplenames
#
txdb <- TxDb.Athaliana.BioMart.plantsmart25

# read peak files

peaks <- vector(mode = "list", length = length(samplefiles))
for(i in 1:length(samplefiles)){
  peaks[[i]] <- readPeakFile(samplefiles[[i]])
}

# make a dir for plots
plotDir <- "../results/ChIPseeker_allpeaks"
if (!file.exists(plotDir)){dir.create(plotDir)}

# covplot
covplotDir <- paste0(plotDir, "/", "covplot")
if (!file.exists(covplotDir)){dir.create(covplotDir)}

covplots <- vector(mode = "list", length = length(samplefiles))
for(i in 1:length(samplefiles)){
  covplots[[i]] <- covplot(peaks[[i]], title = paste0("Peaks over Chromosomes:", samplenames[i]), chrs = c("Chr1","Chr2","Chr3","Chr4","Chr5"), fill_color = "blue")
  ggsave(paste0(covplotDir, "/",samplenames[i],".covplot.png"), covplots[[i]], width = 45, height = 4)
}

covplot_all <- grid.arrange(grobs = covplots, ncol = 6)
ggsave(paste0(covplotDir, "/","all",".covplot.png"),covplot_all, width = 49, height = 35)


# apply annotation

seqlevels(txdb)
seqlevels(txdb) <- c("Chr1","Chr2","Chr3","Chr4","Chr5","ChrM","ChrC")
peakAnnoList <- lapply(samplefiles, annotatePeak, TxDb=txdb, 
                       tssRegion=c(-500, 50), verbose=TRUE)

# what is the promoter region defined for Arabidopsis?
# (-1500, 0) accoarding to Edouard
# (-500, 50) or (-300, 50) accoarding to Carlos Molina 2005, Mutsutomo Tokizawa 2017

# localization of peaks

# annobar
png(filename=paste0(plotDir, "/","AnnoBar.png"), width = 500, height = 500)
plotAnnoBar(peakAnnoList)
dev.off()

# distance to TSS
png(filename=paste0(plotDir, "/","Distance_to_TSS.png"), width = 500, height = 500)
plotDistToTSS(peakAnnoList, title="Distance of Peaks \n relative to TSS")
dev.off()

# annopie
annopieDir <- paste0(plotDir, "/", "annopie")
if (!file.exists(annopieDir)){dir.create(annopieDir)}

for(i in 1:length(samplefiles)){
  png(filename=paste0(annopieDir, "/", samplenames[i], "_annopie.png"), width = 500, height = 500)
  plotAnnoPie(peakAnnoList[[i]])
  dev.off()
}
#

# upset plots
upsetDir <- paste0(plotDir, "/", "upsetplots")
if (!file.exists(upsetDir)){dir.create(upsetDir)}

upsetPlots <- vector(mode = "list", length = length(samplefiles))
for(i in 1:length(samplefiles)){
  upsetPlots[[i]] <- upsetplot(peakAnnoList[[i]], vennpie=TRUE)
  upsetPlots[[i]] <- upsetPlots[[i]] + theme(plot.margin = unit(c(1, 3, 1, 2), "cm"))
  ggsave(paste0(upsetDir, "/", samplenames[i], "_upset.png"), upsetPlots[[i]], width = 9, height = 6, bg = "white")
}
#

# Extract annotations
annotations <- vector(mode = "list", length = length(samplefiles))
for(i in 1:length(samplefiles)){
  annotations[[i]] <- data.frame(peakAnnoList[[i]]@anno)
}
#

# map gene numbers to gene names
peakAnnoDir <- paste0(plotDir, "/", "peakAnnotation")
if (!file.exists(peakAnnoDir)){dir.create(peakAnnoDir)}


annotations_noDistalIntergenic <- vector(mode = "list", length = length(samplefiles))

for(i in 1:length(peakAnnoList)){
  tairnumbers <- annotations[[i]]$geneId
  annotations_edb <- AnnotationDbi::select(org.At.tair.db,
                                           keys = annotations[[i]]$geneId,
                                           columns = "SYMBOL",
                                           keytype = "TAIR")
  annotations[[i]] %>% 
    left_join(annotations_edb, by=c("geneId"="TAIR")) %>% 
    write.table(file=paste0(peakAnnoDir,"/",names(peakAnnoList)[[i]],".txt"), sep="\t", quote=F, row.names=F)
  #
  annotations_noDistalIntergenic[[i]] <- annotations[[i]] %>% filter(annotation != "Distal Intergenic") # remove distal intergenic peaks
  annotations_noDistalIntergenic[[i]] %>% left_join(annotations_edb, by=c("geneId"="TAIR")) %>% 
    write.table(file=paste0(peakAnnoDir,"/",names(peakAnnoList)[[i]],".txt"), sep="\t", quote=F, row.names=F)
  
}


# Enrichment
# Use no distal intergenic peaks for enrichment
names(annotations_noDistalIntergenic) <- samplenames
names_split <- strsplit(samplenames,"_")
egos <- vector(mode = "list", length = length(annotations_noDistalIntergenic))
godotplots <- vector(mode = "list", length = length(annotations_noDistalIntergenic))
#
goEnrichDir <- paste0(plotDir, "/", "goEnrichment")
if (!file.exists(goEnrichDir)){dir.create(goEnrichDir)}

for(i in 1:length(annotations_noDistalIntergenic)){
  tairnumbers <- annotations_noDistalIntergenic[[i]]$geneId
  egos[[i]] <- enrichGO(gene = tairnumbers, 
                        keyType = "TAIR", 
                        OrgDb = org.At.tair.db, 
                        ont = "ALL", 
                        pAdjustMethod = "BH", 
                        qvalueCutoff = 0.05, 
                        readable = TRUE,
                        pool = TRUE)
  godotplots[[i]] <- dotplot(egos[[i]], showCategory=50, title = names(annotations_noDistalIntergenic)[i])
}

for (i in 1:length(annotations_noDistalIntergenic)) {
  cluster_summary <- data.frame(egos[[i]])
  write.csv(cluster_summary, paste0(goEnrichDir,"/",names(annotations_noDistalIntergenic)[i],".clusterprofiler_summary.txt"))
  if(nrow(godotplots[[i]]$data) > 0){
    ggsave(paste0(goEnrichDir,"/",names(annotations_noDistalIntergenic)[i],".godotplots.png"),godotplots[[i]], width = 7, height = 4+nrow(godotplots[[i]]$data)/1.5)
  }else{}
}

# Get List of genes marked, and count the number of genes

markedGenesDir <- paste0(plotDir, "/", "markedGenes")
if (!file.exists(markedGenesDir)){dir.create(markedGenesDir)}

geneList <- vector(mode = "list", length = length(samplefiles))
numberOfGenes <- vector(mode = "integer", length = length(samplefiles))

for(i in 1:length(annotations_noDistalIntergenic)){
  geneList[[i]] <- annotations_noDistalIntergenic[[i]]$geneId %>% unique()
  geneList[[i]] %>% write.table(file = paste0(markedGenesDir, "/", samplenames[[i]], ".tsv"), row.names = FALSE, col.names = FALSE)
  numberOfGenes[[i]] <- geneList[[i]] %>% length()
}

data.frame(SampleName = samplenames, NumberOfGenes = numberOfGenes) %>%
  write.table(., file = paste0(markedGenesDir, "/", "numberOfMarkedGenes.tsv"), sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)














