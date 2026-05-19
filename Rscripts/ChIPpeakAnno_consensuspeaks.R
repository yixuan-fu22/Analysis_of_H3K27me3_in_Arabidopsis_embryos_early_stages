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
  library(ChIPpeakAnno)
  #
  library(TxDb.Athaliana.BioMart.plantsmart25)
  library(biomaRt)
})

# get file name
samplefiles <- list.files("../results/bedtools_consensusPeak", pattern= ".consensusPeaks.bed", full.names=T)
samplenames <- str_remove(basename(samplefiles),".bed")
samplefiles <- as.list(samplefiles)
names(samplefiles) <- samplenames

# read files and convert as gr ranges
consensus_peaks <- vector(mode = "list", length = length(samplefiles))
for(i in 1:length(samplefiles)){
  consensus_peaks[[i]] <- toGRanges(samplefiles[[i]], format = "MACS")
}

# annotation
txdb <- transcripts(TxDb.Athaliana.BioMart.plantsmart25)
consensus_peaks_anno <- vector(mode = "list", length = length(samplefiles))
for(i in 1:length(samplefiles)){
  consensus_peaks_anno[[i]] <- annotatePeakInBatch(consensus_peaks[[i]], 
                                                   AnnotationData = txdb)
}

# plot overlaps between histone marks
ol1 <- findOverlapsOfPeaks(consensus_peaks[[1]], consensus_peaks[[2]], consensus_peaks[[3]])
names(ol)

venn1 <- makeVennDiagram(ol, NameOfPeaks = names(samplefiles))











