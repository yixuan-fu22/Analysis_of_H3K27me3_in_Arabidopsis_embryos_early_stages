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
  library(UpSetR)
  #
  # motif analysis
  library(BSgenome.Athaliana.TAIR.TAIR9)
  library(motifStack)
})

# saving path
resDir <- "../results/ChIPpeakAnno_consensunpeaks"
if (!file.exists(resDir)){dir.create(resDir)}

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


#  Venn plots
# make venn dir
vennDir <- file.path(resDir, "Venn")
if (!file.exists(vennDir)){dir.create(vennDir)}
  
ol_all <- findOverlapsOfPeaks(consensus_peaks[[1]], consensus_peaks[[2]], consensus_peaks[[3]])

png(filename=file.path(vennDir,"ol.all.png"), width = 800, height = 800)
venn_all <- makeVennDiagram(ol_all, NameOfPeaks = names(samplefiles),
                            fill = c("#CC79A7", "#56B4E9", "#F0E442"),
                            col = c("#D55E00", "#0072B2", "#E69F00"),
                            cat.col = c("#D55E00", "#0072B2", "#E69F00"))

dev.off()



# plot pairwise overlap
for(i in 1:length(samplefiles)){
  for(j in 1:i){
    if(i!=j){
      ol <- findOverlapsOfPeaks(consensus_peaks[[i]], consensus_peaks[[j]])
      png(filename=file.path(vennDir,paste0(names(samplefiles)[[i]],"_",names(samplefiles)[[j]],".png")), width = 1000, height = 1000)
      venn <- venn <- makeVennDiagram(ol, NameOfPeaks = c(names(samplefiles)[[i]],names(samplefiles)[[j]]),
                                      fill = c("#009E73", "#F0E442"),
                                      col = c("#D55E00", "#0072B2"),
                                      cat.col = c("#D55E00", "#0072B2"))
      dev.off()
    }
  }
}

# Peak Distribution around genomic features
# distance to TSS
peakDistributionDir <- file.path(resDir, "peakDisAroundTSS")
if (!file.exists(peakDistributionDir)){dir.create(peakDistributionDir)}

annotation_data <- transcripts(TxDb.Athaliana.BioMart.plantsmart25)
for(i in 1:length(samplefiles)){
  png(filename = file.path(peakDistributionDir,paste0(names(samplefiles)[i],".png")), width = 1000, height = 1000)
  binOverFeature(consensus_peaks[[i]], 
                 featureSite = "FeatureStart",
                 nbins = 20,
                 annotationData = annotation_data,
                 xlab = "peak distance from TSS (bp)", 
                 ylab = "peak count", 
                 main = "Distribution of consensus peak numbers around TSS")
  dev.off()
}

# Exon / Intron and other features
# gene feature pie
geneFeatureDir <- file.path(resDir, "peaksOnGeneFeatures")
if (!file.exists(geneFeatureDir)){dir.create(geneFeatureDir)}

for(i in 1:length(samplefiles)){
  png(filename = file.path(geneFeatureDir,paste0(names(samplefiles)[i],".pie.png")), width = 500, height = 500)
  genomicElementDistribution(consensus_peaks[[i]],
                             promoterRegion = c(upstream = 500, downstream = 50),
                             TxDb = TxDb.Athaliana.BioMart.plantsmart25)
  dev.off()
}

# bar plot
png(filename = file.path(geneFeatureDir,"peaksOnGeneFeatures.bar.png"), width = 750, height = 750)
genomicElementDistribution(GRangesList(K27Ac=consensus_peaks[[1]],
                                       K27me3=consensus_peaks[[2]],
                                       K4me3=consensus_peaks[[3]]),
                           promoterRegion = c(upstream = 500, downstream = 50),
                           TxDb = TxDb.Athaliana.BioMart.plantsmart25)
dev.off()

# upset plot
for(i in 1:length(samplefiles)){
  res <- genomicElementUpSetR(consensus_peaks[[i]],
                              TxDb.Athaliana.BioMart.plantsmart25)
  #png(filename = file.path(geneFeatureDir,paste0(names(samplefiles)[i],".upset.png")),
  #    width = 500, height = 500) # I cannot save the upset plots
  upset(res[["plotData"]], 
        nsets = length(colnames(res$plotData)), 
        nintersects = NA)
  #dev.off()
}


# Motif analysis
## Get sequence around peaks
sequence_around_peak <- vector(mode = "list", length = length(samplefiles))
for(i in 1:length(samplefiles)){
  sequence_around_peak[[i]] <- getAllPeakSequence(consensus_peaks[[i]], 
                                             upstream = 0,
                                             downstream = 0, 
                                             genome = BSgenome.Athaliana.TAIR.TAIR9)
}
## Write sequence around peaks into a fasta
fastaDir <- file.path(resDir, "peakSequences")
if (!file.exists(fastaDir)){dir.create(fastaDir)}

for(i in 1:length(samplefiles)){
  write2FASTA(sequence_around_peak[[i]], 
              file = file.path(fastaDir, paste0(names(samplefiles)[i],".fa")))
} # not actually work

# motif enrichment analysis
freqs <- oligoFrequency(BSgenome.Athaliana.TAIR.TAIR9$Chr1)

# search for 8-nt motif, to keep consistance with Jun Xiao 2017 Nat Gen
motif_summary <- vector(mode = "list", length = length(samplefiles))
for(i in 1:length(samplefiles)){
  motif_summary[[i]] <- oligoSummary(sequence_around_peak[[i]], 
                                oligoLength = 8,
                                MarkovOrder = 3,
                                freqs = freqs,
                                quickMotif = TRUE)
}

#
motifDir <- file.path(resDir, "motifAnalysis")
if (!file.exists(motifDir)){dir.create(motifDir)}

# plot z scores
# code from ChIPpeakAnno tutorial@ Bioconductor, https://www.bioconductor.org/packages/devel/bioc/vignettes/ChIPpeakAnno/inst/doc/ChIPpeakAnno.html#10_Motif_analysis

for(i in 1:length(samplefiles)){
  png(filename = file.path(motifDir,paste0(names(samplefiles)[i], "zscoreHist.png")),
      width = 750, height = 750)
  zscore <- sort(motif_summary$zscore)
  h <- hist(zscore, breaks = 100, main = "Histogram of Z-score")
  text(x = zscore[length(zscore)], 
       y = h$counts[length(h$counts)] + 1, 
       labels = names(zscore[length(zscore)]), 
       adj = 0, 
       srt = 90)
  dev.off()
}
#





  
  
  
  

