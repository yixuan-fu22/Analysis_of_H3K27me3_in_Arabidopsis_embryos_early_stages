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
  library(Cairo)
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
                            #cat.col = c("#D55E00", "#0072B2", "#E69F00")
                            )

dev.off()



# plot pairwise overlap
fillplatte <- c("#F0E442", "#56B4E9", "#86db6b")
colplatte <- c("#E69F00","#0072B2","#2bb302")
#
for(i in 1:length(samplefiles)){
  for(j in 1:i){
    if(i!=j){
      ol <- findOverlapsOfPeaks(consensus_peaks[[i]], consensus_peaks[[j]])
      png(filename=file.path(vennDir,paste0(names(samplefiles)[[i]],"_",names(samplefiles)[[j]],".png")), width = 1000, height = 1000)
      venn <- venn <- makeVennDiagram(ol, NameOfPeaks = c(names(samplefiles)[[i]],names(samplefiles)[[j]]),
                                      fill = c(fillplatte[i], fillplatte[j]),
                                      col = c(colplatte[i], colplatte[j]) )
                                      #cat.col = c("#D55E00", "#0072B2")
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
  consensus_peaks[[i]] <- subset(consensus_peaks[[i]], !(seqnames(consensus_peaks[[i]]) %in% c("ChrC", "ChrM")))
  sequence_around_peak[[i]] <- getAllPeakSequence(consensus_peaks[[i]], 
                                             upstream = 0,
                                             downstream = 0, 
                                             genome = BSgenome.Athaliana.TAIR.TAIR9)
  # remove NA sequences
  sequence_around_peak[[i]] <- sequence_around_peak[[i]][!is.na(sequence_around_peak[[i]]$sequence)]
}
## Write sequence around peaks into a fasta
fastaDir <- file.path(resDir, "peakSequences")
if (!file.exists(fastaDir)){dir.create(fastaDir)}

for(i in 1:length(samplefiles)){
  write2FASTA(sequence_around_peak[[i]], 
              file = file.path(fastaDir, paste0(names(samplefiles)[i],".fa")))
}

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
  zscore <- sort(motif_summary[[i]]$zscore)
  h <- hist(zscore, breaks = 100, main = "Histogram of Z-score")
  text(x = zscore[length(zscore)], 
       y = h$counts[length(h$counts)] + 1, 
       labels = names(zscore[length(zscore)]), 
       adj = 0, 
       srt = 90)
  dev.off()
}
#
for (i in 1:length(samplefiles)) {
  pfms <- mapply(function(motif, id) { new("pfm", mat = motif, name = as.character(id)) },
                 motif_summary[[i]]$motifs,
                 seq_along(motif_summary[[i]]$motifs))
  for (j in 1:length(pfms)){
    png(filename = file.path(motifDir,paste0(names(samplefiles)[i], ".motif", j,".png")))
    motifStack(pfms[[j]])
    dev.off()
  }
}


# use individual replicates of H3K27me3 peaks for motif analysis

motifDir <- file.path(resDir, "motifAnalysis")
if (!file.exists(motifDir)){dir.create(motifDir)}

K27me3PeakFiles <- file.path("../results/broadPeaks", c("323541_09.broad.q0.05_peaks.broadPeak",
                                     "323541_10.broad.q0.05_peaks.broadPeak",
                                     "351531_45.broad.q0.05_peaks.broadPeak"))

K27me3Peaks_gr <- vector(mode = "list", length = length(K27me3PeakFiles))
for(i in 1: length(K27me3PeakFiles)){
  K27me3Peaks_gr[[i]] <- toGRanges(K27me3PeakFiles[[i]], format = "MACS") 
  K27me3Peaks_gr[[i]] <- subset(K27me3Peaks_gr[[i]], !(seqnames(K27me3Peaks_gr[[i]]) %in% c("ChrC", "ChrM")))
}
  
names(K27me3Peaks_gr) <- K27me3PeakFiles %>% basename() %>% str_remove(".broad.q0.05_peaks.broadPeak")
  
## Get sequence around peaks
sequence_around_peak_K27me3 <- vector(mode = "list", length = length(K27me3PeakFiles))
for(i in 1:length(K27me3PeakFiles)){
  sequence_around_peak_K27me3[[i]] <- getAllPeakSequence(K27me3Peaks_gr[[i]], 
                                                  upstream = 0,
                                                  downstream = 0, 
                                                  genome = BSgenome.Athaliana.TAIR.TAIR9)
  sequence_around_peak_K27me3[[i]] <- sequence_around_peak_K27me3[[i]][!is.na(sequence_around_peak_K27me3[[i]]$sequence)]
} 

# write down sequences
fastaDir <- file.path(resDir, "peakSequences")
if (!file.exists(fastaDir)){dir.create(fastaDir)}
for(i in 1:length(K27me3PeakFiles)){
  write2FASTA(sequence_around_peak_K27me3[[i]], 
              file = file.path(fastaDir, paste0(names(K27me3PeakFiles)[i],".fa")))
}

# motif enrichment analysis
freqs <- oligoFrequency(BSgenome.Athaliana.TAIR.TAIR9$Chr1)

# search for 8-nt motif, to keep consistance with Jun Xiao 2017 Nat Gen
motif_summary <- vector(mode = "list", length = length(K27me3PeakFiles))
for(i in 1:length(K27me3PeakFiles)){
  motif_summary[[i]] <- oligoSummary(sequence_around_peak_K27me3[[i]], 
                                     oligoLength = 8,
                                     MarkovOrder = 3,
                                     freqs = freqs,
                                     quickMotif = TRUE)
}

# plot z scores
# code from ChIPpeakAnno tutorial@ Bioconductor, https://www.bioconductor.org/packages/devel/bioc/vignettes/ChIPpeakAnno/inst/doc/ChIPpeakAnno.html#10_Motif_analysis

for(i in 1:length(K27me3Peaks_gr)){
  png(filename = file.path(motifDir,paste0(names(K27me3Peaks_gr)[i], "zscoreHist.png")),
      width = 750, height = 750)
  zscore <- sort(motif_summary[[i]]$zscore)
  h <- hist(zscore, breaks = 100, main = "Histogram of Z-score")
  text(x = zscore[length(zscore)], 
       y = h$counts[length(h$counts)] + 1, 
       labels = names(zscore[length(zscore)]), 
       adj = 0, 
       srt = 90)
  dev.off()
}

# Visualization
for (i in 1:length(K27me3Peaks_gr)) {
  pfms <- mapply(function(motif, id) { new("pfm", mat = motif, name = as.character(id)) },
                 motif_summary[[i]]$motifs,
                 seq_along(motif_summary[[i]]$motifs))
  for (j in 1:length(pfms)){
    png(filename = file.path(motifDir,paste0(names(K27me3Peaks_gr)[i], ".motif", j,".png")))
    motifStack(pfms[[j]])
    dev.off()
  }
}

## For comparison, use ChIP-seq for motif analysis

motifDir_Chip <- file.path(resDir, "motifAnalysis_Chip")
if (!file.exists(motifDir_Chip)){dir.create(motifDir_Chip)}

chipPeakFiles <- list.files(path = "../data_fromOtherProjects/ChIPpeaks_allrep",
                            pattern = ".broadPeak", full.names =T)

names(chipPeakFiles) <- c("ERR6801728", "ERR6801729", "ERR6801730",
                          "SRR3928029", "SRR3928030", "SRR3928031") 
                        # ERR = ChIPmentation Zhu 2023
                        # SRR = ChIP Xiao 2017

chipPeaks_gr <- vector(mode = "list", length = length(chipPeakFiles))
for (i in 1:length(chipPeakFiles)) {
  chipPeaks_gr[[i]] <- toGRanges(chipPeakFiles[[i]], format = "MACS")
  chipPeaks_gr[[i]] <- subset(chipPeaks_gr[[i]], !(seqnames(chipPeaks_gr[[i]]) %in% c("ChrC", "ChrM")))
}
names(chipPeaks_gr) <- names(chipPeakFiles)

sequence_around_peak_Chip <- vector(mode = "list", length = length(chipPeaks_gr))
for(i in 1:length(chipPeaks_gr)){
  sequence_around_peak_Chip[[i]] <- getAllPeakSequence(chipPeaks_gr[[i]], 
                                                         upstream = 0,
                                                         downstream = 0, 
                                                         genome = BSgenome.Athaliana.TAIR.TAIR9)
  sequence_around_peak_Chip[[i]] <- sequence_around_peak_Chip[[i]][!is.na(sequence_around_peak_Chip[[i]]$sequence)]
} 

freqs <- oligoFrequency(BSgenome.Athaliana.TAIR.TAIR9$Chr1)

motif_summary <- vector(mode = "list", length = length(chipPeaks_gr))
for(i in 1:length(chipPeaks_gr)){
  motif_summary[[i]] <- oligoSummary(sequence_around_peak_Chip[[i]], 
                                     oligoLength = 8,
                                     MarkovOrder = 3,
                                     freqs = freqs,
                                     quickMotif = TRUE)
}

for(i in 1:length(chipPeaks_gr)){
  png(filename = file.path(motifDir_Chip,paste0(names(chipPeaks_gr)[i], "zscoreHist.png")),
      width = 750, height = 750)
  zscore <- sort(motif_summary[[i]]$zscore)
  h <- hist(zscore, breaks = 100, main = "Histogram of Z-score")
  text(x = zscore[length(zscore)], 
       y = h$counts[length(h$counts)] + 1, 
       labels = names(zscore[length(zscore)]), 
       adj = 0, 
       srt = 90)
  dev.off()
}

for (i in 1:length(chipPeaks_gr)) {
  pfms <- mapply(function(motif, id) { new("pfm", mat = motif, name = as.character(id)) },
                 motif_summary[[i]]$motifs,
                 seq_along(motif_summary[[i]]$motifs))
  for (j in 1:length(pfms)){
    png(filename = file.path(motifDir_Chip,paste0(names(chipPeaks_gr)[i], ".motif", j,".png")))
    motifStack(pfms[[j]])
    dev.off()
  }
}

