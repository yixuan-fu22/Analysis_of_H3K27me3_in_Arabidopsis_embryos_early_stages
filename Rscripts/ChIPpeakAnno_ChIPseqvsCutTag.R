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
  # plot
  library(ggplot2)
  library(hrbrthemes)
  library(viridis)
  # euler plot
  library(eulerr)
  #
  library(ggpubr)
  library(ggbeeswarm)
})

# saving path
resDir <- "../results/ChIPpeakAnno_ChIPseqvsCutTag"
if (!file.exists(resDir)){dir.create(resDir)}

samplefiles_chip <- list.files("../data_fromOtherProjects/ChIPseq_peaks", pattern= ".consensusPeaks.bed", full.names=T)
samplenames_chip <- c("Xiao2017","Zhu2023")
samplefiles_chip <- as.list(samplefiles_chip)
names(samplefiles_chip) <- samplenames_chip

samfiles_ct <- list.files("../results/bedtools_consensusPeak", pattern = "K27me3*", full.names = T)
samplefiles <- append(samplefiles_chip, list(ThisStudy=samfiles_ct))
samplenames <- append(samplenames_chip, "ThisStudy")

consensus_peaks <- vector(mode = "list", length = length(samplefiles))
for(i in 1:length(samplefiles)){
  consensus_peaks[[i]] <- toGRanges(samplefiles[[i]], format = "MACS")
}
names(consensus_peaks) <- samplenames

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
                            cat.col = c("#D55E00", "#0072B2", "#E69F00"),
                          )

dev.off()

# use an euler plot
fit1 <- euler(c(
  "Xiao2017" = 8122,
  "Zhu2023" = 306,
  "ThisStudy" = 8950,
  "Xiao2017&Zhu2023" = 1042,
  "Xiao2017&ThisStudy" = 771,
  "Zhu2023&ThisStudy" = 382,
  "Xiao2017&Zhu2023&ThisStudy" = 5380
))

set.seed(2)
mat <- cbind(
  Xiao2017 = sample(c(TRUE, TRUE, FALSE), 50, TRUE),
  Zhu2023 = sample(c(TRUE, FALSE), 50, TRUE),
  ThisStudy = sample(c(TRUE, FALSE, FALSE, FALSE), 50, TRUE)
)
fit2 <- euler(mat)

error_plot(fit2)

# plot pairwise overlap
fillplatte = c("#CC79A7", "#56B4E9", "#F0E442")
colplatte = c("#D55E00", "#0072B2", "#E69F00")
for(i in 1:length(samplefiles)){
  for(j in 1:i){
    if(i!=j){
      ol <- findOverlapsOfPeaks(consensus_peaks[[i]], consensus_peaks[[j]])
      png(filename=file.path(vennDir,paste0(names(samplefiles)[[i]],"_",names(samplefiles)[[j]],".png")), width = 1000, height = 1000)
      venn <- venn <- makeVennDiagram(ol, NameOfPeaks = c(names(samplefiles)[[i]],names(samplefiles)[[j]]),
                                      fill = c(fillplatte[i], fillplatte[j]),
                                      col = c(colplatte[i], colplatte[j]),
                                      #cat.col = c("#D55E00", "#0072B2")
                                      )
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
genomicElementDistribution(GRangesList(Xiao2017=consensus_peaks[[1]],
                                       Zhu2023=consensus_peaks[[2]],
                                       ThisStudy=consensus_peaks[[3]]),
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

# Get CT peaks not overlapped with ChIP-seq

CTspecificPeaks <- consensus_peaks$ThisStudy[consensus_peaks$ThisStudy %outside% consensus_peaks$Xiao2017]  # CT peaks not overlap with ChIP peaks (xiao2017)
CTspecificPeaks %>% length()
commonPeaks <- consensus_peaks$ThisStudy[consensus_peaks$ThisStudy %outside% CTspecificPeaks] # 'common peaks' here are CUTTag peaks
commonPeaks %>% length() # this is higher than the number of overlap on Venn, as here peaks are not merged with ChIPseq
ChipSpecific <- consensus_peaks$Xiao2017[consensus_peaks$Xiao2017 %outside% consensus_peaks$ThisStudy]
ChipSpecific %>% length()

diff_peaks <- list(CTspecificPeaks=CTspecificPeaks,commonPeaks=commonPeaks, ChipSpecific=ChipSpecific)
# annotation
txdb <- transcripts(TxDb.Athaliana.BioMart.plantsmart25)
diff_peaks_anno <- vector(mode = "list", length = length(diff_peaks))
for(i in 1:length(diff_peaks)){
  diff_peaks_anno[[i]] <- annotatePeakInBatch(diff_peaks[[i]], 
                                                   AnnotationData = txdb)
}

# Peak Distribution around genomic features
# distance to TSS
peakDistributionDir <- file.path(resDir, "peakDisAroundTSS_diffpeaks")
if (!file.exists(peakDistributionDir)){dir.create(peakDistributionDir)}

annotation_data <- transcripts(TxDb.Athaliana.BioMart.plantsmart25)
for(i in 1:length(diff_peaks)){
  png(filename = file.path(peakDistributionDir,paste0(names(diff_peaks)[i],".png")), width = 1000, height = 1000)
  binOverFeature(diff_peaks[[i]], 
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
geneFeatureDir <- file.path(resDir, "peaksOnGeneFeatures_diffpeaks")
if (!file.exists(geneFeatureDir)){dir.create(geneFeatureDir)}

for(i in 1:length(diff_peaks)){
  png(filename = file.path(geneFeatureDir,paste0(names(diff_peaks)[i],".pie.png")), width = 500, height = 500)
  genomicElementDistribution(diff_peaks[[i]],
                             promoterRegion = c(upstream = 500, downstream = 50),
                             TxDb = TxDb.Athaliana.BioMart.plantsmart25)
  dev.off()
}

# bar plot
png(filename = file.path(geneFeatureDir,"peaksOnGeneFeatures.bar.png"), width = 750, height = 750)
genomicElementDistribution(GRangesList(CTspeficicPeaks=diff_peaks[[1]],
                                       commonPeaks=diff_peaks[[2]],
                                       ChipSpecificPeaks=diff_peaks[[3]]),
                           promoterRegion = c(upstream = 500, downstream = 50),
                           TxDb = TxDb.Athaliana.BioMart.plantsmart25)
dev.off()

# Plot average peak length: if the different peaks are shorter than specific peaks?

peakLength <- vector(mode = "list", length = length(diff_peaks))
for(i in 1:length(diff_peaks)){
  peakLength[[i]] <- end(diff_peaks[[i]]) - start(diff_peaks[[i]]) 
}
names(peakLength) <- names(diff_peaks)

peakLength_df <- data_frame(CTspecificPeaks = peakLength$CTspecificPeaks,
                            commonPeaks = peakLength$commonPeaks,
                            ChipSpecific = peakLength$ChipSpecific)

peakLength_df <- data.frame(
  peakType=c(rep(names(peakLength)[1], length(peakLength[[1]])),
  rep(names(peakLength)[2], length(peakLength[[2]])),
rep(names(peakLength)[3], length(peakLength[[3]]))),
  length=(peakLength[[1]] %>% append(peakLength[[2]]) %>% append(peakLength[[3]]) )
)

peakLength_plot <- peakLength_df %>%
  ggplot(aes(x=peakType, y=length, fill=peakType)) +
  geom_boxplot(outlier.shape = NA) +
  scale_fill_viridis(discrete = TRUE, alpha=0.6) +
  geom_jitter(color="grey", size=0.02, alpha=0.1) +
  theme_ipsum() +
  coord_cartesian(ylim = c(0, 4000))+
  theme(
    legend.position="none",
    plot.title = element_text(size=11),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  ggtitle("peakLength") +
  xlab("Peak Types")

peakLength_plot <- peakLength_plot +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format",
    label.y = 3800,  # Adjust label.y to position the label properly
    tip.length = 0.01  # Adjust tip.length as needed
  )

ggsave(filename = file.path(resDir,"peakLengthPeakTypes.png"), plot = peakLength_plot)

# save peaks to bed
diff_peaks_df <- vector(mode = "list", length = length(diff_peaks))
for(i in 1:length(diff_peaks)){
  diff_peaks_df[[i]] <- data.frame(seqnames=seqnames(diff_peaks[[i]]),
                              starts=start(diff_peaks[[i]])-1,
                              ends=end(diff_peaks[[i]]),
                              names=c(rep(".", length(diff_peaks[[i]]))),
                              scores=c(rep(".", length(diff_peaks[[i]]))),
                              strands=strand(diff_peaks[[i]]))
}
names(diff_peaks_df) <- names(diff_peaks)

# write to bed files
bedDir=file.path(resDir,"bed_overlapAndDistinctPeaks")
if (!file.exists(bedDir)){dir.create(bedDir)}

for(i in 1:length(diff_peaks_df)){
  write.table(diff_peaks_df[[i]], 
              file=file.path(bedDir,paste0(names(diff_peaks_df)[i],".bed")), 
              quote=F, sep="\t", row.names=F, col.names=F)
}

# read in feature count matrix
featurecountFiles <- list.files("../results/featureCounts_CTvsChip", pattern= ".txt$", full.names=T)
featurecountFileNames <- str_remove(basename(featurecountFiles),".txt") %>% str_remove("featureCounts.")
names(featurecountFiles) <- featurecountFileNames

featureCount_df <- vector(mode = "list", length = length(featurecountFiles))
for(i in 1:length(featureCount_df)){
  featureCount_df[[i]] <- read.table(featurecountFiles[[i]], header = T)
}
names(featureCount_df) <- featurecountFileNames
featureCount_df$CTK27me3$Start <- featureCount_df$CTK27me3$Start - 1
featureCount_df$ChipK27me3$Start <- featureCount_df$ChipK27me3$Start - 1

# First plot CT specific peaks against common peaks
CTspecificvsCommon <- vector(mode = "list", length = 2)
names(CTspecificvsCommon) <- c("CTspecific","common")
CTspecificvsCommon$CTspecific <- merge(diff_peaks_df$CTspecificPeaks, featureCount_df$CTK27me3,
      by.x = c("starts", "ends"),
      by.y = c("Start","End"))
CTspecificvsCommon$common <- merge(diff_peaks_df$commonPeaks, featureCount_df$CTK27me3,
                                       by.x = c("starts", "ends"),
                                       by.y = c("Start","End"))

CTspecificvsCommon$CTspecific$K27mean <- rowMeans(CTspecificvsCommon$CTspecific[, 11:13], na.rm = TRUE)
CTspecificvsCommon$common$K27mean <- rowMeans(CTspecificvsCommon$common[, 11:13], na.rm = TRUE)

CTspecificvsCommon$CTspecific <- CTspecificvsCommon$CTspecific %>% mutate(peakHeight = K27mean/Length)
CTspecificvsCommon$common <- CTspecificvsCommon$common %>% mutate(peakHeight = K27mean/Length)

# Plot the box plot
K27count_df <- data.frame(
  peakType=c(rep("CTspecific", length(CTspecificvsCommon$CTspecific$K27mean)),
              rep("common", length(CTspecificvsCommon$common$K27mean))),
  meanCount=(CTspecificvsCommon$CTspecific$K27mean %>% append(CTspecificvsCommon$common$K27mean)) 
  )

# Statistical test
k27countplot <- K27count_df %>%
  ggplot(aes(x=factor(peakType, levels = c("common", "CTspecific")), y=log10(meanCount), fill=peakType)) +
  geom_quasirandom(color="grey", alpha=0.5)+
  geom_boxplot(outlier.shape = NA) +
  scale_fill_manual(values = c("#9e68ab", "#fce76f"))+
  # geom_jitter(color="grey", size=0.02, alpha=0.1) +
  theme_ipsum() +
  # coord_cartesian(ylim = c(0, 2500))+
  theme(
    legend.position="none",
    plot.title = element_text(size=11),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  ggtitle("H3K27me3 fragment count (CUT&Tag)") +
  xlab("Peak Types")

my_comparisons <- list(c("common", "CTspecific"))
k27countplot <- k27countplot+
  stat_compare_means(comparisons = my_comparisons,label = "p.format", method = "wilcox.test")

ggsave(filename = file.path(resDir,"K27me3CountCTspecificVsCommon.png"), plot = k27countplot)

# Plot the box plot for peak Height
peakheight_df <- data.frame(
  peakType=c(rep("CTspecific", length(CTspecificvsCommon$CTspecific$peakHeight)),
             rep("common", length(CTspecificvsCommon$common$peakHeight))),
  peakHeight=(CTspecificvsCommon$CTspecific$peakHeight %>% append(CTspecificvsCommon$common$peakHeight)) 
)

peakhightPlot <- peakheight_df %>%
  ggplot( aes(x=factor(peakType, levels = c("common", "CTspecific")), y=peakHeight, fill=peakType)) +
  geom_quasirandom(color="grey", alpha=0.5)+
  geom_boxplot(outlier.shape = NA) +
  scale_fill_manual(values = c("#9e68ab", "#fce76f")) +
#  geom_jitter(color="grey", size=0.02, alpha=0.1) +
  theme_ipsum() +
  coord_cartesian(ylim = c(0, 1.5))+
  theme(
    legend.position="none",
    plot.title = element_text(size=11),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  ggtitle("H3K27me3 count / peak length (CUT&Tag)") +
  xlab("Peak Types")

peakhightPlot <- peakhightPlot+
  stat_compare_means(label.y = 0, method = "wilcox.test", label = "p.format")

ggsave(filename = file.path(resDir,"peakHeightCTspecificVsCommon.png"), plot = peakhightPlot)

# plot peak length
peaklength_df <- data.frame(
  peakType=c(rep("CTspecific", length(CTspecificvsCommon$CTspecific$Length)),
             rep("common", length(CTspecificvsCommon$common$Length))),
  Length=(CTspecificvsCommon$CTspecific$Length %>% append(CTspecificvsCommon$common$Length)) 
)

peakLengthPlot <- peaklength_df %>%
  ggplot( aes(x=factor(peakType, levels = c("common", "CTspecific")), y=log10(Length), fill=peakType)) +
  geom_quasirandom(color="grey", alpha=0.5)+
  geom_boxplot(outlier.shape = NA) +
  #scale_fill_viridis(discrete = TRUE, alpha=0.6) +
  scale_fill_manual(values = c("#9e68ab", "#fce76f"))+
  theme_ipsum() +
#  coord_cartesian(ylim = c(0, 4000))+
  theme(
    legend.position="none",
    plot.title = element_text(size=11),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  ggtitle("H3K27me3 peak length (CUT&Tag)") +
  xlab("Peak Types")

my_comparisons <- list(c("common", "CTspecific"))
peakLengthPlot <- peakLengthPlot+
  stat_compare_means(comparisons = my_comparisons,label = "p.format", method = "wilcox.test")

ggsave(filename = file.path(resDir,"LengthCTspecificVsCommon.png"), plot = peakLengthPlot)

# Then plot Chip specific peaks vs common peaks

# first get peaks
ChipSpecific <- consensus_peaks$Xiao2017[consensus_peaks$Xiao2017 %outside% consensus_peaks$ThisStudy]
ChipSpecific %>% length()
commonPeaksChip <- consensus_peaks$Xiao2017[consensus_peaks$Xiao2017 %outside% ChipSpecific] # "common peaks here are ChIP-peaks"
commonPeaksChip %>% length()
# write to df
ChipSpecific_df <- data.frame(seqnames=seqnames(ChipSpecific),
           starts=start(ChipSpecific)-1,
           ends=end(ChipSpecific),
           names=c(rep(".", length(ChipSpecific))),
           scores=c(rep(".", length(ChipSpecific))),
           strands=strand(ChipSpecific))
commonPeaksChip_df <- data.frame(seqnames=seqnames(commonPeaksChip),
                                 starts=start(commonPeaksChip)-1,
                                 ends=end(commonPeaksChip),
                                 names=c(rep(".", length(commonPeaksChip))),
                                 scores=c(rep(".", length(commonPeaksChip))),
                                 strands=strand(commonPeaksChip))

ChipSpecificvsCommon <- vector(mode = "list", length = 2)
names(ChipSpecificvsCommon) <- c("ChipSpecific","common")

ChipSpecificvsCommon$ChipSpecific <- merge(ChipSpecific_df, featureCount_df$ChipK27me3,
                                           by.x = c("starts", "ends"),
                                           by.y = c("Start","End"))

ChipSpecificvsCommon$common <- merge(commonPeaksChip_df, featureCount_df$ChipK27me3,
                                           by.x = c("starts", "ends"),
                                           by.y = c("Start","End"))

ChipSpecificvsCommon$ChipSpecific$K27mean <- rowMeans(ChipSpecificvsCommon$ChipSpecific[, 11:13], na.rm = TRUE)
ChipSpecificvsCommon$common$K27mean <- rowMeans(ChipSpecificvsCommon$common[, 11:13], na.rm = TRUE)

ChipSpecificvsCommon$ChipSpecific <- ChipSpecificvsCommon$ChipSpecific %>% mutate(peakHeight = K27mean/Length)
ChipSpecificvsCommon$common <- ChipSpecificvsCommon$common %>% mutate(peakHeight = K27mean/Length)

# plot peak height

peakheight_dfChip <- data.frame(
  peakType=c(rep("ChipSpecific", length(ChipSpecificvsCommon$ChipSpecific$peakHeight)),
             rep("common", length(ChipSpecificvsCommon$common$peakHeight))),
  peakHeight=(ChipSpecificvsCommon$ChipSpecific$peakHeight %>% append(ChipSpecificvsCommon$common$peakHeight)) 
)

peakhightPlotChip <- peakheight_dfChip %>%
  ggplot( aes(x=factor(peakType, levels = c("common", "ChipSpecific")), y=peakHeight, fill=peakType)) +
  geom_quasirandom(color="grey", alpha=0.5)+
  geom_boxplot(outlier.shape = NA) +
#  geom_jitter(color="grey", size=0.02, alpha=0.1) +
  scale_fill_manual(values = c("#fce76f", "#9e68ab"))+
  theme_ipsum() +
#  coord_cartesian(ylim = c(0, 0.5))+
  theme(
    legend.position="none",
    plot.title = element_text(size=11),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  ggtitle("H3K27me3 count / peak length (CUT&Tag)") +
  xlab("Peak Types")

my_comparisons <- list(c("common", "ChipSpecific"))
peakhightPlotChip <- peakhightPlotChip+
  stat_compare_means(comparisons = my_comparisons,label = "p.format", method = "wilcox.test")

ggsave(filename = file.path(resDir,"peakHeightChipspecificVsCommon.png"), plot = peakhightPlotChip)

# Plot the frag count
K27count_dfChip <- data.frame(
  peakType=c(rep("ChipSpecific", length(ChipSpecificvsCommon$ChipSpecific$K27mean)),
             rep("common", length(ChipSpecificvsCommon$common$K27mean))),
  meanCount=(ChipSpecificvsCommon$ChipSpecific$K27mean %>% append(ChipSpecificvsCommon$common$K27mean)) 
)

k27countplotChip <- K27count_dfChip %>%
  ggplot( aes(x=factor(peakType, levels = c("common", "ChipSpecific")), y=log10(meanCount), fill=peakType)) +
  geom_quasirandom(color="grey", alpha=0.5)+
  geom_boxplot(outlier.shape = NA) +
  scale_fill_manual(values = c("#fce76f", "#9e68ab"))+
#  scale_fill_viridis(discrete = TRUE, alpha=0.6) +
#  geom_jitter(color="grey", size=0.02, alpha=0.1) +
  theme_ipsum() +
#  coord_cartesian(ylim = c(0, 2250))+
  theme(
    legend.position="none",
    plot.title = element_text(size=11),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  ggtitle("H3K27me3 fragment count (ChIP-seq)") +
  xlab("Peak Types")

my_comparisons <- list(c("common", "ChipSpecific"))
k27countplotChip <- k27countplotChip+
  stat_compare_means(comparisons = my_comparisons,label = "p.format", method = "wilcox.test")

ggsave(filename = file.path(resDir,"K27me3CountChipSpecificVsCommon.png"), plot = k27countplotChip)

# Plot peak length
length_dfChip <- data.frame(
  peakType=c(rep("ChipSpecific", length(ChipSpecificvsCommon$ChipSpecific$Length)),
             rep("common", length(ChipSpecificvsCommon$common$Length))),
  Length=(ChipSpecificvsCommon$ChipSpecific$Length %>% append(ChipSpecificvsCommon$common$Length)) 
)

LengthPlotChip <- length_dfChip %>% filter(Length < 60000) %>% # there is one peak with extreme length (80000), remove it
  ggplot( aes(x=factor(peakType, levels = c("common", "ChipSpecific")), y=log10(Length), fill=peakType)) +
  geom_quasirandom(color="grey", alpha=0.5)+
  geom_boxplot(outlier.shape = NA) +
#  scale_fill_viridis(discrete = TRUE, alpha=0.6) +
  scale_fill_manual(values = c("#fce76f", "#9e68ab"))+
  theme_ipsum() +
#  coord_cartesian(ylim = c(0, 7500))+
  theme(
    legend.position="none",
    plot.title = element_text(size=11),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  ggtitle("H3K27me3 Peak Length (ChIP-seq)") +
  xlab("Peak Types")

my_comparisons <- list(c("common", "ChipSpecific"))
LengthPlotChip <- LengthPlotChip +
  stat_compare_means(comparisons = my_comparisons,label = "p.format", method = "wilcox.test")

ggsave(filename = file.path(resDir,"LengthChipSpecificVsCommon.png"), plot = LengthPlotChip)








