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
  library(org.At.tair.db)
  # plot
  library(ggplot2)
  library(hrbrthemes)
  library(viridis)
  #
  library(devtools)
  library(ggpubr)
  #
  library(ggbeeswarm)
})

resDir <- "../results/overlapWithTranscriptome"
if (!file.exists(resDir)){dir.create(resDir)}


geneList_all <- keys(org.At.tair.db, keytype = "TAIR") # all genes in database

# read in the annotation from ChIPseeker

samplefiles <- list.files("../results/ChIPseeker_consensuspeaks/peakAnnotation", pattern= ".txt", full.names=T)
samplenames <- str_remove(basename(samplefiles),".txt")
names(samplefiles) <- samplenames

peak_annotation_df <- vector(mode = "list", length = length(samplefiles))
for(i in 1:length(samplefiles)){
  peak_annotation_df[[i]] <- read_tsv(samplefiles[[i]]) %>% as.data.frame()
}
names(peak_annotation_df) <- samplenames

# write to a bedfile for feature count
bedDir=file.path(resDir,"bed_consensusPeaks")
if (!file.exists(bedDir)){dir.create(bedDir)}

for(i in 1:length(peak_annotation_df)){
  bed <- data.frame(seqnames=peak_annotation_df[[i]]$seqnames,
                    starts=peak_annotation_df[[i]]$start,
                    ends=peak_annotation_df[[i]]$end,
                    names=peak_annotation_df[[i]]$geneId,
                    scores=c(rep(".", nrow(peak_annotation_df[[i]]))),
                    strands=c(rep(".", nrow(peak_annotation_df[[i]])))) 
  write.table(bed, 
              file=file.path(bedDir,paste0(names(peak_annotation_df)[i],".bed")), 
              quote=F, sep="\t", row.names=F, col.names=F)
}

###
# read in the transcriptome data
tpmfile <- "../data_fromOtherProjects/tpm/sdl.tpm.csv"
readtpmfile <- read.table(tpmfile, sep = ",") %>% t()

tpm_matrix <- readtpmfile[-1,]
colnames(tpm_matrix) <- readtpmfile[1,]
colnames(tpm_matrix)[1] <- "gene"
tpm_matrix <- tpm_matrix %>% as.data.frame
view(tpm_matrix)

# read in gene list
geneListFiles <- list.files("../results/ChIPseeker_consensuspeaks/markedGenes", 
           pattern = ".consensusPeaks.tsv",
           full.names = T)
hist <- str_remove(basename(geneListFiles),".consensusPeaks.tsv")

geneList <- vector(mode = "list", length = length(geneListFiles))
for(i in 1:length(geneListFiles)){
  geneList[[i]] <- read.table(geneListFiles[[i]])$V1
}
names(geneList) <- hist

# K27Ac

tpm_matrix <- mutate(tpm_matrix, K27ac=ifelse(gene %in% geneList[[1]], 1, 0),
       K27me3=ifelse(gene %in% geneList[[2]], 1, 0),
       K4me3=ifelse(gene %in% geneList[[3]], 1, 0)) # 1=marked, 0=not marked

tpm_matrix <- tpm_matrix %>%
  filter(str_starts(gene, "AT"))

tpm_matrix$ERR10163199 <- as.numeric(tpm_matrix$ERR10163199)
tpm_matrix$ERR10163200 <- as.numeric(tpm_matrix$ERR10163200)
tpm_matrix$mean_expression <- rowMeans(tpm_matrix[, c("ERR10163199", "ERR10163200")])
tpm_matrix$logmean_expression <- log(tpm_matrix$mean_expression+1)

# boxplot with scatters
boxplotDir <- file.path(resDir,"boxPlot")
if (!file.exists(boxplotDir)){dir.create(boxplotDir)}

K27AcPlot <- tpm_matrix %>% filter(logmean_expression < quantile(tpm_matrix$logmean_expression, probs = 0.99)) %>%
    ggplot(aes(x = as.factor(K27ac), y = logmean_expression, fill = as.factor(K27ac))) +
  geom_quasirandom(color="grey", alpha=0.5)+
    geom_boxplot(outlier.shape = NA) +
#    geom_jitter(color="#363636", size=0.05, alpha=0.3) +
    scale_fill_manual(values = c("#9c71a6", "#f5ec73"))+
    theme_minimal() +
    theme(
      legend.position="none",
      plot.title = element_text(size=11),
      panel.background=element_rect(fill = "white"),
      plot.background=element_rect(fill = "white")
    ) +
    ggtitle("K27Ac") +
    xlab("")+
#  ylim(0,2)+
  ylab("log(TPM+1)")

my_comparisons <- list(c("0", "1"))
K27AcPlot <- K27AcPlot+
  stat_compare_means(comparisons = my_comparisons,label = "p.format", method = "wilcox.test")

ggsave(filename = file.path(boxplotDir,"K27AcvsExpression.png"),
       plot = K27AcPlot)

# K27me3
K27me3Plot <- tpm_matrix %>% filter(logmean_expression < quantile(tpm_matrix$logmean_expression, probs = 0.99)) %>%
  ggplot(aes(x = as.factor(K27me3), y = logmean_expression, fill = as.factor(K27me3))) +
  geom_quasirandom(color="grey", alpha=0.5)+
  geom_boxplot(outlier.shape = NA) +
  scale_fill_viridis(discrete = TRUE, alpha=0.3) +
#  geom_jitter(color="#363636", size=0.05, alpha=0.3) +
  scale_fill_manual(values = c("#9c71a6", "#f5ec73"))+
  theme_minimal() +
  theme(
    legend.position="none",
    plot.title = element_text(size=11),
    panel.background=element_rect(fill = "white"),
    plot.background=element_rect(fill = "white")
  ) +
  ggtitle("K27me3") +
  xlab("")+
#  ylim(0,2)+
  ylab("log(TPM+1)")

my_comparisons <- list(c("0", "1"))
K27me3Plot <- K27me3Plot+
  stat_compare_means(comparisons = my_comparisons,label = "p.format", method = "wilcox.test")

ggsave(filename = file.path(boxplotDir,"K27me3vsExpression.png"),
       plot = K27me3Plot)


# K4me3
K4me3Plot <- tpm_matrix %>% filter(logmean_expression < quantile(tpm_matrix$logmean_expression, probs = 0.99)) %>%
  ggplot(aes(x = as.factor(K4me3), y = logmean_expression, fill=as.factor(K4me3))) +
  geom_quasirandom(color="grey", alpha=0.5)+
  geom_boxplot(outlier.shape = NA) +
  scale_fill_viridis(discrete = TRUE, alpha=0.3) +
#  geom_jitter(color="#363636", size=0.05, alpha=0.3) +
  scale_fill_manual(values = c("#9c71a6", "#f5ec73"))+
  theme_minimal() +
  theme(
    legend.position="none",
    plot.title = element_text(size=11),
    panel.background=element_rect(fill = "white"),
    plot.background=element_rect(fill = "white")
  ) +
  ggtitle("K4me3") +
  xlab("")+
#  ylim(0,2)+
  ylab("log(TPM+1)")

my_comparisons <- list(c("0", "1"))
K4me3Plot <- K4me3Plot+
  stat_compare_means(comparisons = my_comparisons,label = "p.format", method = "wilcox.test")

ggsave(filename = file.path(boxplotDir,"K4me3vsExpression.png"),
       plot = K4me3Plot)


# plot expression against fragment counts
# read in feature count files
featurecountFiles <- list.files("../results/featureCounts_consensusPeaks", pattern= ".txt$", full.names=T)
samplenames <- str_remove(basename(samplefiles),".txt")
names(samplefiles) <- samplenames

# Use H3K27me3 only

K27me3Dir <- file.path(resDir, "K27me3vsExpression")
if (!file.exists(K27me3Dir)){dir.create(K27me3Dir)}

#
K27me3featurecountFile <- featurecountFiles[2]
K27me3featurecount_df <- read.table(K27me3featurecountFile, sep = "\t", header = TRUE)
K27me3featurecount_df$Start <- K27me3featurecount_df$Start + 1
merged_df <- merge(
  peak_annotation_df$K27me3.consensusPeaks, 
  K27me3featurecount_df, 
  by.x = c("start", "end"), 
  by.y = c("Start", "End")
)
unique_merged_df <- merged_df %>%
  distinct(start, end, geneId, .keep_all = TRUE)
K27me3featurecount_df <- unique_merged_df %>%
  mutate(K27me3_count = rowMeans(dplyr::select(., 21:23))) %>%
  mutate(H3_count = rowMeans(dplyr::select(., 24:26)))%>%
  group_by(geneId) %>%
  summarize(
    K27me3_count = sum(K27me3_count, na.rm = TRUE),
    H3_count = sum(H3_count, na.rm = TRUE)
  )
K27me3featurecount_df_withExpression <- merge(
  K27me3featurecount_df, 
  tpm_matrix, 
  by.x = "geneId", 
  by.y = "gene",
  all.x = TRUE  # Use all.x = TRUE if you want to keep all rows from K27me3featurecount_df
)
K27me3featurecount_df_withExpression <- K27me3featurecount_df_withExpression %>% mutate(K27me3OverH3 = K27me3_count/H3_count)
scatterplot <- K27me3featurecount_df_withExpression %>%
#  filter(logmean_expression > 0) %>%
ggplot(aes(y = logmean_expression, x = K27me3OverH3)) +
  geom_point(size = 1, color ="#363636", alpha = 0.7) +
  labs(
    y = "logTPM+1",
    x = "H3K27me3/H3",
    title = "Expression ~ H3K27me3/H3"
  ) +
  theme(panel.background=element_rect(fill = "white"),
                plot.background=element_rect(fill = "white"))

ggsave(filename = file.path(K27me3Dir, "scatterPlot.png"), scatterplot)

# genes with low expression level has higher K27me3/H3

K27me3featurecount_df_withExpression <- K27me3featurecount_df_withExpression %>%
  mutate(ExpressionCategory = ifelse(logmean_expression > median(logmean_expression, na.rm = TRUE), "Above Median", "Below Median"))

K27me3featurecount_df_withExpression$ExpressionCategory <- factor(K27me3featurecount_df_withExpression$ExpressionCategory, levels = c("Below Median", "Above Median"))

boxplot <- K27me3featurecount_df_withExpression %>%
  filter(is.na(ExpressionCategory) == F) %>%
  ggplot(aes(x = ExpressionCategory, y = K27me3OverH3, fill=ExpressionCategory)) +
  geom_quasirandom(color="grey", alpha=0.5)+
  geom_boxplot(outlier.shape = NA) +
#  scale_fill_viridis(discrete = TRUE, alpha=0.3) +
#  geom_jitter(color="#363636", size=0.05, alpha=0.3) +
  scale_fill_manual(values = c("#9c71a6", "#f5ec73"))+
  theme_minimal() +
  theme(
    legend.position="none",
    plot.title = element_text(size=11),
    panel.background=element_rect(fill = "white"),
    plot.background=element_rect(fill = "white")
  ) +
  ggtitle("H3K27me3/H3 ~ Expression") +
  xlab("")+
#  ylim(1,6)+
  ylab("H3K27me3/H3")
  
my_comparisons <- list(c("Below Median", "Above Median"))
boxplot <- boxplot +
  stat_compare_means(comparisons = my_comparisons,label = "p.format", method = "wilcox.test")

ggsave(filename = file.path(K27me3Dir, "boxPlot.png"), boxplot)  
  
  
# plot the other way around: group by H3K27me3 level and plot expression
K27me3featurecount_df_withExpression <- K27me3featurecount_df_withExpression %>%
  mutate(K27me3Category = ifelse(K27me3OverH3 > median(K27me3OverH3, na.rm = TRUE), "Above Median", "Below Median")) %>%
  mutate(K27me3Category = factor(K27me3Category, levels = c("Below Median", "Above Median")))
  

boxplot2 <- K27me3featurecount_df_withExpression %>% filter(logmean_expression < quantile(K27me3featurecount_df_withExpression$logmean_expression, probs = 0.99, na.rm = T)) %>%
  filter(is.na(K27me3Category) == F) %>%
  ggplot(aes(x = K27me3Category, y = logmean_expression, fill=K27me3Category)) +
  geom_quasirandom(color="grey", alpha=0.5)+
  geom_boxplot(outlier.shape = NA) +
#  scale_fill_viridis(discrete = TRUE, alpha=0.3) +
#  geom_jitter(color="#363636", size=0.05, alpha=0.3) +
  scale_fill_manual(values = c("#9c71a6", "#f5ec73"))+
  theme_minimal() +
  theme(
    legend.position="none",
    plot.title = element_text(size=11),
    panel.background=element_rect(fill = "white"),
    plot.background=element_rect(fill = "white")
  ) +
  ggtitle("Expression ~ H3K27me3/H3") +
  xlab("H3K27me3 / H3")+
#  ylim(0,2)+
  ylab("Expression")

my_comparisons <- list(c("Below Median", "Above Median"))
boxplot2 <- boxplot2+
  stat_compare_means(comparisons = my_comparisons,label = "p.format", method = "wilcox.test")

ggsave(filename = file.path(K27me3Dir, "boxPlot2.png"), boxplot2)  










