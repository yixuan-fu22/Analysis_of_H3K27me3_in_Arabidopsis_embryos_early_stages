# info about this project
This is the analysis for the new CUT&Tag datasets (order 35153), which I got in May, 2024. 

The dataset includes three parts:
1. the embryos at later stages: walking sticks, bent cotlyton, mature green, and mature embryos
2. the seedlings: for 7D seedlings, I have H3K27me3, H3K27Ac, and H3K4me3
3. the heart-stage emrbyos: H3K27me3 at different numbers

I will processing all the datasets, together with the 14D seedling and late-heart stage from order 32354 and globular / heart-stage datasets from order 33693. The goals are:

(1) compare between different embryo stages and seedlings (dynamics)
(2) access H3K4me3 and H3K27Ac in seedlings (if they work)
(3) access H3K27me3 with different number of heart-stage embryos (the effect of low-amount material)

# get data
## download o35153 data from fgcz
```
cd raw_data/fastq
sftp  -P 666 yifu@fgcz-gstore.uzh.ch
sftp> cd /projects/p32106
sftp> get -r o35153_NovaSeq_240522_X074
sftp> exit
```
## keep a copy of rawdata in shareas
```
cp -r o35153_NovaSeq_240522_X074 /shares/grossniklaus.botinst.uzh/yifu/raw_data/
mv o35153_NovaSeq_240522_X074/* .
rmdir o35153_NovaSeq_240522_X074
```
## copy o32354 and o33693 data
```
cp ~/data/o32354_NextSeq_230803_NS2k-162/copy_of_original_o32354_NextSeq_230803_NS2k-162/*.fastq.gz .
cp ~/data/o33693_NextSeq_231211_NS2k-228/*.fastq.gz .
```
## remove libraries known to be low-quality
```
rm *LHemb-H3-*
rm *LHemb-NoPrimary*
rm *LHemb-H3K4me3*
```
## renaming the files
```
ls * > ../../meta/originalFilenames.txt ## keep track of the original names
for i in *; do mv $i ${i/-*_R/_R}; done
```
## the file name format now: ## there are 62 datasets in total
```
ls
323541_01_R1_001.fastq.gz  336931_06_R2_001.fastq.gz  
351531_05_R1_001.fastq.gz  351531_15_R2_001.fastq.gz  ...
```

# Pre-processing
## fastqc
```
sbatch fastqc.sh
```
## fastp
```
for i in *; do echo ${i:0:9}; done | uniq > ../../meta/listFastp.txt
sbatch fastp.sh
```
## fastqc again
```
sbatch fastqc2.sh
```

# Alignment
## prepare ref genome and index for bowtie2 ## copy from previous project
```
cd ../reference_data/
cp -r /shares/grossniklaus.botinst.uzh/yifu/withPublicData_embryosSeedlings_H3K27me3/reference_data/* .
```
## bowtie2
```
cd ../meta
cp listFastp.txt listBowtie2.txt
cd ../script
sbatch bowtie2.sh
```
##
Apperently I got low alignment rate (20%) for most of the H3K27me3; I will see how much they are aligned to E coli genome

## Get E coli genome and index by bowtie2
```
cd ../reference_data
mkdir refGenomeEcoli
cd refGenomeEcoli
conda activate ncbi_datasets 
datasets download genome accession GCF_000005845.2 --include gff3,rna,cds,protein,genome,seq-report ### download Genome assembly ASM584v2 from NCBI (https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000005845.2/)
unzip ncbi_dataset.zip
cp ncbi_dataset/data/GCF_000005845.2/*.fna .
rm ncbi_dataset.zip ### genome file = GCF_000005845.2_ASM584v2_genomic.fna
bash bowtie2_index_ecoli.sh ### index
```
## align to Ecoli genome
```
sbatch bowtie2_ecoli.sh
```

# Filter by MAPQ and sort by samtools
```
cd ../meta
cp listBowtie2.txt listSamtools.txt
cd ../scripts
sbatch samtools.sh
```

# Mark and remove duplicates by Picard
```
cd ../meta
cp listSamtools.txt listPicard.txt
cd ../scripts
sbatch picard.sh
```

# Get number of reads for bam files before, after filter, and after deduplication 
```
sbatch samtools_stats.sh
cd ../results/samtools_stats
echo "sample,aligned,filtered,sorted,dupMarked,dupRemoved" > AlignSummary.csv && for i in *.txt; do echo $(sed -n "2p" $i) >> AlignSummary.csv; done
cd ../scripts
```

# convert to .bed by bedtools (required for get FRiP)
```
sbatch bamtobed.sh
```

# Peak calling
```
## peak calling with MACS2 ## clean bam files at /results/picard_rm
cd ../meta
echo number$'\t'sample$'\t'control$'\t'tissue$'\t'hist > peakcallingList.tsv # enter samples and controls in Excel
cd ../scripts
sbatch macs2.sh
```

# Get Peak Stats
```
bash getPeakStats.sh
bash getFRiP.sh
# conbine stats files # cd ../results/peakStats
paste peakNumberLength.tsv FRiP.tsv | awk 'BEGIN{OFS="\t"}{$5=""; print $0}' > peakCallingSummary.tsv
```

# Call Narrow Peaks
```
# I am curious to see how peak calling works without --broad arguement, as it may make sense for K4me3 and K27Ac
sbatch macs2_noBroad.sh
bash getPeakStats_noBroad.sh
cp ../results/macs2_noBroad/*/*.narrowPeak ../results/narrowPeaks/
# I think broad peaks make more sense
```

## Visualization
```
## convert to bigwig for visuallization
### get the chrom.size file required by bdgsort
bash get_chromsize.sh
### bdgcmp, sort, and convert to bigwig
sbatch bdg_to_bigwig.sh
### Also, make bigwigs for original signal and and controls using bamcoverage (not background corrected)
sbatch bamcoverage.sh
### Copy all peak files to a seperated folder
mkdir ../results/broadPeaks
cd ../results/macs2
cp */*broadPeak ../broadPeaks
```

# ChIPseeker to get a profile of the peaks
Move to R (../Rproject)
ChIPseeker_allpeaks.R ## With ChIPseeker I found H3K4me3 peaks are mostly at promoters/5'UTR/1st Exon; H3K27Ac are mostly around gene bodies

# Use consensus voting to get Consunsense peaks
sbatch bedtools_getConsensusPeaks.sh
cd ../results/bedtools_consensusPeak
for i in *.bed; do wc -l $i; done > consensusPeakStats.tsv

# ChIPseeker on Consunsense peaks
Move to R (../Rproject)


# ChIPpeakAnno to get Venn plots, and distribution on genomic features
ChIPpeakAnno_consensuspeaks.R
ChIPpeakAnno_consensuspeaks_2.R

## After discussion with Sara on 03/06/24, there are some more task to do in order to write a method paper
# Make bigwigs with combined replicates
```
## merge and processing
cd mergeReplicates
for i in mergeReplicates*.sh; do bash ${i}; done
cd .. ## back to scripts/
sbatch mergeReplicates/picard.sh
sbatch mergeReplicates/bamcoverage.sh
sbatch mergeReplicates/macs2 # macs2 to get control lamda file for background correction
sbatch mergeReplicates/bdg_to_bigwig.sh
## visualization with pygenometracks
### I will work on pygenometracks later
```

# Venn diagram showing overlap between different marks
```
## Overlap between peaks was done by ChIPpeakAnno
## Here plot overlap between genes
## Marked genes are stored at ../results/ChIPseeker_consensuspeaks/markedGenes
## Plot overlap with R
../Rproject/plotGeneOverlap.R
```

# Heat maps around gene bodies
```
bash plotHeatmap_getGenesBed.sh
sbatch plotHeatmap_mergedReplicates.sh
# 
sbatch plotHeatmap_mergedReplicates_backgroundCorrected.sh
```

# Overlap with transcriptome data
```
# copy rna seq cpm matrix from project 'embryoSeedlingFlower_RNAseq'
cp cp -r /shares/grossniklaus.botinst.uzh/yifu/embryoSeedlingFlower_RNAseq/results/tpm ../data_fromOtherProjects/
# SDL data from E-MTAB-10965; SDL2 data from SRR2500947/SRR1931614
# featureCount to count the read number on peaks
# R
overlapWithTranscriptome.R
# featureCounts to get the number of reads on each peak
bash bed_to_saf_consensusPeaks.sh
sbatch featureCounts_consensusPeaks.sh
# go back to R to plot read counts vs expression
overlapWithTranscriptome.R
```

# Comparison between ChIP-seq and CUT&Tag peaks
```
# copy ChIPseq and ChIPmentation consensus peaks to this project
cp /shares/grossniklaus.botinst.uzh/yifu/withPublicData_embryosSeedlings_H3K27me3/results/bedtools_merge_peaks/GE30H_K27me3.consensusPeaks.bed \
/shares/grossniklaus.botinst.uzh/yifu/withPublicData_embryosSeedlings_H3K27me3/results/bedtools_merge_peaks/SDL10D_K27me3.consensusPeaks.bed \
../data_fromOtherProjects/ChIPseq_peaks/
# GE30H = GSE84483, Jun Xiao et al 2017 Nat Gen
# SDL10D = Danling Zhu et al 2023 Nat Gen, ChIPmentation
# Overlap using ChIPpeakAnno
# R
ChIPpeakAnno_ChIPseqvsCutTag.R
# use feature count to count reads for each peak; expect: common peaks have more reads than specific peaks
# copy ChIPseq bams to this project
cp /shares/grossniklaus.botinst.uzh/yifu/withPublicData_embryosSeedlings_H3K27me3/results/picard_rm/SRR* ../data_fromOtherProjects/bam_ChIPseq/
# featureCount
sbatch featureCounts_CTvsChip.sh
# back to R
ChIPpeakAnno_ChIPseqvsCutTag.R
```

# Motif analysis
```
# get all replicates of ChIPseq and ChIPmentation peaks for comparison
cp /shares/grossniklaus.botinst.uzh/yifu/withPublicData_embryosSeedlings_H3K27me3/results/macs2_broadpeakFilesOnly/*SDL10D* /shares/grossniklaus.botinst.uzh/yifu/withPublicData_embryosSeedlings_H3K27me3/results/macs2_broadpeakFilesOnly/*GE30H* ../data_fromOtherProjects/ChIPpeaks_allrep
# R
ChIPpeakAnno_consensuspeaks_2.R
```

# Heatplot (reference pont) around Exon-Intron Junctions
```
bash plotHeatmap_getExonBed.sh
sbatch plotHeatmap_leftjunctions.sh
sbatch plotHeatmap_rightjunctions.sh
```

# Analysis of CUT&Run dataset
```
# analyze CUT&RUN dataset GSE123602 from Zhangetal2019 in another project p005
```

# Peak Calling for ChIP-seq, CUT&Tag with a more strict parameter
```
# Hopefully, some non-specific peaks will be removed
```
