#!/bin/bash
#SBATCH --job-name=featureCounts
#SBATCH --output=../logs/SLURM_out/%A_%a.out
#SBATCH --error=../logs/SLURM_err/%A_%a.err
#SBATCH --array=1
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=2G
#SBATCH --time=4:00:00

eval "$(conda shell.bash hook)"
conda activate featurecounts

# Chip
safdir="../results/peaks_CTvsChip_saf"
bamdirChip="../data_fromOtherProjects/bam_ChIPseq"
outdir="../results/featureCounts_CTvsChip"
mkdir -p ${outdir}

for i in ${safdir}/GE30H_K27me3.consensusPeaks.bed.saf; do
featureCounts -T 16 -O -F SAF -a ${i} -o ${outdir}/featureCounts.ChipK27me3.txt \
${bamdirChip}/SRR3928029_picard.dupRemove.bam ${bamdirChip}/SRR3928030_picard.dupRemove.bam \
${bamdirChip}/SRR3928031_picard.dupRemove.bam &> ${outdir}/ChipK27me3.log
done

## this ChIP-seq is single-end sequenced
## H3 = SRR3928026-28
## K27me3 = SRR3928029-31

# CT
bamdirCT="../results/picard_rm"
for i in ${safdir}/K27me3.consensusPeaks.bed.saf; do
featureCounts -T 16 -O -p -F SAF -a ${i} -o ${outdir}/featureCounts.CTK27me3.txt \
${bamdirCT}/323541_09_picard.dupRemove.bam ${bamdirCT}/323541_10_picard.dupRemove.bam \
${bamdirCT}/351531_45_picard.dupRemove.bam &> ${outdir}/CTK27me3.log
done