#!/bin/bash
#SBATCH --job-name=bamtobed
#SBATCH --output=../logs/SLURM_out/%A_%a.out
#SBATCH --error=../logs/SLURM_err/%A_%a.err
#SBATCH --array=1-62
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2G
#SBATCH --time=4:00:00

# This scripts includes samtools_sortByName.sh so it doesn't need to be run seperately

indir="../results/picard_rm"
beddir="../results/picard_rm_bed"
sample=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ../meta/listSamtools.txt)
mkdir -p ${beddir}

# make an intermediate dir for sorted bam
sortdir="../results/picard_rm_sortByName"
mkdir -p ${sortdir}

eval "$(conda shell.bash hook)"
conda activate samtools
samtools sort -n --output-fmt BAM ${indir}/${sample}_picard.dupRemove.bam \
-o ${sortdir}/${sample}_picard.dupRemove.sorted.bam

conda activate bedtools

bedtools bamtobed -i "${sortdir}"/"${sample}"_picard.dupRemove.sorted.bam -bedpe > "${beddir}"/"${sample}"_picard.dupRemove.bed