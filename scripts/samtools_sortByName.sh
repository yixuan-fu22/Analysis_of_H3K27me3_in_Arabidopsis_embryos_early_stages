#!/bin/bash
#SBATCH --job-name=samtools
#SBATCH --output=../logs/SLURM_out/%A_%a.out
#SBATCH --error=../logs/SLURM_err/%A_%a.err
#SBATCH --array=1-62
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2G
#SBATCH --time=4:00:00

# This scripts included samtools_

eval "$(conda shell.bash hook)"
conda activate samtools

indir="../results/picard_rm"
sortdir="../results/picard_rm_sortByName"
sample=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ../meta/listSamtools.txt)
mkdir -p ${sortdir}

samtools sort -n --output-fmt BAM ${indir}/${sample}_picard.dupRemove.bam \
-o ${sortdir}/${sample}_picard.dupRemove.sorted.bam
# sort by name -n as required by bedtools bedtobam