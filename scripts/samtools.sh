#!/bin/bash
#SBATCH --job-name=samtools
#SBATCH --output=../logs/SLURM_out/%A_%a.out
#SBATCH --error=../logs/SLURM_err/%A_%a.err
#SBATCH --array=1-62
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2G
#SBATCH --time=4:00:00

eval "$(conda shell.bash hook)"
conda activate samtools

indir="../results/bowtie2"
qdir="../results/samtools_view_q"
sortdir="../results/samtools_sort"
sample=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ../meta/listSamtools.txt)
minQualityScore="10"

mkdir -p ${qdir} ${sortdir}

samtools view -q ${minQualityScore} \
-b "${indir}/${sample}.bam" \
> "${qdir}/${sample}.q${minQualityScore}.bam" &&
samtools sort --output-fmt BAM \
"${qdir}/${sample}.q${minQualityScore}.bam" \
-o "${sortdir}/${sample}.q${minQualityScore}.sorted.bam"