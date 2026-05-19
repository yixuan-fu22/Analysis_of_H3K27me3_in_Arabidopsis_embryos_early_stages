#!/bin/bash
#SBATCH --job-name=bamcoverage
#SBATCH --output=../logs/SLURM_out/%A_%a.out
#SBATCH --error=../logs/SLURM_err/%A_%a.err
#SBATCH --array=1-4
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2G
#SBATCH --time=4:00:00


eval "$(conda shell.bash hook)"

metafile="./mergeReplicates/listMergeReplicates.tsv"
indir="../results/picard_rm"
hist=$(sed -n "$((SLURM_ARRAY_TASK_ID+0))p" "${metafile}" | awk '{print $1}')
sample=${hist}_merge
outdir="../results/bigwig_bamcoverage"
mkdir -p ${outdir}

# first index the bam file

conda activate samtools
samtools index ${indir}/${sample}_picard.dupRemove.bam -o ${indir}/${sample}_picard.dupRemove.bam.bai

# bamcoverage

conda activate deepTools
bamCoverage -b ${indir}/${sample}_picard.dupRemove.bam -o ${outdir}/SeqDepthNorm_${sample}.bw --binSize 10 \
--normalizeUsing RPGC --effectiveGenomeSize 119481543 --ignoreForNormalization chrC,chrM --extendReads --numberOfProcessors 4