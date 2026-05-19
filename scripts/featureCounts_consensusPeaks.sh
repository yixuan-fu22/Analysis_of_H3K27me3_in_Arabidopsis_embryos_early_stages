#!/bin/bash
#SBATCH --job-name=featureCounts
#SBATCH --output=../logs/SLURM_out/%A_%a.out
#SBATCH --error=../logs/SLURM_err/%A_%a.err
#SBATCH --array=1-3
#SBATCH --cpus-per-task=16
#SBATCH --mem-per-cpu=2G
#SBATCH --time=4:00:00

eval "$(conda shell.bash hook)"
conda activate featurecounts


safdir="../results/bedtools_consensusPeak_saf"
bamdir="../results/picard_rm"

outdir="../results/featureCounts_consensusPeaks"
mkdir -p ${outdir}

metafile="./seedlingDatasetsList.tsv"

hist=$(sed -n "$((SLURM_ARRAY_TASK_ID+0))p" "${metafile}" | awk '{print $1}')
rep1=$(sed -n "$((SLURM_ARRAY_TASK_ID+0))p" "${metafile}" | awk '{print $2}')
rep2=$(sed -n "$((SLURM_ARRAY_TASK_ID+0))p" "${metafile}" | awk '{print $3}')
rep3=$(sed -n "$((SLURM_ARRAY_TASK_ID+0))p" "${metafile}" | awk '{print $4}')
H3rep1=$(sed -n "4p" "${metafile}" | awk '{print $2}')
H3rep2=$(sed -n "4p" "${metafile}" | awk '{print $3}')
H3rep3=$(sed -n "4p" "${metafile}" | awk '{print $4}')


for i in ${safdir}; do
featureCounts -T 16 -O -p -F SAF -a ${safdir}/${hist}.consensusPeaks.bed.saf -o ${outdir}/featureCounts.${hist}.txt \
${bamdir}/${rep1}_picard.dupRemove.bam ${bamdir}/${rep2}_picard.dupRemove.bam \
${bamdir}/${rep3}_picard.dupRemove.bam ${bamdir}/${H3rep1}_picard.dupRemove.bam \
${bamdir}/${H3rep2}_picard.dupRemove.bam ${bamdir}/${H3rep3}_picard.dupRemove.bam \
&> ${outdir}/${hist}.log
done









