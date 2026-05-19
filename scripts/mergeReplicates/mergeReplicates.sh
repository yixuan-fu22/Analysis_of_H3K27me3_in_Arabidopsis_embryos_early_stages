#!/bin/bash
#SBATCH --job-name=samtoolsMergeRep
#SBATCH --output=../../logs/SLURM_out/%A_%a.out
#SBATCH --error=../../logs/SLURM_err/%A_%a.err
#SBATCH --array=1-4
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=4G
#SBATCH --time=4:00:00

eval "$(conda shell.bash hook)"
conda activate samtools

metafile="./listMergeReplicates.tsv"
hist=$(sed -n "$((SLURM_ARRAY_TASK_ID+0))p" "${metafile}" | awk '{print $1}')
rep1=$(sed -n "$((SLURM_ARRAY_TASK_ID+0))p" "${metafile}" | awk '{print $2}')
rep2=$(sed -n "$((SLURM_ARRAY_TASK_ID+0))p" "${metafile}" | awk '{print $3}')
rep3=$(sed -n "$((SLURM_ARRAY_TASK_ID+0))p" "${metafile}" | awk '{print $4}')

## use sorted, filterred bam in samtools_sort to merge
indir="../../results/samtools_sort"
outdir="../../results/mergedBam"
mkdir -p ${outdir}

# Samtools sort: merge multiple sorted alignment files, producing a single sorted output file that contains all the input records and maintains the existing sort order.

samtools merge --threads 8 -f -o ${outdir}/${hist}_merge.q10.sorted.bam ${indir}/${rep1}.q10.sorted.bam \
${indir}/${rep2}.q10.sorted.bam ${indir}/${rep3}.q10.sorted.bam

## count the number of reads to confirm


nreadRep1=$(samtools view --threads 8 -c ${indir}/${rep1}.q10.sorted.bam)
nreadRep2=$(samtools view --threads 8 -c ${indir}/${rep2}.q10.sorted.bam)
nreadRep3=$(samtools view --threads 8 -c ${indir}/${rep3}.q10.sorted.bam)
nreadMerge=$(samtools view --threads 8 -c ${outdir}/${hist}_merge.q10.sorted.bam)

echo rep1 ${nreadRep1}
echo rep2 ${nreadRep2}
echo rep3 ${nreadRep3}
echo total $((${nreadRep1} + ${nreadRep2} + ${nreadRep3}))
echo merge ${nreadMerge}

