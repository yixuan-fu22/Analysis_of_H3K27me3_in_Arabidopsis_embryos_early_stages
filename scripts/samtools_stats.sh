#!/bin/bash
#SBATCH --job-name=samtools_stats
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
logdir="../logs/samtools"
mkdir -p $logdir

inCount=$(samtools view -c "${indir}/${sample}.bam")
qCount=$(samtools view -c "${qdir}/${sample}.q${minQualityScore}.bam")
sortCount=$(samtools view -c "${sortdir}/${sample}.q${minQualityScore}.sorted.bam")

markDir="../results/picard_mark"
dupRemoveDir="../results/picard_rm"

markCount=$(samtools view -c "${markDir}/${sample}_picard.dupMark.bam")
dupRemoveCount=$(samtools view -c "${dupRemoveDir}/${sample}_picard.dupRemove.bam")

outdir="../results/samtools_stats"
mkdir -p ${outdir}

echo "sample,aligned,filtered,sorted,dupMarked,dupRemoved" > ${outdir}/${sample}.txt
echo "$sample","$inCount","$qCount","$sortCount","$markCount","$dupRemoveCount" >> ${outdir}/${sample}.txt 