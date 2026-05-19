#!/bin/bash
#SBATCH --job-name=picard
#SBATCH --output=../logs/SLURM_out/%A_%a.out
#SBATCH --error=../logs/SLURM_err/%A_%a.err
#SBATCH --array=1-4
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2G
#SBATCH --time=4:00:00

eval "$(conda shell.bash hook)"
conda activate picard

metafile="./mergeReplicates/listMergeReplicates.tsv"
hist=$(sed -n "$((SLURM_ARRAY_TASK_ID+0))p" "${metafile}" | awk '{print $1}')
sample=${hist}_merge


sortdir="../results/mergedBam"

logdirMark="../logs/picardMark" # use the same dir for log and output as the individual replicates
logdirRemove="../logs/picardRemove"
minQualityScore=10
markDir="../results/picard_mark"
dupRemoveDir="../results/picard_rm"

mkdir -p $logdirMark
mkdir -p $logdirRemove
mkdir -p $markDir
mkdir -p $dupRemoveDir

picard MarkDuplicates -I "${sortdir}/${sample}.q${minQualityScore}.sorted.bam" \
-O ${markDir}/${sample}_picard.dupMark.bam \
--METRICS_FILE ${logdirMark}/${sample}.txt

picard MarkDuplicates -I "${sortdir}/${sample}.q${minQualityScore}.sorted.bam" \
-O ${dupRemoveDir}/${sample}_picard.dupRemove.bam \
--REMOVE_DUPLICATES true \
--METRICS_FILE ${logdirRemove}/${sample}.txt