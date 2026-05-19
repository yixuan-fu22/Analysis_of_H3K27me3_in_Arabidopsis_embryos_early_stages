#!/bin/bash
#SBATCH --job-name=macs2
#SBATCH --output=../logs/SLURM_out/%A_%a.out
#SBATCH --error=../logs/SLURM_err/%A_%a.err
#SBATCH --array=1-37
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2G
#SBATCH --time=4:00:00

eval "$(conda shell.bash hook)"
conda activate MACS2

metafile="../meta/peakcallingList.tsv"
sample=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "${metafile}" | awk '{print $2}')
control=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "${metafile}" | awk '{print $3}')
#datatype=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "${metafile}" | awk '{print $7}' | tr -d '[:space:]')
sampledir="../results/picard_rm"
controldir="../results/picard_rm"
outdir="../results/macs2"
logdir="../logs/macs2"
mkdir -p "$outdir"
mkdir -p "$logdir"
q_value=0.05


(macs2 callpeak -t "$sampledir"/${sample}_picard.dupRemove.bam \
      -c "$controldir"/${control}_picard.dupRemove.bam \
      -f BAMPE -g 119481543 -n ${sample}.broad.q"$q_value" \
      --outdir "$outdir"/"$sample" \
      --nomodel \
      -q "$q_value" --broad --broad-cutoff 0.1 -B --SPMR) \
      2> "$logdir"/${sample}.broad.q"$q_value".summary.txt