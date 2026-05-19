#!/bin/bash
#SBATCH --job-name=fastp
#SBATCH --output=../logs/SLURM_out/%A_%a.out
#SBATCH --output=../logs/SLURM_err/%A_%a.err
#SBATCH --array=1-62
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=14400
#SBATCH --time=4:00:00

eval "$(conda shell.bash hook)"
conda activate fastp

sample=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ../meta/listFastp.txt)

mkdir -p ../results/fastp
mkdir -p ../logs/fastp_log

fastp -w 4 -l 30 --trim_poly_x --poly_x_min_len 32 \
-i ../raw_data/fastq/${sample}_R1_001.fastq.gz \
-I ../raw_data/fastq/${sample}_R2_001.fastq.gz \
-o ../results/fastp/${sample}_R1.fastq.gz \
-O ../results/fastp/${sample}_R2.fastq.gz \
-h ../logs/fastp_log/${sample}.fastq.html \
-j ../logs/fastp_log/${sample}.fastq.json