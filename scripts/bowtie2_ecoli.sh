#!/bin/bash
#SBATCH --job-name=bowtie2
#SBATCH --output=../logs/SLURM_out/%A_%a.out
#SBATCH --output=../logs/SLURM_err/%A_%a.err
#SBATCH --array=1-62
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=14400
#SBATCH --time=8:00:00

eval "$(conda shell.bash hook)"
conda activate bowtie2

# Read the sample name from the file based on the SLURM array task ID
sample=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ../meta/listBowtie2.txt)


# Bowtie2
cores=${SLURM_CPUS_PER_TASK}
ref="../reference_data/bowtie2_index_ecoli/Ecoli_ASM584v2"
inputdir="../results/fastp"
R1="${inputdir}/${sample}_R1.fastq.gz"
R2="${inputdir}/${sample}_R2.fastq.gz"
outdir="../results/bowtie2_ecoli"
logdir="../logs/bowtie2_ecoli_log"

mkdir -p ${outdir}
mkdir -p ${logdir}

(bowtie2 --local --very-sensitive --no-mixed --no-discordant --phred33 -I 10 -X 700 \
-p ${cores-1} -x ${ref} -1 ${R1} -2 ${R2} \
| samtools view -b -F 0x04 -o ${outdir}/${sample}.bam) \
&> ${logdir}/${sample}.log