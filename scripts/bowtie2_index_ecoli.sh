eval "$(conda shell.bash hook)"
conda activate bowtie2

indexdir="../reference_data/bowtie2_index_ecoli"
mkdir -p ${indexdir}

bowtie2-build ../reference_data/refGenomeEcoli/GCF_000005845.2_ASM584v2_genomic.fna \
${indexdir}/Ecoli_ASM584v2