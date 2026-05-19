#!/bin/bash

refdir="../reference_data"

# download data from TAIR
# https://www.arabidopsis.org/download/list?dir=Genes%2FTAIR10_genome_release%2FTAIR10_gff3
# download TAIR10_GFF3_genes.gff

outdir="../results/heatplot"
mkdir -p ${outdir}

awk 'BEGIN {OFS="\t"} $3 == "gene" {print $1, $4-1, $5-1, $9, ".", $7}' ${refdir}/TAIR10_GFF3_genes.gff > ${outdir}/TAIR10_GFF3_genes.bed

# also make bed for random 2000/5000 genes, which runs much faster

shuf -n 2000 ${outdir}/TAIR10_GFF3_genes.bed > ${outdir}/TAIR10_GFF3_genes.random2000.bed
shuf -n 5000 ${outdir}/TAIR10_GFF3_genes.bed > ${outdir}/TAIR10_GFF3_genes.random5000.bed