#!/bin/bash

refdir="../reference_data"

# download data from TAIR
# https://www.arabidopsis.org/download/list?dir=Genes%2FTAIR10_genome_release%2FTAIR10_gff3
# download TAIR10_GFF3_genes.gff

outDir="../results/heatplot_exonIntronJunctions"
mkdir -p ${outDir}

cp ${refdir}/TAIR10_GFF3_genes.gff ${outDir}/
cat ${outDir}/TAIR10_GFF3_genes.gff | awk '$3 == "gene"' > ${outDir}/genes.gff
cat ${outDir}/TAIR10_GFF3_genes.gff | awk '$3 == "exon"' > ${outDir}/exons.gff
# remove the first exons (used for plotting right junctions), and the last exons (used for plotting the left junction)
awk 'NR==FNR{a[$1" "$4]; next} !($1" "$4 in a)' ${outDir}/genes.gff ${outDir}/exons.gff > ${outDir}/exons_exceptFirst.gff
awk 'NR==FNR{a[$1" "$5]; next} !($1" "$5 in a)' ${outDir}/genes.gff ${outDir}/exons.gff > ${outDir}/exons_exceptLast.gff

# convert to bed
awk 'BEGIN {OFS="\t"} {print $1, $4-1, $5-1, $9, ".", $7}' ${outDir}/exons_exceptFirst.gff > ${outDir}/exons_exceptFirst.bed
awk 'BEGIN {OFS="\t"} {print $1, $4-1, $5-1, $9, ".", $7}' ${outDir}/exons_exceptLast.gff > ${outDir}/exons_exceptLast.bed

shuf -n 2000 ${outDir}/exons_exceptFirst.bed > ${outDir}/exons_exceptFirst.random2000.bed
shuf -n 5000 ${outDir}/exons_exceptFirst.bed > ${outDir}/exons_exceptFirst.random5000.bed

shuf -n 2000 ${outDir}/exons_exceptLast.bed > ${outDir}/exons_exceptLast.random2000.bed
shuf -n 5000 ${outDir}/exons_exceptLast.bed > ${outDir}/exons_exceptLast.random5000.bed