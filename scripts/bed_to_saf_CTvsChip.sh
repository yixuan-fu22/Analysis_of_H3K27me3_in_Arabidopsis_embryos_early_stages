#!/bin/bash

peakdirCT="../results/bedtools_consensusPeak"
peakdirChip="../data_fromOtherProjects/ChIPseq_peaks"
safdir="../results/peaks_CTvsChip_saf"
mkdir -p ${safdir}

for i in ${peakdirChip}/GE30H_K27me3.consensusPeaks.bed; do
awk 'OFS="\t" {print $1"."$2"."$3, $1, $2, $3, "."}' ${i} > ${safdir}/$(basename ${i}).saf
done &&
for i in ${peakdirCT}/K27me3.consensusPeaks.bed; do
awk 'OFS="\t" {print $1"."$2"."$3, $1, $2, $3, "."}' ${i} > ${safdir}/$(basename ${i}).saf
done