#!/bin/bash

binLen=500
beddir="../results/picard_rm_bed"
outdir="../results/fragCount_genomicBins"
mkdir -p ${outdir}

sampleList="323541_09 323541_10 351531_45 351531_10 351531_22 351531_34 351531_11 351531_23 351531_35 351531_12 351531_24 351531_36"


for i in ${sampleList}; do
awk -v w=$binLen '{print $1, int(($2 + $3)/(2*w))*w + w/2}' ${beddir}/${i}_picard.dupRemove.bed | \
sort -k1,1V -k2,2n | uniq -c | awk -v OFS="\t" '{print $2, $3, $1}' |  sort -k1,1V -k2,2n  > ${outdir}/${i}.fragmentsCount.bin$binLen.bed
done