#!/bin/bash

peakdir="../results/bedtools_consensusPeak"
safdir="../results/bedtools_consensusPeak_saf"
mkdir -p ${safdir}

for i in ${peakdir}/*.bed; do
awk 'OFS="\t" {print $1"."$2"."$3, $1, $2, $3, "."}' ${i} > ${safdir}/$(basename ${i}).saf
done