#!/bin/bash

peakDir="../results/macs2_noBroad"
outdir="../results/peakStats_noBroad"
mkdir -p ${outdir}
echo -e "sample\tpeakNumber\taveragePeakLength\tpercentage_genome_covered" > ${outdir}/peakNumberLength.tsv


for i in $(ls ${peakDir}); do 
  file=${peakDir}/${i}/${i}.narrow.q0.05_peaks.narrowPeak
  line_count=$(cat "$file" | wc -l)
  avg_Length=$(cat $file | awk -F '\t' 'function abs(x) {return ((x < 0.0) ? -x : x)} {print abs($3 - $2)}' | awk '{ sum += $1; count++ } END { if (count > 0) print sum / count }')
  percent_genome_covered=$(echo "scale=6; $line_count * $avg_Length / 119481543 * 100" | bc)
  echo -e "${i}\t$line_count\t$avg_Length\t$percent_genome_covered" >> ${outdir}/peakNumberLength.tsv
done