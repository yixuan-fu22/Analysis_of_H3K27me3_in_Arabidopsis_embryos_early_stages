eval "$(conda shell.bash hook)"
conda activate samtools

fastaDir="../reference_data/refGenome"
outdir="../meta"

cp ${fastaDir}/TAIR10_chr_all.fas.gz ${outdir}/
bgzip -dk ${outdir}/TAIR10_chr_all.fas.gz
samtools faidx -f ${outdir}/TAIR10_chr_all.fas
cat ${outdir}/TAIR10_chr_all.fas.fai | awk '{print $1,$2}' | sed 's_ _\t_' > ${outdir}/TAIR10.chrom.size
rm ${outdir}/TAIR10_chr_all.fas.gz ${outdir}/TAIR10_chr_all.fas ${outdir}/TAIR10_chr_all.fas.fai
