#!/bin/bash
#SBATCH --job-name=heatplot
#SBATCH --output=../logs/SLURM_out/%A_%a.out
#SBATCH --error=../logs/SLURM_err/%A_%a.err
#SBATCH --array=1
#SBATCH --cpus-per-task=12
#SBATCH --mem-per-cpu=4G
#SBATCH --time=4:00:00

eval "$(conda shell.bash hook)"
conda activate deepTools

# right junctions
outdir="../results/heatplot_exonIntronJunctions"
genesbed2000="${outdir}/exons_exceptFirst.random2000.bed"
genesbed5000="${outdir}/exons_exceptFirst.random5000.bed"
genesbed="${outdir}/exons_exceptFirst.bed"

indir="../results/bigwig_macs2"
input="${indir}/K4me3_merge_FE.bw ${indir}/K27Ac_merge_FE.bw ${indir}/K27me3_merge_FE.bw"

indir2="../data_fromOtherProjects/bw_ChIPseq"
input2=$(ls ${indir2}/*.bw)

name="leftJunctions"
output="${outdir}/${name}"

computeMatrixAndPlot(){
    # $1 = input bed
    # $2 = name (2000, 5000, or all)
    # $3 = length (bp)
    computeMatrix reference-point -S ${input} ${input2} \
    --referencePoint TSS \
    -R ${1} -b ${3} -a ${3} --skipZeros \
    --missingDataAsZero \
    -o "${output}.${2}.matrix_gene.mat.gz" -p 12 &&
    plotHeatmap -m "${output}.${2}.matrix_gene.mat.gz" -out "${output}.${2}.${3}.png" --sortUsing sum \
    --colorMap Blues \
    --heatmapHeight 20 --heatmapWidth 15
}
## 170 = average intron length; 250 = average exon length

# computeMatrixAndPlot "${genesbed2000}" "2000" 200 &&
# computeMatrixAndPlot "${genesbed5000}" "5000" 200 &&
# computeMatrixAndPlot "${genesbed}" "all" 200 &&
# computeMatrixAndPlot "${genesbed2000}" "2000" 80 &&
# computeMatrixAndPlot "${genesbed5000}" "5000" 80 &&
# computeMatrixAndPlot "${genesbed}" "all" 80

computeMatrixAndPlot "${genesbed2000}" "2000" 500 &&
computeMatrixAndPlot "${genesbed5000}" "5000" 500 &&
computeMatrixAndPlot "${genesbed}" "all" 500