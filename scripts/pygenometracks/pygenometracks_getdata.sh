workingDir="../results/pygenometracks"

mkdir -p ${workingDir}
cp ../results/bigwig_macs2/* ${workingDir}

# renaming
infoTable="../meta/peakcallingList.tsv"
logdir="../logs/pygenometracks/renaming"
mkdir -p $logdir

declare -A mapping
while read -r number sample control tissue hist dataset datatype; do     
    new_filename="${number}_${tissue}_${hist}"
    mapping["$sample"]=$new_filename
done < "$infoTable"

for i in ${workingDir}/*; do
    filename=$(basename ${i})
    samplenumber=${filename/_FE.bw/}
    if [[ ${mapping[${samplenumber}]} ]]; then
        newname="${mapping["$samplenumber"]}"
        mv "${i}" "${workingDir}/${newname}.bw"
        echo "Renamed: $filename to $newname" > ${logdir}/${samplenumber}.txt
    fi
done