#!/bin/bash
# Download from NCBI protein sequences

# Paths
export organisms_data=$1
export genome_assembly=$2
export gffOutput=$3
export gtfOutput=$4
export symlink_directory=$5


echo "------------ ${genome_assembly} ------------"


export Path=`grep $genome_assembly $organisms_data|cut -f6`
echo $Path
export nl=`echo $PATH|wc|awk '{print $1}'`
echo $nl
if [[ $nl -ne 1 ]]
then
echo "Duplication or missing data for $genome_assembly in  $organisms_data"
exit 1
fi


export BASENAME=`basename ${Path}`
export Path=${Path}"_genomic.gff.gz"
echo "[[[[ $Path ]]]]"

wget --spider ${Path}
if [[ $? == 0 ]]; then
wget ${Path} -O ${symlink_directory}${BASENAME}'_genomic.gff.gz'
gzip -df ${symlink_directory}${BASENAME}'_genomic.gff.gz'
#rm ${symlink_directory}${BASENAME}'_genomic.gff.gz'
cd ${symlink_directory}
pwd
echo "ln -s ${BASENAME}_genomic.gff ${gffOutput}"
ln -s ${BASENAME}'_genomic.gff' ${gffOutput}

gffread ${gffOutput} -T -o ${BASENAME}'_genomic.gtf'

ln -s ${BASENAME}'_genomic.gtf' ${gtfOutput}

else
echo "There is no annotations "
# cd ${symlink_directory}
# echo "THERE_IS_NO_PROTEIN_DATA" >  ${protOutput}
fi

