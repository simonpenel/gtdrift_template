#!/bin/bash
# Download from NCBI protein sequences

# Paths
export organisms_data=$1
export genome_assembly=$2
export cdsOutput=$3
export symlink_directory=$4

echo "------------ ${genome_assembly} ------------"

echo "grep $genome_assembly $organisms_data|cut -f6"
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
export Path=${Path}"_cds_from_genomic.fna.gz"
echo "[[[[ $Path ]]]]"

wget --spider ${Path}
if [[ $? == 0 ]]; then
wget ${Path} -O ${symlink_directory}${BASENAME}'_cds_from_genomic.fna.gz'
gzip -df ${symlink_directory}${BASENAME}'_cds_from_genomic.fna.gz'
rm ${symlink_directory}${BASENAME}'_cds_from_genomic.fna.gz'
cd ${symlink_directory}
pwd
echo "ln -s ${BASENAME}_cds_from_genomic.fna ${cdsOutput}"
ln -s ${BASENAME}'_cds_from_genomic.fna' ${cdsOutput}
else
echo "There is no cds data "
# cd ${symlink_directory}
# echo "THERE_IS_NO_PROTEIN_DATA" >  ${cdsOutput}
fi

