#!/bin/bash --login

# This data is unique because it was acquired in its original format from Amazon Web Services
# through NCBI's Cloud Delivery after selecting samples from SRA Run Selector
# because the paired reads from NCBI SRA were incorrectly named
# Instruction for cloud delivery request: https://www.ncbi.nlm.nih.gov/sra/docs/data-delivery/

### User input values
source $input_vars
echo "Fetching reads for " $species_nickname

aws s3 cp --recursive s3://${AWS_PATH} $init_out  # download data from AWS

sra_arr=($sra_list)
type_arr=($type_list)
name_arr=($name_list)

### Loop through all SRA IDs and make renamed copies in output directories
for i in "${!sra_arr[@]}"
do
	# Define variables 
	sra="${sra_arr[$i]}"
	read_type="${type_arr[$i]}"
	name="${name_arr[$i]}"

	echo -e "\nMoving sample " $sra " " $name
	
	# Single end reads are for Ribo-seq
	if [ "$read_type" == $ribo_val ]; then
		cp ${init_out}/${sra}/${name}.clean.fq.gz ${ribo_out}/${sra}.fastq.gz
	elif [ "$read_type" == $rna_val ]; then
		cp ${init_out}/${sra}/${name}_1.fq.gz ${rna_out}/${sra}_1.fastq.gz
		cp ${init_out}/${sra}/${name}_2.fq.gz ${rna_out}/${sra}_2.fastq.gz

	fi
done

### Run fastqc on all fastq files
fastqc -o ${fastqc}/ribo ${ribo_out}/*.fastq.gz
fastqc -o ${fastqc}/rna ${rna_out}/*.fastq.gz

echo "~Fin~"