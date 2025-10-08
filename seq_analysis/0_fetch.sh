#!/bin/bash --login

### User input values
source $input_vars
echo "Fetching reads for " $species_nickname

sra_arr=($sra_list)
type_arr=($type_list)

### Prefetch all from NCBI
prefetch --max-size 50000000 --option-file ../runids.txt -O ${scratch_dir}

### Loop through all SRA IDs
for i in "${!sra_arr[@]}"
do
	### Define variables 
	sra="${sra_arr[$i]}"
	read_type="${type_arr[$i]}"
	
	### Download each fastq file

	fasterq-dump -e 8 -3 ${scratch_dir}/${sra}/${sra}.sra -O ${scratch_dir}/${sra}

	### Sort by read type
	if [ "$read_type" == $ribo_val ]; then
		mv ${scratch_dir}/${sra}/*.fastq ${ribo_out}

	elif [ "$read_type" == $rna_val ]; then
		mv ${scratch_dir}/${sra}/*.fastq ${rna_out}
	fi

	rm ${scratch_dir}/${sra}/*.sra
	rmdir ${scratch_dir}/$sra

done

### Compress files to save space
pigz ${ribo_out}/*.fastq
pigz ${rna_out}/*.fastq

### Run fastqc on all fastq files
fastqc -o ${fastqc}/ribo ${ribo_out}/*.fastq.gz
fastqc -o ${fastqc}/rna ${rna_out}/*.fastq.gz

echo "~Fin~"