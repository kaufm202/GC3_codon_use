#!/bin/bash --login

# User input values
source $input_vars
echo "Trimming reads for adapters and quality for " $species_nickname

sample_arr=($sample_list)
type_arr=($type_list)

# Loop through all samples
for i in "${!sample_arr[@]}"
do
	# Define variables 
	sample="${sample_arr[$i]}"
	read_type="${type_arr[$i]}"
	
	# Single end reads are for Ribo-seq
	# -u removes n bases from 5' unconditionally
	# -q 5 removes low quality from 3' end
	# -m 20 minimum length 20bp
	# -j 8 multithreading
	# --discard-untrimmed removes reads that have no adapter
	if [ "$read_type" == $ribo_val ]; then
		echo -e "\nTrimming Ribo-seq single-end reads for" $sample
		if [ "$adapter_trim" == "Y" ]; then	
			cutadapt -m 20 -M 40 -j 8 -q 5 -u $front_cut --discard-untrimmed -a $ribo_adapter --poly-a \
				-o ${ribo_out}/${sample}_trim.fq.gz ${ribo_in}/${sample}.fastq.gz		

		elif [ "$adapter_trim" == "N" ]; then
			cutadapt -m 20 -M 40 -j 8 -q 5 -u $front_cut --poly-a \
				-o ${ribo_out}/${sample}_trim.fq.gz ${ribo_in}/${sample}.fastq.gz
		fi
	
	# Paired end reads for RNA-seq
	elif [ "$read_type" == $rna_val ]; then
		if [ "$rna_type" == "PAIRED" ]; then
			echo -e "\nTrimming RNA-seq paired-end reads for" $sample
			if [ "$adapter_trim" == "Y" ]; then	
				cutadapt -m 20 -j 8 -q 5 -a $rna_adapter_1 -A $rna_adapter_2 --poly-a \
					-o  ${rna_out}/${sample}_1_trim_paired.fq.gz -p ${rna_out}/${sample}_2_trim_paired.fq.gz \
					${rna_in}/${sample}_1.fastq.gz ${rna_in}/${sample}_2.fastq.gz

			elif [ "$adapter_trim" == "N" ]; then
				cutadapt -m 20 -j 8 -q 5 --poly-a \
					-o  ${rna_out}/${sample}_1_trim_paired.fq.gz -p ${rna_out}/${sample}_2_trim_paired.fq.gz \
					${rna_in}/${sample}_1.fastq.gz ${rna_in}/${sample}_2.fastq.gz
			fi
		
		elif [ "$rna_type" == "SINGLE" ]; then
			echo -e "\nTrimming RNA-seq single-end reads for" $sample
			if [ "$adapter_trim" == "Y" ]; then	
				cutadapt -m 20 -j 8 -q 5 -a $rna_adapter_1 --poly-a \
					-o ${rna_out}/${sample}_trim.fq.gz ${rna_in}/${sample}.fastq.gz

			elif [ "$adapter_trim" == "N" ]; then
				cutadapt -m 20 -j 8 -q 5 --poly-a \
					-o ${rna_out}/${sample}_trim.fq.gz ${rna_in}/${sample}.fastq.gz
			fi
			
		fi
	fi

done

#Run fastqc on all fastq files
fastqc -o ${fastqc}/ribo ${ribo_out}/*.fq.gz
fastqc -o ${fastqc}/rna ${rna_out}/*.fq.gz

echo "~Fin~"