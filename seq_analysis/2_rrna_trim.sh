#!/bin/bash --login

# User input values
source $input_vars
echo "Trimming rRNA and tRNA for " $species_nickname

sample_arr=($sample_list)
type_arr=($type_list)

# Build bowtie index
bowtie2-build -f $rRNA_fa $rRNA_ind

for i in "${!sample_arr[@]}"
do
	# Define sample variables
	sample="${sample_arr[$i]}"
	read_type="${type_arr[$i]}"
	
	# Ribo-seq trimming
    if [ "$read_type" == $ribo_val ]; then
		echo -e "\nTrimming rRNA from Ribo-seq reads for" $sample
		# Align reads to rRNA sequences and output unaligned reads
		bowtie2 -L 20 -p 8 -x $rRNA_ind ${ribo_in}/${sample}_trim.fq.gz \
			--un-gz ${ribo_out}/${sample}_rrna_trim.fq.gz > ${ribo_out}/${sample}_rrna.aln

	# RNA-seq trimming, a bit tricky for paired-end
	elif [ "$read_type" == $rna_val ]; then
		if [ "$rna_type" == "PAIRED" ]; then
			echo -e "\nTrimming rRNA from RNA-seq paired-end reads for" $sample

			# Align to rRNA sequences
			bowtie2 -L 20 -p 8 -x $rRNA_ind \
				-1 ${rna_in}/${sample}_1_trim_paired.fq.gz \
				-2 ${rna_in}/${sample}_2_trim_paired.fq.gz \
				-S ${rna_out}/${sample}_mapped_and_unmapped.sam \
				--un-conc-gz ${rna_out}/${sample}_%_rrna_trim.fq.gz

		elif [ "$rna_type" == "SINGLE" ]; then	
			echo -e "\nTrimming rRNA from RNA-seq single-end reads for" $sample
			bowtie2 -L 20 -p 8 -x $rRNA_ind ${rna_in}/${sample}_trim.fq.gz \
				--un-gz ${rna_out}/${sample}_rrna_trim.fq.gz > ${rna_out}/${sample}_rrna.aln
		fi
	fi

done

# Run fastqc on all fastq files
fastqc -o ${fastqc}/ribo ${ribo_out}/*.fq.gz
fastqc -o ${fastqc}/rna ${rna_out}/*.fq.gz

echo "~Fin~"