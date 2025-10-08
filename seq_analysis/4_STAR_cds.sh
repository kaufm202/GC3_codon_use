#!/bin/bash --login

### User defined variables
source $input_vars
echo "Aligning to CDS with STAR for " $species_nickname

Rscript subscripts/generate_cds_only_gtf.R \
    $og_gff3 $cds_gtf $species_full

Nbase_final=14

### RNA index
echo "Generate RNA-seq index for STAR"
STAR --runThreadN 12 \
    --runMode genomeGenerate \
    --genomeDir $rna_index \
    --genomeFastaFiles $fasta \
    --sjdbGTFfile $cds_gtf \
    --sjdbOverhang $rna_length \
    --genomeSAindexNbases $Nbase_final \
    --limitGenomeGenerateRAM 180000000000 # \

### Ribo index
echo "Generating Ribo-seq index for STAR"
STAR --runThreadN 12 \
    --runMode genomeGenerate \
    --genomeDir $ribo_index \
    --genomeFastaFiles $fasta \
    --sjdbGTFfile $cds_gtf \
    --sjdbOverhang $ribo_length \
    --genomeSAindexNbases $Nbase_final \
    --limitGenomeGenerateRAM 180000000000 # \

sample_arr=($sample_list)
type_arr=($type_list)

### Loop through all samples and align with STAR
for i in "${!sample_arr[@]}"
do
	### Define variables 
	sample="${sample_arr[$i]}"
	read_type="${type_arr[$i]}"
	
	### Ribo-seq aligning
	if [ "$read_type" == $ribo_val ]; then
		echo -e "\nAligning reads from Ribo-seq sample: " $sample
		
        STAR --runThreadN 12 \
            --limitBAMsortRAM 48000000000 \
            --genomeDir $ribo_index \
            --readFilesCommand zcat \
            --readFilesIn ${ribo_in}/${sample}_rrna_trim.fq.gz \
            --alignIntronMax 5000 \
            --alignIntronMin 15 \
            --outFilterMismatchNmax 1 \
            --outFilterMultimapNmax 20 \
            --outFilterType BySJout \
            --alignSJoverhangMin 8 \
            --alignSJDBoverhangMin 2 \
            --outSAMtype BAM SortedByCoordinate \
            --quantMode TranscriptomeSAM \
            --outSAMmultNmax 1 \
            --outMultimapperOrder Random \
            --outFileNamePrefix "${ribo_out}/${sample}_star_ribo_"
	
	### RNA-seq aligning
	elif [ "$read_type" == $rna_val ]; then
		if [ "$rna_type" == "PAIRED" ]; then
            echo -e "\nAligning reads from paired-end RNA-seq sample: " $sample
            STAR --runThreadN 12 \
                --limitBAMsortRAM 48000000000 \
                --genomeDir $rna_index \
                --readFilesCommand zcat \
                --readFilesIn ${rna_in}/${sample}_1_rrna_trim.fq.gz ${rna_in}/${sample}_2_rrna_trim.fq.gz \
                --alignIntronMax 5000 \
                --alignIntronMin 15 \
                --outFilterMismatchNmax 2 \
                --outFilterMultimapNmax 20 \
                --outFilterType BySJout \
                --alignSJoverhangMin 8 \
                --alignSJDBoverhangMin 2 \
                --outSAMtype BAM SortedByCoordinate \
                --quantMode TranscriptomeSAM \
                --outSAMmultNmax 1 \
                --outMultimapperOrder Random \
                --outFileNamePrefix "${rna_out}/${sample}_star_rna_"
		
		elif [ "$rna_type" == "SINGLE" ]; then
            echo -e "\nAligning reads from single-end RNA-seq sample: " $sample
			STAR --runThreadN 12 \
                --limitBAMsortRAM 48000000000 \
                --genomeDir $rna_index \
                --readFilesCommand zcat \
                --readFilesIn ${rna_in}/${sample}_rrna_trim.fq.gz \
                --alignIntronMax 5000 \
                --alignIntronMin 15 \
                --outFilterMismatchNmax 2 \
                --outFilterMultimapNmax 20 \
                --outFilterType BySJout \
                --alignSJoverhangMin 8 \
                --alignSJDBoverhangMin 2 \
                --outSAMtype BAM SortedByCoordinate \
                --quantMode TranscriptomeSAM \
                --outSAMmultNmax 1 \
                --outMultimapperOrder Random \
                --outFileNamePrefix "${rna_out}/${sample}_star_rna_"
		fi
	fi

done

echo "~Fin~"