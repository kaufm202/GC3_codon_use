#!/bin/bash
### Species names for printing and filtering
species_full="zea_mays"

### Variables used to sort input files
sra_grep="SRR"  # prefix used to extract SRR IDs from SraRunInfo.csv
select_col=13  # Column used to distinguish RNA and Ribo-seq
name_col=30  # Only needed for renaming files if from AWS
ribo_val="OTHER"
rna_val="RNA-Seq"
rna_type="PAIRED"  # PAIRED or SINGLE end reads

### Trimming inputs
adapter_trim="N"  # Do adapters need to be trimmed? "Y" or "N"
front_cut=0
rRNA_fa="${genome_dir}/maize_tRNA_rRNA.fasta"  # path to rRNA fasta sequence file for trimming

### Genome input files
fasta="${genome_dir}/Zm-B73-REFERENCE-NAM-5.0.fa"  # Unmodified genome fasta 
og_gff3="${genome_dir}/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3"  # Unmodified GFF3
cds_gtf="${genome_dir}/maize-NAM-5.0_cds.gtf"  # new name for CDS-only GTF we will write for STAR, RSEM
circs="None" # If not applicable, put "None"

### Statistics from reads
ribo_length=35  # max read length minus 1, check multiqc for rRNA to approximate best value
rna_length=149  # max read length minus 1
ribo_ave=27  # average ribo-seq read length
ribo_sd=8  # standard deviation of ribo-seq read lengths
rsem_ribo_forward_prob=0.5
rsem_rna_forward_prob=0.5
