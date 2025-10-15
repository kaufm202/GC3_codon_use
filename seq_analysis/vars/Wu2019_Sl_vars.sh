#!/bin/bash
### Species names for printing and filtering
species_full="solanum_lycopersicum"

### Variables used to sort input files
sra_grep="SRR"  # prefix used to extract SRR IDs from SraRunInfo.csv
select_col=13  # Column used to distinguish RNA and Ribo-seq
ribo_val="OTHER"
rna_val="RNA-Seq"
rna_type="PAIRED"  # SINGLE or PAIRED end RNA-seq reads

### Trimming inputs
adapter_trim="Y"  # Do adapters need to be trimmed? "Y" or "N"
ribo_adapter="AGATCGGAAGAGCACACGTCT"
front_cut=0
rna_adapter_1="TACACTCTTTCCCTACACGACGCTCTTCCGATCT"  # For single end, only input rna_adapter_1
rna_adapter_2="GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"
rRNA_fa="${genome_dir}/tomato_rRNA_from_NCBI.fasta"  # path to rRNA fasta sequence file for trimming

### Genome input files
fasta="${genome_dir}/Slycopersicum_796_ITAG5.0.fa"  # Unmodified genome fasta 
og_gff3="${genome_dir}/Slycopersicum_796_ITAG5.0.gene_exons.gff3"  # Unmodified GFF3
cds_gtf="${genome_dir}/tomato_ITAG5.0_cds.gtf"  # new name for CDS-only GTF we will write for STAR, RSEM
circs="None" # If not applicable, put "None"

### Statistics from reads
ribo_length=34  # max read length minus 1, check multiqc for rRNA to approximate best value
rna_length=100  # max read length minus 1
ribo_ave=28  # average ribo-seq read length
ribo_sd=4  # standard deviation of ribo-seq read lengths
rsem_ribo_forward_prob=0.5
rsem_rna_forward_prob=0.5
