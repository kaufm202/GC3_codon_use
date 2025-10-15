#!/bin/bash
### Species names for printing and filtering
species_full="oryza_sativa"

### Variables used to sort input files
sra_grep="SRR"  # prefix used to extract SRR IDs from SraRunInfo.csv
select_col=13  # Column used to distinguish RNA and Ribo-seq
ribo_val="OTHER"
rna_val="RNA-Seq"
rna_type="SINGLE"  # PAIRED or SINGLE end reads

### Trimming inputs
adapter_trim="Y"  # Do adapters need to be trimmed? "Y" or "N"
ribo_adapter="AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
front_cut=0
rna_adapter_1="AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"  # For single end, only input rna_adapter_1
rRNA_fa="${genome_dir}/rice_new_rRNA.fa"  # path to rRNA fasta sequence file for trimming

### Genome input files
fasta="${genome_dir}/Osativa_323_v7.0.fa"  # Unmodified genome fasta 
og_gff3="${genome_dir}/all.gff3"  # Unmodified GFF3
cds_gtf="${genome_dir}/rice_nuc_cds.gtf"  # new name for CDS-only GTF we will write for STAR, RSEM
circs="None" # If not applicable, put "None"

### Statistics from reads
ribo_length=39  # max read length minus 1, check multiqc for rRNA to approximate best value
rna_length=49  # max read length minus 1
ribo_ave=29  # average ribo-seq read length
ribo_sd=7  # standard deviation of ribo-seq read lengths
rna_ave=39  # need these for rna if single end
rna_sd=20
rsem_ribo_forward_prob=0.5
rsem_rna_forward_prob=0.5
