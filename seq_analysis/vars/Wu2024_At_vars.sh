#!/bin/bash
### Species names for printing and filtering
species_full="arabidopsis_thaliana"

### Variables used to sort input files
sra_grep="SRR"  # prefix used to extract SRR IDs from SraRunInfo.csv
select_col=13  # Column used to distinguish RNA and Ribo-seq
ribo_val="OTHER"
rna_val="RNA-Seq"
rna_type="PAIRED"  # PAIRED or SINGLE end reads

### Trimming inputs
adapter_trim="Y"  # Do adapters need to be trimmed? "Y" or "N"
ribo_adapter="AGATCGGAAGAGCACACGTCT"
front_cut=0
rna_adapter_1="AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"  # For single end, only input rna_adapter_1
rna_adapter_2="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT"
rRNA_fa="${genome_dir}/arabidopsis_rRNA_tRNA.fasta"  # path to rRNA fasta sequence file for trimming

### Genome input files
fasta="${genome_dir}/TAIR10_chr_all.fas"  # Unmodified genome fasta 
og_gff3="${genome_dir}/Araport11_GFF3_genes_transposons.Jul2023.gff"  # Unmodified GFF3
cds_gtf="${genome_dir}/arabidopsis_araport11_cds.gtf"  # new name for CDS-only GTF we will write for STAR, RSEM
circs="ChrC ChrM" # If not applicable, put "None"

### Statistics from reads
ribo_length=34  # max read length minus 1, check multiqc for rRNA to approximate best value
rna_length=99  # max read length minus 1
ribo_ave=28  # average ribo-seq read length
ribo_sd=5  # standard deviation of ribo-seq read lengths
rsem_ribo_forward_prob=1
rsem_rna_forward_prob=0
