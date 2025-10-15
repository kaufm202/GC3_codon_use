#!/bin/bash
### Species names for printing and filtering
species_full="arabidopsis_thaliana"

### Variables used to sort input files
sra_grep="SRR"  # prefix used to extract SRR IDs from SraRunInfo.csv
select_col=13  # Column used to distinguish RNA and Ribo-seq
ribo_val="OTHER"
rna_val="RNA-Seq"
rna_type="SINGLE"  # PAIRED or SINGLE end reads

### Trimming inputs
adapter_trim="N"  # Do adapters need to be trimmed? "Y" or "N"
front_cut=0
rRNA_fa="${genome_dir}/arabidopsis_rRNA_tRNA.fasta"  # path to rRNA fasta sequence file for trimming

### Genome input files
fasta="${genome_dir}/TAIR10_chr_all.fas"  # Unmodified genome fasta 
og_gff3="${genome_dir}/Araport11_GFF3_genes_transposons.Jul2023.gff"  # Unmodified GFF3
cds_gtf="${genome_dir}/arabidopsis_araport11_cds.gtf"  # new name for CDS-only GTF we will write for STAR, RSEM
circs="ChrC&ChrM" # If not applicable, put "None"

### Statistics from reads
ribo_length=33  # max read length minus 1, check multiqc for rRNA to approximate best value
rna_length=48  # max read length minus 1
ribo_ave=25  # average ribo-seq read length
ribo_sd=10  # standard deviation of ribo-seq read lengths
rna_ave=47  # need these for rna if single end
rna_sd=27
rsem_ribo_forward_prob=0.5
rsem_rna_forward_prob=0.5
