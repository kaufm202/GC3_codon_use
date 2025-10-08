#!/bin/bash --login

### User defined variables
source $input_vars
echo "Quantifying transcripts with RSEM for " $species_nickname

### RNA index
rsem-prepare-reference \
    --gtf $cds_gtf -p 12 $fasta ${RSEM_rna_ind}/rna

### Ribo index
rsem-prepare-reference \
    --gtf $cds_gtf -p 12 $fasta ${RSEM_ribo_ind}/ribo

### Extract sample info
sample_arr=($sample_list)
type_arr=($type_list)

### Loop through all samples and submit job for counting with RSEM
for i in "${!sample_arr[@]}"
do
	### Define variables 
	sample="${sample_arr[$i]}"
	read_type="${type_arr[$i]}"
    
    ### Create batch to run RSEM for individual sample. I couldn't find a better way to export the variables since --export=ALL didn't work
    sbatch --job-name=${sample}_RSEM \
        --export=input_vars=$input_vars,sample=$sample,read_type=$read_type,rna_in=$rna_in,ribo_in=$ribo_in,rna_out=$rna_out,ribo_out=$ribo_out,RSEM_rna_ind=$RSEM_rna_ind,RSEM_ribo_ind=$RSEM_ribo_ind,rsem_ribo_forward_prob=$rsem_ribo_forward_prob,rsem_rna_forward_prob=$rsem_rna_forward_prob \
        --output=${home_dir}/SLURMout/%x-%j.SLURMout \
        subscripts/RSEM_count_script.sh

done

echo "~Fin~"