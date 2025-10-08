#!/bin/bash --login
### In general, this script should not need any modification since variables are inherited from 6_RSEM.sh

echo -e "\nProcessing sample " $sample " from " $species_nickname

# Ribo-seq counting
if [ "$read_type" == $ribo_val ]; then
    echo -e "\nCounting reads from Ribo-seq sample: " $sample
    
    rsem-calculate-expression \
        --fragment-length-mean $ribo_ave \
        --fragment-length-sd $ribo_sd \
        --bam --no-bam-output -p 10 --time \
        --forward-prob=$rsem_ribo_forward_prob \
        --seed-length 21 \
        --alignments ${ribo_in}/${sample}_star_ribo_Aligned.toTranscriptome.out.bam \
        ${RSEM_ribo_ind}/ribo ${ribo_out}/${sample}_ribo

    cp ${ribo_out}/${sample}_ribo.isoforms.results ${home_dir}/rsem/ribo


# RNA-seq counting
elif [ "$read_type" == $rna_val ]; then
    echo -e "\nCounting reads from RNA-seq sample: " $sample

    if [ "$rna_type" == "PAIRED" ]; then
    rsem-calculate-expression \
        --paired-end --bam --no-bam-output -p 12 --time \
        --forward-prob=$rsem_rna_forward_prob \
        --alignments ${rna_in}/${sample}_star_rna_Aligned.toTranscriptome.out.bam \
        ${RSEM_rna_ind}/rna ${rna_out}/${sample}_rna

    cp ${rna_out}/${sample}_rna.isoforms.results ${home_dir}/rsem/rna
    
    elif [ "$rna_type" == "SINGLE" ]; then
        echo -e "\nCounting reads from single-end RNA-seq sample: " $sample
        
        rsem-calculate-expression \
            --fragment-length-mean $rna_ave \
            --fragment-length-sd $rna_sd \
            --bam --no-bam-output -p 10 --time \
            --forward-prob=$rsem_rna_forward_prob \
            --seed-length 21 \
            --alignments ${rna_in}/${sample}_star_rna_Aligned.toTranscriptome.out.bam \
            ${RSEM_rna_ind}/rna ${rna_out}/${sample}_rna

        cp ${rna_out}/${sample}_rna.isoforms.results ${home_dir}/rsem/rna
    fi
fi