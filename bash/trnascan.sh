#!/bin/bash --login

file_arr=($file_list)  # list of genome fasta files
species_arr=($species_list)
flag_arr=($flag_list)

### Loop through all species
for i in "${!file_arr[@]}"
do
    ### Define variables
    file="${file_arr[$i]}"
    species="${species_arr[$i]}"
    flag="${flag_arr[$i]}"

    ### Check if tRNAscan-SE should be run for species
    if [ $flag == "Y"  ]; then
        tRNAscan-SE --thread 32 -Q -E -o ${out_dir}/${species}_tRNAscan_out.tsv ${in_dir}/${species}/${file}
    fi
done