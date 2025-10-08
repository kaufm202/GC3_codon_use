#!/bin/bash --login

ref="arabidopsis_thaliana"

# Make reference DB
diamond makedb --in ${pep_dir}/${ref}.fa -d ${dir}/references/${ref}_db

species_arr=($species_list)
flag_arr=($flag_list)

### Loop through all apecies
for i in "${!species_arr[@]}"
do
    species="${species_arr[$i]}"
    flag="${flag_arr[$i]}"

    ### Check if Diamond should be run for species
    if [ "$flag" == "Y" ]; then
        echo "Running Diamond for ${species} against ${ref}"
            
        ### Run Diamond
        diamond blastp --ultra-sensitive -d ${dir}/references/${ref}_db.dmnd \
            -q ${pep_dir}/${species}.fa -o ${dir}/${ref}/${ref}_v_${species}.tsv

    fi
done