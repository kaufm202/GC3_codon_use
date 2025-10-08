#!/bin/bash --login

species_arr=($species_list)
flag_arr=($flag_list)

### Loop through all apecies
for i in "${!species_arr[@]}"
do
        species="${species_arr[$i]}"
        flag="${flag_arr[$i]}"

        ### Check if species should be included in OrthoFinder
        if [ "$flag" == "Y" ]; then
                echo "Including ${species} in OrthoFinder"
                
                ### Create symlink to protein files
                ln -s ${HOME}/proteins/${species}.fa ${aa_dir}/${species}.fa
        fi
done

### Run OrthoFinder
orthofinder -a 4 -t 64 -f $aa_dir -o $ortho_out

# Copy useful files to final directory
mkdir -p ${final_dir}/comp_stats
mkdir -p ${final_dir}/arabidopsis

cp ${source_dir}/Comparative_Genomics_Statistics/* ${final_dir}/comp_stats/
cp ${source_dir}/Species_Tree/SpeciesTree_rooted.txt ${final_dir}/
cp ${source_dir}/Phylogenetic_Hierarchical_Orthogroups/N0.tsv ${final_dir}/
cp ${source_dir}/Orthologues/Orthologues_arabidopsis_thaliana/* ${final_dir}/arabidopsis/