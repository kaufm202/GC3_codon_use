#!/bin/bash --login

species="arabidopsis5 tomato_root rice maize_seedling"
sp_arr=($species)

### Loop through species
for i in "${!sp_arr[@]}"
do
  sp="${sp_arr[$i]}"

  echo "Running motif analysis for " $sp

  ### 5'UTR motif discovery
  # Run MEME for motif discovery
  streme --verbosity 1 --oc $temp_dir --rna --minw 5 --maxw 15 --thresh 0.05 --align center \
    --p ${in_dir}/${sp}_hiTE_5utr20cds.fa --n ${in_dir}/${sp}_loTE_5utr20cds.fa

  # Rename output files so they don't get overwritten
  mv ${temp_dir}/streme.html ${out_dir}/hiTE_utr5/${sp}_hiTE_utr5_streme_noS.html
  mv ${temp_dir}/streme.txt ${out_dir}/others/${sp}_hiTE_utr5_streme_noS.txt
  mv ${temp_dir}/sequences.tsv ${out_dir}/others/${sp}_hiTE_utr5_sequences_noS.tsv
  mv ${temp_dir}/streme.xml ${out_dir}/others/${sp}_hiTE_utr5_streme_noS.xml

done