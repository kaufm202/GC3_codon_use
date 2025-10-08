#!/bin/bash --login

# User input values
source $input_vars
echo "Calculating read statistics for " $species_nickname

for i in "${!sample_arr[@]}"
do
        # Define variables
        sample="${sample_arr[$i]}"
        read_type="${type_arr[$i]}"
        echo -e "\nProcessing reads from " $sample

        # Single end reads are for Ribo-seq
        if [ "$read_type" == $ribo_val ]; then
                echo -e "\nExtracting read stats from Ribo-seq sample: " $sample >> ${scratch_dir}/read_stats.txt
                zcat ${ribo_in}/${sample}_rrna_trim.fq.gz | awk 'BEGIN { t=0.0;sq=0.0; n=0;} ;NR%4==2 {n++;L=length($0);t+=L;sq+=L*L;}END{m=t/n;printf("total=%d \t avg=%f \t stddev=%f\n",n,m,sq/n-m*m);}' - >> ${scratch_dir}/read_stats.txt

        # Paired end reads for RNA-seq
        elif [ "$read_type" == $rna_val ]; then
                if [ "$rna_type" == "PAIRED" ]; then
                        echo -e "\nExtracting read stats from RNA-seq sample: " $sample >> ${scratch_dir}/read_stats.txt
                        zcat ${rna_in}/${sample}_1_rrna_trim.fq.gz | awk 'BEGIN { t=0.0;sq=0.0; n=0;} ;NR%4==2 {n++;L=length($0);t+=L;sq+=L*L;}END{m=t/n;printf("total=%d \t avg=%f \t stddev=%f\n",n,m,sq/n-m*m);}' - >> ${scratch_dir}/read_stats.txt
                        zcat ${rna_in}/${sample}_2_rrna_trim.fq.gz | awk 'BEGIN { t=0.0;sq=0.0; n=0;} ;NR%4==2 {n++;L=length($0);t+=L;sq+=L*L;}END{m=t/n;printf("total=%d \t avg=%f \t stddev=%f\n",n,m,sq/n-m*m);}' - >> ${scratch_dir}/read_stats.txt
                
                # Unless the RNA reads are single end
                elif [ "$rna_type" == "SINGLE" ]; then
                        echo -e "\nExtracting read stats from RNA-seq sample: " $sample >> ${scratch_dir}/read_stats.txt
                        zcat ${rna_in}/${sample}_rrna_trim.fq.gz | awk 'BEGIN { t=0.0;sq=0.0; n=0;} ;NR%4==2 {n++;L=length($0);t+=L;sq+=L*L;}END{m=t/n;printf("total=%d \t avg=%f \t stddev=%f\n",n,m,sq/n-m*m);}' - >> ${scratch_dir}/read_stats.txt
                fi
        fi

done

cp ${scratch_dir}/read_stats.txt ${home_dir}/read_stats.txt
cat ${home_dir}/read_stats.txt

echo "~Fin~"