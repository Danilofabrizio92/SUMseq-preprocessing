#!/bin/bash

#SBATCH -J bcl2fastq2
#SBATCH -A zaugg
#SBATCH -p htc-el8
#SBATCH --mem 20G
#SBATCH -N 1
#SBATCH -n 40
#SBATCH --time 5:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=evi.vlachou@embl.de
#SBATCH --qos normal
#SBATCH -p htc
#SBATCH -o /scratch/pefstath/BM_Atlas/output_error/bcl2fastq2_output.txt
#SBATCH -e /scratch/pefstath/BM_Atlas/output_error/bcl2fastq2_error.txt

module load bcl2fastq2

#rsync -r /g/zaugg/zaugg_shared/aspera_genecore/BM_Atlas /scratch/pefstath

sample=230708_VH00558_369_AAAWL7GHV
outDir=/scratch/pefstath/BM_Atlas/bcl2fastq_out/${sample}

bcl2fastq -R /scratch/pefstath/BM_Atlas/${sample}/ \
-o ${outDir} \
--create-fastq-for-index-reads \
--mask-short-adapter-reads 0 \
-r 40 -p 40 -w 40 \
--no-lane-splitting \
