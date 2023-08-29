#! /bin/bash

#SBATCH -J chromap_index
#SBATCH -A zaugg
#SBATCH -p htc-el8
#SBATCH --mem 40G
#SBATCH -N 1
#SBATCH -n 40
#SBATCH --time 80:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=evi.vlachou@embl.de
#SBATCH --qos normal
#SBATCH -p htc
#SBATCH -o /scratch/pefstath/BM_Atlas/output_error/chromap_index.txt
#SBATCH -e /scratch/pefstath/BM_Atlas/output_error/chromap_index.txt

conda activate chromap

referenceGenome=/scratch/pefstath/BM_Atlas/reference
index=/scratch/pefstath/BM_Atlas/reference/ATAC/index
genome_version=hg38


if [ -e "${index}" ]; then
    echo -e   "This genome is already indexed \n "
else
      if [ -e "${referenceGenome}/${genome_version}.fa" ]; then
        echo -e   "The ${genome_version} is unzipped"
      else
        echo -e   "The ${genome_version} needs unzipping"
        pigz -p 40 -d ${referenceGenome}/${genome_version}.fa.gz
        echo -e   "The ${genome_version} is now unzipped"
      fi


      chromap -i -r ${referenceGenome}/${genome_version}.fa -o ${index}
    echo -e "Genome is now indexed"
  fi
