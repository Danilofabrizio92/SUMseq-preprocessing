#! /bin/bash

#SBATCH -J index_genome
#SBATCH -A zaugg
#SBATCH -p htc-el8
#SBATCH --mem 30G
#SBATCH -N 1
#SBATCH -n 40
#SBATCH --time 20:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=evi.vlachou@embl.de
#SBATCH --qos normal
#SBATCH -p htc
#SBATCH -o /scratch/pefstath/BM_Atlas/output_error/index_genome.txt
#SBATCH -e /scratch/pefstath/BM_Atlas/output_error/index_genome.txt


Genome=/scratch/pefstath/BM_Atlas/reference
Genome_idx=${Genome}/STAR_index
genome_version=hg38
overhang=100

module load STAR/2.7.9a-GCC-11.2.0


if [ -d "${Genome_idx}" ]; then
    echo -e   "This genome version is already indexed \n "
else
      mkdir ${Genome_idx}
      if [ -e "${Genome}/${genome_version}.fa" ]; then
        echo -e   "The ${genome_version}.fa is unzipped"
      else
        echo -e   "The ${genome_version}.fa.gz needs unzipping"
        pigz -p 40 -d ${Genome}/${genome_version}.fa.gz ;
        echo -e   "The ${genome_version}.fa is now unzipped"
      fi
      if [ -e "${Genome}/${genome_version}.gtf" ]; then
        echo -e   "The ${genome_version}.gtf is unzipped"
      else
        echo -e   "The ${genome_version}.gtf.gz needs unzipping"
        pigz -p 40 -d  ${Genome}/${genome_version}.gtf.gz
        echo -e   "The ${genome_version}.gtf is now unzipped"
      fi

    STAR --runThreadN 40 --runMode genomeGenerate --genomeDir ${Genome_idx} --genomeFastaFiles ${Genome}/${genome_version}.fa --sjdbGTFfile ${Genome}/${genome_version}.gtf --sjdbOverhang ${overhang};
    echo -e "Genome STAR_${genome_version}_${overhang} is now indexed"
    pigz -p 40 ${Genome}/${genome_version}.gtf ${Genome}/${genome_version}.fa
    echo -e "${genome_version}.gtf.gz ${Genome}/${genome_version}.fa.gz are again zipped \n "
  fi;
