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
#SBATCH -o /scratch/pefstath/BM_Atlas/output_error/index_10xgenome_output.txt
#SBATCH -e /scratch/pefstath/BM_Atlas/output_error/index_10xgenome_error.txt


Genome=/scratch/pefstath/BM_Atlas/reference/10x
Genome_idx=${Genome}/STAR_10x_index
overhang=100

module load STAR/2.7.9a-GCC-11.2.0


if [ -d "${Genome_idx}" ]; then
    echo -e   "This genome version is already indexed \n "
else
    mkdir ${Genome_idx}
    if [ -e "${Genome}/genome.fa" ]; then
      echo -e   "The genome.fa is unzipped"
    else
      echo -e   "The genome.fa.gz needs unzipping"
      pigz -p 40 -d ${Genome}/genome.fa.gz ;
      echo -e   "The genome.fa is now unzipped"
    fi
    if [ -e "${Genome}/genes.gtf" ]; then
      echo -e   "The genes.gtf is unzipped"
    else
      echo -e   "The genes.gtf.gz needs unzipping"
      pigz -p 40 -d  ${Genome}/genes.gtf.gz
      echo -e   "The genes.gtf is now unzipped"
    fi

    STAR --runThreadN 40 --runMode genomeGenerate --genomeDir ${Genome_idx} --genomeFastaFiles ${Genome}/genome.fa --sjdbGTFfile ${Genome}/genes.gtf --sjdbOverhang ${overhang};
    echo -e "Genome STAR_genome_${overhang} is now indexed"
    pigz -p 40 ${Genome}/genes.gtf ${Genome}/genome.fa
    echo -e "genes.gtf.gz ${Genome}/genome.fa.gz are again zipped \n "

fi;
