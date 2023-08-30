#! /bin/bash

#SBATCH -J join_barcodes
#SBATCH -A zaugg
#SBATCH -p htc-el8
#SBATCH --mem 20G
#SBATCH -N 1
#SBATCH -n 40
#SBATCH --time 80:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=evi.vlachou@embl.de
#SBATCH --qos normal
#SBATCH -p htc
#SBATCH -o /scratch/pefstath/BM_Atlas/output_error/join_barcodes_output.txt
#SBATCH -e /scratch/pefstath/BM_Atlas/output_error/join_barcodes_error.txt

#Assign variables
sample=230708_VH00558_369_AAAWL7GHV
file=Undetermined

#Assign paths
mainDir=/scratch/pefstath/BM_Atlas
fastqDir=${mainDir}/bcl2fastq_out
mkdir -p ${mainDir}/fastq_dir
mkdir -p ${mainDir}/fastq_dir/${sample}
outDir=${mainDir}/fastq_dir/${sample}

I2_read=${fastqDir}/${sample}/${file}_S0_I2_001.fastq
R2_read=${fastqDir}/${sample}/${file}_S0_R2_001.fastq

cd ${outDir}

pigz -p 40 -d ${I2_read}.gz
pigz -p 40 -d ${R2_read}.gz

if [ ! -f ${outDir}/R2.appended.fastq ]
then
  paste -d '\n' ${I2_read} ${R2_read} | sed -n 'p;n;n;N;s/\n//p' > ${outDir}/R2.appended.fastq
else
  echo "File R2.appended.fastq already exist"
fi

if [ ! -f ${outDir}/R2.appended.fastq.gz ]
then
  pigz -p40  ${outDir}/R2.appended.fastq
else
  echo "File R2.appended.fastq.gz already exists"
fi

