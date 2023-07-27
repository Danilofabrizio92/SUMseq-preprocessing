#! /bin/bash

#SBATCH -J demultiplexing RNA
#SBATCH -A zaugg
#SBATCH -p htc-el8
#SBATCH --mem 40G
#SBATCH -N 1
#SBATCH -n 40
#SBATCH --time 130:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=evi.vlachou@embl.de
#SBATCH --qos normal
#SBATCH -p htc
#SBATCH -o /scratch/pefstath/BM_Atlas/output_error/demultiplexing_output.txt
#SBATCH -e /scratch/pefstath/BM_Atlas/output_error/demultiplexing_error.txt

#Assign variables
sample=230708_VH00558_369_AAAWL7GHV
file=Undetermined

#Assign paths
mainDir=/scratch/pefstath/BM_Atlas
fastqDir=${mainDir}/bcl2fastq_out
outDir=${mainDir}/fastq_dir
mkdir -p  ${mainDir}/demultiplex_dir
mkdir -p  ${mainDir}/demultiplex_dir/${sample}
sampleSheet=${outDir}/${sample}/sampleSheet.txt
R1_read=${fastqDir}/${sample}/${file}_S0_R1_001.fastq.gz
R2_appended_fastq=${outDir}/${sample}/R2.appended.fastq.gz
DemuxDir=${mainDir}/demultiplex_dir/${sample}


# Demultiplex
module purge
module load Java/11.0.18


/home/pefstath/tools/je_2.0.2.RC/je demultiplex \
F1=${R1_read} \
F2=${R2_appended_fastq} \
BF=${sampleSheet} \
BPOS=READ_2 \
BM=READ_2 \
MM=2 \
CLIP_BARCODE=false \
KEEP_UNASSIGNED_READ=true \
FORCE=TRUE \
O=${DemuxDir}
