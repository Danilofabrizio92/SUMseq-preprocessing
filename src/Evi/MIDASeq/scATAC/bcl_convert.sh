#! /bin/bash

#SBATCH -J demultiplexing_ATAC
#SBATCH -A zaugg
#SBATCH -p htc-el8
#SBATCH --mem 40G
#SBATCH -N 1
#SBATCH -n  30
#SBATCH --time 130:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=evi.vlachou@embl.de
#SBATCH --qos normal
#SBATCH -p htc
#SBATCH -o /scratch/pefstath/BM_Atlas/output_error/demultiplexing_ATAC_output.txt
#SBATCH -e /scratch/pefstath/BM_Atlas/output_error/demultiplexing_ATAC_error.txt


#Assign variables
sample=230711_VH00558_371_AAAWKYHHV
file=Undetermined

#Assign paths
mainDir=/scratch/pefstath/BM_Atlas
rawDir=${mainDir}/${sample}
sampleSheet=${mainDir}/bcl_sampleSheet_ATAC.csv


mkdir -p  ${mainDir}/demultiplex_dir_ATAC

DemuxDir=${mainDir}/demultiplex_dir_ATAC/${sample}



# Demultiplex
module purge
module load bcl-convert


bcl-convert \
--bcl-input-directory ${rawDir} \
--output-directory ${DemuxDir} \
--no-lane-splitting true \
--sample-sheet ${sampleSheet} \
--bcl-num-conversion-threads 30 \
--bcl-num-compression-threads 30 \
--bcl-num-decompression-threads 30 \
