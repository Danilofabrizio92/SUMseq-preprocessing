#! /bin/bash
#SBATCH -J demux
#SBATCH -A zaugg
#SBATCH --mem 60000
#SBATCH -N 1
#SBATCH -n 48
#SBATCH -p htc
#SBATCH -t 10:00:00
#SBATCH --qos normal
#SBATCH -o /scratch/marttine/macrophageNeuron/ATAC/demux_output.txt
#SBATCH -e /scratch/marttine/macrophageNeuron/ATAC/demux_error.txt

module load bcl-convert

bcl-convert \
--bcl-input-directory /scratch/marttine/macrophageNeuron/ATAC/ \
--output-directory /scratch/marttine/macrophageNeuron/ATAC/fastq/ \
--no-lane-splitting true \
--sample-sheet /g/scb/zaugg/zaugg_shared/projects/midaseq/preprocessing/macrophageNeuron/bclSampleSheet_ATAC.csv \
--bcl-num-conversion-threads 48 \
--bcl-num-compression-threads 48 \
--bcl-num-decompression-threads 48
