#! /bin/bash
#SBATCH -J demux
#SBATCH -A zaugg
#SBATCH --mem 24000
#SBATCH -N 1
#SBATCH -n 12
#SBATCH -p htc
#SBATCH -t 86:00:00
#SBATCH --qos normal
#SBATCH -o /scratch/marttine/macrophageNeuron/RNA/demux_output.txt
#SBATCH -e /scratch/marttine/macrophageNeuron/RNA/demux_error.txt

/home/marttine/je/je_2.0.RC/je demultiplex \
F1=/scratch/marttine/macrophageNeuron/RNA/fastq/Undetermined_S0_R1_001.fastq.gz \
F2=/scratch/marttine/macrophageNeuron/RNA/fastq/R2.appended.fastq.gz \
BF=//g/scb/zaugg/zaugg_shared/projects/midaseq/preprocessing/macrophageNeuron/demuxSampleSheet_RNA.txt \
BPOS=READ_2 \
BM=READ_2 \
MM=1 \
CLIP_BARCODE=false \
KEEP_UNASSIGNED_READ=true \
FORCE=TRUE \
O=/scratch/marttine/macrophageNeuron/RNA/demux/
