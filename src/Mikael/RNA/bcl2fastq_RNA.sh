#! /bin/bash
#SBATCH -J demux
#SBATCH -A zaugg
#SBATCH --mem 60000
#SBATCH -N 1
#SBATCH -n 48
#SBATCH -p htc
#SBATCH -t 18:00:00
#SBATCH --qos normal
#SBATCH -o /scratch/marttine/macrophageNeuron/RNA/demux_output.txt
#SBATCH -e /scratch/marttine/macrophageNeuron/RNA/demux_error.txt


/home/marttine/msrsync --progress -p 24 /g/scb/zaugg/zaugg_shared/data/ScifiMultiome/new_submission/RNA/run_data/230721_A00382_0646_AHLJL7DMXY/ /scratch/marttine/macrophageNeuron/RNA/

module load bcl2fastq2

bcl2fastq -R /scratch/marttine/macrophageNeuron/RNA/ \
-o /scratch/marttine/macrophageNeuron/RNA/fastq/ \
--create-fastq-for-index-reads \
--no-lane-splitting \
-r 64 -p 64 -w 64 \
--mask-short-adapter-reads 0

## Append CB to UMI-INDEX
pigz -d /scratch/marttine/macrophageNeuron/RNA/fastq/Undetermined_S0_R2_001.fastq.gz
pigz -d /scratch/marttine/macrophageNeuron/RNA/fastq/Undetermined_S0_I2_001.fastq.gz
paste -d '\n' /scratch/marttine/macrophageNeuron/RNA/fastq/Undetermined_S0_I2_001.fastq /scratch/marttine/macrophageNeuron/RNA/fastq/Undetermined_S0_R2_001.fastq | sed -n 'p;n;n;N;s/\n//p' > /scratch/marttine/macrophageNeuron/RNA/fastq/R2.appended.fastq
pigz -p24 /scratch/marttine/macrophageNeuron/RNA/fastq/R2.appended.fastq
