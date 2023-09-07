
############################
## SUM-RNA-seq pipeline ##
############################

## A pipeline to pre-process SUM-seq RNA data
# Load necessary modules
module purge
module load bcl2fastq2
module load STAR/2.7.11a-GCC-12.3.0
module load Java/11.0.18

# Define dirs and paths to files - These should be defined in your config file
runID = config["general"]["runID"]  # Move it to the config file
rootDir = config["general"]["root"] #path to scratch under the name of the aspera folder eg 230708_VH00558
refGenomeIdxDir = config["general"]["refGenome"]
bcl2fastqDir = config["RNA"]["bcl2fastqDir"]
fastqDir = config["RNA"]["fastqDir"]
demuxDir = config["general"]["demuxdir"]
barcodes = config["general"]["barcodes"]
whiteList = config["general"]["whiteList"]

#Define here the last file that will be generated from this pipeline 
rule all:
    input:
        expand(rootDir  + '{sample}/R1.{sample}.html', sample=sampleBarcode),
        expand(rootDir  + '{sample}/Aligned.sortedByCoord.out.bam', sample=sampleBarcode)

# Step 1: bcl2fastq to generate fastq files from bclfiles provided by the sequencing facility
rule bcl2fastq:
    input:
        RunDir = f"{rootDir}/SUM-seq_example_data/RNA" # SUM-seq_example_data will be replaced with raw_data and "RNA" will be replaced with RNA runID. Find a way to take this information from the config file or smth like runID_RNA?
    output:
        I1_read = f"{rootDir}{bcl2fastqDir}/Undetermined_S*_I1_.*.fastq.gz"
        I2_read = f"{rootDir}{bcl2fastqDir}/Undetermined_S*_I2_.*.fastq.gz"
        R1_read = f"{rootDir}{bcl2fastqDir}/Undetermined_S*_R1_.*.fastq.gz"
        R2_read = f"{rootDir}{bcl2fastqDir}/Undetermined_S*_R2_.*.fastq.gz"
    message: "Running bcl2fastq for '{runID}_RNA'"
    threads: 20
    params:
        OutDir =  rootDir + bcl2fastqDir, #or maybe like f"{rootDir}{bcl2fastqDir}" ? 
        mask = 0,
        threads = 40
    shell:
        """
        bcl2fastq -R {input.RunDir} \
        -o {params.OutDir} \
        --create-fastq-for-index-reads \
        --mask-short-adapter-reads {params.mask} \
        -r {params.threads} -p {params.threads} -w {params.threads} \
        --no-lane-splitting 
        """

# Step 2: Join the Scifi and Bead barcodes in one fastq file
rule joint_barcodes:
    input:
        I2_read = rules.bcl2fastq.output.I2_read
        R2_read = rules.bcl2fastq.output.R2_read
    output:
        R2_appended = f"{rootDir}{fastqDir}/R2.appended.fastq"
        R2_appended.gz = f"{rootDir}{fastqDir}/R2.appended.fastq.gz"
    message: "Merging fastq barcode files"
    threads: 40
    params:
        threads = 40
    shell:
        """
        pigz -p {params.threads} -d {input.I2_read}
        pigz -p {params.threads} -d {input.R2_read}
        paste -d '\\n' {input.I2_read} {input.R2_read} | sed -n 'p;n;n;N;s/\\n//p' > {output.R2_appended}
        pigz -p 40 {output.R2_appended}
        """

# Step 3: Demultiplex based on the Scifi-sample barcode
rule je_demultiplex:
    input:
        R1_read = rules.bcl2fastq.output.R1_read
        R2_appended.gz = rules.joint_barcodes.output.R2_appended.gz,
        sampleSheet = barcodes
    output:
        DemuxDir = demuxDir  # Define the directory output
    message: "Demultiplexing with je"
    threads: 1  # Specify the correct number of threads here
    params:
        BPOS = "READ_2",
        BM = "READ_2",
        MM = 2,
        CLIP_BARCODE = False,
        KEEP_UNASSIGNED_READ = True,
        FORCE = True
    shell:
        """
        /home/pefstath/tools/je_2.0.2.RC/je demultiplex \
        F1={input.R1_read} \
        F2={input.R2_appended} \
        BF={input.sampleSheet} \
        BPOS={params.BPOS} \
        BM={params.BM} \
        MM={params.MM} \
        CLIP_BARCODE={params.CLIP_BARCODE} \
        KEEP_UNASSIGNED_READ={params.KEEP_UNASSIGNED_READ} \
        FORCE={params.FORCE} \
        O={output.DemuxDir}
        """

# import python libraries
import pandas
import numpy

# Sample table for barcodes
BC = pandas.read_csv(barcodes,sep=" ", header=None)
valid_idx = BC[0].notnull() & BC[1].notnull()
BC.loc[valid_idx, "sample_barcode"] = BC[0][valid_idx] + "_" + BC[1][valid_idx]
sampleBarcode = numpy.unique(BC["sample_barcode"].astype(str))
print(sampleBarcode)


# Rule all: Specify the final outputs of your pipeline
rule all:
    input:
        expand(rootDir + '{sample}/R1.{sample}.html', sample=sampleBarcode),
        expand(rootDir + '{sample}/Aligned.sortedByCoord.out.bam', sample=sampleBarcode)

# Rule fastp: Quality profiling
rule fastp:
    input:
        R1 = rules.je_demultiplex.output.DemuxDir + '{sample}_1.txt.gz',
        R2 = rules.je_demultiplex.output.DemuxDir  + '{sample}_2.txt.gz'
    output:
        html = rootDir + '{sample}/CBUMI.{sample}.html',
        html2 = rootDir + '{sample}/R1.{sample}.html',
        json = rootDir + '{sample}/CBUMI.{sample}.fastp.json',
        json2 = rootDir + '{sample}/R1.{sample}.fastp.json'
    message: "Running fastp for {wildcards.sample}"
    threads: 16
    shell:
        """
        /home/pefstath/.conda/envs/MIDASeq/bin/fastp -i {input.R2} \
        -w {threads} --verbose \
        -h {output.html} \
        -j {output.json} \
        -R {wildcards.sample} \
        --reads_to_process 100000000

        /home/pefstath/.conda/envs/MIDASeq/bin/fastp -i {input.R1} \
        -w {threads} --verbose \
        -h {output.html2} \
        -j {output.json2} \
        -R {wildcards.sample} \
        --reads_to_process 10000000
        """

# Rule STARsolo: Alignment and feature counting
rule STARsolo:
    input:
        R1 = rules.je_demultiplex.output.DemuxDir + '{sample}_1.txt.gz',
        R2 = rules.je_demultiplex.output.DemuxDir  + '{sample}_2.txt.gz'
    output:
        matrix = rootDir + outDir + '{sample}/Aligned.sortedByCoord.out.bam'
    message: "Aligning {wildcards.sample}..."
    threads: 16
    params:
        genomeIndexDir = refGenomeIdxDir,
        whiteListFile = whiteList,
        type = 'CB_UMI_Simple',
        cbFilter = '1MM_multi_Nbase_pseudocounts',
        BCstart = 1,
        BClen = 16,
        UMIstart = 17,
        UMIlen = 10,
        filter = 'None',
        features = 'GeneFull',
        UMIfiltering = 'MultiGeneUMI_CR',
        dedup = '1MM_CR',
        outdir = rootDir + '{sample}/',
        R2tmp = rootDir + '{sample}_2.filt.txt.gz'
    shell:
        """
        STAR --runThreadN {threads} \
        --genomeDir {params.genomeIndexDir} \
        --readFilesIn {input.R1} {input.R2} \
        --soloCBwhitelist {params.whiteListFile} \
        --soloType {params.type} \
        --soloCBmatchWLtype {params.cbFilter} \
        --soloCBstart {params.BCstart} \
        --soloCBlen {params.BClen} \
        --soloUMIstart {params.UMIstart} \
        --soloBarcodeReadLength 37 \
        --soloUMIlen {params.UMIlen} \
        --soloUMIfiltering {params.UMIfiltering} \
        --soloUMIdedup {params.dedup} \
        --soloCellFilter {params.filter} \
        --soloFeatures {params.features} \
        --outFilterScoreMin 30 \
        --outFileNamePrefix {params.outdir} \
        --readFilesCommand zcat \
        --outSAMtype BAM SortedByCoordinate \
        --clip3pAdapterSeq AAAAAAAA \
        --soloMultiMappers EM \
        --quantMode GeneCounts &&
        find {params.outdir} -type f -name '*features*' | xargs gzip
        find {params.outdir} -type f -name '*barcodes*' | xargs gzip
        find {params.outdir} -type f -name '*matrix*' | xargs gzip
        """


rule: multiqc or Parse.R
......