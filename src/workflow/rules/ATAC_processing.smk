configfile: "config.yaml" 

#############
# FUNCTIONS #
#############

#module load Python/3.11.3-GCCcore-12.3.0

#do I have to load the pyhton module?ls
demuxDir = config["ATAC"]["demuxDir"]

import pandas


def readAndCheck_sampleTable_ATAC(file_sampleTable):
    samples = pandas.read_table(file_sampleTable, header=None)
    samples.columns = ['sampleName']
    return samples

#####################
# ATAC PREPROCESSING #
#####################
sampleTable_ATAC = readAndCheck_sampleTable_ATAC(config["ATAC"]["sampleNames"])
allSamplesUnique_ATAC = sampleTable_ATAC["sampleName"].tolist()
files_demux_ATAC = [s + "_R1.fastq.gz" for s in allSamplesUnique_ATAC] + [s + "_R2.fastq.gz" for s in allSamplesUnique_ATAC]

rule all:
    input:
        expand(config["ATAC"]["fastpDir"] + "/{sample}.json", sample = allSamplesUnique_ATAC),
        expand(config["ATAC"]["fragmentDir"] + "/{sample}_fragments.chromap.bed", sample = allSamplesUnique_ATAC)

if config["ATAC"]["inputType_ATAC"] == "bcl":
    rule bcl_convert:
        input:
            configFile = config["ATAC"]["bclDir"] + "/RunInfo.xml", # One exemplary file from the many files needed to run bcl_convert
            sampleTable = config["ATAC"]["sampleNames"]
        output:
        # see /scratch/pefstath/BM_Atlas/ATAC/230711_VH00558_371_AAAWKYHHV/demultiplex_dir_ATAC
            allSamples = expand("{dir}/{sampleFiles}", dir = demuxDir, sampleFiles = files_demux_ATAC),
            I1_read = demuxDir + "/Undetermined_I1_001.fastq.gz", 
            I2_read = demuxDir + "/Undetermined_I2_001.fastq.gz",
            R1_read = demuxDir + "/Undetermined_R1_001.fastq.gz",
            R2_read = demuxDir + "/Undetermined_R2_001.fastq.gz"
        message: "Running bcl_convert for ATAC modality"
        envmodules: "bcl-convert/4.0.3-2el7.x86_64"
        threads: 30
        params:
            inputDir = config["ATAC"]["bclDir"],
            OutDir =  config["ATAC"]["demuxDir"],
            NoLaneSplitting = True
        shell:
            """
            bcl-convert \ #Minimum 64 GB RAM
            --bcl-input-directory {params.inputDir} \
            --output-directory ${params.OutDir} \
            --no-lane-splitting {params.NoLaneSplitting} \
            --sample-sheet {input.sampleTable} \
            --bcl-num-conversion-threads {threads} \
            --bcl-num-compression-threads {threads} \
            --bcl-num-decompression-threads {threads} 
            """

# Rule fastp: Quality profiling
rule fastp_ATAC:
    input:
        sample=expand("{dir}/{{sample}}_{suffix}.fastq.gz", dir = demuxDir, suffix = ["R1_001", "R2_001"])
    output:
        html= config["ATAC"]["fastpDir"] + "/{sample}.html",
        json= config["ATAC"]["fastpDir"] + "/{sample}.json"
    message: "Run fastp for sample {wildcards.sample}"
    log:
        config["general"]["logDir"]  + "/fastp/pe_wo_trimming/{sample}.log"
    params:
        extra="--reads_to_process 100000000"
    threads: 8
    wrapper:
        "v2.6.0/bio/fastp"


        
rule chromap:
    input:
        cellBarcode = config["ATAC"]["demuxDir"] + '/{sample}_I2_001.fastq.gz',
        R1 = config["ATAC"]["demuxDir"] + '/{sample}_R1_001.fastq.gz',
        R2 = config["ATAC"]["demuxDir"] + '/{sample}_R2_001.fastq.gz'
    output:
        bed = config["ATAC"]["fragmentDir"] + '/{sample}_fragments.chromap.bed'
    message: "Generating fragment file for sample {wildcards.sample} with Chromap..."
    threads:20
    log:  config["general"]["logDir"] + "/chromap./{sample}.log"
    params:
        whiteListFile = config["general"]["whiteList"],
        genomeFasta = config["general"]["genomeFasta"],
        chromapIndex = config["ATAC"]["chromapIndex"]
    shell:
        """
        /home/pefstath/.conda/envs/chromap/bin/chromap 
        --preset atac \
        -x {params.chromapIndex} \
        -r {params.genomeFasta}
        -1 {input.R1} \
        -2 {input.R2} \
        -o {output.bed} \
        -b {input.cellBarcode} 
        --barcode-whitelist {params.whiteListFile} 
        -t {threads}
        """