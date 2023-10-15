
#############
# FUNCTIONS #
#############

def readAndCheck_sampleTable_ATAC(file_sampleTable):
    samples = pandas.read_table(file_sampleTable, header=None)
    samples.columns = ['sampleName']
    return samples

#####################
# ATAC PREPROCESSING #
#####################
sampleTable_ATAC = readAndCheck_sampleTable_ATAC(config["ATAC"]["sampleNames"])
allSamplesUnique_ATAC = sampleTable_ATAC["sampleName"].tolist()
files_demux_ATAC = [s + "_R1_001.fastq.gz" for s in allSamplesUnique_ATAC] + [s + "_R2_001.fastq.gz" for s in allSamplesUnique_ATAC] + [s + "_I1_001.fastq.gz" for s in allSamplesUnique_ATAC] + [s + "_I2_001.fastq.gz" for s in allSamplesUnique_ATAC]


if config["ATAC"]["inputType_ATAC"] == "bcl":
    rule bcl_convert:
        input:
            sampleTable = config["ATAC"]["sampleNames"],
            configFile = config["ATAC"]["bclDir"] + "/RunInfo.xml"

        output:
        # see /scratch/pefstath/BM_Atlas/ATAC/230711_VH00558_371_AAAWKYHHV/demultiplex_dir_ATAC
            allSamples = expand("{dir}/{sample}", dir = demuxDir_ATAC, sample = files_demux_ATAC),
            I1_read = demuxDir_ATAC + "/Undetermined_I1_001.fastq.gz", 
            I2_read = demuxDir_ATAC + "/Undetermined_I2_001.fastq.gz",
            R1_read = demuxDir_ATAC + "/Undetermined_R1_001.fastq.gz",
            R2_read = demuxDir_ATAC + "/Undetermined_R2_001.fastq.gz"
        message: "Running bcl_convert for ATAC modality"
        envmodules: "bcl-convert/4.0.3-2el7.x86_64"
        threads: 16
        resources: #  \ #Minimum 64 GB RAM
        params:
            inputDir = config["ATAC"]["bclDir"],
            outDir =  demuxDir_ATAC,
            NoLaneSplitting = True
        shell:
            """
            bcl-convert \
            --bcl-input-directory {params.inputDir} \
            --output-directory ${params.outDir} \
            --no-lane-splitting {params.NoLaneSplitting} \
            --sample-sheet {input.sampleTable} \
            --bcl-num-conversion-threads {threads} \
            --bcl-num-compression-threads {threads} \
            --bcl-num-decompression-threads {threads} 
            """


rule fastp_ATAC:
    input:
        #rules.bcl_convert.output.allSamples
        sample=expand("{dir}/{{sample}}_{suffix}.fastq.gz", dir = demuxDir_ATAC, suffix = ["R1_001", "R2_001"])
    output:
        html= fastpDir_ATAC + "/{sample}.html",
        json= fastpDir_ATAC + "/{sample}.json"
    message: "Run fastp for sample {wildcards.sample}"
    log:
       logDir_ATAC  + "/fastp/pe_wo_trimming/{sample}.log"
    params:
       extra="--reads_to_process 100000000"
    threads: 8
    wrapper:
        "v2.6.0/bio/fastp"

    
rule chromap:
    input:
        cellBarcode = demuxDir_ATAC + '/{sample}_I2_001.fastq.gz',
        R1 =          demuxDir_ATAC + '/{sample}_R1_001.fastq.gz',
        R2 =          demuxDir_ATAC + '/{sample}_R2_001.fastq.gz',
        whiteListFile = config["general"]["whiteList"],
        genomeFasta = config["general"]["genomeFasta"],
        chromapIndex = config["ATAC"]["chromapIndex"]
    output:
        bed = fragmentDir_ATAC  + '/{sample}_fragments.bed'
    message: "Generating fragment file for sample {wildcards.sample} with Chromap..."
    threads: 20
    conda: "envs/chromap.yaml"
    log:  logDir_ATAC + "/chromap/{sample}.log"
    params: 
        bcErrorThreshold = "2",
        preset = "atac"
    shell:
        """
        chromap \
        --preset {params.preset} \
        -x {params.chromapIndex} \
        -r {params.genomeFasta}
        -1 {input.R1} \
        -2 {input.R2} \
        -o {output.bed} \
        -b {input.cellBarcode} \
        --barcode-whitelist {params.whiteListFile} \
        --bc-error-threshold {params.bcErrorThreshold} \
        -t {threads}
        """



rule mergeFragmentFiles:
    input:
        bed        = fragmentDir_ATAC  + '/{sample}_fragments.bed'  #TODO: iterate over multiple samples here
    output:
        bed        = fragmentDir_ATAC  + '/{TODO}_fragmentsMerged.bed'
    message: "Merged fragment file for TODO"
    threads: 24
    log:  logDir_ATAC + "/processMergedFragmentFiles.{TODO}.log"
    params: 
    script: "mergeFragmentFiles.R"


rule processMergedFragmentFiles:
    input:
        bed        = fragmentDir_ATAC  + '/{TODO}_fragmentsMerged.bed'
    output:
        bed        = temp(fragmentDir_ATAC  + '/{TODO}_fragmentsMerged.s.bed'),
        bedgz      = fragmentDir_ATAC  + '/{TODO}_fragmentsMerged.s.bed.gz',
        bedgzIndex = fragmentDir_ATAC  + '/{TODO}_fragmentsMerged.s.bed.gz.tbi',
    message: "Processing merged fragment file for TODO"
    threads: 24
    log:  logDir_ATAC + "/processMergedFragmentFiles.{TODO}.log"
    params: 
    shell:
        """
        sort --parallel {threads} -k 1,1 -k2,2n -o {output.bed} {input.bed};
        bgzip -@ {threads} {output.bed};
        tabix -p bed {output.bedgz};
        """

    # TODO: FOR EACH merged file
